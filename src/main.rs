use clap::{Parser, ValueEnum};
use std::path::Path;
use std::sync::Mutex;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use umicount_rs::count::{self, COL_NAMES, Config, MultiPrimary, SampleResult, StrandMode, TieOrder};
use umicount_rs::log::Logger;
use umicount_rs::{gtf, output};

#[derive(Clone, Copy, ValueEnum, Debug)]
#[clap(rename_all = "lower")]
enum Stranded {
    No,
    Umi,
    Yes,
    Reverse,
}

#[derive(Clone, Copy, ValueEnum, Debug)]
#[clap(rename_all = "lower")]
enum MultiPrimaryArg {
    Warn,
    Raise,
    Skip,
}

#[derive(Clone, Copy, ValueEnum, Debug)]
#[clap(rename_all = "lower")]
enum TieOrderArg {
    Name,
    Bam,
}

/// Count UMIs and reads per gene in Smart-seq3 BAMs: a Rust port of umite's
/// umicount, giving the same tables. Read names must end in `_<UMI>` for UMI
/// reads, as written by umite's umiextract.
#[derive(Parser, Debug)]
#[command(version, max_term_width = 100)]
struct Args {
    /// Input BAMs, one per cell. Each read's alignments must be adjacent: STAR's
    /// unsorted output, or sorted by name
    #[arg(short = 'f', long = "bams", num_args = 1.., required = true)]
    bams: Vec<String>,
    /// Directory for the count tables umite.<column>.tsv and umite.genes.tsv
    #[arg(short = 'd', long = "output_dir", default_value = ".")]
    output_dir: String,
    /// BAMs counted at the same time [default: all CPUs]
    #[arg(short = 'c', long = "cores")]
    cores: Option<usize>,
    /// Log file [default: standard output]
    #[arg(short = 'l', long = "logfile")]
    logfile: Option<String>,
    /// Gene annotation (Ensembl-style GTF: gene and exon records, exons with exon_id)
    #[arg(short = 'g', long = "gtf", required = true)]
    gtf: String,
    /// Report UMI read counts instead of unique UMIs, and no D table
    #[arg(long = "no_dedup")]
    no_dedup: bool,
    /// For multimapping read pairs, count the primary alignment (BAM flag 0x100)
    #[arg(long = "mm_count_primary")]
    mm_count_primary: bool,
    /// Minimum mapping quality of an alignment to keep it
    #[arg(long = "min_read_mapQ", default_value_t = 0)]
    min_read_mapq: u8,
    /// Several primary alignments for one read: warn (count the first one;
    /// umite picks one at random), raise (stop), skip (count as _multimapping)
    #[arg(long = "multiple_primary_action", value_enum, default_value = "warn")]
    multiple_primary_action: MultiPrimaryArg,
    /// How reads are assigned to feature strands: no (ignore strand), umi
    /// (strand-resolve UMI read pairs only; recommended for Smart-seq3), yes (read 1
    /// is sense), reverse (read 2 is sense)
    #[arg(long = "stranded", value_enum, default_value = "no")]
    stranded: Stranded,
    /// Count spliced and unspliced reads together (U and R tables instead of UE, UI, RE, RI)
    #[arg(long = "combine_unspliced")]
    combine_unspliced: bool,
    /// Merge UMIs within a Hamming distance per gene (directional, by count ratio)
    #[arg(short = 'u', long = "UMI_correct")]
    umi_correct: bool,
    /// Hamming distance threshold for merging UMIs [default: 1]; implies --UMI_correct
    #[arg(long = "hamming_threshold")]
    hamming_threshold: Option<u32>,
    /// Merge a UMI into one with at least (threshold * its count) - 1 reads
    /// [default: 2]; implies --UMI_correct
    #[arg(long = "count_ratio_threshold")]
    count_ratio_threshold: Option<i64>,
    /// Order of UMIs with equal counts during correction. name: as umite on a BAM
    /// sorted with `samtools sort -n`, whatever the input order; bam: first seen in
    /// the input, as umite on the same file
    #[arg(long = "tie_order", value_enum, default_value = "name")]
    tie_order: TieOrderArg,
}

fn summary_line(bam: &str, r: &SampleResult, cfg: &Config) -> String {
    let t = &r.totals;
    let pct = |n: u64| n as f64 / t.total as f64 * 100.0;
    let base = Path::new(bam).file_name().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
    let mut s = format!("{base}: {} reads, {} uncounted reads ({:.2}%)", t.total, t.uncounted, pct(t.uncounted));
    for &c in &cfg.cols {
        s += &format!(", {} {}-reads ({:.2}%)", t.cols[c], COL_NAMES[c], pct(t.cols[c]));
    }
    if cfg.umi_correct {
        s += &format!(", {} counts in corrected UMIs ", t.corrected);
    }
    s
}

fn run(args: Args, log: &Logger) -> Result<(), String> {
    let mut umi_correct = args.umi_correct;
    if !umi_correct && (args.hamming_threshold.is_some() || args.count_ratio_threshold.is_some()) {
        let used: Vec<&str> = [
            ("--count_ratio_threshold", args.count_ratio_threshold.is_some()),
            ("--hamming_threshold", args.hamming_threshold.is_some()),
        ]
        .iter()
        .filter(|x| x.1)
        .map(|x| x.0)
        .collect();
        println!("Note: supplied {} without --UMI_correct, setting --UMI_correct=True", used.join(", "));
        umi_correct = true;
    }
    let outdir = Path::new(&args.output_dir);
    if !outdir.is_dir() {
        return Err(format!("output directory {} does not exist", args.output_dir));
    }
    let mut labels = std::collections::HashSet::new();
    for b in &args.bams {
        if !Path::new(b).is_file() {
            return Err(format!("input BAM {b} does not exist"));
        }
        if !labels.insert(output::sample_label(b)) {
            return Err(format!("two input BAMs share the file name of {b}: rows would be ambiguous"));
        }
    }

    let mut cfg = Config::new(args.combine_unspliced, !args.no_dedup);
    cfg.min_mapq = args.min_read_mapq;
    cfg.count_primary = args.mm_count_primary;
    cfg.multi_primary = match args.multiple_primary_action {
        MultiPrimaryArg::Warn => MultiPrimary::Warn,
        MultiPrimaryArg::Raise => MultiPrimary::Raise,
        MultiPrimaryArg::Skip => MultiPrimary::Skip,
    };
    cfg.umi_correct = umi_correct;
    cfg.count_ratio = args.count_ratio_threshold.unwrap_or(2);
    cfg.hamming = args.hamming_threshold.unwrap_or(1);
    cfg.stranded = match args.stranded {
        Stranded::No => StrandMode::No,
        Stranded::Umi => StrandMode::Umi,
        Stranded::Yes => StrandMode::Yes,
        Stranded::Reverse => StrandMode::Reverse,
    };
    cfg.tie_order = match args.tie_order {
        TieOrderArg::Name => TieOrder::Name,
        TieOrderArg::Bam => TieOrder::Bam,
    };

    log.info(&format!("Parsing GTF file: {}", args.gtf));
    let ann = gtf::parse_gtf(&args.gtf, cfg.stranded != StrandMode::No)?;

    // largest first, so the longest BAMs do not start last; ties keep input order
    let mut bams: Vec<(String, u64)> =
        args.bams.iter().map(|b| (b.clone(), std::fs::metadata(b).map(|m| m.len()).unwrap_or(0))).collect();
    bams.sort_by_key(|x| std::cmp::Reverse(x.1));

    let cores = args.cores.unwrap_or_else(|| std::thread::available_parallelism().map_or(1, |n| n.get()));
    let next = AtomicUsize::new(0);
    let failed = AtomicBool::new(false);
    let results: Mutex<Vec<Option<SampleResult>>> = Mutex::new((0..bams.len()).map(|_| None).collect());
    std::thread::scope(|s| {
        for _ in 0..cores.clamp(1, bams.len()) {
            s.spawn(|| {
                while !failed.load(Ordering::Relaxed) {
                    let i = next.fetch_add(1, Ordering::Relaxed);
                    if i >= bams.len() {
                        break;
                    }
                    let path = &bams[i].0;
                    match count::process_bam(path, &ann, &cfg) {
                        Ok(r) => {
                            for w in &r.warnings {
                                log.warning(&format!("{path}: {w}"));
                            }
                            if r.totals.missing_contig > 0 {
                                log.warning(&format!(
                                    "{path}: {} read pairs on contigs without GTF features, counted as _unmapped",
                                    r.totals.missing_contig
                                ));
                            }
                            log.info(&summary_line(path, &r, &cfg));
                            results.lock().unwrap()[i] = Some(r);
                        }
                        Err(e) => {
                            log.error(&format!("in {path}:\n{e}"));
                            failed.store(true, Ordering::Relaxed);
                        }
                    }
                }
            });
        }
    });
    if failed.load(Ordering::Relaxed) {
        return Err("counting failed, see the errors above".into());
    }
    let results: Vec<SampleResult> = results.into_inner().unwrap().into_iter().map(|r| r.unwrap()).collect();
    let rows: Vec<(String, &SampleResult)> =
        bams.iter().zip(results.iter()).map(|((p, _), r)| (output::sample_label(p), r)).collect();
    let werr = |e: std::io::Error| format!("writing output to {}: {e}", args.output_dir);
    for &col in &cfg.cols {
        output::write_table(outdir, col, &ann, &rows).map_err(werr)?;
    }
    output::write_genes(outdir, &ann).map_err(werr)?;
    Ok(())
}

fn main() {
    let args = Args::parse();
    let log = match Logger::new(args.logfile.as_deref()) {
        Ok(l) => l,
        Err(e) => {
            eprintln!("cannot open log file {}: {e}", args.logfile.as_deref().unwrap_or(""));
            std::process::exit(1);
        }
    };
    if let Err(e) = run(args, &log) {
        log.error(&e);
        std::process::exit(1);
    }
}
