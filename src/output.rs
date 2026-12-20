//! Output tables, laid out as umite's `write_counts_for_col`.

use crate::count::{CAT_NAMES, COL_NAMES, SampleResult};
use crate::gtf::Annotation;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

/// Row label umite gives a BAM: its file name, with any ".pkl" removed (umite
/// names rows after its temporary `<bam name>.pkl` files).
pub fn sample_label(bam: &str) -> String {
    let base = Path::new(bam).file_name().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
    base.replace(".pkl", "")
}

/// `umite.<col>.tsv`: one row per BAM, the four uncounted categories, then every
/// gene with a gene record, in GTF order.
pub fn write_table(dir: &Path, col: usize, ann: &Annotation, rows: &[(String, &SampleResult)]) -> std::io::Result<()> {
    let p = dir.join(format!("umite.{}.tsv", COL_NAMES[col]));
    let mut w = BufWriter::with_capacity(1 << 20, File::create(&p)?);
    write!(w, "samples")?;
    for c in &CAT_NAMES[1..] {
        write!(w, "\t{c}")?;
    }
    for &g in &ann.out_genes {
        write!(w, "\t{}", ann.gene_ids[g as usize])?;
    }
    writeln!(w)?;
    let mut dense = vec![0u32; ann.gene_ids.len()];
    for (label, r) in rows {
        write!(w, "{label}")?;
        for cat in &r.cats[1..] {
            write!(w, "\t{}", cat[col])?;
        }
        for (g, v) in &r.genes {
            dense[*g as usize] = v[col];
        }
        for &g in &ann.out_genes {
            write!(w, "\t{}", dense[g as usize])?;
        }
        writeln!(w)?;
        for (g, _) in &r.genes {
            dense[*g as usize] = 0;
        }
    }
    w.flush()
}

/// `umite.genes.tsv`: gene_id and gene_name of every output column, in column
/// order (gene_name empty when the gene record has none). Replaces reading
/// gene names from umite's pickled GTF dump.
pub fn write_genes(dir: &Path, ann: &Annotation) -> std::io::Result<()> {
    let mut w = BufWriter::new(File::create(dir.join("umite.genes.tsv"))?);
    writeln!(w, "gene_id\tgene_name")?;
    for &g in &ann.out_genes {
        writeln!(w, "{}\t{}", ann.gene_ids[g as usize], ann.gene_names[g as usize])?;
    }
    w.flush()
}
