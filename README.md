# umicount-rs

A Rust port of `umicount` from [umite](https://github.com/enricofrigoli/umite), the
UMI and read counter for Smart-seq3 data. It gives the same count tables as umite
for the options below, 20 to 40 times faster and with a fraction of the memory,
and it can read STAR's unsorted BAMs directly, so the `samtools sort -n` step
before counting is not needed.

umite is by Leo Förster, Enrico Frigoli, Xiaoyu Sun, Angela Goncalves and Ana
Martin-Villalba. This port follows its counting rules line by line and is tested
against it; umite stays the reference implementation.

## Install

pip builds the binary, so a Rust toolchain (1.85 or later) and a C compiler must
be available:

```
pip install "umicount-rs @ git+https://github.com/enricofrigoli/umicount-rs.git@<commit>"
```

In a conda environment, take both from conda-forge:

```yaml
channels: [conda-forge]
dependencies:
  - python=3.12
  - pip
  - git
  - rust>=1.85
  - c-compiler
  # link against glibc 2.17 so the binary runs on older cluster systems too
  - sysroot_linux-64=2.17
  - pip:
      - umicount-rs @ git+https://github.com/enricofrigoli/umicount-rs.git@<commit>
```

The repository is private, so git on the machine building the environment needs
GitHub credentials, for example from `gh auth login` followed by
`gh auth setup-git`. Building takes under a minute. Without the sysroot pin,
conda-forge's newest sysroot makes the binary require glibc 2.34 or later.

For development, `cargo build --release` puts the binary in
`target/release/umicount-rs`.

## Usage

```
umicount-rs --mm_count_primary --UMI_correct --stranded umi --combine_unspliced \
    -c 8 -g genes.gtf -d out/ -l out/umicount.log -f cells/*_Aligned.out.bam
```

Options have umite's names and meanings: `-f/--bams`, `-d/--output_dir`,
`-c/--cores`, `-l/--logfile`, `-g/--gtf`, `--no_dedup`, `--mm_count_primary`,
`--min_read_mapQ`, `--multiple_primary_action`, `--stranded`,
`--combine_unspliced`, `-u/--UMI_correct`, `--hamming_threshold`,
`--count_ratio_threshold`. `umicount-rs --help` describes each.

Output, in the output directory:

* `umite.<column>.tsv`, as umite writes them: one row per BAM (named after the
  file), the four uncounted categories (`_unmapped`, `_multimapping`,
  `_no_feature`, `_ambiguous`), then one column per gene in GTF order. Columns
  are U, R and D with `--combine_unspliced`, otherwise UE, UI, RE, RI and D; D is
  left out with `--no_dedup`.
* `umite.genes.tsv` (new): `gene_id` and `gene_name` of every gene column, in
  column order. It replaces reading gene names from umite's pickled GTF dump.

The log has umite's format, and one INFO line per BAM with the same numbers.

## Differences from umite

* **Input order.** Each read's alignments must be adjacent in the BAM, as in
  STAR's unsorted output or after `samtools sort -n`; a read found in two places
  stops the run. When UMI correction meets two UMIs with equal counts, umite
  takes the one it saw first, so its results depend on the order of the BAM.
  `--tie_order name` (the default) breaks such ties as umite does on a BAM sorted
  by `samtools sort -n`, whatever the input order: unsorted STAR BAMs give the
  same tables as umite on name-sorted ones. `--tie_order bam` uses the input
  order, as umite does on the same file.
* **GTF.** The GTF is parsed on every run (about 7 s for a full mouse
  annotation); umite's `--GTF_dump` / `--GTF_skip_parse` pickle files are not
  supported.
* **Several primary alignments** for one read with `--multiple_primary_action
  warn`: umite counts one picked at random, this port the first one, with a
  warning in both. It did not occur in any of the data below.
* **Log warnings.** umite writes a warning for every read pair on a contig
  without GTF features (and counts it as `_unmapped`, as this port does); this
  port writes one warning per BAM with their number.
* **Input limits.** BAM only (not SAM or CRAM). UMIs must consist of A, C, G, T
  and N and be at most 40 bases long; UMI correction needs UMIs of one length per
  gene, as in umite. Options not listed above (`--tmp_dir`, `--GTF_dump`,
  `--GTF_skip_parse`) do not exist.

## How it was checked

* **Tests** (`cargo test`): umite's unit tests ported to Rust, a randomized check
  that the fast UMI correction equals umite's pairwise algorithm, and
  `tests/compare_umite.rs`, which runs the binary on synthetic BAMs
  (`tests/data`, made by `tests/data/make_fixtures.py`) with six option sets and
  compares every table and log summary with Python umite's output, for sorted
  and unsorted input and both tie orders. CI regenerates umite's output
  (`scripts/umite_reference.sh`) to check that the expected files are current.
* **Real data**, U/R/D tables identical in every value and every per-cell log
  line identical to umite's, with the pipeline's options:

  | dataset | cells | values per table | umite | umicount-rs, 8 cores |
  |---|---|---|---|---|
  | pancreas plate 1 | 384 | 30.1 M | 4 h 43 min (33 min after the umite speed-up) | 93 s |
  | KC_mice | 249 | 19.5 M | 4 h 22 min (33 min) | 84 s |
  | plate3_4_acinar_d0 (8-nt UMIs) | 192 | 15.0 M | 16 min (11 min) | 24 s |

  umicount-rs read STAR's unsorted BAMs; umite read the name-sorted ones.

To check a run against existing umite output:

```
python3 scripts/compare_tables.py umite/umite.U.tsv rs/umite.U.tsv \
    --strip-suffix _Aligned.qn_sorted.bam --strip-suffix _Aligned.out.bam
```

## Development

```
cargo test --release                      # unit tests and the umite comparison
cargo clippy --release --all-targets
python3 tests/data/make_fixtures.py samtools   # regenerate the synthetic BAMs
scripts/umite_reference.sh                # regenerate expected output (needs umite's umicount on PATH)
```

Changing a counting rule means changing it in umite too, or documenting the
difference above; the comparison tests fail otherwise.

## License

GPL-3.0-or-later, as umite.
