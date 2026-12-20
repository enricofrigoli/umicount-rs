//! umicount-rs: a Rust port of `umicount` from umite (enricofrigoli/umite),
//! the UMI and read counter for Smart-seq3 data. It gives the same tables as
//! umite for the options it supports, and can read alignments straight from
//! STAR's unsorted output (see `count::TieOrder`).

pub mod bam;
pub mod count;
pub mod gtf;
pub mod log;
pub mod names;
pub mod output;
pub mod umi;
