//! GTF parsing into step vectors, as umite's `parse_gtf` builds HTSeq
//! `GenomicArrayOfSets` from `gene` and `exon` records.
//!
//! A query for [s, e) returns every feature whose interval overlaps it, which is
//! what the union over `GenomicArrayOfSets[iv].steps()` gives in HTSeq.

use rustc_hash::FxHashMap;
use std::fs::File;
use std::io::{BufRead, BufReader};

/// Strand index: 0 = '+', 1 = '-'. Unstranded features use index 0 only.
pub type StrandIx = usize;

#[derive(Default)]
pub struct StepVec {
    /// step boundaries: step i covers [bounds[i], bounds[i+1])
    bounds: Vec<u32>,
    /// per step: range into `pool`
    ranges: Vec<(u32, u32)>,
    pool: Vec<u32>,
}

impl StepVec {
    fn build(mut feats: Vec<(u32, u32, u32)>) -> StepVec {
        feats.retain(|f| f.0 < f.1);
        if feats.is_empty() {
            return StepVec::default();
        }
        let mut bounds: Vec<u32> = Vec::with_capacity(feats.len() * 2);
        for &(s, e, _) in &feats {
            bounds.push(s);
            bounds.push(e);
        }
        bounds.sort_unstable();
        bounds.dedup();
        let nsteps = bounds.len() - 1;
        let mut per_step: Vec<Vec<u32>> = vec![Vec::new(); nsteps];
        for &(s, e, id) in &feats {
            let i0 = bounds.partition_point(|&b| b < s);
            let i1 = bounds.partition_point(|&b| b < e);
            for st in &mut per_step[i0..i1] {
                st.push(id);
            }
        }
        let mut pool = Vec::new();
        let mut ranges = Vec::with_capacity(nsteps);
        for mut st in per_step {
            st.sort_unstable();
            st.dedup();
            let a = pool.len() as u32;
            pool.extend_from_slice(&st);
            ranges.push((a, pool.len() as u32));
        }
        StepVec { bounds, ranges, pool }
    }

    /// Push the ids of all features overlapping [s, e) into `out` (may repeat ids).
    #[inline]
    pub fn query(&self, s: u32, e: u32, out: &mut Vec<u32>) {
        if self.bounds.is_empty() || s >= e {
            return;
        }
        let mut i = self.bounds.partition_point(|&b| b <= s).saturating_sub(1);
        while i < self.ranges.len() && self.bounds[i] < e {
            if self.bounds[i + 1] > s {
                let (a, b) = self.ranges[i];
                out.extend_from_slice(&self.pool[a as usize..b as usize]);
            }
            i += 1;
        }
    }
}

pub struct Features {
    pub stranded: bool,
    /// chromosome -> [plus, minus] when stranded, [all] otherwise
    pub chroms: FxHashMap<String, Vec<StepVec>>,
}

impl Features {
    /// None for a chromosome with no features: umite's lookup raises KeyError
    /// there and counts the read as `_unmapped`.
    #[inline]
    pub fn get(&self, chrom: &str, strand: StrandIx) -> Option<&StepVec> {
        let v = self.chroms.get(chrom)?;
        Some(if self.stranded { &v[strand] } else { &v[0] })
    }
}

pub struct Annotation {
    /// every gene id seen, from gene records and from exons' gene_id, interned
    pub gene_ids: Vec<String>,
    /// gene_name of each gene record ("" if absent), indexed like gene_ids
    pub gene_names: Vec<String>,
    /// genes with a gene record, in file order: the output columns
    pub out_genes: Vec<u32>,
    /// true for genes in out_genes
    pub is_out: Vec<bool>,
    /// exon index -> gene index (the exon's gene_id; a repeated exon_id keeps the last)
    pub exon_gene: Vec<u32>,
    pub gfeat: Features,
    pub efeat: Features,
}

/// Attributes as HTSeq's GFF_Reader splits them: on `;` outside quotes, then
/// `key value`, one pair of surrounding quotes removed. A repeated key keeps the last.
fn parse_attrs<'a>(s: &'a str, want: &[&str], out: &mut [Option<&'a str>]) {
    let bytes = s.as_bytes();
    let (mut start, mut inq) = (0, false);
    for i in 0..=bytes.len() {
        if i == bytes.len() || (bytes[i] == b';' && !inq) {
            let attr = s[start..i].trim_start();
            if !attr.trim().is_empty() {
                let kend = attr.find(|c: char| c.is_whitespace() || c == '=').unwrap_or(attr.len());
                let key = &attr[..kend];
                let mut val = attr[kend..].trim_start_matches(|c: char| c.is_whitespace() || c == '=');
                if val.len() >= 2 && val.starts_with('"') && val.ends_with('"') {
                    val = &val[1..val.len() - 1];
                }
                for (k, w) in want.iter().enumerate() {
                    if key == *w {
                        out[k] = Some(val);
                    }
                }
            }
            start = i + 1;
        } else if bytes[i] == b'"' {
            inq = !inq;
        }
    }
}

pub fn parse_gtf(path: &str, stranded: bool) -> Result<Annotation, String> {
    let f = File::open(path).map_err(|e| format!("{path}: {e}"))?;
    parse_gtf_reader(BufReader::with_capacity(1 << 20, f), stranded).map_err(|e| format!("{path}: {e}"))
}

type RawFeatures = FxHashMap<String, Vec<Vec<(u32, u32, u32)>>>;

pub fn parse_gtf_reader<R: BufRead>(rdr: R, stranded: bool) -> Result<Annotation, String> {
    let mut gene_ix: FxHashMap<String, u32> = FxHashMap::default();
    let mut gene_ids: Vec<String> = Vec::new();
    let mut gene_names: Vec<String> = Vec::new();
    let mut is_out: Vec<bool> = Vec::new();
    let mut out_genes: Vec<u32> = Vec::new();
    let mut exon_ix: FxHashMap<String, u32> = FxHashMap::default();
    let mut exon_gene: Vec<u32> = Vec::new();
    let mut graw: RawFeatures = FxHashMap::default();
    let mut eraw: RawFeatures = FxHashMap::default();
    let nstr = if stranded { 2 } else { 1 };

    let mut intern =
        |g: &str, gene_ids: &mut Vec<String>, gene_names: &mut Vec<String>, is_out: &mut Vec<bool>| -> u32 {
            if let Some(&i) = gene_ix.get(g) {
                return i;
            }
            let i = gene_ids.len() as u32;
            gene_ix.insert(g.to_string(), i);
            gene_ids.push(g.to_string());
            gene_names.push(String::new());
            is_out.push(false);
            i
        };

    for (lineno, line) in rdr.lines().enumerate() {
        let lineno = lineno + 1;
        let line = line.map_err(|e| format!("line {lineno}: {e}"))?;
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let fields: Vec<&str> = line.splitn(9, '\t').collect();
        if fields.len() < 9 {
            return Err(format!("line {lineno}: expected 9 tab-separated columns, found {}", fields.len()));
        }
        let (chrom, ftype, strand, attrs) = (fields[0], fields[2], fields[6], fields[8]);
        let start: u32 = fields[3].parse().map_err(|_| format!("line {lineno}: bad start '{}'", fields[3]))?;
        let end: u32 = fields[4].parse().map_err(|_| format!("line {lineno}: bad end '{}'", fields[4]))?;
        if ftype != "gene" && ftype != "exon" {
            continue;
        }
        if start == 0 {
            return Err(format!("line {lineno}: start must be 1 or more"));
        }
        let (s0, e0) = (start - 1, end); // GTF is 1-based, end included
        let six: usize = if stranded {
            match strand {
                "+" => 0,
                "-" => 1,
                _ => return Err(format!("line {lineno}: {ftype} without a strand, needed when counting by strand")),
            }
        } else {
            0
        };

        let mut vals: [Option<&str>; 2] = [None, None];
        if ftype == "exon" {
            parse_attrs(attrs, &["exon_id", "gene_id"], &mut vals);
            let eid = vals[0].ok_or(format!("line {lineno}: exon has no exon_id attribute"))?;
            let g = intern(vals[1].unwrap_or(""), &mut gene_ids, &mut gene_names, &mut is_out);
            let ei = match exon_ix.get(eid) {
                Some(&i) => {
                    exon_gene[i as usize] = g;
                    i
                }
                None => {
                    let i = exon_gene.len() as u32;
                    exon_ix.insert(eid.to_string(), i);
                    exon_gene.push(g);
                    i
                }
            };
            eraw.entry(chrom.to_string()).or_insert_with(|| vec![Vec::new(); nstr])[six].push((s0, e0, ei));
        } else {
            parse_attrs(attrs, &["gene_id", "gene_name"], &mut vals);
            let gid = vals[0].ok_or(format!("line {lineno}: gene has no gene_id attribute"))?;
            let g = intern(gid, &mut gene_ids, &mut gene_names, &mut is_out);
            gene_names[g as usize] = vals[1].unwrap_or("").to_string();
            if !is_out[g as usize] {
                is_out[g as usize] = true;
                out_genes.push(g);
            }
            graw.entry(chrom.to_string()).or_insert_with(|| vec![Vec::new(); nstr])[six].push((s0, e0, g));
        }
    }

    let build = |raw: RawFeatures| -> Features {
        let chroms = raw.into_iter().map(|(c, per)| (c, per.into_iter().map(StepVec::build).collect())).collect();
        Features { stranded, chroms }
    };
    Ok(Annotation { gene_ids, gene_names, out_genes, is_out, exon_gene, gfeat: build(graw), efeat: build(eraw) })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn parse(text: &str, stranded: bool) -> Result<Annotation, String> {
        parse_gtf_reader(text.as_bytes(), stranded)
    }

    #[test]
    fn minimal_gtf() {
        // umite tests/test_umicount.py::test_parse_gtf
        let a = parse(
            "chr1\tsource\tgene\t100\t200\t.\t+\t.\tgene_id \"gene1\"; gene_name \"GeneName\";\n\
             chr1\tsource\texon\t100\t200\t.\t+\t.\texon_id \"exon1\"; gene_id \"gene1\"; gene_name \"GeneName\"; exon_number \"1\";\n",
            false,
        )
        .unwrap();
        assert_eq!(a.gene_ids, ["gene1"]);
        assert_eq!(a.gene_names, ["GeneName"]);
        let mut out = Vec::new();
        a.gfeat.get("chr1", 0).unwrap().query(99, 200, &mut out);
        assert_eq!(out, [0]);
        out.clear();
        a.gfeat.get("chr1", 0).unwrap().query(200, 300, &mut out);
        assert!(out.is_empty());
        a.efeat.get("chr1", 0).unwrap().query(0, 100, &mut out);
        assert_eq!(out, [0]);
    }

    #[test]
    fn malformed_gtf_fails() {
        // umite tests/test_umicount.py::test_parse_malformed_gtf
        let r = parse(
            "chr1\tsourcegene\t100\t200\t.\t+\t.\tgene_id \"gene1\"; gene_name \"GeneName\";\n\
             chr1\tsource\texon\t100\t200\t.\n+\t+\t.\texon_id \"exon1\";\n",
            false,
        );
        assert!(r.is_err());
    }

    #[test]
    fn missing_ids_and_strand_fail() {
        assert!(parse("c\ts\texon\t1\t5\t.\t+\t.\tgene_id \"g\";\n", false).is_err());
        assert!(parse("c\ts\tgene\t1\t5\t.\t+\t.\tgene_name \"g\";\n", false).is_err());
        assert!(parse("c\ts\tgene\t1\t5\t.\t.\t.\tgene_id \"g\";\n", true).is_err());
        assert!(parse("c\ts\tgene\t1\t5\t.\t.\t.\tgene_id \"g\";\n", false).is_ok());
    }

    #[test]
    fn gene_order_and_names() {
        let a = parse(
            "c\ts\texon\t1\t5\t.\t+\t.\texon_id \"e1\"; gene_id \"g2\";\n\
             c\ts\tgene\t1\t50\t.\t+\t.\tgene_id \"g1\";\n\
             c\ts\tgene\t1\t50\t.\t+\t.\tgene_id \"g2\"; gene_name \"Two\";\n\
             c\ts\ttranscript\t1\t50\t.\t+\t.\tgene_id \"g3\";\n",
            true,
        )
        .unwrap();
        let out: Vec<&str> = a.out_genes.iter().map(|&g| a.gene_ids[g as usize].as_str()).collect();
        assert_eq!(out, ["g1", "g2"]);
        assert_eq!(a.gene_names[a.out_genes[1] as usize], "Two");
        assert_eq!(a.gene_names[a.out_genes[0] as usize], "");
        assert!(a.gfeat.get("c", 1).unwrap().bounds.is_empty());
        assert!(a.gfeat.get("other", 0).is_none());
    }

    #[test]
    fn step_queries() {
        let sv = StepVec::build(vec![(0, 10, 1), (5, 15, 2), (20, 30, 3)]);
        let q = |s, e| {
            let mut v = Vec::new();
            sv.query(s, e, &mut v);
            v.sort();
            v.dedup();
            v
        };
        assert_eq!(q(0, 5), [1]);
        assert_eq!(q(9, 10), [1, 2]);
        assert_eq!(q(10, 20), [2]);
        assert_eq!(q(15, 20), Vec::<u32>::new());
        assert_eq!(q(29, 40), [3]);
        assert_eq!(q(30, 40), Vec::<u32>::new());
    }
}
