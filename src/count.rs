//! Counting one BAM: read-pair categories, gene assignment and UMI tallies,
//! following umite `parse_bam_and_count`.

use crate::bam::{BamReader, Rec};
use crate::gtf::{Annotation, Features};
use crate::names::{strnum_cmp, umi_of};
use crate::umi::{self, Umi, UmiMap};
use rustc_hash::{FxHashMap, FxHashSet};
use std::cmp::Ordering;
use std::hash::{BuildHasher, Hasher};

/// Read categories, in umite `ReadCategory.get_category_list()` order.
pub const UNIQUE: usize = 0;
pub const UNMAPPED: usize = 1;
pub const MULTIMAPPING: usize = 2;
pub const NO_FEATURE: usize = 3;
pub const AMBIGUOUS: usize = 4;
pub const CAT_NAMES: [&str; 5] = ["_unique", "_unmapped", "_multimapping", "_no_feature", "_ambiguous"];

/// Count columns.
pub const C_UE: usize = 0;
pub const C_UI: usize = 1;
pub const C_RE: usize = 2;
pub const C_RI: usize = 3;
pub const C_D: usize = 4;
pub const C_R: usize = 5;
pub const C_U: usize = 6;
pub const NCOL: usize = 7;
pub const COL_NAMES: [&str; NCOL] = ["UE", "UI", "RE", "RI", "D", "R", "U"];

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum StrandMode {
    No,
    Umi,
    Yes,
    Reverse,
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum MultiPrimary {
    Warn,
    Raise,
    Skip,
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum TieOrder {
    /// as umite on a `samtools sort -n` BAM, whatever the input order
    Name,
    /// first-seen order in the input, as umite on the same file
    Bam,
}

#[derive(Clone, Debug)]
pub struct Config {
    /// columns written out
    pub cols: Vec<usize>,
    pub combine_unspliced: bool,
    pub dedup: bool,
    pub min_mapq: u8,
    pub count_primary: bool,
    pub multi_primary: MultiPrimary,
    pub umi_correct: bool,
    pub count_ratio: i64,
    pub hamming: u32,
    pub stranded: StrandMode,
    pub tie_order: TieOrder,
}

impl Config {
    pub fn new(combine_unspliced: bool, dedup: bool) -> Config {
        let mut cols = if combine_unspliced { vec![C_U, C_R] } else { vec![C_UE, C_UI, C_RE, C_RI] };
        if dedup {
            cols.push(C_D);
        }
        Config {
            cols,
            combine_unspliced,
            dedup,
            min_mapq: 0,
            count_primary: false,
            multi_primary: MultiPrimary::Warn,
            umi_correct: false,
            count_ratio: 2,
            hamming: 1,
            stranded: StrandMode::No,
            tie_order: TieOrder::Name,
        }
    }
}

/// Per-BAM totals for the summary line.
#[derive(Default, Debug)]
pub struct Totals {
    pub total: u64,
    pub uncounted: u64,
    pub corrected: u64,
    pub cols: [u64; NCOL],
    /// read pairs on a contig absent from the GTF (counted as _unmapped)
    pub missing_contig: u64,
}

pub struct SampleResult {
    /// category counts [category][column]
    pub cats: [[u64; NCOL]; 5],
    /// counts of genes with any count, sorted by gene index
    pub genes: Vec<(u32, [u32; NCOL])>,
    pub totals: Totals,
    /// one message per read with several primary alignments
    pub warnings: Vec<String>,
}

/// HTSeq `pair_SAM_alignments` on one name group: (read1, read2) index pairs.
pub fn pair_bundle(recs: &[Rec], out: &mut Vec<(Option<usize>, Option<usize>)>) {
    out.clear();
    let mut list: Vec<usize> = (0..recs.len()).collect();
    while !list.is_empty() {
        let a1i = list.remove(0);
        let a1 = &recs[a1i];
        let mut found: Option<usize> = None;
        for (k, &a2i) in list.iter().enumerate() {
            let a2 = &recs[a2i];
            if a1.is_first() == a2.is_first() && a1.is_second() == a2.is_second() {
                continue;
            }
            if a1.aligned() != a2.mate_aligned() || a1.mate_aligned() != a2.aligned() {
                continue;
            }
            if !(a1.aligned() && a2.aligned()) {
                found = Some(k);
                break;
            }
            if a1.tid == a2.ntid && a1.pos == a2.npos && a2.tid == a1.ntid && a2.pos == a1.npos {
                found = Some(k);
                break;
            }
        }
        let a2i = found.map(|k| list.remove(k));
        if a1.is_first() {
            out.push((Some(a1i), a2i));
        } else {
            out.push((a2i, Some(a1i)));
        }
    }
}

/// The pair to count and its category: umite `set_alignment_category`.
#[derive(Debug, PartialEq, Eq)]
pub struct Track {
    pub r1: Option<usize>,
    pub r2: Option<usize>,
    pub category: usize,
    /// several primary alignments and --multiple_primary_action warn: the count
    /// of primary pairs (the first one is used; umite picks one at random)
    pub multi_primary: Option<usize>,
}

pub fn set_alignment_category(
    recs: &[Rec],
    pairs: &[(Option<usize>, Option<usize>)],
    cfg: &Config,
) -> Result<Track, String> {
    let ok = |i: Option<usize>| i.filter(|&j| recs[j].aligned() && recs[j].mapq >= cfg.min_mapq);
    let filt: Vec<(Option<usize>, Option<usize>)> =
        pairs.iter().map(|&(a, b)| (ok(a), ok(b))).filter(|(a, b)| a.is_some() || b.is_some()).collect();

    let mut rt = if filt.is_empty() || filt.iter().all(|(a, b)| a.is_none() || b.is_none()) {
        Track { r1: pairs[0].0, r2: pairs[0].1, category: UNMAPPED, multi_primary: None }
    } else if filt.len() > 1 {
        let (mut r1, mut r2) = filt[0];
        let mut category = UNIQUE;
        let mut multi_primary = None;
        if cfg.count_primary {
            let prim = |i: Option<usize>| i.filter(|&j| recs[j].primary());
            let mut primaries: Vec<(Option<usize>, Option<usize>)> =
                filt.iter().map(|&(a, b)| (prim(a), prim(b))).filter(|(a, b)| a.is_some() || b.is_some()).collect();
            if primaries.len() > 1 {
                match cfg.multi_primary {
                    MultiPrimary::Warn => {
                        multi_primary = Some(primaries.len());
                        primaries.truncate(1);
                    }
                    MultiPrimary::Raise => return Err("found multiple primary alignments".into()),
                    MultiPrimary::Skip => category = MULTIMAPPING,
                }
            }
            if primaries.is_empty() {
                category = MULTIMAPPING;
            } else {
                (r1, r2) = primaries[0];
            }
        } else {
            category = MULTIMAPPING;
        }
        Track { r1, r2, category, multi_primary }
    } else {
        Track { r1: filt[0].0, r2: filt[0].1, category: UNIQUE, multi_primary: None }
    };

    let al = |i: Option<usize>| i.is_some_and(|j| recs[j].aligned());
    if !al(rt.r1) || !al(rt.r2) {
        rt.category = UNMAPPED;
    }
    Ok(rt)
}

/// Aligned reference blocks (CIGAR M, =, X) of an alignment, half-open.
#[inline]
fn for_each_block(r: &Rec, mut f: impl FnMut(u32, u32)) {
    let mut pos = r.pos as i64;
    for &c in &r.cigar {
        let len = (c >> 4) as i64;
        match c & 0xf {
            0 | 7 | 8 => {
                if len > 0 {
                    f(pos as u32, (pos + len) as u32);
                }
                pos += len;
            }
            2 | 3 => pos += len, // D, N
            _ => {}
        }
    }
}

/// Genes overlapped by one alignment, each with the overlapped exons of that gene.
type Overlap = Vec<(u32, Vec<u32>)>;

#[derive(Default)]
struct Scratch {
    genes: Vec<u32>,
    exons: Vec<u32>,
}

/// umite `ReadTrack.find_overlap` for one mate. None when the contig has no
/// features (umite: KeyError, read pair counted as _unmapped).
fn mate_overlap(
    r: &Rec,
    chrom: &str,
    is_read2: bool,
    mode: StrandMode,
    ann: &Annotation,
    sc: &mut Scratch,
    olap: &mut Overlap,
) -> Option<()> {
    olap.clear();
    sc.genes.clear();
    sc.exons.clear();
    let (gf, ef): (&Features, &Features) = (&ann.gfeat, &ann.efeat);
    let own = if r.reverse() { 1 } else { 0 };
    let strands: &[usize] = match mode {
        StrandMode::No | StrandMode::Umi => {
            if gf.stranded {
                &[0, 1]
            } else {
                &[0]
            }
        }
        StrandMode::Yes | StrandMode::Reverse => {
            // the mate reading the antisense strand of the transcript is inverted
            let sense_is_read1 = mode != StrandMode::Reverse;
            let flip = is_read2 == sense_is_read1;
            if (own == 1) != flip { &[1] } else { &[0] }
        }
    };
    let mut missing = false;
    for_each_block(r, |s, e| {
        if missing {
            return;
        }
        for &st in strands {
            match (gf.get(chrom, st), ef.get(chrom, st)) {
                (Some(g), Some(x)) => {
                    g.query(s, e, &mut sc.genes);
                    x.query(s, e, &mut sc.exons);
                }
                _ => {
                    missing = true;
                    return;
                }
            }
        }
    });
    if missing {
        return None;
    }
    sc.genes.sort_unstable();
    sc.genes.dedup();
    sc.exons.sort_unstable();
    sc.exons.dedup();
    for &g in &sc.genes {
        olap.push((g, Vec::new()));
    }
    for &e in &sc.exons {
        let g = ann.exon_gene[e as usize];
        match olap.iter_mut().find(|(x, _)| *x == g) {
            Some((_, v)) => v.push(e),
            None => olap.push((g, vec![e])),
        }
    }
    Some(())
}

/// umite `ReadTrack.evaluate_overlap`: Ok((gene, has_exon)) or Err(category).
fn evaluate_overlap(o1: &Overlap, o2: &Overlap, ann: &Annotation) -> Result<(u32, bool), usize> {
    let exons_of = |o: &Overlap, g: u32| o.iter().find(|(x, _)| *x == g).map_or(0, |(_, v)| v.len());
    let pair_hit: Vec<u32> =
        o1.iter().filter(|(g, v)| !v.is_empty() && exons_of(o2, *g) > 0).map(|(g, _)| *g).collect();
    let (genes, exons): (Vec<u32>, Vec<u32>) = if !pair_hit.is_empty() {
        let mut ex = Vec::new();
        for &g in &pair_hit {
            for o in [o1, o2] {
                if let Some((_, v)) = o.iter().find(|(x, _)| *x == g) {
                    ex.extend_from_slice(v);
                }
            }
        }
        (pair_hit, ex)
    } else {
        let mut gs: Vec<u32> = o1.iter().chain(o2.iter()).map(|(g, _)| *g).collect();
        gs.sort_unstable();
        gs.dedup();
        (gs, o1.iter().chain(o2.iter()).flat_map(|(_, v)| v.iter().copied()).collect())
    };
    match genes.len() {
        0 => Err(NO_FEATURE),
        1 => Ok((genes[0], !exons.is_empty())),
        _ => {
            // several genes: count the one gene whose exons were hit, if unique
            let mut eg: Vec<u32> = exons.iter().map(|&e| ann.exon_gene[e as usize]).collect();
            eg.sort_unstable();
            eg.dedup();
            if eg.len() == 1 { Ok((eg[0], true)) } else { Err(AMBIGUOUS) }
        }
    }
}

/// Counts for one BAM, fed one name group (all alignments of a read pair) at a time.
pub struct Counter<'a> {
    ann: &'a Annotation,
    cfg: &'a Config,
    ref_names: Vec<String>,
    cats: [[u64; NCOL]; 5],
    gcounts: FxHashMap<u32, [u32; NCOL]>,
    /// gene -> [U or UI, UE]
    geneumis: FxHashMap<u32, [UmiMap; 2]>,
    /// TieOrder::Name: smallest read name (samtools order) per gene, slot and UMI
    first_names: FxHashMap<(u32, usize, Umi), Box<[u8]>>,
    tot: Totals,
    warnings: Vec<String>,
    pairs: Vec<(Option<usize>, Option<usize>)>,
    sc: Scratch,
    olap: [Overlap; 2],
}

impl<'a> Counter<'a> {
    pub fn new(ann: &'a Annotation, cfg: &'a Config, ref_names: Vec<String>) -> Counter<'a> {
        // HTSeq's pair_SAM_alignments yields one empty bundle before the first
        // read name; umite counts it as a read and as uncounted
        let tot = Totals { total: 1, uncounted: 1, ..Totals::default() };
        Counter {
            ann,
            cfg,
            ref_names,
            cats: [[0; NCOL]; 5],
            gcounts: FxHashMap::default(),
            geneumis: FxHashMap::default(),
            first_names: FxHashMap::default(),
            tot,
            warnings: Vec::new(),
            pairs: Vec::new(),
            sc: Scratch::default(),
            olap: [Vec::new(), Vec::new()],
        }
    }

    /// Count one read pair: every alignment carrying `name`.
    pub fn add(&mut self, recs: &[Rec], name: &[u8]) -> Result<(), String> {
        let (ann, cfg) = (self.ann, self.cfg);
        self.tot.total += 1;
        pair_bundle(recs, &mut self.pairs);
        let rt = set_alignment_category(recs, &self.pairs, cfg)
            .map_err(|e| format!("{e} for {}", String::from_utf8_lossy(name)))?;
        if let Some(n) = rt.multi_primary {
            self.warnings
                .push(format!("{n} primary alignments for {}, counting the first", String::from_utf8_lossy(name)));
        }
        let umi_s = umi_of(name);
        let mut category = rt.category;
        let mut gene: Option<(u32, bool)> = None;

        if let (Some(i1), Some(i2), UNIQUE) = (rt.r1, rt.r2, category) {
            let mode = match cfg.stranded {
                StrandMode::Umi if umi_s.is_some() => StrandMode::Yes,
                StrandMode::Umi => StrandMode::No,
                m => m,
            };
            let mut found = true;
            for (k, idx) in [i1, i2].into_iter().enumerate() {
                let r = &recs[idx];
                if r.cigar.is_empty() {
                    return Err(format!("aligned read {} has no CIGAR", String::from_utf8_lossy(name)));
                }
                let chrom = self.ref_names.get(r.tid as usize).ok_or_else(|| {
                    format!("read {} has reference index {} outside the header", String::from_utf8_lossy(name), r.tid)
                })?;
                if mate_overlap(r, chrom, k == 1, mode, ann, &mut self.sc, &mut self.olap[k]).is_none() {
                    self.tot.missing_contig += 1;
                    category = UNMAPPED;
                    found = false;
                    break;
                }
            }
            if found {
                match evaluate_overlap(&self.olap[0], &self.olap[1], ann) {
                    Ok(g) => gene = Some(g),
                    Err(c) => category = c,
                }
            }
        }

        let is_umi = umi_s.is_some();
        match gene {
            None => {
                let col = match (cfg.combine_unspliced, is_umi) {
                    (true, true) => C_U,
                    (true, false) => C_R,
                    (false, true) => C_UE,
                    (false, false) => C_RE,
                };
                self.cats[category][col] += 1;
                self.tot.uncounted += 1;
            }
            Some((g, has_exon)) => {
                if !ann.is_out[g as usize] {
                    // umite fails with a KeyError here too
                    return Err(format!(
                        "read {} is assigned to gene '{}', which has exons but no gene record in the GTF",
                        String::from_utf8_lossy(name),
                        ann.gene_ids[g as usize]
                    ));
                }
                if let Some(us) = umi_s {
                    let slot = if cfg.combine_unspliced || !has_exon { 0 } else { 1 };
                    let u = umi::pack(us).ok_or_else(|| {
                        format!(
                            "read {}: UMI '{}' is not supported (A/C/G/T/N only, at most {} bases)",
                            String::from_utf8_lossy(name),
                            String::from_utf8_lossy(us),
                            umi::MAX_UMI_LEN
                        )
                    })?;
                    *self.geneumis.entry(g).or_default()[slot].entry(u).or_insert(0) += 1;
                    if cfg.tie_order == TieOrder::Name {
                        match self.first_names.entry((g, slot, u)) {
                            std::collections::hash_map::Entry::Vacant(v) => {
                                v.insert(name.into());
                            }
                            std::collections::hash_map::Entry::Occupied(mut o) => {
                                if strnum_cmp(name, o.get()) == Ordering::Less {
                                    o.insert(name.into());
                                }
                            }
                        }
                    }
                } else {
                    let col = match (cfg.combine_unspliced, has_exon) {
                        (true, _) => C_R,
                        (false, true) => C_RE,
                        (false, false) => C_RI,
                    };
                    self.gcounts.entry(g).or_insert([0; NCOL])[col] += 1;
                }
            }
        }
        Ok(())
    }

    /// Deduplicate or correct the UMIs and return the counts.
    pub fn finish(mut self) -> Result<SampleResult, String> {
        let cfg = self.cfg;
        if cfg.tie_order == TieOrder::Name {
            // map order := order in a name-sorted BAM; the stable count sort keeps it for ties
            let first = &self.first_names;
            for (g, maps) in self.geneumis.iter_mut() {
                for (slot, m) in maps.iter_mut().enumerate() {
                    m.sort_by(|a, _, b, _| strnum_cmp(&first[&(*g, slot, *a)], &first[&(*g, slot, *b)]));
                }
            }
        }
        self.first_names = FxHashMap::default();
        let slots: &[(usize, usize)] = if cfg.combine_unspliced { &[(0, C_U)] } else { &[(0, C_UI), (1, C_UE)] };
        for (g, maps) in self.geneumis.iter() {
            let e = self.gcounts.entry(*g).or_insert([0; NCOL]);
            let mut dup = 0u64;
            for &(slot, col) in slots {
                let m = &maps[slot];
                let (n, reads) = if cfg.umi_correct {
                    let c = umi::correct(m, cfg.count_ratio, cfg.hamming)
                        .map_err(|err| format!("gene {}: {err}", self.ann.gene_ids[*g as usize]))?;
                    self.tot.corrected += c.absorbed;
                    (c.umis, c.reads)
                } else {
                    (m.len() as u64, m.values().map(|&c| c as u64).sum())
                };
                if cfg.dedup {
                    e[col] = n as u32;
                    dup += reads - n;
                } else {
                    e[col] = reads as u32;
                }
            }
            if cfg.dedup {
                e[C_D] = dup as u32;
            }
        }
        let mut genes: Vec<(u32, [u32; NCOL])> = self.gcounts.into_iter().collect();
        genes.sort_unstable_by_key(|x| x.0);
        for (g, c) in &genes {
            if self.ann.is_out[*g as usize] {
                for &col in &cfg.cols {
                    self.tot.cols[col] += c[col] as u64;
                }
            }
        }
        Ok(SampleResult { cats: self.cats, genes, totals: self.tot, warnings: self.warnings })
    }
}

/// Two independent 64-bit hashes of a read name, to tell whether it was seen before.
fn name_key(name: &[u8]) -> u128 {
    let mut a = std::hash::BuildHasherDefault::<std::collections::hash_map::DefaultHasher>::default().build_hasher();
    a.write(name);
    let mut b = rustc_hash::FxBuildHasher.build_hasher();
    b.write(name);
    b.write_u64(0x9e37_79b9_7f4a_7c15);
    ((a.finish() as u128) << 64) | b.finish() as u128
}

/// Count one BAM. Its alignments must be grouped by read name, as STAR writes
/// them and `samtools sort -n` leaves them.
pub fn process_bam(path: &str, ann: &Annotation, cfg: &Config) -> Result<SampleResult, String> {
    let mut rdr = BamReader::open(path).map_err(|e| e.to_string())?;
    let mut counter = Counter::new(ann, cfg, rdr.ref_names.clone());
    let mut seen: FxHashSet<u128> = FxHashSet::default();
    let mut recs: Vec<Rec> = Vec::new();
    let mut nrec = 0usize;
    let mut cur_name: Vec<u8> = Vec::new();
    let mut name: Vec<u8> = Vec::new();
    let mut tmp = Rec::default();
    loop {
        let got = rdr.next(&mut tmp, &mut name).map_err(|e| e.to_string())?;
        if got {
            if !tmp.paired() {
                return Err(format!(
                    "read {} is not paired: umicount needs paired-end alignments",
                    String::from_utf8_lossy(&name)
                ));
            }
            if tmp.is_first() == tmp.is_second() {
                return Err(format!("read {} is neither or both of read 1 and read 2", String::from_utf8_lossy(&name)));
            }
        }
        if !got || name != cur_name {
            if nrec > 0 {
                if !seen.insert(name_key(&cur_name)) {
                    return Err(format!(
                        "read {} appears in more than one place: alignments must be grouped by read name \
                         (STAR's unsorted output, or samtools sort -n)",
                        String::from_utf8_lossy(&cur_name)
                    ));
                }
                counter.add(&recs[..nrec], &cur_name)?;
            }
            if !got {
                break;
            }
            std::mem::swap(&mut cur_name, &mut name);
            nrec = 0;
        }
        if nrec == recs.len() {
            recs.push(Rec::default());
        }
        std::mem::swap(&mut recs[nrec], &mut tmp);
        nrec += 1;
    }
    counter.finish()
}

#[cfg(test)]
mod tests {
    //! Ports of the read-level tests in umite tests/test_umicount.py. HTSeq
    //! intervals become BAM records; GTF records replace the hand-built arrays.
    //! UMIs are A/C/G/T here (umite's tests use names like `read1_UMI1`).
    use super::*;
    use crate::gtf::parse_gtf_reader;

    const M: u32 = 0;
    const N: u32 = 3;

    /// one mate: (flag, pos, cigar[(len, op)]), on chr1 (tid 0), mate at `mpos`
    fn rec(flag: u16, pos: i32, cigar: &[(u32, u32)], mpos: i32) -> Rec {
        Rec {
            flag,
            tid: 0,
            pos,
            mapq: 255,
            ntid: 0,
            npos: mpos,
            cigar: cigar.iter().map(|&(l, op)| l << 4 | op).collect(),
        }
    }

    /// a properly paired pair: read 1 forward at p1, read 2 reverse at p2
    fn pair(p1: i32, len1: u32, p2: i32, len2: u32, secondary: bool) -> [Rec; 2] {
        let s = if secondary { 0x100 } else { 0 };
        [rec(0x1 | 0x2 | 0x20 | 0x40 | s, p1, &[(len1, M)], p2), rec(0x1 | 0x2 | 0x10 | 0x80 | s, p2, &[(len2, M)], p1)]
    }

    fn ann(gtf: &str, stranded: bool) -> Annotation {
        parse_gtf_reader(gtf.as_bytes(), stranded).unwrap()
    }

    fn gene_count(r: &SampleResult, ann: &Annotation, gene: &str, col: usize) -> u32 {
        let g = ann.gene_ids.iter().position(|x| x == gene).unwrap() as u32;
        r.genes.iter().find(|x| x.0 == g).map_or(0, |x| x.1[col])
    }

    fn count(ann: &Annotation, cfg: &Config, bundles: &[(&str, Vec<Rec>)]) -> SampleResult {
        let mut c = Counter::new(ann, cfg, vec!["chr1".into()]);
        for (name, recs) in bundles {
            c.add(recs, name.as_bytes()).unwrap();
        }
        c.finish().unwrap()
    }

    fn g(id: &str, start: u32, end: u32, strand: char) -> String {
        format!("chr1\tt\tgene\t{start}\t{end}\t.\t{strand}\t.\tgene_id \"{id}\"; gene_name \"N{id}\";\n")
    }
    fn e(id: &str, gene: &str, start: u32, end: u32, strand: char) -> String {
        format!("chr1\tt\texon\t{start}\t{end}\t.\t{strand}\t.\texon_id \"{id}\"; gene_id \"{gene}\";\n")
    }

    #[test]
    fn read_at_exon_boundary() {
        // HTSeq interval [100, 200) on an exon spanning exactly that
        let a = ann(&(g("gene1", 101, 200, '+') + &e("exon1", "gene1", 101, 200, '+')), false);
        let cfg = Config::new(false, true);
        let r = count(&a, &cfg, &[("readboundary", pair(100, 100, 100, 100, false).to_vec())]);
        assert_eq!(gene_count(&r, &a, "gene1", C_RE), 1);
    }

    #[test]
    fn read_wrong_strand() {
        // gene on +; read 1 on the minus strand, read 2 on plus
        let a = ann(&(g("gene1", 101, 200, '+') + &e("exon1", "gene1", 101, 200, '+')), true);
        let r1 = rec(0x1 | 0x2 | 0x10 | 0x40, 100, &[(100, M)], 100);
        let r2 = rec(0x1 | 0x2 | 0x20 | 0x80, 100, &[(100, M)], 100);
        let bundle = vec![r1, r2];
        for (mode, umi_cat_col, want_gene) in
            [(StrandMode::No, C_UE, true), (StrandMode::Yes, C_UE, false), (StrandMode::Umi, C_UE, false)]
        {
            let mut cfg = Config::new(false, true);
            cfg.stranded = mode;
            let r = count(&a, &cfg, &[("read_strand_ACGTACGT", bundle.clone())]);
            if want_gene {
                assert_eq!(gene_count(&r, &a, "gene1", C_UE), 1, "{mode:?}");
            } else {
                assert_eq!(r.cats[NO_FEATURE][umi_cat_col], 1, "{mode:?}");
            }
        }
        // the same pair on the right strand is counted under every mode
        let right = pair(100, 100, 100, 100, false).to_vec();
        for mode in [StrandMode::No, StrandMode::Yes, StrandMode::Umi] {
            let mut cfg = Config::new(false, true);
            cfg.stranded = mode;
            let r = count(&a, &cfg, &[("read_strand_ACGTACGT", right.clone())]);
            assert_eq!(gene_count(&r, &a, "gene1", C_UE), 1, "{mode:?}");
        }
        // reverse: read 2 is sense, so the wrong-strand pair above is counted
        let mut cfg = Config::new(false, true);
        cfg.stranded = StrandMode::Reverse;
        let r = count(&a, &cfg, &[("read_strand_ACGTACGT", bundle)]);
        assert_eq!(gene_count(&r, &a, "gene1", C_UE), 1);
    }

    #[test]
    fn spliced_read_skips_intron() {
        let gtf = g("gene1", 1001, 1540, '+')
            + &e("exon1", "gene1", 1001, 1020, '+')
            + &e("exon2", "gene1", 1521, 1540, '+')
            + &g("gene2", 1201, 1300, '+')
            + &e("exon3", "gene2", 1201, 1300, '+');
        let a = ann(&gtf, true);
        let sp = [(20, M), (500, N), (20, M)];
        let bundle = vec![rec(0x1 | 0x2 | 0x20 | 0x40, 1000, &sp, 1000), rec(0x1 | 0x2 | 0x10 | 0x80, 1000, &sp, 1000)];
        let r = count(&a, &Config::new(false, true), &[("spliced_ACGTACGT", bundle)]);
        assert_eq!(gene_count(&r, &a, "gene1", C_UE), 1);
        assert_eq!(gene_count(&r, &a, "gene2", C_UE), 0);
    }

    #[test]
    fn overlap_rules() {
        let cfg = Config::new(false, true);
        // no feature (umite's workers see the GTF arrays without HTSeq's 'auto'
        // mode, so the contig needs an exon too, or the read is _unmapped)
        let a = ann(&(g("gene1", 1, 50, '+') + &e("g1exon1", "gene1", 1, 50, '+')), false);
        let r = count(&a, &cfg, &[("readnofeat_ACGT", pair(300, 100, 300, 100, false).to_vec())]);
        assert_eq!(r.cats[NO_FEATURE][C_UE], 1);

        // two genes, exons of both hit: ambiguous
        let gtf = g("gene1", 151, 250, '+')
            + &g("gene2", 151, 250, '+')
            + &e("g1exon1", "gene1", 151, 250, '+')
            + &e("g2exon1", "gene2", 151, 250, '+');
        let a = ann(&gtf, false);
        let r = count(&a, &cfg, &[("readambiguous", pair(150, 100, 150, 100, false).to_vec())]);
        assert_eq!(r.cats[AMBIGUOUS][C_RE], 1);

        // two genes, exons of one only: that gene
        let gtf = g("gene1", 151, 250, '+')
            + &g("gene2", 151, 250, '+')
            + &e("g1exon1", "gene1", 151, 250, '+')
            + &e("g1exon2", "gene1", 151, 250, '+');
        let a = ann(&gtf, false);
        let r = count(&a, &cfg, &[("readmultisingle", pair(150, 100, 150, 100, false).to_vec())]);
        assert_eq!(gene_count(&r, &a, "gene1", C_RE), 1);

        // consensus: both mates in gene1 exons beats gene2 with one exon hit
        let gtf = g("gene1", 1, 200, '+')
            + &g("gene2", 1, 200, '+')
            + &e("g1exon1", "gene1", 1, 50, '+')
            + &e("g1exon2", "gene1", 151, 200, '+')
            + &e("g2exon1", "gene2", 1, 50, '+');
        let a = ann(&gtf, false);
        let r = count(&a, &cfg, &[("read1_ACGT", pair(0, 50, 150, 50, false).to_vec())]);
        assert_eq!(gene_count(&r, &a, "gene1", C_UE), 1);
        // one mate in an exon of both genes, the other intergenic-in-gene: ambiguous
        let r = count(&a, &cfg, &[("read2_ACGT", pair(0, 50, 51, 98, false).to_vec())]);
        assert_eq!(r.cats[AMBIGUOUS][C_UE], 1);
    }

    #[test]
    fn parse_bam_and_count_simple() {
        // umite test_parse_bam_and_count_simple; gene1 [100,400), exons [100,200) and [300,400)
        let gtf =
            g("gene1", 101, 400, '+') + &e("g1exon1", "gene1", 101, 200, '+') + &e("g1exon2", "gene1", 301, 400, '+');
        let a = ann(&gtf, false);
        let mut cfg = Config::new(false, true);
        cfg.count_primary = true;
        let mut b4 = pair(100, 300, 100, 300, false).to_vec();
        b4[1].flag |= 0x4; // read 2 unmapped
        b4[0].flag |= 0x8;
        let mut b5 = pair(100, 100, 100, 100, true).to_vec();
        b5.extend(pair(300, 100, 300, 100, true));
        let mut b7 = pair(100, 100, 100, 100, false).to_vec();
        b7.extend(pair(300, 100, 300, 100, true));
        let r = count(
            &a,
            &cfg,
            &[
                ("read1_AAAA", pair(100, 300, 100, 300, false).to_vec()),
                ("read2", pair(100, 100, 100, 100, false).to_vec()),
                ("read3", pair(220, 60, 220, 60, false).to_vec()),
                ("read4_CCCC", b4),
                ("read5", b5),
                ("read1_AAAA", pair(100, 300, 100, 300, false).to_vec()),
                ("read6", b7),
            ],
        );
        assert_eq!(gene_count(&r, &a, "gene1", C_UE), 1);
        assert_eq!(gene_count(&r, &a, "gene1", C_D), 1);
        assert_eq!(gene_count(&r, &a, "gene1", C_RE), 2);
        assert_eq!(gene_count(&r, &a, "gene1", C_RI), 1);
        assert_eq!(r.cats[UNMAPPED][C_UE], 1);
        assert_eq!(r.cats[MULTIMAPPING][C_RE], 1);
        assert_eq!(r.totals.total, 8);
    }

    #[test]
    fn parse_bam_and_count_complex() {
        let gtf = g("gene1", 101, 200, '+')
            + &e("g1exon1", "gene1", 101, 150, '+')
            + &e("g1exon2", "gene1", 161, 180, '+')
            + &g("gene2", 251, 350, '+');
        let a = ann(&gtf, false);
        let cfg = Config::new(false, true);
        let r = count(
            &a,
            &cfg,
            &[
                ("read1_AAAA", pair(100, 100, 100, 100, false).to_vec()),
                ("read2_CCCC", pair(250, 100, 250, 100, false).to_vec()),
                ("readAmb", pair(190, 70, 190, 70, false).to_vec()),
                ("read1_AAAA", pair(100, 100, 100, 100, false).to_vec()),
            ],
        );
        assert_eq!(gene_count(&r, &a, "gene1", C_UE), 1);
        assert_eq!(gene_count(&r, &a, "gene1", C_D), 1);
        assert_eq!(gene_count(&r, &a, "gene2", C_UI), 1);
        assert_eq!(r.cats[AMBIGUOUS][C_RE], 1);
    }

    #[test]
    fn umi_deduplication() {
        let gtf = g("gene1", 101, 200, '+')
            + &e("g1exon1", "gene1", 101, 200, '+')
            + &g("gene2", 251, 350, '+')
            + &e("g2exon1", "gene2", 251, 350, '+');
        let a = ann(&gtf, false);
        let cfg = Config::new(false, true);
        let r = count(
            &a,
            &cfg,
            &[
                ("read1_AAAA", pair(100, 100, 100, 100, false).to_vec()),
                ("read2_AAAA", pair(250, 100, 250, 100, false).to_vec()),
                ("read1_AAAA", pair(120, 100, 120, 100, false).to_vec()),
                ("read1_CCCC", pair(100, 100, 100, 100, false).to_vec()),
            ],
        );
        assert_eq!(gene_count(&r, &a, "gene1", C_UE), 2);
        assert_eq!(gene_count(&r, &a, "gene2", C_UE), 1);
        assert_eq!(gene_count(&r, &a, "gene1", C_D), 1);
    }

    #[test]
    fn multiple_primaries() {
        let gtf = g("gene1", 101, 400, '+') + &e("g1exon1", "gene1", 101, 400, '+');
        let a = ann(&gtf, false);
        let mut b = pair(100, 100, 100, 100, false).to_vec();
        b.extend(pair(300, 100, 300, 100, false));
        for (action, gene, multi, warned) in [(MultiPrimary::Warn, 1, 0, 1), (MultiPrimary::Skip, 0, 1, 0)] {
            let mut cfg = Config::new(true, true);
            cfg.count_primary = true;
            cfg.multi_primary = action;
            let r = count(&a, &cfg, &[("r_ACGT", b.clone())]);
            assert_eq!(gene_count(&r, &a, "gene1", C_U), gene, "{action:?}");
            assert_eq!(r.cats[MULTIMAPPING][C_U], multi, "{action:?}");
            assert_eq!(r.warnings.len(), warned, "{action:?}");
        }
        let mut cfg = Config::new(true, true);
        cfg.count_primary = true;
        cfg.multi_primary = MultiPrimary::Raise;
        let mut c = Counter::new(&a, &cfg, vec!["chr1".into()]);
        assert!(c.add(&b, b"r_ACGT").is_err());
    }

    #[test]
    fn min_mapq_and_missing_contig() {
        let gtf = g("gene1", 101, 400, '+') + &e("g1exon1", "gene1", 101, 400, '+');
        let a = ann(&gtf, false);
        let mut cfg = Config::new(true, true);
        cfg.min_mapq = 10;
        let mut low = pair(100, 100, 100, 100, false).to_vec();
        low[0].mapq = 3;
        let mut c = Counter::new(&a, &cfg, vec!["chr1".into(), "chrUn".into()]);
        c.add(&low, b"low_ACGT").unwrap();
        let mut other = pair(100, 100, 100, 100, false).to_vec();
        for r in &mut other {
            r.tid = 1;
            r.ntid = 1;
        }
        c.add(&other, b"other_ACGT").unwrap();
        let r = c.finish().unwrap();
        assert_eq!(r.cats[UNMAPPED][C_U], 2);
        assert_eq!(r.totals.missing_contig, 1);
    }

    #[test]
    fn tie_order_follows_names() {
        // AAAA, AATT and AAAT have one read each. Whichever of AAAA and AAAT is
        // seeded first decides the result: AAAT absorbs both others (U = 1),
        // AAAA absorbs only AAAT and leaves AATT (U = 2).
        let gtf = g("gene1", 101, 400, '+') + &e("g1exon1", "gene1", 101, 400, '+');
        let a = ann(&gtf, false);
        let p = pair(100, 100, 100, 100, false).to_vec();
        // input order AAAA, AATT, AAAT; natural name order r:9 (AAAT) < r:10 < r:11;
        // ASCII order would be r:10 < r:11 < r:9
        let bundles = [("r:10_AAAA", p.clone()), ("r:11_AATT", p.clone()), ("r:9_AAAT", p)];
        for (tie, want_u) in [(TieOrder::Name, 1), (TieOrder::Bam, 2)] {
            let mut cfg = Config::new(true, true);
            cfg.umi_correct = true;
            cfg.tie_order = tie;
            let r = count(&a, &cfg, &bundles);
            assert_eq!(gene_count(&r, &a, "gene1", C_U), want_u, "{tie:?}");
            assert_eq!(gene_count(&r, &a, "gene1", C_D), 3 - want_u, "{tie:?}");
        }
    }
}
