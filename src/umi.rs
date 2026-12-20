//! UMIs packed into integers, and umite's gene-wise UMI correction.

use indexmap::IndexMap;
use rustc_hash::{FxBuildHasher, FxHashMap};

/// A UMI packed 3 bits per base (A, C, G, T, N), up to 40 bases, with its
/// length in the top byte.
pub type Umi = u128;
/// UMI -> read count, in first-seen order (the order ties are broken in).
pub type UmiMap = IndexMap<Umi, u32, FxBuildHasher>;

const UMI_BITS: u32 = 120;
const UMI_PAYLOAD: u128 = (1u128 << UMI_BITS) - 1;
pub const MAX_UMI_LEN: usize = 40;

const fn group_mask() -> u128 {
    let mut m: u128 = 0;
    let mut i = 0;
    while i < UMI_BITS {
        m |= 1u128 << i;
        i += 3;
    }
    m
}
const GROUP_MASK: u128 = group_mask();

/// None for an empty UMI, one longer than 40 bases, or a base other than A/C/G/T/N.
pub fn pack(s: &[u8]) -> Option<Umi> {
    if s.is_empty() || s.len() > MAX_UMI_LEN {
        return None;
    }
    let mut v: u128 = 0;
    for &c in s {
        let code = match c {
            b'A' => 1,
            b'C' => 2,
            b'G' => 3,
            b'T' => 4,
            b'N' => 5,
            _ => return None,
        };
        v = (v << 3) | code;
    }
    Some(v | ((s.len() as u128) << UMI_BITS))
}

pub fn unpack(u: Umi) -> String {
    let len = (u >> UMI_BITS) as usize;
    (0..len)
        .rev()
        .map(|i| match (u >> (3 * i)) & 7 {
            1 => 'A',
            2 => 'C',
            3 => 'G',
            4 => 'T',
            _ => 'N',
        })
        .collect()
}

#[inline]
fn len_of(u: Umi) -> u32 {
    (u >> UMI_BITS) as u32
}

/// Hamming distance of two UMIs of the same length.
#[inline]
pub fn hamming(a: Umi, b: Umi) -> u32 {
    let x = (a ^ b) & UMI_PAYLOAD;
    ((x | (x >> 1) | (x >> 2)) & GROUP_MASK).count_ones()
}

/// Outcome of correcting one gene's UMIs.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Corrected {
    /// UMIs left after merging
    pub umis: u64,
    /// reads over all UMIs (unchanged by merging)
    pub reads: u64,
    /// reads of the UMIs that were merged into another
    pub absorbed: u64,
}

/// umite `umi_correction`: walk UMIs by count, highest first (ties in map order);
/// each UMI not yet merged becomes a seed and absorbs every UMI within
/// `hamming_threshold` whose count c satisfies `ratio * c - 1 <= seed count`.
/// No chaining: an absorbed UMI never absorbs others.
pub fn correct(umis: &UmiMap, ratio: i64, hamming_threshold: u32) -> Result<Corrected, String> {
    let n = umis.len();
    let Some(&first) = umis.keys().next() else {
        return Ok(Corrected::default());
    };
    let len = len_of(first);
    if umis.keys().any(|&u| len_of(u) != len) {
        // umite fails here too (rapidfuzz Hamming on unequal lengths)
        return Err("UMIs of different lengths in one gene".into());
    }
    // neighbours to enumerate: sum over k <= t of C(len, k) * 4^k; use the
    // pairwise scan when that is not smaller than the number of UMIs
    let mut nb: u64 = 0;
    let mut term: u64 = 1;
    for k in 0..hamming_threshold.min(len) {
        term = term.saturating_mul(((len - k) as u64) * 4) / (k as u64 + 1);
        nb = nb.saturating_add(term);
    }
    if hamming_threshold == 0 || nb >= n as u64 {
        Ok(correct_pairwise(umis, ratio, hamming_threshold))
    } else {
        Ok(correct_neighbours(umis, ratio, hamming_threshold))
    }
}

fn sorted_by_count(umis: &UmiMap) -> Vec<(Umi, u32)> {
    let mut v: Vec<(Umi, u32)> = umis.iter().map(|(&u, &c)| (u, c)).collect();
    // stable, like Python's sorted(..., reverse=True): ties keep map order
    v.sort_by_key(|x| std::cmp::Reverse(x.1));
    v
}

/// The original algorithm: compare each seed with every remaining UMI. O(n^2).
pub fn correct_pairwise(umis: &UmiMap, ratio: i64, ham: u32) -> Corrected {
    let v = sorted_by_count(umis);
    let n = v.len();
    let mut alive = vec![true; n];
    let mut out = Corrected::default();
    let mut tail = n; // one past the last alive index
    for head in 0..n {
        if !alive[head] {
            continue;
        }
        let (seed, seed_count) = v[head];
        alive[head] = false;
        out.umis += 1;
        out.reads += seed_count as u64;
        while tail > head + 1 && !alive[tail - 1] {
            tail -= 1;
        }
        // umite scans from the lowest count upwards and stops at the first UMI
        // too large to merge; everything above it is larger still
        let mut i = tail;
        while i > head + 1 {
            i -= 1;
            if !alive[i] {
                continue;
            }
            let (cand, cc) = v[i];
            if ratio * (cc as i64) - 1 > seed_count as i64 {
                break;
            }
            if hamming(seed, cand) <= ham {
                out.reads += cc as u64;
                out.absorbed += cc as u64;
                alive[i] = false;
            }
        }
    }
    out
}

/// Same result as `correct_pairwise`, but looks up the seed's Hamming neighbours
/// instead of scanning. Valid because every candidate is tested independently
/// against the same seed, and the count-ratio stop selects exactly the alive UMIs
/// with `ratio * count - 1 <= seed count`.
pub fn correct_neighbours(umis: &UmiMap, ratio: i64, ham: u32) -> Corrected {
    let v = sorted_by_count(umis);
    let n = v.len();
    let len = len_of(v[0].0);
    let pos: FxHashMap<Umi, u32> = v.iter().enumerate().map(|(i, x)| (x.0, i as u32)).collect();
    let mut alive = vec![true; n];
    let mut out = Corrected::default();
    let mut stack: Vec<(Umi, u32, u32)> = Vec::new(); // (umi, next position to change, depth)
    for head in 0..n {
        if !alive[head] {
            continue;
        }
        alive[head] = false;
        let (seed, seed_count) = v[head];
        out.umis += 1;
        out.reads += seed_count as u64;
        // every sequence within distance `ham` of the seed, each exactly once
        stack.clear();
        stack.push((seed, 0, 0));
        while let Some((u, from, depth)) = stack.pop() {
            for p in from..len {
                let shift = 3 * p;
                let orig = (seed >> shift) & 7;
                for code in 1..=5u128 {
                    if code == orig {
                        continue;
                    }
                    let w = (u & !(7u128 << shift)) | (code << shift);
                    if let Some(&j) = pos.get(&w) {
                        let j = j as usize;
                        if alive[j] && ratio * (v[j].1 as i64) - 1 <= seed_count as i64 {
                            alive[j] = false;
                            out.reads += v[j].1 as u64;
                            out.absorbed += v[j].1 as u64;
                        }
                    }
                    if depth + 1 < ham {
                        stack.push((w, p + 1, depth + 1));
                    }
                }
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn map(items: &[(&str, u32)]) -> UmiMap {
        items.iter().map(|&(s, c)| (pack(s.as_bytes()).unwrap(), c)).collect()
    }

    fn reads(items: &[(&str, u32)]) -> u64 {
        items.iter().map(|x| x.1 as u64).sum()
    }

    fn check(items: &[(&str, u32)], ratio: i64, want_umis: u64, want_absorbed: u64) {
        let r = correct(&map(items), ratio, 1).unwrap();
        assert_eq!(r, Corrected { umis: want_umis, reads: reads(items), absorbed: want_absorbed }, "{items:?}");
    }

    // Cases from umite tests/test_umicount_umi_correction.py. umite returns the
    // corrected dict; here its size, total and the reads merged away.
    #[test]
    fn empty() {
        assert_eq!(correct(&UmiMap::default(), 2, 1).unwrap(), Corrected::default());
    }

    #[test]
    fn length_mismatch_fails() {
        assert!(correct(&map(&[("AAAA", 10), ("AAA", 1)]), 2, 1).is_err());
    }

    #[test]
    fn single_and_no_merge() {
        check(&[("AAAA", 10)], 2, 1, 0);
        check(&[("AAAA", 10), ("CCCC", 5)], 2, 2, 0);
    }

    #[test]
    fn basic_and_multiple_merges() {
        check(&[("AAAA", 20), ("AAAT", 5)], 2, 1, 5);
        check(&[("AAAA", 20), ("AAAT", 5), ("AACA", 7), ("AATA", 3), ("CCCC", 15)], 2, 2, 15);
    }

    #[test]
    fn count_ratio_threshold() {
        let items = [("AAAA", 20), ("ATAA", 10), ("AATA", 5)];
        check(&items, 2, 1, 15); // {'AAAA': 35}
        check(&items, 3, 2, 5); // {'AAAA': 25, 'ATAA': 10}
    }

    #[test]
    fn no_chain_merging() {
        // {'TTTT': 10, 'AAAA': 25, 'AATT': 2}
        check(&[("AAAA", 20), ("AAAT", 5), ("AATT", 2), ("TTTT", 10)], 2, 3, 5);
    }

    #[test]
    fn pack_roundtrip_and_hamming() {
        let a = pack(b"ACGTNACGTN").unwrap();
        assert_eq!(unpack(a), "ACGTNACGTN");
        assert_eq!(hamming(a, pack(b"ACGTNACGTA").unwrap()), 1);
        assert_eq!(hamming(a, pack(b"TCGTNACGTA").unwrap()), 2);
        assert!(pack(b"ACGU").is_none());
        assert!(pack(b"").is_none());
        assert!(pack(&[b'A'; 41]).is_none());
        assert!(pack(&[b'A'; 40]).is_some());
    }

    /// small deterministic generator, so the test needs no extra crate
    struct Lcg(u64);
    impl Lcg {
        fn next(&mut self) -> u64 {
            self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            self.0 >> 33
        }
        fn below(&mut self, n: u64) -> u64 {
            self.next() % n
        }
    }

    /// Neighbour lookup must equal the pairwise scan: clustered UMIs, many ties,
    /// all thresholds and ratios, several alphabets and lengths.
    #[test]
    fn neighbours_match_pairwise() {
        let mut rng = Lcg(12345);
        let counts = [1u32, 1, 1, 2, 2, 3, 5, 10, 50, 300];
        let mut fast_used = 0;
        for case in 0..3000 {
            let alphabet: &[u8] = match case % 3 {
                0 => b"ACGT",
                1 => b"ACGTN",
                _ => b"AC",
            };
            let len = 2 + rng.below(10) as usize;
            let n = 1 + rng.below(400) as usize;
            let centers: Vec<Vec<u8>> = (0..(n / 20).max(1))
                .map(|_| (0..len).map(|_| alphabet[rng.below(alphabet.len() as u64) as usize]).collect())
                .collect();
            let mut m = UmiMap::default();
            for _ in 0..20 * n {
                if m.len() >= n {
                    break;
                }
                let mut u = centers[rng.below(centers.len() as u64) as usize].clone();
                for _ in 0..[0, 1, 1, 2, 3][rng.below(5) as usize] {
                    u[rng.below(len as u64) as usize] = alphabet[rng.below(alphabet.len() as u64) as usize];
                }
                let c = counts[rng.below(counts.len() as u64) as usize];
                m.entry(pack(&u).unwrap()).or_insert(c);
            }
            let ham = 1 + (case % 3) as u32;
            let ratio = [0i64, 1, 2, 3, 5][case % 5];
            let want = correct_pairwise(&m, ratio, ham);
            assert_eq!(correct_neighbours(&m, ratio, ham), want, "case {case}");
            assert_eq!(correct(&m, ratio, ham).unwrap(), want, "case {case}");
            fast_used += 1;
        }
        assert_eq!(fast_used, 3000);
    }
}
