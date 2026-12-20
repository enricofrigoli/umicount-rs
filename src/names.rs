//! Read-name helpers: the UMI suffix and samtools' natural name order.

use std::cmp::Ordering;

/// UMI of a read name, as umite takes it: `name.rsplit('_', 1)`, the part after
/// the last `_`, or None when there is no `_` or nothing follows it.
pub fn umi_of(name: &[u8]) -> Option<&[u8]> {
    let p = name.iter().rposition(|&c| c == b'_')?;
    let u = &name[p + 1..];
    if u.is_empty() { None } else { Some(u) }
}

/// Port of samtools `strnum_cmp` (bam_sort.c, samtools 1.23.1): the natural order
/// `samtools sort -n` uses. Runs of digits compare as numbers (leading zeros
/// ignored), everything else byte by byte.
pub fn strnum_cmp(a: &[u8], b: &[u8]) -> Ordering {
    // the C code walks NUL-terminated strings; past the end reads as 0 here
    let at = |s: &[u8], i: usize| -> u8 { if i < s.len() { s[i] } else { 0 } };
    let dig = |c: u8| c.is_ascii_digit();
    let (mut i, mut j) = (0usize, 0usize);
    while at(a, i) != 0 && at(b, j) != 0 {
        let (ca, cb) = (at(a, i), at(b, j));
        if !dig(ca) || !dig(cb) {
            if ca != cb {
                return ca.cmp(&cb);
            }
            i += 1;
            j += 1;
        } else {
            while at(a, i) == b'0' {
                i += 1;
            }
            while at(b, j) == b'0' {
                j += 1;
            }
            while dig(at(a, i)) && at(a, i) == at(b, j) {
                i += 1;
                j += 1;
            }
            let diff = (at(a, i) as i32) - (at(b, j) as i32);
            while dig(at(a, i)) && dig(at(b, j)) {
                i += 1;
                j += 1;
            }
            if dig(at(a, i)) {
                return Ordering::Greater;
            } else if dig(at(b, j)) {
                return Ordering::Less;
            } else if diff != 0 {
                return diff.cmp(&0);
            }
        }
    }
    if at(a, i) != 0 {
        Ordering::Greater
    } else if at(b, j) != 0 {
        Ordering::Less
    } else {
        Ordering::Equal
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::cmp::Ordering::*;

    #[test]
    fn umi_extraction_cases() {
        // umite tests/test_umicount.py::test_umi_extraction_cases
        let cases: [(&str, Option<&str>); 5] = [
            ("read1_UMI123", Some("UMI123")),
            ("read1_lane3", Some("lane3")),
            ("read1", None),
            ("read1_", None),
            ("_UMI999", Some("UMI999")),
        ];
        for (name, want) in cases {
            assert_eq!(umi_of(name.as_bytes()), want.map(|s| s.as_bytes()), "{name}");
        }
    }

    #[test]
    fn natural_order() {
        assert_eq!(strnum_cmp(b"a7b", b"a12b"), Less);
        assert_eq!(strnum_cmp(b"a007", b"a7"), Equal);
        assert_eq!(strnum_cmp(b"a10", b"a9x"), Greater);
        assert_eq!(strnum_cmp(b"r:1:2", b"r:1:2_ACGT"), Less);
        assert_eq!(strnum_cmp(b"x_AC", b"x_AG"), Less);
        assert_eq!(
            strnum_cmp(
                b"VH00211:592:AAJHCGMM5:1:1101:5526:27940_ACCAGTGGGGAG",
                b"VH00211:592:AAJHCGMM5:1:1101:10013:12927_GCACTTGAGCGG"
            ),
            Less
        );
    }

    /// NAMES_FILE: read names of a `samtools sort -n` BAM, one per line, in file order
    /// (`samtools view x.bam | cut -f1 | uniq`).
    #[test]
    fn matches_samtools_file() {
        let Some(p) = std::env::var_os("NAMES_FILE") else { return };
        let text = std::fs::read(p).unwrap();
        let names: Vec<&[u8]> = text.split(|&c| c == b'\n').filter(|l| !l.is_empty()).collect();
        for w in names.windows(2) {
            assert_ne!(
                strnum_cmp(w[0], w[1]),
                Greater,
                "{:?} > {:?}",
                String::from_utf8_lossy(w[0]),
                String::from_utf8_lossy(w[1])
            );
        }
    }
}
