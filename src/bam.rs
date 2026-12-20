//! Minimal BAM reader: decodes only the fields umicount needs.

use std::fs::File;
use std::io::{self, BufReader, Read, Seek, SeekFrom};

/// One alignment record.
#[derive(Clone, Default, Debug, PartialEq, Eq)]
pub struct Rec {
    pub flag: u16,
    /// reference index, -1 if none
    pub tid: i32,
    /// 0-based leftmost position, -1 if none
    pub pos: i32,
    pub mapq: u8,
    /// mate reference index and position
    pub ntid: i32,
    pub npos: i32,
    /// BAM CIGAR ops (length << 4 | op)
    pub cigar: Vec<u32>,
}

impl Rec {
    #[inline]
    pub fn paired(&self) -> bool {
        self.flag & 0x1 != 0
    }
    #[inline]
    pub fn aligned(&self) -> bool {
        self.flag & 0x4 == 0
    }
    /// As HTSeq's `mate_aligned`: mate mapped and mate reference set.
    #[inline]
    pub fn mate_aligned(&self) -> bool {
        self.paired() && self.flag & 0x8 == 0 && self.ntid != -1
    }
    #[inline]
    pub fn reverse(&self) -> bool {
        self.flag & 0x10 != 0
    }
    #[inline]
    pub fn is_first(&self) -> bool {
        self.flag & 0x40 != 0
    }
    #[inline]
    pub fn is_second(&self) -> bool {
        self.flag & 0x80 != 0
    }
    /// Neither secondary (0x100) nor supplementary (0x800).
    #[inline]
    pub fn primary(&self) -> bool {
        self.flag & 0x900 == 0
    }
}

/// The 28-byte empty BGZF block every complete BAM file ends with.
const BGZF_EOF: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00, 0x1b, 0x00, 0x03,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

fn invalid(msg: String) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg)
}

fn rd_u32(b: &[u8], o: usize) -> u32 {
    u32::from_le_bytes([b[o], b[o + 1], b[o + 2], b[o + 3]])
}

pub struct BamReader {
    inner: BufReader<noodles_bgzf::io::Reader<File>>,
    /// reference names from the header, indexed by `Rec::tid`
    pub ref_names: Vec<String>,
    buf: Vec<u8>,
}

impl BamReader {
    pub fn open(path: &str) -> io::Result<BamReader> {
        let mut f = File::open(path)?;
        // a truncated BAM (e.g. an aligner killed mid-write) lacks the EOF block
        let len = f.metadata()?.len();
        let mut tail = [0u8; 28];
        let complete = len >= 28 && {
            f.seek(SeekFrom::End(-28))?;
            f.read_exact(&mut tail)?;
            tail == BGZF_EOF
        };
        if !complete {
            return Err(invalid("no BGZF end-of-file marker: not a BAM file, or truncated".into()));
        }
        f.seek(SeekFrom::Start(0))?;

        let mut inner = BufReader::with_capacity(1 << 18, noodles_bgzf::io::Reader::new(f));
        let mut magic = [0u8; 4];
        inner.read_exact(&mut magic)?;
        if &magic != b"BAM\x01" {
            return Err(invalid("not a BAM file".into()));
        }
        let mut b4 = [0u8; 4];
        inner.read_exact(&mut b4)?;
        let l_text = u32::from_le_bytes(b4) as u64;
        io::copy(&mut (&mut inner).take(l_text), &mut io::sink())?;
        inner.read_exact(&mut b4)?;
        let n_ref = u32::from_le_bytes(b4) as usize;
        let mut ref_names = Vec::with_capacity(n_ref.min(1 << 20));
        for _ in 0..n_ref {
            inner.read_exact(&mut b4)?;
            let l = u32::from_le_bytes(b4) as usize;
            if l == 0 {
                return Err(invalid("empty reference name in BAM header".into()));
            }
            let mut name = vec![0u8; l];
            inner.read_exact(&mut name)?;
            name.pop(); // NUL
            ref_names.push(String::from_utf8_lossy(&name).into_owned());
            inner.read_exact(&mut b4)?; // l_ref
        }
        Ok(BamReader { inner, ref_names, buf: Vec::new() })
    }

    /// Read the next record into `rec` and its name into `name`. Ok(false) at the end.
    pub fn next(&mut self, rec: &mut Rec, name: &mut Vec<u8>) -> io::Result<bool> {
        let mut b4 = [0u8; 4];
        let mut got = 0;
        while got < 4 {
            match self.inner.read(&mut b4[got..]) {
                Ok(0) => break,
                Ok(k) => got += k,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
                Err(e) => return Err(e),
            }
        }
        if got == 0 {
            return Ok(false);
        }
        if got < 4 {
            return Err(invalid("truncated BAM record".into()));
        }
        let bs = u32::from_le_bytes(b4) as usize;
        if bs < 32 {
            return Err(invalid(format!("BAM record of {bs} bytes is too short")));
        }
        self.buf.resize(bs, 0);
        self.inner.read_exact(&mut self.buf).map_err(|e| {
            if e.kind() == io::ErrorKind::UnexpectedEof { invalid("truncated BAM record".into()) } else { e }
        })?;
        let b = &self.buf;
        rec.tid = rd_u32(b, 0) as i32;
        rec.pos = rd_u32(b, 4) as i32;
        let l_read_name = b[8] as usize;
        rec.mapq = b[9];
        let n_cigar = u16::from_le_bytes([b[12], b[13]]) as usize;
        rec.flag = u16::from_le_bytes([b[14], b[15]]);
        let l_seq = rd_u32(b, 16);
        rec.ntid = rd_u32(b, 20) as i32;
        rec.npos = rd_u32(b, 24) as i32;
        let co = 32 + l_read_name;
        if l_read_name == 0 || co + 4 * n_cigar > bs {
            return Err(invalid("malformed BAM record".into()));
        }
        name.clear();
        name.extend_from_slice(&b[32..co - 1]);
        rec.cigar.clear();
        for k in 0..n_cigar {
            rec.cigar.push(rd_u32(b, co + 4 * k));
        }
        // more than 65535 CIGAR ops are stored in a CG tag behind a placeholder
        // `<l_seq>S<ref_len>N`; short-read aligners never produce them
        if n_cigar == 2 && rec.cigar[0] == (l_seq << 4 | 4) && rec.cigar[1] & 0xf == 3 {
            return Err(invalid(format!(
                "read {}: CIGAR stored in a CG tag is not supported",
                String::from_utf8_lossy(name)
            )));
        }
        Ok(true)
    }
}
