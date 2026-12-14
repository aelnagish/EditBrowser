//! BAM reading for EditBrowser: header, region scans, tile decoding with the
//! same sampling rule as the Python reader, and coverage / junction scans.

use std::io;
use std::sync::Arc;

use crate::bgzf::Stream;
use crate::fixed;
use crate::index::Index;

fn bad(msg: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.to_string())
}

const MAX_RECORD: usize = 256 << 20; // a longer "record" is a damaged length field

pub struct Header {
    pub names: Vec<String>,
    pub lengths: Vec<i64>,
}

pub struct Reader {
    st: Stream,
    idx: Index,
    pub header: Arc<Header>,
}

#[inline]
fn le_i32(b: &[u8], p: usize) -> i32 {
    i32::from_le_bytes([b[p], b[p + 1], b[p + 2], b[p + 3]])
}
#[inline]
fn le_u32(b: &[u8], p: usize) -> u32 {
    u32::from_le_bytes([b[p], b[p + 1], b[p + 2], b[p + 3]])
}
#[inline]
fn le_u16(b: &[u8], p: usize) -> u16 {
    u16::from_le_bytes([b[p], b[p + 1]])
}

/// A view of one BAM record (the bytes after its block_size field).
#[derive(Clone, Copy)]
pub struct Rec<'a>(pub &'a [u8]);

impl<'a> Rec<'a> {
    #[inline]
    pub fn tid(&self) -> i32 { le_i32(self.0, 0) }
    #[inline]
    pub fn pos(&self) -> i64 { le_i32(self.0, 4) as i64 }
    #[inline]
    pub fn l_name(&self) -> usize { self.0[8] as usize }
    #[inline]
    pub fn mapq(&self) -> u8 { self.0[9] }
    #[inline]
    pub fn n_cigar(&self) -> usize { le_u16(self.0, 12) as usize }
    #[inline]
    pub fn flag(&self) -> u16 { le_u16(self.0, 14) }
    #[inline]
    pub fn l_seq(&self) -> usize { le_u32(self.0, 16) as usize }
    #[inline]
    pub fn next_tid(&self) -> i32 { le_i32(self.0, 20) }
    #[inline]
    pub fn next_pos(&self) -> i64 { le_i32(self.0, 24) as i64 }
    #[inline]
    pub fn tlen(&self) -> i64 { le_i32(self.0, 28) as i64 }
    pub fn name(&self) -> &'a [u8] {
        let n = self.l_name();
        let s = &self.0[32..32 + n];
        match s.iter().position(|&c| c == 0) {
            Some(i) => &s[..i],
            None => s,
        }
    }
    #[inline]
    fn cigar_off(&self) -> usize { 32 + self.l_name() }
    #[inline]
    fn seq_off(&self) -> usize { self.cigar_off() + 4 * self.n_cigar() }
    #[inline]
    fn qual_off(&self) -> usize { self.seq_off() + (self.l_seq() + 1) / 2 }
    #[inline]
    fn aux_off(&self) -> usize { self.qual_off() + self.l_seq() }
    pub fn valid(&self) -> bool {
        self.0.len() >= 32 && self.aux_off() <= self.0.len()
    }
    /// CIGAR as (op, length); a long CIGAR kept in the CG tag is used when present.
    pub fn cigar(&self) -> Vec<(u8, u32)> {
        let n = self.n_cigar();
        let o = self.cigar_off();
        let mut out: Vec<(u8, u32)> = (0..n)
            .map(|i| {
                let v = le_u32(self.0, o + 4 * i);
                ((v & 0xf) as u8, v >> 4)
            })
            .collect();
        if n == 2 && out[0].0 == 4 && out[0].1 as usize == self.l_seq() && out[1].0 == 3 {
            if let Some(Aux::B(b'I', data)) = self.aux_find(b"CG") {
                out = data
                    .chunks_exact(4)
                    .map(|c| {
                        let v = u32::from_le_bytes([c[0], c[1], c[2], c[3]]);
                        ((v & 0xf) as u8, v >> 4)
                    })
                    .collect();
            }
        }
        out
    }
    /// Iterate the CIGAR without allocating (no CG-tag handling: callers that
    /// scan millions of reads use this; long-read CG CIGARs fall back to `cigar`).
    #[inline]
    pub fn cigar_fast(&self) -> impl Iterator<Item = (u8, u32)> + 'a {
        let o = self.cigar_off();
        let b = self.0;
        (0..self.n_cigar()).map(move |i| {
            let v = le_u32(b, o + 4 * i);
            ((v & 0xf) as u8, v >> 4)
        })
    }
    pub fn has_cg(&self) -> bool {
        let n = self.n_cigar();
        if n != 2 {
            return false;
        }
        let o = self.cigar_off();
        let a = le_u32(self.0, o);
        let b = le_u32(self.0, o + 4);
        (a & 0xf) == 4 && (a >> 4) as usize == self.l_seq() && (b & 0xf) == 3
    }
    /// Bases covered on the reference.
    pub fn ref_len(&self) -> i64 {
        if self.has_cg() {
            return self.cigar().iter().filter(|c| matches!(c.0, 0 | 2 | 3 | 7 | 8))
                .map(|c| c.1 as i64).sum();
        }
        let mut n = 0i64;
        for (op, l) in self.cigar_fast() {
            if matches!(op, 0 | 2 | 3 | 7 | 8) {
                n += l as i64;
            }
        }
        n
    }
    /// End on the reference as pysam's ``reference_end or start + 1``.
    pub fn end(&self) -> i64 {
        let n = self.ref_len();
        self.pos() + if n == 0 { 1 } else { n }
    }
    /// Aligned blocks as pysam's ``get_blocks``.
    pub fn blocks(&self, out: &mut Vec<(i64, i64)>) {
        let mut pos = self.pos();
        let mut add = |op: u8, l: u32| {
            if matches!(op, 0 | 7 | 8) {
                out.push((pos, pos + l as i64));
                pos += l as i64;
            } else if matches!(op, 2 | 3) {
                pos += l as i64;
            }
        };
        if self.has_cg() {
            for (op, l) in self.cigar() {
                add(op, l);
            }
        } else {
            for (op, l) in self.cigar_fast() {
                add(op, l);
            }
        }
    }
    /// The packed 4-bit sequence (two bases a byte).
    pub fn seq_packed(&self) -> &'a [u8] {
        let n = (self.l_seq() + 1) / 2;
        &self.0[self.seq_off()..self.seq_off() + n]
    }
    pub fn seq_bytes(&self) -> Vec<u8> {
        const T: &[u8; 16] = b"=ACMGRSVTWYHKDBN";
        let n = self.l_seq();
        let s = &self.0[self.seq_off()..];
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            let b = s[i >> 1];
            out.push(T[(if i & 1 == 0 { b >> 4 } else { b & 0xf }) as usize]);
        }
        out
    }
    #[inline]
    pub fn base(&self, i: usize) -> u8 {
        const T: &[u8; 16] = b"=ACMGRSVTWYHKDBN";
        let b = self.0[self.seq_off() + (i >> 1)];
        T[(if i & 1 == 0 { b >> 4 } else { b & 0xf }) as usize]
    }
    pub fn qual(&self) -> Option<&'a [u8]> {
        let n = self.l_seq();
        if n == 0 {
            return None;
        }
        let q = &self.0[self.qual_off()..self.qual_off() + n];
        if q[0] == 0xff { None } else { Some(q) }
    }
    pub fn aux(&self) -> AuxIter<'a> {
        AuxIter { b: &self.0[self.aux_off()..] }
    }
    pub fn aux_find(&self, tag: &[u8; 2]) -> Option<Aux<'a>> {
        self.aux().find(|(t, _)| t == tag).map(|(_, v)| v)
    }
}

pub enum Aux<'a> {
    Char(u8),
    Int(i64),
    Float(f32),
    Str(&'a [u8]),
    Hex(&'a [u8]),
    B(u8, &'a [u8]), // subtype, raw little-endian values
}

pub struct AuxIter<'a> {
    b: &'a [u8],
}

impl<'a> Iterator for AuxIter<'a> {
    type Item = ([u8; 2], Aux<'a>);
    fn next(&mut self) -> Option<Self::Item> {
        let b = self.b;
        if b.len() < 4 {
            return None;
        }
        let tag = [b[0], b[1]];
        let ty = b[2];
        let d = &b[3..];
        let (val, used) = match ty {
            b'A' => (Aux::Char(d[0]), 1),
            b'c' => (Aux::Int(d[0] as i8 as i64), 1),
            b'C' => (Aux::Int(d[0] as i64), 1),
            b's' if d.len() >= 2 => (Aux::Int(i16::from_le_bytes([d[0], d[1]]) as i64), 2),
            b'S' if d.len() >= 2 => (Aux::Int(u16::from_le_bytes([d[0], d[1]]) as i64), 2),
            b'i' if d.len() >= 4 => (Aux::Int(le_i32(d, 0) as i64), 4),
            b'I' if d.len() >= 4 => (Aux::Int(le_u32(d, 0) as i64), 4),
            b'f' if d.len() >= 4 => (Aux::Float(f32::from_le_bytes([d[0], d[1], d[2], d[3]])), 4),
            b'Z' | b'H' => {
                let n = d.iter().position(|&c| c == 0)?;
                (if ty == b'Z' { Aux::Str(&d[..n]) } else { Aux::Hex(&d[..n]) }, n + 1)
            }
            b'B' if d.len() >= 5 => {
                let sub = d[0];
                let count = le_u32(d, 1) as usize;
                let w = match sub {
                    b'c' | b'C' => 1,
                    b's' | b'S' => 2,
                    b'i' | b'I' | b'f' => 4,
                    _ => return None,
                };
                if d.len() < 5 + count * w {
                    return None;
                }
                (Aux::B(sub, &d[5..5 + count * w]), 5 + count * w)
            }
            _ => return None,
        };
        self.b = &d[used..];
        Some((tag, val))
    }
}

/// Which reads of a tile are kept: all up to `limit`, beyond that at most `cap`
/// starting in each `step` bases (those kept so far are thinned the same way).
struct Sampler {
    s: i64,
    step: i64,
    cap: u32,
    limit: usize,
    counts: Vec<u32>,
    truncated: bool,
}

impl Sampler {
    fn new(s: i64, e: i64, step: i64, cap: u32, limit: usize) -> Sampler {
        let step = step.max(1);
        Sampler { s, step, cap, limit, counts: vec![0u32; ((e - s) / step + 1) as usize],
                  truncated: false }
    }

    /// Whether the read starting at `rs` is kept (then the caller pushes it).
    fn take<K>(&mut self, rs: i64, kept: &mut Vec<K>, start: impl Fn(&K) -> i64) -> bool {
        let b = (((rs - self.s) / self.step) as usize).min(self.counts.len() - 1);
        if self.truncated {
            if self.counts[b] >= self.cap {
                return false;
            }
        } else if kept.len() >= self.limit {
            self.truncated = true;
            for c in self.counts.iter_mut() {
                *c = 0;
            }
            let old = std::mem::take(kept);
            for k in old {
                let bb = (((start(&k) - self.s) / self.step) as usize)
                    .min(self.counts.len() - 1);
                if self.counts[bb] < self.cap {
                    self.counts[bb] += 1;
                    kept.push(k);
                }
            }
            if self.counts[b] >= self.cap {
                return false;
            }
        }
        self.counts[b] += 1;
        true
    }
}

/// What a tile decode keeps of one read.
pub struct Kept {
    pub start: i64,
    pub end: i64,
    pub flag: u16,
    pub mapq: u8,
    pub data: Box<[u8]>,
}

pub struct Tile {
    pub kept: Vec<Kept>,
    pub scanned: u64,
    pub truncated: bool,
}

pub struct Scan {
    pub sums: Vec<f64>,
    pub junctions: Vec<[i64; 5]>,
}

impl Reader {
    pub fn open(path: &str, index_path: &str) -> io::Result<Reader> {
        let mut st = Stream::open(path)?;
        st.seek_virtual(0)?;
        if !st.ensure(12)? || st.take(4) != b"BAM\x01" {
            return Err(bad("not a BAM file"));
        }
        let l_text = le_i32(st.take(4), 0) as usize;
        if !st.ensure(l_text + 4)? {
            return Err(bad("BAM header is cut short"));
        }
        st.take(l_text);
        let n_ref = le_i32(st.take(4), 0);
        let mut names = Vec::new();
        let mut lengths = Vec::new();
        for _ in 0..n_ref.max(0) {
            if !st.ensure(4)? {
                return Err(bad("BAM header is cut short"));
            }
            let l = le_i32(st.take(4), 0) as usize;
            if !st.ensure(l + 4)? {
                return Err(bad("BAM header is cut short"));
            }
            let raw = st.take(l).to_vec();
            let name = String::from_utf8_lossy(raw.split(|&c| c == 0).next().unwrap_or(&[]))
                .into_owned();
            names.push(name);
            lengths.push(le_i32(st.take(4), 0) as i64);
        }
        let idx = Index::open(index_path)?;
        Ok(Reader { st, idx, header: Arc::new(Header { names, lengths }) })
    }

    /// Call `f` for every record of `tid` overlapping [beg, end) in file order.
    /// `f` returns false to stop.
    pub(crate) fn scan<F: FnMut(Rec) -> bool>(&mut self, tid: usize, beg: i64, end: i64, f: F)
                                   -> io::Result<()> {
        let done = self.scan_chunks(tid, beg, end, f);
        self.st.release();
        done
    }

    fn scan_chunks<F: FnMut(Rec) -> bool>(&mut self, tid: usize, beg: i64, end: i64,
                                          mut f: F) -> io::Result<()> {
        let chunks = self.idx.query(tid, beg, end);
        for (u, v) in chunks {
            self.st.seek_virtual(u)?;
            loop {
                if self.st.voffset() >= v {
                    break;
                }
                if !self.st.ensure(4)? {
                    break;
                }
                let n = le_i32(&self.st.buf, self.st.pos) as usize;
                if !(32..=MAX_RECORD).contains(&n) {
                    return Err(bad("corrupt BAM record"));
                }
                if !self.st.ensure(4 + n)? {
                    return Err(bad("BAM record is cut short"));
                }
                self.st.pos += 4;
                let rec = Rec(&self.st.buf[self.st.pos..self.st.pos + n]);
                self.st.pos += n;
                if !rec.valid() {
                    return Err(bad("corrupt BAM record"));
                }
                let rt = rec.tid();
                if rt != tid as i32 {
                    if rt < 0 || rt > tid as i32 {
                        return Ok(());
                    }
                    continue;
                }
                let p = rec.pos();
                if p >= end {
                    return Ok(());
                }
                if p < beg && rec.end() <= beg {
                    continue;
                }
                if !f(rec) {
                    return Ok(());
                }
            }
        }
        Ok(())
    }

    /// The reads starting in [s, e): all of them up to `limit`; beyond that at most
    /// `cap` reads starting in each `step` bases (the Python ``_decode_tile`` rule).
    pub fn decode_tile(&mut self, tid: usize, s: i64, e: i64, step: i64, cap: u32,
                       limit: usize) -> io::Result<Tile> {
        let mut pick = Sampler::new(s, e, step, cap, limit);
        let mut kept: Vec<Kept> = Vec::new();
        let mut scanned = 0u64;
        self.scan(tid, s, e, |rec| {
            let flag = rec.flag();
            if flag & 4 != 0 {
                return true;
            }
            let rs = rec.pos();
            if rs < s {
                return true;
            }
            scanned += 1;
            if pick.take(rs, &mut kept, |k| k.start) {
                kept.push(Kept { start: rs, end: rec.end(), flag, mapq: rec.mapq(),
                                 data: rec.0.into() });
            }
            true
        })?;
        Ok(Tile { kept, scanned, truncated: pick.truncated })
    }

    /// The reads of the whole sequence `tid` that tiles of `tile` bases show: each
    /// tile picked like ``decode_tile``, then filtered (`skip` flags, `min_mapq`), in
    /// the Python tile's order (by start, then longer first). Returns them, the
    /// mates of "view as pairs" (when `pairs`) and, per tile, the index of its first read.
    #[allow(clippy::too_many_arguments)]
    pub fn shown_reads(&mut self, tid: usize, tile: i64, step: i64, cap: u32, limit: usize,
                       skip: u16, min_mapq: u8, pairs: bool)
                       -> io::Result<(Vec<fixed::Shown>, Vec<fixed::Mate>, Vec<i64>)> {
        let length = self.header.lengths.get(tid).copied().unwrap_or(0).max(0);
        let n_tiles = (length / tile + 1) as usize;
        let mut offs: Vec<i64> = Vec::with_capacity(n_tiles + 1);
        let mut out: Vec<fixed::Shown> = Vec::new();
        let mut mates: Vec<fixed::Mate> = Vec::new();
        // one tile's picks: (start, end, flag, mapq, mate start (-1: none), name hash)
        type Pick = (i64, i64, u16, u8, i64, u64);
        let mut cur: Vec<Pick> = Vec::new();
        let mut t_cur = 0i64;
        let mut pick = Sampler::new(0, tile, step, cap, limit);
        let flush = |cur: &mut Vec<Pick>, out: &mut Vec<fixed::Shown>,
                     mates: &mut Vec<fixed::Mate>| {
            cur.sort_by_key(|k| (k.0, std::cmp::Reverse(k.1)));
            for &(s, e, f, q, mpos, key) in cur.iter() {
                if f & skip != 0 || (min_mapq > 0 && q < min_mapq) {
                    continue;
                }
                if mpos >= 0 {
                    mates.push((out.len() as u32, mpos as i32, key));
                }
                out.push((s as i32, e as i32));
            }
            cur.clear();
        };
        offs.push(0);
        self.scan(tid, 0, length.max(1), |rec| {
            let flag = rec.flag();
            if flag & 4 != 0 {
                return true;
            }
            let rs = rec.pos();
            if rs < 0 {
                return true;
            }
            let t = rs / tile;
            while t > t_cur {
                flush(&mut cur, &mut out, &mut mates);
                offs.push(out.len() as i64);
                t_cur += 1;
                pick = Sampler::new(t_cur * tile, (t_cur + 1) * tile, step, cap, limit);
            }
            if pick.take(rs, &mut cur, |k| k.0) {
                let paired = pairs && flag & 1 != 0 && flag & (8 | 0x900) == 0
                    && rec.next_pos() >= 0
                    && (rec.next_tid() < 0 || rec.next_tid() == tid as i32);
                let (mpos, key) = if paired {
                    use std::hash::{Hash, Hasher};
                    let mut h = std::collections::hash_map::DefaultHasher::new();
                    rec.name().hash(&mut h);
                    (rec.next_pos(), h.finish())
                } else {
                    (-1, 0)
                };
                cur.push((rs, rec.end(), flag, rec.mapq(), mpos, key));
            }
            true
        })?;
        flush(&mut cur, &mut out, &mut mates);
        offs.push(out.len() as i64);
        while offs.len() < n_tiles + 1 {
            offs.push(out.len() as i64);
        }
        Ok((out, mates, offs))
    }

    /// Reads starting in [s, e) counted up to `stop`: (n, first start, last start).
    pub fn probe(&mut self, tid: usize, s: i64, e: i64, stop: u64) -> io::Result<(u64, i64, i64)> {
        let (mut n, mut first, mut last) = (0u64, -1i64, s);
        self.scan(tid, s, e, |rec| {
            let rs = rec.pos();
            if rs < s {
                return true;
            }
            n += 1;
            last = rs;
            if first < 0 {
                first = rs;
            }
            n < stop
        })?;
        Ok((n, first, last))
    }

    /// Depth summed per bin and splice junctions of the reads starting in
    /// [start, end) (the Python ``_rvc_scan_on_bam``).
    pub fn coverage_scan(&mut self, tid: usize, length: i64, start: i64, end: i64,
                         bin: i64, skip: u16) -> io::Result<Scan> {
        let n = (length + bin - 1) / bin;
        let lo = start;
        let hi = (n * bin).min(end + (1 << 17));
        let mut diff = vec![0i32; (hi - lo + 1).max(1) as usize];
        // in the order first seen, as the Python dict keeps them
        let mut junc_at: std::collections::HashMap<(i64, i64), usize> = Default::default();
        let mut junctions: Vec<[i64; 5]> = Vec::new();
        let mut blocks: Vec<(i64, i64)> = Vec::new();
        self.scan(tid, start, end, |rec| {
            if rec.flag() & skip != 0 {
                return true;
            }
            let rs = rec.pos();
            if rs < start || rs >= end {
                return true;
            }
            blocks.clear();
            rec.blocks(&mut blocks);
            for &(s, e) in &blocks {
                let s = s.max(lo);
                let e = e.min(hi);
                if e <= s {
                    continue;
                }
                diff[(s - lo) as usize] += 1;
                diff[(e - lo) as usize] -= 1;
            }
            let cig = if rec.has_cg() { rec.cigar() } else { rec.cigar_fast().collect() };
            if !cig.iter().any(|c| c.0 == 3) {
                return true;
            }
            let pm = |v: &Aux| match v {
                Aux::Char(b'+') => 0usize,
                Aux::Char(b'-') => 1,
                Aux::Str(s) if *s == b"+" => 0,
                Aux::Str(s) if *s == b"-" => 1,
                _ => 2,
            };
            let strand = if let Some(v) = rec.aux_find(b"XS") {
                pm(&v)
            } else if let Some(v) = rec.aux_find(b"TS") {
                let st = pm(&v);
                if rec.flag() & 16 != 0 && st < 2 { 1 - st } else { st }
            } else {
                2
            };
            let mut r = rs;
            for (op, l) in cig {
                let l = l as i64;
                if op == 3 {
                    let at = *junc_at.entry((r, r + l)).or_insert_with(|| {
                        junctions.push([r, r + l, 0, 0, 0]);
                        junctions.len() - 1
                    });
                    junctions[at][2 + strand] += 1;
                    r += l;
                } else if matches!(op, 0 | 2 | 7 | 8) {
                    r += l;
                }
            }
            true
        })?;
        let mut sums = vec![0f64; n.max(0) as usize];
        let usable = ((diff.len() - 1) as i64).min((length - lo).max(0));
        let mut depth = 0i64;
        let mut acc = 0i64;
        let mut cur_bin = -1i64;
        for i in 0..usable {
            depth += diff[i as usize] as i64;
            let b = (lo + i) / bin;
            if b != cur_bin {
                if cur_bin >= 0 && (cur_bin as usize) < sums.len() {
                    sums[cur_bin as usize] += acc as f64;
                }
                cur_bin = b;
                acc = 0;
            }
            acc += depth;
        }
        if cur_bin >= 0 && (cur_bin as usize) < sums.len() {
            sums[cur_bin as usize] += acc as f64;
        }
        Ok(Scan { sums, junctions })
    }
}
