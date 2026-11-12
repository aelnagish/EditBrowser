//! BAI and CSI indexes: which file chunks may hold reads overlapping a region.

use std::collections::HashMap;
use std::fs::File;
use std::io::{self, Read};

use crate::bgzf::Stream;

fn bad(msg: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.to_string())
}

struct Cur<'a> {
    b: &'a [u8],
    p: usize,
}

impl<'a> Cur<'a> {
    fn bytes(&mut self, n: usize) -> io::Result<&'a [u8]> {
        if self.p + n > self.b.len() {
            return Err(bad("index file is cut short"));
        }
        let s = &self.b[self.p..self.p + n];
        self.p += n;
        Ok(s)
    }
    fn i32(&mut self) -> io::Result<i32> {
        Ok(i32::from_le_bytes(self.bytes(4)?.try_into().unwrap()))
    }
    fn u32(&mut self) -> io::Result<u32> {
        Ok(u32::from_le_bytes(self.bytes(4)?.try_into().unwrap()))
    }
    fn u64(&mut self) -> io::Result<u64> {
        Ok(u64::from_le_bytes(self.bytes(8)?.try_into().unwrap()))
    }
    /// A count of items of `size` bytes each: never more than the file still holds
    /// (a damaged count must not ask for gigabytes).
    fn count(&mut self, size: usize) -> io::Result<usize> {
        let n = self.i32()?.max(0) as usize;
        if n > (self.b.len() - self.p) / size.max(1) {
            return Err(bad("index file is damaged"));
        }
        Ok(n)
    }
}

#[derive(Default)]
struct RefIndex {
    bins: HashMap<u32, (u64, Vec<(u64, u64)>)>, // bin -> (CSI loffset, chunks)
    linear: Vec<u64>,                          // BAI only
}

pub struct Index {
    min_shift: u32,
    depth: u32,
    csi: bool,
    refs: Vec<RefIndex>,
}

fn read_all(path: &str) -> io::Result<Vec<u8>> {
    let mut raw = Vec::new();
    File::open(path)?.read_to_end(&mut raw)?;
    if raw.len() >= 2 && raw[0] == 31 && raw[1] == 139 {
        // CSI is BGZF compressed
        let mut st = Stream::open(path)?;
        let mut out = Vec::new();
        while st.ensure(1)? {
            let n = st.buf.len() - st.pos;
            out.extend_from_slice(st.take(n));
        }
        return Ok(out);
    }
    Ok(raw)
}

impl Index {
    pub fn open(path: &str) -> io::Result<Index> {
        let data = read_all(path)?;
        let mut c = Cur { b: &data, p: 0 };
        let magic = c.bytes(4)?;
        let (csi, min_shift, depth) = if magic == b"BAI\x01" {
            (false, 14u32, 5u32)
        } else if magic == b"CSI\x01" {
            let ms = c.i32()?;
            let d = c.i32()?;
            let l_aux = c.i32()?;
            c.bytes(l_aux.max(0) as usize)?;
            (true, ms as u32, d as u32)
        } else {
            return Err(bad("not a BAI or CSI index"));
        };
        let meta_bin = (((1u64 << (3 * depth + 3)) - 1) / 7 + 1) as u32;
        if !(1..=40).contains(&min_shift) || depth > 12 {
            return Err(bad("index file is damaged"));
        }
        let n_ref = c.count(4)?;
        let mut refs = Vec::with_capacity(n_ref);
        for _ in 0..n_ref {
            let mut r = RefIndex::default();
            let n_bin = c.count(8)?;
            for _ in 0..n_bin {
                let bin = c.u32()?;
                let loff = if csi { c.u64()? } else { 0 };
                let n_chunk = c.count(16)?;
                let mut chunks = Vec::with_capacity(n_chunk);
                for _ in 0..n_chunk {
                    let u = c.u64()?;
                    let v = c.u64()?;
                    chunks.push((u, v));
                }
                if bin != meta_bin {
                    r.bins.insert(bin, (loff, chunks));
                }
            }
            if !csi {
                let n_intv = c.count(8)?;
                r.linear.reserve(n_intv);
                for _ in 0..n_intv {
                    r.linear.push(c.u64()?);
                }
            }
            refs.push(r);
        }
        Ok(Index { min_shift, depth, csi, refs })
    }

    fn reg2bins(&self, beg: i64, end: i64) -> Vec<u32> {
        let mut out = Vec::new();
        let n_lvls = self.depth as i64;
        let mut s = self.min_shift as i64 + (n_lvls << 1) + n_lvls;
        if beg >= end {
            return out;
        }
        let mut end = end;
        if end >= 1i64 << s {
            end = 1i64 << s;
        }
        end -= 1;
        let mut t: i64 = 0;
        for l in 0..=n_lvls {
            let b = t + (beg >> s);
            let e = t + (end >> s);
            for i in b..=e {
                out.push(i as u32);
            }
            s -= 3;
            t += 1i64 << ((l << 1) + l);
        }
        out
    }

    /// Smallest file offset a read overlapping `beg` can have.
    fn min_offset(&self, r: &RefIndex, beg: i64) -> u64 {
        if !self.csi {
            if r.linear.is_empty() {
                return 0;
            }
            let i = ((beg >> self.min_shift) as usize).min(r.linear.len() - 1);
            return r.linear[i];
        }
        // CSI: the offset kept with the leaf bin at `beg`, or its nearest parent
        let first_leaf = ((1u64 << (3 * self.depth)) - 1) / 7;
        let mut bin = first_leaf as i64 + (beg >> self.min_shift);
        loop {
            if let Some((loff, _)) = r.bins.get(&(bin as u32)) {
                return *loff;
            }
            if bin == 0 {
                return 0;
            }
            bin = (bin - 1) >> 3;
        }
    }

    /// Merged (start, end) virtual-offset chunks for reads overlapping [beg, end).
    pub fn query(&self, tid: usize, beg: i64, end: i64) -> Vec<(u64, u64)> {
        let r = match self.refs.get(tid) {
            Some(r) => r,
            None => return Vec::new(),
        };
        let beg = beg.max(0);
        let min_off = self.min_offset(r, beg);
        let mut chunks: Vec<(u64, u64)> = Vec::new();
        for bin in self.reg2bins(beg, end) {
            if let Some((_, cs)) = r.bins.get(&bin) {
                for &(u, v) in cs {
                    if v > min_off {
                        chunks.push((u.max(min_off), v));
                    }
                }
            }
        }
        chunks.sort_unstable();
        let mut out: Vec<(u64, u64)> = Vec::with_capacity(chunks.len());
        for (u, v) in chunks {
            if let Some(last) = out.last_mut() {
                if u <= last.1 || (u >> 16) == (last.1 >> 16) {
                    if v > last.1 {
                        last.1 = v;
                    }
                    continue;
                }
            }
            out.push((u, v));
        }
        out
    }
}
