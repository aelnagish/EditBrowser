//! BGZF reading: whole blocks are read from the file, inflated in parallel, and
//! handed out as one byte stream that knows the virtual offset of every byte.

use std::fs::File;
use std::io::{self, Read, Seek, SeekFrom};

use rayon::prelude::*;

const HEADER_MIN: usize = 18;
const MAX_BATCH: usize = 8 << 20; // compressed bytes read per batch at most

fn bad(msg: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.to_string())
}

/// One BGZF block found in a compressed buffer.
struct RawBlock {
    coff: u64,        // file offset of the block
    data: (usize, usize), // deflate payload inside the compressed buffer
    isize: usize,     // inflated size
}

/// Parse the block at `buf[at..]`; `Ok(None)` when the buffer holds only part of it.
fn parse_block(buf: &[u8], at: usize) -> io::Result<Option<(usize, usize, usize)>> {
    let b = &buf[at..];
    if b.len() < HEADER_MIN {
        return Ok(None);
    }
    if b[0] != 31 || b[1] != 139 || b[2] != 8 || b[3] & 4 == 0 {
        return Err(bad("not a BGZF block"));
    }
    let xlen = u16::from_le_bytes([b[10], b[11]]) as usize;
    if b.len() < 12 + xlen {
        return Ok(None);
    }
    let mut bsize = None;
    let mut p = 12;
    while p + 4 <= 12 + xlen {
        let slen = u16::from_le_bytes([b[p + 2], b[p + 3]]) as usize;
        if b[p] == 66 && b[p + 1] == 67 && slen == 2 && p + 6 <= 12 + xlen {
            bsize = Some(u16::from_le_bytes([b[p + 4], b[p + 5]]) as usize + 1);
        }
        p += 4 + slen;
    }
    let bsize = bsize.ok_or_else(|| bad("BGZF block without size"))?;
    if bsize < 12 + xlen + 8 {
        return Err(bad("BGZF block too small"));
    }
    if b.len() < bsize {
        return Ok(None);
    }
    let isize = u32::from_le_bytes([b[bsize - 4], b[bsize - 3], b[bsize - 2], b[bsize - 1]])
        as usize;
    Ok(Some((bsize, 12 + xlen, isize)))
}

thread_local! {
    static INFLATER: std::cell::RefCell<libdeflater::Decompressor> =
        std::cell::RefCell::new(libdeflater::Decompressor::new());
}

fn inflate(src: &[u8], dst: &mut [u8]) -> io::Result<()> {
    if dst.is_empty() {
        return Ok(());
    }
    let n = INFLATER
        .with(|d| d.borrow_mut().deflate_decompress(src, dst))
        .map_err(|_| bad("corrupt BGZF block"))?;
    if n != dst.len() {
        return Err(bad("BGZF block shorter than its size"));
    }
    Ok(())
}

/// Inflated bytes of consecutive blocks, with the virtual offset of every byte.
pub struct Stream {
    file: File,
    next_coff: u64,        // file offset of the next block to read
    eof: bool,
    pub buf: Vec<u8>,      // inflated bytes
    pub pos: usize,        // read position in buf
    blocks: Vec<(u64, usize)>, // (block file offset, where its bytes start in buf)
    cursor: usize,         // index into blocks for `pos` (moves forward)
    batch: usize,          // compressed bytes to read next time (grows)
}

impl Stream {
    pub fn open(path: &str) -> io::Result<Stream> {
        Ok(Stream {
            file: File::open(path)?,
            next_coff: 0,
            eof: false,
            buf: Vec::new(),
            pos: 0,
            blocks: Vec::new(),
            cursor: 0,
            batch: 1 << 16,
        })
    }

    /// Move to virtual offset `voff`. Data already inflated is reused when the
    /// block is in it (chunks of an index query are often next to each other).
    pub fn seek_virtual(&mut self, voff: u64) -> io::Result<()> {
        let coff = voff >> 16;
        let uoff = (voff & 0xffff) as usize;
        if let Ok(i) = self.blocks.binary_search_by(|b| b.0.cmp(&coff)) {
            let start = self.blocks[i].1;
            let end = self.blocks.get(i + 1).map(|b| b.1).unwrap_or(self.buf.len());
            if start + uoff <= end {
                self.pos = start + uoff;
                self.cursor = i;
                return Ok(());
            }
        }
        self.buf.clear();
        self.blocks.clear();
        self.pos = 0;
        self.cursor = 0;
        self.next_coff = coff;
        self.eof = false;
        self.batch = 1 << 16;
        self.fill(1)?;
        if self.buf.len() < uoff {
            return Err(bad("virtual offset past the end of its block"));
        }
        self.pos = uoff;
        Ok(())
    }

    /// Give back the memory of what was read (a deep tile leaves tens of MB here, and
    /// every track keeps a handle per thread).
    pub fn release(&mut self) {
        if self.buf.capacity() > (1 << 20) {
            self.buf = Vec::new();
            self.blocks = Vec::new();
            self.pos = 0;
            self.cursor = 0;
            self.eof = false;
        }
    }

    /// Virtual offset of the byte at `pos`.
    pub fn voffset(&mut self) -> u64 {
        while self.cursor + 1 < self.blocks.len() && self.blocks[self.cursor + 1].1 <= self.pos {
            self.cursor += 1;
        }
        if self.blocks.is_empty() {
            return self.next_coff << 16;
        }
        let (coff, start) = self.blocks[self.cursor];
        if self.pos >= self.buf.len() && self.cursor + 1 == self.blocks.len() {
            // at the end of what is read: the next block's first byte
            return self.next_coff << 16;
        }
        (coff << 16) | (self.pos - start) as u64
    }

    /// Make at least `want` unread bytes available (fewer only at the end of file).
    pub fn ensure(&mut self, want: usize) -> io::Result<bool> {
        while self.buf.len() - self.pos < want {
            if self.eof {
                return Ok(false);
            }
            self.fill(want)?;
        }
        Ok(true)
    }

    fn compact(&mut self) {
        // drop what was read already (keep the block the read position is in)
        while self.cursor + 1 < self.blocks.len() && self.blocks[self.cursor + 1].1 <= self.pos {
            self.cursor += 1;
        }
        if self.cursor == 0 || self.blocks.is_empty() {
            return;
        }
        let cut = self.blocks[self.cursor].1;
        self.buf.drain(..cut);
        self.blocks.drain(..self.cursor);
        for b in self.blocks.iter_mut() {
            b.1 -= cut;
        }
        self.pos -= cut;
        self.cursor = 0;
    }

    /// Read and inflate the next batch of blocks.
    fn fill(&mut self, want: usize) -> io::Result<()> {
        self.compact();
        let start = self.next_coff;
        let target = self.batch.max(want / 2).max(1 << 16);
        self.batch = (self.batch * 2).min(MAX_BATCH);
        self.file.seek(SeekFrom::Start(start))?;
        let mut comp: Vec<u8> = Vec::new();
        let mut raw: Vec<RawBlock> = Vec::new();
        let mut at = 0usize;
        let mut file_end = false;
        loop {
            let old = comp.len();
            let chunk = if old == 0 { target } else { 1 << 16 };
            comp.resize(old + chunk, 0);
            let mut got = 0;
            while got < chunk {
                let n = self.file.read(&mut comp[old + got..])?;
                if n == 0 {
                    file_end = true;
                    break;
                }
                got += n;
            }
            comp.truncate(old + got);
            while at < comp.len() {
                match parse_block(&comp, at)? {
                    Some((bsize, hdr, isz)) => {
                        raw.push(RawBlock {
                            coff: start + at as u64,
                            data: (at + hdr, at + bsize - 8),
                            isize: isz,
                        });
                        at += bsize;
                    }
                    None => break,
                }
            }
            if file_end || (!raw.is_empty() && comp.len() >= target) {
                break;
            }
        }
        if raw.is_empty() {
            self.eof = true;
            return Ok(());
        }
        let total: usize = raw.iter().map(|b| b.isize).sum();
        let base = self.buf.len();
        self.buf.reserve(total);
        // SAFETY: u8 needs no initialisation, and every byte of the new part is
        // written by `inflate` below (it fails unless a block fills its slice); on
        // failure the length is put back.
        #[allow(clippy::uninit_vec)]
        unsafe {
            self.buf.set_len(base + total);
        }
        let done: io::Result<()> = {
            // one output slice per block, inflated in parallel
            let mut rest = &mut self.buf[base..];
            let mut jobs: Vec<(&[u8], &mut [u8])> = Vec::with_capacity(raw.len());
            for b in &raw {
                let (a, r) = std::mem::take(&mut rest).split_at_mut(b.isize);
                jobs.push((&comp[b.data.0..b.data.1], a));
                rest = r;
            }
            if jobs.len() >= 4 {
                jobs.into_par_iter().try_for_each(|(src, dst)| inflate(src, dst))
            } else {
                jobs.into_iter().try_for_each(|(src, dst)| inflate(src, dst))
            }
        };
        if let Err(e) = done {
            self.buf.truncate(base);
            return Err(e);
        }
        let mut off = base;
        for b in &raw {
            self.blocks.push((b.coff, off));
            off += b.isize;
        }
        self.next_coff = start + at as u64;
        Ok(())
    }

    /// Take `n` bytes at the read position (call `ensure` first).
    pub fn take(&mut self, n: usize) -> &[u8] {
        let s = self.pos;
        self.pos += n;
        &self.buf[s..s + n]
    }
}
