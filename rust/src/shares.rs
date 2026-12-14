//! Per-base shares for a BAM's coverage track (qian 2026-12-14): how many reads
//! differ from the reference at each base (mismatch share, by base), and for
//! modBAMs how many 5mC calls are methylated at each C. One pass over the reads
//! of a stretch of a sequence; only bases inside [start, end) are counted, so
//! stretches next to each other can be scanned apart and joined.

use std::io;

use crate::bam::{Aux, Reader, Rec};

pub struct Shares {
    /// pos, depth, A, C, G, T, deleted: bases where the reads differ enough
    pub mismatch: Vec<[i64; 7]>,
    /// pos, calls, methylated: every reference base with a 5mC call
    pub methyl: Vec<[i64; 3]>,
    /// reads with MM tags were seen
    pub mod_reads: u64,
}

#[inline]
fn code(b: u8) -> usize {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 4,
    }
}

#[inline]
fn comp(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        b'U' => b'A',
        x => x,
    }
}

fn ml_values(v: &Aux) -> Option<Vec<u8>> {
    match v {
        Aux::B(sub, raw) if *sub == b'C' || *sub == b'c' => Some(raw.to_vec()),
        _ => None,
    }
}

/// The 5mC calls of a read: (index in the stored sequence, probability 0-255).
/// ``implicit``: C bases not listed were looked at and are unmodified.
fn methyl_calls(rec: &Rec, seq: &[u8], out: &mut Vec<(usize, u8)>) -> bool {
    let mm = match rec.aux_find(b"MM").or_else(|| rec.aux_find(b"Mm")) {
        Some(Aux::Str(s)) => s,
        _ => return false,
    };
    let ml = rec.aux_find(b"ML").or_else(|| rec.aux_find(b"Ml"))
        .and_then(|v| ml_values(&v)).unwrap_or_default();
    let rev = rec.flag() & 16 != 0;
    let n = seq.len();
    let mut at = 0usize;                       // next unread ML value
    for entry in mm.split(|&c| c == b';') {
        let entry: &[u8] = {
            let mut e = entry;
            while let [b' ' | b'\t', rest @ ..] = e { e = rest; }
            e
        };
        if entry.is_empty() {
            continue;
        }
        let mut parts = entry.split(|&c| c == b',');
        let head = parts.next().unwrap_or(b"");
        if head.len() < 3 || !(head[1] == b'+' || head[1] == b'-') {
            continue;
        }
        let base = head[0].to_ascii_uppercase();
        let mut codes = &head[2..];
        let mut implicit = true;
        if let Some(&last) = codes.last() {
            if last == b'?' { implicit = false; codes = &codes[..codes.len() - 1]; }
            else if last == b'.' { codes = &codes[..codes.len() - 1]; }
        }
        // single-letter codes ("m", "mh"); a ChEBI number is one code
        let ncodes = if !codes.is_empty() && codes.iter().all(|c| c.is_ascii_digit()) {
            1
        } else {
            codes.len().max(1)
        };
        let deltas: Vec<usize> = parts
            .filter_map(|d| std::str::from_utf8(d).ok()?.trim().parse::<usize>().ok())
            .collect();
        let m_slot = if base == b'C' && head[1] == b'+' {
            codes.iter().position(|&c| c == b'm')
        } else {
            None
        };
        let first = at;
        at += deltas.len() * ncodes;
        let Some(slot) = m_slot else { continue };
        if ml.len() < at {
            continue;                           // ML does not fit MM: no calls
        }
        // walk the read as sequenced, over its C bases (G in the stored copy of a
        // reverse read)
        let want = if rev { comp(base) } else { base };
        let mut k = 0usize;                     // which delta
        let mut skip = if deltas.is_empty() { usize::MAX } else { deltas[0] };
        for i in 0..n {
            let si = if rev { n - 1 - i } else { i };
            if seq[si] != want && base != b'N' {
                continue;
            }
            if k >= deltas.len() {
                if implicit {
                    out.push((si, 0));
                    continue;
                }
                break;
            }
            if skip > 0 {
                skip -= 1;
                if implicit {
                    out.push((si, 0));
                }
                continue;
            }
            out.push((si, ml[first + k * ncodes + slot]));
            k += 1;
            skip = if k < deltas.len() { deltas[k] } else { 0 };
        }
    }
    true
}

impl Reader {
    /// Shares of [start, end) of sequence ``tid``; ``refb`` = the reference bases
    /// of [start, end). A base is kept for mismatches when at least ``min_alt``
    /// reads differ there and they are at least ``min_share`` of its depth.
    pub fn share_scan(&mut self, tid: usize, start: i64, end: i64, refb: &[u8], skip: u16,
                      min_share: f64, min_alt: u32) -> io::Result<Shares> {
        let len = (end - start).max(0) as usize;
        let mut counts = vec![0u32; len * 6];
        let mut calls = vec![0u32; len];
        let mut meth = vec![0u32; len];
        let mut mod_reads = 0u64;
        let mut qmap: Vec<i64> = Vec::new();
        let mut mcalls: Vec<(usize, u8)> = Vec::new();
        self.scan(tid, start, end, |rec| {
            if rec.flag() & skip != 0 {
                return true;
            }
            let lseq = rec.l_seq();
            if lseq == 0 {
                return true;
            }
            mcalls.clear();
            // the sequence as letters only for a read with modification tags; the
            // others are read base by base below
            let with_mods = if rec.aux_find(b"MM").is_some() || rec.aux_find(b"Mm").is_some() {
                let seq = rec.seq_bytes();
                methyl_calls(&rec, &seq, &mut mcalls)
            } else {
                false
            };
            if with_mods {
                mod_reads += 1;
                qmap.clear();
                qmap.resize(lseq, -1);
            }
            let packed = rec.seq_packed();
            let cig = if rec.has_cg() { rec.cigar() } else { rec.cigar_fast().collect() };
            let mut r = rec.pos();
            let mut q = 0usize;
            for (op, l) in cig {
                let l = l as i64;
                match op {
                    0 | 7 | 8 => {
                        // 4-bit codes "=ACMGRSVTWYHKDBN": A 1, C 2, G 4, T 8
                        const NIB: [usize; 16] = [4, 0, 1, 4, 2, 4, 4, 4, 3, 4, 4, 4, 4, 4, 4, 4];
                        let a = r.max(start);
                        let b = (r + l).min(end).min(r + (lseq as i64 - q as i64).max(0));
                        let mut p = a;
                        while p < b {
                            let qi = q + (p - r) as usize;
                            let byte = packed[qi >> 1];
                            let nib = if qi & 1 == 0 { byte >> 4 } else { byte & 0xf };
                            counts[(p - start) as usize * 6 + NIB[nib as usize]] += 1;
                            p += 1;
                        }
                        if with_mods {
                            for i in 0..l {
                                let qi = q + i as usize;
                                if qi < qmap.len() {
                                    qmap[qi] = r + i;
                                }
                            }
                        }
                        r += l;
                        q += l as usize;
                    }
                    2 => {
                        let a = r.max(start);
                        let b = (r + l).min(end);
                        let mut p = a;
                        while p < b {
                            counts[(p - start) as usize * 6 + 5] += 1;
                            p += 1;
                        }
                        r += l;
                    }
                    3 => r += l,
                    1 | 4 => q += l as usize,
                    _ => {}
                }
            }
            if with_mods {
                for &(si, prob) in &mcalls {
                    let p = qmap.get(si).copied().unwrap_or(-1);
                    if p < start || p >= end {
                        continue;
                    }
                    let i = (p - start) as usize;
                    calls[i] += 1;
                    if prob >= 128 {
                        meth[i] += 1;
                    }
                }
            }
            true
        })?;
        let mut mismatch = Vec::new();
        let mut methyl = Vec::new();
        for i in 0..len {
            let c = &counts[i * 6..i * 6 + 6];
            let depth: u32 = c.iter().sum();
            if depth > 0 {
                let rb = code(refb.get(i).copied().unwrap_or(b'N'));
                if rb < 4 {
                    let alt = depth - c[rb];
                    if alt >= min_alt && alt as f64 >= min_share * depth as f64 {
                        mismatch.push([start + i as i64, depth as i64, c[0] as i64,
                                       c[1] as i64, c[2] as i64, c[3] as i64, c[5] as i64]);
                    }
                }
            }
            if calls[i] > 0 {
                methyl.push([start + i as i64, calls[i] as i64, meth[i] as i64]);
            }
        }
        Ok(Shares { mismatch, methyl, mod_reads })
    }
}
