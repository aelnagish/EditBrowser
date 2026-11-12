//! Row packing for reads (the Python ``pack_rows`` / ``_pack_right`` / ``_pack_left``).

use std::cmp::Reverse;
use std::collections::BinaryHeap;

pub fn pack_rows(starts: &[i64], ends: &[i64], gap: i64) -> (Vec<i64>, i64) {
    let mut last_end = Vec::new();
    let mut first_start = Vec::new();
    let rows = pack_right(starts, ends, &mut last_end, &mut first_start, gap);
    (rows, last_end.len() as i64)
}

pub fn pack_right(starts: &[i64], ends: &[i64], last_end: &mut Vec<i64>,
                  first_start: &mut Vec<i64>, gap: i64) -> Vec<i64> {
    let mut free: BinaryHeap<Reverse<(i64, usize)>> =
        last_end.iter().enumerate().map(|(r, &le)| Reverse((le + gap, r))).collect();
    let mut spare: BinaryHeap<Reverse<usize>> = BinaryHeap::new();
    let mut rows = Vec::with_capacity(starts.len());
    for (&s, &e) in starts.iter().zip(ends) {
        while let Some(&Reverse((k, r))) = free.peek() {
            if k > s {
                break;
            }
            free.pop();
            spare.push(Reverse(r));
        }
        let r = match spare.pop() {
            Some(Reverse(r)) => r,
            None => {
                last_end.push(e);
                first_start.push(s);
                last_end.len() - 1
            }
        };
        if e > last_end[r] {
            last_end[r] = e;
        }
        rows.push(r as i64);
        free.push(Reverse((e + gap, r)));
    }
    rows
}

pub fn pack_left(starts: &[i64], ends: &[i64], last_end: &mut Vec<i64>,
                 first_start: &mut Vec<i64>, gap: i64) -> Vec<i64> {
    // a row is free for a read ending at e when its first start - gap >= e
    let mut free: BinaryHeap<(i64, Reverse<usize>)> =
        first_start.iter().enumerate().map(|(r, &fs)| (fs - gap, Reverse(r))).collect();
    let mut spare: BinaryHeap<Reverse<usize>> = BinaryHeap::new();
    let mut rows = vec![0i64; starts.len()];
    let mut order: Vec<usize> = (0..starts.len()).collect();
    order.sort_by_key(|&k| Reverse(ends[k])); // stable, as Python's sorted()
    for i in order {
        let (s, e) = (starts[i], ends[i]);
        while let Some(&(k, Reverse(r))) = free.peek() {
            if k < e {
                break;
            }
            free.pop();
            spare.push(Reverse(r));
        }
        let r = match spare.pop() {
            Some(Reverse(r)) => r,
            None => {
                last_end.push(e);
                first_start.push(s);
                first_start.len() - 1
            }
        };
        if s < first_start[r] {
            first_start[r] = s;
        }
        rows[i] = r as i64;
        free.push((s - gap, Reverse(r)));
    }
    rows
}
