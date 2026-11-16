//! Row packing for reads — IGV's AlignmentPacker algorithm.
//!
//! Alignments are bucketed by start; each bucket is a max-heap by length.
//! Rows are filled left-to-right: at each genomic position take the longest
//! unused alignment that starts there, then jump to its end + gap. That puts
//! long reads that start early on the top rows (the IGV "waterfall").

use std::cmp::Reverse;
use std::collections::{BTreeMap, BinaryHeap};

pub fn pack_rows(starts: &[i64], ends: &[i64], gap: i64) -> (Vec<i64>, i64) {
    let mut last_end = Vec::new();
    let mut first_start = Vec::new();
    let rows = pack_right(starts, ends, &mut last_end, &mut first_start, gap);
    (rows, last_end.len() as i64)
}

/// Bucket key → max-heap of (length, then lower index).
type Heap = BinaryHeap<(i64, Reverse<usize>)>;

fn buckets(starts: &[i64], ends: &[i64]) -> BTreeMap<i64, Heap> {
    let mut map: BTreeMap<i64, Heap> = BTreeMap::new();
    for (i, (&s, &e)) in starts.iter().zip(ends).enumerate() {
        map.entry(s)
            .or_default()
            .push((e.saturating_sub(s), Reverse(i)));
    }
    map
}

fn pop_next(map: &mut BTreeMap<i64, Heap>, next_start: i64) -> Option<usize> {
    let key = *map.range(next_start..).next()?.0;
    let heap = map.get_mut(&key)?;
    let (_len, Reverse(idx)) = heap.pop()?;
    if heap.is_empty() {
        map.remove(&key);
    }
    Some(idx)
}

/// Fill existing rows (from each row's ``last_end``), then open new rows —
/// same walk as IGV's ``pack`` for a fresh interval when ``last_end`` is empty.
pub fn pack_right(
    starts: &[i64],
    ends: &[i64],
    last_end: &mut Vec<i64>,
    first_start: &mut Vec<i64>,
    gap: i64,
) -> Vec<i64> {
    let n = starts.len();
    let mut rows = vec![0i64; n];
    if n == 0 {
        return rows;
    }
    let mut map = buckets(starts, ends);
    let mut left = n;

    // Continue each existing row from where it already ends.
    for r in 0..last_end.len() {
        if left == 0 {
            break;
        }
        let mut next = last_end[r] + gap;
        while let Some(i) = pop_next(&mut map, next) {
            rows[i] = r as i64;
            left -= 1;
            if ends[i] > last_end[r] {
                last_end[r] = ends[i];
            }
            if starts[i] < first_start[r] {
                first_start[r] = starts[i];
            }
            next = ends[i] + gap;
        }
    }

    // New rows: each starts scanning from the leftmost remaining start (IGV).
    while left > 0 {
        let r = last_end.len();
        let Some(&range_start) = map.keys().next() else {
            break;
        };
        let mut next = range_start;
        let mut placed = false;
        let mut row_end = i64::MIN;
        let mut row_start = i64::MAX;
        while let Some(i) = pop_next(&mut map, next) {
            rows[i] = r as i64;
            left -= 1;
            placed = true;
            if ends[i] > row_end {
                row_end = ends[i];
            }
            if starts[i] < row_start {
                row_start = starts[i];
            }
            next = ends[i] + gap;
        }
        if !placed {
            break;
        }
        last_end.push(row_end);
        first_start.push(row_start);
    }
    rows
}

/// Mirror of ``pack_right`` for tiles added on the left: bucket by end, walk
/// right-to-left, longest first at each end position.
pub fn pack_left(
    starts: &[i64],
    ends: &[i64],
    last_end: &mut Vec<i64>,
    first_start: &mut Vec<i64>,
    gap: i64,
) -> Vec<i64> {
    let n = starts.len();
    let mut rows = vec![0i64; n];
    if n == 0 {
        return rows;
    }
    // end → max-heap of (length, then lower index)
    let mut map: BTreeMap<i64, Heap> = BTreeMap::new();
    for (i, (&s, &e)) in starts.iter().zip(ends).enumerate() {
        map.entry(e)
            .or_default()
            .push((e.saturating_sub(s), Reverse(i)));
    }

    fn pop_prev(map: &mut BTreeMap<i64, Heap>, next_end: i64) -> Option<usize> {
        let key = *map.range(..=next_end).next_back()?.0;
        let heap = map.get_mut(&key)?;
        let (_len, Reverse(idx)) = heap.pop()?;
        if heap.is_empty() {
            map.remove(&key);
        }
        Some(idx)
    }

    let mut left = n;
    for r in 0..first_start.len() {
        if left == 0 {
            break;
        }
        let mut next = first_start[r] - gap;
        while let Some(i) = pop_prev(&mut map, next) {
            rows[i] = r as i64;
            left -= 1;
            if starts[i] < first_start[r] {
                first_start[r] = starts[i];
            }
            if ends[i] > last_end[r] {
                last_end[r] = ends[i];
            }
            next = starts[i] - gap;
        }
    }

    while left > 0 {
        let r = first_start.len();
        let Some(&range_end) = map.keys().next_back() else {
            break;
        };
        let mut next = range_end;
        let mut placed = false;
        let mut row_end = i64::MIN;
        let mut row_start = i64::MAX;
        while let Some(i) = pop_prev(&mut map, next) {
            rows[i] = r as i64;
            left -= 1;
            placed = true;
            if ends[i] > row_end {
                row_end = ends[i];
            }
            if starts[i] < row_start {
                row_start = starts[i];
            }
            next = starts[i] - gap;
        }
        if !placed {
            break;
        }
        last_end.push(row_end);
        first_start.push(row_start);
    }
    rows
}
