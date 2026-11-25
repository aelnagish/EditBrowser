//! Fixed read rows for a whole sequence: every read gets its row once, from the
//! reads alone (and the filter), so scrolling, stopping and jumping show the same
//! rows. Long reads (ONT, PacBio) are placed longest first, each in the lowest row
//! free over its whole span, so they sit on top as in IGV; short reads are placed
//! in file order in the lowest free row (the same thing when reads are about as
//! long as each other, and fast at any depth).

use std::cmp::Reverse;
use std::collections::{BTreeMap, BinaryHeap, HashMap};

/// One read the view shows (a decoded tile's read that passed the filter): start, end.
pub type Shown = (i32, i32);

/// "view as pairs": a shown read whose mate shares its row: (read index, mate start,
/// hash of the read name), in read order.
pub type Mate = (u32, i32, u64);

/// Reads placed as one: a read alone, or the two reads of a pair.
struct Unit {
    start: i64,
    end: i64,
}

/// Long-read layout only up to this many rows (deeper: file order, which is fast).
pub const LONG_MAX_DEPTH: i64 = 400;
/// Reads this long (median) or longer are laid out longest first.
pub const LONG_MEDIAN: i64 = 1000;

/// Rows of `reads` (in file order) and the number of rows; `mode` 0 = choose,
/// 1 = file order, 2 = longest first. Returns (rows, n_rows, longest first used).
pub fn layout(reads: &[Shown], mates: &[Mate], gap: i64, mode: u8) -> (Vec<i32>, i32, bool) {
    // units: pairs share one, laid out as one span
    let mut units: Vec<Unit> = Vec::with_capacity(reads.len());
    let mut unit_of: Vec<u32> = Vec::new();          // empty: unit i is read i
    if !mates.is_empty() {
        unit_of = Vec::with_capacity(reads.len());
        let mut waiting: HashMap<u64, u32> = HashMap::new();
        let mut m = mates.iter().peekable();
        for (i, &(s, e)) in reads.iter().enumerate() {
            let (s, e) = (s as i64, e as i64);
            if let Some(&&(mi, mpos, key)) = m.peek() {
                if mi as usize == i {
                    m.next();
                    if let Some(u) = waiting.remove(&key) {
                        unit_of.push(u);
                        continue;
                    }
                    let mpos = mpos as i64;
                    let mut end = e;
                    if mpos >= s {
                        end = end.max(mpos + (e - s));
                        waiting.insert(key, units.len() as u32);
                    }
                    unit_of.push(units.len() as u32);
                    units.push(Unit { start: s, end });
                    continue;
                }
            }
            unit_of.push(units.len() as u32);
            units.push(Unit { start: s, end: e });
        }
    } else {
        units.extend(reads.iter().map(|&(s, e)| Unit { start: s as i64, end: e as i64 }));
    }
    let long = match mode {
        1 => false,
        2 => true,
        _ => wants_long(reads, &units, gap),
    };
    let (urows, n) = if long { longest_first(&units, gap) } else { file_order(&units, gap) };
    if unit_of.is_empty() {
        return (urows, n, long);
    }
    (unit_of.iter().map(|&u| urows[u as usize]).collect(), n, long)
}

fn wants_long(reads: &[Shown], units: &[Unit], gap: i64) -> bool {
    if reads.is_empty() {
        return false;
    }
    let mut lens: Vec<i32> = reads.iter().map(|r| r.1 - r.0).collect();
    let mid = lens.len() / 2;
    let (_, m, _) = lens.select_nth_unstable(mid);
    if (*m as i64) < LONG_MEDIAN {
        return false;
    }
    // the most reads over one base: the rows needed at least
    let mut ev: Vec<(i64, i32)> = Vec::with_capacity(units.len() * 2);
    for u in units {
        ev.push((u.start, 1));
        ev.push((u.end + gap, -1));
    }
    ev.sort_unstable();
    let mut d = 0i64;
    for (_, x) in ev {
        d += x as i64;
        if d > LONG_MAX_DEPTH {
            return false;
        }
    }
    true
}

/// File order, lowest free row (IGV's rows for reads of one length).
fn file_order(units: &[Unit], gap: i64) -> (Vec<i32>, i32) {
    let mut rows = vec![0i32; units.len()];
    let mut busy: BinaryHeap<Reverse<(i64, i32)>> = BinaryHeap::new();   // (free from, row)
    let mut spare: BinaryHeap<Reverse<i32>> = BinaryHeap::new();
    let mut n = 0i32;
    for (i, u) in units.iter().enumerate() {
        while let Some(&Reverse((at, r))) = busy.peek() {
            if at > u.start {
                break;
            }
            busy.pop();
            spare.push(Reverse(r));
        }
        let r = match spare.pop() {
            Some(Reverse(r)) => r,
            None => {
                n += 1;
                n - 1
            }
        };
        rows[i] = r;
        busy.push(Reverse((u.end + gap, r)));
    }
    (rows, n)
}

/// Longest first (ties: leftmost), each in the lowest row free over its whole span.
fn longest_first(units: &[Unit], gap: i64) -> (Vec<i32>, i32) {
    let mut order: Vec<usize> = (0..units.len()).collect();
    order.sort_by_key(|&i| (Reverse(units[i].end - units[i].start), units[i].start, i));
    let mut rows = vec![0i32; units.len()];
    let mut taken: Vec<BTreeMap<i64, i64>> = Vec::new();   // per row: start -> end
    for i in order {
        let (s, e) = (units[i].start, units[i].end);
        let mut r = 0;
        while r < taken.len() {
            let row = &taken[r];
            let left_ok = row.range(..s).next_back().map_or(true, |(_, &pe)| pe + gap <= s);
            let right_ok = left_ok
                && row.range(s..).next().map_or(true, |(&ns, _)| e + gap <= ns);
            if right_ok {
                break;
            }
            r += 1;
        }
        if r == taken.len() {
            taken.push(BTreeMap::new());
        }
        taken[r].insert(s, e);
        rows[i] = r as i32;
    }
    (rows, taken.len() as i32)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn long_reads_go_on_top() {
        let reads = vec![(0, 100), (50, 5000), (200, 300)];
        let (rows, n, long) = layout(&reads, &[], 2, 2);
        assert!(long);
        assert_eq!(rows, vec![1, 0, 1]);
        assert_eq!(n, 2);
    }

    #[test]
    fn file_order_is_lowest_free_row() {
        let reads = vec![(0, 100), (10, 50), (52, 60), (101, 120)];
        let (rows, n, _) = layout(&reads, &[], 2, 1);
        assert_eq!(rows, vec![0, 1, 1, 1]);
        assert_eq!(n, 2);
    }

    #[test]
    fn mates_share_a_row() {
        let reads = vec![(0, 100), (150, 250), (300, 400)];
        let mates = vec![(0, 300, 7), (2, 0, 7)];
        let (rows, _, _) = layout(&reads, &mates, 2, 1);
        assert_eq!(rows[0], rows[2]);
        assert_ne!(rows[1], rows[0]);
    }
}
