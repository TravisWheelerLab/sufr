//! Ordering suffixes with equal keys that open with a run of one character.
//!
//! Inside a long run of one character `c`, such as a run of N, every suffix
//! has the same key, and the merge sort reads each one to the end of its
//! run. The length of the run and the byte after it order most of them.
//! Where two runs of `c` differ in length, the shorter one ends first, at a
//! byte that is not `c`. Its suffix sorts first if that byte is below `c`,
//! and last if it is above. Suffixes with runs of equal length are in the
//! order of what follows their runs.

use crate::{
    build::{find_lcp, merge_sort, PAR_GRAIN_SIZE, PAR_RUN_SIZE},
    io::Int,
    lcp::{LcpCache, RangeMin},
};
use rayon::prelude::*;
use std::cell::RefCell;
use thread_local::ThreadLocal;

/// A run of one character at least this long is looked up in `Runs::long`,
/// not counted byte by byte.
// 32 and 128 timed alike on hg38
const LONG_RUN: usize = 64;

/// The run lengths order a run of equal keys only when its first suffix
/// opens with at least this many of one character.
// 4 and 16 timed alike on hg38
const SHORT_RUN: usize = 8;

/// The long runs of one character in a text, and the order of what follows
/// them.
pub(crate) struct Runs {
    /// The runs of one character of `LONG_RUN` or more, as start and end,
    /// in text order.
    long: Vec<(usize, usize)>,

    /// For each long run, the place of the suffix that starts at its end
    /// among those of all long runs.
    end_place: Vec<u32>,

    /// The LCP of the suffix at each place with the one at the place
    /// before, and 0 at place 0.
    end_lcps: RangeMin<usize>,
}

impl Runs {
    /// The long runs of `text`, which ends in a byte found nowhere else in
    /// it.
    pub(crate) fn new(text: &[u8]) -> Self {
        let long = long_runs(text);
        let mut by_end: Vec<u32> = (0..long.len() as u32).collect();
        // TODO: whole suffixes compared, so many long runs followed by
        // the same long repeat read that repeat at every comparison
        by_end.par_sort_unstable_by(|&a, &b| {
            text[long[a as usize].1..].cmp(&text[long[b as usize].1..])
        });
        let mut end_place = vec![0u32; long.len()];
        for (place, &run) in by_end.iter().enumerate() {
            end_place[run as usize] = place as u32;
        }
        let n = text.len();
        let end_lcps = (0..by_end.len())
            .into_par_iter()
            .map(|place| match place {
                0 => 0,
                _ => {
                    let a = long[by_end[place - 1] as usize].1;
                    let b = long[by_end[place] as usize].1;
                    find_lcp(text, a, b, n, 0, None)
                }
            })
            .collect();
        Runs {
            long,
            end_place,
            end_lcps: RangeMin::new(end_lcps),
        }
    }

    pub(crate) fn count(&self) -> usize {
        self.long.len()
    }

    /// The length of the run of the character at `i` that starts at `i`,
    /// and the long run that holds it when that length is `LONG_RUN` or
    /// more.
    #[inline]
    fn run_from(&self, text: &[u8], i: usize) -> (usize, Option<usize>) {
        let c = text[i];
        let stop = (i + LONG_RUN).min(text.len());
        let mut end = i + 1;
        while end < stop && text[end] == c {
            end += 1;
        }
        if end - i < LONG_RUN {
            return (end - i, None);
        }
        let run = self.long.partition_point(|&(start, _)| start <= i) - 1;
        (self.long[run].1 - i, Some(run))
    }

    /// Order the suffixes in `sa`, which have equal keys, and give each one
    /// after the first its LCP in `lcp`.
    ///
    /// Returns `false`, with `sa` and `lcp` as they were, when the first
    /// suffix opens with fewer than `SHORT_RUN` of one character.
    pub(crate) fn order<W: Int>(
        &self,
        text: &[u8],
        sa: &mut [W],
        lcp: &mut [W],
        lcp_cache: &ThreadLocal<RefCell<LcpCache>>,
    ) -> bool {
        let first = sa[0].to_usize();
        let c = text[first];
        if self.run_from(text, first).0 < SHORT_RUN {
            return false;
        }
        // the code puts runs followed by a smaller byte first, by rising
        // length, then runs followed by a larger byte, by falling length.
        // among long runs of one length, the place of each run's end
        // decides. short runs get u32::MAX and go to the merge sort
        let entry = |&suffix: &W| -> (u64, u32, W) {
            let i = suffix.to_usize();
            let (length, long) = self.run_from(text, i);
            let code = match text.get(i + length) {
                Some(&after) if after > c => u64::MAX - length as u64,
                _ => length as u64,
            };
            let place = long.map_or(u32::MAX, |run| self.end_place[run]);
            (code, place, suffix)
        };
        let mut run: Vec<(u64, u32, W)> = match sa.len() > PAR_RUN_SIZE {
            true => sa
                .par_iter()
                .with_min_len(PAR_GRAIN_SIZE)
                .map(entry)
                .collect(),
            false => sa.iter().map(entry).collect(),
        };
        match run.len() > PAR_RUN_SIZE {
            true => run.par_sort_unstable(),
            false => run.sort_unstable(),
        }
        let length = |code: u64| match code < 1 << 63 {
            true => code as usize,
            false => (u64::MAX - code) as usize,
        };
        // the LCP of each suffix with the one before it, except inside a
        // group of short runs of one length, which the merge sort fills
        let shared = |k: usize| -> W {
            let ((code_a, place_a, _), (code_b, place_b, _)) = (run[k - 1], run[k]);
            if code_a != code_b {
                // the shorter run ends where the longer one goes on
                return W::from_usize(length(code_a).min(length(code_b)));
            }
            if place_b == u32::MAX {
                return W::default();
            }
            // the places of the ends rise along a group
            let ends = self.end_lcps.min(place_a as usize + 1, place_b as usize);
            W::from_usize(length(code_a) + ends)
        };
        match run.len() > PAR_RUN_SIZE {
            true => {
                sa.par_iter_mut()
                    .zip(&run)
                    .with_min_len(PAR_GRAIN_SIZE)
                    .for_each(|(slot, &(_, _, suffix))| *slot = suffix);
                lcp[1..]
                    .par_iter_mut()
                    .enumerate()
                    .with_min_len(PAR_GRAIN_SIZE)
                    .for_each(|(k, slot)| *slot = shared(k + 1));
            }
            false => {
                for (slot, &(_, _, suffix)) in sa.iter_mut().zip(&run) {
                    *slot = suffix;
                }
                for (k, slot) in lcp[1..].iter_mut().enumerate() {
                    *slot = shared(k + 1);
                }
            }
        }
        lcp[0] = W::default();

        let mut start = 0;
        for group in run.chunk_by(|a, b| a.0 == b.0) {
            let end = start + group.len();
            if group[0].1 == u32::MAX && group.len() > 1 {
                let before = lcp[start];
                merge_sort(
                    text,
                    &mut sa[start..end].to_vec(),
                    &mut lcp[start..end].to_vec(),
                    &mut sa[start..end],
                    &mut lcp[start..end],
                    lcp_cache,
                );
                lcp[start] = before;
            }
            start = end;
        }
        true
    }
}

/// The runs of one character of `LONG_RUN` or more in `text`, as start and
/// end, in text order.
///
/// Such a run covers two consecutive multiples of `LONG_RUN / 2` and every
/// position between them, so only those multiples are probed. The first
/// such pair in a run finds the run's ends and reports it.
fn long_runs(text: &[u8]) -> Vec<(usize, usize)> {
    const STEP: usize = LONG_RUN / 2;
    let n = text.len();
    (0..n / STEP)
        .into_par_iter()
        .with_min_len(PAR_GRAIN_SIZE)
        .filter_map(|probe| {
            let at = probe * STEP;
            if at + STEP >= n {
                return None;
            }
            let c = text[at];
            if text[at + STEP] != c || text[at..at + STEP].iter().any(|&x| x != c) {
                return None;
            }
            let mut start = at;
            while start > 0 && text[start - 1] == c {
                start -= 1;
                if at - start >= STEP {
                    // the pair before this one lies in the run too
                    return None;
                }
            }
            let mut end = at + STEP + 1;
            while end < n && text[end] == c {
                end += 1;
            }
            (end - start >= LONG_RUN).then_some((start, end))
        })
        .collect()
}

#[cfg(test)]
mod test {
    use super::{long_runs, Runs, LONG_RUN, SHORT_RUN};
    use fastrand::Rng;
    use thread_local::ThreadLocal;

    // runs of N, A and T of lengths on both sides of SHORT_RUN and
    // LONG_RUN, some of one length with the same bytes after them,
    // between random DNA and record ends
    fn text(rng: &mut Rng, pieces: usize) -> Vec<u8> {
        let mut text = vec![];
        for _ in 0..pieces {
            let c = b"NAT"[rng.usize(..3)];
            let len = [7, 8, 9, 21, 63, 64, 65, 200, 200, 700][rng.usize(..10)];
            text.extend(std::iter::repeat_n(c, len));
            match rng.usize(..4) {
                0 => text.extend_from_slice(b"GATTACA"),
                1 => text.push(b'%'),
                _ => {
                    for _ in 0..1 + rng.usize(..30) {
                        text.push(b"ACGT"[rng.usize(..4)]);
                    }
                }
            }
        }
        text.push(b'$');
        text
    }

    #[test]
    fn long_runs_are_all_found() {
        let mut rng = Rng::with_seed(3);
        for _ in 0..100 {
            let text = text(&mut rng, 30);
            let mut want = vec![];
            let mut start = 0;
            for i in 1..=text.len() {
                if i == text.len() || text[i] != text[start] {
                    if i - start >= LONG_RUN {
                        want.push((start, i));
                    }
                    start = i;
                }
            }
            assert_eq!(long_runs(&text), want);
        }
    }

    #[test]
    fn suffixes_that_open_with_a_run_come_out_in_suffix_order() {
        let mut rng = Rng::with_seed(29);
        let cache = ThreadLocal::new();
        for round in 0..20 {
            let text = text(&mut rng, 40);
            let runs = Runs::new(&text);
            let mut sorted: Vec<u32> = (0..text.len() as u32).collect();
            sorted.sort_by_key(|&i| &text[i as usize..]);
            // the suffixes that share their first SHORT_RUN bytes, as a
            // build groups them by key, handed over in text order
            let head = |i: u32| {
                let i = i as usize;
                &text[i..(i + SHORT_RUN).min(text.len())]
            };
            for group in sorted.chunk_by(|&a, &b| head(a) == head(b)) {
                if group.len() < 2 {
                    continue;
                }
                let first = head(group[0]);
                let in_run =
                    first.len() == SHORT_RUN && first.iter().all(|&b| b == first[0]);
                let mut sa = group.to_vec();
                sa.sort_unstable();
                let mut lcp = vec![u32::MAX; sa.len()];
                let label = format!("round {round}, from {}", group[0]);
                assert_eq!(
                    runs.order(&text, &mut sa, &mut lcp, &cache),
                    in_run,
                    "{label}"
                );
                if !in_run {
                    continue;
                }
                assert_eq!(sa, group, "{label}");
                assert_eq!(lcp[0], 0, "{label}");
                for k in 1..sa.len() {
                    let (a, b) = (&text[sa[k - 1] as usize..], &text[sa[k] as usize..]);
                    let want = a.iter().zip(b).take_while(|(x, y)| x == y).count();
                    assert_eq!(lcp[k] as usize, want, "{label}, at {k}");
                }
            }
        }
    }
}
