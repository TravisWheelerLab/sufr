//! The long runs of one character in a text, such as the runs of N in hg38.
//!
//! Inside a run of one character `c`, every suffix has the same key, and
//! the merge sort reads each one to the end of its run. The length of the
//! run and the byte after it order most of them. Where two runs of `c`
//! differ in length, the shorter one ends first, at a byte that is not
//! `c`. Its suffix sorts first if that byte is below `c`, and last if it is
//! above. Suffixes with runs of equal length are in the order of what
//! follows their runs, which `AnchorTies::order` decides.

use crate::{
    build::{find_lcp, PAR_GRAIN_SIZE},
    lcp::RangeMin,
};
use rayon::prelude::*;

/// A run of one character at least this long is looked up in `Runs::long`,
/// not counted byte by byte.
// 32 and 128 timed alike on hg38
const LONG_RUN: usize = 64;

/// The run lengths order a run of equal keys only when its first suffix
/// opens with at least this many of one character.
// 4 and 16 timed alike on hg38
pub(crate) const SHORT_RUN: usize = 8;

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
    end_lcps: RangeMin,
}

impl Runs {
    /// The long runs of `text`, which ends in a byte found nowhere else in
    /// it.
    ///
    /// Returns `None` for a text with a run of 2^31 bytes or more, or whose
    /// LCPs do not fit 32 bits.
    pub(crate) fn new(text: &[u8]) -> Option<Self> {
        let long = long_runs(text);
        if long.iter().any(|&(start, end)| end - start >= 1 << 31) {
            return None;
        }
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
        let end_lcps: Option<Vec<u32>> = (0..by_end.len())
            .into_par_iter()
            .map(|place| match place {
                0 => Some(0),
                _ => {
                    let a = long[by_end[place - 1] as usize].1;
                    let b = long[by_end[place] as usize].1;
                    u32::try_from(find_lcp(text, a, b, n, 0, None)).ok()
                }
            })
            .collect();
        Some(Runs {
            long,
            end_place,
            end_lcps: RangeMin::new(end_lcps?),
        })
    }

    pub(crate) fn count(&self) -> usize {
        self.long.len()
    }

    /// The length of the run of the character at `i` that starts at `i`,
    /// and the place among the ends of long runs of the long run that
    /// holds it when that length is `LONG_RUN` or more.
    #[inline]
    pub(crate) fn run_from(&self, text: &[u8], i: usize) -> (usize, Option<u32>) {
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
        (self.long[run].1 - i, Some(self.end_place[run]))
    }

    /// The minimum LCP over the places from `lo` through `hi`.
    #[inline]
    pub(crate) fn end_lcps(&self, lo: usize, hi: usize) -> u32 {
        self.end_lcps.min(lo, hi)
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
    use super::{long_runs, LONG_RUN};
    use fastrand::Rng;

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
}
