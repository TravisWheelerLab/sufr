//! Ordering suffixes whose keys are equal without reading far into the text.
//!
//! The suffixes of a run of equal keys share their first characters, and in
//! a collection of similar genomes they often share thousands more. The
//! merge sort orders such a run by reading the text until two suffixes
//! differ, and so its work grows with the length of what they share. Here a
//! run is ordered by a short read and one comparison of integers.
//!
//! An *anchor* is a position whose next `window` bytes hash into one part
//! in `spacing` of the hash range, and are not all one character. Whether a
//! position is an anchor depends only on the text from that position on. So
//! two suffixes that agree as far as the first anchor of one of them, and
//! through its window, both have their first anchor at that offset, and
//! from there on their order is the order of the two anchors' suffixes.
//! [`Anchors::new`] ranks the suffixes of all anchors once. To compare two
//! suffixes, [`Anchors::order`] compares their bytes as far as the nearer
//! first anchor and its window, and then the ranks of those anchors.
//!
//! The ranks come from the *phrases* of the text: a phrase runs from one
//! anchor through the window of the next. No phrase is a prefix of another,
//! because a phrase that held a shorter one at its start would hold the
//! anchor that ends the shorter one. So the suffixes of two anchors are in
//! the order of their sequences of phrases. The phrases are sorted and
//! named by their place, and prefix doubling over the names gives the
//! ranks: each round orders the anchors by twice as many phrases as the one
//! before.
//!
//! A long run of one character holds no anchor, and the suffixes inside it
//! would each be compared to the end of the run. Those are ordered by the
//! lengths of their runs instead: see [`Anchors::order`].

use crate::{build::PAR_GRAIN_SIZE, io::Int, lcp};
use rayon::prelude::*;
use std::{
    cmp::Ordering,
    sync::atomic::{AtomicBool, Ordering::Relaxed},
};

/// What decides the anchors and how far a suffix may be from one.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Sampling {
    /// The bytes that decide whether a position is an anchor.
    pub window: usize,
    /// One position in this many is an anchor, on average.
    pub spacing: u64,
    /// A suffix with no anchor within this many bytes is compared without
    /// one.
    pub far: usize,
}

impl Default for Sampling {
    fn default() -> Self {
        Sampling {
            // windows of 12 to 32 bytes timed alike on ecoli200
            // and hg38
            window: 16,
            // one in 64 timed slower and one in 256 no faster,
            // on mtb200 and CHM13
            spacing: 128,
            // 1,024 and 16,384 timed alike on ecoli200 and hg38
            far: 4096,
        }
    }
}

/// A run of one character this long is looked up in a table, not counted.
// 32 and 128 timed alike on hg38
const LONG_RUN: usize = 64;

/// The suffixes of a run of equal keys are taken by the lengths of their
/// runs of one character when the first of them opens with this many of it.
// 4 and 16 timed alike on hg38
const SHORT_RUN: usize = 8;

/// A run of equal keys with more suffixes than this that have no anchor
/// near is left to the merge sort.
//
// the suffixes of hg38 that open with N hold 516 such
// suffixes. at 512 hg38 took 59 s and at 1,024 and above
// 23 s, so 1,024 leaves a factor of 2. CHM13 and hs1 have
// no run with more than 100. on a synthetic text of low
// complexity records the merge sort beat the anchors from
// 500 such suffixes on, by 2 to 2.4 times
const MOST_FAR: usize = 1024;

/// A run of equal keys longer than this is ordered on all threads.
// 2^14, 2^16 and 2^18 timed alike on mtb200, ecoli200 and hg38
const PARALLEL: usize = 1 << 16;

/// The anchors of a text with the ranks of their suffixes, and its long
/// runs of one character.
pub(crate) struct Anchors {
    window: usize,
    far: usize,
    /// One bit per position of the text, set at the anchors.
    bits: Vec<u64>,
    /// The number of anchors before each word of `bits`.
    before: Vec<u32>,
    /// For each anchor in text order, one more than the number of anchors
    /// whose suffixes sort before its own.
    rank: Vec<u32>,
    /// The LCP of each anchor's suffix with the one ranked before it, held
    /// when the build writes LCPs.
    lcps: Option<RangeMin>,
    /// The runs of one character of `LONG_RUN` or more, as start and end,
    /// in text order.
    long_runs: Vec<(usize, usize)>,
    /// For each long run, the place of the suffix that starts at its end
    /// among those of all long runs.
    end_place: Vec<u32>,
    /// The LCP of each of those suffixes with the one placed before it,
    /// held when the build writes LCPs.
    end_lcps: Option<RangeMin>,
    /// Whether the lengths of runs fit the codes that `order` sorts by.
    use_runs: bool,
}

/// What `order` holds for one suffix of a run of equal keys: the suffix; a
/// code for the length of its opening run of one character, 0 when run
/// lengths are not in use; and, for what follows that run, either the
/// distance to the first anchor and that anchor's rank, or `LONG` and the
/// place of the long run's end, or `FAR`.
type Entry<W> = (W, u32, u32, u32);
const FAR: u32 = u32::MAX;
const LONG: u32 = u32::MAX - 1;

impl Anchors {
    /// The anchors of `text`, which ends in a character found nowhere else
    /// in it. `with_lcp` says whether `order` will be asked for LCPs.
    ///
    /// Returns `None` for a text whose anchors or LCPs do not fit 32 bits,
    /// which then goes to the merge sort as a whole.
    pub(crate) fn new(text: &[u8], with_lcp: bool) -> Option<Self> {
        Self::with_sampling(text, with_lcp, Sampling::default())
    }

    pub(crate) fn with_sampling(
        text: &[u8],
        with_lcp: bool,
        sampling: Sampling,
    ) -> Option<Self> {
        let Sampling {
            window,
            spacing,
            far,
        } = sampling;
        let n = text.len();
        let bits = anchor_bits(text, window, spacing);
        let mut before = Vec::with_capacity(bits.len() + 1);
        let mut total = 0u64;
        for &word in &bits {
            before.push(total as u32);
            total += word.count_ones() as u64;
        }
        if total >= LONG as u64 {
            return None;
        }
        before.push(total as u32);
        let m = total as usize;

        const WORDS: usize = 1 << 12;
        let starts: Vec<usize> = bits
            .par_chunks(WORDS)
            .enumerate()
            .flat_map_iter(|(chunk, words)| {
                let mut out = Vec::with_capacity(words.len());
                for (at, &word) in words.iter().enumerate() {
                    let mut word = word;
                    while word != 0 {
                        out.push(
                            (chunk * WORDS + at) * 64 + word.trailing_zeros() as usize,
                        );
                        word &= word - 1;
                    }
                }
                out
            })
            .collect();
        let phrase = |i: u32| {
            let i = i as usize;
            let end = match starts.get(i + 1) {
                Some(next) => (next + window).min(n),
                None => n,
            };
            &text[starts[i]..end]
        };

        // Sort the phrases on their first 16 bytes, read once, and compare
        // whole phrases only where those tie.
        let mut keyed: Vec<(u64, u64, u32)> = (0..m as u32)
            .into_par_iter()
            .with_min_len(PAR_GRAIN_SIZE)
            .map(|i| {
                let start = starts[i as usize];
                let end = (start + 16).min(n);
                let mut bytes = [0u8; 16];
                bytes[..end - start].copy_from_slice(&text[start..end]);
                let key = u128::from_be_bytes(bytes);
                ((key >> 64) as u64, key as u64, i)
            })
            .collect();
        keyed.par_sort_unstable_by(|a, b| {
            (a.0, a.1)
                .cmp(&(b.0, b.1))
                .then_with(|| phrase(a.2).cmp(phrase(b.2)))
        });
        // The name of a phrase is one more than the number of phrases that
        // sort before it, so equal phrases share a name.
        let new: Vec<bool> = (0..m)
            .into_par_iter()
            .with_min_len(PAR_GRAIN_SIZE)
            .map(|at| at == 0 || phrase(keyed[at - 1].2) != phrase(keyed[at].2))
            .collect();
        let mut names = vec![0u32; m];
        let mut name = 0;
        for (at, &(_, _, i)) in keyed.iter().enumerate() {
            if new[at] {
                name = at as u32 + 1;
            }
            names[i as usize] = name;
        }
        drop((keyed, new));
        let rank = double(names);

        let overflow = AtomicBool::new(false);
        let fit = |l: usize| -> u32 {
            if l > u32::MAX as usize {
                overflow.store(true, Relaxed);
            }
            l as u32
        };
        let lcps = with_lcp.then(|| {
            // Walk the anchors in text order. When an anchor shares `l`
            // characters with the anchor ranked before it, and the next
            // anchor is `gap` further on, the suffix `gap` after that
            // predecessor is an anchor's too if `l` reaches `gap` and the
            // window, and it shares `l - gap` characters with the next
            // anchor's. The anchor ranked before the next one shares at
            // least as many, so the comparison starts there.
            let mut by_rank = vec![0u32; m];
            for (i, &r) in rank.iter().enumerate() {
                by_rank[r as usize - 1] = i as u32;
            }
            const CHUNK: usize = 1 << 14;
            let found: Vec<Vec<(u32, u32)>> = (0..m.div_ceil(CHUNK))
                .into_par_iter()
                .map(|chunk| {
                    let first = chunk * CHUNK;
                    let mut out = Vec::with_capacity(CHUNK);
                    let mut l = 0usize;
                    for i in first..(first + CHUNK).min(m) {
                        let place = rank[i] as usize - 1;
                        if place == 0 {
                            l = 0;
                            continue;
                        }
                        let gap = match i > first {
                            true => starts[i] - starts[i - 1],
                            false => usize::MAX,
                        };
                        l = match l >= gap.saturating_add(window) {
                            true => l - gap,
                            false => 0,
                        };
                        let (a, b) = (starts[i], starts[by_rank[place - 1] as usize]);
                        l += lcp::lcp(&text[a + l..], &text[b + l..], None);
                        out.push((place as u32, fit(l)));
                    }
                    out
                })
                .collect();
            let mut values = vec![0u32; m];
            for (place, l) in found.into_iter().flatten() {
                values[place as usize] = l;
            }
            RangeMin::new(values)
        });

        let long_runs = long_runs(text);
        // The suffixes that start at the end of each long run, in order.
        let mut by_end: Vec<u32> = (0..long_runs.len() as u32).collect();
        // TODO: whole suffixes are compared, so many long runs followed
        // by the same long repeat read that repeat at every comparison
        by_end.par_sort_unstable_by(|&a, &b| {
            text[long_runs[a as usize].1..].cmp(&text[long_runs[b as usize].1..])
        });
        let mut end_place = vec![0u32; long_runs.len()];
        for (place, &run) in by_end.iter().enumerate() {
            end_place[run as usize] = place as u32;
        }
        let end_lcps = with_lcp.then(|| {
            RangeMin::new(
                (0..by_end.len())
                    .into_par_iter()
                    .with_min_len(PAR_GRAIN_SIZE)
                    .map(|place| match place {
                        0 => 0,
                        _ => {
                            let a = long_runs[by_end[place - 1] as usize].1;
                            let b = long_runs[by_end[place] as usize].1;
                            fit(lcp::lcp(&text[a..], &text[b..], None))
                        }
                    })
                    .collect(),
            )
        });
        if overflow.load(Relaxed) {
            return None;
        }
        // a code holds a length in 31 bits
        let use_runs = long_runs.iter().all(|&(start, end)| end - start < 1 << 31);

        Some(Anchors {
            window,
            far,
            bits,
            before,
            rank,
            lcps,
            long_runs,
            end_place,
            end_lcps,
            use_runs,
        })
    }

    /// The number of anchors and of long runs of one character.
    pub(crate) fn counts(&self) -> (usize, usize) {
        (self.rank.len(), self.long_runs.len())
    }

    /// The distance from `i` to the first anchor at or after it, and that
    /// anchor's rank. Where the text ends first, the distance to its end
    /// and 0; where no anchor is within `far`, `FAR`.
    #[inline]
    fn next(&self, n: usize, i: usize) -> (u32, u32) {
        let mut word = i / 64;
        let last = (i + self.far) / 64 + 1;
        let mut bits = self.bits[word] & (!0u64 << (i % 64));
        while bits == 0 {
            word += 1;
            if word >= self.bits.len() {
                return match n - i > self.far {
                    true => (FAR, 0),
                    false => ((n - i) as u32, 0),
                };
            }
            if word > last {
                return (FAR, 0);
            }
            bits = self.bits[word];
        }
        let bit = bits.trailing_zeros();
        let at = word * 64 + bit as usize;
        if at - i > self.far {
            return (FAR, 0);
        }
        let index =
            self.before[word] + (self.bits[word] & ((1u64 << bit) - 1)).count_ones();
        ((at - i) as u32, self.rank[index as usize])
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
        // the long run that holds `i` is the last to start at or before it
        let run = self.long_runs.partition_point(|&(start, _)| start <= i) - 1;
        let (start, end) = self.long_runs[run];
        debug_assert!(start <= i && i < end);
        (end - i, Some(run))
    }

    /// Order the suffixes in `sa`, which have equal keys and so open with
    /// the same character. When the anchors hold LCPs, give each suffix
    /// after the first its LCP with the one before it in `lcp`, and the
    /// first 0.
    ///
    /// Returns `false`, with `sa` and `lcp_out` as they were, for a run that
    /// the merge sort should order: one with suffixes that have no anchor
    /// near.
    ///
    /// Without run lengths, two suffixes are compared as far as the nearer
    /// first anchor and its window, and then by the ranks of those anchors.
    ///
    /// Run lengths are used when the first suffix opens with `SHORT_RUN` or
    /// more of one character `c`. Where two suffixes have runs of `c` of
    /// different lengths, the one whose run ends first decides the order
    /// with the character after its run: below `c` it sorts first, above
    /// `c` it sorts last. So a code orders them without a look at the
    /// text: the suffixes followed by a smaller character by rising length,
    /// then those followed by a larger one by falling length. Two suffixes
    /// with runs of one length are in the order of what follows their
    /// runs. For long runs that is the order of the runs' ends, sorted
    /// when the anchors were built, and otherwise the anchors decide it as
    /// above.
    pub(crate) fn order<W: Int>(
        &self,
        text: &[u8],
        sa: &mut [W],
        lcp_out: &mut [W],
    ) -> bool {
        let n = text.len();
        let window = self.window;
        let first = sa[0].to_usize();
        let c = text[first];
        let runs = self.use_runs && self.run_from(text, first).0 >= SHORT_RUN;
        let entry = |&suffix: &W| -> Entry<W> {
            let i = suffix.to_usize();
            if !runs {
                let (distance, rank) = self.next(n, i);
                return (suffix, 0, distance, rank);
            }
            debug_assert_eq!(text[i], c);
            let (length, long) = self.run_from(text, i);
            let code = match text.get(i + length) {
                Some(&after) if after > c => u32::MAX - length as u32,
                _ => length as u32,
            };
            match long {
                Some(run) => (suffix, code, LONG, self.end_place[run]),
                None if i + length >= n => (suffix, code, 0, 0),
                None => {
                    let (distance, rank) = self.next(n, i + length);
                    (suffix, code, distance, rank)
                }
            }
        };
        let mut run: Vec<Entry<W>> = match sa.len() > PARALLEL {
            true => sa
                .par_iter()
                .with_min_len(PAR_GRAIN_SIZE)
                .map(entry)
                .collect(),
            false => sa.iter().map(entry).collect(),
        };
        let lost = run.iter().filter(|x| x.2 == FAR).count();
        if lost > if runs { MOST_FAR } else { 0 } {
            return false;
        }

        let length = |code: u32| match code < 1 << 31 {
            true => code as usize,
            false => (u32::MAX - code) as usize,
        };
        // what follows the runs of two suffixes with equal codes
        let rest = |x: &Entry<W>, y: &Entry<W>| {
            let skip = length(x.1);
            (
                &text[(x.0.to_usize() + skip).min(n)..],
                &text[(y.0.to_usize() + skip).min(n)..],
            )
        };
        let order = |x: &Entry<W>, y: &Entry<W>| -> Ordering {
            x.1.cmp(&y.1).then_with(|| {
                if x.2 == LONG {
                    // equal lengths of LONG_RUN or more: both in long runs
                    return x.3.cmp(&y.3);
                }
                let (a, b) = rest(x, y);
                if x.2 == FAR || y.2 == FAR {
                    return a.cmp(b);
                }
                // Slices that are equal reach an anchor in both suffixes,
                // because no two suffixes agree to the end of the text.
                let reach = x.2.min(y.2) as usize + window;
                a[..reach.min(a.len())]
                    .cmp(&b[..reach.min(b.len())])
                    .then(x.3.cmp(&y.3))
            })
        };
        match run.len() > PARALLEL {
            true => run.par_sort_unstable_by(order),
            false => run.sort_unstable_by(order),
        }

        if let Some(lcps) = &self.lcps {
            let shared = |x: &Entry<W>, y: &Entry<W>| -> usize {
                if x.1 != y.1 {
                    // the shorter run ends where the longer one goes on
                    return length(x.1).min(length(y.1));
                }
                let skip = length(x.1);
                if x.2 == LONG {
                    // the places of the ends rise along the run
                    // end_lcps is held whenever lcps is
                    let ends = self.end_lcps.as_ref().unwrap();
                    let ends = ends.min(x.3 as usize + 1, y.3 as usize);
                    return skip + ends as usize;
                }
                let (a, b) = rest(x, y);
                if x.2 == FAR || y.2 == FAR {
                    return skip + lcp::lcp(a, b, None);
                }
                let reach = x.2.min(y.2) as usize + window;
                let same =
                    lcp::lcp(&a[..reach.min(a.len())], &b[..reach.min(b.len())], None);
                if same < reach {
                    return skip + same;
                }
                // equal through the anchor: the ranks rise along the run
                let anchors = lcps.min(x.3 as usize, y.3 as usize - 1);
                skip + x.2 as usize + anchors as usize
            };
            lcp_out[0] = W::default();
            if run.len() > PARALLEL {
                let values: Vec<W> = (1..run.len())
                    .into_par_iter()
                    .with_min_len(PAR_GRAIN_SIZE)
                    .map(|k| W::from_usize(shared(&run[k - 1], &run[k])))
                    .collect();
                lcp_out[1..].copy_from_slice(&values);
            } else {
                for k in 1..run.len() {
                    lcp_out[k] = W::from_usize(shared(&run[k - 1], &run[k]));
                }
            }
        }
        for (slot, (suffix, _, _, _)) in sa.iter_mut().zip(run) {
            *slot = suffix;
        }
        true
    }
}

/// One bit per position of `text`, set where the `window` bytes from that
/// position hash into one part in `spacing` and are not all one character.
fn anchor_bits(text: &[u8], window: usize, spacing: u64) -> Vec<u64> {
    const BASE: u64 = 0x9E37_79B9_7F4A_7C15;
    let n = text.len();
    // the weight of a window's first byte in its hash
    let top = (1..window).fold(1u64, |top, _| top.wrapping_mul(BASE));
    // the number of positions with a whole window after them
    let windows = (n + 1).saturating_sub(window);
    (0..n / 64 + 1)
        .into_par_iter()
        .with_min_len(PAR_GRAIN_SIZE)
        .map(|word| {
            let start = word * 64;
            let end = (start + 64).min(windows);
            if start >= end {
                return 0;
            }
            let mut hash = text[start..start + window].iter().fold(0u64, |hash, &c| {
                hash.wrapping_mul(BASE).wrapping_add(c as u64)
            });
            let mut bits = 0u64;
            for i in start..end {
                if ((mix(hash) as u128 * spacing as u128) >> 64) == 0
                    && text[i + 1..i + window].iter().any(|&c| c != text[i])
                {
                    bits |= 1 << (i - start);
                }
                if i + 1 < end {
                    hash = hash
                        .wrapping_sub((text[i] as u64).wrapping_mul(top))
                        .wrapping_mul(BASE)
                        .wrapping_add(text[i + window] as u64);
                }
            }
            bits
        })
        .collect()
}

#[inline]
fn mix(mut hash: u64) -> u64 {
    hash ^= hash >> 32;
    hash = hash.wrapping_mul(0xD6E8_FEB8_6659_FD93);
    hash ^ (hash >> 32)
}

/// The ranks of the anchors' suffixes from the names of their phrases, by
/// prefix doubling.
///
/// `rank` starts as the names: for each anchor in text order, one more
/// than the number of anchors whose phrases sort before its own. After a
/// round with step `h`, `rank` orders the anchors by their first `2 * h`
/// phrases, and anchors that agree on those share a rank. An anchor that
/// shares its rank with no other is settled and is not sorted again. No
/// two anchors agree on all their phrases, so every anchor settles.
fn double(mut rank: Vec<u32>) -> Vec<u32> {
    let m = rank.len();
    let mut count = vec![0u32; m + 2];
    for &r in &rank {
        count[r as usize] += 1;
    }
    let mut tied: Vec<u32> = (0..m as u32)
        .into_par_iter()
        .with_min_len(PAR_GRAIN_SIZE)
        .filter(|&i| count[rank[i as usize] as usize] > 1)
        .collect();
    drop(count);
    let mut h = 1usize;
    while !tied.is_empty() {
        // each tied anchor by its rank and the rank of the anchor `h`
        // phrases on; past the last anchor counts as 0
        let mut keyed: Vec<(u32, u32, u32)> = tied
            .par_iter()
            .with_min_len(PAR_GRAIN_SIZE)
            .map(|&i| {
                let after = rank.get(i as usize + h).copied().unwrap_or(0);
                (rank[i as usize], after, i)
            })
            .collect();
        keyed.par_sort_unstable();
        let mut still = Vec::with_capacity(keyed.len());
        let mut start = 0;
        while start < keyed.len() {
            let group = keyed[start].0;
            let mut end = start;
            while end < keyed.len() && keyed[end].0 == group {
                end += 1;
            }
            // within a group, the anchors that agree on `after` take the
            // group's rank plus the number of its anchors before them
            let mut run = start;
            while run < end {
                let mut stop = run;
                while stop < end && keyed[stop].1 == keyed[run].1 {
                    stop += 1;
                }
                let new = group + (run - start) as u32;
                for &(_, _, i) in &keyed[run..stop] {
                    rank[i as usize] = new;
                    if stop - run > 1 {
                        still.push(i);
                    }
                }
                run = stop;
            }
            start = end;
        }
        tied = still;
        h *= 2;
    }
    rank
}

/// The runs of one character of `LONG_RUN` or more in `text`, as start and
/// end, in text order.
///
/// Such a run holds two positions in a row of those `LONG_RUN / 2` apart,
/// so only those are probed. Where two in a row and all between them hold
/// one character, the run's ends are found from there. The first such pair
/// in a run reports it.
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

/// The minimum over any range of a list of values: a table of the minima
/// of blocks of 64 over each power of two of blocks, and a scan inside the
/// two blocks at the ends of the range.
struct RangeMin {
    values: Vec<u32>,
    /// `levels[k][i]` is the minimum of the `2^k` blocks from block `i`.
    levels: Vec<Vec<u32>>,
}

impl RangeMin {
    const BLOCK: usize = 64;

    fn new(values: Vec<u32>) -> Self {
        let blocks: Vec<u32> = values
            .par_chunks(Self::BLOCK)
            .with_min_len(PAR_GRAIN_SIZE)
            .map(|block| block.iter().copied().min().unwrap_or(u32::MAX))
            .collect();
        let mut levels = vec![blocks];
        let mut width = 1;
        while 2 * width <= levels[0].len() {
            let last = levels.last().unwrap();
            let next: Vec<u32> = (0..last.len() - width)
                .into_par_iter()
                .with_min_len(PAR_GRAIN_SIZE)
                .map(|i| last[i].min(last[i + width]))
                .collect();
            levels.push(next);
            width *= 2;
        }
        RangeMin { values, levels }
    }

    /// The minimum of `values[lo..=hi]`.
    #[inline]
    fn min(&self, lo: usize, hi: usize) -> u32 {
        let scan =
            |a: usize, b: usize| self.values[a..=b].iter().copied().min().unwrap();
        let (first, last) = (lo / Self::BLOCK, hi / Self::BLOCK);
        if first == last {
            return scan(lo, hi);
        }
        let ends =
            scan(lo, (first + 1) * Self::BLOCK - 1).min(scan(last * Self::BLOCK, hi));
        if first + 1 == last {
            return ends;
        }
        // the whole blocks between, as two spans of a power of two of them
        let (a, b) = (first + 1, last - 1);
        let level = (b - a + 1).ilog2() as usize;
        let row = &self.levels[level];
        ends.min(row[a]).min(row[b + 1 - (1 << level)])
    }
}

#[cfg(test)]
mod test {
    use super::{anchor_bits, long_runs, Anchors, RangeMin, Sampling, LONG_RUN};
    use crate::lcp;

    /// A source of numbers that gives the same ones on every run.
    struct Random(u64);

    impl Random {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }

        fn below(&mut self, n: usize) -> usize {
            (self.next() % n as u64) as usize
        }

        fn letters(&mut self, alphabet: &[u8], len: usize) -> Vec<u8> {
            (0..len)
                .map(|_| alphabet[self.below(alphabet.len())])
                .collect()
        }
    }

    /// A text of pieces that repeat, runs of one character and stretches
    /// with a short period, ending in `$`.
    fn text(random: &mut Random, pieces: usize) -> Vec<u8> {
        let shared = random.letters(b"ACGT", 600);
        let mut text = vec![];
        for _ in 0..pieces {
            match random.below(10) {
                0..=2 => {
                    let c = b"NAT"[random.below(3)];
                    let len = [8, 9, 21, 63, 64, 65, 200, 200, 700][random.below(9)];
                    text.extend(std::iter::repeat_n(c, len));
                }
                3 => {
                    let unit: &[u8] = [&b"AC"[..], b"ACG", b"NA"][random.below(3)];
                    let copies = [10, 40, 300][random.below(3)];
                    for _ in 0..copies {
                        text.extend_from_slice(unit);
                    }
                }
                4..=7 => {
                    let start = random.below(shared.len() - 100);
                    let len = 20 + random.below(shared.len() - start - 20);
                    text.extend_from_slice(&shared[start..start + len]);
                }
                _ => {
                    let len = 1 + random.below(200);
                    text.extend(random.letters(b"ACGT", len));
                }
            }
            if random.below(6) == 0 {
                text.push(b'%');
            }
        }
        text.push(b'$');
        text
    }

    fn samplings() -> Vec<Sampling> {
        let sampling = |window, spacing, far| Sampling {
            window,
            spacing,
            far,
        };
        vec![
            Sampling::default(),
            sampling(16, 8, 4096),
            sampling(4, 4, 64),
            sampling(8, 32, 40),
            sampling(3, 2, 4096),
        ]
    }

    #[test]
    fn range_min_matches_a_scan() {
        let mut random = Random(5);
        for len in [0, 1, 2, 63, 64, 65, 128, 129, 1000, 5000] {
            let values: Vec<u32> =
                (0..len).map(|_| random.below(1000) as u32).collect();
            let table = RangeMin::new(values.clone());
            for _ in 0..if len == 0 { 0 } else { 3000 } {
                let lo = random.below(len);
                let hi = lo + random.below(len - lo);
                let naive = values[lo..=hi].iter().copied().min().unwrap();
                assert_eq!(table.min(lo, hi), naive, "{len}: {lo}..={hi}");
            }
        }
    }

    #[test]
    fn long_runs_are_all_found() {
        let mut random = Random(3);
        for _ in 0..200 {
            let text = text(&mut random, 30);
            let mut naive = vec![];
            let mut start = 0;
            for i in 1..=text.len() {
                if i == text.len() || text[i] != text[start] {
                    if i - start >= LONG_RUN {
                        naive.push((start, i));
                    }
                    start = i;
                }
            }
            assert_eq!(long_runs(&text), naive);
        }
    }

    #[test]
    fn no_anchor_sits_on_a_window_of_one_character() {
        let mut text = vec![b'N'; 5000];
        text.extend_from_slice(b"ACGTACGGTCA$");
        for spacing in [1, 2, 128] {
            let bits = anchor_bits(&text, 16, spacing);
            for i in 0..5000 - 16 {
                assert_eq!(bits[i / 64] >> (i % 64) & 1, 0, "{spacing}: {i}");
            }
        }
    }

    #[test]
    fn ranks_and_lcps_are_those_of_the_anchors_suffixes() {
        let mut random = Random(17);
        for round in 0..60 {
            let text = text(&mut random, 40);
            for sampling in samplings() {
                let anchors = Anchors::with_sampling(&text, true, sampling).unwrap();
                let mut starts = vec![];
                for (word, &bits) in anchors.bits.iter().enumerate() {
                    for bit in 0..64 {
                        if bits >> bit & 1 == 1 {
                            starts.push(word * 64 + bit);
                        }
                    }
                }
                assert_eq!(starts.len(), anchors.rank.len());
                let mut sorted: Vec<usize> = (0..starts.len()).collect();
                sorted.sort_by_key(|&i| &text[starts[i]..]);
                let lcps = anchors.lcps.as_ref().unwrap();
                for (place, &i) in sorted.iter().enumerate() {
                    let label = format!("round {round}, {sampling:?}, place {place}");
                    assert_eq!(anchors.rank[i] as usize, place + 1, "{label}");
                    if place > 0 {
                        let before = &text[starts[sorted[place - 1]]..];
                        let shared = lcp::lcp(before, &text[starts[i]..], None);
                        assert_eq!(lcps.values[place] as usize, shared, "{label}");
                    }
                }
            }
        }
    }

    #[test]
    fn runs_of_equal_keys_come_out_in_suffix_order() {
        let mut random = Random(29);
        let mut ordered = 0;
        let mut left = 0;
        for round in 0..60 {
            let text = text(&mut random, 60);
            // the suffixes that share their first characters, as a build
            // groups them by key
            let shared = [1, 3, 8, 12][round % 4];
            let mut suffixes: Vec<u32> = (0..text.len() as u32).collect();
            suffixes.sort_by_key(|&i| &text[i as usize..]);
            let key = |i: u32| {
                let i = i as usize;
                &text[i..(i + shared).min(text.len())]
            };
            for sampling in samplings() {
                let anchors = Anchors::with_sampling(&text, true, sampling).unwrap();
                let mut start = 0;
                while start < suffixes.len() {
                    let mut end = start + 1;
                    while end < suffixes.len()
                        && key(suffixes[end]) == key(suffixes[start])
                    {
                        end += 1;
                    }
                    let want = &suffixes[start..end];
                    start = end;
                    if want.len() < 2 {
                        continue;
                    }
                    // hand the run over in text order, as a build does
                    let mut sa = want.to_vec();
                    sa.sort_unstable();
                    let given = sa.clone();
                    let mut lcp = vec![u32::MAX; sa.len()];
                    let label = format!("round {round}, {sampling:?}, {shared} shared");
                    if !anchors.order(&text, &mut sa, &mut lcp) {
                        assert_eq!(sa, given, "{label}");
                        left += 1;
                        continue;
                    }
                    ordered += 1;
                    assert_eq!(sa, want, "{label}");
                    assert_eq!(lcp[0], 0, "{label}");
                    for k in 1..sa.len() {
                        let a = &text[sa[k - 1] as usize..];
                        let b = &text[sa[k] as usize..];
                        assert_eq!(
                            lcp[k] as usize,
                            lcp::lcp(a, b, None),
                            "{label}, at {k}"
                        );
                    }
                }
            }
        }
        // both outcomes are met: runs ordered here and runs left to the merge
        assert!(ordered > 1000, "{ordered} runs ordered");
        assert!(left > 10, "{left} runs left to the merge");
    }

    #[test]
    fn a_run_is_ordered_without_lcps() {
        let mut random = Random(41);
        let text = text(&mut random, 80);
        let anchors = Anchors::new(&text, false).unwrap();
        assert!(anchors.lcps.is_none());
        let mut want: Vec<u32> = (0..text.len() as u32)
            .filter(|&i| text[i as usize] == b'A')
            .collect();
        let mut sa = want.clone();
        want.sort_by_key(|&i| &text[i as usize..]);
        let mut lcp = vec![7u32; sa.len()];
        if anchors.order(&text, &mut sa, &mut lcp) {
            assert_eq!(sa, want);
            assert!(lcp.iter().all(|&l| l == 7));
        }
    }
}
