//! Ordering suffixes with equal keys by the ranks of anchors.
//!
//! Whether a position is an anchor depends only on the text from there on.
//! So two suffixes that agree as far as the first anchor of one of them,
//! and through its window, both have their first anchor at that offset, and
//! from there on they are in the order of the two anchors' suffixes. A run
//! of equal keys is ordered by comparing bytes as far as the nearer first
//! anchor and its window, and then the ranks of those anchors.
//!
//! A run of equal keys that opens with a run of one character is ordered
//! first by the lengths of those runs, and then the same way from the end
//! of the run: see [`AnchorTies::order`].

use crate::{
    build::{PAR_GRAIN_SIZE, PAR_RUN_SIZE},
    io::Int,
    lcp::{lcp, RangeMin},
    runs::{Runs, SHORT_RUN},
};
use rayon::prelude::*;
use std::cmp::Ordering;

/// A suffix with no anchor within this many bytes is not ordered here.
// 1024 and 16384 timed alike on ecoli200 and hg38
const FAR: usize = 4096;

/// A run of equal keys that opens with a run of one character leaves to
/// the merge sort at most this many suffixes with no anchor within `FAR`.
const MOST_FAR: usize = 1024;

/// The anchors of a text, the ranks of their suffixes, and its long runs of
/// one character.
pub(crate) struct AnchorTies {
    window: usize,

    /// One bit per position of the text, set at the anchors.
    bits: Vec<u64>,

    /// The number of anchors before each word of `bits`.
    before: Vec<u32>,

    /// For each anchor in text order, the rank of its suffix among the
    /// anchors' suffixes, from 1.
    rank: Vec<u32>,

    /// The LCP of the suffix of the anchor of each rank with the one ranked
    /// before it, at the rank less one, when the build writes LCPs.
    lcps: Option<RangeMin>,

    runs: Runs,
}

/// What `order` holds for one suffix of a run of equal keys: the suffix; a
/// code for the length of its opening run of one character, 0 when run
/// lengths are not in use; and, for what follows that run, either the
/// distance to the first anchor and that anchor's rank, or `LONG` and the
/// place of the long run's end, or `NONE`.
type Entry<W> = (W, u32, u32, u32);

/// The distance of a suffix with no anchor within `FAR`.
const NONE: u32 = u32::MAX;

/// The distance of a suffix that is in a long run of one character.
const LONG: u32 = u32::MAX - 1;

impl AnchorTies {
    /// The tie order for a text of `n` bytes, from its `anchors` and their
    /// `rank`s, both in text order.
    pub(crate) fn new(
        n: usize,
        window: usize,
        anchors: &[usize],
        rank: Vec<u32>,
        lcps: Option<RangeMin>,
        runs: Runs,
    ) -> Self {
        let mut bits = vec![0u64; n.div_ceil(64)];
        for &a in anchors {
            bits[a / 64] |= 1 << (a % 64);
        }
        let mut before = Vec::with_capacity(bits.len());
        let mut total = 0u32;
        for &word in &bits {
            before.push(total);
            total += word.count_ones();
        }
        AnchorTies {
            window,
            bits,
            before,
            rank,
            lcps,
            runs,
        }
    }

    /// The number of long runs of one character.
    pub(crate) fn long_runs(&self) -> usize {
        self.runs.count()
    }

    /// The distance from `i` to the first anchor at or after it, and that
    /// anchor's rank; where the text ends first, the distance to its end
    /// and 0. `NONE` and 0 where neither is within `FAR`.
    #[inline]
    fn next(&self, n: usize, i: usize) -> (u32, u32) {
        let mut word = i / 64;
        let last = (i + FAR) / 64 + 1;
        let mut bits = self.bits[word] & (!0u64 << (i % 64));
        while bits == 0 {
            word += 1;
            if word >= self.bits.len() {
                return match n - i > FAR {
                    true => (NONE, 0),
                    false => ((n - i) as u32, 0),
                };
            }
            if word > last {
                return (NONE, 0);
            }
            bits = self.bits[word];
        }
        let bit = bits.trailing_zeros();
        let at = word * 64 + bit as usize;
        if at - i > FAR {
            return (NONE, 0);
        }
        let index =
            self.before[word] + (self.bits[word] & ((1u64 << bit) - 1)).count_ones();
        ((at - i) as u32, self.rank[index as usize])
    }

    /// Order the suffixes in `sa`, which have equal keys and so open with
    /// the same character, and give each one after the first its LCP in
    /// `lcp_out`, when the build writes LCPs.
    ///
    /// Returns `false`, with `sa` and `lcp_out` as they were, for a run that
    /// the merge sort should order: one with suffixes that have no anchor
    /// within `FAR`.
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
    /// runs. For long runs that is the order of the runs' ends, and
    /// otherwise the anchors decide it as above.
    pub(crate) fn order<W: Int>(
        &self,
        text: &[u8],
        sa: &mut [W],
        lcp_out: &mut [W],
    ) -> bool {
        let n = text.len();
        let c = text[sa[0].to_usize()];
        let by_runs = self.runs.run_from(text, sa[0].to_usize()).0 >= SHORT_RUN;
        let entry = |&suffix: &W| -> Entry<W> {
            let i = suffix.to_usize();
            if !by_runs {
                let (distance, rank) = self.next(n, i);
                return (suffix, 0, distance, rank);
            }
            let (length, long) = self.runs.run_from(text, i);
            let code = match text.get(i + length) {
                Some(&after) if after > c => u32::MAX - length as u32,
                _ => length as u32,
            };
            match long {
                Some(place) => (suffix, code, LONG, place),
                None if i + length >= n => (suffix, code, 0, 0),
                None => {
                    let (distance, rank) = self.next(n, i + length);
                    (suffix, code, distance, rank)
                }
            }
        };
        let mut run: Vec<Entry<W>> = match sa.len() > PAR_RUN_SIZE {
            true => sa
                .par_iter()
                .with_min_len(PAR_GRAIN_SIZE)
                .map(entry)
                .collect(),
            false => sa.iter().map(entry).collect(),
        };
        let lost = run.iter().filter(|x| x.2 == NONE).count();
        if lost > if by_runs { MOST_FAR } else { 0 } {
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
        // the bytes of each suffix as far as the nearer first anchor and
        // its window. where those are equal both reach an anchor, because
        // no two suffixes agree to the end of the text
        let heads = |x: &Entry<W>, y: &Entry<W>| {
            let (a, b) = rest(x, y);
            let reach = x.2.min(y.2) as usize + self.window;
            (&a[..reach.min(a.len())], &b[..reach.min(b.len())])
        };
        let order = |x: &Entry<W>, y: &Entry<W>| -> Ordering {
            x.1.cmp(&y.1).then_with(|| {
                // equal lengths of LONG_RUN or more: both in long runs
                if x.2 == LONG {
                    return x.3.cmp(&y.3);
                }
                if x.2 == NONE || y.2 == NONE {
                    let (a, b) = rest(x, y);
                    return a.cmp(b);
                }
                let (a, b) = heads(x, y);
                a.cmp(b).then(x.3.cmp(&y.3))
            })
        };
        match run.len() > PAR_RUN_SIZE {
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
                    return skip
                        + self.runs.end_lcps(x.3 as usize + 1, y.3 as usize) as usize;
                }
                if x.2 == NONE || y.2 == NONE {
                    let (a, b) = rest(x, y);
                    return skip + lcp(a, b, None);
                }
                let (a, b) = heads(x, y);
                let same = lcp(a, b, None);
                if same < a.len() {
                    return skip + same;
                }
                // equal through the anchor: the ranks rise along the run
                skip + x.2 as usize + lcps.min(x.3 as usize, y.3 as usize - 1) as usize
            };
            lcp_out[0] = W::default();
            if run.len() > PAR_RUN_SIZE {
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

#[cfg(test)]
mod test {
    use crate::phrase::Parse;
    use fastrand::Rng;

    fn dna(rng: &mut Rng, len: usize) -> Vec<u8> {
        (0..len).map(|_| b"ACGT"[rng.usize(..4)]).collect()
    }

    // pieces of one shared stretch, so suffixes share hundreds of bytes,
    // between runs of one character, stretches with a short period, which
    // have few distinct windows and so few anchors, random DNA and record
    // ends
    fn text(rng: &mut Rng, pieces: usize) -> Vec<u8> {
        let shared = dna(rng, 600);
        let mut text = vec![];
        for _ in 0..pieces {
            match rng.usize(..10) {
                0..=1 => {
                    let c = b"NAT"[rng.usize(..3)];
                    let len = [8, 21, 64, 200, 700][rng.usize(..5)];
                    text.extend(std::iter::repeat_n(c, len));
                }
                2 => {
                    let unit: &[u8] = [&b"AC"[..], b"ACG"][rng.usize(..2)];
                    for _ in 0..[10, 40, 2500][rng.usize(..3)] {
                        text.extend_from_slice(unit);
                    }
                }
                3..=7 => {
                    let start = rng.usize(..shared.len() - 100);
                    let len = 20 + rng.usize(..shared.len() - start - 20);
                    text.extend_from_slice(&shared[start..start + len]);
                }
                _ => {
                    let len = 1 + rng.usize(..200);
                    text.extend(dna(rng, len));
                }
            }
            if rng.usize(..6) == 0 {
                text.push(b'%');
            }
        }
        text.push(b'$');
        text
    }

    #[test]
    fn runs_of_equal_keys_come_out_in_suffix_order() {
        let mut rng = Rng::with_seed(29);
        let (mut ordered, mut left) = (0, 0);
        for round in 0..20 {
            let text = text(&mut rng, 60);
            let Some(Parse::Anchors(ties)) = Parse::new(&text, true) else {
                panic!("round {round}: a text with few repeats ranks anchors");
            };
            let mut sorted: Vec<u32> = (0..text.len() as u32).collect();
            sorted.sort_by_key(|&i| &text[i as usize..]);
            for shared in [1, 3, 8, 12] {
                // the suffixes that share their first bytes, as a build
                // groups them by key, handed over in text order
                let head = |i: u32| {
                    let i = i as usize;
                    &text[i..(i + shared).min(text.len())]
                };
                for group in sorted.chunk_by(|&a, &b| head(a) == head(b)) {
                    if group.len() < 2 {
                        continue;
                    }
                    let mut sa = group.to_vec();
                    sa.sort_unstable();
                    let given = sa.clone();
                    let mut lcp = vec![u32::MAX; sa.len()];
                    let label =
                        format!("round {round}, {shared} shared, from {}", group[0]);
                    if !ties.order(&text, &mut sa, &mut lcp) {
                        assert_eq!(sa, given, "{label}");
                        left += 1;
                        continue;
                    }
                    ordered += 1;
                    assert_eq!(sa, group, "{label}");
                    assert_eq!(lcp[0], 0, "{label}");
                    for k in 1..sa.len() {
                        let (a, b) =
                            (&text[sa[k - 1] as usize..], &text[sa[k] as usize..]);
                        let want = a.iter().zip(b).take_while(|(x, y)| x == y).count();
                        assert_eq!(lcp[k] as usize, want, "{label}, at {k}");
                    }
                }
            }
        }
        // both outcomes occur: runs ordered here, and runs left to the
        // merge sort because a suffix has no anchor within FAR
        assert!(ordered > 1000, "{ordered} runs ordered");
        assert!(left > 10, "{left} runs left to the merge sort");
    }
}
