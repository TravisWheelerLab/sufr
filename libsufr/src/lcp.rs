//! Functions for LCP computation, and the table of runs that lets the
//! build reuse long LCPs.

use crate::format::SeedMask;
use std::{
    cell::Cell,
    cmp::min,
    collections::{BTreeMap, HashMap, HashSet},
    hash::{BuildHasherDefault, Hasher},
    sync::{Arc, OnceLock},
};

/// A hasher for the integer distances that key the runs.
#[derive(Default)]
pub struct DistanceHasher(u64);

impl Hasher for DistanceHasher {
    fn finish(&self) -> u64 {
        self.0
    }

    fn write(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.0 =
                (self.0.rotate_left(8) ^ b as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15);
        }
    }

    fn write_usize(&mut self, n: usize) {
        // Fibonacci hash, with the high bits folded down for the table
        let h = (n as u64 ^ self.0).wrapping_mul(0x9E37_79B9_7F4A_7C15);
        self.0 = h ^ (h >> 32);
    }
}

/// For each distance d, the runs of a thread: start -> end.
type Runs = HashMap<usize, BTreeMap<usize, usize>, BuildHasherDefault<DistanceHasher>>;

/// The most runs a thread keeps in a turn, and the most the snapshot
/// keeps. Past these, nothing more is stored, which only costs time.
const MAX_THREAD_ENTRIES: usize = 1 << 20;
const MAX_SNAPSHOT_ENTRIES: usize = 1 << 25;

/// What a thread found in a turn, for the snapshot.
#[derive(Default)]
pub struct TurnRuns(Runs);

impl TurnRuns {
    /// The runs.
    pub fn count(&self) -> usize {
        self.0.values().map(BTreeMap::len).sum()
    }
}

impl From<Runs> for TurnRuns {
    fn from(runs: Runs) -> Self {
        TurnRuns(runs)
    }
}

/// Whether `SUFR_MEMO=off`, read once. This hidden switch exists only to
/// measure the build without the run table, for benchmarks.
fn memo_off() -> bool {
    static OFF: OnceLock<bool> = OnceLock::new();
    *OFF.get_or_init(|| std::env::var("SUFR_MEMO").as_deref() == Ok("off"))
}

/// The runs of every thread from earlier turns, read-only during a turn:
/// for each distance, disjoint runs `(start, end)` sorted by start.
#[derive(Clone, Default)]
pub struct Snapshot {
    runs: HashMap<usize, Vec<(usize, usize)>, BuildHasherDefault<DistanceHasher>>,
    entries: usize,
}

impl Snapshot {
    /// The run at distance `d` that holds `first`.
    #[inline]
    fn find(&self, d: usize, first: usize) -> Option<(usize, usize)> {
        let runs = self.runs.get(&d)?;
        let k = runs.partition_point(|&(start, _)| start <= first);
        let (start, end) = *runs.get(k.checked_sub(1)?)?;
        // at the end itself the LCP is 0
        (first <= end).then_some((start, end))
    }

    /// The runs held.
    pub fn intervals(&self) -> usize {
        self.runs.values().map(Vec::len).sum()
    }

    /// The distances with at least one run.
    pub fn distances(&self) -> usize {
        self.runs.len()
    }

    /// A rough count of the bytes this snapshot uses.
    pub fn bytes(&self) -> usize {
        self.runs
            .values()
            .map(|v| v.capacity() * 16 + 48)
            .sum::<usize>()
    }

    /// This snapshot with `more` runs added, joining runs that overlap,
    /// with the work spread over distances.
    pub fn merged(mut self, more: Vec<TurnRuns>) -> Snapshot {
        use rayon::prelude::*;
        let mut dirty = HashSet::<usize, BuildHasherDefault<DistanceHasher>>::default();
        for TurnRuns(runs) in more {
            if self.entries >= MAX_SNAPSHOT_ENTRIES {
                break;
            }
            for (d, tree) in runs {
                self.entries += tree.len();
                dirty.insert(d);
                self.runs.entry(d).or_default().extend(tree);
            }
        }
        self.runs.par_iter_mut().for_each(|(d, runs)| {
            if !dirty.contains(d) {
                return;
            }
            runs.sort_unstable();
            let mut out: Vec<(usize, usize)> = Vec::with_capacity(runs.len());
            for &(start, end) in runs.iter() {
                match out.last_mut() {
                    Some(last) if start <= last.1 => last.1 = last.1.max(end),
                    _ => out.push((start, end)),
                }
            }
            *runs = out;
        });
        self.entries = self.intervals();
        self
    }
}

/// Counts of what the run tables did, summed over threads for the log.
#[derive(Clone, Copy, Debug, Default)]
pub struct MemoStats {
    /// Lookups.
    pub probes: u64,
    /// Lookups that gave an LCP.
    pub hits: u64,
    /// Of those, the ones the snapshot gave.
    pub snapshot_hits: u64,
    /// Lookups that did not.
    pub misses: u64,
    /// Runs added or extended.
    pub stores: u64,
    /// Calls of `suffix_lcp` with a table.
    pub lcp_calls: u64,
    /// Bytes those calls compared.
    pub chars_walked: u64,
    /// Bytes that hits skipped.
    pub chars_skipped: u64,
}

impl std::ops::AddAssign for MemoStats {
    fn add_assign(&mut self, o: MemoStats) {
        self.probes += o.probes;
        self.hits += o.hits;
        self.snapshot_hits += o.snapshot_hits;
        self.misses += o.misses;
        self.stores += o.stores;
        self.lcp_calls += o.lcp_calls;
        self.chars_walked += o.chars_walked;
        self.chars_skipped += o.chars_skipped;
    }
}

/// A thread's table of runs, for reusing long LCPs.
///
/// If the suffixes at i and j share their first l bytes, the suffixes at
/// i + 1 and j + 1 share l − 1, and so on. A run at distance d is an
/// interval [s, e) with text[k] == text[k + d] for each k in it and e the
/// first mismatch. Runs at one distance never overlap, so a lookup is one
/// predecessor search, and nothing is evicted.
///
/// The table holds the runs this thread found in the current turn, and
/// reads the snapshot of every thread's runs from earlier turns. A
/// comparison looks up the table every `PROBE_AT` bytes, first after
/// `PROBE_AT` bytes: a lookup at the start would miss for most comparisons,
/// and a miss costs more than comparing the bytes.
pub struct LcpCache {
    // the hidden off switch: nothing stored, no lookups
    off: bool,
    runs: Runs,
    entries: usize,
    snapshot: Option<Arc<Snapshot>>,
    probes: Cell<u64>,
    hits: Cell<u64>,
    snapshot_hits: Cell<u64>,
    skipped: Cell<u64>,
    stores: u64,
    lcp_calls: u64,
    chars_walked: u64,
}

impl Default for LcpCache {
    fn default() -> Self {
        LcpCache::new(memo_off())
    }
}

impl LcpCache {
    /// The bytes between lookups, and before the first.
    pub const PROBE_AT: usize = 1024;
    /// Minimum LCP that is stored. Must be >= PROBE_AT.
    pub const MIN_CACHEABLE: usize = 1024;

    /// An empty table; with `off`, it stores nothing and never answers.
    pub fn new(off: bool) -> Self {
        LcpCache {
            off,
            runs: Runs::default(),
            entries: 0,
            snapshot: None,
            probes: Cell::new(0),
            hits: Cell::new(0),
            snapshot_hits: Cell::new(0),
            skipped: Cell::new(0),
            stores: 0,
            lcp_calls: 0,
            chars_walked: 0,
        }
    }

    /// Use `snapshot` for lookups that miss this thread's runs.
    pub fn set_snapshot(&mut self, snapshot: Option<Arc<Snapshot>>) {
        self.snapshot = snapshot;
    }

    /// Take this thread's runs, leaving it none.
    pub fn take_runs(&mut self) -> TurnRuns {
        self.entries = 0;
        TurnRuns(std::mem::take(&mut self.runs))
    }

    /// What this table has done so far.
    pub fn stats(&self) -> MemoStats {
        let probes = self.probes.get();
        let hits = self.hits.get();
        MemoStats {
            probes,
            hits,
            snapshot_hits: self.snapshot_hits.get(),
            misses: probes - hits,
            stores: self.stores,
            lcp_calls: self.lcp_calls,
            chars_walked: self.chars_walked,
            chars_skipped: self.skipped.get(),
        }
    }

    /// Add the LCP of i, j as a run. This must be the *exact* LCP between
    /// i and j: not capped to a max length, and including any prior skip.
    pub fn set(&mut self, i: usize, j: usize, lcp: usize) {
        if self.off || self.entries >= MAX_THREAD_ENTRIES {
            return;
        }
        let first = i.min(j);
        let d = i.abs_diff(j);
        let (mut start, mut end) = (first, first + lcp);
        // most stores repeat a run that is already held, here or in the
        // snapshot
        if let Some((_, &e)) = self
            .runs
            .get(&d)
            .and_then(|r| r.range(..=start).next_back())
        {
            if e >= end {
                return;
            }
        }
        if let Some(snapshot) = &self.snapshot {
            if snapshot.find(d, start).is_some_and(|(_, e)| e >= end) {
                return;
            }
        }
        let runs = self.runs.entry(d).or_default();
        self.stores += 1;
        // an exact LCP ends at the run's end, so a held run that overlaps
        // this one is the same run
        if let Some((&s, &e)) = runs.range(..=start).next_back() {
            if e >= start {
                start = s;
                end = end.max(e);
            }
        }
        // the held runs this one reaches are joined into it, so only a
        // run that joins none adds an entry
        let mut joined = 0;
        while let Some((&s, &e)) = runs.range(start..=end).next() {
            runs.remove(&s);
            end = end.max(e);
            joined += 1;
        }
        runs.insert(start, end);
        self.entries = self.entries + 1 - joined;
    }

    /// The LCP of i, j from a held run, if one holds them.
    pub fn get(&self, i: usize, j: usize) -> Option<usize> {
        self.probes.set(self.probes.get() + 1);
        if self.off {
            return None;
        }
        let first = i.min(j);
        let d = i.abs_diff(j);
        let local = self
            .runs
            .get(&d)
            .and_then(|runs| runs.range(..=first).next_back())
            // at the end itself the LCP is 0
            .and_then(|(_, &end)| (first <= end).then_some(end));
        let end = local.or_else(|| {
            let (_, end) = self.snapshot.as_ref()?.find(d, first)?;
            self.snapshot_hits.set(self.snapshot_hits.get() + 1);
            Some(end)
        })?;
        self.hits.set(self.hits.get() + 1);
        Some(end - first)
    }
}

const _: () = assert!(LcpCache::MIN_CACHEABLE >= LcpCache::PROBE_AT);

/// The LCP of the suffixes of `text` at `start1` and `start2`, which share
/// their first `skip` bytes, comparing at most `len` bytes past `skip`.
#[inline(always)]
pub fn suffix_lcp(
    text: &[u8],
    start1: usize,
    start2: usize,
    skip: usize,
    len: usize,
    cache: Option<&mut LcpCache>,
) -> usize {
    let text_len = text.len();
    let from1 = start1 + skip;
    let from2 = start2 + skip;
    let end1 = min(from1 + len, text_len);
    let end2 = min(from2 + len, text_len);
    let (a, b) = (&text[from1..end1], &text[from2..end2]);
    let cache = cache.filter(|c| !c.off);
    let Some(c) = cache else {
        return skip + lcp(a, b);
    };

    let skipped_before = c.skipped.get();
    let lcp = lcp_probed(a, b, c, from1, from2);
    c.lcp_calls += 1;
    let walked = lcp - (c.skipped.get() - skipped_before) as usize;
    c.chars_walked += walked as u64;

    // only an LCP this call walked far for is stored. In an LCP merge
    // most calls start with a long `skip` and compare a byte or two;
    // storing those adds a run at a new distance for nearly every
    // comparison. A capped LCP is not the true LCP of the two suffixes,
    // and the table holds only true LCPs. An LCP read from the table
    // after a walk is stored too: the walk showed that the run reaches
    // back to this comparison's start, which can be before the held start
    if walked >= LcpCache::MIN_CACHEABLE && lcp < len {
        c.set(start1, start2, skip + lcp);
    }
    skip + lcp
}

/// The LCP of `a` and `b`, which start at `ia` and `ib` in the text:
/// compare `PROBE_AT` bytes at a time, and look up `cache` after each.
#[inline]
fn lcp_probed(a: &[u8], b: &[u8], cache: &LcpCache, ia: usize, ib: usize) -> usize {
    let n = a.len().min(b.len());
    let mut i = 0;
    loop {
        let end = (i + LcpCache::PROBE_AT).min(n);
        let l = lcp(&a[i..end], &b[i..end]);
        if i + l < end || end == n {
            return i + l;
        }
        i = end;
        if let Some(l) = cache.get(ia + i, ib + i) {
            let found = (i + l).min(n);
            cache.skipped.set(cache.skipped.get() + (found - i) as u64);
            return found;
        }
    }
}

/// The number of leading `positions` at which `a` and `b` hold the same
/// byte, stopping at the first position past the end of either.
#[inline(always)]
pub fn masked_lcp(a: &[u8], b: &[u8], positions: &[usize]) -> usize {
    positions
        .iter()
        .take_while(|&&offset| {
            matches!((a.get(offset), b.get(offset)), (Some(x), Some(y)) if x == y)
        })
        .count()
}

/// The offset of the byte that follows a masked LCP of `lcp` care
/// positions: the next care position, or one past the last one.
pub fn mask_offset(lcp: usize, mask: &SeedMask) -> usize {
    if lcp == 0 || lcp > mask.len() {
        return lcp;
    }
    match mask.positions().get(lcp) {
        Some(&next) => next,
        None => mask.positions()[lcp - 1] + 1,
    }
}

/// The LCP of `a` and `b`, using AVX2 or NEON when the CPU has it.
pub fn lcp(a: &[u8], b: &[u8]) -> usize {
    #[cfg(target_arch = "x86_64")]
    {
        if is_x86_feature_detected!("avx2") {
            // SAFETY: avx2 is available
            return unsafe { lcp_avx2(a, b) };
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        if std::arch::is_aarch64_feature_detected!("neon") {
            // SAFETY: NEON is available
            return unsafe { lcp_neon(a, b) };
        }
    }
    lcp_scalar(a, b)
}

/// The LCP of `a` and `b`, comparing 32 bytes at a time.
///
/// # Safety
///
/// The CPU must support AVX2.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn lcp_avx2(a: &[u8], b: &[u8]) -> usize {
    use std::arch::x86_64::*;
    let n = a.len().min(b.len());
    let mut i = 0;

    const UNROLL: usize = 4;

    while i + UNROLL * 32 <= n {
        for j in 0..UNROLL {
            let off = i + j * 32;
            // SAFETY: the loop condition keeps the 32 bytes at
            //         `off` within both `a` and `b`
            let va = unsafe { _mm256_loadu_si256(a.as_ptr().add(off) as *const _) };
            let vb = unsafe { _mm256_loadu_si256(b.as_ptr().add(off) as *const _) };
            let eq = _mm256_cmpeq_epi8(va, vb);
            let mask = _mm256_movemask_epi8(eq) as u32;
            if mask != 0xFFFF_FFFF {
                return off + (!mask).trailing_zeros() as usize;
            }
        }
        i += UNROLL * 32;
    }
    i + lcp_scalar(&a[i..n], &b[i..n])
}

/// The LCP of `a` and `b`, comparing 16 bytes at a time.
///
/// # Safety
///
/// The CPU must support NEON.
#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn lcp_neon(a: &[u8], b: &[u8]) -> usize {
    use std::arch::aarch64::*;
    let n = a.len().min(b.len());
    let mut i = 0;

    const UNROLL: usize = 4;

    while i + UNROLL * 16 <= n {
        for j in 0..UNROLL {
            let off = i + j * 16;
            // SAFETY: the bounds of a and b (128bits = 16 bytes; 4 iterations) are checked at the top of the while loop
            let va = unsafe { vld1q_u8(a.as_ptr().add(off)) };
            let vb = unsafe { vld1q_u8(b.as_ptr().add(off)) };
            let eq = vceqq_u8(va, vb);

            // Without AVX2-style movemask: read the full vector (u64 + u64)
            let eq64 = vreinterpretq_u64_u8(eq);
            let lo = vgetq_lane_u64::<0>(eq64);
            let hi = vgetq_lane_u64::<1>(eq64);

            if lo != u64::MAX {
                return off + (!lo).trailing_zeros() as usize / 8;
            }
            if hi != u64::MAX {
                return off + 8 + (!hi).trailing_zeros() as usize / 8;
            }
        }
        i += UNROLL * 16;
    }
    i + lcp_scalar(&a[i..n], &b[i..n])
}

/// The LCP of `a` and `b`, comparing a byte at a time.
pub fn lcp_scalar(a: &[u8], b: &[u8]) -> usize {
    std::iter::zip(a, b).take_while(|(a, b)| a == b).count()
}

#[cfg(test)]
mod tests {
    use super::*;

    type Result<T, E = Box<dyn std::error::Error>> = std::result::Result<T, E>;

    #[test]
    fn a_run_answers_any_point_inside_it() {
        let mut cache = LcpCache::new(false);
        cache.set(4, 2000, 1000);
        cache.set(8, 4000, 1000);
        cache.set(12, 8000, 1000);
        assert_eq!(cache.get(10, 2006), Some(994));
        assert_eq!(cache.get(10, 4002), Some(998));
        assert_eq!(cache.get(20, 8008), Some(992));
        assert_eq!(cache.get(20, 3000), None);
        // either order of the two positions
        assert_eq!(cache.get(2006, 10), Some(994));
    }

    #[test]
    fn lookups_at_the_edges_of_runs() {
        let mut thread = Runs::default();
        thread.entry(1000).or_default().extend([(5000, 8000)]);
        let snapshot = Arc::new(Snapshot::default().merged(vec![thread.into()]));
        let mut cache = LcpCache::new(false);
        cache.set_snapshot(Some(snapshot));
        cache.set(20_000, 21_000, 2000);
        // a run of this thread: [20_000, 22_000) at distance 1000
        assert_eq!(cache.get(20_000, 21_000), Some(2000));
        assert_eq!(cache.get(21_999, 22_999), Some(1));
        assert_eq!(cache.get(22_000, 23_000), Some(0));
        assert_eq!(cache.get(22_001, 23_001), None);
        assert_eq!(cache.get(19_999, 20_999), None);
        assert_eq!(cache.stats().snapshot_hits, 0);
        // a run of the snapshot: [5000, 8000) at distance 1000
        assert_eq!(cache.get(5000, 6000), Some(3000));
        assert_eq!(cache.get(8999, 7999), Some(1));
        assert_eq!(cache.get(8000, 9000), Some(0));
        assert_eq!(cache.get(8001, 9001), None);
        assert_eq!(cache.get(4999, 5999), None);
        // another distance misses
        assert_eq!(cache.get(6000, 7001), None);
        let stats = cache.stats();
        assert_eq!(stats.snapshot_hits, 3);
        assert_eq!(stats.hits, 6);
        assert_eq!(stats.misses, 5);
        // a store that the snapshot already covers adds nothing
        cache.set(6000, 7000, 2000);
        assert_eq!(cache.stats().stores, 1);
        // a store that reaches back before the snapshot's run does
        cache.set(4000, 5000, 4000);
        assert_eq!(cache.stats().stores, 2);
        assert_eq!(cache.get(4500, 5500), Some(3500));
    }

    #[test]
    fn the_snapshot_merge_joins_runs_of_one_distance_only() {
        let mut a = Runs::default();
        a.entry(100).or_default().extend([(0, 50), (200, 300)]);
        a.entry(7).or_default().extend([(0, 10)]);
        let mut b = Runs::default();
        // overlaps (0, 50), touches (200, 300), and stands apart
        b.entry(100)
            .or_default()
            .extend([(40, 120), (300, 350), (500, 600)]);
        // the same span at another distance stays apart
        b.entry(101).or_default().extend([(40, 120)]);
        let mut c = Runs::default();
        // inside a run already held, and a run another thread holds
        c.entry(100).or_default().extend([(210, 290), (500, 600)]);
        let snapshot = Snapshot::default().merged(vec![a.into(), b.into(), c.into()]);
        assert_eq!(snapshot.runs[&100], vec![(0, 120), (200, 350), (500, 600)]);
        assert_eq!(snapshot.runs[&7], vec![(0, 10)]);
        assert_eq!(snapshot.runs[&101], vec![(40, 120)]);
        assert_eq!(snapshot.distances(), 3);
        assert_eq!(snapshot.intervals(), 5);
        // a second merge adds to what the first held
        let mut d = Runs::default();
        d.entry(100).or_default().extend([(110, 205)]);
        let snapshot = snapshot.merged(vec![d.into()]);
        assert_eq!(snapshot.runs[&100], vec![(0, 350), (500, 600)]);
    }

    #[test]
    fn the_same_run_seen_again_from_earlier_joins_the_first() {
        let mut cache = LcpCache::new(false);
        cache.set(10, 1_000_010, 500_000);
        cache.set(5, 1_000_005, 500_005);
        assert_eq!(cache.runs[&1_000_000].len(), 1);
        // joining a held run adds no entry toward the cap
        assert_eq!(cache.entries, 1);
        assert_eq!(cache.get(7, 1_000_007), Some(500_003));
        // thousands of runs at many distances are all kept
        for d in 1..5000 {
            cache.set(2_000_000, 2_000_000 + d * 7, 2000);
        }
        for d in 1..5000 {
            assert_eq!(cache.get(2_001_000, 2_001_000 + d * 7), Some(1000));
        }
        assert_eq!(cache.get(400_000, 1_400_000), Some(100_010));
    }

    #[test]
    fn walks_from_earlier_starts_extend_a_run_backwards() {
        // two copies of 200,000 pseudo-random bytes, ending in A and C,
        // so the run at distance 200,001 ends at the A
        let mut x: u64 = 42;
        let mut seq = Vec::with_capacity(200_000);
        for _ in 0..200_000 {
            x = x
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            seq.push(b"ACGT"[(x >> 62) as usize]);
        }
        let mut text = seq.clone();
        text.push(b'A');
        text.extend_from_slice(&seq);
        text.push(b'C');
        let d = 200_001;
        let mut cache = LcpCache::new(false);
        // each walk starts 1,000 before the last, so after the first it
        // finds the run at its start if the run reaches back to where the
        // last walk started
        let starts: Vec<usize> = (0..=190).rev().map(|k| k * 1000).collect();
        for &p in &starts {
            let len = text.len() - (p + d);
            assert_eq!(
                suffix_lcp(&text, p, p + d, 0, len, Some(&mut cache)),
                200_000 - p
            );
        }
        let stats = cache.stats();
        let bound = 200_000 + 2 * LcpCache::PROBE_AT as u64 * starts.len() as u64;
        assert!(
            stats.chars_walked <= bound,
            "walked {} chars over {} walks, bound {bound}",
            stats.chars_walked,
            starts.len()
        );
    }

    #[test]
    fn the_first_lookup_comes_after_probe_at_bytes() {
        let mut text = vec![b'A'; 6001];
        text[500] = b'C';
        let mut cache = LcpCache::new(false);
        // a planted run at distance 2000 that would answer at the start
        cache.set(0, 2000, 3);
        // a 500-byte comparison ends before the first lookup
        assert_eq!(suffix_lcp(&text, 0, 2000, 0, 900, Some(&mut cache)), 500);
        assert_eq!(cache.stats().probes, 0);
        // a longer one looks up after PROBE_AT bytes, where a planted run
        // short of the true LCP answers, so the result shows it was used
        cache.set(600 + LcpCache::PROBE_AT, 2600 + LcpCache::PROBE_AT, 100);
        assert_eq!(
            suffix_lcp(&text, 600, 2600, 0, 3000, Some(&mut cache)),
            LcpCache::PROBE_AT + 100
        );
        assert_eq!(cache.stats().probes, 1);
    }

    #[test]
    fn a_call_that_walks_little_after_a_long_skip_stores_nothing() {
        // in an LCP merge over runs of N, most calls start with a long
        // skip and compare one byte; each pair is at a new distance, so
        // storing them filled the table and stalled hg38
        let mut text = vec![b'N'; 3_000_000];
        text[1_000_000] = b'A';
        text[2_000_000] = b'C';
        let mut cache = LcpCache::new(false);
        for k in 0..1000 {
            let (i, j) = (k, 1_000_001 + 7 * k);
            let shared = lcp_scalar(&text[i..], &text[j..]);
            let len = text.len() - j;
            assert_eq!(
                suffix_lcp(
                    &text,
                    i,
                    j,
                    shared - 1,
                    len - (shared - 1),
                    Some(&mut cache)
                ),
                shared
            );
        }
        let stats = cache.stats();
        assert_eq!(stats.stores, 0);
        assert!(stats.chars_walked < 1000 * 4);
    }

    #[test]
    fn a_full_table_stores_nothing_more() {
        let mut cache = LcpCache::new(false);
        for k in 0..MAX_THREAD_ENTRIES + 10 {
            cache.set(k * 4096, k * 4096 + 3_000_000_000, 2000);
        }
        assert_eq!(cache.stats().stores as usize, MAX_THREAD_ENTRIES);
        // what is held still answers
        assert_eq!(cache.get(4096, 3_000_004_096), Some(2000));
    }

    #[test]
    fn the_off_switch_stores_nothing_and_never_answers() {
        let mut cache = LcpCache::new(true);
        cache.set(4, 2000, 1000);
        assert_eq!(cache.get(4, 2000), None);
        let text = vec![b'A'; 5000];
        assert_eq!(suffix_lcp(&text, 0, 2000, 0, 3000, Some(&mut cache)), 3000);
        assert_eq!(cache.stats().lcp_calls, 0);
    }

    #[test]
    fn a_held_run_is_used_at_each_lookup() {
        let len = 3 * LcpCache::PROBE_AT;
        let a = vec![b'A'; len];
        let (start_a, start_b) = (0, len);
        for probe in [LcpCache::PROBE_AT, 2 * LcpCache::PROBE_AT] {
            // a planted run that starts at this lookup and is short of the
            // true LCP, so the result shows which lookup used it
            let mut cache = LcpCache::new(false);
            cache.set(start_a + probe, start_b + probe, 5);
            assert_eq!(
                lcp_probed(&a, &a, &cache, start_a, start_b),
                probe + 5,
                "probe {probe}"
            );
        }
        // a true run gives the true LCP for every mismatch
        for at in (0..len).step_by(7) {
            let mut b = a.clone();
            b[at] = b'C';
            let mut cache = LcpCache::new(false);
            cache.set(start_a, start_b, at);
            assert_eq!(lcp_probed(&a, &b, &cache, start_a, start_b), at);
            let empty = LcpCache::new(false);
            assert_eq!(lcp_probed(&a, &b, &empty, start_a, start_b), at);
        }
        // a run can reach past the end of the slices
        let n = LcpCache::PROBE_AT + 10;
        let mut cache = LcpCache::new(false);
        cache.set(start_a, start_b, len);
        assert_eq!(lcp_probed(&a[..n], &a[..n], &cache, start_a, start_b), n);
        // slices that end at a lookup
        let n = 2 * LcpCache::PROBE_AT;
        assert_eq!(lcp_probed(&a[..n], &a[..n], &cache, start_a, start_b), n);
    }

    #[test]
    fn table_lcps_match_lcp_scalar_on_planted_repeats() {
        let mut x: u64 = 1;
        let mut next = move || {
            x = x
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            x >> 33
        };
        for round in 0..6 {
            // a random text with 8 copies of a 6 kb segment, each with a
            // few changes, between random spacers; rounds 4 and 5 add a
            // long run of N and a tandem repeat with a change in it
            let mut text: Vec<u8> =
                (0..3000).map(|_| b"ACGT"[(next() % 4) as usize]).collect();
            let mut repeats = vec![];
            if round >= 4 {
                repeats.push(text.len());
                text.extend(std::iter::repeat_n(b'N', 20_000 + 7 * round));
                text.extend((0..500).map(|_| b"ACGT"[(next() % 4) as usize]));
                let unit: Vec<u8> = (0..(5 + round))
                    .map(|_| b"ACGT"[(next() % 4) as usize])
                    .collect();
                repeats.push(text.len());
                for k in 0..3000 {
                    text.extend_from_slice(&unit);
                    if k == 1700 {
                        text.push(b'T');
                    }
                }
            }
            let segment: Vec<u8> =
                (0..6000).map(|_| b"ACGT"[(next() % 4) as usize]).collect();
            let mut copies = vec![];
            for _ in 0..8 {
                let mut copy = segment.clone();
                for _ in 0..(next() % 4) {
                    let at = (next() % copy.len() as u64) as usize;
                    copy[at] = if copy[at] == b'A' { b'C' } else { b'A' };
                }
                copies.push(text.len());
                text.extend_from_slice(&copy);
                text.extend(
                    (0..(next() % 700) as usize)
                        .map(|_| b"ACGT"[(next() % 4) as usize]),
                );
            }
            text.push(b'$');
            let mut cache = LcpCache::new(false);
            let mut snapshot = Snapshot::default();
            for k in 0..4000 {
                // pairs inside two copies at the same offset, so that later
                // pairs land in earlier runs, and in rounds 4 and 5 also
                // pairs inside the run of N and the tandem repeat
                let (a, b) = if !repeats.is_empty() && k % 2 == 0 {
                    let p = repeats[(next() % 2) as usize];
                    let a = p + (next() % 15_000) as usize;
                    (a, a + 1 + (next() % 3000) as usize)
                } else {
                    let c1 = copies[(next() % 8) as usize];
                    let c2 = copies[(next() % 8) as usize];
                    let off = (next() % 6000) as usize;
                    (c1 + off, c2 + off)
                };
                if a == b {
                    continue;
                }
                let skip =
                    ((next() % 3) as usize).min(lcp_scalar(&text[a..], &text[b..]));
                let len = text.len() - a.max(b) - skip;
                let want =
                    skip + lcp_scalar(&text[a + skip..], &text[b + skip..]).min(len);
                let got = suffix_lcp(&text, a, b, skip, len, Some(&mut cache));
                assert_eq!(got, want, "round {round}, pair {a} {b}");
                // a turn ends every 500 pairs
                if k % 500 == 499 {
                    cache.set_snapshot(None);
                    snapshot = snapshot.merged(vec![cache.take_runs()]);
                    cache.set_snapshot(Some(Arc::new(snapshot.clone())));
                }
            }
            let stats = cache.stats();
            assert!(stats.hits > 0, "round {round}: no hits");
            assert!(stats.snapshot_hits > 0, "round {round}: no snapshot hits");
        }
    }

    #[test]
    fn lcp_matches_lcp_scalar_at_every_mismatch() {
        // 37 bytes past a whole number of loop steps, so the
        // 16- and 32-byte paths both end in the scalar tail
        let len = 3 * LcpCache::PROBE_AT + 37;
        let a = vec![b'A'; len];
        for at in 0..len {
            let mut b = a.clone();
            b[at] = b'C';
            // a later mismatch in the same vector, which a
            // wrong lane index would report
            if at + 3 < len {
                b[at + 3] = b'G';
            }
            assert_eq!(lcp(&a, &b), lcp_scalar(&a, &b), "mismatch at {at}");
        }
        for n in 0..len {
            assert_eq!(lcp(&a[..n], &a), n, "length {n}");
        }
    }

    #[test]
    fn test_suffix_lcp() {
        let text = b"ACGTNNACGT$";
        assert_eq!(suffix_lcp(text, 0, 6, 0, text.len(), None), 4);
        assert_eq!(suffix_lcp(text, 0, 6, 0, 2, None), 2);
        assert_eq!(suffix_lcp(text, 0, 6, 2, 1, None), 3);
    }

    #[test]
    fn test_mask_offset() -> Result<()> {
        let seed_mask: SeedMask = "101".parse()?;
        assert_eq!(mask_offset(0, &seed_mask), 0);
        assert_eq!(mask_offset(1, &seed_mask), 2);
        assert_eq!(mask_offset(2, &seed_mask), 3);

        let seed_mask: SeedMask = "11011".parse()?;
        assert_eq!(mask_offset(0, &seed_mask), 0);
        assert_eq!(mask_offset(1, &seed_mask), 1);
        assert_eq!(mask_offset(2, &seed_mask), 3);
        assert_eq!(mask_offset(3, &seed_mask), 4);
        assert_eq!(mask_offset(4, &seed_mask), 5);

        let seed_mask: SeedMask = "10011001".parse()?;
        assert_eq!(mask_offset(0, &seed_mask), 0);
        assert_eq!(mask_offset(1, &seed_mask), 3);
        assert_eq!(mask_offset(2, &seed_mask), 4);
        assert_eq!(mask_offset(3, &seed_mask), 7);
        assert_eq!(mask_offset(4, &seed_mask), 8);

        Ok(())
    }
}
