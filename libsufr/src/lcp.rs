//! Functions for LCP computation and caching.

use crate::format::SeedMask;
use rayon::prelude::*;
use std::cmp::min;

/// A cache of LCP values for optimized calculation.
///
/// Given two indices i and j, with an LCP of l at that position,
/// the LCP of i+1 and j+1 is l-1, of i+2 and j+2 is l-2, and so on.
/// This structure caches LCP values using the difference between i and j
/// and the block of the smaller of them as a key, so that LCP values can
/// be reused.
pub struct LcpCache {
    // (2^CACHE_BITS) entries
    // (distance between two starts, smaller start value, lcp)
    cache: Box<[(usize, usize, usize)]>,
}

impl Default for LcpCache {
    fn default() -> Self {
        LcpCache {
            cache: vec![(usize::MAX, 0, 0); Self::CACHE_SIZE].into_boxed_slice(),
        }
    }
}

impl LcpCache {
    /// Index at which to probe an LCP cache, if given.
    /// Must be a multiple of the (unrolled) loop size below.
    pub const PROBE_AT: usize = 1024;
    /// Fewest bytes a call must compare for its LCP to be cached.
    /// Must be >= PROBE_AT.
    pub const MIN_CACHEABLE: usize = 1024;

    const CACHE_BITS: usize = 16;
    const CACHE_SIZE: usize = 1 << Self::CACHE_BITS;

    /// The positions sharing a slot for one distance: 64 KiB.
    const BLOCK_BITS: usize = 16;

    // keyed by the distance alone, one slot served every copy of a
    // repeat at that distance, and an entry covers only the copy it
    // was made in, so ten copies of a unit thrashed the slot and
    // nearly every comparison between copies walked the whole copy:
    // 16 million walks of a million characters on 10 MiB
    fn idx(d: usize, first: usize) -> usize {
        // Fibonacci hash for 64-bit integers
        let key = (d as u64) ^ ((first >> Self::BLOCK_BITS) as u64).rotate_left(32);
        (key.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> (64 - Self::CACHE_BITS)) as usize
    }

    /// Adds the LCP of i,j to the cache for later lookup.
    /// Note that this must be the *exact* LCP between i and j,
    /// i.e. not capped to a max length and including any prior skip length.
    pub fn set(&mut self, i: usize, j: usize, lcp: usize) {
        let first = i.min(j);
        let d = i.abs_diff(j);
        let idx = Self::idx(d, first);
        let loc = &mut self.cache[idx];

        // Eviction conditions:
        // * longer length
        // * both i and j are after the currently-cached area
        // * different distance between
        if lcp >= loc.2 || d != loc.0 || first > loc.1 + loc.2 {
            *loc = (d, first, lcp);
        }
    }

    /// Attempts to find the LCP of i,j using the cache.
    /// Returns `Some(lcp)` if it can be computed from the cache, otherwise `None`.
    pub fn get(&self, i: usize, j: usize) -> Option<usize> {
        let first = i.min(j);
        let d = i.abs_diff(j);
        let idx = Self::idx(d, first);
        let (loc_d, loc_start, loc_lcp) = self.cache[idx];
        if d == loc_d && first >= loc_start && first <= loc_start + loc_lcp {
            Some(loc_lcp - (first - loc_start))
        } else {
            None
        }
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
    let (lcp, walked) = lcp_walked(
        &text[from1..end1],
        &text[from2..end2],
        cache.as_deref().map(|c| (c, from1, from2)),
    );

    // an LCP that is long only by its skip is not cached: the merge
    // calls with a long skip, and would overwrite a useful entry on
    // nearly every call. A capped LCP is not the true LCP of the two
    // suffixes, and the cache holds only true LCPs
    if walked >= LcpCache::MIN_CACHEABLE && lcp < len {
        if let Some(c) = cache {
            c.set(start1, start2, skip + lcp);
        }
    }
    skip + lcp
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

/// The LCP of `a` and `b`, using AVX2 or NEON when the CPU has it. `cache` holds
/// the cache and the text positions where `a` and `b` start.
pub fn lcp(a: &[u8], b: &[u8], cache: Option<(&LcpCache, usize, usize)>) -> usize {
    lcp_walked(a, b, cache).0
}

/// The LCP of `a` and `b` as `lcp` gives it, and how many of its bytes
/// were compared here: all of them, or those before a cache hit.
fn lcp_walked(
    a: &[u8],
    b: &[u8],
    cache: Option<(&LcpCache, usize, usize)>,
) -> (usize, usize) {
    #[cfg(target_arch = "x86_64")]
    {
        if is_x86_feature_detected!("avx2") {
            // SAFETY: avx2 is available
            return unsafe { lcp_avx2(a, b, cache) };
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        if std::arch::is_aarch64_feature_detected!("neon") {
            // SAFETY: NEON is available
            return unsafe { lcp_neon(a, b, cache) };
        }
    }
    let lcp = lcp_scalar(a, b);
    (lcp, lcp)
}

/// The LCP of `a` and `b`, comparing 32 bytes at a time.
///
/// # Safety
///
/// The CPU must support AVX2.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn lcp_avx2(
    a: &[u8],
    b: &[u8],
    cache: Option<(&LcpCache, usize, usize)>,
) -> (usize, usize) {
    use std::arch::x86_64::*;
    let n = a.len().min(b.len());
    let mut i = 0;

    const UNROLL: usize = 4;
    const _: () = assert!(LcpCache::PROBE_AT.is_multiple_of(UNROLL * 32));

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
                let lcp = off + (!mask).trailing_zeros() as usize;
                return (lcp, lcp);
            }
        }
        i += UNROLL * 32;
        if i % LcpCache::PROBE_AT == 0 {
            if let Some((lcp_cache, ia, ib)) = cache {
                if let Some(lcp) = lcp_cache.get(ia + i, ib + i) {
                    return ((i + lcp).min(n), i);
                }
            }
        }
    }
    let lcp = i + lcp_scalar(&a[i..n], &b[i..n]);
    (lcp, lcp)
}

/// The LCP of `a` and `b`, comparing 16 bytes at a time.
///
/// # Safety
///
/// The CPU must support NEON.
#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn lcp_neon(
    a: &[u8],
    b: &[u8],
    cache: Option<(&LcpCache, usize, usize)>,
) -> (usize, usize) {
    use std::arch::aarch64::*;
    let n = a.len().min(b.len());
    let mut i = 0;

    const UNROLL: usize = 4;
    const _: () = assert!(LcpCache::PROBE_AT % (UNROLL * 16) == 0);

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
                let lcp = off + (!lo).trailing_zeros() as usize / 8;
                return (lcp, lcp);
            }
            if hi != u64::MAX {
                let lcp = off + 8 + (!hi).trailing_zeros() as usize / 8;
                return (lcp, lcp);
            }
        }
        i += UNROLL * 16;
        if i % LcpCache::PROBE_AT == 0 {
            if let Some((lcp_cache, ia, ib)) = cache {
                if let Some(lcp) = lcp_cache.get(ia + i, ib + i) {
                    return ((i + lcp).min(n), i);
                }
            }
        }
    }
    let lcp = i + lcp_scalar(&a[i..n], &b[i..n]);
    (lcp, lcp)
}

/// The LCP of `a` and `b`, comparing a byte at a time.
pub fn lcp_scalar(a: &[u8], b: &[u8]) -> usize {
    std::iter::zip(a, b).take_while(|(a, b)| a == b).count()
}

/// The minimum over any range of a list of values.
pub(crate) struct RangeMin<T> {
    values: Vec<T>,

    /// `levels[k][i]` is the minimum of the `2^k` blocks of `BLOCK` values
    /// from block `i`.
    levels: Vec<Vec<T>>,
}

impl<T: Copy + Ord + Send + Sync> RangeMin<T> {
    // 32 and 128 timed alike on mtb200 and ecoli200 with --write-lcp
    const BLOCK: usize = 64;

    pub(crate) fn new(values: Vec<T>) -> Self {
        let blocks: Vec<T> = values
            .par_chunks(Self::BLOCK)
            .map(|block| *block.iter().min().unwrap())
            .collect();
        let mut levels = vec![blocks];
        let mut width = 1;
        while 2 * width <= levels[0].len() {
            let last = levels.last().unwrap();
            let next = (0..last.len() - width)
                .into_par_iter()
                // 2^12 and 2^16 timed alike on mtb200 and ecoli200, with LCPs
                .with_min_len(1 << 14)
                .map(|i| last[i].min(last[i + width]))
                .collect();
            levels.push(next);
            width *= 2;
        }
        RangeMin { values, levels }
    }

    /// The minimum of the values from `lo` through `hi`.
    #[inline]
    pub(crate) fn min(&self, lo: usize, hi: usize) -> T {
        let scan = |a: usize, b: usize| *self.values[a..=b].iter().min().unwrap();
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
mod tests {
    use super::*;

    type Result<T, E = Box<dyn std::error::Error>> = std::result::Result<T, E>;

    #[test]
    fn test_lcp_cache() {
        let mut cache = LcpCache::default();
        cache.set(4, 2000, 1000);
        cache.set(8, 4000, 1000);
        cache.set(12, 8000, 1000);

        assert_eq!(cache.get(10, 2006), Some(994));
        assert_eq!(cache.get(10, 4002), Some(998));
        assert_eq!(cache.get(20, 8008), Some(992));
        assert_eq!(cache.get(20, 3000), None);
    }

    #[test]
    #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
    fn test_lcp_with_cache() {
        let mut cache = LcpCache::default();
        let mut text = vec![b'A'; 4096];
        text[2047] = b'C';

        // Set a "lie" in the cache to confirm that it is used
        cache.set(0, 2048, 1024);
        assert_eq!(2047, lcp(&text[0..], &text[2048..], None));
        assert_eq!(
            1024,
            lcp(&text[0..], &text[2048..], Some((&cache, 0, 2048)))
        );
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
            assert_eq!(lcp(&a, &b, None), lcp_scalar(&a, &b), "mismatch at {at}");
        }
        for n in 0..len {
            assert_eq!(lcp(&a[..n], &a, None), n, "length {n}");
        }
    }

    #[test]
    #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
    fn lcp_uses_a_cache_entry_at_each_probe() {
        let len = 3 * LcpCache::PROBE_AT;
        let a = vec![b'A'; len];

        // the text positions the cache is given for a and b,
        // so the probe at i looks up (start_a + i, start_b + i)
        let (start_a, start_b) = (0, len);

        for probe in [LcpCache::PROBE_AT, 2 * LcpCache::PROBE_AT] {
            // the lookup at an earlier probe misses an entry
            // starting here, and 5 is short of the true LCP, so
            // lcp returns probe + 5 only from this probe's lookup
            let mut cache = LcpCache::default();
            cache.set(start_a + probe, start_b + probe, 5);
            assert_eq!(
                lcp(&a, &a, Some((&cache, start_a, start_b))),
                probe + 5,
                "probe {probe}"
            );

            for at in probe - 70..probe + 70 {
                let mut b = a.clone();
                b[at] = b'C';
                let true_lcp = lcp_scalar(&a[probe..], &b[probe..]);
                let mut cache = LcpCache::default();
                cache.set(start_a + probe, start_b + probe, true_lcp);
                assert_eq!(
                    lcp(&a, &b, Some((&cache, start_a, start_b))),
                    lcp_scalar(&a, &b),
                    "probe {probe}, mismatch at {at}"
                );
            }

            // suffix_lcp caps a comparison short of the text, so
            // an entry can run past the end of the slices, and
            // lcp must stop at their length
            let n = probe + 10;
            let mut cache = LcpCache::default();
            cache.set(start_a + probe, start_b + probe, len - probe);
            assert_eq!(
                lcp(&a[..n], &a[..n], Some((&cache, start_a, start_b))),
                n,
                "probe {probe}"
            );
        }
    }

    #[test]
    fn test_suffix_lcp() {
        let text = b"ACGTNNACGT$";
        assert_eq!(suffix_lcp(text, 0, 6, 0, text.len(), None), 4);
        assert_eq!(suffix_lcp(text, 0, 6, 0, 2, None), 2);
        assert_eq!(suffix_lcp(text, 0, 6, 2, 1, None), 3);
    }

    // a text in which the suffixes at 0 and DIST have an LCP of TRUE_LCP
    const DIST: usize = 4 * LcpCache::PROBE_AT;
    const TRUE_LCP: usize = 3000;

    fn repeat_text() -> Vec<u8> {
        let mut text = vec![b'A'; 4 * DIST];
        text[DIST + TRUE_LCP] = b'C';
        assert_eq!(lcp_scalar(&text, &text[DIST..]), TRUE_LCP);
        text
    }

    #[test]
    fn suffix_lcp_does_not_cache_a_short_comparison_after_a_long_skip() {
        let text = repeat_text();
        let len = text.len();

        // the LCP is over MIN_CACHEABLE, but all except the
        // last 1, 10 or 1,023 bytes of it come from the skip
        for compared in [1, 10, LcpCache::MIN_CACHEABLE - 1] {
            let mut cache = LcpCache::default();
            let skip = TRUE_LCP - compared;
            assert_eq!(
                suffix_lcp(&text, 0, DIST, skip, len, Some(&mut cache)),
                TRUE_LCP,
                "compared {compared}"
            );
            assert_eq!(cache.get(0, DIST), None, "compared {compared}");
        }
    }

    #[test]
    fn suffix_lcp_caches_a_long_comparison() {
        let text = repeat_text();
        let len = text.len();

        for compared in [LcpCache::MIN_CACHEABLE, 2000, TRUE_LCP] {
            let mut cache = LcpCache::default();
            let skip = TRUE_LCP - compared;
            assert_eq!(
                suffix_lcp(&text, 0, DIST, skip, len, Some(&mut cache)),
                TRUE_LCP,
                "compared {compared}"
            );
            assert_eq!(cache.get(0, DIST), Some(TRUE_LCP), "compared {compared}");
        }

        // a capped LCP is not cached, however long
        let mut cache = LcpCache::default();
        assert_eq!(suffix_lcp(&text, 0, DIST, 0, 2000, Some(&mut cache)), 2000);
        assert_eq!(cache.get(0, DIST), None);

        // and without a cache there is nothing to store to
        assert_eq!(suffix_lcp(&text, 0, DIST, 0, len, None), TRUE_LCP);
    }

    #[test]
    #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
    fn suffix_lcp_caches_after_a_cache_hit() {
        let text = repeat_text();
        let len = text.len();
        let entry = 2 * LcpCache::PROBE_AT;

        // an entry that starts at the second probe: the call compares
        // the bytes before it, and the entry it stores starts earlier
        let mut cache = LcpCache::default();
        cache.set(entry, DIST + entry, TRUE_LCP - entry);
        assert_eq!(cache.get(0, DIST), None);
        assert_eq!(
            suffix_lcp(&text, 0, DIST, 0, len, Some(&mut cache)),
            TRUE_LCP
        );
        assert_eq!(cache.get(0, DIST), Some(TRUE_LCP));

        // the same from a skip, where the hit comes at the first probe
        let mut cache = LcpCache::default();
        let skip = entry - LcpCache::PROBE_AT;
        cache.set(entry, DIST + entry, TRUE_LCP - entry);
        assert_eq!(
            suffix_lcp(&text, 0, DIST, skip, len, Some(&mut cache)),
            TRUE_LCP
        );
        assert_eq!(cache.get(0, DIST), Some(TRUE_LCP));

        // a "lie" in the cache, to confirm that the stored
        // LCP is the one the hit gave
        let mut cache = LcpCache::default();
        cache.set(entry, DIST + entry, 5);
        assert_eq!(
            suffix_lcp(&text, 0, DIST, 0, len, Some(&mut cache)),
            entry + 5
        );
        assert_eq!(cache.get(0, DIST), Some(entry + 5));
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

    #[test]
    fn range_min_matches_a_scan() {
        let values: Vec<u32> = (0..1000u32).map(|i| (i * 7919) % 613).collect();
        let table = super::RangeMin::new(values.clone());
        for lo in (0..1000).step_by(37) {
            for hi in (lo..1000).step_by(29) {
                let want = *values[lo..=hi].iter().min().unwrap();
                assert_eq!(table.min(lo, hi), want, "{lo}..={hi}");
            }
        }
    }
}
