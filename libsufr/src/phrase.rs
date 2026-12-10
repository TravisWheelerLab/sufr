//! Keys from a prefix-free parse of the text, after Boucher et al. 2019,
//! "Prefix-free parsing for building big BWTs",
//! <https://doi.org/10.1186/s13015-019-0148-5>.
//!
//! An anchor is a position whose next `WINDOW` bytes, the paper's window of
//! length w, hash into one part in `SPACING` of the hash range and are not
//! all one character. `SPACING` takes the place of the paper's modulus p. A
//! phrase runs from one anchor through the window of the next. The distinct
//! phrases are the dictionary, and the parse lists the phrases in text
//! order, each as its lexicographic rank in the dictionary.
//!
//! The phrase suffix of the suffix at `i` runs from `i` through the window
//! of the first anchor at or after `i`, or to the end of the text where
//! there is none. Where `i` is not an anchor, that is the one prefix of the
//! suffix in the paper's set S, the suffixes of phrases that are longer
//! than the window (lemma 3). At an anchor it is the window alone. The
//! phrase suffixes are prefix-free, as S is (lemma 1), so two suffixes with
//! different phrase suffixes are in the order of those (lemma 4). Two with
//! the same phrase suffix agree as far as its anchor and are in the order
//! of the anchors' suffixes. The key of a suffix is the rank of its phrase
//! suffix and then the rank of that anchor's suffix, so no two suffixes
//! share a key.
//!
//! The text is not padded as in the paper. Phrase 0 starts at position 0,
//! and the text ends in a byte found nowhere else in it, so the suffixes of
//! the last phrase are unique.

use crate::build::{KeyScheme, PAR_GRAIN_SIZE};
use crate::io::Int;
use crate::lcp::{lcp, LcpCache, RangeMin};
use crate::{anchors::AnchorTies, runs::Runs};
use log::info;
use rayon::prelude::*;
use std::{cell::RefCell, time::Instant};
use thread_local::ThreadLocal;

// windows of 12 to 32 bytes timed alike on mtb200, ecoli200 and
// hg38. a spacing of 64 was slower on all three, and 256 put
// mtb200 over the cutoff
const WINDOW: usize = 16;
const SPACING: u64 = 128;

/// The longest phrase that gets phrase keys.
//
// a long run of one character holds no anchor, so it is one
// phrase, and sort_suffixes takes time in the square of its
// length: about 48 s for 200,000 N in one genome of a
// collection. at 4,096 the sort takes tens of ms. the phrases
// of a text average SPACING + WINDOW bytes, so a longer one
// is a run with no anchor and not an ordinary phrase
const MAX_PHRASE: usize = 4096;

/// The bits in a bucket number of a phrase key.
// TODO: measured on mtb200 and mtb2000 only, where 12 to 16 bits were
// close and the 20 to 22 bits of packed keys took up to twice as long
const BUCKET_BITS: u32 = 14;

/// The keys of a build from the phrases of its text.
pub(crate) struct PhraseKeys {
    /// The positions of the anchors, in text order.
    anchors: Vec<usize>,

    /// For each phrase in text order, where the ranks of its phrase suffixes
    /// start in `suffix_rank`. Equal phrases share one base.
    phrase_base: Vec<u32>,

    /// The rank of each phrase suffix among all distinct phrase suffixes,
    /// at its phrase's base plus its offset in the phrase.
    suffix_rank: Vec<u32>,

    /// For each anchor in text order, the rank of its suffix among the
    /// anchors' suffixes, from 1.
    anchor_rank: Vec<u32>,

    /// The LCPs that give a key's LCP, when the build writes LCPs.
    lcps: Option<Lcps>,

    /// The number of anchors plus one: a key is
    /// `suffix_rank * radix + anchor_rank`.
    radix: u64,

    /// The bits below a key's bucket number.
    shift: u32,

    num_buckets: usize,
}

/// The LCPs of the phrase suffixes and the anchors' suffixes, each in
/// sorted order.
struct Lcps {
    /// The LCP of the phrase suffix of each rank with the one ranked before
    /// it, and 0 at rank 0.
    suffixes: RangeMin,

    /// The LCP of the suffix of the anchor of each rank with the one ranked
    /// before it, at the rank less one, and 0 at the first.
    anchors: RangeMin,

    /// The anchor of each rank, at the rank less one.
    by_rank: Vec<u32>,
}

/// Where a scan is: the phrase that holds the suffix, and its offset there.
#[derive(Clone, Copy)]
pub(crate) struct PhrasePosition {
    phrase: usize,
    offset: usize,
}

/// The result of parsing a text: keys that order every suffix, or anchor
/// ranks that order the runs of equal packed keys.
pub(crate) enum Parse {
    Keys(PhraseKeys),
    Anchors(AnchorTies),
}

impl Parse {
    /// The phrase keys of `text`, which ends in a byte found nowhere else in
    /// it, or the ranks of its anchors where the phrases of its dictionary
    /// add up to more than a twentieth of it or hold a phrase longer than
    /// `MAX_PHRASE`.
    ///
    /// Returns `None` for a text whose counts or LCPs do not fit 32 bits.
    pub(crate) fn new(text: &[u8], with_lcp: bool) -> Option<Self> {
        let n = text.len();
        let now = Instant::now();
        let anchors = anchors(text);
        let m = anchors.len();
        if m + 1 >= u32::MAX as usize {
            return None;
        }
        let phrases = Phrases {
            text,
            anchors: &anchors,
        };
        let (dictionary, parse) = phrases.dictionary();
        let (base, total) = phrases.bases(&dictionary);
        let longest = dictionary
            .iter()
            .map(|&p| phrases.bytes(p as usize).len())
            .max()
            .unwrap_or(0);
        // the cutoff lies between 3.6% of n (mtb200, where phrase keys
        // win) and 23.6% (ecoli200, where anchors win at 8 and 32
        // threads)
        if total > n / 20 || total >= u32::MAX as usize || longest > MAX_PHRASE {
            info!(
                "Phrase keys: {} distinct phrases of {} hold {total} suffixes \
                 with one of {longest} bytes, too much for a text of {n}",
                dictionary.len(),
                m + 1
            );
            let ties = anchor_ties(text, &anchors, &parse, with_lcp)?;
            info!("Ranked {m} anchors in {:?}", now.elapsed());
            return Some(Parse::Anchors(ties));
        }

        let phrase_base: Vec<u32> = parse.iter().map(|&d| base[d as usize]).collect();
        let anchor_rank = anchor_ranks(&parse);
        drop(parse);
        let (suffix_rank, ranks, suffix_lcps) =
            phrases.rank_suffixes(&dictionary, &base, total, with_lcp);
        let lcps = match suffix_lcps {
            Some(suffixes) => {
                let by_rank = by_rank(&anchor_rank);
                let anchors =
                    RangeMin::new(anchor_lcps(text, &anchors, &anchor_rank, &by_rank)?);
                Some(Lcps {
                    suffixes,
                    anchors,
                    by_rank,
                })
            }
            None => None,
        };

        let radix = m as u64 + 1;
        let keys = ranks.checked_mul(radix)?;
        let bits = 64 - (keys - 1).leading_zeros();
        let shift = bits.saturating_sub(BUCKET_BITS);
        let num_buckets = ((keys - 1) >> shift) as usize + 1;
        info!(
            "Phrase keys: {m} anchors, {} distinct phrases, {ranks} distinct \
             phrase suffixes in {:?}",
            dictionary.len(),
            now.elapsed()
        );
        Some(Parse::Keys(PhraseKeys {
            anchors,
            phrase_base,
            suffix_rank,
            anchor_rank,
            lcps,
            radix,
            shift,
            num_buckets,
        }))
    }
}

/// The phrases of a text, cut at its anchors.
///
/// Phrase 0 runs from position 0 through the window of anchor 0, and phrase
/// `p > 0` from anchor `p - 1` through the window of anchor `p`. The last
/// phrase, after the last anchor, runs to the end of the text.
struct Phrases<'a> {
    text: &'a [u8],
    anchors: &'a [usize],
}

/// A phrase suffix of the dictionary, while the phrase suffixes are ranked.
#[derive(Clone, Copy)]
struct SuffixEntry {
    /// The word of the phrase suffix at the depth being sorted. Once sorted,
    /// 1 where the phrase suffix differs from the one before it and 0 where
    /// the two are equal.
    key: u64,

    /// The phrase's place in the dictionary.
    phrase: u32,

    /// The offset of the phrase suffix in its phrase.
    offset: u32,
}

impl Phrases<'_> {
    fn len(&self) -> usize {
        self.anchors.len() + 1
    }

    fn start(&self, p: usize) -> usize {
        match p {
            0 => 0,
            _ => self.anchors[p - 1],
        }
    }

    fn end(&self, p: usize) -> usize {
        match self.anchors.get(p) {
            Some(&anchor) => anchor + WINDOW,
            None => self.text.len(),
        }
    }

    fn bytes(&self, p: usize) -> &[u8] {
        &self.text[self.start(p)..self.end(p)]
    }

    /// The number of phrase suffixes of phrase `p`: from its start through
    /// the anchor that ends it, or to the end of the text for the last.
    fn suffixes(&self, p: usize) -> usize {
        let len = self.end(p) - self.start(p);
        match p < self.anchors.len() {
            true => len - WINDOW + 1,
            false => len,
        }
    }

    /// The dictionary, as the first phrase of each distinct phrase in
    /// lexicographic order, and the parse: for each phrase in text order,
    /// its rank in the dictionary.
    fn dictionary(&self) -> (Vec<u32>, Vec<u32>) {
        // phrases are sorted on their first 16 bytes, read once, and whole
        // only where those are equal
        let mut keyed: Vec<(u64, u64, u32)> = (0..self.len() as u32)
            .into_par_iter()
            .with_min_len(PAR_GRAIN_SIZE)
            .map(|p| {
                let bytes = self.bytes(p as usize);
                let len = bytes.len().min(16);
                let mut head = [0u8; 16];
                head[..len].copy_from_slice(&bytes[..len]);
                let head = u128::from_be_bytes(head);
                ((head >> 64) as u64, head as u64, p)
            })
            .collect();
        let whole = |a: &(u64, u64, u32)| self.bytes(a.2 as usize);
        keyed.par_sort_unstable_by(|a, b| {
            (a.0, a.1)
                .cmp(&(b.0, b.1))
                .then_with(|| whole(a).cmp(whole(b)))
        });
        let groups: Vec<&[(u64, u64, u32)]> = keyed
            .par_chunk_by(|a, b| (a.0, a.1) == (b.0, b.1) && whole(a) == whole(b))
            .collect();
        let mut parse = vec![0u32; self.len()];
        let dictionary = groups
            .iter()
            .enumerate()
            .map(|(d, group)| {
                for &(_, _, p) in *group {
                    parse[p as usize] = d as u32;
                }
                group[0].2
            })
            .collect();
        (dictionary, parse)
    }

    /// For each phrase of the dictionary, where its phrase suffixes start
    /// among those of all of them, and the number of them all.
    fn bases(&self, dictionary: &[u32]) -> (Vec<u32>, usize) {
        let mut base = Vec::with_capacity(dictionary.len());
        let mut total = 0usize;
        for &p in dictionary {
            base.push(total as u32);
            total += self.suffixes(p as usize);
        }
        (base, total)
    }

    /// The phrase suffix that `e` stands for.
    fn suffix(&self, dictionary: &[u32], e: &SuffixEntry) -> &[u8] {
        let p = dictionary[e.phrase as usize] as usize;
        &self.text[self.start(p) + e.offset as usize..self.end(p)]
    }

    /// The rank of each phrase suffix of the dictionary among them all, at
    /// the base of its phrase plus its offset; the number of ranks; and when
    /// `with_lcp`, the LCP of the phrase suffix of each rank with the one
    /// ranked before it, and 0 at rank 0.
    fn rank_suffixes(
        &self,
        dictionary: &[u32],
        base: &[u32],
        total: usize,
        with_lcp: bool,
    ) -> (Vec<u32>, u64, Option<RangeMin>) {
        let mut entries: Vec<SuffixEntry> = dictionary
            .par_iter()
            .enumerate()
            .flat_map_iter(|(d, &p)| {
                (0..self.suffixes(p as usize)).map(move |offset| {
                    let mut e = SuffixEntry {
                        key: 0,
                        phrase: d as u32,
                        offset: offset as u32,
                    };
                    e.key = word(self.suffix(dictionary, &e), 0);
                    e
                })
            })
            .collect();
        self.sort_suffixes(dictionary, &mut entries);

        let at = |e: &SuffixEntry| (base[e.phrase as usize] + e.offset) as usize;
        let mut suffix_rank = vec![0u32; total];
        let mut rank = 0u32;
        for (k, e) in entries.iter().enumerate() {
            if k > 0 && e.key == 1 {
                rank += 1;
            }
            suffix_rank[at(e)] = rank;
        }
        // the first entry of each rank after the first, and its LCP with
        // the last entry of the rank before
        let lcps = with_lcp.then(|| {
            let found: Vec<(u32, u32)> = (1..entries.len())
                .into_par_iter()
                .with_min_len(PAR_GRAIN_SIZE)
                .filter(|&k| entries[k].key == 1)
                .map(|k| {
                    let (a, b) = (&entries[k - 1], &entries[k]);
                    let shared = lcp(
                        self.suffix(dictionary, a),
                        self.suffix(dictionary, b),
                        None,
                    );
                    (suffix_rank[at(b)], shared as u32)
                })
                .collect();
            let mut values = vec![0u32; rank as usize + 1];
            for (r, l) in found {
                values[r as usize] = l;
            }
            RangeMin::new(values)
        });
        (suffix_rank, rank as u64 + 1, lcps)
    }

    /// Sort `entries` by their phrase suffixes, and set the key of each to 1
    /// where its phrase suffix differs from the one before it and to 0 where
    /// the two are equal.
    //
    // TODO: the paper sorts the dictionary's suffixes with gSACAK in linear
    // time. this sort reads a run of one character inside a phrase 8 bytes
    // at a time for each suffix in it, so a long one costs the square of its
    // length
    fn sort_suffixes(&self, dictionary: &[u32], entries: &mut [SuffixEntry]) {
        let suffix = |e: &SuffixEntry| self.suffix(dictionary, e);
        // the number of bytes of the phrase suffix in the word at `depth`.
        // a phrase suffix that ends sorts before a longer one whose word
        // holds the same bytes followed by zeros
        let valid = |e: &SuffixEntry, depth: usize| (suffix(e).len() - depth).min(8);
        let order = |depth: usize| {
            move |a: &SuffixEntry, b: &SuffixEntry| {
                a.key
                    .cmp(&b.key)
                    .then_with(|| valid(a, depth).cmp(&valid(b, depth)))
            }
        };
        let same = |depth: usize| {
            move |a: &SuffixEntry, b: &SuffixEntry| {
                a.key == b.key && valid(a, depth) == valid(b, depth)
            }
        };
        // each group of entries that agree through the word at `depth` is
        // sorted on its next word. a stack in place of recursion, because
        // a group goes one level deeper for every 8 bytes its entries share
        let settle = |group: &mut [SuffixEntry]| {
            let mut stack = vec![(0, group.len(), 0)];
            while let Some((lo, hi, depth)) = stack.pop() {
                let part = &mut group[lo..hi];
                if part.len() == 1 || valid(&part[0], depth) < 8 {
                    // one phrase suffix, or equal ones that end in this word
                    part[0].key = 1;
                    part[1..].iter_mut().for_each(|e| e.key = 0);
                    continue;
                }
                let next = depth + 8;
                part.iter_mut().for_each(|e| e.key = word(suffix(e), next));
                part.sort_unstable_by(order(next));
                let mut at = lo;
                for chunk in part.chunk_by(same(next)) {
                    stack.push((at, at + chunk.len(), next));
                    at += chunk.len();
                }
            }
        };
        entries.par_sort_unstable_by(order(0));
        entries.par_chunk_by_mut(same(0)).for_each(settle);
    }
}

/// The 8 bytes of `bytes` from `depth`, as a big-endian number, with zeros
/// past its end.
fn word(bytes: &[u8], depth: usize) -> u64 {
    let bytes = &bytes[depth..];
    let len = bytes.len().min(8);
    let mut word = [0u8; 8];
    word[..len].copy_from_slice(&bytes[..len]);
    u64::from_be_bytes(word)
}

impl KeyScheme for PhraseKeys {
    type RollingKeyState = PhrasePosition;

    fn num_buckets(&self) -> usize {
        self.num_buckets
    }

    #[inline(always)]
    fn bucket(&self, key: u64) -> usize {
        (key >> self.shift) as usize
    }

    fn start(&self, _text: &[u8], i: usize) -> PhrasePosition {
        // the phrase that holds i is the one after the last anchor before i
        let phrase = self.anchors.partition_point(|&a| a < i);
        let offset = match phrase {
            0 => i,
            _ => i - self.anchors[phrase - 1],
        };
        PhrasePosition { phrase, offset }
    }

    #[inline(always)]
    fn advance(&self, _text: &[u8], i: usize, state: &mut PhrasePosition) {
        if self.anchors.get(state.phrase) == Some(&i) {
            state.phrase += 1;
            state.offset = 1;
        } else {
            state.offset += 1;
        }
    }

    #[inline(always)]
    fn key(&self, state: &PhrasePosition) -> u64 {
        let at = self.phrase_base[state.phrase] as usize + state.offset;
        // past the last anchor, the phrase suffix ends the text and no
        // anchor rank is needed
        let anchor = self.anchor_rank.get(state.phrase).copied().unwrap_or(0);
        self.suffix_rank[at] as u64 * self.radix + anchor as u64
    }

    fn order_ties<W: Int>(
        &self,
        _text: &[u8],
        _sa: &mut [W],
        _lcp: &mut [W],
        _lcp_cache: &ThreadLocal<RefCell<LcpCache>>,
    ) {
        unreachable!("no two suffixes share a phrase key")
    }

    fn lcp(&self, text: &[u8], a: usize, b: usize) -> usize {
        crate::build::find_lcp(text, a, b, text.len(), 0, None)
    }

    fn key_lcp(
        &self,
        _text_len: usize,
        (key_a, a): (u64, usize),
        (key_b, _): (u64, usize),
    ) -> usize {
        let Some(lcps) = &self.lcps else {
            return 0;
        };
        let (rank_a, rank_b) = (key_a / self.radix, key_b / self.radix);
        if rank_a != rank_b {
            // phrase suffixes are prefix-free, so the suffixes differ
            // where their phrase suffixes do
            return lcps.suffixes.min(rank_a as usize + 1, rank_b as usize) as usize;
        }
        // equal phrase suffixes: the two suffixes agree as far as their
        // anchors, then as far as the anchors' suffixes do. both have an
        // anchor, since a phrase suffix without one holds the end of the
        // text and so is unique
        let (anchor_a, anchor_b) =
            ((key_a % self.radix) as usize, (key_b % self.radix) as usize);
        let at = self.anchors[lcps.by_rank[anchor_a - 1] as usize];
        at - a + lcps.anchors.min(anchor_a, anchor_b - 1) as usize
    }
}

/// The positions of the anchors of `text`, in order.
fn anchors(text: &[u8]) -> Vec<usize> {
    // 2^64 / φ, the golden-ratio constant, also used by the LCP cache
    const BASE: u64 = 0x9E37_79B9_7F4A_7C15;
    let n = text.len();
    // the weight of a window's first byte in its hash
    let top = (1..WINDOW).fold(1u64, |top, _| top.wrapping_mul(BASE));
    // the number of positions with a whole window after them
    let windows = (n + 1).saturating_sub(WINDOW);
    (0..windows.div_ceil(64))
        .into_par_iter()
        .with_min_len(PAR_GRAIN_SIZE)
        .flat_map_iter(|word| {
            let start = word * 64;
            let end = (start + 64).min(windows);
            let mut hash = text[start..start + WINDOW].iter().fold(0u64, |hash, &c| {
                hash.wrapping_mul(BASE).wrapping_add(c as u64)
            });
            let mut found = Vec::new();
            for i in start..end {
                if ((mix(hash) as u128 * SPACING as u128) >> 64) == 0
                    && text[i + 1..i + WINDOW].iter().any(|&c| c != text[i])
                {
                    found.push(i);
                }
                if i + 1 < end {
                    hash = hash
                        .wrapping_sub((text[i] as u64).wrapping_mul(top))
                        .wrapping_mul(BASE)
                        .wrapping_add(text[i + WINDOW] as u64);
                }
            }
            found
        })
        .collect()
}

/// The anchor ranks of `text`, from its `parse`.
fn anchor_ties(
    text: &[u8],
    anchors: &[usize],
    parse: &[u32],
    with_lcp: bool,
) -> Option<AnchorTies> {
    let rank = anchor_ranks(parse);
    let lcps = match with_lcp {
        true => {
            let by_rank = by_rank(&rank);
            Some(RangeMin::new(anchor_lcps(text, anchors, &rank, &by_rank)?))
        }
        false => None,
    };
    let runs = Runs::new(text)?;
    Some(AnchorTies::new(
        text.len(),
        WINDOW,
        anchors,
        rank,
        lcps,
        runs,
    ))
}

/// For each anchor in text order, the rank of its suffix among the anchors'
/// suffixes, from 1, from the `parse`.
//
// TODO: the paper sorts the parse with SACA-K in linear time. prefix
// doubling takes a round for each doubling of the longest repeated run of
// phrases
fn anchor_ranks(parse: &[u32]) -> Vec<u32> {
    // the phrase that starts at anchor k is phrase k + 1
    double(first_places(&parse[1..]))
}

/// The anchor of each rank, at the rank less one.
fn by_rank(rank: &[u32]) -> Vec<u32> {
    let mut by_rank = vec![0u32; rank.len()];
    for (k, &r) in rank.iter().enumerate() {
        by_rank[r as usize - 1] = k as u32;
    }
    by_rank
}

/// The LCP of the suffix of the anchor of each rank with the one ranked
/// before it, at the rank less one, or `None` where one does not fit 32
/// bits.
fn anchor_lcps(
    text: &[u8],
    anchors: &[usize],
    rank: &[u32],
    by_rank: &[u32],
) -> Option<Vec<u32>> {
    // a Kasai walk over the anchors in text order. say anchor k shares
    // `l` bytes with b, the anchor ranked before it, and anchor k + 1 is
    // `gap` further on. if `l` covers `gap` and the window, b + gap is an
    // anchor too, since an anchor depends only on its window. it sorts
    // before anchor k + 1 and shares `l - gap` bytes with it, so the
    // anchor ranked just before k + 1 shares at least that many. the walk
    // starts over at each chunk so that chunks run on all threads
    //
    // chunks of 2^10 to 2^16 timed alike on mtb200, ecoli200 and hg38
    const CHUNK: usize = 1 << 14;
    let m = anchors.len();
    let found: Vec<Vec<(u32, usize)>> = (0..m.div_ceil(CHUNK))
        .into_par_iter()
        .map(|chunk| {
            let first = chunk * CHUNK;
            let mut out = Vec::with_capacity(CHUNK);
            let mut l = 0usize;
            for k in first..(first + CHUNK).min(m) {
                let place = rank[k] as usize - 1;
                if place == 0 {
                    l = 0;
                    continue;
                }
                let gap = match k > first {
                    true => anchors[k] - anchors[k - 1],
                    false => usize::MAX,
                };
                l = match l >= gap.saturating_add(WINDOW) {
                    true => l - gap,
                    false => 0,
                };
                let (a, b) = (anchors[k], anchors[by_rank[place - 1] as usize]);
                l += lcp(&text[a + l..], &text[b + l..], None);
                out.push((place as u32, l));
            }
            out
        })
        .collect();
    let mut values = vec![0u32; m];
    for (place, l) in found.into_iter().flatten() {
        values[place as usize] = u32::try_from(l).ok()?;
    }
    Some(values)
}

#[inline]
fn mix(mut hash: u64) -> u64 {
    hash ^= hash >> 32;
    // TODO: where this multiplier came from was not recorded
    hash = hash.wrapping_mul(0xD6E8_FEB8_6659_FD93);
    hash ^ (hash >> 32)
}

/// For each value in `ranks`, one more than the number of values below it.
fn first_places(ranks: &[u32]) -> Vec<u32> {
    let mut order: Vec<u32> = (0..ranks.len() as u32).collect();
    order.par_sort_unstable_by_key(|&i| ranks[i as usize]);
    let mut places = vec![0u32; ranks.len()];
    let mut before = 0;
    for same in order.chunk_by(|&a, &b| ranks[a as usize] == ranks[b as usize]) {
        for &i in same {
            places[i as usize] = before + 1;
        }
        before += same.len() as u32;
    }
    places
}

/// The ranks of the anchors' suffixes from the places of their phrases, by
/// prefix doubling.
///
/// The anchors' suffixes are in the order of the suffixes of the parse that
/// start at their phrases (lemma 7 of the paper), so the doubling steps a
/// phrase at a time.
///
/// `rank` starts as the places: for each anchor in text order, one more
/// than the number of anchors whose phrases sort before its own. After a
/// round with step `h`, `rank` orders the anchors by their first `2 * h`
/// phrases. An anchor that shares its rank with no other is not sorted
/// again. The last phrase holds the end of the text, so every anchor
/// settles.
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
        // past the last anchor counts as 0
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
        for group in keyed.chunk_by(|a, b| a.0 == b.0) {
            // anchors that agree on `after` take the group's rank plus the
            // number of its anchors before them
            let mut before = 0;
            for same in group.chunk_by(|a, b| a.1 == b.1) {
                for &(_, _, i) in same {
                    rank[i as usize] = group[0].0 + before;
                    if same.len() > 1 {
                        still.push(i);
                    }
                }
                before += same.len() as u32;
            }
        }
        tied = still;
        h *= 2;
    }
    rank
}

#[cfg(test)]
mod test {
    use super::{Parse, WINDOW};
    use crate::build::KeyScheme;

    use fastrand::Rng;

    // copies of one random genome with a changed base in some, so most
    // phrases repeat, and a run of N in a few, so a few are long. few
    // enough that the dictionary stays under the cutoff
    fn collection(rng: &mut Rng, copies: usize) -> Vec<u8> {
        let genome: Vec<u8> = (0..3000).map(|_| b"ACGT"[rng.usize(..4)]).collect();
        let mut text = vec![];
        for _ in 0..copies {
            let mut copy = genome.clone();
            if rng.usize(..8) == 0 {
                let at = rng.usize(..copy.len());
                copy[at] = b"ACGT"[rng.usize(..4)];
            }
            if rng.usize(..16) == 0 {
                let at = rng.usize(..copy.len() - 300);
                copy[at..at + 200].fill(b'N');
            }
            text.extend_from_slice(&copy);
            text.push(b'%');
        }
        text.push(b'$');
        text
    }

    #[test]
    fn keys_are_unique_and_a_scan_starts_anywhere() {
        let mut rng = Rng::with_seed(7);
        for copies in [60, 100, 150] {
            let text = collection(&mut rng, copies);
            let Some(Parse::Keys(keys)) = Parse::new(&text, true) else {
                panic!("a repetitive text");
            };
            let mut state = keys.start(&text, 0);
            let mut by_key: Vec<(u64, usize)> = vec![];
            for i in 0..text.len() {
                by_key.push((keys.key(&state), i));
                keys.advance(&text, i, &mut state);
            }
            // a scan started anywhere agrees with one from the start
            for i in [1, 100, 2999, 3000, text.len() - 1] {
                assert_eq!(keys.key(&keys.start(&text, i)), by_key[i].0, "at {i}");
            }
            by_key.sort_unstable();
            assert!(
                by_key.windows(2).all(|w| w[0].0 < w[1].0),
                "{copies} copies"
            );
        }
    }

    #[test]
    fn no_anchor_sits_on_a_window_of_one_character() {
        // a run hashes alike at every position, so each byte value's run
        // would hold anchors throughout with odds of one in SPACING
        let mut text = vec![];
        for c in (0..=255u8).filter(|&c| c != b'$') {
            text.extend(std::iter::repeat_n(c, 100));
        }
        text.push(b'$');
        for a in super::anchors(&text) {
            let window = &text[a..a + WINDOW];
            assert!(window.iter().any(|&c| c != window[0]), "at {a}");
        }
    }
}
