//! Search a suffix array

use crate::{
    error::QueryError,
    io::Int,
    lcp::{lcp, mask_offset, masked_lcp},
    source::Source,
    typed::TypedSuffixArray,
    SuffixArray,
};
use std::{
    cmp::{min, Ordering},
    io,
    ops::Range,
};

/// The suffixes matching one query, as a range of ranks in the
/// suffix array.
#[derive(Debug)]
pub struct Hits<'a> {
    suffix_array: &'a SuffixArray,
    ranks: Range<usize>,
}

/// Where a hit falls in the sequences of the text.
#[derive(Debug, PartialEq)]
#[non_exhaustive]
pub struct Location<'a> {
    /// The rank of the suffix in the suffix array.
    pub rank: usize,

    /// The position of the hit in the text.
    pub suffix: usize,

    /// The name of the sequence holding the hit.
    pub sequence_name: &'a str,

    /// The start of that sequence in the text.
    pub sequence_start: usize,

    /// The position of the hit in its sequence.
    pub position: usize,
}

/// A hit with the window of its sequence around it.
#[derive(Debug, PartialEq)]
#[non_exhaustive]
pub struct Extraction<'a> {
    /// The hit.
    pub location: Location<'a>,

    /// The window, relative to the start of the sequence. Its bytes are
    /// `text(sequence_start + window)`.
    pub sequence_range: Range<usize>,

    /// The position of the hit in the window.
    pub suffix_offset: usize,
}

impl<'a> Hits<'a> {
    pub(crate) fn new(suffix_array: &'a SuffixArray, ranks: Range<usize>) -> Self {
        Hits {
            suffix_array,
            ranks,
        }
    }

    /// The number of hits.
    pub fn count(&self) -> usize {
        self.ranks.len()
    }

    /// Whether nothing matched.
    pub fn is_empty(&self) -> bool {
        self.ranks.is_empty()
    }

    /// The ranks of the hits in the suffix array, empty when nothing
    /// matched.
    pub fn ranks(&self) -> Range<usize> {
        self.ranks.clone()
    }

    /// The positions of the hits in the text, in rank order.
    pub fn suffixes(&self) -> Result<Vec<usize>, QueryError> {
        self.suffix_array.suffixes(self.ranks())
    }

    /// The hits within their sequences, in the order of the sequences in
    /// the input and then by position.
    pub fn locate(&self) -> Result<Vec<Location<'a>>, QueryError> {
        self.suffix_array.locate(self.ranks())
    }

    /// The hits in rank order, each with a window of its sequence: up to
    /// `before` bytes before the hit and `after` bytes from its start, or
    /// to the end of the sequence when `after` is `None`.
    pub fn extract(
        &self,
        before: usize,
        after: Option<usize>,
    ) -> Result<Vec<Extraction<'a>>, QueryError> {
        self.suffix_array.extract(self.ranks(), before, after)
    }
}

/// How a query compares to a suffix.
#[derive(Debug)]
struct Comparison {
    /// Whether the query sorts before, after, or with the suffix.
    cmp: Ordering,

    /// The LCP of the query and the suffix.
    lcp: usize,
}

impl<W: Int, T: Source<u8>, S: Source<W>> TypedSuffixArray<W, T, S> {
    /// The ranks of the suffixes matching `query`, empty when none match.
    pub(crate) fn matching_ranks(
        &self,
        query: &[u8],
    ) -> Result<Range<usize>, QueryError> {
        let n = self.num_searched();
        let first = self.first_match(query, 0, n - 1, 0, 0);
        let Some(start) = first.map_err(|e| self.query_error(e))? else {
            return Ok(0..0);
        };
        let end = self
            .last_match(query, start, n - 1, n, 0, 0)
            .map_err(|e| self.query_error(e))?
            .unwrap_or(start);
        Ok(self.searched_ranks(start, end))
    }

    fn first_match(
        &self,
        qry: &[u8],
        low: usize,
        high: usize,
        left_lcp: usize,
        right_lcp: usize,
    ) -> io::Result<Option<usize>> {
        if high >= low {
            let mid = low + ((high - low) / 2);
            let Some(mid_val) = self.searched_suffix(mid)? else {
                return Ok(None);
            };
            let mid_val = mid_val.to_usize();
            let mid_cmp = self.compare(qry, mid_val, min(left_lcp, right_lcp))?;

            let mid_minus_one = if mid > 0 {
                match self.searched_suffix(mid - 1)? {
                    Some(suffix) => suffix.to_usize(),
                    None => return Ok(None),
                }
            } else {
                mid_val
            };

            if mid_cmp.cmp == Ordering::Equal
                && (mid == 0
                    || self.compare(qry, mid_minus_one, 0)?.cmp == Ordering::Greater)
            {
                Ok(Some(mid))
            } else if mid_cmp.cmp == Ordering::Greater {
                self.first_match(qry, mid + 1, high, mid_cmp.lcp, right_lcp)
            } else if mid == 0 {
                // nothing sorts below rank 0
                Ok(None)
            } else {
                self.first_match(qry, low, mid - 1, left_lcp, mid_cmp.lcp)
            }
        } else {
            Ok(None)
        }
    }

    fn last_match(
        &self,
        qry: &[u8],
        low: usize,
        high: usize,
        n: usize,
        left_lcp: usize,
        right_lcp: usize,
    ) -> io::Result<Option<usize>> {
        if high >= low {
            let mid = low + ((high - low) / 2);
            let Some(mid_val) = self.searched_suffix(mid)? else {
                return Ok(None);
            };
            let mid_val = mid_val.to_usize();
            let mid_cmp = self.compare(qry, mid_val, min(left_lcp, right_lcp))?;

            let mid_plus_one = if mid < n - 1 {
                match self.searched_suffix(mid + 1)? {
                    Some(suffix) => suffix.to_usize(),
                    None => return Ok(None),
                }
            } else {
                mid_val
            };

            if mid_cmp.cmp == Ordering::Equal
                && (mid == n - 1
                    || self.compare(qry, mid_plus_one, 0)?.cmp == Ordering::Less)
            {
                Ok(Some(mid))
            } else if mid_cmp.cmp == Ordering::Less && mid == 0 {
                // nothing sorts below rank 0
                Ok(None)
            } else if mid_cmp.cmp == Ordering::Less {
                self.last_match(qry, low, mid - 1, n, left_lcp, mid_cmp.lcp)
            } else {
                self.last_match(qry, mid + 1, high, n, mid_cmp.lcp, right_lcp)
            }
        } else {
            Ok(None)
        }
    }

    /// How `query` compares to the suffix at `suffix_pos`, which share
    /// their first `skip` characters.
    fn compare(
        &self,
        query: &[u8],
        suffix_pos: usize,
        skip: usize,
    ) -> io::Result<Comparison> {
        let max_query_len = self.max_query_len;
        let lcp = self.query_lcp(query, suffix_pos, skip)?;
        let seed_mask = self.header.seed_mask();
        let cmp = if (max_query_len > 0) && (lcp >= max_query_len) {
            Ordering::Equal
        } else if seed_mask.is_some_and(|m| lcp >= m.weight()) {
            // suffixes that agree on every care position are in position
            // order, not text order, so comparing the query's bytes past
            // the mask would send the search the wrong way. A query that
            // matches every care position is a match
            Ordering::Equal
        } else {
            let full_offset = match seed_mask {
                Some(seed_mask) => mask_offset(lcp, seed_mask),
                None => lcp,
            };
            match (
                query.get(full_offset),
                &self.text_byte(suffix_pos + full_offset)?,
            ) {
                (None, _) => Ordering::Equal,
                (Some(a), Some(b)) => a.cmp(b),
                // the query matched the whole suffix, sentinel
                // included, and has bytes left: T$A against the
                // suffix T$ at the end of ACGTNNACGT$. A suffix
                // that is a proper prefix of the query sorts
                // before it
                (Some(_), None) => Ordering::Greater,
            }
        };

        Ok(Comparison { lcp, cmp })
    }

    /// The LCP of `query` and the suffix at `suffix_pos`, which share their
    /// first `skip` characters, counted in care positions under a seed mask.
    fn query_lcp(
        &self,
        query: &[u8],
        suffix_pos: usize,
        skip: usize,
    ) -> io::Result<usize> {
        let text_len = self.header.text_len;
        let max_query_len = self.max_query_len;
        Ok(match self.header.seed_mask() {
            None => {
                if (max_query_len > 0) && (skip >= max_query_len) {
                    skip
                } else {
                    let text_start = suffix_pos + skip;
                    let text_end = if max_query_len > 0 {
                        min(text_len, text_start + max_query_len)
                    } else {
                        min(text_len, text_start + query.len())
                    };
                    let text = self.text_slice(text_start..text_end)?;
                    skip + lcp(query.get(skip..).unwrap_or_default(), &text, None)
                }
            }
            Some(seed_mask) => {
                if skip >= seed_mask.weight()
                    || (max_query_len > 0 && skip >= max_query_len)
                {
                    skip
                } else {
                    let end = if max_query_len > 0 {
                        min(max_query_len, seed_mask.weight())
                    } else {
                        seed_mask.weight()
                    };
                    let positions = &seed_mask.positions()[skip..end];
                    let last = positions[positions.len() - 1];
                    let text_end = min(text_len, suffix_pos + last + 1);
                    let text = self.text_slice(suffix_pos..text_end)?;
                    skip + masked_lcp(query, &text, positions)
                }
            }
        })
    }

    pub(crate) fn locate(
        &self,
        ranks: Range<usize>,
    ) -> Result<Vec<Location<'_>>, QueryError> {
        let seq_starts = &self.header.sequence_starts;
        let suffixes = self.suffixes(ranks.clone())?;
        let mut locations: Vec<Location> = ranks
            .zip(suffixes)
            .map(|(rank, suffix)| {
                let i = seq_starts.partition_point(|&val| val <= suffix) - 1;
                Location {
                    rank,
                    suffix,
                    sequence_name: &self.header.sequence_names[i],
                    sequence_start: seq_starts[i],
                    position: suffix - seq_starts[i],
                }
            })
            .collect();
        locations.sort_by_key(|l| (l.sequence_start, l.position));
        Ok(locations)
    }

    pub(crate) fn extract(
        &self,
        ranks: Range<usize>,
        before: usize,
        after: Option<usize>,
    ) -> Result<Vec<Extraction<'_>>, QueryError> {
        let suffixes = self.suffixes(ranks.clone())?;
        Ok(ranks
            .zip(suffixes)
            .map(|(rank, suffix)| self.extraction(rank, suffix, before, after))
            .collect())
    }

    fn extraction(
        &self,
        rank: usize,
        suffix: usize,
        before: usize,
        after: Option<usize>,
    ) -> Extraction<'_> {
        let seq_starts = &self.header.sequence_starts;
        let text_len = self.header.text_len;
        let i = seq_starts.partition_point(|&val| val <= suffix) - 1;
        let sequence_start = seq_starts[i];

        // the delimiter sits before the next sequence's start, and
        // the sentinel before the text's end; neither is sequence
        // content
        let sequence_len = if i == seq_starts.len() - 1 {
            text_len - 1
        } else {
            seq_starts[i + 1] - 1
        } - sequence_start;
        let relative_suffix_start = suffix - sequence_start;
        let context_start = relative_suffix_start.saturating_sub(before);
        let context_end = min(
            after.map_or(sequence_len, |len| relative_suffix_start + len),
            sequence_len,
        );
        Extraction {
            location: Location {
                rank,
                suffix,
                sequence_name: &self.header.sequence_names[i],
                sequence_start,
                position: relative_suffix_start,
            },
            sequence_range: context_start..context_end,
            suffix_offset: relative_suffix_start - context_start,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{Extraction, Hits, Location};
    use crate::{OpenOptions, SourceKind, SuffixArray};
    use pretty_assertions::assert_eq;

    type Result<T, E = Box<dyn std::error::Error>> = std::result::Result<T, E>;

    fn open(file: &str, text: SourceKind, suffixes: SourceKind) -> Result<SuffixArray> {
        Ok(SuffixArray::open_with(
            file,
            &OpenOptions::default()
                .with_text(text)
                .with_suffixes(suffixes),
        )?)
    }

    /// An extraction from a one-sequence file, whose sequence starts at 0.
    fn extraction(
        suffix: usize,
        rank: usize,
        sequence_range: std::ops::Range<usize>,
        suffix_offset: usize,
    ) -> Extraction<'static> {
        Extraction {
            location: Location {
                rank,
                suffix,
                sequence_name: "1",
                sequence_start: 0,
                position: suffix,
            },
            sequence_range,
            suffix_offset,
        }
    }

    /// The bytes of an extraction's window.
    fn window(sa: &SuffixArray, ex: &Extraction) -> Result<Vec<u8>> {
        let start = ex.location.sequence_start;
        Ok(sa
            .text(start + ex.sequence_range.start..start + ex.sequence_range.end)?
            .into_owned())
    }

    #[test]
    fn test_count() -> Result<()> {
        let sa = open(
            "../data/inputs/1.sufr",
            SourceKind::Memory,
            SourceKind::Disk,
        )?;
        let counts: Vec<_> = sa
            .search_all(["AC", "AG", "GT"])?
            .iter()
            .map(Hits::count)
            .collect();
        assert_eq!(counts, [2, 0, 2]);
        Ok(())
    }

    #[test]
    fn test_search() -> Result<()> {
        // the text is ACGTNNACGT$
        let sa = open(
            "../data/inputs/1.sufr",
            SourceKind::Memory,
            SourceKind::Disk,
        )?;
        let hits = sa.search(b"ACG")?;
        assert_eq!(hits.ranks(), 1..3);
        assert_eq!(hits.suffixes()?, [6, 0]);

        let hits = sa.search(b"GGC")?;
        assert_eq!(hits.ranks(), 0..0);
        assert!(hits.is_empty());
        assert_eq!(hits.suffixes()?, []);

        // a query that matches a suffix through the sentinel and
        // has bytes left finds nothing
        assert!(sa.search(b"T$A")?.is_empty());
        assert!(sa.search(b"ACGTNNACGT$A")?.is_empty());
        assert_eq!(sa.search(b"ACGTNNACGT$")?.suffixes()?, [0]);
        Ok(())
    }

    #[test]
    fn test_extract_text_on_disk() -> Result<()> {
        let sa = open("../data/inputs/1.sufr", SourceKind::Disk, SourceKind::Disk)?;
        let extractions = sa.search(b"ACG")?.extract(1, Some(3))?;
        assert_eq!(
            extractions,
            [extraction(6, 1, 5..9, 1), extraction(0, 2, 0..3, 0)]
        );
        assert_eq!(window(&sa, &extractions[0])?, b"NACG");
        assert_eq!(window(&sa, &extractions[1])?, b"ACG");
        assert_eq!(sa.search(b"GTC")?.extract(1, Some(3))?, []);
        Ok(())
    }

    #[test]
    fn test_extract() -> Result<()> {
        let sa = open(
            "../data/expected/1.sufr",
            SourceKind::Memory,
            SourceKind::Disk,
        )?;
        let extractions = sa
            .search_all(["AC", "GT", "XX"])?
            .iter()
            .map(|hits| hits.extract(1, Some(3)))
            .collect::<Result<Vec<_>, _>>()?;
        assert_eq!(
            extractions,
            [
                vec![extraction(6, 1, 5..9, 1), extraction(0, 2, 0..3, 0)],
                vec![extraction(8, 5, 7..10, 1), extraction(2, 6, 1..5, 1)],
                vec![],
            ]
        );
        assert_eq!(window(&sa, &extractions[1][0])?, b"CGT");
        assert_eq!(window(&sa, &extractions[1][1])?, b"CGTN");
        Ok(())
    }

    #[test]
    fn test_extract_without_after() -> Result<()> {
        let sa = open(
            "../data/inputs/1.sufr",
            SourceKind::Memory,
            SourceKind::Memory,
        )?;
        let extractions = sa.search(b"CGT")?.extract(1, None)?;
        assert_eq!(
            extractions,
            [extraction(7, 3, 6..10, 1), extraction(1, 4, 0..10, 1)]
        );
        assert_eq!(window(&sa, &extractions[0])?, b"ACGT");
        assert_eq!(window(&sa, &extractions[1])?, b"ACGTNNACGT");
        Ok(())
    }

    #[test]
    fn test_locate() -> Result<()> {
        //  0  14: #
        //  1   0: AABABABABBABAB#
        //  2  12: AB#
        //  3  10: ABAB#
        //  4   1: ABABABABBABAB#
        //  5   3: ABABABBABAB#
        //  6   5: ABABBABAB#
        //  7   7: ABBABAB#
        //  8  13: B#
        //  9  11: BAB#
        // 10   9: BABAB#
        // 11   2: BABABABBABAB#
        // 12   4: BABABBABAB#
        // 13   6: BABBABAB#
        // 14   8: BBABAB#

        // (query, [(rank, suffix)] sorted by position)
        let expected: [(&str, &[(usize, usize)]); 5] = [
            (
                "A",
                &[(1, 0), (4, 1), (5, 3), (6, 5), (7, 7), (3, 10), (2, 12)],
            ),
            (
                "B",
                &[
                    (11, 2),
                    (12, 4),
                    (13, 6),
                    (14, 8),
                    (10, 9),
                    (9, 11),
                    (8, 13),
                ],
            ),
            ("ABAB", &[(4, 1), (5, 3), (6, 5), (3, 10)]),
            ("ABABB", &[(6, 5)]),
            ("BBBB", &[]),
        ];
        for suffixes in [SourceKind::Disk, SourceKind::Memory] {
            let sa = open("../data/expected/abba.sufr", SourceKind::Memory, suffixes)?;
            for (query, hits) in expected {
                let expected: Vec<_> = hits
                    .iter()
                    .map(|&(rank, suffix)| Location {
                        rank,
                        suffix,
                        sequence_name: "1",
                        sequence_start: 0,
                        position: suffix,
                    })
                    .collect();
                assert_eq!(sa.search(query.as_bytes())?.locate()?, expected, "{query}");
            }
        }
        Ok(())
    }
}
