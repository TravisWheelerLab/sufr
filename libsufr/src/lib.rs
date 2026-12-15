#![warn(missing_docs)]
#![cfg_attr(docsrs, feature(doc_cfg))]

//! # Parallel Construction of Suffix Arrays in Rust
//!
//! Inspired by the merge sort approach described in "Cache-friendly,
//! Parallel, and Samplesort-based Constructor for Suffix Arrays and LCP
//! Arrays." [^patro]
//!
//! [^patro]: <https://doi.org/10.4230/LIPIcs.WABI.2023.16>
//!
//! Use [SuffixArrayBuilder] to create a suffix array and [SuffixArray] to
//! read one. A file holds 32-bit or 64-bit values depending on the length
//! of its text, and [SuffixArray] reads either.
//!
//! A build reads its sequences from a FASTA file
//! ([SuffixArrayBuilder::from_sequence_file]) or takes them from memory
//! ([SuffixArrayBuilder::from_sequences]). It writes the suffix array to a
//! _.sufr_ file ([SuffixArrayBuilder::build_to_file]), or keeps it in
//! memory and returns the [SuffixArray]
//! ([SuffixArrayBuilder::build_in_memory]). Either input works with either
//! output.
//!
//! ## Authors
//! * Ken Youens-Clark <kyclark@gmail.com>
//! * Jack Roddy <jroddy@arizona.edu>
//! * Travis Wheeler <twheeler@arizona.edu>

mod anchors;
mod build;
mod error;
mod format;
mod io;
mod lcp;
mod search;
mod source;
mod typed;

pub use build::SuffixArrayBuilder;
pub use error::{BuildError, InvalidSeedMask, OpenError, QueryError};
pub use format::{Header, SeedMask, SoftMask};
pub use search::{Extraction, Hits, Location};
pub use typed::SourceKind;

#[cfg(feature = "unstable")]
#[cfg_attr(docsrs, doc(cfg(feature = "unstable")))]
pub use io::Int;
#[cfg(feature = "unstable")]
#[cfg_attr(docsrs, doc(cfg(feature = "unstable")))]
pub use source::{DiskSource, MemorySource, Source};
#[cfg(feature = "unstable")]
#[cfg_attr(docsrs, doc(cfg(feature = "unstable")))]
pub use typed::TypedSuffixArray;

/// How [`SuffixArray::open_with`] opens a file. The default reads the text
/// and the suffix array from disk as needed and searches to the length
/// the file was sorted with.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct OpenOptions {
    text: SourceKind,
    suffixes: SourceKind,
    max_query_len: Option<usize>,
}

impl Default for OpenOptions {
    fn default() -> Self {
        OpenOptions {
            text: SourceKind::Disk,
            suffixes: SourceKind::Disk,
            max_query_len: None,
        }
    }
}

impl OpenOptions {
    /// Set where the text is read from (default: `SourceKind::Disk`).
    pub fn with_text(mut self, text: SourceKind) -> Self {
        self.text = text;
        self
    }

    /// Set where the suffix array is read from (default: `SourceKind::Disk`).
    pub fn with_suffixes(mut self, suffixes: SourceKind) -> Self {
        self.suffixes = suffixes;
        self
    }

    /// Set how much of a query a suffix must match to be a hit (default:
    /// `None`): leading bytes, or care positions on a file sorted by a seed
    /// mask. `None` or `Some(0)` uses the length the file was sorted to,
    /// and a longer value is lowered to it.
    pub fn with_max_query_len(mut self, max_query_len: Option<usize>) -> Self {
        self.max_query_len = max_query_len;
        self
    }
}

use rayon::prelude::*;
use std::{borrow::Cow, ops::Range, path::Path};
use typed::Queryable;

/// A suffix array read from a _.sufr_ file, or built in memory by
/// [`SuffixArrayBuilder::build_in_memory`].
#[derive(Debug)]
pub struct SuffixArray {
    inner: Box<dyn Queryable>,
}

impl SuffixArray {
    /// A suffix array that a build kept in memory.
    pub(crate) fn in_memory<W: io::Int>(
        header: Header,
        text: Vec<u8>,
        suffixes: Vec<W>,
        lcps: Option<Vec<W>>,
    ) -> SuffixArray {
        SuffixArray {
            inner: Box::new(typed::TypedSuffixArray::in_memory(
                header, text, suffixes, lcps,
            )),
        }
    }

    /// Open a _.sufr_ file with the default [`OpenOptions`]: the text and
    /// the suffix array stay on disk.
    pub fn open(path: impl AsRef<Path>) -> Result<SuffixArray, OpenError> {
        SuffixArray::open_with(path, &OpenOptions::default())
    }

    /// Open a _.sufr_ file.
    pub fn open_with(
        path: impl AsRef<Path>,
        options: &OpenOptions,
    ) -> Result<SuffixArray, OpenError> {
        Ok(SuffixArray {
            inner: typed::open(path.as_ref(), options)?,
        })
    }

    /// Find the suffixes matching `query`. An error is a failed read of
    /// the file. On a file sorted by a seed mask, a suffix matches when it
    /// agrees with the query at each care position the query reaches.
    pub fn search(&self, query: &[u8]) -> Result<Hits<'_>, QueryError> {
        Ok(Hits::new(self, self.inner.matching_ranks(query)?))
    }

    /// Search each query in turn, stopping at the first failed read.
    pub fn search_all<Q>(
        &self,
        queries: impl IntoIterator<Item = Q>,
    ) -> Result<Vec<Hits<'_>>, QueryError>
    where
        Q: AsRef<[u8]>,
    {
        queries
            .into_iter()
            .map(|q| self.search(q.as_ref()))
            .collect()
    }

    /// Search the queries on the current rayon pool, in the same order.
    pub fn par_search_all<Q>(
        &self,
        queries: impl IntoIterator<Item = Q>,
    ) -> Result<Vec<Hits<'_>>, QueryError>
    where
        Q: AsRef<[u8]> + Sync,
    {
        // rayon parallelises slices, not arbitrary iterators
        let queries: Vec<Q> = queries.into_iter().collect();
        queries
            .par_iter()
            .map(|q| self.search(q.as_ref()))
            .collect()
    }

    /// The file's header.
    pub fn header(&self) -> &Header {
        self.inner.header()
    }

    /// The positions in the text of the suffixes at `ranks`, in rank
    /// order.
    pub fn suffixes(&self, ranks: Range<usize>) -> Result<Vec<usize>, QueryError> {
        self.inner.suffixes(ranks)
    }

    /// The LCP of each suffix at `ranks` with the suffix before it, in
    /// rank order. An error when the file has no LCP array.
    pub fn lcps(&self, ranks: Range<usize>) -> Result<Vec<usize>, QueryError> {
        self.inner.lcps(ranks)
    }

    /// The text in `range`, clipped to the end of the text. Borrowed when
    /// the text is in memory.
    pub fn text(&self, range: Range<usize>) -> Result<Cow<'_, [u8]>, QueryError> {
        let end = range.end.min(self.header().text_len);
        self.inner.text(range.start..end)
    }

    /// The suffixes at `ranks` within their sequences.
    pub(crate) fn locate(
        &self,
        ranks: Range<usize>,
    ) -> Result<Vec<Location<'_>>, QueryError> {
        self.inner.locate(ranks)
    }

    /// The suffixes at `ranks` with a window of their sequences, as
    /// [`Hits::extract`] takes it.
    pub(crate) fn extract(
        &self,
        ranks: Range<usize>,
        before: usize,
        after: Option<usize>,
    ) -> Result<Vec<Extraction<'_>>, QueryError> {
        self.inner.extract(ranks, before, after)
    }
}

#[cfg(feature = "unstable")]
#[cfg_attr(docsrs, doc(cfg(feature = "unstable")))]
impl<W, T, S> From<TypedSuffixArray<W, T, S>> for SuffixArray
where
    W: Int,
    T: Source<u8> + 'static,
    S: Source<W> + 'static,
{
    fn from(typed: TypedSuffixArray<W, T, S>) -> Self {
        SuffixArray {
            inner: Box::new(typed),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{
        format::OUTFILE_VERSION,
        source::{DiskSource, MemorySource},
        typed::TypedSuffixArray,
        Hits, SoftMask, SuffixArray, SuffixArrayBuilder,
    };
    use std::path::Path;
    use tempfile::NamedTempFile;

    type Result<T, E = Box<dyn std::error::Error>> = std::result::Result<T, E>;

    #[test]
    fn test_write_read_suffix_file_32() -> Result<()> {
        let seq_file = Path::new("../data/inputs/2.fa");
        let outfile = NamedTempFile::new()?;
        let outpath = outfile.path().to_string_lossy().to_string();

        SuffixArrayBuilder::from_sequence_file(seq_file, b'N')?
            .with_starts(b"ACGT")
            .with_write_lcp(true)
            .build_to_file(&outpath)?;
        assert!(outfile.path().exists());

        let index = TypedSuffixArray::<u32, MemorySource<u8>, DiskSource<u32>>::open(
            &outpath, None, false,
        )?;
        assert_eq!(index.header.version, OUTFILE_VERSION);
        assert_eq!(index.header.starts.as_deref(), Some(b"ACGT".as_slice()));
        assert_eq!(index.header.text_len, 18);
        assert_eq!(index.header.sequence_starts, [0, 9]);
        assert_eq!(index.header.sequence_names, ["ABC", "DEF"]);
        assert_eq!(&*index.text(0..18)?, b"ACGTACGTNACGTACGT$");

        let file_sa = index.suffixes(0..index.header.num_suffixes)?;
        let sorted_sa = [17, 13, 9, 0, 4, 14, 10, 1, 5, 15, 11, 2, 6, 16, 12, 3, 7];
        assert_eq!(file_sa, sorted_sa);

        let file_lcp = index.lcps(0..index.header.num_suffixes)?;
        let lcp = [0, 0, 4, 8, 4, 0, 3, 7, 3, 0, 2, 6, 2, 0, 1, 5, 1];
        assert_eq!(file_lcp, lcp);
        Ok(())
    }

    #[test]
    fn test_write_read_suffix_file_64() -> Result<()> {
        let seq_file = Path::new("../data/inputs/1.fa");
        let outfile = NamedTempFile::new()?;
        let outpath = outfile.path().to_string_lossy().to_string();

        SuffixArrayBuilder::from_sequence_file(seq_file, b'N')?
            .with_force_64bit(true)
            .with_write_lcp(true)
            .build_to_file(&outpath)?;
        assert!(outfile.path().exists());

        let index = SuffixArray::open(&outpath)?;
        let header = index.header();
        assert_eq!(header.version, OUTFILE_VERSION);
        assert_eq!(header.int_size, 8);
        assert_eq!(header.starts, None);
        assert_eq!(header.text_len, 11);
        assert_eq!(header.sequence_starts, [0]);
        assert_eq!(header.sequence_names, ["1"]);
        assert_eq!(&*index.text(0..11)?, b"ACGTNNACGT$");
        assert_eq!(header.num_suffixes, 11);

        let file_sa = index.suffixes(0..header.num_suffixes)?;
        assert_eq!(file_sa, [10, 6, 0, 7, 1, 8, 2, 5, 4, 9, 3]);
        let file_lcp = index.lcps(0..header.num_suffixes)?;
        assert_eq!(file_lcp, [0, 0, 4, 0, 3, 0, 2, 0, 1, 0, 1]);

        // a u32 reader refuses the file rather than misreading it
        let narrow = TypedSuffixArray::<u32, MemorySource<u8>, DiskSource<u32>>::open(
            &outpath, None, false,
        );
        assert!(narrow.is_err());
        Ok(())
    }

    #[test]
    fn test_subsample_suffix_array() -> Result<()> {
        let seq_file = Path::new("../data/inputs/smol.fa");
        let outfile = NamedTempFile::new()?;
        let outpath = outfile.path().to_string_lossy().to_string();

        SuffixArrayBuilder::from_sequence_file(seq_file, b'N')?
            .with_starts(b"ACGT")
            .with_write_lcp(true)
            .build_to_file(&outpath)?;
        assert!(outfile.path().exists());

        let index = TypedSuffixArray::<u32, MemorySource<u8>, DiskSource<u32>>::open(
            &outpath, None, false,
        )?;
        assert_eq!(index.header.num_suffixes, 364);
        let full_sa = index.suffixes(0..index.header.num_suffixes)?;
        let full_lcp = index.lcps(0..index.header.num_suffixes)?;
        assert_eq!(full_sa.len(), 364);
        assert_eq!(full_lcp.len(), 364);

        let max_query_len = 1;
        let (sub_sa, sub_rank) = index.subsample(max_query_len)?.pair();
        assert_eq!(sub_sa.len(), 5);
        assert_eq!(sub_rank.len(), 5);
        // $, A, C, G, T
        assert_eq!(sub_sa, vec![365, 364, 92, 224, 363]);
        assert_eq!(sub_rank, vec![0, 1, 94, 191, 284]);

        let max_query_len = 2;
        let (sub_sa, sub_rank) = index.subsample(max_query_len)?.pair();
        assert_eq!(sub_sa.len(), 20);
        assert_eq!(sub_rank.len(), 20);
        // $, A$, AA, AC, AG, AN, AT, CA, CC, CG, CT, GA, GC, GG, GN, GT, TA, TC, TG, TT
        assert_eq!(
            sub_sa,
            vec![
                365, 364, 358, 91, 341, 255, 362, 92, 339, 233, 296, 224, 88, 129, 110,
                96, 363, 217, 223, 356
            ]
        );
        assert_eq!(
            sub_rank,
            vec![
                0, 1, 2, 38, 49, 70, 71, 94, 112, 143, 170, 191, 216, 252, 269, 270,
                284, 298, 315, 343
            ]
        );

        let max_query_len = 3;
        let (sub_sa, sub_rank) = index.subsample(max_query_len)?.pair();
        assert_eq!(sub_sa.len(), 71);
        assert_eq!(sub_rank.len(), 71);

        let max_query_len = 5;
        let (sub_sa, sub_rank) = index.subsample(max_query_len)?.pair();
        assert_eq!(sub_sa.len(), 293);
        assert_eq!(sub_rank.len(), 293);

        let max_query_len = 3;
        let (sub_sa, sub_rank) = index.subsample(max_query_len)?.pair();
        assert_eq!(sub_sa.len(), 71);
        assert_eq!(sub_rank.len(), 71);

        Ok(())
    }

    #[test]
    fn test_spaced_seeds_1() -> Result<()> {
        let seq_file = Path::new("../data/inputs/mostlya1.fa");
        let outfile = NamedTempFile::new()?;
        let outpath = outfile.path().to_string_lossy().to_string();

        // 7 $
        // 6 A$
        // 5 AA$
        // 4 AAA$
        // 2 ACAAA$
        // 0 AAACAAA$
        // 1 AACAAA$
        // 3 CAAA$

        SuffixArrayBuilder::from_sequence_file(seq_file, b'N')?
            .with_starts(b"ACGT")
            .with_seed_mask("101".parse().unwrap())
            .with_write_lcp(true)
            .build_to_file(&outpath)?;
        assert!(outfile.path().exists());

        let index = TypedSuffixArray::<u32, MemorySource<u8>, DiskSource<u32>>::open(
            &outpath, None, false,
        )?;
        assert_eq!(index.header.num_suffixes, 8);
        let suffix_array = index.suffixes(0..index.header.num_suffixes)?;
        assert_eq!(suffix_array.len(), 8);
        assert_eq!(suffix_array, vec![7, 6, 5, 4, 2, 0, 1, 3]);

        Ok(())
    }

    #[test]
    fn test_spaced_seeds_2() -> Result<()> {
        let seq_file = Path::new("../data/inputs/mostlya2.fa");
        let outfile = NamedTempFile::new()?;
        let outpath = outfile.path().to_string_lossy().to_string();

        //  0 16 $
        //  1 13 AAC$
        //  2  5 AACAAACAAAC$
        //  3  1 AACAAACAAACAAAC$
        //  4  9 AACAAAC$
        //  5 12 AAAC$
        //  6  8 AAACAAAC$
        //  7  4 AAACAAACAAAC$
        //  8  0 AAACAAACAAACAAAC$
        //  9 14 AC$
        // 10 10 ACAAAC$
        // 11  6 ACAAACAAAC$
        // 12  2 ACAAACAAACAAAC$
        // 13 15 C$
        // 14 11 CAAAC$
        // 15  7 CAAACAAAC$
        // 16  3 CAAACAAACAAAC$

        SuffixArrayBuilder::from_sequence_file(seq_file, b'N')?
            .with_starts(b"ACGT")
            .with_seed_mask("11011".parse().unwrap())
            .with_write_lcp(true)
            .build_to_file(&outpath)?;
        assert!(outfile.path().exists());

        let index = TypedSuffixArray::<u32, MemorySource<u8>, DiskSource<u32>>::open(
            &outpath, None, false,
        )?;
        assert_eq!(index.header.num_suffixes, 17);
        let suffix_array = index.suffixes(0..17)?;
        assert_eq!(suffix_array.len(), 17);
        assert_eq!(
            suffix_array,
            vec![16, 13, 9, 5, 1, 12, 8, 4, 0, 14, 10, 6, 2, 15, 11, 7, 3],
        );

        Ok(())
    }

    #[test]
    fn test_spaced_seeds_3() -> Result<()> {
        let seq_file = Path::new("../data/inputs/spaced_input.fa");
        let outfile = NamedTempFile::new()?;
        let outpath = outfile.path().to_string_lossy().to_string();

        SuffixArrayBuilder::from_sequence_file(seq_file, b'N')?
            .with_starts(b"ACGT")
            .with_seed_mask("11000111".parse().unwrap())
            .with_write_lcp(true)
            .build_to_file(&outpath)?;
        assert!(outfile.path().exists());

        let index = TypedSuffixArray::<u32, MemorySource<u8>, DiskSource<u32>>::open(
            &outpath, None, false,
        )?;
        assert_eq!(index.header.num_suffixes, 43);
        let suffix_array = index.suffixes(0..index.header.num_suffixes)?;
        assert_eq!(suffix_array.len(), 43);
        assert_eq!(
            suffix_array,
            vec![
                42, 18, 12, 0, 32, 29, 13, 23, 21, 6, 40, 1, 33, 19, 30, 10, 28, 9, 17,
                14, 4, 26, 39, 22, 25, 38, 24, 35, 7, 36, 15, 41, 5, 20, 31, 11, 27, 8,
                16, 3, 37, 34, 2
            ],
        );

        Ok(())
    }

    #[test]
    fn test_suffix_array_search() -> Result<()> {
        let suffix_array = SuffixArray::open("../data/inputs/1.sufr")?;
        let counts: Vec<_> = suffix_array
            .search_all(["AC", "GG", "CG"])?
            .iter()
            .map(Hits::count)
            .collect();
        assert_eq!(counts, [2, 0, 2]);
        let counts: Vec<_> = suffix_array
            .par_search_all(["AC", "GG", "CG"])?
            .iter()
            .map(Hits::count)
            .collect();
        assert_eq!(counts, [2, 0, 2]);
        assert_eq!(suffix_array.search(b"CG")?.ranks(), 3..5);
        Ok(())
    }

    #[test]
    fn test_search_typed_suffix_array() -> Result<()> {
        let typed = TypedSuffixArray::<u32, MemorySource<u8>, DiskSource<u32>>::open(
            "../data/inputs/1.sufr",
            None,
            false,
        )?;
        let suffix_array = SuffixArray::from(typed);
        assert_eq!(suffix_array.search(b"CG")?.ranks(), 3..5);
        Ok(())
    }

    // what: a compile-time check that SuffixArray is Send + Sync
    // why: Queryable declares both, and every TypedSuffixArray
    //      must satisfy them for the box. par_search_all shares &self
    //      across the rayon pool, and a caller with their own
    //      threads is promised thread::scope with search or
    //      thread::spawn with the array moved in. A new field
    //      holding a Cell, RefCell or Rc would silently remove
    //      the trait, and the first error would come out of
    //      rayon's bounds on par_iter, or out of a downstream
    //      crate's build. This line fails instead, naming the
    //      field that lost it
    #[test]
    fn suffix_array_is_send_and_sync() {
        fn assert_send_sync<T: Send + Sync>() {}
        assert_send_sync::<SuffixArray>();
    }

    #[test]
    fn test_suffix_array_list() -> Result<()> {
        let suffix_array = SuffixArray::open("../data/inputs/1.sufr")?;
        assert_eq!(suffix_array.suffixes(0..9)?, [10, 6, 0, 7, 1, 8, 2, 9, 3]);
        assert_eq!(suffix_array.lcps(0..9)?, [0, 0, 4, 0, 3, 0, 2, 0, 1]);
        assert_eq!(suffix_array.suffixes(4..5)?, [1]);
        assert!(suffix_array.suffixes(9..10).is_err());
        assert!(suffix_array.lcps(9..10).is_err());
        Ok(())
    }

    #[test]
    fn test_suffix_array_header() -> Result<()> {
        let suffix_array = SuffixArray::open("../data/inputs/1.sufr")?;
        let header = suffix_array.header();
        assert_eq!(header.version, OUTFILE_VERSION);
        assert_eq!(header.starts.as_deref(), Some(b"ACGT".as_slice()));
        assert_eq!(header.soft_mask, SoftMask::Fold);
        assert_eq!(header.text_len, 11);
        assert_eq!(header.num_suffixes, 9);
        assert_eq!(header.sequence_starts, vec![0]);
        assert_eq!(header.sequence_names, vec!["1".to_string()]);
        assert_eq!(header.seed_mask(), None);
        assert!(header.has_lcp());
        Ok(())
    }

    #[test]
    fn test_suffix_array_text() -> Result<()> {
        let suffix_array = SuffixArray::open("../data/inputs/1.sufr")?;
        assert_eq!(&*suffix_array.text(0..11)?, b"ACGTNNACGT$");
        assert_eq!(&*suffix_array.text(6..9)?, b"ACG");
        assert_eq!(&*suffix_array.text(8..20)?, b"GT$");
        assert!(suffix_array.text(12..13).is_err());
        Ok(())
    }
}
