//! A _.sufr_ file opened for queries

use crate::{
    error::{OpenError, QueryError},
    format::Header,
    io::{as_bytes, as_bytes_mut, Int},
    search::{Extraction, Location},
    source::{DiskSource, MemorySource, Source},
    OpenOptions,
};
use home::home_dir;
use log::info;
use rayon::prelude::*;
use std::{
    borrow::Cow,
    cmp::min,
    fmt::Debug,
    fs::{self, File},
    io::{self, Read, Write},
    mem,
    ops::Range,
    path::{Path, PathBuf},
    time::Instant,
};

/// Where [`crate::SuffixArray::open_with`] puts the text or the suffix array.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SourceKind {
    /// Read into memory when the file is opened.
    Memory,

    /// Read from the file as each query needs it.
    Disk,
}

/// A _.sufr_ file opened for queries, with its text in `T` and its
/// suffix array in `S`.
#[derive(Debug)]
pub struct TypedSuffixArray<W: Int, T: Source<u8>, S: Source<W>> {
    /// The _.sufr_ file, or an empty path for an array built in memory.
    path: PathBuf,

    /// The file's header.
    pub(crate) header: Header,

    text: T,

    suffixes: S,

    /// The LCP array, if there is one.
    pub(crate) lcps: Option<Lcps<W>>,

    /// The suffixes a search runs over instead of the whole array, when
    /// `max_query_len` is shorter than the sort.
    subsample: Option<Subsample<W>>,

    /// The number of query characters a search compares, or 0 for all.
    pub(crate) max_query_len: usize,
}

/// The LCP array of a [`TypedSuffixArray`].
//
// an enum, not a third Source parameter: no search reads the LCP
// array, so there is no inner loop to compile for each kind
#[derive(Debug)]
pub(crate) enum Lcps<W> {
    /// In the file. No mode of opening a file loads its LCP array.
    Disk(DiskSource<W>),

    /// In memory, for an array that was built there.
    Memory(MemorySource<W>),
}

impl<W: Int> Lcps<W> {
    /// The values in `range`, borrowed when they are in memory.
    fn range(&self, range: Range<usize>) -> io::Result<Cow<'_, [W]>> {
        match self {
            Lcps::Disk(lcps) => lcps.range(range),
            Lcps::Memory(lcps) => lcps.range(range),
        }
    }
}

/// The first suffix of each group sharing a `max_query_len` prefix,
/// with its rank in the whole suffix array.
#[derive(Debug, PartialEq)]
pub(crate) struct Subsample<W> {
    suffixes: Vec<W>,
    ranks: Vec<W>,
}

impl<W: Int> Subsample<W> {
    #[cfg(test)]
    pub(crate) fn pair(self) -> (Vec<W>, Vec<W>) {
        (self.suffixes, self.ranks)
    }
}

impl<W: Int> TypedSuffixArray<W, MemorySource<u8>, MemorySource<W>> {
    /// A suffix array that a build kept in memory, with no file behind
    /// it. A search compares whole queries.
    pub(crate) fn in_memory(
        header: Header,
        text: Vec<u8>,
        suffixes: Vec<W>,
        lcps: Option<Vec<W>>,
    ) -> Self {
        TypedSuffixArray {
            path: PathBuf::new(),
            header,
            text: MemorySource(text),
            suffixes: MemorySource(suffixes),
            lcps: lcps.map(|lcps| Lcps::Memory(MemorySource(lcps))),
            subsample: None,
            max_query_len: 0,
        }
    }
}

impl<W: Int, T: Source<u8>, S: Source<W>> TypedSuffixArray<W, T, S> {
    /// Open a _.sufr_ file whose arrays hold `W` values, with its text in
    /// `T` and its suffix array in `S`. `max_query_len` limits how much of a
    /// query is compared, as [`crate::OpenOptions::with_max_query_len`]
    /// counts it. With `subsample`, the first suffix of each group sharing
    /// that much is held in memory and searched instead of the whole array.
    pub fn open(
        path: impl AsRef<Path>,
        max_query_len: Option<usize>,
        subsample: bool,
    ) -> Result<Self, OpenError> {
        let path = path.as_ref();
        let header = Header::read(path)?;
        if header.int_size != mem::size_of::<W>() {
            return Err(OpenError::Invalid {
                path: path.to_path_buf(),
                reason: format!(
                    "holds {}-byte integers, not {}",
                    header.int_size,
                    mem::size_of::<W>()
                ),
            });
        }
        let open_error = |e| OpenError::io(path, e);
        let text = T::open(path, header.text_pos as u64, header.text_len)
            .map_err(open_error)?;
        let suffixes =
            S::open(path, header.suffix_array_pos as u64, header.num_suffixes)
                .map_err(open_error)?;
        let lcps = match header.lcp_pos {
            Some(lcp_pos) => Some(Lcps::Disk(
                DiskSource::open(path, lcp_pos as u64, header.num_suffixes)
                    .map_err(open_error)?,
            )),
            None => None,
        };

        let mut index = TypedSuffixArray {
            path: path.to_path_buf(),
            header,
            text,
            suffixes,
            lcps,
            subsample: None,
            max_query_len: max_query_len.unwrap_or(0),
        };
        if subsample {
            let len = subsample_len(&index.header, max_query_len);
            info!("Loading suffix_array_mem using max_query_len {len}");
            index.subsample = Some(index.subsample_with_cache(len)?);
        }
        Ok(index)
    }

    /// The text byte at `pos`.
    pub(crate) fn text_byte(&self, pos: usize) -> io::Result<Option<u8>> {
        self.text.get(pos)
    }

    /// The text bytes in `range`, borrowed when the text is in memory.
    pub(crate) fn text_slice(&self, range: Range<usize>) -> io::Result<Cow<'_, [u8]>> {
        self.text.range(range)
    }

    /// The number of suffixes a search runs over.
    pub(crate) fn num_searched(&self) -> usize {
        match &self.subsample {
            Some(subsample) => subsample.suffixes.len(),
            None => self.suffixes.len(),
        }
    }

    /// The suffix at position `pos` of the suffixes a search runs over.
    pub(crate) fn searched_suffix(&self, pos: usize) -> io::Result<Option<W>> {
        match &self.subsample {
            Some(subsample) => Ok(subsample.suffixes.get(pos).copied()),
            None => self.suffixes.get(pos),
        }
    }

    /// The ranks in the whole suffix array of the searched positions
    /// `first..=last`.
    pub(crate) fn searched_ranks(&self, first: usize, last: usize) -> Range<usize> {
        let Some(subsample) = &self.subsample else {
            return first..last + 1;
        };

        // the hit ends where the group after the last matched
        // one begins
        let end = match subsample.ranks.get(last + 1) {
            Some(next) => next.to_usize(),
            None => self.header.num_suffixes,
        };
        subsample.ranks[first].to_usize()..end
    }

    /// The positions in the text of the suffixes at `ranks`.
    pub(crate) fn suffixes(
        &self,
        ranks: Range<usize>,
    ) -> Result<Vec<usize>, QueryError> {
        check_range(&ranks, self.header.num_suffixes)?;
        let suffixes = self
            .suffixes
            .range(ranks)
            .map_err(|e| self.query_error(e))?;
        Ok(suffixes.iter().map(|&v| v.to_usize()).collect())
    }

    /// The LCP of each suffix at `ranks` with the suffix before it. An
    /// error when the file has no LCP array.
    pub(crate) fn lcps(&self, ranks: Range<usize>) -> Result<Vec<usize>, QueryError> {
        let Some(lcps) = &self.lcps else {
            return Err(QueryError::NoLcp);
        };
        check_range(&ranks, self.header.num_suffixes)?;
        let lcps = lcps.range(ranks).map_err(|e| self.query_error(e))?;
        Ok(lcps.iter().map(|&v| v.to_usize()).collect())
    }

    /// The text bytes in `range`, borrowed when the text is in memory.
    pub(crate) fn text(
        &self,
        range: Range<usize>,
    ) -> Result<Cow<'_, [u8]>, QueryError> {
        check_range(&range, self.header.text_len)?;
        self.text.range(range).map_err(|e| self.query_error(e))
    }

    /// `source` as an error reading the file.
    pub(crate) fn query_error(&self, source: io::Error) -> QueryError {
        QueryError::Io {
            path: self.path.clone(),
            source,
        }
    }

    /// Read the subsample for `max_query_len` from its cache file in
    /// `~/.sufr`, or compute it and write the cache file.
    fn subsample_with_cache(
        &self,
        max_query_len: usize,
    ) -> Result<Subsample<W>, OpenError> {
        let cache_dir = cache_dir()?;
        let basename = self
            .path
            .file_name()
            .unwrap()
            .to_string_lossy()
            .into_owned();
        let cache_path = cache_dir.join(format!("locate-{max_query_len}-{basename}"));
        let cache_error = |e| OpenError::io(&cache_path, e);

        if let Ok(cache_meta) = fs::metadata(&cache_path) {
            let source_meta =
                fs::metadata(&self.path).map_err(|e| OpenError::io(&self.path, e))?;
            if let (Ok(source_modified), Ok(cache_modified)) =
                (source_meta.modified(), cache_meta.modified())
            {
                if source_modified > cache_modified {
                    info!("Removing stale cache {}", cache_path.display());
                    fs::remove_file(&cache_path).map_err(cache_error)?;
                }
            }
        }

        if cache_path.is_file() {
            return self.read_cache(&cache_path).map_err(cache_error);
        }

        let now = Instant::now();
        let subsample = self
            .subsample(max_query_len)
            .map_err(|e| OpenError::io(&self.path, e))?;
        info!(
            "Loaded compressed SA ({}/{}) in {:?}",
            subsample.suffixes.len(),
            self.header.num_suffixes,
            now.elapsed()
        );
        if !subsample.suffixes.is_empty() {
            write_cache(&cache_path, &subsample).map_err(cache_error)?;
        }
        Ok(subsample)
    }

    fn read_cache(&self, cache_path: &Path) -> io::Result<Subsample<W>> {
        let now = Instant::now();
        let mut file = File::open(cache_path)?;

        // the cache file holds the subsample length (8
        // bytes, little-endian), the suffixes, then the ranks
        let mut buffer = [0; 8];
        file.read_exact(&mut buffer)?;
        let len = u64::from_le_bytes(buffer) as usize;

        let mut suffixes = vec![W::from_usize(0); len];
        file.read_exact(as_bytes_mut(&mut suffixes))?;
        let mut ranks = vec![W::from_usize(0); len];
        file.read_exact(as_bytes_mut(&mut ranks))?;

        info!(
            "Read compressed SA ({}/{}) from cache file {} in {:?}",
            suffixes.len(),
            self.header.num_suffixes,
            cache_path.display(),
            now.elapsed()
        );
        Ok(Subsample { suffixes, ranks })
    }

    /// The first suffix of each group sharing a `max_query_len` prefix,
    /// with its rank, found from the LCP array when the file has one and
    /// otherwise from the text.
    pub(crate) fn subsample(&self, max_query_len: usize) -> io::Result<Subsample<W>> {
        let Some(lcps) = &self.lcps else {
            return self.subsample_by_text(max_query_len);
        };

        let max_query_len = W::from_usize(max_query_len);
        let num_suffixes = self.header.num_suffixes;
        let mut suffixes: Vec<W> = Vec::with_capacity(num_suffixes);
        let mut ranks: Vec<W> = Vec::with_capacity(num_suffixes);
        for start in (0..num_suffixes).step_by(BLOCK_LEN) {
            let block = start..min(start + BLOCK_LEN, num_suffixes);
            let block_lcps = lcps.range(block.clone())?;
            let block_suffixes = self.suffixes.range(block.clone())?;
            for (i, (&lcp, &suffix)) in
                block_lcps.iter().zip(block_suffixes.iter()).enumerate()
            {
                if lcp < max_query_len {
                    suffixes.push(suffix);
                    ranks.push(W::from_usize(start + i));
                }
            }
        }

        Ok(Subsample { suffixes, ranks })
    }

    /// The subsample, keeping a suffix when the text of its first
    /// `max_query_len` bytes, or care positions under a seed mask,
    /// differs from its predecessor's.
    fn subsample_by_text(&self, max_query_len: usize) -> io::Result<Subsample<W>> {
        let now = Instant::now();
        let text_len = self.header.text_len;
        let text = self.text.range(0..text_len)?;
        let text: &[u8] = &text;

        let subsample = match self.header.seed_mask() {
            Some(seed_mask) => {
                let positions =
                    &seed_mask.positions()[..min(max_query_len, seed_mask.weight())];
                self.keep_differing(|a, b| {
                    !positions.iter().all(|&offset| {
                        matches!(
                            (text.get(a + offset), text.get(b + offset)),
                            (Some(x), Some(y)) if x == y
                        )
                    })
                })?
            }
            // compared as slices, which lowers to memcmp
            None => self.keep_differing(|a, b| {
                let end_a = min(a + max_query_len, text_len);
                let end_b = min(b + max_query_len, text_len);
                // a suffix shorter than max_query_len always starts a
                // new group
                end_a - a < max_query_len
                    || end_b - b < max_query_len
                    || text[a..end_a] != text[b..end_b]
            })?,
        };
        info!(
            "Subsampled SA ({}/{}) from text (no LCP array) in {:?}",
            subsample.suffixes.len(),
            self.header.num_suffixes,
            now.elapsed()
        );

        Ok(subsample)
    }

    /// Keep each suffix, with its rank, for which `differs` is true of
    /// the previous suffix and it, and always the first suffix.
    /// The suffix array is read from disk in blocks, so memory is the
    /// subsample plus one block.
    fn keep_differing(
        &self,
        differs: impl Fn(usize, usize) -> bool + Sync,
    ) -> io::Result<Subsample<W>> {
        // compare within a block in parallel, carrying
        // the last suffix of the previous block across
        let num_suffixes = self.header.num_suffixes;
        let mut suffixes: Vec<W> = vec![];
        let mut ranks: Vec<W> = vec![];
        let mut prev: Option<usize> = None;
        for start in (0..num_suffixes).step_by(BLOCK_LEN) {
            let block = self
                .suffixes
                .range(start..min(start + BLOCK_LEN, num_suffixes))?;
            let keep: Vec<bool> = block
                .par_iter()
                .enumerate()
                .map(|(i, &suffix)| {
                    let before = if i > 0 {
                        Some(block[i - 1].to_usize())
                    } else {
                        prev
                    };
                    match before {
                        None => true,
                        Some(a) => differs(a, suffix.to_usize()),
                    }
                })
                .collect();
            for (i, (&suffix, &kept)) in block.iter().zip(&keep).enumerate() {
                if kept {
                    suffixes.push(suffix);
                    ranks.push(W::from_usize(start + i));
                }
            }
            prev = block.last().map(|v| v.to_usize());
        }

        Ok(Subsample { suffixes, ranks })
    }
}

/// What [`crate::SuffixArray`] asks of a [`TypedSuffixArray`] at whichever int
/// size and storage its file was opened with.
pub(crate) trait Queryable: Debug + Send + Sync {
    fn header(&self) -> &Header;

    fn matching_ranks(&self, query: &[u8]) -> Result<Range<usize>, QueryError>;

    fn suffixes(&self, ranks: Range<usize>) -> Result<Vec<usize>, QueryError>;

    fn lcps(&self, ranks: Range<usize>) -> Result<Vec<usize>, QueryError>;

    fn text(&self, range: Range<usize>) -> Result<Cow<'_, [u8]>, QueryError>;

    fn locate(&self, ranks: Range<usize>) -> Result<Vec<Location<'_>>, QueryError>;

    fn extract(
        &self,
        ranks: Range<usize>,
        before: usize,
        after: Option<usize>,
    ) -> Result<Vec<Extraction<'_>>, QueryError>;
}

impl<W: Int, T: Source<u8>, S: Source<W>> Queryable for TypedSuffixArray<W, T, S> {
    fn header(&self) -> &Header {
        &self.header
    }

    fn matching_ranks(&self, query: &[u8]) -> Result<Range<usize>, QueryError> {
        TypedSuffixArray::matching_ranks(self, query)
    }

    fn suffixes(&self, ranks: Range<usize>) -> Result<Vec<usize>, QueryError> {
        TypedSuffixArray::suffixes(self, ranks)
    }

    fn lcps(&self, ranks: Range<usize>) -> Result<Vec<usize>, QueryError> {
        TypedSuffixArray::lcps(self, ranks)
    }

    fn text(&self, range: Range<usize>) -> Result<Cow<'_, [u8]>, QueryError> {
        TypedSuffixArray::text(self, range)
    }

    fn locate(&self, ranks: Range<usize>) -> Result<Vec<Location<'_>>, QueryError> {
        TypedSuffixArray::locate(self, ranks)
    }

    fn extract(
        &self,
        ranks: Range<usize>,
        before: usize,
        after: Option<usize>,
    ) -> Result<Vec<Extraction<'_>>, QueryError> {
        TypedSuffixArray::extract(self, ranks, before, after)
    }
}

/// Open `path` as [`crate::SuffixArray::open_with`] asks, at the int
/// width its header records.
pub(crate) fn open(
    path: &Path,
    options: &OpenOptions,
) -> Result<Box<dyn Queryable>, OpenError> {
    use SourceKind::{Disk as D, Memory as M};
    let cap = options.max_query_len;
    let header = Header::read(path)?;
    let wide = header.int_size == 8;

    // suffixes in memory under a cap shorter than the sort means
    // the subsample in memory and the whole array on disk
    let subsample =
        options.suffixes == M && subsample_len(&header, cap) < header.sorted_len();
    let suffixes = if subsample { D } else { options.suffixes };

    let inner: Box<dyn Queryable> = match (wide, options.text, suffixes) {
        (false, D, D) => Box::new(TypedSuffixArray::<
            u32,
            DiskSource<u8>,
            DiskSource<u32>,
        >::open(path, cap, subsample)?),
        (false, M, D) => Box::new(TypedSuffixArray::<
            u32,
            MemorySource<u8>,
            DiskSource<u32>,
        >::open(path, cap, subsample)?),
        (false, D, M) => Box::new(TypedSuffixArray::<
            u32,
            DiskSource<u8>,
            MemorySource<u32>,
        >::open(path, cap, subsample)?),
        (false, M, M) => Box::new(TypedSuffixArray::<
            u32,
            MemorySource<u8>,
            MemorySource<u32>,
        >::open(path, cap, subsample)?),
        (true, D, D) => Box::new(TypedSuffixArray::<
            u64,
            DiskSource<u8>,
            DiskSource<u64>,
        >::open(path, cap, subsample)?),
        (true, M, D) => Box::new(TypedSuffixArray::<
            u64,
            MemorySource<u8>,
            DiskSource<u64>,
        >::open(path, cap, subsample)?),
        (true, D, M) => Box::new(TypedSuffixArray::<
            u64,
            DiskSource<u8>,
            MemorySource<u64>,
        >::open(path, cap, subsample)?),
        (true, M, M) => Box::new(TypedSuffixArray::<
            u64,
            MemorySource<u8>,
            MemorySource<u64>,
        >::open(path, cap, subsample)?),
    };
    Ok(inner)
}

/// Find or create the `~/.sufr` directory.
fn cache_dir() -> Result<PathBuf, OpenError> {
    let Some(home) = home_dir() else {
        return Err(OpenError::io(
            Path::new("~/.sufr"),
            io::Error::new(io::ErrorKind::NotFound, "no home directory"),
        ));
    };
    let cache_dir = home.join(".sufr");
    // create_dir_all is Ok when the directory exists, so two
    // opens creating it at once do not race
    fs::create_dir_all(&cache_dir).map_err(|e| OpenError::io(&cache_dir, e))?;
    Ok(cache_dir)
}

fn write_cache<W: Int>(cache_path: &Path, subsample: &Subsample<W>) -> io::Result<()> {
    let now = Instant::now();
    let mut file = File::create(cache_path)?;
    file.write_all(&subsample.suffixes.len().to_le_bytes())?;
    file.write_all(as_bytes(&subsample.suffixes))?;
    file.write_all(as_bytes(&subsample.ranks))?;
    info!(
        "Wrote to cache {} in {:?}",
        cache_path.display(),
        now.elapsed()
    );
    Ok(())
}

/// An error unless `range` lies within `0..len`.
fn check_range(range: &Range<usize>, len: usize) -> Result<(), QueryError> {
    if range.start > range.end || range.end > len {
        return Err(QueryError::OutOfRange { len });
    }
    Ok(())
}

/// The number of suffixes read from the file at once while subsampling.
const BLOCK_LEN: usize = 1 << 22;

/// The prefix length a subsample groups by: `max_query_len`, clipped to
/// how the file was sorted.
pub(crate) fn subsample_len(header: &Header, max_query_len: Option<usize>) -> usize {
    let built = header.sorted_len();
    match max_query_len {
        Some(mql) if mql > 0 => min(mql, built),
        _ => built,
    }
}

#[cfg(test)]
mod tests {
    use super::TypedSuffixArray;
    use crate::{
        source::{DiskSource, MemorySource, Source},
        SuffixArrayBuilder,
    };
    use pretty_assertions::assert_eq;
    use std::sync::OnceLock;
    use tempfile::{NamedTempFile, TempDir};

    type Result<T, E = Box<dyn std::error::Error>> = std::result::Result<T, E>;

    type Index = TypedSuffixArray<u32, MemorySource<u8>, DiskSource<u32>>;

    #[test]
    fn test_text_byte() -> Result<()> {
        let file = "../data/inputs/1.sufr";
        let on_disk = TypedSuffixArray::<u32, DiskSource<u8>, DiskSource<u32>>::open(
            file, None, false,
        )?;
        let in_memory = Index::open(file, None, false)?;
        let text_len = on_disk.header.text_len;
        assert_eq!(on_disk.text_byte(text_len - 1)?, Some(b'$'));
        assert_eq!(on_disk.text_byte(text_len)?, None);
        assert_eq!(in_memory.text_byte(text_len - 1)?, Some(b'$'));
        assert_eq!(in_memory.text_byte(text_len)?, None);
        Ok(())
    }

    #[test]
    fn test_text_range() -> Result<()> {
        let file = "../data/inputs/1.sufr";
        let on_disk = TypedSuffixArray::<u32, DiskSource<u8>, DiskSource<u32>>::open(
            file, None, false,
        )?;
        let in_memory = Index::open(file, None, false)?;
        assert_eq!(&*on_disk.text(0..5)?, b"ACGTN");
        assert_eq!(&*in_memory.text(0..5)?, b"ACGTN");
        Ok(())
    }

    // 1.sufr is fully sorted, so no cap, a cap of 0 and a cap of at
    // least its text length (11) all subsample to the whole array
    #[test]
    fn test_subsample_at_the_sort_length_is_the_whole_array() -> Result<()> {
        // TODO: opening with a subsample writes a cache under ~/.sufr;
        //       HOME is a temp dir for this process until sufr-22b9c3
        //       decides where, or whether, that cache lives
        static HOME: OnceLock<TempDir> = OnceLock::new();
        HOME.get_or_init(|| {
            let home = TempDir::new().expect("a temp dir for HOME");
            std::env::set_var("HOME", home.path());
            home
        });
        let file = "../data/inputs/1.sufr";
        for max_query_len in [None, Some(0), Some(11), Some(20)] {
            let index =
                TypedSuffixArray::<u32, MemorySource<u8>, MemorySource<u32>>::open(
                    file,
                    max_query_len,
                    true,
                )?;
            let subsample = index.subsample.as_ref().unwrap();
            assert_eq!(subsample.suffixes, index.suffixes.0);
            assert_eq!(subsample.ranks, (0..9).collect::<Vec<u32>>());
            assert_eq!(index.num_searched(), 9);
        }
        Ok(())
    }

    /// A small deterministic generator (xorshift64*) so the test needs no
    /// random-number crate
    struct Rng(u64);

    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 >> 12;
            self.0 ^= self.0 << 25;
            self.0 ^= self.0 >> 27;
            self.0.wrapping_mul(0x2545F4914F6CDD1D)
        }

        fn below(&mut self, n: usize) -> usize {
            (self.next() % n as u64) as usize
        }
    }

    fn random_text(rng: &mut Rng) -> Vec<u8> {
        let mut text = vec![];
        for rec in 0..3 {
            if rec > 0 {
                text.push(b'%');
            }
            let len = 300 + rng.below(400);
            text.extend((0..len).map(|_| b"ACGT"[rng.below(4)]));
            // A few Ns so some suffixes are skipped in DNA mode
            let at = rng.below(len - 5);
            let start = text.len() - len + at;
            for b in text[start..start + 4].iter_mut() {
                *b = b'N';
            }
        }
        text.push(b'$');
        text
    }

    /// Build with or without an LCP array and return the open file
    fn build(
        text: &[u8],
        seed_mask: Option<&str>,
        write_lcp: bool,
    ) -> Result<(NamedTempFile, Index)> {
        let outfile = NamedTempFile::new()?;
        let outpath = outfile.path().to_string_lossy().to_string();
        let mut builder =
            SuffixArrayBuilder::new(text.to_vec(), vec![(0, "s".to_string())])
                // the text has delimiters and is given as one sequence
                .with_general_alphabet(true)
                .with_starts(b"ACGT")
                .with_write_lcp(write_lcp);
        if let Some(mask) = seed_mask {
            builder = builder.with_seed_mask(mask.parse()?);
        }
        builder.build_to_file(&outpath)?;
        let index = Index::open(&outpath, None, false)?;
        Ok((outfile, index))
    }

    /// Independent definition: keep rank i when the first `mql` key symbols of
    /// SA[i] differ from those of SA[i-1] (a symbol past the text end differs
    /// from everything, including another past-the-end symbol).
    fn expected_subsample(
        text: &[u8],
        sa: &[u32],
        offsets: &[usize],
        mql: usize,
    ) -> (Vec<u32>, Vec<u32>) {
        let key = |pos: usize| -> Vec<Option<u8>> {
            offsets[..mql.min(offsets.len())]
                .iter()
                .map(|&off| text.get(pos + off).copied())
                .collect()
        };
        let mut sub_sa = vec![];
        let mut rank = vec![];
        for i in 0..sa.len() {
            let keep = i == 0 || {
                let a = key(sa[i - 1] as usize);
                let b = key(sa[i] as usize);
                !a.iter().zip(&b).all(|(x, y)| x.is_some() && x == y)
            };
            if keep {
                sub_sa.push(sa[i]);
                rank.push(i as u32);
            }
        }
        (sub_sa, rank)
    }

    #[test]
    fn subsample_without_lcp_matches_definition_and_lcp_version() -> Result<()> {
        let mut rng = Rng(11);
        let text = random_text(&mut rng);

        // Seed-mask index, query-time MQL shorter than the weight
        let mask = "11101101101111";
        let offsets: Vec<usize> = mask
            .bytes()
            .enumerate()
            .filter(|(_, b)| *b == b'1')
            .map(|(i, _)| i)
            .collect();
        for mql in [1, 2, 4, 7, 10] {
            let (_f1, with_lcp) = build(&text, Some(mask), true)?;
            let (_f2, without_lcp) = build(&text, Some(mask), false)?;
            assert!(with_lcp.lcps.is_some());
            assert!(without_lcp.lcps.is_none());
            let sa = without_lcp
                .suffixes
                .range(0..without_lcp.header.num_suffixes)?;
            let expected = expected_subsample(&text, &sa, &offsets, mql);
            let from_text = without_lcp.subsample(mql)?.pair();
            assert_eq!(from_text, expected, "mask, mql={mql}, vs definition");
            let from_lcp = with_lcp.subsample(mql)?.pair();
            assert_eq!(from_text, from_lcp, "mask, mql={mql}, vs LCP array");
        }
        Ok(())
    }
}
