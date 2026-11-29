//! Adding sequences to a _.sufr_ file by merging
//
// the new text is the old text with its sentinel turned into a
// delimiter, then the new sequences and a sentinel. the old suffixes
// keep their order and their LCPs in the new text, except those in a
// tail of the old text (see `changed_tail`, or `append` for a file
// sorted by a seed mask), so the new suffix array is the old one without
// that tail, merged with the sorted suffixes of the tail and of the new
// sequences

use crate::{
    build::{
        allowed_table, count_buckets, cut_partitions, gather_partitions, keep_table,
        normalize, present, rare_bytes, rare_warning, read_sequence_file, record_at,
        sort_partition, turns, KeyScheme, MaskedKeys, Packing, UnmaskedKeys,
        AMINO_ACID_CODES, NUCLEOTIDE_CODES, SENTINEL_CHARACTER, STOP_CODE,
    },
    error::{AppendError, BuildError, OpenError},
    format::Header,
    io::{as_bytes, read_all_at, read_exact_at, write_all_at, Int, Writer},
    lcp::{suffix_lcp, LcpCache},
};
use log::{info, warn};
use rayon::prelude::*;
use std::{
    cell::RefCell,
    cmp::{Ordering, Reverse},
    fs::{self, File},
    io, mem,
    path::{Path, PathBuf},
    time::Instant,
};
use thread_local::ThreadLocal;

/// Configuration and construction of a _.sufr_ file that holds the
/// sequences of an existing _.sufr_ file and then those of a sequence
/// file.
///
/// The result is the file [`SuffixArrayBuilder`] writes for all the
/// sequences in that order, under the soft mask, starts, seed mask and LCP
/// choice of the existing file. The appender sorts the suffixes of the added
/// sequences, with any old suffixes whose rank the added sequences change,
/// and merges them into the existing suffix array.
///
/// [`SuffixArrayBuilder`]: crate::SuffixArrayBuilder
pub struct SuffixArrayAppender {
    /// The existing file and its header.
    index: PathBuf,
    header: Header,

    /// The added sequences joined by the delimiter, ending in the
    /// sentinel, and the start and name of each.
    text: Vec<u8>,
    sequences: Vec<(usize, String)>,

    delimiter: u8,
    general_alphabet: bool,
    num_partitions: usize,
    memory_budget: Option<usize>,
    force_64bit: bool,
}

impl SuffixArrayAppender {
    /// An appender of the sequences in a FASTA or FASTQ file to the
    /// _.sufr_ file at `index`.
    ///
    /// `sequence_delimiter` must be the delimiter `index` was built with,
    /// under the rules of [`SuffixArrayBuilder::from_sequence_file`]. For
    /// a file not sorted by a seed mask, the append fails if a byte of the
    /// text sorts between the sentinel `$` and the delimiter, which no
    /// byte does with the delimiter `%`. For a file sorted by a seed mask,
    /// it fails if the added sequences hold so many new distinct bytes
    /// that a sort key no longer holds the mask.
    ///
    /// [`SuffixArrayBuilder::from_sequence_file`]: crate::SuffixArrayBuilder::from_sequence_file
    pub fn from_sequence_file(
        index: impl AsRef<Path>,
        sequences: impl AsRef<Path>,
        sequence_delimiter: u8,
    ) -> Result<Self, AppendError> {
        let index = index.as_ref();
        let header = Header::read(index)?;
        if sequence_delimiter <= SENTINEL_CHARACTER {
            return Err(unsupported(
                "the delimiter does not sort above the sentinel `$`",
            ));
        }

        let now = Instant::now();
        let data = read_sequence_file(sequences.as_ref(), sequence_delimiter)?;
        if data.start_positions.is_empty() {
            return Err(unsupported("the sequence file holds no sequences"));
        }
        info!(
            "Read input of len {} in {:?}",
            data.seq.len(),
            now.elapsed()
        );
        Ok(Self {
            index: index.to_path_buf(),
            header,
            text: data.seq,
            sequences: data
                .start_positions
                .into_iter()
                .zip(data.sequence_names)
                .collect(),
            delimiter: sequence_delimiter,
            general_alphabet: false,
            num_partitions: 1024,
            memory_budget: None,
            force_64bit: false,
        })
    }

    /// Set whether the added sequences may hold any byte (default:
    /// `false`).
    ///
    /// By default the append fails with [`BuildError::Alphabet`] when an
    /// added sequence holds a character that is not a nucleotide code, an
    /// amino-acid code or `*`, as a build without
    /// [`SuffixArrayBuilder::with_dna`] does. The check is made before
    /// any sorting, and only on the added sequences. A _.sufr_ file does
    /// not record whether it was built as DNA, so the append does not
    /// make the stricter DNA check.
    ///
    /// [`SuffixArrayBuilder::with_dna`]: crate::SuffixArrayBuilder::with_dna
    pub fn with_general_alphabet(mut self, general_alphabet: bool) -> Self {
        self.general_alphabet = general_alphabet;
        self
    }

    /// Set the number of partitions the suffixes are merged in
    /// (default: 1024).
    pub fn with_num_partitions(mut self, num_partitions: usize) -> Self {
        self.num_partitions = num_partitions;
        self
    }

    /// Set the most bytes of suffixes to hold in memory while merging
    /// (default: the length of the text).
    pub fn with_memory_budget(mut self, bytes: usize) -> Self {
        self.memory_budget = Some(bytes);
        self
    }

    /// Set whether to write 64-bit integers for a text that fits 32-bit
    /// ones (default: `false`). A file that holds 64-bit integers stays
    /// 64-bit either way.
    #[cfg(feature = "unstable")]
    #[cfg_attr(docsrs, doc(cfg(feature = "unstable")))]
    pub fn with_force_64bit(mut self, force_64bit: bool) -> Self {
        self.force_64bit = force_64bit;
        self
    }

    /// Merge the suffix arrays and write the result to `path`, which may
    /// be the existing file. The result is written beside `path` and
    /// renamed over it once complete, so an error leaves `path` as it was.
    pub fn append_to_file(self, path: impl AsRef<Path>) -> Result<(), AppendError> {
        let path = path.as_ref();
        let mut name = path.file_name().unwrap_or_default().to_os_string();
        name.push(format!(".{}.tmp", std::process::id()));
        let temp = path.with_file_name(name);
        let result = self.append(&temp).and_then(|()| {
            fs::rename(&temp, path).map_err(|source| {
                AppendError::Build(BuildError::Io {
                    path: path.to_path_buf(),
                    source,
                })
            })
        });
        if result.is_err() {
            let _ = fs::remove_file(&temp);
        }
        result
    }

    /// Lay out the new text and merge the suffix arrays into `out`.
    fn append(mut self, out: &Path) -> Result<(), AppendError> {
        if !self.general_alphabet {
            self.check_alphabet()?;
        }
        let old = &self.header;
        let index_error =
            |source| AppendError::Open(OpenError::io(&self.index, source));
        let index = File::open(&self.index).map_err(index_error)?;

        // ---
        // the new text: the old text, a delimiter over its
        // sentinel, the new sequences and their sentinel

        let now = Instant::now();
        let starts_valid = old.sequence_starts.first().is_none_or(|&s| s == 0)
            && old.sequence_starts.windows(2).all(|w| w[0] < w[1])
            && old.sequence_starts.last().is_none_or(|&s| s < old.text_len);
        if old.text_len == 0 || !starts_valid {
            return Err(self.invalid("the text and its sequence starts disagree"));
        }
        let new_text = mem::take(&mut self.text);
        let mut text = Vec::with_capacity(old.text_len + new_text.len());
        text.resize(old.text_len, 0);
        read_all_at(&index, &mut text, old.text_pos as u64).map_err(index_error)?;
        let mut old_end = old.text_len - 1;
        if text[old_end] != SENTINEL_CHARACTER {
            return Err(self.invalid("the text does not end in the sentinel"));
        }
        if old.sequence_starts.is_empty() {
            // no sequence to delimit
            text.clear();
            old_end = 0;
        } else {
            text[old_end] = self.delimiter;
        }
        let first_new = text.len();
        text.extend_from_slice(&new_text);
        drop(new_text);

        // the soft mask leaves the old text as it is, having
        // rewritten it once, and may rewrite the delimiter
        let counts = normalize(&mut text, old.soft_mask, None).after;
        let occupancy = counts.map(|count| count > 0);
        let text = text.as_slice();
        info!("Read the text of len {} in {:?}", text.len(), now.elapsed());

        // ---
        // the old suffixes from `cut` on are sorted again

        let mut cut = 0;
        if !old.sequence_starts.is_empty() {
            let delimiter = text[old_end];
            if let Some(&second) = old.sequence_starts.get(1) {
                let found = text[second - 1];
                if found != delimiter {
                    return Err(unsupported(format!(
                        "the file's sequences are delimited by `{}`",
                        found.escape_ascii()
                    )));
                }
            }

            if let Some(mask) = &old.seed_mask {
                // under a mask the sort is by the bytes at the care
                // positions, then the later suffix first. an old suffix
                // whose care positions are all before the old sentinel
                // has the bytes there that it had, so these suffixes
                // keep their order and their LCPs
                let last = mask.positions().last().copied().unwrap_or(0);
                cut = old_end.saturating_sub(last);
            } else {
                // two old suffixes that first differ where the shorter
                // ends were ordered by the sentinel against a byte, and
                // are now ordered by the delimiter against it, which is
                // the same order unless the byte sorts from one to the
                // other. the byte being the delimiter is the case of
                // `changed_tail`
                let between = SENTINEL_CHARACTER as usize + 1..delimiter as usize;
                if delimiter <= SENTINEL_CHARACTER || occupancy[between].contains(&true)
                {
                    return Err(unsupported(
                        "a byte of the text sorts between the sentinel `$` and the delimiter",
                    ));
                }
                cut = old_end - changed_tail(&text[..old_end], &old.sequence_starts);
            }
        }
        info!(
            "Sorting the suffixes at the last {} old positions and at {} new ones",
            old_end - cut,
            text.len() - old_end
        );

        let mut header = Header {
            version: old.version,
            soft_mask: old.soft_mask,
            starts: old.starts.clone(),
            text_len: text.len(),
            num_suffixes: 0,
            seed_mask: old.seed_mask.clone(),
            sequence_starts: old.sequence_starts.clone(),
            sequence_names: old.sequence_names.clone(),
            int_size: 0,
            text_pos: 0,
            suffix_array_pos: 0,
            lcp_pos: None,
        };
        for (start, name) in &self.sequences {
            header.sequence_starts.push(first_new + start);
            header.sequence_names.push(name.clone());
        }
        // the warning a build of the whole text gives
        if rare_bytes(&counts, Some(self.delimiter)).is_some() {
            let sequences: Vec<(usize, String)> = header
                .sequence_starts
                .iter()
                .copied()
                .zip(header.sequence_names.iter().cloned())
                .collect();
            if let Some(warning) =
                rare_warning(text, &sequences, &counts, Some(self.delimiter))
            {
                warn!("{warning}");
            }
        }

        let packing = Packing::from_occupancy(occupancy);
        match &old.seed_mask {
            None => {
                let scheme = UnmaskedKeys { packing };
                self.merge_sized(&index, text, &scheme, old_end, cut, header, out)
            }
            Some(mask) => {
                let scheme = MaskedKeys::new(packing, mask)?;
                self.merge_sized(&index, text, &scheme, old_end, cut, header, out)
            }
        }
    }

    /// `merge` with the integer size the new file needs.
    #[allow(clippy::too_many_arguments)]
    fn merge_sized<S: MergeOrder>(
        &self,
        index: &File,
        text: &[u8],
        scheme: &S,
        old_end: usize,
        cut: usize,
        header: Header,
        out: &Path,
    ) -> Result<(), AppendError> {
        let fits_u32 = (text.len() as u64) < u32::MAX as u64
            && self.header.int_size == mem::size_of::<u32>()
            && !self.force_64bit;
        if fits_u32 {
            self.merge::<u32, S>(index, text, scheme, old_end, cut, header, out)
        } else {
            self.merge::<u64, S>(index, text, scheme, old_end, cut, header, out)
        }
    }

    /// Merge the old suffixes before `cut` with the sorted suffixes from
    /// `cut` on, in the order of `scheme` with `W` per suffix and LCP, and
    /// write `header`, `text` and the arrays to `out`. `old_end` is the
    /// end of the old sequences in `text`.
    #[allow(clippy::too_many_arguments)]
    fn merge<W: Int, S: MergeOrder>(
        &self,
        index: &File,
        text: &[u8],
        scheme: &S,
        old_end: usize,
        cut: usize,
        mut header: Header,
        out: &Path,
    ) -> Result<(), AppendError> {
        let old = &self.header;
        let index_error =
            |source| AppendError::Open(OpenError::io(&self.index, source));
        let output_error = |source| {
            AppendError::Build(BuildError::Io {
                path: out.to_path_buf(),
                source,
            })
        };
        let keep = keep_table(old.starts.as_deref());
        let packing = scheme.packing();

        // ---
        // count the old suffixes that stay and the suffixes to sort by
        // bucket, and cut the buckets into partitions of both together

        let now = Instant::now();
        let old_counts = count_buckets(text, &keep, scheme, 0..cut);
        let new_counts = count_buckets(text, &keep, scheme, cut..text.len());

        // where the suffixes that stay are in the old suffix array, which
        // drops the old sentinel and the old suffixes from `cut` on
        let kept_before = KeptSuffixes::count(index, old, cut).map_err(index_error)?;
        let dropped = 1 + text[cut..old_end]
            .iter()
            .filter(|&&b| keep[b as usize])
            .count();
        let kept: usize = old_counts.iter().sum();
        if kept_before.last() != Some(&kept) || kept + dropped != old.num_suffixes {
            return Err(
                self.invalid("the suffix array does not hold the suffixes of the text")
            );
        }

        let counts: Vec<usize> = old_counts
            .iter()
            .zip(&new_counts)
            .map(|(old, new)| old + new)
            .collect();
        let (ranges, buckets) = cut_partitions(&counts, self.num_partitions);
        let old_lens: Vec<usize> = buckets
            .iter()
            .map(|buckets| old_counts[buckets.clone()].iter().sum())
            .collect();
        let old_firsts: Vec<usize> = old_lens
            .iter()
            .scan(0, |before, len| {
                let first = *before;
                *before += len;
                Some(first)
            })
            .collect();
        let mut partition_of = vec![0; packing.num_buckets()];
        for (p, range) in buckets.iter().enumerate() {
            partition_of[range.clone()].fill(p);
        }
        let num_suffixes = ranges.last().map_or(0, |range| range.end);
        info!(
            "Counted {num_suffixes} suffixes into {} partitions in {:?}",
            ranges.len(),
            now.elapsed()
        );

        // ---
        // the header, the file and the text

        header.num_suffixes = num_suffixes;
        header.int_size = mem::size_of::<W>();
        header.set_positions(old.has_lcp());

        let now = Instant::now();
        let file = File::create(out).map_err(output_error)?;

        // ---
        // each turn reads the old suffixes of as many partitions as the
        // budget holds, sorts the new suffixes of those partitions from
        // one scan of the text from `cut` on, and merges the two. one
        // thread writes the text and then the partitions as they come

        let per_suffix = mem::size_of::<W>() + mem::size_of::<u64>();
        let budget = self.memory_budget.unwrap_or(text.len());
        let mut first_suffixes = vec![];
        let mut last_suffixes = vec![];
        Writer::scope(&file, |writer| -> Result<(), AppendError> {
            writer
                .write_bytes(text, header.text_pos as u64)
                .map_err(output_error)?;
            for turn in turns(&ranges, budget / per_suffix) {
                let first = turn.start;
                let gathered: Vec<(Vec<W>, Vec<u64>)> = gather_partitions(
                    text,
                    &keep,
                    scheme,
                    cut..text.len(),
                    &partition_of,
                    &buckets,
                    turn,
                    |p| ranges[p].len() - old_lens[p],
                );

                let lcp_cache: ThreadLocal<RefCell<LcpCache>> = ThreadLocal::new();
                let merged = gathered
                    .into_par_iter()
                    .enumerate()
                    .map(|(i, (suffixes, keys))| -> Result<_, AppendError> {
                        // the old run starts in the last block with no
                        // more kept suffixes before it than the run has
                        let p = first + i;
                        let block =
                            kept_before.partition_point(|&n| n <= old_firsts[p]) - 1;
                        let skip = old_firsts[p] - kept_before[block];
                        let (old_sa, old_lcp) = if old_lens[p] == 0 {
                            (vec![], vec![])
                        } else {
                            KeptSuffixes::new(index, old, cut, block, skip)
                                .and_then(|mut kept| kept.take::<W>(old_lens[p]))
                                .map_err(index_error)?
                        };

                        let (new_sa, new_lcp) =
                            sort_partition(text, scheme, suffixes, keys, &lcp_cache);
                        let old_lcp = old.has_lcp().then_some(old_lcp.as_slice());
                        let (sa, lcp) = merge_runs(
                            text, scheme, &old_sa, old_lcp, &new_sa, &new_lcp,
                            &lcp_cache,
                        );

                        let offset = ranges[p].start * mem::size_of::<W>();
                        let ends = (sa[0].to_usize(), sa[sa.len() - 1].to_usize());
                        writer
                            .write(sa, (header.suffix_array_pos + offset) as u64)
                            .map_err(output_error)?;
                        if let Some(lcp_pos) = header.lcp_pos {
                            writer
                                .write(lcp, (lcp_pos + offset) as u64)
                                .map_err(output_error)?;
                        }
                        Ok(ends)
                    })
                    .collect::<Result<Vec<_>, _>>()?;
                for (first_suffix, last_suffix) in merged {
                    first_suffixes.push(first_suffix);
                    last_suffixes.push(last_suffix);
                }
            }
            Ok(())
        })
        .map_err(output_error)??;
        info!("Merged the suffixes in {:?}", now.elapsed());

        // ---
        // the LCP at each partition's start is against the partition
        // before, which is known once both are merged

        if let Some(lcp_pos) = header.lcp_pos {
            let first_lcps: Vec<W> = (1..first_suffixes.len())
                .into_par_iter()
                .map(|i| {
                    let (last, first) = (last_suffixes[i - 1], first_suffixes[i]);
                    W::from_usize(scheme.lcp(text, last, first))
                })
                .collect();
            for (range, first_lcp) in ranges.iter().skip(1).zip(first_lcps) {
                let at = lcp_pos + range.start * mem::size_of::<W>();
                write_all_at(&file, as_bytes(&[first_lcp]), at as u64)
                    .map_err(output_error)?;
            }
        }

        header.write(&file).map_err(output_error)?;
        Ok(())
    }

    /// The existing file is not a valid _.sufr_ file, for `reason`.
    /// Fail with [`BuildError::Alphabet`] if an added sequence holds a
    /// character that a build refuses by default. The bytes are judged
    /// as read, before the soft mask rewrites them.
    fn check_alphabet(&self) -> Result<(), BuildError> {
        let codes = [NUCLEOTIDE_CODES, AMINO_ACID_CODES, &[STOP_CODE]].concat();
        let allowed = allowed_table(&codes, Some(self.delimiter));
        let counts = self
            .text
            .par_chunks(1 << 20)
            .map(|chunk| {
                let mut counts = [0u64; 256];
                for &b in chunk {
                    counts[b as usize] += 1;
                }
                counts
            })
            .reduce(
                || [0; 256],
                |mut total, counts| {
                    for (total, count) in total.iter_mut().zip(counts) {
                        *total += count;
                    }
                    total
                },
            );
        let refused = present(&counts, |b| !allowed[b as usize]);
        if refused.is_empty() {
            return Ok(());
        }
        let at = self
            .text
            .par_iter()
            .position_first(|&b| !allowed[b as usize])
            .unwrap_or_default();
        let (record, position) = record_at(&self.sequences, at);
        Err(BuildError::Alphabet {
            dna: false,
            characters: refused,
            record,
            position,
        })
    }

    fn invalid(&self, reason: &str) -> AppendError {
        AppendError::Open(OpenError::Invalid {
            path: self.index.clone(),
            reason: reason.to_string(),
        })
    }
}

fn unsupported(reason: impl Into<String>) -> AppendError {
    AppendError::Unsupported {
        reason: reason.into(),
    }
}

/// The number of positions at the end of `text` whose suffixes can change
/// rank or LCP among the suffixes of `text` once a delimiter and more
/// sequences follow it. `text` is the sequences at `starts`, delimited,
/// without the sentinel.
//
// two suffixes are compared through the end of the shorter only when
// they agree up to it, and then the sentinel after the shorter was
// compared with the byte at that offset in the longer. that byte now
// meets the delimiter instead, and the comparison goes on into the new
// sequences only if the byte is itself a delimiter. so the suffix at `b`
// is affected when text[b..] occurs before some delimiter of `text`, and
// then so are the suffixes after `b`: the affected ones are a tail, as
// long as the longest suffix of `text` that ends before a delimiter too
fn changed_tail(text: &[u8], starts: &[usize]) -> usize {
    let end = text.len();
    let mut longest = 0;
    for &start in starts.iter().skip(1).rev() {
        // the delimiter of this sequence, with `at` bytes before
        // it, as many as any earlier delimiter can match
        let at = start - 1;
        if at <= longest {
            break;
        }

        // most delimiters fail to match further back than
        // `longest`, so try that byte first
        let matches = |i: usize| text[at - 1 - i] == text[end - 1 - i];
        if (0..=longest).rev().all(matches) {
            longest += 1;
            while longest < at && matches(longest) {
                longest += 1;
            }
        }
    }
    longest
}

/// The suffixes of an existing file before a cut, in rank order from
/// one of them on, each with its LCP against the one before it.
struct KeptSuffixes<'a> {
    file: &'a File,
    header: &'a Header,
    cut: usize,

    /// The rank after the block held.
    next: usize,

    /// A block of the suffix array and of the LCP array, and the place
    /// reached in it.
    suffixes: Vec<usize>,
    lcps: Vec<usize>,
    at: usize,

    /// The least LCP of the suffixes dropped since the last one kept.
    dropped_lcp: usize,
}

impl<'a> KeptSuffixes<'a> {
    /// The number of suffixes in a block.
    const BLOCK_LEN: usize = 1 << 20;

    /// The number of suffixes before `cut` that come before each block
    /// of the suffix array, and then the number of them in all.
    fn count(file: &File, header: &Header, cut: usize) -> io::Result<Vec<usize>> {
        let blocks = header.num_suffixes.div_ceil(Self::BLOCK_LEN);
        let counts = (0..blocks)
            .into_par_iter()
            .map_init(
                || (vec![], vec![]),
                |(bytes, suffixes), block| {
                    let first = block * Self::BLOCK_LEN;
                    let len = Self::BLOCK_LEN.min(header.num_suffixes - first);
                    let pos = header.suffix_array_pos;
                    read_values(
                        file,
                        header.int_size,
                        pos,
                        first,
                        len,
                        bytes,
                        suffixes,
                    )?;
                    Ok(suffixes.iter().filter(|&&suffix| suffix < cut).count())
                },
            )
            .collect::<io::Result<Vec<usize>>>()?;
        let mut before = Vec::with_capacity(blocks + 1);
        let mut total = 0;
        before.push(total);
        for count in counts {
            total += count;
            before.push(total);
        }
        Ok(before)
    }

    /// The suffixes before `cut` from the one `skip` after the first of
    /// them in block `block`.
    fn new(
        file: &'a File,
        header: &'a Header,
        cut: usize,
        block: usize,
        skip: usize,
    ) -> io::Result<Self> {
        let mut kept = Self {
            file,
            header,
            cut,
            next: block * Self::BLOCK_LEN,
            suffixes: vec![],
            lcps: vec![],
            at: 0,
            dropped_lcp: usize::MAX,
        };
        let mut skipped = 0;
        while skipped < skip {
            if kept.at == kept.suffixes.len() {
                kept.fill()?;
            }
            skipped += usize::from(kept.suffixes[kept.at] < cut);
            kept.at += 1;
        }
        Ok(kept)
    }

    /// Read the next block.
    fn fill(&mut self) -> io::Result<()> {
        let header = self.header;
        let len = Self::BLOCK_LEN.min(header.num_suffixes - self.next);
        if len == 0 {
            return Err(io::ErrorKind::UnexpectedEof.into());
        }
        let mut bytes = vec![];
        let mut read = |pos: usize, values: &mut Vec<usize>| {
            let int_size = header.int_size;
            read_values(self.file, int_size, pos, self.next, len, &mut bytes, values)
        };
        read(header.suffix_array_pos, &mut self.suffixes)?;
        if let Some(lcp_pos) = header.lcp_pos {
            read(lcp_pos, &mut self.lcps)?;
        }
        self.next += len;
        self.at = 0;
        Ok(())
    }

    /// The next `n` suffixes before the cut and, when the file has LCPs,
    /// the LCP of each against the one before it. The first LCP of the
    /// first call is not that, because the suffixes dropped before it
    /// were not all read.
    fn take<W: Int>(&mut self, n: usize) -> io::Result<(Vec<W>, Vec<W>)> {
        let has_lcp = self.header.has_lcp();
        let mut sa = Vec::with_capacity(n);
        let mut lcp = Vec::with_capacity(if has_lcp { n } else { 0 });
        while sa.len() < n {
            if self.at == self.suffixes.len() {
                self.fill()?;
            }
            let suffix = self.suffixes[self.at];
            let kept = suffix < self.cut;
            if has_lcp {
                // the LCP of two suffixes is the least of
                // the LCPs between them in rank order. under a
                // seed mask a dropped suffix can have an LCP
                // below what its key shares, where its care
                // positions pass the end of the text, but not
                // below what the kept suffixes around it share
                let least = self.lcps[self.at].min(self.dropped_lcp);
                if kept {
                    lcp.push(W::from_usize(least));
                    self.dropped_lcp = usize::MAX;
                } else {
                    self.dropped_lcp = least;
                }
            }
            if kept {
                sa.push(W::from_usize(suffix));
            }
            self.at += 1;
        }
        Ok((sa, lcp))
    }
}

/// Read into `values` the `len` values of `int_size` bytes from value
/// `first` of the array at byte `pos` of `file`, through `bytes`.
fn read_values(
    file: &File,
    int_size: usize,
    pos: usize,
    first: usize,
    len: usize,
    bytes: &mut Vec<u8>,
    values: &mut Vec<usize>,
) -> io::Result<()> {
    bytes.resize(len * int_size, 0);
    read_exact_at(file, bytes, (pos + first * int_size) as u64)?;
    values.clear();
    values.extend(bytes.chunks_exact(int_size).map(|b| match int_size {
        4 => u32::from_ne_bytes(b.try_into().unwrap()) as usize,
        _ => u64::from_ne_bytes(b.try_into().unwrap()) as usize,
    }));
    Ok(())
}

/// The order of a key scheme's sort and the LCPs it gives, for merging
/// two runs that it sorted.
trait MergeOrder: KeyScheme {
    /// The number of the sorted `suffixes` that sort before the suffix at
    /// `target`, which is not among them.
    fn rank<W: Int>(
        &self,
        text: &[u8],
        suffixes: &[W],
        target: usize,
        lcp_cache: &mut LcpCache,
    ) -> usize;

    /// The LCP that a sort gives the suffix at `b` when the suffix at `a`
    /// is the one before it in a partition. The two share at least
    /// `shared`.
    fn lcp_after(
        &self,
        text: &[u8],
        a: usize,
        b: usize,
        shared: usize,
        lcp_cache: &mut LcpCache,
    ) -> usize;
}

impl MergeOrder for UnmaskedKeys {
    fn rank<W: Int>(
        &self,
        text: &[u8],
        suffixes: &[W],
        target: usize,
        lcp_cache: &mut LcpCache,
    ) -> usize {
        lower_bound(text, suffixes, target, lcp_cache)
    }

    fn lcp_after(
        &self,
        text: &[u8],
        a: usize,
        b: usize,
        shared: usize,
        lcp_cache: &mut LcpCache,
    ) -> usize {
        suffix_lcp(text, a, b, shared, text.len(), Some(lcp_cache))
    }
}

impl MergeOrder for MaskedKeys {
    fn rank<W: Int>(
        &self,
        text: &[u8],
        suffixes: &[W],
        target: usize,
        _lcp_cache: &mut LcpCache,
    ) -> usize {
        // by masked key, then the later suffix first, as `order_ties`
        // leaves equal keys
        let key = |suffix: usize| self.key(&self.start(text, suffix));
        let target_key = key(target);
        suffixes.partition_point(|suffix| {
            let suffix = suffix.to_usize();
            (key(suffix), Reverse(suffix)) < (target_key, Reverse(target))
        })
    }

    fn lcp_after(
        &self,
        text: &[u8],
        a: usize,
        b: usize,
        _shared: usize,
        _lcp_cache: &mut LcpCache,
    ) -> usize {
        // as `sort_partition` gives it: read off unequal keys, and for
        // equal keys the care positions that fit in the shorter suffix,
        // which is the one before
        let key = |suffix: usize| self.key(&self.start(text, suffix));
        let (key_a, key_b) = (key(a), key(b));
        if key_a == key_b {
            self.tie_lcp(text, a)
        } else {
            self.packing().shared_chars(key_a, key_b)
        }
    }
}

/// Merge the runs `old` and `new` of one partition, both in the order of
/// `scheme`. `new_lcp` gives each of `new` its LCP with the one before it,
/// and `old_lcp` does the same for `old` if the merged LCPs are wanted.
/// The first merged LCP is left 0.
fn merge_runs<W: Int, S: MergeOrder>(
    text: &[u8],
    scheme: &S,
    old: &[W],
    old_lcp: Option<&[W]>,
    new: &[W],
    new_lcp: &[W],
    lcp_cache: &ThreadLocal<RefCell<LcpCache>>,
) -> (Vec<W>, Vec<W>) {
    // the rank of each new suffix in `old`
    let mut ranks = vec![0; new.len()];
    place(text, scheme, old, 0, new, &mut ranks, lcp_cache);

    let len = old.len() + new.len();
    let mut sa: Vec<W> = Vec::with_capacity(len);
    let mut lcp: Vec<W> = Vec::with_capacity(if old_lcp.is_some() { len } else { 0 });
    let cache = &mut lcp_cache.get_or_default().borrow_mut();
    let mut across = |a: W, b: W, shared: W| {
        let (a, b, shared) = (a.to_usize(), b.to_usize(), shared.to_usize());
        W::from_usize(scheme.lcp_after(text, a, b, shared, cache))
    };

    // an old run then a new suffix, for each new suffix. a new suffix
    // lies between two old ones, so it shares at least their LCP
    // with each. the first old LCP is against another partition
    let shared = |rank: usize| match old_lcp {
        Some(old_lcp) if 0 < rank && rank < old.len() => old_lcp[rank],
        _ => W::default(),
    };
    let mut taken = 0;
    for (j, (&suffix, &rank)) in new.iter().zip(&ranks).enumerate() {
        if let Some(old_lcp) = old_lcp {
            if taken < rank {
                lcp.push(match sa.last() {
                    Some(&before) => across(before, old[taken], shared(taken)),
                    None => W::default(),
                });
                lcp.extend_from_slice(&old_lcp[taken + 1..rank]);
                lcp.push(across(old[rank - 1], suffix, shared(rank)));
            } else if j > 0 {
                lcp.push(new_lcp[j]);
            } else if rank > 0 {
                lcp.push(across(old[rank - 1], suffix, shared(rank)));
            } else {
                lcp.push(W::default());
            }
        }
        sa.extend_from_slice(&old[taken..rank]);
        sa.push(suffix);
        taken = rank;
    }
    if taken < old.len() {
        if let Some(old_lcp) = old_lcp {
            lcp.push(match sa.last() {
                Some(&before) => across(before, old[taken], shared(taken)),
                None => W::default(),
            });
            lcp.extend_from_slice(&old_lcp[taken + 1..]);
        }
        sa.extend_from_slice(&old[taken..]);
    }
    (sa, lcp)
}

/// Set `ranks` to the number of `old` suffixes before each of `new`, plus
/// `base`. Both are in the order of `scheme`, and no suffix is in both.
fn place<W: Int, S: MergeOrder>(
    text: &[u8],
    scheme: &S,
    old: &[W],
    base: usize,
    new: &[W],
    ranks: &mut [usize],
    lcp_cache: &ThreadLocal<RefCell<LcpCache>>,
) {
    const PAR_GRAIN_SIZE: usize = 1 << 12;
    if new.is_empty() {
        return;
    }
    if old.is_empty() {
        ranks.fill(base);
        return;
    }

    // the middle new suffix splits both runs
    let mid = new.len() / 2;
    let rank = scheme.rank(
        text,
        old,
        new[mid].to_usize(),
        &mut lcp_cache.get_or_default().borrow_mut(),
    );
    ranks[mid] = base + rank;
    let (ranks_before, ranks_after) = ranks.split_at_mut(mid);
    let mut before = || {
        place(
            text,
            scheme,
            &old[..rank],
            base,
            &new[..mid],
            ranks_before,
            lcp_cache,
        )
    };
    let mut after = || {
        place(
            text,
            scheme,
            &old[rank..],
            base + rank,
            &new[mid + 1..],
            &mut ranks_after[1..],
            lcp_cache,
        )
    };
    if new.len() < PAR_GRAIN_SIZE {
        before();
        after();
    } else {
        rayon::join(before, after);
    }
}

/// The number of `suffixes`, sorted as whole suffixes, that sort before
/// the suffix at `target`, which is not among them.
fn lower_bound<W: Int>(
    text: &[u8],
    suffixes: &[W],
    target: usize,
    lcp_cache: &mut LcpCache,
) -> usize {
    // the target shares `lo_lcp` with a suffix before `lo` and `hi_lcp`
    // with one from `hi` on, so at least the lesser with every suffix
    // between
    let (mut lo, mut hi) = (0, suffixes.len());
    let (mut lo_lcp, mut hi_lcp) = (0, 0);
    while lo < hi {
        let mid = lo + (hi - lo) / 2;
        let suffix = suffixes[mid].to_usize();
        let lcp = suffix_lcp(
            text,
            suffix,
            target,
            lo_lcp.min(hi_lcp),
            text.len(),
            Some(lcp_cache),
        );

        // the bytes after the LCP decide, and a suffix that
        // ends there, the later one, sorts first
        let order = match (text.get(suffix + lcp), text.get(target + lcp)) {
            (Some(a), Some(b)) => a.cmp(b),
            _ => target.cmp(&suffix),
        };
        if order == Ordering::Less {
            lo = mid + 1;
            lo_lcp = lcp;
        } else {
            hi = mid;
            hi_lcp = lcp;
        }
    }
    lo
}

#[cfg(test)]
mod tests {
    use super::changed_tail;

    /// The tail by its definition: the longest suffix of `text` that
    /// also ends before a delimiter.
    fn slow_tail(text: &[u8], starts: &[usize]) -> usize {
        (0..=text.len())
            .rev()
            .find(|&len| {
                let tail = &text[text.len() - len..];
                starts
                    .iter()
                    .skip(1)
                    .any(|&start| text[..start - 1].ends_with(tail))
            })
            .unwrap_or(0)
    }

    #[test]
    fn changed_tail_is_longest_repeated_end() {
        let texts: [&[&str]; 9] = [
            &["ACGT"],
            &[""],
            &["ACGT", "TTGT"],
            &["ACGT", "ACGT"],
            &["GT", "ACGT"],
            &["ACGT", "GT"],
            &["AC", "", ""],
            &["AC", "AC", "AC", "AC"],
            &["TT", "AC", "AC", "GAC", "AC"],
        ];
        for sequences in texts {
            let text = sequences.join("%").into_bytes();
            let mut starts = vec![0];
            for sequence in &sequences[..sequences.len() - 1] {
                starts.push(starts[starts.len() - 1] + sequence.len() + 1);
            }
            assert_eq!(
                changed_tail(&text, &starts),
                slow_tail(&text, &starts),
                "{sequences:?}"
            );
        }
    }
}
