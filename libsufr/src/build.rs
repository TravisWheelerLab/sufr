use crate::{
    error::{show_byte, show_counts, BuildError},
    format::{Header, SeedMask, SoftMask, OUTFILE_VERSION},
    io::{as_bytes, write_all_at, Int},
    lcp::{masked_lcp, suffix_lcp, LcpCache},
    SuffixArray,
};
use libsail::{format::Format, index::Framed};
use log::{info, warn};
use rayon::prelude::*;
use std::{
    cell::RefCell,
    cmp::{max, Ordering},
    ffi::OsString,
    fs::{self, File},
    io,
    marker::PhantomData,
    mem,
    ops::Range,
    path::{Path, PathBuf},
    process, ptr, slice,
    sync::atomic::{AtomicUsize, Ordering::Relaxed},
    time::Instant,
};
use thread_local::ThreadLocal;

/// The character placed at the end of the text, which must not occur in
/// the text.
const SENTINEL_CHARACTER: u8 = b'$';

/// The nucleotide codes: the bases, then N and the other IUPAC ambiguity
/// codes.
const NUCLEOTIDE_CODES: &[u8] = b"ACGTUNRYKMSWBDHV";

/// The amino-acid codes: the 20 standard ones, then the ambiguity codes
/// B, Z, J and X, then U and O (selenocysteine and pyrrolysine).
const AMINO_ACID_CODES: &[u8] = b"ACDEFGHIKLMNPQRSTVWYBZJXUO";

/// The stop codon in a translated protein sequence.
const STOP_CODE: u8 = b'*';

/// A byte is rare when it makes up fewer than one in this many of the
/// bytes of the text.
const RARE_ONE_IN: u64 = 1_000_000;

/// Configuration and construction of a suffix array.
///
/// A build takes its sequences in one of three forms:
///
/// - a FASTA file, with [`SuffixArrayBuilder::from_sequence_file`]
/// - sequences in memory, with [`SuffixArrayBuilder::from_sequences`]
/// - a text in memory that already holds the delimiters and the sentinel,
///   with [`SuffixArrayBuilder::from_data`]
///
/// It puts the suffix array in one of two places:
///
/// - a _.sufr_ file, with [`SuffixArrayBuilder::build_to_file`]
/// - memory, as a [`SuffixArray`], with
///   [`SuffixArrayBuilder::build_in_memory`]
///
/// The two choices are independent. Sequences in memory can be written
/// to a file, and a FASTA file can be indexed in memory. Set options
/// between the two calls.
pub struct SuffixArrayBuilder {
    text: Vec<u8>,
    sequences: Vec<(usize, String)>,
    soft_mask: SoftMask,

    /// Whether the text must hold only nucleotide codes.
    dna: bool,

    /// Whether the text may hold any byte.
    general_alphabet: bool,

    /// The first bytes of the indexed suffixes besides the sentinel, in
    /// order, or `None` for every suffix.
    starts: Option<Vec<u8>>,

    /// The seed mask the suffixes are sorted by, if any.
    seed_mask: Option<SeedMask>,

    /// The most bytes of suffixes to hold in memory while sorting, or
    /// `None` for the length of the text.
    memory_budget: Option<usize>,
    force_64bit: bool,
    write_lcp: bool,
}

impl SuffixArrayBuilder {
    /// A builder for the sequences in a FASTA file, joined by
    /// `sequence_delimiter`: `%` suits biological sequence.
    ///
    /// The delimiter must not occur in any sequence or sort below the
    /// sentinel `$`. [`Self::build_to_file`] returns an error for a
    /// delimiter that breaks either rule. It counts as one more distinct
    /// byte, which can shorten the sort key. With [`Self::with_starts`],
    /// no suffix starting with it is indexed unless the given bytes
    /// include it.
    pub fn from_sequence_file(
        path: impl AsRef<Path>,
        sequence_delimiter: u8,
    ) -> Result<Self, BuildError> {
        // TODO: must the delimiter also sort below every sequence byte?
        let now = Instant::now();
        let data = read_sequence_file(path.as_ref(), sequence_delimiter)?;
        info!(
            "Read input of len {} in {:?}",
            data.seq.len(),
            now.elapsed()
        );
        let sequences = data
            .start_positions
            .into_iter()
            .zip(data.sequence_names)
            .collect();
        Ok(Self::new(data.seq, sequences))
    }

    /// A builder for a `text` already in memory, whose `sequences` are
    /// given by start position and name.
    ///
    /// - `text` must end in the sentinel `$`.
    /// - `sequences` must hold at least one sequence. They must be sorted
    ///   by start, and the first must start at 0.
    /// - Between each two sequences the text must hold one delimiter
    ///   byte, the same byte each time. It follows the rules of
    ///   [`SuffixArrayBuilder::from_sequence_file`]: `%` suits biological
    ///   sequence.
    ///
    /// A build returns [`BuildError::Data`] for a text that breaks one of
    /// these rules.
    ///
    /// # Examples
    ///
    /// ```
    /// use libsufr::SuffixArrayBuilder;
    ///
    /// # fn main() -> Result<(), Box<dyn std::error::Error>> {
    /// // two sequences, joined by '%' and ended by '$'
    /// let text = b"ACGTNNACGT%GGATC$".to_vec();
    /// let sequences = vec![(0, "first".to_string()), (11, "second".to_string())];
    /// let suffix_array = SuffixArrayBuilder::from_data(text, sequences)
    ///     .build_in_memory()?;
    ///
    /// assert_eq!(suffix_array.search(b"ACGT")?.suffixes()?, [6, 0]);
    /// assert_eq!(suffix_array.search(b"GGATC")?.suffixes()?, [11]);
    /// # Ok(())
    /// # }
    /// ```
    pub fn from_data(text: Vec<u8>, sequences: Vec<(usize, String)>) -> Self {
        Self::new(text, sequences)
    }

    /// A builder for sequences in memory, each given by name and bytes.
    /// It joins them with `sequence_delimiter` and ends the text with the
    /// sentinel `$`, as [`Self::from_sequence_file`] does with the records
    /// of a FASTA file. The delimiter follows the rules given there.
    ///
    /// A build returns [`BuildError::Data`] when no sequence is given.
    ///
    /// # Examples
    ///
    /// ```
    /// use libsufr::SuffixArrayBuilder;
    ///
    /// # fn main() -> Result<(), Box<dyn std::error::Error>> {
    /// let sequences = [("first", "ACGTNNACGT"), ("second", "GGATC")];
    /// let suffix_array = SuffixArrayBuilder::from_sequences(sequences, b'%')
    ///     .build_in_memory()?;
    ///
    /// // the text is "ACGTNNACGT%GGATC$"
    /// assert_eq!(suffix_array.search(b"ACGT")?.suffixes()?, [6, 0]);
    /// assert_eq!(suffix_array.search(b"GGATC")?.suffixes()?, [11]);
    /// # Ok(())
    /// # }
    /// ```
    pub fn from_sequences<N, S>(
        sequences: impl IntoIterator<Item = (N, S)>,
        sequence_delimiter: u8,
    ) -> Self
    where
        N: Into<String>,
        S: AsRef<[u8]>,
    {
        let mut text = Vec::new();
        let mut starts = Vec::new();
        for (name, sequence) in sequences {
            if !starts.is_empty() {
                text.push(sequence_delimiter);
            }
            starts.push((text.len(), name.into()));
            text.extend_from_slice(sequence.as_ref());
        }
        text.push(SENTINEL_CHARACTER);
        Self::new(text, starts)
    }

    pub(crate) fn new(text: Vec<u8>, sequences: Vec<(usize, String)>) -> Self {
        // a build checks the text and the sequences: see check_data
        Self {
            text,
            sequences,
            soft_mask: SoftMask::Fold,
            dna: false,
            general_alphabet: false,
            starts: None,
            seed_mask: None,
            memory_budget: None,
            force_64bit: false,
            write_lcp: false,
        }
    }

    /// Set how lowercase bytes are written into the text
    /// (default: `SoftMask::Fold`).
    pub fn with_soft_mask(mut self, soft_mask: SoftMask) -> Self {
        self.soft_mask = soft_mask;
        self
    }

    /// Set whether the text may hold any byte (default: `false`).
    ///
    /// By default the build fails with [`BuildError::Alphabet`] when a
    /// sequence holds a character that is not a nucleotide code, an
    /// amino-acid code or `*`, so anything but an ASCII letter or `*`.
    /// The check is made before any sorting.
    ///
    /// A header line joined to a sequence line is legal FASTA, and its
    /// characters are read as sequence. With them the text has more
    /// distinct bytes, so the sort key covers fewer characters and the
    /// build is slower.
    ///
    /// This option does not lift the check of [`Self::with_dna`].
    pub fn with_general_alphabet(mut self, general_alphabet: bool) -> Self {
        self.general_alphabet = general_alphabet;
        self
    }

    /// Set whether the text is DNA (default: `false`). The build of a DNA
    /// text fails with [`BuildError::Alphabet`] when a sequence holds a
    /// character that is not a nucleotide code: one of `ACGTUN` or the
    /// IUPAC ambiguity codes `RYKMSWBDHV`, in either case.
    pub fn with_dna(mut self, dna: bool) -> Self {
        self.dna = dna;
        self
    }

    /// Index only the suffix at the sentinel and those starting with one
    /// of `bytes` once the soft mask has rewritten the text
    /// (default: every suffix). `b"ACGT"` suits DNA.
    pub fn with_starts(mut self, bytes: &[u8]) -> Self {
        let mut starts = bytes.to_vec();
        starts.sort_unstable();
        starts.dedup();
        self.starts = Some(starts);
        self
    }

    /// Sort the suffixes by the care positions of `mask` rather than by
    /// every character.
    pub fn with_seed_mask(mut self, mask: SeedMask) -> Self {
        self.seed_mask = Some(mask);
        self
    }

    /// Set whether to write 64-bit integers for a text that fits 32-bit
    /// ones (default: `false`).
    #[cfg(feature = "unstable")]
    #[cfg_attr(docsrs, doc(cfg(feature = "unstable")))]
    pub fn with_force_64bit(mut self, force_64bit: bool) -> Self {
        self.force_64bit = force_64bit;
        self
    }

    /// Set the bytes for the suffixes and keys gathered in one pass over the
    /// text (default: the length of the text). It does not bound peak memory.
    pub fn with_memory_budget(mut self, bytes: usize) -> Self {
        self.memory_budget = Some(bytes);
        self
    }

    /// Set whether to write the LCP array (default: `false`).
    pub fn with_write_lcp(mut self, write_lcp: bool) -> Self {
        self.write_lcp = write_lcp;
        self
    }

    /// Build the suffix array and write it to `path`.
    pub fn build_to_file(self, path: impl AsRef<Path>) -> Result<(), BuildError> {
        let path = path.as_ref();
        if self.fits_u32() {
            self.construct::<u32>(Output::File(path))?;
        } else {
            self.construct::<u64>(Output::File(path))?;
        }
        Ok(())
    }

    /// Build the suffix array and keep it in memory, with the text and,
    /// under [`Self::with_write_lcp`], the LCP array. No file is written.
    ///
    /// The [`SuffixArray`] takes the same queries as one opened from a
    /// _.sufr_ file. It holds the text, and 4 bytes for each suffix, or 8
    /// when the text is 4 GiB or longer. An LCP array takes as much
    /// again. While the build runs, the sort also holds its buffers, and
    /// [`Self::with_memory_budget`] sets their size.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use libsufr::SuffixArrayBuilder;
    ///
    /// # fn main() -> Result<(), Box<dyn std::error::Error>> {
    /// let suffix_array = SuffixArrayBuilder::from_sequence_file("genome.fa", b'%')?
    ///     .with_write_lcp(true)
    ///     .build_in_memory()?;
    ///
    /// let hits = suffix_array.search(b"GATTACA")?;
    /// println!("{} hits, at {:?}", hits.count(), hits.suffixes()?);
    ///
    /// let ranks = 0..suffix_array.header().num_suffixes;
    /// let suffixes = suffix_array.suffixes(ranks.clone())?;
    /// let lcps = suffix_array.lcps(ranks)?;
    /// # Ok(())
    /// # }
    /// ```
    pub fn build_in_memory(self) -> Result<SuffixArray, BuildError> {
        if self.fits_u32() {
            self.in_memory::<u32>()
        } else {
            self.in_memory::<u64>()
        }
    }

    /// Whether a suffix and an LCP each fit 4 bytes.
    fn fits_u32(&self) -> bool {
        (self.text.len() as u64) < u32::MAX as u64 && !self.force_64bit
    }

    /// Build the suffix array with `W` per suffix and LCP and keep it in
    /// memory.
    fn in_memory<W: Int>(self) -> Result<SuffixArray, BuildError> {
        let write_lcp = self.write_lcp;
        let (mut suffixes, mut lcps) = (vec![], vec![]);
        let output = Output::Memory {
            suffixes: &mut suffixes,
            lcps: &mut lcps,
        };
        let (header, text) = self.construct::<W>(output)?;
        let lcps = write_lcp.then_some(lcps);
        Ok(SuffixArray::in_memory(header, text, suffixes, lcps))
    }

    /// Build the suffix array of the text with `W` per suffix and LCP and
    /// put it in `output`. The header and the text, as the build rewrote
    /// it, are returned.
    fn construct<W: Int>(
        mut self,
        output: Output<'_, W>,
    ) -> Result<(Header, Vec<u8>), BuildError> {
        let mut text = mem::take(&mut self.text);
        check_data(&text, &self.sequences)?;
        let delimiter = delimiter(&text, &self.sequences);
        if let Some(delimiter) = delimiter.filter(|&b| b < SENTINEL_CHARACTER) {
            return Err(BuildError::DelimiterBelowSentinel { delimiter });
        }
        let allowed = if self.dna {
            Some(allowed_table(NUCLEOTIDE_CODES, delimiter))
        } else if self.general_alphabet {
            None
        } else {
            // the two sets of codes come to every letter, A to Z
            let codes = [NUCLEOTIDE_CODES, AMINO_ACID_CODES, &[STOP_CODE]].concat();
            Some(allowed_table(&codes, delimiter))
        };
        let normalized = normalize(&mut text, self.soft_mask, allowed.as_ref());
        let owned = text;
        let text = owned.as_slice();
        if let (Some(allowed), Some(at)) = (&allowed, normalized.first_refused) {
            let (record, position) = record_at(&self.sequences, at);
            return Err(BuildError::Alphabet {
                dna: self.dna,
                characters: present(&normalized.before, |b| !allowed[b as usize]),
                record,
                position,
            });
        }
        let counts = &normalized.after;
        if let Some(given) = delimiter {
            // soft masking can rewrite a lowercase delimiter
            let joined = text[self.sequences[1].0 - 1];
            let expected = self.sequences.len() as u64 - 1
                + u64::from(joined == SENTINEL_CHARACTER);
            // check_data found a delimiter before each sequence
            // but the first, so the count is at least `expected`
            let count = counts[joined as usize].saturating_sub(expected);
            if count > 0 {
                return Err(BuildError::DelimiterInSequence {
                    delimiter: given,
                    count,
                });
            }
        }
        if let Some(warning) = rare_warning(text, &self.sequences, counts, delimiter) {
            warn!("{warning}");
        }
        let keep = keep_table(self.starts.as_deref());
        let packing = Packing::from_occupancy(
            counts.map(|count| count > 0),
            bucket_bits(text.len()),
        );
        let header = match &self.seed_mask {
            None => {
                self.build::<W, _>(text, &keep, &UnmaskedKeys { packing }, output)?
            }
            Some(mask) => {
                let scheme = MaskedKeys::new(packing, mask)?;
                self.build::<W, _>(text, &keep, &scheme, output)?
            }
        };
        Ok((header, owned))
    }

    /// Build the suffix array of `text` with the keys of `scheme` and
    /// put it in `output`. The header is returned.
    fn build<W: Int, S: KeyScheme>(
        self,
        text: &[u8],
        keep: &[bool; 256],
        scheme: &S,
        output: Output<'_, W>,
    ) -> Result<Header, BuildError> {
        let packing = scheme.packing();
        // a build in memory makes no I/O error, so its empty path is
        // never shown
        let output_path = match &output {
            Output::File(path) => path.to_path_buf(),
            Output::Memory { .. } => PathBuf::new(),
        };
        let output_error = |source| BuildError::Io {
            path: output_path.clone(),
            source,
        };
        let bmi2 = has_bmi2();

        // ---

        let now = Instant::now();
        let num_buckets = packing.num_buckets();
        // this pass uses for_each and one ThreadLocal
        // histogram per thread in place of fold. fold made
        // a copy of the histogram for each rayon job. at 22
        // bits those copies took about 5 s of a 48-thread
        // hg38 build.
        //
        // a counter of type W cannot overflow, because no
        // count exceeds the length of the text.
        let histograms: ThreadLocal<RefCell<Vec<W>>> = ThreadLocal::new();
        (0..text.len().div_ceil(CHUNK_SIZE))
            .into_par_iter()
            .for_each(|chunk| {
                let start = chunk * CHUNK_SIZE;
                let end = (start + CHUNK_SIZE).min(text.len());
                let mut counts = histograms
                    .get_or(|| RefCell::new(vec![W::default(); num_buckets]))
                    .borrow_mut();
                #[cfg(target_arch = "x86_64")]
                if bmi2 {
                    // SAFETY: bmi2 is the CPU check from has_bmi2
                    unsafe {
                        count_chunk_bmi2(text, keep, scheme, start..end, &mut counts)
                    };
                    return;
                }
                count_chunk(text, keep, scheme, start..end, &mut counts);
            });
        let histograms: Vec<Vec<W>> =
            histograms.into_iter().map(RefCell::into_inner).collect();
        let mut counts = vec![0; num_buckets];
        counts
            .par_chunks_mut(SUM_CHUNK)
            .enumerate()
            .for_each(|(i, total)| {
                let start = i * SUM_CHUNK;
                for histogram in &histograms {
                    let part = &histogram[start..start + total.len()];
                    for (total, &count) in total.iter_mut().zip(part) {
                        *total += count.to_usize();
                    }
                }
            });
        // free the histograms before the partitions allocate
        drop(histograms);
        let mut buckets = vec![];
        let mut ranges = vec![];
        let mut index_of = vec![0; num_buckets];
        let mut num_suffixes = 0;
        for (bucket, &count) in counts.iter().enumerate() {
            if count > 0 {
                index_of[bucket] = buckets.len();
                buckets.push(bucket);
                ranges.push(num_suffixes..num_suffixes + count);
                num_suffixes += count;
            }
        }
        info!(
            "Counted {num_suffixes} suffixes in {} of {num_buckets} buckets in {:?}",
            buckets.len(),
            now.elapsed()
        );

        // ---

        let mut header = Header {
            version: OUTFILE_VERSION,
            soft_mask: self.soft_mask,
            starts: self.starts.clone(),
            text_len: text.len(),
            num_suffixes,
            seed_mask: self.seed_mask.clone(),
            sequence_starts: self.sequences.iter().map(|(start, _)| *start).collect(),
            sequence_names: self
                .sequences
                .iter()
                .map(|(_, name)| name.clone())
                .collect(),
            int_size: mem::size_of::<W>(),
            text_pos: 0,
            suffix_array_pos: 0,
            lcp_pos: None,
        };
        header.set_positions(self.write_lcp);

        let now = Instant::now();
        let mut sink = match output {
            Output::File(path) => {
                let partial = Partial::new(path);
                let file = File::create(&partial.path).map_err(output_error)?;
                write_all_at(&file, text, header.text_pos as u64)
                    .map_err(output_error)?;
                Sink::File {
                    path,
                    partial,
                    file,
                }
            }
            Output::Memory { suffixes, lcps } => {
                *suffixes = vec![W::default(); num_suffixes];
                if self.write_lcp {
                    *lcps = vec![W::default(); num_suffixes];
                }
                Sink::Memory { suffixes, lcps }
            }
        };
        let mut rest = sink.rest();

        // ---

        let per_suffix = mem::size_of::<W>() + mem::size_of::<u64>();
        let budget = self.memory_budget.unwrap_or(text.len());
        let partitions = partitions(&ranges, budget / per_suffix);
        let largest = partitions
            .iter()
            .map(|p| ranges[p.end - 1].end - ranges[p.start].start)
            .max()
            .unwrap_or(0);
        // one buffer for every partition. vectors made
        // fresh for each bucket of each partition cost
        // about 20 s more kernel time on hs1 at 48
        // threads, to map new pages
        let mut buffer = GatherBuffer::<W>::new(largest);
        let mut first_suffixes = vec![];
        let mut last_suffixes = vec![];
        for partition in partitions {
            let now = Instant::now();
            let first = partition.start;
            let count = partition.len();
            let lo = buckets[first];
            let width = buckets[partition.end - 1] + 1 - lo;
            let slots = buffer.slots(ranges[partition.clone()].iter().map(Range::len));
            let places: Vec<Place<'_, W>> = ranges[partition]
                .iter()
                .map(|range| rest.place(range.len(), self.write_lcp))
                .collect();

            // for_each_init allocates the buffers once for
            // each rayon job. a job can hold many chunks.
            // gather_chunk fills the buffers by index. the
            // loop in gather_chunk then makes no call. the
            // loop's state stays in registers.
            (0..text.len().div_ceil(CHUNK_SIZE))
                .into_par_iter()
                .for_each_init(
                    || (vec![W::default(); CHUNK_SIZE], vec![0u64; CHUNK_SIZE]),
                    |(suffixes, keys), chunk| {
                        let start = chunk * CHUNK_SIZE;
                        let end = (start + CHUNK_SIZE).min(text.len());
                        let range = start..end;
                        let n = 'n: {
                            #[cfg(target_arch = "x86_64")]
                            if bmi2 {
                                // SAFETY: bmi2 is the CPU check from has_bmi2
                                break 'n unsafe {
                                    gather_chunk_bmi2(
                                        text, keep, scheme, range, lo, width, suffixes,
                                        keys,
                                    )
                                };
                            }
                            gather_chunk(
                                text, keep, scheme, range, lo, width, suffixes, keys,
                            )
                        };
                        let suffixes = &suffixes[..n];
                        let keys = &keys[..n];

                        let index =
                            |i: usize| index_of[packing.bucket(keys[i])] - first;
                        let (suffixes, starts) = counting_sort(suffixes, count, index);
                        let (keys, _) = counting_sort(keys, count, index);
                        for (i, run) in starts.windows(2).enumerate() {
                            let run = run[0]..run[1];
                            if !run.is_empty() {
                                slots.put(i, &suffixes[run.clone()], &keys[run]);
                            }
                        }
                    },
                );

            let gathered = slots.into_buckets();
            info!(
                "Gathered {} suffixes from {count} buckets in {:?}",
                gathered.iter().map(|g| g.0.len()).sum::<usize>(),
                now.elapsed()
            );

            let now = Instant::now();
            let lcp_cache: ThreadLocal<RefCell<LcpCache>> = ThreadLocal::new();
            let sorted = gathered
                .into_par_iter()
                .zip(places)
                .enumerate()
                .map(
                    |(i, ((suffixes, keys), place))| -> io::Result<(usize, usize)> {
                        let range = &ranges[first + i];
                        let len = suffixes.len();
                        let (sa, lcp) =
                            sort_bucket(text, scheme, suffixes, keys, &lcp_cache);

                        match place {
                            Place::File(file) => {
                                let offset = range.start * mem::size_of::<W>();
                                write_all_at(
                                    file,
                                    as_bytes(&sa),
                                    (header.suffix_array_pos + offset) as u64,
                                )?;
                                if let Some(lcp_pos) = header.lcp_pos {
                                    write_all_at(
                                        file,
                                        as_bytes(&lcp),
                                        (lcp_pos + offset) as u64,
                                    )?;
                                }
                            }
                            Place::Memory { suffixes, lcps } => {
                                suffixes.copy_from_slice(&sa);
                                if let Some(lcps) = lcps {
                                    lcps.copy_from_slice(&lcp);
                                }
                            }
                        }
                        Ok((sa[0].to_usize(), sa[len - 1].to_usize()))
                    },
                )
                .collect::<io::Result<Vec<_>>>()
                .map_err(output_error)?;

            info!("Sorted {count} buckets in {:?}", now.elapsed());

            for (first_suffix, last_suffix) in sorted {
                first_suffixes.push(first_suffix);
                last_suffixes.push(last_suffix);
            }
        }

        // ---

        // the first LCP of a bucket is the LCP of its
        // first suffix and the last suffix of the bucket
        // before it. sort_bucket takes one bucket and sets
        // its first LCP to 0. this pass writes the
        // correct value.
        if let Some(lcp_pos) = header.lcp_pos {
            let first_lcps: Vec<W> = (1..first_suffixes.len())
                .into_par_iter()
                .map(|i| {
                    let (last, first) = (last_suffixes[i - 1], first_suffixes[i]);
                    W::from_usize(scheme.lcp(text, last, first))
                })
                .collect();
            for (range, first_lcp) in ranges.iter().skip(1).zip(first_lcps) {
                match &mut sink {
                    Sink::File { file, .. } => {
                        let at = lcp_pos + range.start * mem::size_of::<W>();
                        write_all_at(file, as_bytes(&[first_lcp]), at as u64)
                            .map_err(output_error)?;
                    }
                    Sink::Memory { lcps, .. } => lcps[range.start] = first_lcp,
                }
            }
        }

        match sink {
            Sink::File {
                path,
                partial,
                file,
            } => {
                header.write(&file).map_err(output_error)?;
                partial.rename_to(path).map_err(output_error)?;
                info!(
                    "Wrote suffix array to '{}' in {:?}",
                    path.display(),
                    now.elapsed()
                );
            }
            Sink::Memory { .. } => {
                info!("Built suffix array in memory in {:?}", now.elapsed());
            }
        }
        Ok(header)
    }
}

/// Where a build is asked to put the suffix array and the LCP array.
enum Output<'a, W> {
    /// A _.sufr_ file at this path, with the header and the text.
    File(&'a Path),

    /// These vectors. `lcps` stays empty unless the build makes an LCP
    /// array.
    Memory {
        suffixes: &'a mut Vec<W>,
        lcps: &'a mut Vec<W>,
    },
}

/// An [`Output`] made ready for the buckets: the file created and its
/// text written, or the vectors at their full length.
enum Sink<'a, W> {
    File {
        path: &'a Path,
        partial: Partial,
        file: File,
    },
    Memory {
        suffixes: &'a mut Vec<W>,
        lcps: &'a mut Vec<W>,
    },
}

impl<W> Sink<'_, W> {
    /// The whole of the sink, with no bucket placed yet.
    fn rest(&mut self) -> Rest<'_, W> {
        match self {
            Sink::File { file, .. } => Rest::File(file),
            Sink::Memory { suffixes, lcps } => Rest::Memory {
                suffixes: suffixes.as_mut_slice(),
                lcps: lcps.as_mut_slice(),
            },
        }
    }
}

/// The part of a [`Sink`] that the buckets not yet placed will fill.
/// Buckets are placed in the order of their ranks.
enum Rest<'a, W> {
    File(&'a File),
    Memory {
        suffixes: &'a mut [W],
        lcps: &'a mut [W],
    },
}

impl<'a, W> Rest<'a, W> {
    /// The place of the next bucket, which holds `len` suffixes.
    ///
    /// # Panics
    ///
    /// If the buckets placed hold more suffixes than the sink.
    fn place(&mut self, len: usize, with_lcp: bool) -> Place<'a, W> {
        match self {
            Rest::File(file) => Place::File(file),
            Rest::Memory { suffixes, lcps } => Place::Memory {
                suffixes: take_front(suffixes, len),
                lcps: with_lcp.then(|| take_front(lcps, len)),
            },
        }
    }
}

/// Where one bucket's suffixes and LCPs go: the file, which the bucket
/// writes at the offset of its rank, or its own stretch of the vectors.
enum Place<'a, W> {
    File(&'a File),
    Memory {
        suffixes: &'a mut [W],
        lcps: Option<&'a mut [W]>,
    },
}

/// Cut the first `len` values off `rest` and return them.
fn take_front<'a, W>(rest: &mut &'a mut [W], len: usize) -> &'a mut [W] {
    let (front, back) = mem::take(rest).split_at_mut(len);
    *rest = back;
    front
}

/// The file in the output's directory that a build writes, then renames to
/// the output path. Dropping it removes the file unless `rename_to` moved it.
struct Partial {
    path: PathBuf,
}

impl Partial {
    fn new(output: &Path) -> Self {
        let mut name = OsString::from(".");
        name.push(output.file_name().unwrap_or_default());
        name.push(format!(".{}.tmp", process::id()));
        Partial {
            path: output.with_file_name(name),
        }
    }

    fn rename_to(&self, output: &Path) -> io::Result<()> {
        fs::rename(&self.path, output)
    }
}

impl Drop for Partial {
    fn drop(&mut self) {
        // after a rename the file is gone and this fails
        let _ = fs::remove_file(&self.path);
    }
}

/// What `normalize` found in the text.
struct Normalized {
    /// The number of each byte in the text as it was read.
    before: [u64; 256],

    /// The number of each byte in the rewritten text.
    after: [u64; 256],

    /// The position of the first byte that is not allowed, if any.
    first_refused: Option<usize>,
}

/// Rewrite the lowercase bytes of `text` as `soft_mask` says, and count
/// its bytes. With `allowed`, also find the first byte, before the
/// rewrite, that it does not mark.
fn normalize(
    text: &mut [u8],
    soft_mask: SoftMask,
    allowed: Option<&[bool; 256]>,
) -> Normalized {
    let now = Instant::now();
    let mut table = [0u8; 256];
    for (b, to) in table.iter_mut().enumerate() {
        let b = b as u8;
        *to = match soft_mask {
            _ if !b.is_ascii_lowercase() => b,
            SoftMask::Fold => b.to_ascii_uppercase(),
            SoftMask::Preserve => b,
            SoftMask::Replace(with) => with,
        };
    }
    let (before, first_refused) = text
        .par_chunks_mut(CHUNK_SIZE)
        .enumerate()
        .map(|(i, chunk)| {
            let counts = count_bytes(chunk);
            let occurs = |b: usize| counts[b] > 0;
            let first_refused = allowed
                .filter(|allowed| (0..256).any(|b| occurs(b) && !allowed[b]))
                .and_then(|allowed| chunk.iter().position(|&b| !allowed[b as usize]))
                .map(|at| i * CHUNK_SIZE + at);

            // skip a chunk with no byte that the soft mask rewrites
            if (0..256).any(|b| occurs(b) && table[b] != b as u8) {
                for b in chunk {
                    *b = table[*b as usize];
                }
            }
            (counts, first_refused)
        })
        .reduce(
            || ([0; 256], None),
            |(mut total, first), (counts, other)| {
                for (total, count) in total.iter_mut().zip(counts) {
                    *total += count;
                }
                // min would put None first
                let first = match (first, other) {
                    (Some(a), Some(b)) => Some(a.min(b)),
                    (a, b) => a.or(b),
                };
                (total, first)
            },
        );
    let mut after = [0; 256];
    for (b, count) in before.iter().enumerate() {
        after[table[b] as usize] += count;
    }
    info!("Normalized the text in {:?}", now.elapsed());
    Normalized {
        before,
        after,
        first_refused,
    }
}

/// The number of each byte in `chunk`.
//
// four tables, so that the adds for a run of one byte need not wait on
// one another
fn count_bytes(chunk: &[u8]) -> [u64; 256] {
    let mut tables = [[0u64; 256]; 4];
    let mut quads = chunk.chunks_exact(4);
    for quad in &mut quads {
        tables[0][quad[0] as usize] += 1;
        tables[1][quad[1] as usize] += 1;
        tables[2][quad[2] as usize] += 1;
        tables[3][quad[3] as usize] += 1;
    }
    for &b in quads.remainder() {
        tables[0][b as usize] += 1;
    }
    let mut counts = [0; 256];
    for table in tables {
        for (total, count) in counts.iter_mut().zip(table) {
            *total += count;
        }
    }
    counts
}

/// The bytes with a nonzero count in `counts` that `wanted` picks, each
/// with its count.
fn present(counts: &[u64; 256], wanted: impl Fn(u8) -> bool) -> Vec<(u8, u64)> {
    (0..=255u8)
        .map(|b| (b, counts[b as usize]))
        .filter(|&(b, count)| count > 0 && wanted(b))
        .collect()
}

/// Check the rules of [`SuffixArrayBuilder::from_data`]. A text read by
/// [`SuffixArrayBuilder::from_sequence_file`] follows them already.
fn check_data(text: &[u8], sequences: &[(usize, String)]) -> Result<(), BuildError> {
    let broken = |reason: String| Err(BuildError::Data { reason });
    if text.last() != Some(&SENTINEL_CHARACTER) {
        return broken("the text does not end in the sentinel '$'".to_string());
    }
    match sequences.first() {
        None => return broken("no sequence is given".to_string()),
        Some((0, _)) => {}
        Some((start, name)) => {
            return broken(format!(
                "the first sequence, '{name}', starts at {start}, not at 0"
            ));
        }
    }
    let delimiter = delimiter(text, sequences);
    for pair in sequences.windows(2) {
        let ((before, _), (start, name)) = (&pair[0], &pair[1]);
        if start <= before {
            return broken(format!(
                "sequence '{name}' starts at {start}, which is not after \
                 the start of the sequence before it, {before}"
            ));
        }
        if *start >= text.len() {
            return broken(format!(
                "sequence '{name}' starts at {start}, past the end of the \
                 text, which holds {} bytes",
                text.len()
            ));
        }
        let joined = text[start - 1];
        if Some(joined) != delimiter {
            return broken(format!(
                "the byte before sequence '{name}' is {}, and the byte \
                 before the second sequence is {}; one delimiter must \
                 join all the sequences",
                show_byte(joined),
                delimiter.map_or_else(String::new, show_byte)
            ));
        }
    }
    Ok(())
}

/// The byte between the first two sequences of `text`, if it has two.
fn delimiter(text: &[u8], sequences: &[(usize, String)]) -> Option<u8> {
    let (start, _) = sequences.get(1)?;
    text.get(start.checked_sub(1)?).copied()
}

/// The bytes a text may hold: `codes` in either case, the sentinel and
/// `delimiter`.
fn allowed_table(codes: &[u8], delimiter: Option<u8>) -> [bool; 256] {
    let mut allowed = [false; 256];
    for &b in codes {
        allowed[b as usize] = true;
        allowed[b.to_ascii_lowercase() as usize] = true;
    }
    allowed[SENTINEL_CHARACTER as usize] = true;
    if let Some(delimiter) = delimiter {
        allowed[delimiter as usize] = true;
    }
    allowed
}

/// The name of the sequence that holds position `at` of the text, and the
/// position within that sequence, from 1.
fn record_at(sequences: &[(usize, String)], at: usize) -> (String, usize) {
    let after = sequences.partition_point(|(start, _)| *start <= at);
    match after.checked_sub(1).and_then(|i| sequences.get(i)) {
        Some((start, name)) => (name.clone(), at - start + 1),
        None => (String::new(), at + 1),
    }
}

/// The number of bits for each character of a text with `distinct`
/// distinct bytes.
fn bits_per_char(distinct: usize) -> u32 {
    distinct.next_power_of_two().trailing_zeros().max(1)
}

/// The rare bytes of a text with these byte `counts`, each with its
/// count, and the bits per character of the text without them. `None`
/// unless the text would take fewer bits per character without them.
///
/// A byte is rare when it makes up fewer than 1 in `RARE_ONE_IN` of the
/// text, and the sentinel and `delimiter` are never rare.
//
// a text shorter than RARE_ONE_IN bytes has no rare bytes, so a small
// input is never reported
fn rare_bytes(
    counts: &[u64; 256],
    delimiter: Option<u8>,
) -> Option<(Vec<(u8, u64)>, u32)> {
    let total: u64 = counts.iter().sum();
    let rare = present(counts, |b| {
        let count = counts[b as usize] as u128;
        b != SENTINEL_CHARACTER
            && Some(b) != delimiter
            && count * (RARE_ONE_IN as u128) < total as u128
    });
    let distinct = present(counts, |_| true).len();
    let bits = bits_per_char(distinct - rare.len());
    (bits < bits_per_char(distinct)).then_some((rare, bits))
}

/// A warning that `text` takes more bits per character because of rare
/// bytes, if it does: see `rare_bytes`. `counts` are the byte counts of
/// `text`.
fn rare_warning(
    text: &[u8],
    sequences: &[(usize, String)],
    counts: &[u64; 256],
    delimiter: Option<u8>,
) -> Option<String> {
    let (rare, fewer_bits) = rare_bytes(counts, delimiter)?;
    let bits = bits_per_char(present(counts, |_| true).len());
    let mut is_rare = [false; 256];
    for &(b, _) in &rare {
        is_rare[b as usize] = true;
    }
    // a second pass over the text, taken only when there is a warning
    let first = text
        .par_iter()
        // with no minimum length, rayon splits the text
        // down to single bytes. the nested jobs overflowed
        // a 256 KiB worker stack in a debug build at 64
        // threads.
        .with_min_len(PAR_GRAIN_SIZE)
        .position_first(|&b| is_rare[b as usize])
        .map(|at| {
            let (record, position) = record_at(sequences, at);
            format!("; the first is at position {position} of record '{record}'")
        })
        .unwrap_or_default();
    Some(format!(
        "the text has rare characters, so each character takes {bits} bits \
         instead of {fewer_bits} and a key covers {} characters instead of {}; \
         the build will be slower. They are: {}{first}. Each is fewer than 1 \
         in {RARE_ONE_IN} of the text; check the sequence file.",
        64 / bits,
        64 / fewer_bits,
        show_counts(&rare),
    ))
}

/// The first bytes of the suffixes that are indexed: `starts` and the
/// sentinel, or every byte when `starts` is `None`.
fn keep_table(starts: Option<&[u8]>) -> [bool; 256] {
    let Some(starts) = starts else {
        return [true; 256];
    };
    let mut keep = [false; 256];
    for &c in starts {
        keep[c as usize] = true;
    }
    keep[SENTINEL_CHARACTER as usize] = true;
    keep
}

/// The text and sequences read from a FASTA file.
struct SequenceFileData {
    /// The sequences joined by the delimiter, ending in the sentinel.
    seq: Vec<u8>,

    /// The start of each sequence in `seq`.
    start_positions: Vec<usize>,

    /// The name of each sequence.
    sequence_names: Vec<String>,
}

/// The groups of records that each thread's share of the input is cut into.
const GROUPS_PER_THREAD: usize = 16;

/// Read the sequences in the FASTA file at `path`, joined by
/// `sequence_delimiter`.
fn read_sequence_file(
    path: &Path,
    sequence_delimiter: u8,
) -> Result<SequenceFileData, BuildError> {
    let input_error =
        |source: Box<dyn std::error::Error + Send + Sync>| BuildError::Input {
            path: path.to_path_buf(),
            source,
        };
    let threads = rayon::current_num_threads();
    let framed = Framed::builder(path, Format::Fasta)
        .threads(threads)
        .names()
        .lengths()
        .open()
        .map_err(|e| input_error(e.into()))?;
    if framed.is_empty() {
        return Err(input_error("the input has no records".into()));
    }

    let index = framed.index();
    let lens = index.lengths().expect("the builder was asked for lengths");

    let sequence_names: Vec<String> = (0..framed.len())
        .into_par_iter()
        .map(|n| match index.name(n) {
            Ok(Some(name)) if !name.is_empty() => {
                String::from_utf8_lossy(&name).into_owned()
            }
            // a record without a name takes its 1-based number
            _ => (n + 1).to_string(),
        })
        .collect();

    let mut start_positions = Vec::with_capacity(lens.len());
    let mut total = 0;
    for len in lens {
        start_positions.push(total);
        total += *len as usize + 1;
    }

    // zeroed, so the allocator hands back fresh pages
    // that nothing has touched (glibc does for an
    // allocation this large). the copy tasks below then
    // fault the pages in on every thread, after the
    // huge-page advice. a fill with the delimiter here
    // took about 1.3 s on one thread for a 3 GB genome
    let mut seq = vec![0u8; total];
    // the sort and the gather read the text at scattered
    // positions, which miss the TLB less on huge pages
    advise_huge_pages(&mut seq);
    seq[total - 1] = SENTINEL_CHARACTER;

    let group = framed.len().div_ceil(threads * GROUPS_PER_THREAD).max(1);
    let mut parts = Vec::new();
    let mut rest = &mut seq[..];
    for first in (0..framed.len()).step_by(group).rev() {
        let (head, part) = rest.split_at_mut(start_positions[first]);
        parts.push((first..(first + group).min(framed.len()), part));
        rest = head;
    }

    parts.into_par_iter().try_for_each(|(records, part)| {
        let base = start_positions[records.start];
        let end_of = |n: usize| start_positions[n] - base + lens[n] as usize;
        // the slot after the last record holds the sentinel
        for n in records.clone().filter(|&n| n + 1 < framed.len()) {
            part[end_of(n)] = sequence_delimiter;
        }

        let mut record = records.start;
        let mut reader = framed.block_reader(records);
        let mut at = 0;
        let mut in_header = true;

        while let Some(piece) =
            reader.next_piece().map_err(|e| input_error(e.into()))?
        {
            if piece.record() != record {
                debug_assert_eq!(at, end_of(record), "record {record}");
                record = piece.record();
                at = start_positions[record] - base;
                in_header = true;
            }

            let mut bytes = piece.bytes();
            if in_header {
                let Some(i) = memchr::memchr(b'\n', bytes) else {
                    continue;
                };
                bytes = &bytes[i + 1..];
                in_header = false;
            }

            // libsail's length leaves out every ASCII
            // whitespace byte, and so does this copy. it
            // splits a block with no space, tab or form feed
            // at line breaks found with memchr2, as libsail's
            // residue_runs does.
            for block in bytes.chunks(4096) {
                let mut copy = |run: &[u8]| {
                    part[at..at + run.len()].copy_from_slice(run);
                    at += run.len();
                };
                if memchr::memchr3(b' ', b'\t', b'\x0c', block).is_none() {
                    let mut from = 0;
                    for end in memchr::memchr2_iter(b'\n', b'\r', block) {
                        copy(&block[from..end]);
                        from = end + 1;
                    }
                    copy(&block[from..]);
                } else {
                    block.split(u8::is_ascii_whitespace).for_each(copy);
                }
            }
        }
        debug_assert_eq!(at, end_of(record), "record {record}");

        Ok::<_, BuildError>(())
    })?;

    Ok(SequenceFileData {
        seq,
        start_positions,
        sequence_names,
    })
}

/// Ask the kernel to back `buf` with huge pages.
#[cfg(target_os = "linux")]
fn advise_huge_pages(buf: &mut [u8]) {
    // madvise takes a page-aligned start, and the
    // allocator only promises the alignment of a u8
    const PAGE: usize = 4096;
    let start = (buf.as_ptr() as usize).next_multiple_of(PAGE);
    let end = (buf.as_ptr() as usize + buf.len()) & !(PAGE - 1);
    if end > start {
        // SAFETY: the range lies inside the allocation.
        //         MADV_HUGEPAGE changes which pages back
        //         it, not what they hold
        //
        // the result is ignored: a kernel built without
        // transparent huge pages refuses the advice, and
        // the buffer then stays on 4 KB pages
        unsafe {
            libc::madvise(start as *mut libc::c_void, end - start, libc::MADV_HUGEPAGE)
        };
    }
}

#[cfg(not(target_os = "linux"))]
fn advise_huge_pages(_buf: &mut [u8]) {}

/// The suffixes one task of a pass over the text takes.
const CHUNK_SIZE: usize = 1 << 19;

/// The number of bits in a bucket number for a text of `len` bytes.
//
// when the build wrote each bucket to a file, 16 bits
// kept the number of files manageable. the build no
// longer writes buckets to files. we can now tune the
// width.
//
// a wider bucket number spreads the suffixes over more
// buckets. the average bucket then holds fewer suffixes.
// smaller buckets are usually easier to balance across
// the threads of the sort.
//
// each thread keeps a histogram with one counter per
// bucket number. on a small text, most counters stay
// empty, and the histograms can cost more than the
// sort. so the width gives about one bucket number for
// every 512 bytes of text, from 16 bits to 22 bits:
//
//   bits = log2(len) - 9, rounded down
//
// in a round on hg38 and hs1 at 48 threads, 24-bit
// buckets were no faster than 22-bit buckets. the count
// and gather passes took 0.2 to 0.9 s longer at 24 bits.
fn bucket_bits(len: usize) -> u32 {
    let bits = len.max(1).ilog2().saturating_sub(9);
    bits.clamp(MIN_BUCKET_BITS, MAX_BUCKET_BITS)
}

/// The fewest bits in a bucket number.
const MIN_BUCKET_BITS: u32 = 16;

/// The most bits in a bucket number.
const MAX_BUCKET_BITS: u32 = 22;

/// The number of buckets each task adds up when the
/// histograms are summed.
const SUM_CHUNK: usize = 1 << 14;

/// The most entries that one thread sorts or orders before the work
/// splits across threads.
//
// TODO: nobody recorded why 8,192. merge_sort used it
// first, for its nested join.
const PAR_GRAIN_SIZE: usize = 1 << 13;

/// The maximum number of windows that a mask can contain.
const MAX_WINDOWS: usize = 4;

/// How the characters of one text become ranks, and how ranks pack into
/// a 64-bit key.
#[derive(Clone, Copy)]
pub(super) struct Packing {
    /// For each byte value, the position of that byte in increasing order
    /// among the bytes of the text.
    rank: [u8; 256],

    /// The number of bits for each character in a key.
    //
    //   ceil(log2(number of distinct bytes))
    //
    // at least 1, because a text of one record with no bases is only
    // the sentinel, and 0 bits would make chars_per_key divide by 0
    bits_per_char: u32,

    /// The number of characters in a key.
    //
    //   64 / bits_per_char, rounded down
    chars_per_key: usize,

    /// The number of characters in a bucket number. These characters are
    /// the first characters of the key.
    //
    //   bucket_bits / bits_per_char, rounded down
    chars_per_bucket: usize,

    /// The number of low bits in a key that do not contain a character.
    //
    //   64 - bits_per_char * chars_per_key
    key_pad_bits: u32,
}

impl Packing {
    /// The packing for a text whose bytes `occupancy` marks, with
    /// bucket numbers of at most `bucket_bits` bits.
    pub(super) fn from_occupancy(occupancy: [bool; 256], bucket_bits: u32) -> Self {
        let mut rank = [0u8; 256];
        let mut distinct: usize = 0;
        for (c, &seen) in occupancy.iter().enumerate() {
            if seen {
                rank[c] = distinct as u8;
                distinct += 1;
            }
        }
        let bits_per_char = bits_per_char(distinct);
        let chars_per_key = 64 / bits_per_char as usize;
        let chars_per_bucket = (bucket_bits / bits_per_char) as usize;
        let key_pad_bits = 64 - bits_per_char * chars_per_key as u32;
        info!(
            "{distinct} distinct bytes at {bits_per_char} bits: \
             {chars_per_key}-character keys, {chars_per_bucket}-character buckets"
        );
        Self {
            rank,
            bits_per_char,
            chars_per_key,
            chars_per_bucket,
            key_pad_bits,
        }
    }

    /// The number of distinct bucket numbers.
    pub(super) fn num_buckets(&self) -> usize {
        1 << (self.bits_per_char * self.chars_per_bucket as u32)
    }

    /// The bucket number of a suffix with the key `key`. The bucket number
    /// is the first `chars_per_bucket` characters of the key.
    #[inline(always)]
    pub(super) fn bucket(&self, key: u64) -> usize {
        (key >> (64 - self.bits_per_char * self.chars_per_bucket as u32)) as usize
    }

    /// The number of characters at the start of the unequal keys `a` and
    /// `b` that are the same.
    #[inline(always)]
    pub(super) fn shared_chars(&self, a: u64, b: u64) -> usize {
        ((a ^ b).leading_zeros() / self.bits_per_char) as usize
    }

    /// The key of the suffix at `i`. The key contains the first
    /// `chars_per_key` characters of the suffix.
    pub(super) fn key_at(&self, text: &[u8], i: usize) -> u64 {
        // the ranks go in from the top bit down, so keys compare as the
        // characters do. for protein, with 5 bits per character and 12
        // characters per key:
        //
        //   bits  63-59  58-54  ...  8-4  3-0
        //         c0     c1     ...  c11  pad
        let mut key = 0u64;
        for j in 0..self.chars_per_key {
            // a character past the end of the text ranks 0, so the key
            // of a short suffix still has chars_per_key characters
            let rank = text.get(i + j).map_or(0, |&c| self.rank[c as usize] as u64);
            key = (key << self.bits_per_char) | rank;
        }
        key << self.key_pad_bits
    }

    /// The key of the suffix at `i + 1`, from the key `key` of the suffix
    /// at `i`. The first character moves out at the top. The character
    /// at `i + chars_per_key` comes in at the bottom.
    #[inline(always)]
    pub(super) fn roll(&self, text: &[u8], i: usize, key: u64) -> u64 {
        let incoming = text
            .get(i + self.chars_per_key)
            .map_or(0, |&c| self.rank[c as usize] as u64);
        (key << self.bits_per_char) | (incoming << self.key_pad_bits)
    }
}

/// How one build makes the key of each suffix.
pub(super) trait KeyScheme: Sync {
    /// What a scan holds at one suffix: enough to give the key of that
    /// suffix and to step to the next suffix cheaply.
    type RollingKeyState: Copy;

    /// The packing that the keys of this scheme use.
    fn packing(&self) -> &Packing;

    /// The rolling key state of the suffix at `i`.
    fn start(&self, text: &[u8], i: usize) -> Self::RollingKeyState;

    /// Step `state` from the suffix at `i` to the suffix at `i + 1`.
    fn advance(&self, text: &[u8], i: usize, state: &mut Self::RollingKeyState);

    /// The key of the suffix that `state` is at.
    fn key(&self, state: &Self::RollingKeyState) -> u64;

    /// Order a run of suffixes with equal keys, and give each suffix after
    /// the first its LCP with the one before it.
    fn order_ties<W: Int>(
        &self,
        text: &[u8],
        sa: &mut [W],
        lcp: &mut [W],
        lcp_cache: &ThreadLocal<RefCell<LcpCache>>,
    );

    /// The LCP of the suffixes at `a` and `b`.
    fn lcp(&self, text: &[u8], a: usize, b: usize) -> usize;

    /// The number of key characters of the suffix at `i` that fall inside
    /// a text of length `text_len`.
    fn key_chars(&self, text_len: usize, i: usize) -> usize;
}

/// The keys of a build without a seed mask. The key of a suffix contains
/// its first `chars_per_key` characters.
pub(super) struct UnmaskedKeys {
    pub(super) packing: Packing,
}

impl KeyScheme for UnmaskedKeys {
    type RollingKeyState = u64;

    fn packing(&self) -> &Packing {
        &self.packing
    }

    #[inline(always)]
    fn start(&self, text: &[u8], i: usize) -> u64 {
        self.packing.key_at(text, i)
    }

    #[inline(always)]
    fn advance(&self, text: &[u8], i: usize, key: &mut u64) {
        *key = self.packing.roll(text, i, *key);
    }

    #[inline(always)]
    fn key(&self, key: &u64) -> u64 {
        *key
    }

    fn order_ties<W: Int>(
        &self,
        text: &[u8],
        sa: &mut [W],
        lcp: &mut [W],
        lcp_cache: &ThreadLocal<RefCell<LcpCache>>,
    ) {
        merge_sort(
            text,
            &mut sa.to_vec(),
            &mut lcp.to_vec(),
            sa,
            lcp,
            lcp_cache,
        );
    }

    fn lcp(&self, text: &[u8], a: usize, b: usize) -> usize {
        find_lcp(text, a, b, text.len(), 0, None)
    }

    #[inline(always)]
    fn key_chars(&self, text_len: usize, i: usize) -> usize {
        text_len - i
    }
}

/// The keys of a build with a seed mask. The key of a suffix contains the
/// characters at the care positions of the mask.
pub(super) struct MaskedKeys {
    packing: Packing,

    /// The care positions of the mask, in increasing order.
    positions: Vec<usize>,

    /// The number of windows that contain the mask.
    //
    //   ceil((last care position + 1) / chars_per_key)
    windows: usize,

    /// For each window, a bit mask with a 1 at each bit of each care
    /// position.
    //
    // care position p is character p % chars_per_key of window
    // p / chars_per_key
    care_bits: [u64; MAX_WINDOWS],

    /// For each window, the number of care-position bits in the windows
    /// after it.
    //
    //   window_offset[w] = sum of care_bits[v].count_ones() for v > w
    //
    // masked_key moves the care positions of window w up by this number,
    // then moves the full key up by pad_bits. the care positions of
    // window 0 are at the top of the masked key
    window_offset: [u32; MAX_WINDOWS],

    /// The number of low bits in a masked key that do not contain a
    /// character.
    //
    //   64 - bits_per_char * (number of care positions)
    pad_bits: u32,

    /// Whether the CPU has BMI2, so that `key` can use pext.
    bmi2: bool,
}

impl MaskedKeys {
    /// The keys for `mask`. The result is an error if a key cannot hold
    /// the mask.
    pub(super) fn new(packing: Packing, mask: &SeedMask) -> Result<Self, BuildError> {
        let positions = mask.positions();

        // a key holds every care position of a mask, so the sort by key
        // is the whole sort under one; a longer mask is refused, as is
        // one spanning more windows than the scan rolls
        let max_weight = packing.chars_per_key;
        let max_span = MAX_WINDOWS * packing.chars_per_key;
        if positions.len() > max_weight || mask.len() > max_span {
            return Err(BuildError::MaskLength {
                max_weight,
                max_span,
            });
        }

        let windows = mask.len().div_ceil(packing.chars_per_key);
        let char_ones = (1u64 << packing.bits_per_char) - 1;
        let mut care_bits = [0; MAX_WINDOWS];
        for &p in positions {
            let (window, j) = (p / packing.chars_per_key, p % packing.chars_per_key);
            care_bits[window] |=
                char_ones << (64 - packing.bits_per_char * (j as u32 + 1));
        }
        let mut window_offset = [0; MAX_WINDOWS];
        let mut offset = 0;
        for window in (0..windows).rev() {
            window_offset[window] = offset;
            offset += care_bits[window].count_ones();
        }
        Ok(Self {
            packing,
            positions: positions.to_vec(),
            windows,
            care_bits,
            window_offset,
            pad_bits: 64 - packing.bits_per_char * positions.len() as u32,
            bmi2: has_bmi2(),
        })
    }

    /// The masked key of the suffix with the windows `windows`. The masked
    /// key contains the characters at the care positions, in order, from
    /// the top bit.
    #[inline(always)]
    fn masked_key(&self, windows: &[u64; MAX_WINDOWS]) -> u64 {
        let bits_per_char = self.packing.bits_per_char;
        let mut key = 0;
        let per_window = self.care_bits.iter().zip(&self.window_offset);
        for (&window, (&care_bits, &offset)) in
            windows.iter().zip(per_window).take(self.windows)
        {
            let mut chars = 0;
            let mut care = care_bits;
            while care != 0 {
                let top_zeros = care.leading_zeros();
                let char_low = 64 - top_zeros - bits_per_char;
                chars = (chars << bits_per_char)
                    | ((window >> char_low) & ((1 << bits_per_char) - 1));
                care &= !(((1u64 << bits_per_char) - 1) << char_low);
            }
            key |= chars << offset;
        }
        key << self.pad_bits
    }

    /// `masked_key` by pext.
    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "bmi2")]
    #[inline]
    fn masked_key_pext(&self, windows: &[u64; MAX_WINDOWS]) -> u64 {
        let mut key = 0;
        let per_window = self.care_bits.iter().zip(&self.window_offset);
        for (&window, (&care_bits, &offset)) in
            windows.iter().zip(per_window).take(self.windows)
        {
            key |= std::arch::x86_64::_pext_u64(window, care_bits) << offset;
        }
        key << self.pad_bits
    }
}

impl KeyScheme for MaskedKeys {
    /// The windows of the suffix. Window `w` is the key of the suffix that
    /// starts `w * chars_per_key` characters later.
    type RollingKeyState = [u64; MAX_WINDOWS];

    fn packing(&self) -> &Packing {
        &self.packing
    }

    #[inline(always)]
    fn start(&self, text: &[u8], i: usize) -> [u64; MAX_WINDOWS] {
        let mut windows = [0; MAX_WINDOWS];
        for (w, window) in windows.iter_mut().enumerate().take(self.windows) {
            *window = self
                .packing
                .key_at(text, i + w * self.packing.chars_per_key);
        }
        windows
    }

    #[inline(always)]
    fn advance(&self, text: &[u8], i: usize, windows: &mut [u64; MAX_WINDOWS]) {
        for (w, window) in windows.iter_mut().enumerate().take(self.windows) {
            *window =
                self.packing
                    .roll(text, i + w * self.packing.chars_per_key, *window);
        }
    }

    #[inline(always)]
    fn key(&self, windows: &[u64; MAX_WINDOWS]) -> u64 {
        #[cfg(target_arch = "x86_64")]
        if self.bmi2 {
            // SAFETY: new sets bmi2 from has_bmi2
            return unsafe { self.masked_key_pext(windows) };
        }
        self.masked_key(windows)
    }

    fn order_ties<W: Int>(
        &self,
        text: &[u8],
        sa: &mut [W],
        lcp: &mut [W],
        _lcp_cache: &ThreadLocal<RefCell<LcpCache>>,
    ) {
        // equal masked keys agree at every care position, so the run goes
        // shortest first, and the LCP is the care positions that fit in
        // the shorter suffix
        sa.sort_unstable_by(|a, b| b.cmp(a));
        for k in 1..sa.len() {
            lcp[k] = W::from_usize(self.key_chars(text.len(), sa[k - 1].to_usize()));
        }
    }

    fn lcp(&self, text: &[u8], a: usize, b: usize) -> usize {
        masked_lcp(&text[a..], &text[b..], &self.positions)
    }

    #[inline(always)]
    fn key_chars(&self, text_len: usize, i: usize) -> usize {
        let last = self.positions[self.positions.len() - 1];
        if i + last < text_len {
            self.positions.len()
        } else {
            self.positions.partition_point(|&p| i + p < text_len)
        }
    }
}

/// Whether the CPU has bmi2, for pext.
fn has_bmi2() -> bool {
    #[cfg(target_arch = "x86_64")]
    {
        is_x86_feature_detected!("bmi2")
    }
    #[cfg(not(target_arch = "x86_64"))]
    false
}

/// Count the suffixes of `positions` whose first byte `keep` marks into
/// `counts` by bucket.
#[inline(always)]
fn count_chunk<W: Int, S: KeyScheme>(
    text: &[u8],
    keep: &[bool; 256],
    scheme: &S,
    positions: Range<usize>,
    counts: &mut [W],
) {
    let packing = scheme.packing();
    let one = W::from_usize(1);
    let mut state = scheme.start(text, positions.start);
    for i in positions {
        if keep[text[i] as usize] {
            let count = &mut counts[packing.bucket(scheme.key(&state))];
            *count = *count + one;
        }
        scheme.advance(text, i, &mut state);
    }
}

/// `count_chunk`, compiled with BMI2.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "bmi2")]
fn count_chunk_bmi2<W: Int, S: KeyScheme>(
    text: &[u8],
    keep: &[bool; 256],
    scheme: &S,
    positions: Range<usize>,
    counts: &mut [W],
) {
    count_chunk(text, keep, scheme, positions, counts)
}

/// Gather the suffixes of `positions` whose first byte `keep` marks and
/// whose bucket is within `width` of `lo`, with their keys, into
/// `suffixes` and `keys`. The result is the number gathered.
#[allow(clippy::too_many_arguments)]
#[inline(always)]
fn gather_chunk<W: Int, S: KeyScheme>(
    text: &[u8],
    keep: &[bool; 256],
    scheme: &S,
    positions: Range<usize>,
    lo: usize,
    width: usize,
    suffixes: &mut [W],
    keys: &mut [u64],
) -> usize {
    let packing = scheme.packing();
    let mut state = scheme.start(text, positions.start);
    let mut n = 0;
    for i in positions {
        let key = scheme.key(&state);
        let bucket = packing.bucket(key);
        // with wrapping_sub, one unsigned compare tests
        // lo <= bucket < lo + width. that test gives the
        // same answer for most suffixes in any partition.
        // with two compares, lo <= bucket was true for
        // about half the suffixes in the middle partitions.
        // the scan ran three times slower there.
        if keep[text[i] as usize] && bucket.wrapping_sub(lo) < width {
            suffixes[n] = W::from_usize(i);
            keys[n] = key;
            n += 1;
        }
        scheme.advance(text, i, &mut state);
    }
    n
}

/// `gather_chunk`, compiled with BMI2.
#[cfg(target_arch = "x86_64")]
#[allow(clippy::too_many_arguments)]
#[target_feature(enable = "bmi2")]
fn gather_chunk_bmi2<W: Int, S: KeyScheme>(
    text: &[u8],
    keep: &[bool; 256],
    scheme: &S,
    positions: Range<usize>,
    lo: usize,
    width: usize,
    suffixes: &mut [W],
    keys: &mut [u64],
) -> usize {
    gather_chunk(text, keep, scheme, positions, lo, width, suffixes, keys)
}

/// Split the buckets into partitions of at most `max_suffixes` suffixes.
/// When one bucket holds more than `max_suffixes` suffixes, that bucket
/// becomes a whole partition.
fn partitions(ranges: &[Range<usize>], max_suffixes: usize) -> Vec<Range<usize>> {
    let mut partitions = vec![];
    let mut first = 0;
    let mut taken = 0;
    for (i, range) in ranges.iter().enumerate() {
        if taken > 0 && taken + range.len() > max_suffixes {
            partitions.push(first..i);
            first = i;
            taken = 0;
        }
        taken += range.len();
    }
    if first < ranges.len() {
        partitions.push(first..ranges.len());
    }
    partitions
}

/// The suffixes and keys that every partition gathers into.
struct GatherBuffer<W> {
    suffixes: Vec<W>,
    keys: Vec<u64>,
}

impl<W: Int> GatherBuffer<W> {
    /// A buffer of `len` suffixes and keys.
    fn new(len: usize) -> Self {
        GatherBuffer {
            suffixes: vec![W::default(); len],
            keys: vec![0; len],
        }
    }

    /// Lay out buckets of `lens` suffixes each, back to back from the
    /// buffer's start, for threads to fill at once.
    ///
    /// # Panics
    ///
    /// If the buckets do not fit in the buffer.
    fn slots(&mut self, lens: impl IntoIterator<Item = usize>) -> BucketSlots<'_, W> {
        let mut bounds = vec![0];
        let mut end = 0usize;
        for len in lens {
            end = end
                .checked_add(len)
                .filter(|&end| end <= self.suffixes.len())
                .expect("the buckets fit in the buffer");
            bounds.push(end);
        }
        let cursors = bounds[..bounds.len() - 1]
            .iter()
            .map(|&start| AtomicUsize::new(start))
            .collect();
        BucketSlots {
            suffixes: self.suffixes.as_mut_ptr(),
            keys: self.keys.as_mut_ptr(),
            bounds,
            cursors,
            _buffer: PhantomData,
        }
    }
}

/// A gather buffer laid out in buckets, which threads fill through
/// [`BucketSlots::put`].
struct BucketSlots<'a, W> {
    suffixes: *mut W,
    keys: *mut u64,

    /// The offsets that start each bucket, then the end of the last.
    bounds: Vec<usize>,

    /// The next free slot in each bucket.
    cursors: Vec<AtomicUsize>,
    _buffer: PhantomData<&'a mut GatherBuffer<W>>,
}

// SAFETY: put writes only the slots it claims from a cursor, which no
// other put claims, and nothing reads the buffer until into_buckets
// takes the slots by value
unsafe impl<W: Send> Sync for BucketSlots<'_, W> {}

impl<'a, W: Int> BucketSlots<'a, W> {
    /// Copy `suffixes` and `keys` into the next free slots of bucket
    /// `bucket`.
    ///
    /// # Panics
    ///
    /// If `suffixes` and `keys` differ in length, or the bucket has
    /// fewer free slots than they hold.
    fn put(&self, bucket: usize, suffixes: &[W], keys: &[u64]) {
        assert_eq!(suffixes.len(), keys.len());
        let len = suffixes.len();
        let end = self.bounds[bucket + 1];

        // a compare and swap rather than fetch_add, so a cursor never
        // moves past its bucket's end and cannot wrap around to slots
        // another put has claimed
        let at = self.cursors[bucket]
            .fetch_update(Relaxed, Relaxed, |at| {
                at.checked_add(len).filter(|&next| next <= end)
            })
            .unwrap_or_else(|_| {
                panic!("bucket {bucket} has no room for {len} more suffixes")
            });

        // SAFETY: at..at + len lies inside the bucket, which lies inside
        // the buffer, and the cursor has given these slots to no other put
        unsafe {
            ptr::copy_nonoverlapping(suffixes.as_ptr(), self.suffixes.add(at), len);
            ptr::copy_nonoverlapping(keys.as_ptr(), self.keys.add(at), len);
        }
    }

    /// The suffixes and keys of each bucket.
    ///
    /// # Panics
    ///
    /// If a bucket is not full.
    fn into_buckets(self) -> Vec<(&'a [W], &'a [u64])> {
        self.bounds
            .windows(2)
            .zip(&self.cursors)
            .enumerate()
            .map(|(bucket, (bounds, cursor))| {
                let (start, end) = (bounds[0], bounds[1]);
                assert_eq!(cursor.load(Relaxed), end, "bucket {bucket} is not full");

                // SAFETY: start..end lies inside the buffer, which the
                // slots borrow for 'a, and with self taken by value no
                // put can write it again
                unsafe {
                    (
                        slice::from_raw_parts(self.suffixes.add(start), end - start),
                        slice::from_raw_parts(self.keys.add(start), end - start),
                    )
                }
            })
            .collect()
    }
}

/// `values` in the order of `key(i)` for each index `i`, every key
/// below `num_keys`, and where each key's run starts, with one more
/// entry for the end.
pub(super) fn counting_sort<T: Copy + Default>(
    values: &[T],
    num_keys: usize,
    key: impl Fn(usize) -> usize,
) -> (Vec<T>, Vec<usize>) {
    let mut starts = vec![0; num_keys + 1];
    for i in 0..values.len() {
        starts[key(i) + 1] += 1;
    }
    for k in 0..num_keys {
        starts[k + 1] += starts[k];
    }
    let mut next = starts.clone();
    let mut ordered = vec![T::default(); values.len()];
    for (i, &value) in values.iter().enumerate() {
        let slot = &mut next[key(i)];
        ordered[*slot] = value;
        *slot += 1;
    }
    (ordered, starts)
}

/// Sort a bucket's suffixes by `keys`. When keys are equal, the
/// suffixes are sorted by `scheme`. The sorted suffixes and LCP values
/// are returned.
fn sort_bucket<W: Int, S: KeyScheme>(
    text: &[u8],
    scheme: &S,
    suffixes: &[W],
    keys: &[u64],
    lcp_cache: &ThreadLocal<RefCell<LcpCache>>,
) -> (Vec<W>, Vec<W>) {
    // with_min_len keeps a short bucket on one thread. rayon's
    // sort also sorts slices of 2,000 or fewer on one thread.
    let mut keyed: Vec<(u64, W)> = keys
        .par_iter()
        .copied()
        .zip(suffixes.par_iter().copied())
        .with_min_len(PAR_GRAIN_SIZE)
        .collect();
    // par_sort_unstable_by_key divides through
    // rayon::join too, as order_runs does
    keyed.par_sort_unstable_by_key(|&(key, _)| key);
    let mut sa: Vec<W> = keyed
        .par_iter()
        .with_min_len(PAR_GRAIN_SIZE)
        .map(|&(_, suffix)| suffix)
        .collect();
    let mut lcp = vec![W::default(); sa.len()];
    order_runs(text, scheme, &keyed, &mut sa, &mut lcp, lcp_cache);
    (sa, lcp)
}

/// Order each run of equal keys in `keyed` by `scheme`, and fill `lcp`.
/// A slice longer than `PAR_GRAIN_SIZE` splits at a change of key near
/// its middle. rayon::join may order the two halves on two threads.
fn order_runs<W: Int, S: KeyScheme>(
    text: &[u8],
    scheme: &S,
    keyed: &[(u64, W)],
    sa: &mut [W],
    lcp: &mut [W],
    lcp_cache: &ThreadLocal<RefCell<LcpCache>>,
) {
    if let Some(mid) = split_point(keyed) {
        let (keyed_l, keyed_r) = keyed.split_at(mid);
        let (sa_l, sa_r) = sa.split_at_mut(mid);
        let (lcp_l, lcp_r) = lcp.split_at_mut(mid);
        // rayon::join pushes the right half onto this
        // thread's queue of jobs and orders the left half
        // here. an idle thread can steal the right half and
        // order it at the same time. if no thread is idle,
        // this thread orders the right half after the left.
        // a thief takes the oldest job in a queue, which in
        // this recursion is the largest waiting half. the
        // work of a large bucket thus moves to threads as
        // they become free.
        rayon::join(
            || order_runs(text, scheme, keyed_l, sa_l, lcp_l, lcp_cache),
            || order_runs(text, scheme, keyed_r, sa_r, lcp_r, lcp_cache),
        );
        // the right half leaves its first LCP at 0. the
        // keys differ at the split, so they give that LCP.
        lcp[mid] =
            W::from_usize(key_lcp(text.len(), scheme, keyed[mid - 1], keyed[mid]));
        return;
    }
    let mut run = 0;
    for i in 1..=keyed.len() {
        if i < keyed.len() && keyed[i].0 == keyed[run].0 {
            continue;
        }
        if i - run > 1 {
            scheme.order_ties(text, &mut sa[run..i], &mut lcp[run..i], lcp_cache);
        }
        // the LCP across unequal keys is read off the keys
        if run > 0 {
            lcp[run] =
                W::from_usize(key_lcp(text.len(), scheme, keyed[run - 1], keyed[run]));
        }
        run = i;
    }
}

/// The LCP of two suffixes with unequal keys, from the keys.
#[inline(always)]
fn key_lcp<W: Int, S: KeyScheme>(
    text_len: usize,
    scheme: &S,
    (key_a, a): (u64, W),
    (key_b, b): (u64, W),
) -> usize {
    // past the end of the text, a key holds rank 0. a real
    // character can also have rank 0. the shared count can
    // then run past the end of the shorter suffix.
    let shorter = a.to_usize().max(b.to_usize());
    let shared = scheme.packing().shared_chars(key_a, key_b);
    shared.min(scheme.key_chars(text_len, shorter))
}

/// Find a change of key near the middle of `keyed`. The result is
/// `None` when `keyed` holds `PAR_GRAIN_SIZE` or fewer entries, or
/// only one key.
fn split_point<W>(keyed: &[(u64, W)]) -> Option<usize> {
    if keyed.len() <= PAR_GRAIN_SIZE {
        return None;
    }
    let middle = keyed.len() / 2;
    let key = keyed[middle].0;
    let after = middle + keyed[middle..].partition_point(|&(k, _)| k == key);
    if after < keyed.len() {
        return Some(after);
    }
    let before = keyed[..middle].partition_point(|&(k, _)| k < key);
    (before > 0).then_some(before)
}

/// Sort the suffixes in `out` with their LCPs, using `work`, which
/// starts with the same suffixes, as scratch space.
fn merge_sort<W: Int>(
    text: &[u8],
    work_sa: &mut [W],
    work_lcp: &mut [W],
    out_sa: &mut [W],
    out_lcp: &mut [W],
    lcp_cache: &ThreadLocal<RefCell<LcpCache>>,
) {
    let n = work_sa.len();
    if n == 1 {
        out_lcp[0] = W::default();
    } else {
        let mid = n / 2;
        let (work_sa_l, work_sa_r) = work_sa.split_at_mut(mid);
        let (work_lcp_l, work_lcp_r) = work_lcp.split_at_mut(mid);
        let (out_sa_l, out_sa_r) = out_sa.split_at_mut(mid);
        let (out_lcp_l, out_lcp_r) = out_lcp.split_at_mut(mid);

        // each half is sorted into `work`, swapping the
        // roles, so the merge below reads `work`
        if mid < PAR_GRAIN_SIZE {
            merge_sort(text, out_sa_l, out_lcp_l, work_sa_l, work_lcp_l, lcp_cache);
            merge_sort(text, out_sa_r, out_lcp_r, work_sa_r, work_lcp_r, lcp_cache);
        } else {
            rayon::join(
                || {
                    merge_sort(
                        text, out_sa_l, out_lcp_l, work_sa_l, work_lcp_l, lcp_cache,
                    )
                },
                || {
                    merge_sort(
                        text, out_sa_r, out_lcp_r, work_sa_r, work_lcp_r, lcp_cache,
                    )
                },
            );
        }

        merge(
            text,
            work_sa,
            work_lcp,
            mid,
            out_sa,
            out_lcp,
            &mut lcp_cache.get_or_default().borrow_mut(),
        );
    }
}

/// Merge the sorted runs `from[..mid]` and `from[mid..]` into `into`.
fn merge<W: Int>(
    text: &[u8],
    from_sa: &mut [W],
    from_lcp: &mut [W],
    mid: usize,
    target_sa: &mut [W],
    target_lcp: &mut [W],
    lcp_cache: &mut LcpCache,
) {
    let (mut x, mut y) = from_sa.split_at_mut(mid);
    let (mut lcp_x, mut lcp_y) = from_lcp.split_at_mut(mid);
    let mut len_x = x.len();
    let mut len_y = y.len();
    // the last LCP taken from x
    let mut m = W::default();
    let mut idx_x = 0;
    let mut idx_y = 0;
    let mut idx_target = 0;

    while idx_x < len_x && idx_y < len_y {
        let l_x = lcp_x[idx_x];

        match l_x.cmp(&m) {
            Ordering::Greater => {
                target_sa[idx_target] = x[idx_x];
                target_lcp[idx_target] = l_x;
            }
            Ordering::Less => {
                target_sa[idx_target] = y[idx_y];
                target_lcp[idx_target] = m;
                m = l_x;
            }
            Ordering::Equal => {
                let shorter_suffix = max(x[idx_x], y[idx_y]);
                let max_n = W::from_usize(text.len()) - shorter_suffix;

                let context = max_n;

                // LCP(X_i, Y_j)
                let len_lcp = if m < context {
                    find_lcp(
                        text,
                        x[idx_x].to_usize(),
                        y[idx_y].to_usize(),
                        (context - m).to_usize(),
                        m.to_usize(), // skip
                        Some(lcp_cache),
                    )
                } else {
                    context.to_usize()
                };
                let len_lcp = W::from_usize(len_lcp);

                // an LCP reaching the context sorts the shorter suffix
                // first, and otherwise the byte after the LCP decides
                if len_lcp >= context {
                    target_sa[idx_target] = shorter_suffix;
                } else {
                    let cmp = text[(x[idx_x] + len_lcp).to_usize()]
                        .cmp(&text[(y[idx_y] + len_lcp).to_usize()]);

                    match cmp {
                        Ordering::Equal => {
                            target_sa[idx_target] = shorter_suffix;
                        }
                        Ordering::Less => {
                            target_sa[idx_target] = x[idx_x];
                        }
                        Ordering::Greater => {
                            target_sa[idx_target] = y[idx_y];
                        }
                    }
                }

                if target_sa[idx_target] == x[idx_x] {
                    target_lcp[idx_target] = l_x;
                } else {
                    target_lcp[idx_target] = m
                }

                m = len_lcp;
            }
        }

        if target_sa[idx_target] == x[idx_x] {
            idx_x += 1;
        } else {
            idx_y += 1;
            mem::swap(&mut x, &mut y);
            mem::swap(&mut len_x, &mut len_y);
            mem::swap(&mut lcp_x, &mut lcp_y);
            mem::swap(&mut idx_x, &mut idx_y);
        }
        idx_target += 1;
    }

    while idx_x < len_x {
        target_sa[idx_target] = x[idx_x];
        target_lcp[idx_target] = lcp_x[idx_x];
        idx_x += 1;
        idx_target += 1;
    }

    if idx_y < len_y {
        target_sa[idx_target] = y[idx_y];
        target_lcp[idx_target] = m;
        idx_y += 1;
        idx_target += 1;

        while idx_y < len_y {
            target_sa[idx_target] = y[idx_y];
            target_lcp[idx_target] = lcp_y[idx_y];
            idx_y += 1;
            idx_target += 1;
        }
    }
}

/// The LCP of the suffixes at `start1` and `start2`, which share their
/// first `skip` characters, comparing at most `len` characters.
#[inline(always)]
fn find_lcp(
    text: &[u8],
    start1: usize,
    start2: usize,
    len: usize,
    skip: usize,
    lcp_cache: Option<&mut LcpCache>,
) -> usize {
    suffix_lcp(text, start1, start2, skip, len, lcp_cache)
}

#[cfg(test)]
mod test {
    use super::{
        allowed_table, bucket_bits, counting_sort, find_lcp, keep_table, normalize,
        partitions, rare_bytes, rare_warning, read_sequence_file, GatherBuffer,
        KeyScheme, MaskedKeys, Packing, SuffixArrayBuilder, AMINO_ACID_CODES,
        MAX_BUCKET_BITS, NUCLEOTIDE_CODES, STOP_CODE,
    };
    use crate::{
        error::BuildError,
        format::{SeedMask, SoftMask},
        SuffixArray,
    };
    use pretty_assertions::assert_eq;
    use std::{io::Write, path::Path};
    use tempfile::NamedTempFile;

    type Result<T, E = Box<dyn std::error::Error>> = std::result::Result<T, E>;

    #[test]
    fn test_read_sequence_file() -> Result<()> {
        let file = Path::new("../data/inputs/2.fa");
        let sequence_delimiter = b'N';
        let res = read_sequence_file(file, sequence_delimiter);
        assert!(res.is_ok());
        let data = res.unwrap();
        assert_eq!(data.seq, b"ACGTacgtNacgtACGT$");
        assert_eq!(data.start_positions, [0, 9]);
        assert_eq!(data.sequence_names, ["ABC", "DEF"]);
        Ok(())
    }

    #[test]
    fn test_read_sequence_file_long_record() -> Result<()> {
        // the middle record is longer than the reader's 1 MiB
        // block, so it arrives in parts
        let long: Vec<u8> = b"ACGTN".iter().copied().cycle().take(3 << 20).collect();
        let mut file = NamedTempFile::new()?;
        file.write_all(b">first\nAC\nGT\n>long record\r\n")?;
        for line in long.chunks(61) {
            file.write_all(line)?;
            file.write_all(b"\r\n")?;
        }
        file.write_all(b">\nTTA\n")?;
        file.flush()?;

        let data = read_sequence_file(file.path(), b'%')?;
        let mut expected = b"ACGT%".to_vec();
        expected.extend_from_slice(&long);
        expected.extend_from_slice(b"%TTA$");
        assert!(data.seq == expected);
        assert_eq!(data.start_positions, [0, 5, 6 + long.len()]);
        assert_eq!(data.sequence_names, ["first", "long", "3"]);
        Ok(())
    }

    #[test]
    fn test_read_sequence_file_inner_whitespace() -> Result<()> {
        let mut file = NamedTempFile::new()?;
        file.write_all(b">a\nAC GT\n>b\nA\tC\x0cG T\r\n")?;
        file.flush()?;

        let data = read_sequence_file(file.path(), b'%')?;
        assert_eq!(data.seq, b"ACGT%ACGT$");
        Ok(())
    }

    #[test]
    fn test_read_sequence_file_unnamed() -> Result<()> {
        let mut file = NamedTempFile::new()?;
        file.write_all(b">\nAC\n>b\nGT\n>\nTT\n")?;
        file.flush()?;

        let data = read_sequence_file(file.path(), b'%')?;
        assert_eq!(data.sequence_names, ["1", "b", "3"]);
        Ok(())
    }

    #[test]
    fn test_read_sequence_file_empty() -> Result<()> {
        let file = NamedTempFile::new()?;
        let res = read_sequence_file(file.path(), b'%');
        assert!(matches!(res, Err(BuildError::Input { .. })));
        Ok(())
    }

    #[test]
    fn test_keep_table() {
        let kept = |starts| -> Vec<u8> {
            let keep = keep_table(starts);
            (0..=255u8).filter(|&c| keep[c as usize]).collect()
        };
        let every_byte: Vec<u8> = (0..=255).collect();
        assert_eq!(kept(Some(b"ACGT")), b"$ACGT");
        assert_eq!(kept(Some(b"")), b"$");
        assert_eq!(kept(None), every_byte);
    }

    #[test]
    fn test_normalize() {
        let cases: [(SoftMask, &[u8]); 4] = [
            (SoftMask::Fold, b"ACGT%N$"),
            (SoftMask::Preserve, b"ACgt%n$"),
            (SoftMask::Replace(b'N'), b"ACNN%N$"),
            (SoftMask::Replace(b'X'), b"ACXX%X$"),
        ];
        for (soft_mask, expected) in cases {
            let mut text = b"ACgt%n$".to_vec();
            let normalized = normalize(&mut text, soft_mask, None);
            assert_eq!(text, expected, "{soft_mask:?}");
            assert_eq!(normalized.before, counts(b"ACgt%n$"), "{soft_mask:?}");
            assert_eq!(normalized.after, counts(expected), "{soft_mask:?}");
            assert_eq!(normalized.first_refused, None);
        }
    }

    fn counts(text: &[u8]) -> [u64; 256] {
        let mut counts = [0; 256];
        for &b in text {
            counts[b as usize] += 1;
        }
        counts
    }

    #[test]
    fn normalize_finds_the_first_byte_not_allowed() {
        let mut allowed = [false; 256];
        for &b in b"ACGTacgt$" {
            allowed[b as usize] = true;
        }
        // the bytes are judged before the soft mask rewrites them, and
        // text longer than one chunk is cut into several
        let mut text = b"ACgt".repeat(300_000);
        text.push(b'$');
        let mut masked = text.clone();
        let normalized =
            normalize(&mut masked, SoftMask::Replace(b'N'), Some(&allowed));
        assert_eq!(normalized.first_refused, None);
        for at in [1_100_000, 700_003, 5] {
            text[at] = b'x';
            let normalized = normalize(&mut text, SoftMask::Preserve, Some(&allowed));
            assert_eq!(normalized.first_refused, Some(at));
        }
    }

    /// How the alphabet of a text is checked.
    #[derive(Clone, Copy, Debug)]
    enum Check {
        Default,
        Dna,
        General,
    }

    fn with_check(builder: SuffixArrayBuilder, check: Check) -> SuffixArrayBuilder {
        match check {
            Check::Default => builder,
            Check::Dna => builder.with_dna(true),
            Check::General => builder.with_general_alphabet(true),
        }
    }

    /// The error of building `text` under `check`, if it fails.
    fn build_error(
        text: &[u8],
        sequences: &[(usize, &str)],
        check: Check,
    ) -> Option<BuildError> {
        let sequences = sequences
            .iter()
            .map(|&(start, name)| (start, name.to_string()))
            .collect();
        let outfile = NamedTempFile::new().unwrap();
        with_check(SuffixArrayBuilder::new(text.to_vec(), sequences), check)
            .build_to_file(outfile.path())
            .err()
    }

    #[test]
    fn the_default_alphabet_is_the_letters_and_the_stop_code() {
        let codes = [NUCLEOTIDE_CODES, AMINO_ACID_CODES, &[STOP_CODE]].concat();
        let allowed = allowed_table(&codes, Some(b'%'));
        for b in 0..=255u8 {
            let expected = b.is_ascii_alphabetic() || b"*%$".contains(&b);
            assert_eq!(allowed[b as usize], expected, "{b:#04x}");
        }
    }

    #[test]
    fn nucleotide_and_amino_acid_codes_build_by_default() {
        let one = [(0, "one")];
        for text in [
            b"ACGTUNRYKMSWBDHV$".as_slice(),
            b"acgtunrykmswbdhv$",
            b"ACDEFGHIKLMNPQRSTVWYBZJXUO*$",
            b"acdefghiklmnpqrstvwybzjxuo*$",
        ] {
            let err = build_error(text, &one, Check::Default);
            assert!(err.is_none(), "{err:?}");
        }
        // the delimiter, whatever it is
        let two = [(0, "one"), (5, "two")];
        for check in [Check::Default, Check::Dna] {
            assert!(build_error(b"ACGT%acgt$", &two, check).is_none());
            assert!(build_error(b"ACGT|acgt$", &two, check).is_none());
        }
    }

    #[test]
    fn other_characters_are_refused_by_default() {
        let two = [(0, "one"), (5, "two")];
        for (text, refused, position) in [
            (b"ACGT%AC-T$", b'-', 3),
            (b"ACGT%ACG.$", b'.', 4),
            (b"ACGT%1CGT$", b'1', 1),
            (b"ACGT%AC T$", b' ', 3),
            (b"ACGT%AC>T$", b'>', 3),
            (b"ACGT%AC=T$", b'=', 3),
            (b"ACGT%AC_T$", b'_', 3),
            (b"ACGT%ACG\x1f$", 0x1f, 4),
            (b"ACGT%ACG\xff$", 0xff, 4),
        ] {
            for check in [Check::Default, Check::Dna] {
                match build_error(text, &two, check) {
                    Some(BuildError::Alphabet {
                        dna,
                        characters,
                        record,
                        position: found,
                    }) => {
                        assert_eq!(dna, matches!(check, Check::Dna));
                        assert_eq!(characters, [(refused, 1)]);
                        assert_eq!(record, "two");
                        assert_eq!(found, position);
                    }
                    other => panic!("{other:?}"),
                }
            }
            // and the general alphabet takes any of them
            let err = build_error(text, &two, Check::General);
            assert!(err.is_none(), "{err:?}");
        }
        let any_bytes = b"AC-T 01_=>.e*\xff\x80~\x1f$";
        assert!(build_error(any_bytes, &[(0, "one")], Check::General).is_none());
    }

    #[test]
    fn dna_refuses_amino_acid_codes() {
        let two = [(0, "one"), (5, "two")];
        match build_error(b"ACGT%AeF*$", &two, Check::Dna) {
            Some(BuildError::Alphabet {
                dna: true,
                characters,
                record,
                position: 2,
            }) => {
                assert_eq!(characters, [(b'*', 1), (b'F', 1), (b'e', 1)]);
                assert_eq!(record, "two");
            }
            other => panic!("{other:?}"),
        }
        assert!(build_error(b"ACGT%AeF*$", &two, Check::Default).is_none());
    }

    #[test]
    fn a_delimiter_below_the_sentinel_is_refused() {
        let two = [(0, "one"), (5, "two")];
        for check in [Check::Default, Check::Dna, Check::General] {
            match build_error(b"ACGT#ACGT$", &two, check) {
                Some(BuildError::DelimiterBelowSentinel { delimiter: b'#' }) => {}
                other => panic!("{other:?}"),
            }
            let err = build_error(b"ACGT$ACGT$", &two, check);
            assert!(err.is_none(), "{err:?}");
        }
    }

    #[test]
    fn a_delimiter_in_a_sequence_is_refused() {
        let three = [(0, "one"), (5, "two"), (10, "three")];
        for check in [Check::Default, Check::Dna, Check::General] {
            match build_error(b"CGTAACCGTATTGA$", &three, check) {
                Some(BuildError::DelimiterInSequence {
                    delimiter: b'A',
                    count: 2,
                }) => {}
                other => panic!("{other:?}"),
            }
            let err = build_error(b"CGTA%CCGT%TTGA$", &three, check);
            assert!(err.is_none(), "{err:?}");
        }
    }

    #[test]
    fn a_lowercase_delimiter_is_checked_after_the_soft_mask() {
        let two = [(0, "one"), (5, "two")];
        let build = |text: &[u8], soft_mask| {
            let sequences = two.map(|(start, name)| (start, name.to_string()));
            let outfile = NamedTempFile::new().unwrap();
            SuffixArrayBuilder::new(text.to_vec(), sequences.to_vec())
                .with_soft_mask(soft_mask)
                .build_to_file(outfile.path())
                .err()
        };
        // folding makes the delimiter x the same byte as the X before it
        match build(b"ACXTxACGT$", SoftMask::Fold) {
            Some(BuildError::DelimiterInSequence {
                delimiter: b'x',
                count: 1,
            }) => {}
            other => panic!("{other:?}"),
        }
        assert!(build(b"ACXTxACGT$", SoftMask::Preserve).is_none());
        assert!(build(b"ACGTxACGT$", SoftMask::Fold).is_none());
        match build(b"ACgTxACGT$", SoftMask::Replace(b'N')) {
            Some(BuildError::DelimiterInSequence {
                delimiter: b'x',
                count: 1,
            }) => {}
            other => panic!("{other:?}"),
        }
    }

    #[test]
    fn a_header_joined_to_a_sequence_line_is_refused() -> Result<()> {
        // the file of r2 had no final newline, so the header of r3
        // follows its last base on the same line
        let mut fasta = NamedTempFile::new()?;
        write!(
            fasta,
            ">r1\nACGT\nacgt\n>r2 x\nGGATC>r3.c_1 len=8\nACGTACGT\n"
        )?;
        fasta.flush()?;
        let build = |check| {
            let outfile = NamedTempFile::new().unwrap();
            let builder = SuffixArrayBuilder::from_sequence_file(fasta.path(), b'%');
            with_check(builder.unwrap(), check).build_to_file(outfile.path())
        };
        assert_eq!(
            build(Check::Default).unwrap_err().to_string(),
            "the input has characters that are not nucleotide or amino-acid \
             codes: '.' (1), '1' (1), '3' (1), '8' (1), '=' (1), \
             '>' (1), '_' (1); the first is at position 6 of record 'r2'; \
             check the sequence file, or pass --general-alphabet if the text \
             is meant to hold them"
        );
        assert_eq!(
            build(Check::Dna).unwrap_err().to_string(),
            "the input was given as DNA and has characters that are not \
             nucleotide codes: '.' (1), '1' (1), '3' (1), '8' (1), \
             '=' (1), '>' (1), '_' (1), 'e' (1), 'l' (1); the first is at \
             position 6 of record 'r2'; check the sequence file, or build \
             without --dna"
        );
        assert!(build(Check::General).is_ok());
        Ok(())
    }

    /// A DNA text of two sequences, a million bytes or more, with `extra`
    /// written into the second sequence at its 100th character.
    fn long_text(extra: &[u8]) -> (Vec<u8>, Vec<(usize, String)>) {
        let mut text = b"ACGGTNAC".repeat(100_000);
        text.push(b'%');
        let start = text.len();
        text.extend(b"TTGCAGCA".repeat(50_000));
        text.push(b'$');
        text[start + 99..start + 99 + extra.len()].copy_from_slice(extra);
        (
            text,
            vec![(0, "one".to_string()), (start, "two".to_string())],
        )
    }

    #[test]
    fn test_rare_bytes() {
        let rare = |text: &[u8]| rare_bytes(&counts(text), Some(b'%'));

        // $ % A C G N T take 3 bits, and one more byte still does
        assert_eq!(rare(&long_text(b"").0), None);
        assert_eq!(rare(&long_text(b">").0), None);

        // a ninth byte takes them to 4 bits
        assert_eq!(
            rare(&long_text(b">s").0),
            Some((vec![(b'>', 1), (b's', 1)], 3))
        );

        // the sentinel and the delimiter occur once each and are not rare
        let (text, _) = long_text(b">r3 len=8");
        let (bytes, bits) = rare(&text).unwrap();
        assert_eq!(
            bytes.iter().map(|&(b, _)| b).collect::<Vec<_>>(),
            b" 38=>elnr"
        );
        assert_eq!(bits, 3);

        // a byte at 1 in a million or more is not rare: 2 in 1,200,002
        assert_eq!(rare(&long_text(b">s>s").0), None);

        // nor is any byte of a text shorter than a million
        let short = [b"ACGT".repeat(200_000).as_slice(), b">s%.-$"].concat();
        assert_eq!(rare(&short), None);

        // ordinary protein: 25 letters with the delimiter and sentinel
        // take 5 bits, and none is rare
        let mut protein = b"ACDEFGHIKLMNPQRSTVWYBXZUO".repeat(50_000);
        protein.extend(b"%$");
        assert_eq!(rare(&protein), None);
    }

    #[test]
    fn test_rare_warning() {
        let warning = |extra: &[u8], soft_mask| {
            let (mut text, sequences) = long_text(extra);
            let normalized = normalize(&mut text, soft_mask, None);
            rare_warning(&text, &sequences, &normalized.after, Some(b'%'))
        };
        assert_eq!(warning(b"", SoftMask::Fold), None);
        assert_eq!(
            warning(b">r3 len=8", SoftMask::Preserve).unwrap(),
"the text has rare characters, so each character takes 4 bits instead of 3 and a key covers 16 characters instead of 21; the build will be slower. They are: ' ' (1), '3' (1), '8' (1), '=' (1), '>' (1), 'e' (1), 'l' (1), 'n' (1), 'r' (1); the first is at position 100 of record 'two'. Each is fewer than 1 in 1000000 of the text; check the sequence file."
        );
        // the counts are of the text the soft mask wrote: here its
        // lowercase letters became N
        assert_eq!(
            warning(b">r3 len=8", SoftMask::Replace(b'N')).unwrap(),
"the text has rare characters, so each character takes 4 bits instead of 3 and a key covers 16 characters instead of 21; the build will be slower. They are: ' ' (1), '3' (1), '8' (1), '=' (1), '>' (1); the first is at position 100 of record 'two'. Each is fewer than 1 in 1000000 of the text; check the sequence file."
        );
    }

    #[test]
    fn test_write() -> Result<()> {
        let outfile = NamedTempFile::new()?;
        SuffixArrayBuilder::from_sequence_file("../data/inputs/3.fa", b'%')?
            .with_soft_mask(SoftMask::Replace(b'N'))
            .with_starts(b"ACGT")
            .build_to_file(outfile.path())?;
        let suffix_array = SuffixArray::open(outfile.path())?;
        let header = suffix_array.header();
        assert_eq!(header.text_len, 113);
        assert_eq!(header.num_suffixes, 101);
        Ok(())
    }

    fn packing(text: &[u8]) -> Packing {
        let mut occupancy = [false; 256];
        for &b in text {
            occupancy[b as usize] = true;
        }
        Packing::from_occupancy(occupancy, MAX_BUCKET_BITS)
    }

    /// `ranks` packed from the top of a u64 at `bits` each.
    fn packed(ranks: &[u64], bits: u32) -> u64 {
        ranks
            .iter()
            .enumerate()
            .map(|(j, &r)| r << (64 - bits * (j as u32 + 1)))
            .sum()
    }

    #[test]
    fn test_widths() {
        let dna = packing(b"$%ACGNT");
        assert_eq!(
            (dna.bits_per_char, dna.chars_per_key, dna.chars_per_bucket),
            (3, 21, 7)
        );
        assert_eq!(dna.num_buckets(), 1 << 21);

        let protein = packing(b"$%*-ABCDEFGHIKLMNPQRSTVWY");
        assert_eq!(
            (
                protein.bits_per_char,
                protein.chars_per_key,
                protein.chars_per_bucket
            ),
            (5, 12, 4)
        );

        let bytes: Vec<u8> = (0..=255).collect();
        let bytes = packing(&bytes);
        assert_eq!(
            (
                bytes.bits_per_char,
                bytes.chars_per_key,
                bytes.chars_per_bucket
            ),
            (8, 8, 2)
        );
        assert_eq!(bytes.num_buckets(), 65536);

        let one = packing(b"$");
        assert_eq!(
            (one.bits_per_char, one.chars_per_key, one.chars_per_bucket),
            (1, 64, 22)
        );
    }

    #[test]
    fn test_key_at() -> Result<()> {
        // ranks in byte order: $=0 A=1 C=2 G=3 N=4 T=5, 3 bits each
        let text = b"ACGTNA$";
        let packing = packing(text);

        // A C G T N A $ and 14 characters past the end
        let key = packing.key_at(text, 0);
        assert_eq!(key, packed(&[1, 2, 3, 5, 4, 1, 0], 3));
        // the bucket is the first 7 characters, 21 bits
        assert_eq!(packing.bucket(key), key as usize >> 43);

        // N A $ and the rest past the end
        assert_eq!(packing.key_at(text, 4), packed(&[4, 1, 0], 3));

        // care positions 0, 1 and 3, then past the mask: A C T
        let mask: SeedMask = "1101".parse()?;
        let scheme = MaskedKeys::new(packing, &mask)?;
        let masked = |i| scheme.key(&scheme.start(text, i));
        assert_eq!(masked(0), packed(&[1, 2, 5], 3));
        // A $ and position 8 past the end
        assert_eq!(masked(5), packed(&[1], 3));
        Ok(())
    }

    /// The masked key by lookup: the characters at the care positions.
    fn lookup(packing: &Packing, text: &[u8], i: usize, positions: &[usize]) -> u64 {
        let mut key = 0u64;
        for &off in positions {
            let rank = text
                .get(i + off)
                .map_or(0, |&c| packing.rank[c as usize] as u64);
            key = (key << packing.bits_per_char) | rank;
        }
        key << (64 - packing.bits_per_char * positions.len() as u32)
    }

    #[test]
    fn masked_key_matches_the_lookup_at_every_position() -> Result<()> {
        let text = b"ACGTNACGTTTGANNACGTACGTACGTAAAGATTACAGATTACACCCGGGTTTAAANNNNACGT$";
        for mask in [
            "101",
            "1101",
            "11011011011011011",
            "111010010100110111",
            "11011011011011011011011011011",
            "1000000000000000000000000000000000000000001",
        ] {
            let mask: SeedMask = mask.parse()?;
            let packing = packing(text);
            let scheme = MaskedKeys::new(packing, &mask)?;
            let mut windows = scheme.start(text, 0);
            for i in 0..text.len() {
                let expected = lookup(&packing, text, i, mask.positions());
                assert_eq!(scheme.masked_key(&windows), expected, "{mask:?} at {i}");
                #[cfg(target_arch = "x86_64")]
                if super::has_bmi2() {
                    // SAFETY: bmi2 is the CPU check from has_bmi2
                    let pext = unsafe { scheme.masked_key_pext(&windows) };
                    assert_eq!(pext, expected, "{mask:?} at {i} by pext");
                }
                scheme.advance(text, i, &mut windows);
            }
        }
        Ok(())
    }

    #[test]
    fn test_roll_reaches_the_same_key_as_key_at() {
        let text = b"ACGTNACGTTTGANNACGTACGTACGTAAA$";
        let packing = packing(text);
        let mut key = packing.key_at(text, 0);
        for i in 0..text.len() {
            assert_eq!(key, packing.key_at(text, i), "at {i}");
            key = packing.roll(text, i, key);
        }
    }

    #[test]
    fn test_shared_chars_counts_equal_leading_characters() {
        let text = b"ACGTACGA$";
        let packing = packing(text);
        let a = packing.key_at(text, 0);
        let b = packing.key_at(text, 4);
        // ACGTACGA$ and ACGA$ share ACG
        assert_eq!(packing.shared_chars(a, b), 3);
        // the lowest bit of a character deciding is still that character
        let c = packed(&[1, 2, 3, 4], 3);
        let d = packed(&[1, 2, 3, 5], 3);
        assert_eq!(packing.shared_chars(c, d), 3);
        assert_eq!(packing.shared_chars(a, packing.key_at(text, 8)), 0);
    }

    #[test]
    fn test_bucket_bits() {
        assert_eq!(bucket_bits(0), 16);
        assert_eq!(bucket_bits(1), 16);
        assert_eq!(bucket_bits(32 << 20), 16);
        assert_eq!(bucket_bits(64 << 20), 17);
        assert_eq!(bucket_bits((2 << 30) - 1), 21);
        assert_eq!(bucket_bits(2 << 30), 22);
        assert_eq!(bucket_bits(1 << 40), 22);
    }

    #[test]
    fn test_partitions() {
        let ranges = [0..6, 6..12, 12..16];
        assert_eq!(partitions(&ranges, 100), vec![0..3; 1]);
        assert_eq!(partitions(&ranges, 6), [0..1, 1..2, 2..3]);
        assert_eq!(partitions(&ranges, 10), [0..1, 1..3]);
        // a bucket over the limit becomes a whole partition
        assert_eq!(partitions(&ranges, 1), [0..1, 1..2, 2..3]);
    }

    #[test]
    fn test_counting_sort() {
        let keys = [2, 0, 2, 1, 0];
        let (ordered, starts) = counting_sort(&[10u32, 11, 12, 13, 14], 4, |i| keys[i]);
        assert_eq!(ordered, [11, 14, 13, 10, 12]);
        assert_eq!(starts, [0, 2, 3, 5, 5]);
    }

    #[test]
    fn test_gather_buffer_filled_by_threads() {
        let mut buffer = GatherBuffer::<u32>::new(10);

        // twice, so the second fill reuses the buffer
        for _ in 0..2 {
            let slots = buffer.slots([4, 0, 6]);
            std::thread::scope(|scope| {
                for t in 0..2u32 {
                    let slots = &slots;
                    scope.spawn(move || {
                        slots.put(0, &[t, t], &[0, 0]);
                        slots.put(2, &[t, t, t], &[2, 2, 2]);
                    });
                }
            });

            // the threads' puts land in either order
            let buckets: Vec<(Vec<u32>, Vec<u64>)> = slots
                .into_buckets()
                .into_iter()
                .map(|(suffixes, keys)| {
                    let mut suffixes = suffixes.to_vec();
                    suffixes.sort();
                    (suffixes, keys.to_vec())
                })
                .collect();
            assert_eq!(
                buckets,
                [
                    (vec![0, 0, 1, 1], vec![0, 0, 0, 0]),
                    (vec![], vec![]),
                    (vec![0, 0, 0, 1, 1, 1], vec![2, 2, 2, 2, 2, 2]),
                ]
            );
        }
    }

    #[test]
    #[should_panic(expected = "bucket 0 has no room for 3 more suffixes")]
    fn test_gather_buffer_put_past_bucket() {
        let mut buffer = GatherBuffer::<u32>::new(4);
        let slots = buffer.slots([2, 2]);
        slots.put(0, &[0, 0, 0], &[0, 0, 0]);
    }

    #[test]
    #[should_panic(expected = "bucket 1 is not full")]
    fn test_gather_buffer_bucket_left_short() {
        let mut buffer = GatherBuffer::<u32>::new(4);
        let slots = buffer.slots([2, 2]);
        slots.put(0, &[0, 0], &[0, 0]);
        slots.put(1, &[0], &[0]);
        slots.into_buckets();
    }

    #[test]
    fn a_mask_past_the_key_is_refused() -> Result<()> {
        // 5 distinct bytes at 3 bits: 21 characters in a key
        let text = b"ACGTACGTAC$".to_vec();
        let outfile = NamedTempFile::new()?;
        let build = |mask: &str| {
            SuffixArrayBuilder::new(text.clone(), vec![(0, "s".to_string())])
                .with_seed_mask(mask.parse().unwrap())
                .build_to_file(outfile.path())
        };
        assert!(build(&format!("{}01", "1".repeat(20))).is_ok());
        let err = build(&format!("{}01", "1".repeat(21))).unwrap_err();
        assert!(
            matches!(
                err,
                BuildError::MaskLength {
                    max_weight: 21,
                    max_span: 84
                }
            ),
            "{err}"
        );
        Ok(())
    }

    #[test]
    fn test_find_lcp_no_seed_mask() -> Result<()> {
        //           012345
        let text = b"TTTAGC";

        // 0: TTTAGC
        // 1:  TTAGC
        // 6: len of text
        assert_eq!(find_lcp(text, 0, 1, 6, 0, None), 2);

        // 0: TTTAGC
        // 2:   TAGC
        // 6: len of text
        assert_eq!(find_lcp(text, 0, 2, 6, 0, None), 1);

        // 0: TTTAGC
        // 1:  TTAGC
        // 1: compare one byte
        assert_eq!(find_lcp(text, 0, 1, 1, 0, None), 1);

        // 0: TTTAGC
        // 3:    AGC
        // 6: len of text
        assert_eq!(find_lcp(text, 0, 3, 6, 0, None), 0);

        Ok(())
    }
}
