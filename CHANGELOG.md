# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## Unreleased

### Added

- `SuffixArrayBuilder::build_in_memory` keeps the suffix array in
  memory and writes no file. It returns a `SuffixArray` that holds the
  text, the suffix array and, with `with_write_lcp`, the LCP array. It
  takes the same queries as a `SuffixArray` opened from a _.sufr_ file.
  It works after `from_sequence_file`, `from_sequences` or `from_data`.
- `SuffixArrayBuilder::from_sequences` takes sequences in memory, each
  with a name. It joins them with a delimiter and adds the sentinel,
  as `from_sequence_file` does for a FASTA file. It works with
  `build_to_file` or `build_in_memory`.
- `BuildError::Data`, for a text and sequences that break the rules of
  `SuffixArrayBuilder::from_data`.

### Changed

- `SuffixArrayBuilder::from_data` no longer needs the `unstable`
  feature, so a build can read a text in memory in place of a FASTA
  file. It works with `build_to_file` or `build_in_memory`.
- A build now checks what `from_data` was given: the text ends in `$`,
  the sequences are sorted and start at 0, and one delimiter byte joins
  them. It returns `BuildError::Data` otherwise. The documentation of
  0.9.0 warned that such a text could give a wrong file rather than an
  error.

## 0.9.0 - 2026-12-05

sufr `0.9.0` builds large genomes faster and checks its input more
strictly. The sections below list every change. These are the main
ones:

- `sufr create` reads its input on all threads and sorts each bucket of
  leading characters separately. Threads share the work of a large
  bucket.
- The build refuses a character outside the alphabet it expects, and a
  sequence delimiter that breaks its documented rules. **A text that
  0.8.0 accepted may now need `--general-alphabet`.**
- `sufr create` no longer reads FASTQ or compressed input, and it no
  longer has `--num-partitions`.
- `--write-lcp` no longer stores some LCPs one too high.

0.9.0 writes the same _.sufr_ format as 0.8.0, so it opens the files
that 0.8.0 wrote.

### Added

- Add `SuffixArrayBuilder::with_general_alphabet` and
  `sufr create --general-alphabet`, which allow any byte in the text.
- Add `SuffixArrayBuilder::with_dna`, which `sufr create --dna` sets.
  The build of a DNA text fails when a sequence holds a character that
  is not a nucleotide code: `ACGTUN` or an IUPAC ambiguity code, in
  either case. `--starts ACGT` does not make this check, and `--dna`
  conflicts with `--general-alphabet`.
- Add `BuildError::Alphabet` for both checks. It lists each refused
  character with its count and names the first record that holds one.
- Warn when rare characters, each fewer than 1 in 1,000,000 of the
  text, add to the bits per character and so shorten the sort key. The
  warning lists them with their counts and names the first record that
  holds one.

### Changed

- (breaking) `sufr create` and `SuffixArrayBuilder` fail before any
  sorting when a sequence holds a character that is not a nucleotide
  code, an amino-acid code or `*`, in either case. Together those
  codes are the ASCII letters and `*`. The sequence delimiter and the
  sentinel are still allowed. A text with other characters, such as
  digits, `-` or `.`, now needs `--general-alphabet` or
  `with_general_alphabet(true)`. A header line joined to the end of a
  sequence line is legal FASTA, and its characters are read as
  sequence; the build now refuses it.
- (breaking) `sufr create` and `SuffixArrayBuilder` refuse a sequence
  delimiter that sorts below the sentinel `$` or occurs in a sequence.
  The documentation stated both rules. Version 0.8.0 checked neither.
  The build returns `BuildError::DelimiterBelowSentinel` or
  `BuildError::DelimiterInSequence`. The check counts a lowercase
  delimiter after the soft mask rewrites it. `sufr create -D` refuses a
  character outside ASCII. Version 0.8.0 used the low byte of its code
  point.
- `sufr` prints warnings to stderr when `--log` is not given. It used
  to log nothing without `--log`.
- `sufr create` caches an LCP only when the call that found it compared
  at least 1,024 bytes itself. In 0.8.0, a call that compared a few bytes
  after a long skip also cached its LCP, and inside long runs of `N` the
  merge sort replaced a cache entry on nearly every call. hg38 without
  `--dna` builds in 109 s on 16 threads, down from 128 s, and the output
  is unchanged.
- `sufr create` sorts each bucket of leading characters separately. In
  0.8.0, `sufr create` grouped adjacent buckets into 1,024 partitions
  of about equal size. The output is unchanged.
- `sufr create` sets the width of a bucket from the length of the
  text. A text of 32 MiB or less gets buckets of 16 bits, as in 0.8.0.
  The width grows by one bit each time the length doubles, up to 22
  bits from 2 GiB. For DNA, a 22-bit bucket is the first 7 characters.
  Each thread counts into one histogram. In 0.8.0, rayon made a copy of
  the histogram for each piece of work that it split. The output is
  unchanged.
- `sufr create` sorts a bucket of more than 8,192 suffixes with
  `rayon::join`. Threads that finish their buckets take halves of a
  large bucket. In 0.8.0, one thread sorted each partition. The
  output is unchanged.
- `sufr create` reads its input on all threads and, on Linux, asks for
  huge pages for the text. Builds of large genomes are significantly
  faster, and the output is unchanged.
- `sufr create` drops spaces, tabs and other whitespace inside a
  sequence. 0.8.0 kept spaces and tabs in the text.

### Removed

- (breaking) Remove `sufr create --num-partitions` (`-n`) and
  `SuffixArrayBuilder::with_num_partitions`.
- (breaking) `sufr create` and `SuffixArrayBuilder` no longer read FASTQ
  or compressed input (gzip, bzip2, xz or zstd). The input must be
  uncompressed FASTA.

### Fixed

- `sufr create` and `SuffixArrayBuilder::build_to_file` write to a
  hidden file in the directory of the output and rename it to the output
  path when the build finishes. A build that fails no longer truncates
  the file that was at the output path. It also removes its partial
  file.
- `sufr create --help`, the READMEs and the documentation of
  `SuffixArrayBuilder::with_memory_budget` no longer describe the memory
  budget as a cap on memory. The budget sets the bytes of suffixes and
  keys that the build gathers in one pass over the text. The sort takes
  more memory than the budget.
- `sufr create` names a record that has no name by its 1-based number.
  0.8.0 named it one higher, so an unnamed first record was named `2`.
- `sufr create --write-lcp` and `SuffixArrayBuilder::with_write_lcp` no
  longer store some LCP values one too high. We found wrong values in
  two kinds of build:
  - a build with a seed mask, of a text with a byte that sorts below the
    sentinel `$`, such as `!` under `--general-alphabet`
  - a build with `$` as the sequence delimiter, of a text with an empty
    record or with a byte below `$`

## 0.8.0 - 2026-11-25

sufr `0.8.0` includes a comprehensive overhaul of both the construction
algorithm and the public API. The full changes are listed below,
including these major highlights:

- Faster construction algorithm, using counting and bucket sorts before
  proceeding with a merge sort. **Note that several flags for `sufr create`
  are renamed or removed.**
- Safer, smaller APIs designed with future backward-compatibilty in
  mind, with more APIs accepting shared references and iterators
  rather than owned or cloned data or mutable references.
- Numerous bug fixes, especially in I/O handling and in querying.

With the large number of changes, some upgrade friction or missing
API functionality is to be anticipated. If you encounter any trouble
while porting code from previous versions, please do send us an issue
report or email so that we can address it!

### Added

- Start `CHANGELOG.md` for changes made after `0.7.12`.
- Add `libsufr::SuffixArrayBuilder`, a builder-style API for creating a
  suffix array from a sequence file (`from_sequence_file`).
- Add `SoftMask` and `SuffixArrayBuilder::with_soft_mask`, which set how
  the build writes lowercase bytes into the text. `Header::soft_mask`
  records the setting, and `SoftMask` is `#[non_exhaustive]`.
- Add `SuffixArrayBuilder::with_starts`, which indexes only the suffix
  at the sentinel and those starting with the given bytes.
  `Header::starts` records the bytes.
- Add `sufr create --soft-mask` and `--starts`. `--dna` is short for
  `--starts ACGT`, and `-i` for `--soft-mask N`.
- Add `SuffixArrayBuilder::with_memory_budget` and
  `sufr create --memory-budget` (in MiB), which cap the memory for
  suffixes while sorting. The default is the length of the text; with a
  smaller budget, the build takes more passes over the text.
- Add `SuffixArray::open` and `SuffixArray::open_with`. `OpenOptions`
  sets whether the text and the suffix array are held in memory or read
  from disk (`SourceKind`), and the max query length.
- Add `SuffixArray::search`, `search_all` and `par_search_all`, which
  return `Hits` for each query. `Hits` gives the count, the ranks, the
  suffixes, `locate` and `extract`. `Location` and `Extraction` are
  `#[non_exhaustive]`.
- Add `Header` and `SuffixArray::header`, `suffixes`, `lcps` and `text`,
  which return a file's header, and its suffixes, LCPs and text by
  range.
- Add the cargo feature `unstable` for low-level API that may break in
  any release: `Int`, `TypedSuffixArray` and its storage types,
  `SuffixArrayBuilder::from_data` and `with_force_64bit`, and
  `From<TypedSuffixArray>` for `SuffixArray`.
- Add the example `libsufr/examples/search.rs`.
- Add `SuffixArrayBuilder::with_write_lcp` and
  `sufr create --write-lcp`, which write the LCP array.
  `Header::has_lcp` and `summarize` report whether a file has one.

### Changed

- (breaking) `count`, `extract` and `locate` read queries from a file
  only with `-q,--query-file <FILE>`, and `-q -` reads them from stdin.
  A positional argument is always a query, even when a file by that name
  exists. A missing query file, or no queries at all, is an error.
- (breaking) `-t,--threads`, `--log` and `--log-file` follow the
  subcommand, as in `sufr create -t 16`, and every subcommand takes
  them. `--log` no longer has the short form `-l`.
- (breaking) `sufr create` and `SuffixArrayBuilder` write the LCP array
  only when asked with `--write-lcp` or `with_write_lcp`.
  `list --show-lcp` fails on a file without one; searches with a max
  query length still work.
- (breaking) `Int` now includes `FromUsize`, is sealed, and is exported
  only under `unstable`.
- Partition suffixes by their leading characters instead of random
  sampling, sort them by a 64-bit key of those characters, and merge
  sort only ties.
- Change the default for `sufr create --num-partitions` from 16 to 1024.
  It caps the number of sort tasks.
- Construction is several times faster on DNA in our tests, and can be
  orders of magnitude faster on inputs with long repeats, helped by an
  LCP cache and vectorized LCP calculation on x86-64 and AArch64. It
  writes the output in parallel, writes no temporary files, and uses
  significantly less peak memory on DNA in our tests.
- (breaking) `sufr create` and `SuffixArrayBuilder::build_to_file`
  refuse a seed mask too long for the 64-bit sort key: for typical DNA,
  more than 21 care positions or a span over 84 characters. We expect
  few masks to reach the limit.
- (breaking) `sufr create -i` requires `--dna`. In 0.7.12, `-i` also
  wrote N over lowercase protein.
- (breaking) Raise the minimum supported Rust version from 1.80 to 1.88.
- (breaking) `sufr summarize` prints the rows `Soft Mask` and `Starts`
  in place of `DNA` and `Ignore Softmask`, and no longer prints
  `Max query len`.
- (breaking) Raise the _.sufr_ format version from 6 to 7. The header
  records the soft mask, the indexed starts and the integer width, and
  no longer holds the build-time max query length. This release does not
  open a file written by 0.7.12 or earlier; rebuild it with
  `sufr create`.
- `sufr locate` lists hits in the order of the input sequences rather
  than by name.
- An `extract` window no longer runs past its sequence into the
  delimiter, the sentinel or the next sequence.
- (breaking) libsufr returns its own error types, `BuildError`,
  `OpenError`, `QueryError` and `InvalidSeedMask`, in place of
  `anyhow::Error`. An error about a file carries its path, and the enums
  are `#[non_exhaustive]`.
- `SuffixArrayBuilder::from_sequence_file` replaces bytes in a record ID
  that are not valid UTF-8 with U+FFFD. It used to fail the build.

### Removed

- (breaking) Remove `SufrMetadata` and `SuffixArray::metadata`.
  `SuffixArray::header` replaces it, and `sufr summarize` reads the
  file's size and modification time itself.
- (breaking) Remove the `sufr_builder` module, `SufrBuilder`,
  `SufrBuilderArgs`, `SuffixArray::new`, and `SuffixArray::write`. Use
  `libsufr::SuffixArrayBuilder` instead.
- (breaking) Remove `SuffixArray::read`, `count`, `extract`, `locate`,
  `list` and `string_at`, with their option and result structs
  (`CountOptions`, `CountResult`, `ExtractOptions`, `ExtractResult`,
  `ExtractSequence`, `LocateOptions`, `LocateResult`, `LocatePosition`,
  `ListOptions`, `SearchOptions`, `SearchResult`,
  `SearchResultLocations`). Use `SuffixArray::search` and `Hits`
  instead.
- (breaking) Remove `SufrFile`. Use `SuffixArray::open_with` instead.
- (breaking) Remove the public modules. `SuffixArray` and `SeedMask` are
  at the crate root. `OUTFILE_VERSION`, `SENTINEL_CHARACTER`,
  `Comparison`, `SequenceFileData`, `read_sequence_file`,
  `read_text_length` and `find_lcp_full_offset` are private or gone.
- (breaking) Remove `SuffixSortType`. `Header::seed_mask` returns the
  seed mask a file was sorted by, or `None` for a file sorted on whole
  suffixes.
- (breaking) Remove the build-time max query length, `sufr create -m`.
  The query-time `-m` of `count`, `locate` and `extract` stays.
- (breaking) Remove `sufr create -r,--random-seed`, which the new
  partitioning does not use.
- (breaking) Remove `sufr create -a,--allow-ambiguity` and the "Allow
  Ambiguity" row of `sufr summarize`. A DNA build indexes only suffixes
  starting with A, C, G or T. With `-a`, 0.7.12 could misorder suffixes
  in runs of 1000 or more N and store LCPs there that were too short.
- (breaking) Remove the byte-conversion utilities `slice_u8_to_vec`,
  `usize_to_bytes` and `vec_to_slice_u8`.
- (breaking) Make the fields of `SeedMask` private, and remove
  `differences` and `SeedMask::from_bytes`. `SeedMask::positions` and
  `SeedMask::weight` return the care positions and their number.
- (breaking) Replace `SeedMask::new` with `impl FromStr for SeedMask`.
  Parse a mask with `"101".parse::<SeedMask>()`.

### Fixed

- `count`, `locate` and `extract` exit with an error instead of
  panicking when they need the subsample cache for `-m` and there is no
  home directory.
- The error for a file of another format version names the file.
- `sufr` and `SuffixArray::open` refuse a file whose seed mask would not
  parse as a `SeedMask`. 0.7.12 accepted malformed masks.
- `sufr` exits 0 with nothing on stderr when the reader of its output
  stops early, as `head` does.
- Reading the suffix and LCP arrays no longer risks unaligned integer
  reads, which are undefined behaviour in Rust.
- Search cache files for `-m` no longer contain stray bytes after the
  data. The extra bytes were never read.
- A query that sorts before every suffix no longer panics in debug
  builds.
- A query with more bytes after a `$` no longer panics; it finds
  nothing.
- Searches with a max query length no longer miss some hits, and no
  longer panic on some queries.
- `sufr list -o` writes to the named file.
- `count`, `locate` and `extract` stop with an error when a read fails,
  instead of skipping the query.
