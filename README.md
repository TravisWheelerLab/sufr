# Parallel Construction of Suffix Arrays in Rust

This code is inspired by [Cache-friendly, Parallel, and Samplesort-based Constructor for Suffix Arrays and LCP Arrays](http://doi.org/10.4230/LIPIcs.WABI.2023.16).
We copied many ideas from the original C++ implementation [CaPS-SA](https://github.com/jamshed/CaPS-SA.git), most notably the mergesort that constructs the longest common prefix (LCP).

## Setup

* [Install Rust](https://www.rust-lang.org/tools/install) 1.88 or later  (this is easy)
* Run **`cargo install sufr`** to install the CLI
* Alternately, execute `cargo run` in the source code directory to build a debug version of the program from source

```
$ cargo run
Parallel Construction of Suffix Arrays in Rust

Usage: sufr [COMMAND]

Commands:
  create     Create sufr file
  extract    Extract suffixes from a sufr file
  list       List the suffix array from a sufr file
  count      Count occurrences of sequences in a sufr file
  locate     Locate sequences in a sufr file
  summarize  Summarize sufr file
  help       Print this message or the help of the given subcommand(s)

Options:
  -h, --help     Print help
  -V, --version  Print version
```

* Execute `cargo build --release` to build an optimized binary in _./target/release/sufr_, which you can execute directly and copy into your `$PATH`:

```
$ cargo build --release

$ ./target/release/sufr -h
Parallel Construction of Suffix Arrays in Rust

Usage: sufr [COMMAND]

Commands:
  create     Create sufr file
  extract    Extract suffixes from a sufr file
  list       List the suffix array from a sufr file
  count      Count occurrences of sequences in a sufr file
  locate     Locate sequences in a sufr file
  summarize  Summarize sufr file
  help       Print this message or the help of the given subcommand(s)

Options:
  -h, --help     Print help
  -V, --version  Print version
```

Some of the commands may produce debug/info messages.
Use the `--log` option of a command to view these on STDOUT, or write them to a given `--log-file`.

### Create a suffix array

To begin, you must create a _.sufr_ using the `create` (`cr`) action:

```
$ sufr cr -h
Create sufr file

Usage: sufr create [OPTIONS] <INPUT>

Arguments:
  <INPUT>  Input file

Options:
  -n, --num-partitions <NUM_PARTS>  Subproblem count [default: 1024]
      --memory-budget <MIB>         The extra memory budget (in MiB) during sorting; default: size of the input text
  -o, --output <OUTPUT>             Output file
  -d, --dna                         Input is DNA: same as --starts ACGT, and any character that is not a nucleotide code is an error
      --general-alphabet            Allow any character in the input: by default, one that is not a nucleotide or amino-acid code is an error
      --starts <CHARS>              Index only suffixes starting with one of these characters
  -i, --ignore-softmask             Ignore suffixes in soft-mask/lowercase regions: same as --soft-mask N
      --soft-mask <MODE>            Lowercase characters: fold (to uppercase), preserve, or one character to write over each [default: fold]
  -D, --sequence-delimiter <DELIM>  Character to separate sequences, not in any sequence and not below $ [default: %]
  -s, --seed-mask <MASK>            Spaced seeds mask
      --write-lcp                   Also write the LCP array
  -t, --threads <THREADS>           Number of threads
      --log <LOG>                   Log level [possible values: info, debug]
      --log-file <LOG_FILE>         Log file
  -h, --help                        Print help
```

The resulting binary-encoded output file will contain:

* metadata about the input
* the entire input text encoded as `u8` (bytes)
* a fully sorted suffix array (SA)
* with `--write-lcp`, an array of the LCP (longest common prefix) for the SA

The input file is a required positional argument and should be a FASTA/Q-formatted file with one or more sequences, e.g.:

```
$ cat data/inputs/2.fa
>ABC
acgtacgt
>DEF
acgtacgt
```

To briefly describe our algorithm, we read the input sequences into a vector of `u8` bytes and convert lowercase letters to uppercase.
With `--soft-mask preserve` we keep lowercase letters as they are, and with `--soft-mask N` we write _N_ over each of them.
We separate multiple sequences with a delimiter (`%` by default) and append the sentinel `$` to the end of the text.
With `--starts ACGT`, we skip suffixes that begin with any character other than _A_, _C_, _G_, _T_ or the sentinel.
`--dna` is short for `--starts ACGT`, and it also checks the input: the build fails if a sequence holds a character that is not a nucleotide code (_A_, _C_, _G_, _T_, _U_, _N_ or an IUPAC ambiguity code, in either case).
Without `--dna`, the build fails if a sequence holds a character that is not a nucleotide code, an amino-acid code or `*`. Together those are the letters and `*`.
A header line joined to the end of a sequence line is legal FASTA, and its characters are read as sequence; either check refuses it.
Pass `--general-alphabet` to index a text that is meant to hold other characters.
`-i|--ignore-softmask` is short for `--soft-mask N` and requires `--dna`, so we also skip suffixes that start in soft-masked regions.

Next, we pack the first characters of each suffix into a 64-bit key, using as few bits per character as the bytes in the text allow; a key typically holds 21 characters of DNA.
With `--seed-mask`, the key holds only the mask's care positions.
In a first pass, we count the suffixes in each bucket of leading characters and group adjacent buckets into at most `--num-partitions` partitions of roughly equal size.
We sort each partition by its keys and merge sort only the runs of suffixes whose keys are equal.
`--memory-budget` sets how many bytes of suffixes we hold in memory at once; if the suffixes need more, we scan the text once per budget.
We write each sorted partition straight to its place in the output file.

The `sufr` CLI writes an output file containing the original sequence data, the sorted suffix array, and other metadata used to generate it, plus the LCP array when given `--write-lcp`.
For instance, with the _1.fa_ file, the default output file will be _1.sufr_.
We pass `--write-lcp` here so that the `list` example below can show LCP values:

```
$ sufr create -t 8 --log info --write-lcp data/inputs/1.fa -n 2 --dna
[2026-11-13T19:57:44Z INFO  sufr] Using 8 threads
[2026-11-13T19:57:44Z INFO  libsufr::build] Read input of len 11 in 52.341µs
[2026-11-13T19:57:44Z INFO  libsufr::build] Normalized the text in 316ns
[2026-11-13T19:57:44Z INFO  libsufr::build] 6 distinct bytes at 3 bits: 21-character keys, 5-character buckets
[2026-11-13T19:57:44Z INFO  libsufr::build] Counted 9 suffixes into 32768 buckets and 2 partitions in 289.694µs
[2026-11-13T19:57:44Z INFO  libsufr::build] Gathered 5 suffixes of partitions 0..1 in 25.669µs
[2026-11-13T19:57:44Z INFO  libsufr::build] Sorted partitions 0..1 in 3.069µs
[2026-11-13T19:57:44Z INFO  libsufr::build] Gathered 4 suffixes of partitions 1..2 in 102.769µs
[2026-11-13T19:57:44Z INFO  libsufr::build] Sorted partitions 1..2 in 1.529µs
[2026-11-13T19:57:44Z INFO  libsufr::build] Wrote suffix array to '1.sufr' in 175.287µs
[2026-11-13T19:57:44Z INFO  sufr] Wrote 196 bytes to '1.sufr' in 782.813µs
```

### Add sequences to a sufr file

The `append` (`ap`) action adds the sequences of another FASTA/FASTQ file to an existing _.sufr_ file:

```
$ sufr ap -h
Add sequences to a sufr file

Usage: sufr append [OPTIONS] <SUFR> <INPUT>

Arguments:
  <SUFR>   Sufr file
  <INPUT>  Input file of the sequences to add

Options:
  -n, --num-partitions <NUM_PARTS>  Subproblem count [default: 1024]
      --memory-budget <MIB>         The extra memory budget (in MiB) during merging; default: size of the text
  -o, --output <OUTPUT>             Output file; default: replace SUFR
  -D, --sequence-delimiter <DELIM>  Character that separates the sequences of SUFR [default: %]
      --general-alphabet            Allow any character in INPUT: by default, one that is not a nucleotide or amino-acid code is an error
  -t, --threads <THREADS>           Number of threads
      --log <LOG>                   Log level [possible values: info, debug]
      --log-file <LOG_FILE>         Log file
  -h, --help                        Print help
```

The result is byte for byte the file that `sufr create` writes for the old sequences followed by the new ones, with the `--starts`, `--soft-mask`, `--seed-mask` and `--write-lcp` settings of the existing file.
`sufr append` sorts the suffixes of the new sequences, merges them into the existing suffix array, and writes the whole file again.
Without `-o`, the new file replaces _SUFR_ once it is complete:

```
$ sufr create --dna -o genome.sufr chr1.fa
$ sufr append genome.sufr chr2.fa
```

`sufr append` fails, as `sufr create` does, if an added sequence holds a character that is not a nucleotide code, an amino-acid code or `*`.
It checks only the added sequences. Pass `--general-alphabet` to add sequences with other characters.
`sufr create --dna` makes a stricter check, but sufr does not write that flag into the file, so `sufr append` does not make the stricter check.
`sufr append` also fails if the file was built without `--seed-mask` and the text holds a byte that sorts between `$` and the delimiter, which cannot happen with the default delimiter `%`.
For a file built with `--seed-mask`, it fails if the new sequences add so many distinct bytes that the 64-bit sort key can no longer hold the mask.

### Summarize a sufr file

Use the `summarize` (`su`) action to view metadata about a _.sufr_ file:

```
$ sufr su -h
Summarize sufr file

Usage: sufr summarize [OPTIONS] <SUFR>

Arguments:
  <SUFR>  Sufr file

Options:
  -t, --threads <THREADS>    Number of threads
      --log <LOG>            Log level [possible values: info, debug]
      --log-file <LOG_FILE>  Log file
  -h, --help                 Print help
```

For instance:

```
$ sufr su 1.sufr
+-----------------+------------------+
| Filename        | 1.sufr           |
+-----------------+------------------+
| Modified        | 2026-11-13 12:57 |
+-----------------+------------------+
| File Size       | 196 bytes        |
+-----------------+------------------+
| File Version    | 7                |
+-----------------+------------------+
| Soft Mask       | fold             |
+-----------------+------------------+
| Starts          | ACGT             |
+-----------------+------------------+
| Text Length     | 11               |
+-----------------+------------------+
| Len Suffixes    | 9                |
+-----------------+------------------+
| LCP array       | yes              |
+-----------------+------------------+
| Num sequences   | 1                |
+-----------------+------------------+
| Sequence starts | 0                |
+-----------------+------------------+
| Sequence names  | 1                |
+-----------------+------------------+
```

### Listing suffixes in a sufr file

You can use the `list` (`ls`) action to view the sorted arrays by their _rank_:

```
$ sufr ls -h
List the suffix array from a sufr file

Usage: sufr list [OPTIONS] <FILE> [RANK]...

Arguments:
  <FILE>     Sufr file
  [RANK]...  Ranks of suffixes to show

Options:
  -r, --show-rank            Show rank column
  -s, --show-suffix          Show suffix position column
  -p, --show-lcp             Show LCP column
  -v, --very-low-memory      Very low memory
      --len <LEN>            Length of suffixes to show
  -n, --number <LEN>         Number of suffixes to show
  -o, --output <OUT>         Output
  -t, --threads <THREADS>    Number of threads
      --log <LOG>            Log level [possible values: info, debug]
      --log-file <LOG_FILE>  Log file
  -h, --help                 Print help
```

For example, to view the _1.sufr_ file including rank, suffix, and LCP:

```
$ sufr ls -rsp 1.sufr
 0 10  0 $
 1  6  0 ACGT$
 2  0  4 ACGTNNACGT$
 3  7  0 CGT$
 4  1  3 CGTNNACGT$
 5  8  0 GT$
 6  2  2 GTNNACGT$
 7  9  0 T$
 8  3  1 TNNACGT$
```

An optional positional argument for the _ranks_ allows you to select only a portion:

```
$ sufr ls 1.sufr 0-5
$
ACGT$
ACGTNNACGT$
CGT$
CGTNNACGT$
GT$
```

As suffixes can get quite long, use the `--len` option to restrict the length of the shown suffix:

```
$ sufr ls 1.sufr 2-3 --len 3
ACG
CGT
```

### Count occurrences of suffixes

Use the `count` (`co`) command to find the number of occurrences of suffixes:

```
$ sufr co -h
Count occurrences of sequences in a sufr file

Usage: sufr count [OPTIONS] <SUFR> [QUERY]...

Arguments:
  <SUFR>      Sufr file
  [QUERY]...  Query

Options:
  -m, --max-query-len <LEN>  Maximum query length
  -o, --output <OUT>         Output
  -l, --low-memory           Low memory
  -v, --very-low-memory      Very low memory
  -q, --query-file <FILE>    File of queries separated by whitespace; "-" reads stdin
  -t, --threads <THREADS>    Number of threads
      --log <LOG>            Log level [possible values: info, debug]
      --log-file <LOG_FILE>  Log file
  -h, --help                 Print help
```

.Low/very low memory usage
****
The `-l|--low-memory` option will force the suffixes to be read from disk rather than loaded into memory. 
The `-v|--very-low-memory` option will also force the text to be read from disk rather than loaded into memory. 
The time to load a large index (e.g., human genome) into memory may take longer than the actual search, so you may find this is faster for only a few queries but slower for a large number.
Also consider the `-m|--max-query-len` option.
Without `-l` or `-v`, sufr then loads a down-sampled suffix array into memory and caches it in a file under `~/.sufr` for later searches.
****

For example:

```
$ sufr co 1.sufr AC GT X
AC 2
GT 2
X 0
```

### Locate suffixes

Use the `locate` (`lo`) command to find the positions of a given suffix:

```
$ sufr lo -h
Locate sequences in a sufr file

Usage: sufr locate [OPTIONS] <SUFR> [QUERY]...

Arguments:
  <SUFR>      Sufr file
  [QUERY]...  Query

Options:
  -o, --output <OUT>         Output
  -m, --max-query-len <LEN>  Maximum query length
  -l, --low-memory           Low memory
  -v, --very-low-memory      Very low memory
  -a, --abs                  Show absolute position in text
  -q, --query-file <FILE>    File of queries separated by whitespace; "-" reads stdin
  -t, --threads <THREADS>    Number of threads
      --log <LOG>            Log level [possible values: info, debug]
      --log-file <LOG_FILE>  Log file
  -h, --help                 Print help
```

For instance, given the _3.fa_ input:

```
$ cat data/inputs/3.fa
>1
AGCTTTTCATTCTGACTGCAACGG
GCAATANNNNNNNNNNTGTCTC
>2
TGTGTGGATTAAAAAAAGAGTGTC
>3
TGATAGCAGCTTCTGAACTGGTTA
CCTGCCGTGAGTAAAT
```

The suffix "ACT" is found at position 14 in sequence _1_ and 16 in sequence _3_, "GT" is found at position 20 in sequence _3_, and "X" is not found and is printed to `STDERR`:

```
$ sufr lo data/expected/3.sufr ACT GTT X
ACT
1 14
3 16
//
GTT
3 20
//
X not found
```

Use the `-a|--abs` flag if you prefer to see the raw suffix position:

```
$ sufr lo data/expected/3.sufr ACT GTT -a
ACT 14 88
GTT 92
```

### Extract suffixes

Use the `extract` (`ex`) to print suffixes in FASTA format:

```
$ sufr ex -h
Extract suffixes from a sufr file

Usage: sufr extract [OPTIONS] <SUFR> [QUERY]...

Arguments:
  <SUFR>      Sufr file
  [QUERY]...  Query

Options:
  -m, --max-query-len <LEN>      Maximum query length
  -l, --low-memory               Low memory
  -v, --very-low-memory          Very low memory
  -p, --prefix-len <PREFIX_LEN>  Prefix length
  -s, --suffix-len <SUFFIX_LEN>  Suffix length
  -o, --output <OUT>             Output
  -q, --query-file <FILE>        File of queries separated by whitespace; "-" reads stdin
  -t, --threads <THREADS>        Number of threads
      --log <LOG>                Log level [possible values: info, debug]
      --log-file <LOG_FILE>      Log file
  -h, --help                     Print help
```

Using the preceding `locate` results, I can extract the suffixes at those positions.
As the suffixes can get quite long, I will use the `-s|--suffix-len` option to limit them to 15bp:

```
$ sufr ex data/expected/3.sufr ACT GTT -s 15
>1:14-29 ACT 0
ACTGCAACGGGCAAT
>3:16-31 ACT 0
ACTGGTTACCTGCCG
>3:20-35 GTT 0
GTTACCTGCCGTGAG
```

Combine this with the `-p|--prefix-len` to control the amount of preceding text, which might be useful when identifying alignment seeds:

```
$ sufr ex data/expected/3.sufr ACT GTT -s 15 -p 3
>1:11-29 ACT 3
CTGACTGCAACGGGCAAT
>3:13-31 ACT 3
TGAACTGGTTACCTGCCG
>3:17-35 GTT 3
CTGGTTACCTGCCGTGAG
```

The FASTA header contains the matching sequence ID, a colon, the start/stop position of the extracted sequence, followed by the query, and finally the location of the query in the extracted sequence, which is only relevant if you included a prefix.

## Testing

Run **`cargo test`**.

## Authors

* Ken Youens-Clark <kyclark@arizona.edu>
* Jack Roddy <jroddy@arizona.edu>
* Travis Wheeler <twheeler@arizona.edu>
* Jeb Rosen <jebrosen@arizona.edu>
