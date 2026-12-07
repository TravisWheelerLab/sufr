# Parallel Construction of Suffix Arrays in Rust

See https://docs.rs/libsufr/latest/libsufr/ for API documentation.

This is a Rust library crate for creating suffix arrays.

The basic ideas are as follow:

* Read the input file as `u8` (unsigned 8-bit integer values), or take sequences already in memory (`from_sequences`), or a text in memory that already joins them (`from_data`).
* Select the suffixes to index: every suffix by default, or only those starting with given bytes (`with_starts`), such as A, C, G and T for DNA. Note: Following the C++ implementation, we use 32-bit integers if the input text length is less than 2^32 and 64-bit integers, otherwise.
* Count the suffixes in each bucket of leading characters.
* Sort the buckets in parallel. Within a bucket, sort the suffixes by a 64-bit key holding their first characters, and merge sort only the suffixes whose keys are equal. Threads that finish their buckets share the work of a bucket of more than 8,192 suffixes.
* Write each sorted bucket to its place in the output. The buckets cover nonoverlapping ranges of the suffix array, so the build never merges the whole array.
* Produce a binary-encoded output file with the text, the suffix array, the LCP array when asked for (`with_write_lcp`), and other metadata (`build_to_file`). Or write no file, and return the same arrays in memory as a `SuffixArray` that can be searched (`build_in_memory`). Either input works with either output.

Some advantages to this algorithm:

* Separate threads sort the buckets independently, and no thread ever merges the entire input.
* Suffix comparisons are made faster by caching LCPs.
* Using `u8` for the input text and 32-bits (when possible) for SA/LCP results in lower memory usage.

See the repository for documentation: https://github.com/TravisWheelerLab/sufr

## See Also

Use **`cargo install sufr`** for a CLI.

## Authors

* Ken Youens-Clark <kyclark@arizona.edu>
* Jack Roddy <jroddy@pharmacy.arizona.edu>
* Travis Wheeler <twheeler@arizona.edu>
* Jeb Rosen <jebrosen@arizona.edu>
