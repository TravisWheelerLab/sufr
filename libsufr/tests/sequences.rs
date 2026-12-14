//! A build from sequences in memory gives the file that the same
//! sequences give from a FASTA file.

use libsufr::{BuildError, SuffixArray, SuffixArrayBuilder};
use std::fs;
use tempfile::NamedTempFile;

type Result<T, E = Box<dyn std::error::Error>> = std::result::Result<T, E>;

/// Build `fasta` from a file and `sequences` from memory, and check
/// that the two files are the same.
fn check(fasta: &str, sequences: &[(&str, &str)]) -> Result<()> {
    let input = NamedTempFile::new()?;
    fs::write(input.path(), fasta)?;
    let from_file = NamedTempFile::new()?;
    SuffixArrayBuilder::from_sequence_file(input.path(), b'%')?
        .with_write_lcp(true)
        .build_to_file(from_file.path())?;

    let from_memory = NamedTempFile::new()?;
    SuffixArrayBuilder::from_sequences(sequences.iter().copied(), b'%')
        .with_write_lcp(true)
        .build_to_file(from_memory.path())?;

    assert_eq!(fs::read(from_memory.path())?, fs::read(from_file.path())?);
    Ok(())
}

#[test]
fn from_sequences_gives_the_file_of_the_same_fasta() -> Result<()> {
    check(
        ">seq0\nACGTNNACGT\n>seq1\nggatc\n>seq2\nTTTT\n",
        &[("seq0", "ACGTNNACGT"), ("seq1", "ggatc"), ("seq2", "TTTT")],
    )
}

#[test]
fn from_sequences_takes_an_empty_sequence() -> Result<()> {
    check(
        ">first\nACGT\n>empty\n>last\nGATTACA\n",
        &[("first", "ACGT"), ("empty", ""), ("last", "GATTACA")],
    )?;
    check(
        ">first\nACGT\n>empty\n",
        &[("first", "ACGT"), ("empty", "")],
    )
}

#[test]
fn from_sequences_takes_one_sequence() -> Result<()> {
    let output = NamedTempFile::new()?;
    SuffixArrayBuilder::from_sequences([("banana", b"BANANA".as_slice())], b'%')
        .build_to_file(output.path())?;
    let suffix_array = SuffixArray::open(output.path())?;
    assert_eq!(suffix_array.text(0..7)?, b"BANANA$".as_slice());
    assert_eq!(suffix_array.suffixes(0..7)?, [6, 5, 3, 1, 0, 4, 2]);
    Ok(())
}

#[test]
fn from_sequences_refuses_no_sequence() -> Result<()> {
    let output = NamedTempFile::new()?;
    let sequences: [(&str, &str); 0] = [];
    let result = SuffixArrayBuilder::from_sequences(sequences, b'%')
        .build_to_file(output.path());
    assert!(matches!(result, Err(BuildError::NoSequences)), "{result:?}");
    Ok(())
}

#[test]
fn from_sequences_refuses_the_delimiter_in_a_sequence() -> Result<()> {
    let output = NamedTempFile::new()?;
    let sequences = [("one", "AC%GT"), ("two", "GGATC")];
    let result = SuffixArrayBuilder::from_sequences(sequences, b'%')
        .build_to_file(output.path());
    assert!(
        matches!(
            result,
            Err(BuildError::DelimiterInSequence {
                delimiter: b'%',
                count: 1
            })
        ),
        "{result:?}"
    );
    Ok(())
}
