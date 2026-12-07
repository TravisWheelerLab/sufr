//! A build from a text in memory: what `from_data` accepts gives the
//! file a sequence file gives, and what breaks its rules is an error.

use libsufr::{BuildError, SuffixArrayBuilder};
use std::fs;
use tempfile::NamedTempFile;

type Result<T, E = Box<dyn std::error::Error>> = std::result::Result<T, E>;

fn named(starts: &[usize]) -> Vec<(usize, String)> {
    starts
        .iter()
        .enumerate()
        .map(|(i, &start)| (start, format!("seq{i}")))
        .collect()
}

/// The reason a build of `text` and the sequences at `starts` gives for
/// refusing them.
fn refusal(text: &[u8], starts: &[usize]) -> String {
    let result =
        SuffixArrayBuilder::from_data(text.to_vec(), named(starts)).build_in_memory();
    match result {
        Err(BuildError::Data { reason }) => reason,
        Err(other) => panic!("another error: {other}"),
        Ok(_) => panic!("the build accepted {:?}", String::from_utf8_lossy(text)),
    }
}

#[test]
fn from_data_gives_the_file_of_the_same_sequences_in_fasta() -> Result<()> {
    let fasta = NamedTempFile::new()?;
    fs::write(
        fasta.path(),
        ">seq0\nACGTNNACGT\n>seq1\nggatc\n>seq2\nTTTT\n",
    )?;
    let from_file = NamedTempFile::new()?;
    SuffixArrayBuilder::from_sequence_file(fasta.path(), b'%')?
        .with_write_lcp(true)
        .build_to_file(from_file.path())?;

    let text = b"ACGTNNACGT%ggatc%TTTT$".to_vec();
    let from_data = NamedTempFile::new()?;
    SuffixArrayBuilder::from_data(text, named(&[0, 11, 17]))
        .with_write_lcp(true)
        .build_to_file(from_data.path())?;

    assert_eq!(fs::read(from_data.path())?, fs::read(from_file.path())?);
    Ok(())
}

#[test]
fn from_data_takes_one_sequence() -> Result<()> {
    let suffix_array = SuffixArrayBuilder::from_data(b"BANANA$".to_vec(), named(&[0]))
        .build_in_memory()?;
    assert_eq!(suffix_array.suffixes(0..7)?, [6, 5, 3, 1, 0, 4, 2]);
    Ok(())
}

// the last sequence of a FASTA file can be empty, and it then starts at
// the sentinel
#[test]
fn from_data_takes_an_empty_last_sequence() -> Result<()> {
    let suffix_array =
        SuffixArrayBuilder::from_data(b"ACGT%$".to_vec(), named(&[0, 5]))
            .build_in_memory()?;
    assert_eq!(suffix_array.header().num_suffixes, 6);
    Ok(())
}

#[test]
fn a_text_without_the_sentinel_is_refused() {
    assert!(refusal(b"ACGT", &[0]).contains("does not end in the sentinel"));
    assert!(refusal(b"", &[0]).contains("does not end in the sentinel"));
}

#[test]
fn a_text_with_no_sequence_is_refused() {
    assert!(refusal(b"ACGT$", &[]).contains("no sequence is given"));
}

#[test]
fn a_first_sequence_not_at_0_is_refused() {
    assert!(refusal(b"ACGT$", &[1]).contains("starts at 1, not at 0"));
}

#[test]
fn sequences_out_of_order_are_refused() {
    let reason = refusal(b"ACGT%ACGT%ACGT$", &[0, 10, 5]);
    assert!(reason.contains("'seq2' starts at 5"), "{reason}");
    let reason = refusal(b"ACGT%ACGT$", &[0, 5, 5]);
    assert!(reason.contains("'seq2' starts at 5"), "{reason}");
}

#[test]
fn a_sequence_past_the_end_is_refused() {
    let reason = refusal(b"ACGT%ACGT$", &[0, 5, 10]);
    assert!(reason.contains("past the end of the text"), "{reason}");
}

#[test]
fn two_delimiters_are_refused() {
    let reason = refusal(b"ACGT%ACGT#ACGT$", &[0, 5, 10]);
    assert!(reason.contains("one delimiter must join"), "{reason}");
}

// a start that is off by one puts a sequence byte where the delimiter
// should be
#[test]
fn a_start_beside_the_delimiter_is_refused() {
    let reason = refusal(b"ACGT%ACGT%ACGT$", &[0, 5, 11]);
    assert!(reason.contains("one delimiter must join"), "{reason}");
}

#[test]
fn from_sequences_gives_the_file_of_the_same_sequences_in_fasta() -> Result<()> {
    let fasta = NamedTempFile::new()?;
    fs::write(
        fasta.path(),
        ">seq0\nACGTNNACGT\n>seq1\nggatc\n>seq2\nTTTT\n",
    )?;
    let from_file = NamedTempFile::new()?;
    SuffixArrayBuilder::from_sequence_file(fasta.path(), b'%')?
        .with_write_lcp(true)
        .build_to_file(from_file.path())?;

    let sequences = [("seq0", "ACGTNNACGT"), ("seq1", "ggatc"), ("seq2", "TTTT")];
    let from_sequences = NamedTempFile::new()?;
    SuffixArrayBuilder::from_sequences(sequences, b'%')
        .with_write_lcp(true)
        .build_to_file(from_sequences.path())?;

    assert_eq!(
        fs::read(from_sequences.path())?,
        fs::read(from_file.path())?
    );
    Ok(())
}

#[test]
fn from_sequences_joins_them_as_from_data_expects() -> Result<()> {
    let sequences = vec![
        ("first".to_string(), b"ACGT".to_vec()),
        ("empty".to_string(), Vec::new()),
        ("last".to_string(), b"GATTACA".to_vec()),
    ];
    let joined = SuffixArrayBuilder::from_sequences(sequences, b'%')
        .with_write_lcp(true)
        .build_in_memory()?;
    let given = SuffixArrayBuilder::from_data(
        b"ACGT%%GATTACA$".to_vec(),
        vec![
            (0, "first".to_string()),
            (5, "empty".to_string()),
            (6, "last".to_string()),
        ],
    )
    .with_write_lcp(true)
    .build_in_memory()?;

    assert_eq!(joined.header(), given.header());
    assert_eq!(joined.text(0..14)?, b"ACGT%%GATTACA$".as_slice());
    assert_eq!(joined.suffixes(0..14)?, given.suffixes(0..14)?);
    assert_eq!(joined.lcps(0..14)?, given.lcps(0..14)?);
    Ok(())
}

#[test]
fn from_sequences_takes_one_sequence() -> Result<()> {
    let sequences = [("banana", b"BANANA".as_slice())];
    let suffix_array =
        SuffixArrayBuilder::from_sequences(sequences, b'%').build_in_memory()?;
    assert_eq!(suffix_array.text(0..7)?, b"BANANA$".as_slice());
    assert_eq!(suffix_array.suffixes(0..7)?, [6, 5, 3, 1, 0, 4, 2]);
    Ok(())
}

#[test]
fn from_sequences_refuses_no_sequence() {
    let sequences: [(&str, &str); 0] = [];
    let result = SuffixArrayBuilder::from_sequences(sequences, b'%').build_in_memory();
    assert!(
        matches!(&result, Err(BuildError::Data { reason }) if reason.contains("no sequence")),
        "{:?}",
        result.err()
    );
}

#[test]
fn from_sequences_refuses_the_delimiter_in_a_sequence() {
    let sequences = [("one", "AC%GT"), ("two", "GGATC")];
    let result = SuffixArrayBuilder::from_sequences(sequences, b'%').build_in_memory();
    assert!(
        matches!(
            result,
            Err(BuildError::DelimiterInSequence {
                delimiter: b'%',
                count: 1
            })
        ),
        "{:?}",
        result.err()
    );
}

#[test]
fn a_build_to_file_refuses_them_too() -> Result<()> {
    let output = NamedTempFile::new()?;
    let result = SuffixArrayBuilder::from_data(b"ACGT".to_vec(), named(&[0]))
        .build_to_file(output.path());
    assert!(matches!(result, Err(BuildError::Data { .. })));
    Ok(())
}
