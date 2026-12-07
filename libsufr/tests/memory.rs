//! A suffix array built in memory gives the answers that the same build
//! gives from its file.

use libsufr::{BuildError, QueryError, SuffixArray, SuffixArrayBuilder};
use std::fs;
use tempfile::{tempdir, NamedTempFile};

type Result<T, E = Box<dyn std::error::Error>> = std::result::Result<T, E>;

/// The options of one build, besides where its output goes.
#[derive(Clone, Copy, Debug, Default)]
struct Options {
    write_lcp: bool,
    starts: Option<&'static [u8]>,
    seed_mask: Option<&'static str>,
    force_64bit: bool,
    memory_budget: Option<usize>,
}

fn builder(input: &str, options: Options) -> Result<SuffixArrayBuilder> {
    let mut builder = SuffixArrayBuilder::from_sequence_file(input, b'%')?
        .with_write_lcp(options.write_lcp)
        .with_force_64bit(options.force_64bit);
    if let Some(starts) = options.starts {
        builder = builder.with_starts(starts);
    }
    if let Some(mask) = options.seed_mask {
        builder = builder.with_seed_mask(mask.parse()?);
    }
    if let Some(bytes) = options.memory_budget {
        builder = builder.with_memory_budget(bytes);
    }
    Ok(builder)
}

/// Build `input` in memory and to a file, and check that the two
/// answer alike.
fn check(input: &str, options: Options, queries: &[&[u8]]) -> Result<()> {
    let case = format!("{input}, {options:?}");
    let in_memory = builder(input, options)?.build_in_memory()?;
    let output = NamedTempFile::new()?;
    builder(input, options)?.build_to_file(output.path())?;
    let from_file = SuffixArray::open(output.path())?;

    assert_eq!(in_memory.header(), from_file.header(), "{case}");
    let header = in_memory.header();
    let (len, num) = (header.text_len, header.num_suffixes);
    // not assert_eq, which would print both arrays
    assert!(
        in_memory.text(0..len)? == from_file.text(0..len)?,
        "{case}: text"
    );
    assert!(
        in_memory.suffixes(0..num)? == from_file.suffixes(0..num)?,
        "{case}: suffixes"
    );
    if options.write_lcp {
        assert!(
            in_memory.lcps(0..num)? == from_file.lcps(0..num)?,
            "{case}: LCPs"
        );
    } else {
        assert!(
            matches!(in_memory.lcps(0..num), Err(QueryError::NoLcp)),
            "{case}"
        );
    }
    assert!(
        matches!(
            in_memory.suffixes(0..num + 1),
            Err(QueryError::OutOfRange { .. })
        ),
        "{case}"
    );

    for query in queries {
        let (ours, theirs) = (in_memory.search(query)?, from_file.search(query)?);
        let query = String::from_utf8_lossy(query);
        assert_eq!(ours.ranks(), theirs.ranks(), "{case}: {query}");
        assert_eq!(ours.suffixes()?, theirs.suffixes()?, "{case}: {query}");
        assert_eq!(ours.locate()?, theirs.locate()?, "{case}: {query}");
        assert_eq!(
            ours.extract(2, Some(8))?,
            theirs.extract(2, Some(8))?,
            "{case}: {query}"
        );
    }
    Ok(())
}

const DNA_QUERIES: &[&[u8]] = &[b"A", b"AC", b"ACGT", b"GATTACA", b"TTTTTTTT", b"N"];

#[test]
fn in_memory_matches_the_file() -> Result<()> {
    for input in [
        "../data/inputs/1.fa",
        "../data/inputs/2.fa",
        "../data/inputs/3.fa",
        "../data/inputs/abba.fa",
        "../data/inputs/long_dna_sequence.fa",
    ] {
        for write_lcp in [false, true] {
            let options = Options {
                write_lcp,
                ..Options::default()
            };
            check(input, options, DNA_QUERIES)?;
        }
    }
    Ok(())
}

#[test]
fn in_memory_matches_the_file_for_protein() -> Result<()> {
    let options = Options {
        write_lcp: true,
        ..Options::default()
    };
    check(
        "../data/inputs/uniprot.fa",
        options,
        &[b"M", b"MK", b"LL", b"ELVIS", b"WWWW"],
    )
}

#[test]
fn in_memory_matches_the_file_with_8_byte_integers() -> Result<()> {
    let options = Options {
        write_lcp: true,
        force_64bit: true,
        ..Options::default()
    };
    check("../data/inputs/long_dna_sequence.fa", options, DNA_QUERIES)
}

// with starts, the array holds fewer suffixes than the text has bytes
#[test]
fn in_memory_matches_the_file_with_starts() -> Result<()> {
    let options = Options {
        write_lcp: true,
        starts: Some(b"AC"),
        ..Options::default()
    };
    check("../data/inputs/long_dna_sequence.fa", options, DNA_QUERIES)
}

#[test]
fn in_memory_matches_the_file_with_a_seed_mask() -> Result<()> {
    let options = Options {
        write_lcp: true,
        seed_mask: Some("1101"),
        ..Options::default()
    };
    check("../data/inputs/long_dna_sequence.fa", options, DNA_QUERIES)
}

// a small budget sorts the buckets in many partitions, so the buckets
// of one partition must land after those of the partitions before it
#[test]
fn in_memory_matches_the_file_over_many_partitions() -> Result<()> {
    for write_lcp in [false, true] {
        let options = Options {
            write_lcp,
            memory_budget: Some(4096),
            ..Options::default()
        };
        check("../data/inputs/long_dna_sequence.fa", options, DNA_QUERIES)?;
    }
    Ok(())
}

#[test]
fn a_build_in_memory_writes_no_file() -> Result<()> {
    let dir = tempdir()?;
    let input = dir.path().join("in.fa");
    fs::copy("../data/inputs/2.fa", &input)?;
    let suffix_array =
        SuffixArrayBuilder::from_sequence_file(&input, b'%')?.build_in_memory()?;
    assert!(suffix_array.header().num_suffixes > 0);
    let names: Vec<_> = fs::read_dir(dir.path())?
        .map(|entry| Ok(entry?.file_name()))
        .collect::<Result<_>>()?;
    assert_eq!(names, ["in.fa"]);
    Ok(())
}

#[test]
fn a_build_in_memory_from_data() -> Result<()> {
    let text = b"ACGTNNACGT$".to_vec();
    let suffix_array =
        SuffixArrayBuilder::from_data(text.clone(), vec![(0, "seq".to_string())])
            .with_write_lcp(true)
            .build_in_memory()?;
    assert_eq!(suffix_array.text(0..text.len())?, text.as_slice());
    assert_eq!(
        suffix_array.suffixes(0..11)?,
        [10, 6, 0, 7, 1, 8, 2, 5, 4, 9, 3]
    );
    assert_eq!(suffix_array.lcps(0..11)?, [0, 0, 4, 0, 3, 0, 2, 0, 1, 0, 1]);
    assert_eq!(suffix_array.search(b"ACGT")?.suffixes()?, [6, 0]);
    Ok(())
}

#[test]
fn a_build_in_memory_returns_the_errors_of_a_build() -> Result<()> {
    let result =
        SuffixArrayBuilder::from_sequence_file("../data/inputs/uniprot.fa", b'%')?
            .with_dna(true)
            .build_in_memory();
    assert!(matches!(result, Err(BuildError::Alphabet { .. })));
    Ok(())
}
