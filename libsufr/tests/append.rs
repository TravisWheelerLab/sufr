//! Appending sequences to a file must write the bytes that building all
//! the sequences at once writes.

use libsufr::{
    AppendError, BuildError, SeedMask, SoftMask, SuffixArray, SuffixArrayAppender,
    SuffixArrayBuilder,
};
use std::{fs, path::Path};
use tempfile::TempDir;

type Result<T, E = Box<dyn std::error::Error>> = std::result::Result<T, E>;

/// The flags of one build and of the appends to it.
#[derive(Clone, Copy, Debug)]
struct Flags {
    soft_mask: SoftMask,
    starts: Option<&'static [u8]>,
    delimiter: u8,
    lcp: bool,
    force_64bit: bool,
    partitions: usize,
    seed_mask: Option<&'static str>,

    /// `None` for the default.
    memory_budget: Option<usize>,
}

const DEFAULT: Flags = Flags {
    soft_mask: SoftMask::Fold,
    starts: None,
    delimiter: b'%',
    lcp: true,
    force_64bit: false,
    partitions: 1024,
    seed_mask: None,
    memory_budget: None,
};

/// A FASTA file of `sequences`, named from `first` on.
fn write_fasta(path: &Path, sequences: &[String], first: usize) -> Result<()> {
    let mut fasta = String::new();
    for (i, sequence) in sequences.iter().enumerate() {
        fasta.push_str(&format!(">s{}\n{sequence}\n", first + i));
    }
    Ok(fs::write(path, fasta)?)
}

fn build(fasta: &Path, out: &Path, flags: Flags) -> Result<()> {
    let mut builder = SuffixArrayBuilder::from_sequence_file(fasta, flags.delimiter)?
        .with_soft_mask(flags.soft_mask)
        .with_write_lcp(flags.lcp)
        .with_force_64bit(flags.force_64bit)
        .with_num_partitions(flags.partitions);
    if let Some(starts) = flags.starts {
        builder = builder.with_starts(starts);
    }
    if let Some(mask) = flags.seed_mask {
        builder = builder.with_seed_mask(mask.parse::<SeedMask>()?);
    }
    if let Some(bytes) = flags.memory_budget {
        builder = builder.with_memory_budget(bytes);
    }
    Ok(builder.build_to_file(out)?)
}

fn append(index: &Path, fasta: &Path, out: &Path, flags: Flags) -> Result<()> {
    let mut appender =
        SuffixArrayAppender::from_sequence_file(index, fasta, flags.delimiter)?
            .with_num_partitions(flags.partitions);
    if let Some(bytes) = flags.memory_budget {
        appender = appender.with_memory_budget(bytes);
    }
    Ok(appender.append_to_file(out)?)
}

/// Fail with the first difference between the two files, by part.
fn assert_same(appended: &Path, built: &Path, label: &str) -> Result<()> {
    if fs::read(appended)? == fs::read(built)? {
        return Ok(());
    }
    let (a, b) = (SuffixArray::open(appended)?, SuffixArray::open(built)?);
    assert_eq!(a.header(), b.header(), "{label}: header");
    let n = b.header().num_suffixes;
    assert_eq!(
        a.text(0..b.header().text_len)?,
        b.text(0..b.header().text_len)?,
        "{label}: text"
    );
    assert_eq!(a.suffixes(0..n)?, b.suffixes(0..n)?, "{label}: suffixes");
    if b.header().has_lcp() {
        assert_eq!(a.lcps(0..n)?, b.lcps(0..n)?, "{label}: lcps");
    }
    panic!("{label}: the files differ outside the header, text and arrays");
}

/// Build the first batch, append each later batch to the same file,
/// and compare the file after each append with a build of the batches
/// so far.
fn check(batches: &[Vec<String>], flags: Flags) -> Result<()> {
    let dir = TempDir::new()?;
    let label = format!("{batches:.60?} {flags:?}");
    let part = dir.path().join("part.fa");
    let whole = dir.path().join("whole.fa");
    let index = dir.path().join("index.sufr");
    let built = dir.path().join("built.sufr");

    let mut so_far = batches[0].clone();
    write_fasta(&part, &so_far, 0)?;
    build(&part, &index, flags)?;
    for batch in &batches[1..] {
        write_fasta(&part, batch, so_far.len())?;
        append(&index, &part, &index, flags)?;

        so_far.extend_from_slice(batch);
        write_fasta(&whole, &so_far, 0)?;
        build(&whole, &built, flags)?;
        assert_same(&index, &built, &label)?;
    }
    Ok(())
}

/// Every way to set the flags that changes what the merge does.
fn flag_sets() -> Vec<Flags> {
    let mut sets = vec![];
    for starts in [None, Some(&b"ACGT"[..])] {
        for lcp in [true, false] {
            for (partitions, memory_budget) in
                [(1024, None), (1, None), (5, Some(48)), (64, Some(1))]
            {
                sets.push(Flags {
                    starts,
                    lcp,
                    partitions,
                    memory_budget,
                    ..DEFAULT
                });
            }
        }
    }
    sets.push(Flags {
        force_64bit: true,
        ..DEFAULT
    });
    sets.push(Flags {
        soft_mask: SoftMask::Preserve,
        ..DEFAULT
    });
    sets.push(Flags {
        soft_mask: SoftMask::Replace(b'N'),
        starts: Some(b"ACGT"),
        ..DEFAULT
    });
    sets
}

fn batches(batches: &[&[&str]]) -> Vec<Vec<String>> {
    batches
        .iter()
        .map(|batch| batch.iter().map(|s| s.to_string()).collect())
        .collect()
}

fn small() -> Vec<Vec<Vec<String>>> {
    vec![
        batches(&[&["ACGT"], &["ACGT"]]),
        batches(&[&["ACGTACGT"], &["TTGACG", "ACGT"]]),
        // the old text ends as an earlier sequence does
        batches(&[&["ACGT", "GGACGT"], &["ACGT"]]),
        batches(&[&["GGACGT", "ACGT"], &["CCC"]]),
        batches(&[&["ACGT", "ACGT"], &["ACGA"], &["ACGT", "ACGT"]]),
        // the old text repeats across sequences, so the tail
        // to sort again is longer than the last sequence
        batches(&[&["AC", "AC", "AC", "AC"], &["AC"], &["AC", "AC"]]),
        batches(&[&["TTT", "ACG", "TACG", "ACG", "TACG"], &["A"], &["TACG"]]),
        // the new sequences sort before, among and after the old
        batches(&[&["CCCC", "GGGG"], &["AAAA"], &["TTTT"], &["CCGG"]]),
        batches(&[&["AAAAAAAA"], &["AAAA"], &["AAAAAAAAAAAA"]]),
        // soft-masked and unindexed bytes
        batches(&[&["ACgtNNac", "nnACGT"], &["acgtNNACgt"], &["NNNN", "ACGN"]]),
        batches(&[&["NNNN"], &["NNNN"], &["ACGT"]]),
        // one-byte and repeated sequences
        batches(&[&["A"], &["A"], &["A"], &["C"]]),
    ]
}

#[test]
fn small_cases() -> Result<()> {
    for case in &small() {
        for flags in flag_sets() {
            check(case, flags)?;
        }
    }
    Ok(())
}

/// A stream of pseudorandom numbers, the same on every run.
struct Random(u64);

impl Random {
    fn below(&mut self, n: usize) -> usize {
        // xorshift64*
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        (self.0.wrapping_mul(0x2545_F491_4F6C_DD1D) >> 33) as usize % n
    }

    fn sequence(&mut self, alphabet: &[u8], len: usize) -> String {
        (0..len)
            .map(|_| alphabet[self.below(alphabet.len())] as char)
            .collect()
    }
}

/// Up to four batches of up to five sequences of `alphabet`, each up to
/// `max_len` long. Some are copies or ends of earlier ones, which with a
/// small alphabet makes ties that run across delimiters.
fn random_batches(
    random: &mut Random,
    alphabet: &[u8],
    max_len: usize,
) -> Vec<Vec<String>> {
    let mut all: Vec<String> = vec![];
    let mut case_batches = vec![];
    for _ in 0..1 + random.below(4) {
        let mut batch = vec![];
        for _ in 0..1 + random.below(5) {
            let sequence = match random.below(4) {
                0 if !all.is_empty() => all[random.below(all.len())].clone(),
                1 if !all.is_empty() => {
                    let other = &all[random.below(all.len())];
                    other[random.below(other.len())..].to_string()
                }
                _ => {
                    let len = 1 + random.below(max_len);
                    random.sequence(alphabet, len)
                }
            };
            all.push(sequence.clone());
            batch.push(sequence);
        }
        case_batches.push(batch);
    }
    case_batches
}

#[test]
fn random_cases() -> Result<()> {
    let mut random = Random(0x9E37_79B9_7F4A_7C15);
    let flag_sets = flag_sets();
    for case in 0..300 {
        let alphabet: &[u8] = [&b"AC"[..], b"ACGT", b"ACGTNacgt"][case % 3];
        let case_batches = random_batches(&mut random, alphabet, 12);
        check(&case_batches, flag_sets[case % flag_sets.len()])?;
    }
    Ok(())
}

/// Masks with short and long gaps, of few and many care positions, and
/// one that spans more than a key of DNA holds.
const SEED_MASKS: [&str; 7] = [
    "101",
    "1101",
    "1011",
    "10001",
    "110011",
    "11111011111",
    "1100000000000000000000011",
];

/// The flag sets of `flag_sets`, each with a seed mask.
fn masked_flag_sets() -> Vec<Flags> {
    let mut sets = vec![];
    for (i, flags) in flag_sets().into_iter().enumerate() {
        sets.push(Flags {
            seed_mask: Some(SEED_MASKS[i % SEED_MASKS.len()]),
            ..flags
        });
    }
    sets
}

#[test]
fn seed_mask_small_cases() -> Result<()> {
    for case in &small() {
        for seed_mask in SEED_MASKS {
            for lcp in [true, false] {
                for (partitions, memory_budget) in [(1024, None), (5, Some(48))] {
                    check(
                        case,
                        Flags {
                            seed_mask: Some(seed_mask),
                            lcp,
                            partitions,
                            memory_budget,
                            ..DEFAULT
                        },
                    )?;
                }
            }
        }
    }
    Ok(())
}

#[test]
fn seed_mask_random_cases() -> Result<()> {
    let mut random = Random(0x5EED_5EED_5EED_5EED);
    let flag_sets = masked_flag_sets();
    for case in 0..600 {
        // sequences shorter and longer than the masks
        let alphabet: &[u8] = [&b"AC"[..], b"ACGT", b"ACGTNacgt"][case % 3];
        let max_len = [3, 12, 40][case / 3 % 3];
        let case_batches = random_batches(&mut random, alphabet, max_len);
        let flags = Flags {
            seed_mask: Some(SEED_MASKS[case % SEED_MASKS.len()]),
            ..flag_sets[case / 7 % flag_sets.len()]
        };
        check(&case_batches, flags)?;
    }
    Ok(())
}

#[test]
fn seed_mask_old_suffix_array_of_several_blocks() -> Result<()> {
    // long runs of equal masked keys, and an old suffix array of more
    // than one block
    let mut random = Random(0x0F1E_2D3C_4B5A_6978);
    let long = random.sequence(b"ACGT", 700_000);
    let case = vec![
        vec![long.clone(), random.sequence(b"AC", 400_000), long],
        vec![random.sequence(b"ACGT", 50_000), random.sequence(b"AC", 9)],
    ];
    for seed_mask in ["1101", "1100000000000000000000011"] {
        check(
            &case,
            Flags {
                seed_mask: Some(seed_mask),
                partitions: 7,
                ..DEFAULT
            },
        )?;
    }
    Ok(())
}

#[test]
fn long_repeats() -> Result<()> {
    // sequences that share runs far longer than a sort key, and than
    // the least LCP the LCP cache holds
    let mut random = Random(0x0123_4567_89AB_CDEF);
    let unit = random.sequence(b"ACGT", 6000);
    let variant = |random: &mut Random| {
        let mut bytes = unit.clone().into_bytes();
        for _ in 0..3 {
            let at = random.below(bytes.len());
            bytes[at] = b"ACGT"[random.below(4)];
        }
        String::from_utf8(bytes).unwrap()
    };
    let case = vec![
        vec![variant(&mut random), random.sequence(b"ACGT", 3000)],
        vec![variant(&mut random)],
        vec![unit.clone(), variant(&mut random), unit[2000..].to_string()],
    ];
    for flags in [
        DEFAULT,
        Flags {
            lcp: false,
            starts: Some(b"ACGT"),
            partitions: 16,
            memory_budget: Some(1 << 14),
            ..DEFAULT
        },
    ] {
        check(&case, flags)?;
    }
    Ok(())
}

#[test]
fn old_suffix_array_of_several_blocks() -> Result<()> {
    // the old suffix array is read a block of 2^20 suffixes at a time,
    // from wherever the suffixes of a partition start
    let mut random = Random(0xFEDC_BA98_7654_3210);
    let long = random.sequence(b"ACGT", 1_200_000);
    let case = vec![
        vec![long.clone(), random.sequence(b"ACGT", 900_000), long],
        vec![random.sequence(b"ACGT", 50_000)],
    ];
    check(
        &case,
        Flags {
            partitions: 7,
            ..DEFAULT
        },
    )
}

/// The records of a FASTA file as lines of text.
fn records(path: &str) -> Result<Vec<String>> {
    let fasta = fs::read_to_string(path)?;
    Ok(fasta
        .split('>')
        .skip(1)
        .map(|record| format!(">{record}"))
        .collect())
}

#[test]
fn protein_file_in_three_parts() -> Result<()> {
    let records = records("../data/inputs/uniprot.fa")?;
    assert!(records.len() >= 3);
    let dir = TempDir::new()?;
    let part = dir.path().join("part.fa");
    let index = dir.path().join("index.sufr");
    let built = dir.path().join("built.sufr");
    let flags = Flags {
        partitions: 16,
        ..DEFAULT
    };

    let cuts = [0, records.len() / 2, records.len() - 1, records.len()];
    fs::write(&part, records[cuts[0]..cuts[1]].concat())?;
    build(&part, &index, flags)?;
    for cut in cuts[1..].windows(2) {
        fs::write(&part, records[cut[0]..cut[1]].concat())?;
        append(&index, &part, &index, flags)?;
    }
    build(Path::new("../data/inputs/uniprot.fa"), &built, flags)?;
    assert_same(&index, &built, "uniprot")
}

#[test]
fn widens_a_32_bit_file() -> Result<()> {
    let dir = TempDir::new()?;
    let (old, new, whole) = (
        dir.path().join("old.fa"),
        dir.path().join("new.fa"),
        dir.path().join("whole.fa"),
    );
    let sequences: Vec<String> = ["ACGTACGA", "TTGACGT", "ACGT", "GACGT"]
        .map(String::from)
        .to_vec();
    write_fasta(&old, &sequences[..2], 0)?;
    write_fasta(&new, &sequences[2..], 2)?;
    write_fasta(&whole, &sequences, 0)?;

    let index = dir.path().join("index.sufr");
    let appended = dir.path().join("appended.sufr");
    let built = dir.path().join("built.sufr");
    build(&old, &index, DEFAULT)?;
    SuffixArrayAppender::from_sequence_file(&index, &new, b'%')?
        .with_force_64bit(true)
        .append_to_file(&appended)?;
    build(
        &whole,
        &built,
        Flags {
            force_64bit: true,
            ..DEFAULT
        },
    )?;
    assert_same(&appended, &built, "widened")?;

    // the existing file is as it was
    let rebuilt = dir.path().join("rebuilt.sufr");
    build(&old, &rebuilt, DEFAULT)?;
    assert_same(&index, &rebuilt, "existing file")
}

#[test]
fn refuses_what_it_cannot_merge() -> Result<()> {
    let dir = TempDir::new()?;
    let fasta = dir.path().join("in.fa");
    let empty = dir.path().join("empty.fa");
    let index = dir.path().join("index.sufr");
    let out = dir.path().join("out.sufr");
    write_fasta(&fasta, &["ACGTACGT".to_string(), "ACG*T".to_string()], 0)?;
    fs::write(&empty, "")?;
    let refused = |index: &Path, fasta: &Path, delimiter: u8| {
        let result = SuffixArrayAppender::from_sequence_file(index, fasta, delimiter)
            .and_then(|appender| appender.append_to_file(&out));
        assert!(
            matches!(result, Err(AppendError::Unsupported { .. })),
            "{result:?}"
        );
        assert!(!out.exists());
    };

    // the added sequences hold so many new bytes that a sort key no
    // longer holds the mask of the file
    let dna = dir.path().join("dna.fa");
    write_fasta(&dna, &["ACGTACGT".to_string()], 0)?;
    SuffixArrayBuilder::from_sequence_file(&dna, b'%')?
        .with_seed_mask(format!("{}01", "1".repeat(20)).parse::<SeedMask>()?)
        .build_to_file(&index)?;
    let protein = dir.path().join("protein.fa");
    write_fasta(&protein, &["ACDEFGHIKLMNPQRSTVWY".to_string()], 0)?;
    let result = SuffixArrayAppender::from_sequence_file(&index, &protein, b'%')
        .and_then(|appender| appender.append_to_file(&out));
    assert!(matches!(result, Err(AppendError::Build(_))), "{result:?}");
    assert!(!out.exists());

    // another delimiter than the file's, and a delimiter below the
    // sentinel
    build(&fasta, &index, DEFAULT)?;
    refused(&index, &fasta, b'+');
    refused(&index, &fasta, b'#');

    // the parser refuses a file with no sequences
    let result = SuffixArrayAppender::from_sequence_file(&index, &empty, b'%');
    assert!(matches!(result, Err(AppendError::Build(_))));

    // `*` sorts between the sentinel and the delimiter `+`
    let flags = Flags {
        delimiter: b'+',
        ..DEFAULT
    };
    build(&fasta, &index, flags)?;
    refused(&index, &fasta, b'+');
    Ok(())
}

#[test]
fn checks_the_added_sequences_as_a_build_does() -> Result<()> {
    let dir = TempDir::new()?;
    let path = |name: &str| dir.path().join(name);
    let (old, new, whole) = (path("old.fa"), path("new.fa"), path("whole.fa"));
    let (index, built, out) =
        (path("index.sufr"), path("built.sufr"), path("out.sufr"));
    let build = |fasta: &Path, out: &Path, general: bool| {
        SuffixArrayBuilder::from_sequence_file(fasta, b'%')?
            .with_general_alphabet(general)
            .with_write_lcp(true)
            .build_to_file(out)
    };
    let append = |index: &Path, general: bool| {
        SuffixArrayAppender::from_sequence_file(index, &new, b'%')?
            .with_general_alphabet(general)
            .append_to_file(&out)
    };

    // added sequences with a character a build refuses
    let old_seqs = ["ACGTACGT".to_string(), "ACG*T".to_string()];
    let new_seqs = ["GGATC".to_string(), "AC-Tacgt".to_string()];
    write_fasta(&old, &old_seqs, 0)?;
    write_fasta(&new, &new_seqs, 2)?;
    write_fasta(&whole, &[old_seqs.clone(), new_seqs.clone()].concat(), 0)?;
    build(&old, &index, false)?;
    match append(&index, false) {
        Err(AppendError::Build(BuildError::Alphabet {
            dna: false,
            characters,
            record,
            position: 3,
        })) => {
            assert_eq!(characters, [(b'-', 1)]);
            assert_eq!(record, "s3");
        }
        other => panic!("{other:?}"),
    }
    assert!(!out.exists());

    // and the general alphabet takes them
    append(&index, true)?;
    build(&whole, &built, true)?;
    assert_same(&out, &built, "general alphabet")?;

    // the check is of the added sequences only, not of the file
    let old_seqs = ["AC.GT".to_string(), "ACG T".to_string()];
    let new_seqs = ["GGATC".to_string(), "ACGTacgt".to_string()];
    write_fasta(&old, &old_seqs, 0)?;
    write_fasta(&new, &new_seqs, 2)?;
    write_fasta(&whole, &[old_seqs, new_seqs].concat(), 0)?;
    build(&old, &index, true)?;
    append(&index, false)?;
    build(&whole, &built, true)?;
    assert_same(&out, &built, "a file of the general alphabet")?;
    Ok(())
}
