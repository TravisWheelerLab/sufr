//! A build that ranks anchors writes the bytes of one that leaves every
//! run of equal keys to the merge sort.

use libsufr::SuffixArrayBuilder;
use std::fs;
use tempfile::NamedTempFile;

type Result<T, E = Box<dyn std::error::Error>> = std::result::Result<T, E>;

/// A source of numbers that gives the same ones on every run.
struct Random(u64);

impl Random {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }

    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }

    fn dna(&mut self, len: usize) -> String {
        (0..len).map(|_| b"ACGT"[self.below(4)] as char).collect()
    }
}

/// How a case is built, besides with and without anchors.
#[derive(Clone, Copy, Debug)]
struct Flags {
    write_lcp: bool,
    starts: Option<&'static [u8]>,
    partitions: usize,
}

fn flag_sets() -> Vec<Flags> {
    let flags = |write_lcp, starts, partitions| Flags {
        write_lcp,
        starts,
        partitions,
    };
    vec![
        flags(true, None, 1024),
        flags(false, None, 1024),
        flags(true, Some(b"ACGT"), 16),
        flags(true, None, 1),
    ]
}

fn build(fasta: &str, flags: Flags, anchors: bool) -> Result<Vec<u8>> {
    let input = NamedTempFile::new()?;
    fs::write(input.path(), fasta)?;
    let mut builder = SuffixArrayBuilder::from_sequence_file(input.path(), b'%')?
        .with_write_lcp(flags.write_lcp)
        .with_num_partitions(flags.partitions)
        .with_anchors(anchors);
    if let Some(starts) = flags.starts {
        builder = builder.with_starts(starts);
    }
    let output = NamedTempFile::new()?;
    builder.build_to_file(output.path())?;
    Ok(fs::read(output.path())?)
}

fn check(name: &str, fasta: &str) -> Result<()> {
    for flags in flag_sets() {
        let with = build(fasta, flags, true)?;
        let without = build(fasta, flags, false)?;
        // not assert_eq, which would print both files
        assert!(with == without, "{name}, {flags:?}: the files differ");
    }
    Ok(())
}

fn fasta(records: &[String]) -> String {
    records
        .iter()
        .enumerate()
        .map(|(i, record)| format!(">{i}\n{record}\n"))
        .collect()
}

/// Copies of one sequence with a few changes each: long shared prefixes at
/// places scattered over the text.
#[test]
fn similar_sequences() -> Result<()> {
    let mut random = Random(7);
    let base = random.dna(20_000).into_bytes();
    let records: Vec<String> = (0..24)
        .map(|_| {
            let mut copy = base.clone();
            for _ in 0..12 {
                let at = random.below(copy.len());
                copy[at] = b"ACGT"[random.below(4)];
            }
            String::from_utf8(copy).unwrap()
        })
        .collect();
    check("similar sequences", &fasta(&records))
}

/// Runs of one character: one long enough that its suffixes are ordered on
/// all threads, several of one length, runs with the same text after
/// them, runs that end a record and runs of a character below and above
/// what follows.
#[test]
fn runs_of_one_character() -> Result<()> {
    let mut random = Random(13);
    let after = random.dna(300);
    let mut records = vec![
        format!(
            "{}{}{}",
            random.dna(500),
            "N".repeat(70_000),
            random.dna(500)
        ),
        format!("{}{}", random.dna(200), "N".repeat(300)),
        format!("{}{}{after}", random.dna(100), "N".repeat(300)),
        format!("{}{}{after}", random.dna(150), "N".repeat(5_000)),
        format!("{}{}{after}", random.dna(150), "N".repeat(5_000)),
        "N".repeat(64),
        "N".repeat(63),
        format!("{}C{}G", "T".repeat(900), "A".repeat(900)),
        format!("{}A{}T", "G".repeat(700), "C".repeat(700)),
    ];
    for len in [8, 20, 21, 22, 63, 64, 65, 200] {
        for _ in 0..4 {
            records.push(format!(
                "{}{}{}",
                random.dna(40),
                "A".repeat(len),
                random.dna(40)
            ));
        }
    }
    check("runs of one character", &fasta(&records))
}

/// Stretches with a short period hold few anchors or none, so their
/// suffixes are far from one; with and without runs of one character
/// before them.
#[test]
fn stretches_with_a_short_period() -> Result<()> {
    let mut random = Random(19);
    let mut records = vec![];
    for (unit, copies) in [
        ("AC", 6_000),
        ("ACG", 3_000),
        ("AACCT", 2_500),
        ("NA", 4_000),
    ] {
        records.push(format!(
            "{}{}{}",
            random.dna(300),
            unit.repeat(copies),
            random.dna(300)
        ));
        records.push(format!(
            "{}{}{}",
            "N".repeat(30),
            unit.repeat(copies / 2),
            random.dna(50)
        ));
    }
    check("stretches with a short period", &fasta(&records))
}

/// More suffixes than a run may hold with no anchor near, each after a
/// short run of one character, so that the run goes to the merge sort.
#[test]
fn many_short_runs_far_from_an_anchor() -> Result<()> {
    let mut random = Random(23);
    // ten suffixes of each record open with 21 or more of the 30 N
    let records: Vec<String> = (0..220)
        .map(|i| {
            let unit = ["AC", "GT"][i % 2];
            format!("{}{}{}", "N".repeat(30), unit.repeat(2_100), random.dna(20))
        })
        .collect();
    check("many short runs far from an anchor", &fasta(&records))
}
