//! Collections of genomes built under several flag sets, checked against a
//! suffix array from prefix doubling and LCPs from Kasai's walk. Their
//! suffixes share thousands of bytes, too many for the comparison sort of
//! the oracle.

use fastrand::Rng;
use libsufr::{SuffixArray, SuffixArrayBuilder};
use std::fs;
use tempfile::NamedTempFile;

type Result<T, E = Box<dyn std::error::Error>> = std::result::Result<T, E>;

fn dna(rng: &mut Rng, len: usize) -> Vec<u8> {
    (0..len).map(|_| b"ACGT"[rng.usize(..4)]).collect()
}

/// The suffixes of `text` in order, by prefix doubling.
fn suffix_array(text: &[u8]) -> Vec<usize> {
    let n = text.len();
    let mut rank: Vec<usize> = text.iter().map(|&b| b as usize).collect();
    let mut sa: Vec<usize> = (0..n).collect();
    let mut h = 1;
    loop {
        let key = |i: usize| (rank[i], rank.get(i + h).map_or(0, |&r| r + 1));
        sa.sort_unstable_by_key(|&i| key(i));
        let mut next = vec![0; n];
        for k in 1..n {
            next[sa[k]] = next[sa[k - 1]] + usize::from(key(sa[k - 1]) != key(sa[k]));
        }
        rank = next;
        if rank[sa[n - 1]] == n - 1 {
            return sa;
        }
        h *= 2;
    }
}

/// The LCP of each suffix in `sa` with the one before it, by Kasai's walk.
fn lcps(text: &[u8], sa: &[usize]) -> Vec<usize> {
    let n = text.len();
    let mut rank = vec![0; n];
    for (k, &i) in sa.iter().enumerate() {
        rank[i] = k;
    }
    let mut lcp = vec![0; n];
    let mut l = 0usize;
    for i in 0..n {
        if rank[i] == 0 {
            l = 0;
            continue;
        }
        let j = sa[rank[i] - 1];
        while i + l < n && j + l < n && text[i + l] == text[j + l] {
            l += 1;
        }
        lcp[rank[i]] = l;
        l = l.saturating_sub(1);
    }
    lcp
}

/// How one build differs from the default, besides writing LCPs.
#[derive(Debug, Clone, Copy, Default)]
struct Flags {
    starts: Option<&'static [u8]>,
    memory_budget: Option<usize>,
    force_64bit: bool,
}

fn check(name: &str, records: &[Vec<u8>]) -> Result<()> {
    let mut fasta = Vec::new();
    let mut text = Vec::new();
    for (k, record) in records.iter().enumerate() {
        fasta.extend_from_slice(format!(">r{k}\n").as_bytes());
        fasta.extend_from_slice(record);
        fasta.push(b'\n');
        if k > 0 {
            text.push(b'%');
        }
        text.extend_from_slice(record);
    }
    text.push(b'$');
    let input = NamedTempFile::new()?;
    fs::write(input.path(), &fasta)?;
    let sa = suffix_array(&text);
    let lcp = lcps(&text, &sa);

    let flag_sets = [
        Flags::default(),
        Flags {
            starts: Some(b"ACGT"),
            ..Flags::default()
        },
        Flags {
            memory_budget: Some(text.len() / 3),
            ..Flags::default()
        },
        Flags {
            force_64bit: true,
            ..Flags::default()
        },
    ];
    for flags in flag_sets {
        let label = format!("{name} {flags:?}");
        let mut builder = SuffixArrayBuilder::from_sequence_file(input.path(), b'%')?
            .with_write_lcp(true)
            .with_force_64bit(flags.force_64bit);
        if let Some(starts) = flags.starts {
            builder = builder.with_starts(starts);
        }
        if let Some(bytes) = flags.memory_budget {
            builder = builder.with_memory_budget(bytes);
        }
        let output = NamedTempFile::new()?;
        builder.build_to_file(output.path())?;

        // the kept suffixes, and the LCP of each with the kept one before
        // it: the least LCP over the full array between them
        let kept = |i: usize| {
            flags
                .starts
                .is_none_or(|starts| text[i] == b'$' || starts.contains(&text[i]))
        };
        let mut want_sa = vec![];
        let mut want_lcp = vec![];
        let mut least = 0;
        for (k, &i) in sa.iter().enumerate() {
            least = if want_sa.is_empty() {
                0
            } else {
                least.min(lcp[k])
            };
            if kept(i) {
                want_sa.push(i);
                want_lcp.push(least);
                least = usize::MAX;
            }
        }

        let built = SuffixArray::open(output.path())?;
        let n = want_sa.len();
        assert_eq!(built.header().num_suffixes, n, "{label}: num_suffixes");
        let got_sa = built.suffixes(0..n)?;
        let got_lcp = built.lcps(0..n)?;
        // not assert_eq on the arrays, which would print them whole
        if let Some(rank) = (0..n).find(|&r| got_sa[r] != want_sa[r]) {
            panic!("{label}: suffix at rank {rank}");
        }
        if let Some(rank) = (0..n).find(|&r| got_lcp[r] != want_lcp[r]) {
            panic!(
                "{label}: lcp at rank {rank} is {}, not {}",
                got_lcp[rank], want_lcp[rank]
            );
        }
    }
    Ok(())
}

/// Copies of one genome, a base changed in a few and a run of N in a few
/// others. The dictionary holds a small part of the text, so the suffixes
/// are sorted on phrase keys.
#[test]
fn similar_genomes() -> Result<()> {
    let mut rng = Rng::with_seed(7);
    let genome = dna(&mut rng, 3000);
    let mut records = vec![];
    for k in 0..60 {
        let mut copy = genome.clone();
        if k % 13 == 5 {
            let at = rng.usize(..copy.len());
            copy[at] = b"ACGT"[rng.usize(..4)];
        }
        if k % 17 == 3 {
            let at = rng.usize(..copy.len() - 300);
            copy[at..at + 200].fill(b'N');
        }
        records.push(copy);
    }
    check("similar genomes", &records)
}

/// Copies of one genome, with a run of N of 5,000 in a few: a phrase too
/// long for phrase keys.
#[test]
fn similar_genomes_with_a_long_run() -> Result<()> {
    let mut rng = Rng::with_seed(11);
    let genome = dna(&mut rng, 3000);
    let mut records = vec![];
    for k in 0..60 {
        let mut copy = genome.clone();
        if k % 17 == 3 {
            let at = rng.usize(..copy.len());
            copy.splice(at..at, std::iter::repeat_n(b'N', 5000));
        }
        records.push(copy);
    }
    check("similar genomes, long run", &records)
}

/// Copies of one genome with a base changed about every 50. The phrases of
/// the dictionary add up to more than a twentieth of the text, so runs of
/// equal keys are ordered by anchor ranks.
#[test]
fn diverse_genomes() -> Result<()> {
    let mut rng = Rng::with_seed(11);
    let genome = dna(&mut rng, 3000);
    let mut records = vec![];
    for _ in 0..20 {
        let mut copy = genome.clone();
        for _ in 0..60 {
            let at = rng.usize(..copy.len());
            copy[at] = b"ACGT"[rng.usize(..4)];
        }
        records.push(copy);
    }
    check("diverse genomes", &records)
}

/// Long stretches with a short period, some after a run of T. A stretch
/// has few distinct windows and so few anchors, so runs of equal keys
/// inside one can reach the merge sort.
#[test]
fn stretches_with_a_short_period() -> Result<()> {
    let mut rng = Rng::with_seed(13);
    let mut records = vec![];
    for k in 0..12 {
        let mut record = dna(&mut rng, 200);
        let unit: &[u8] = [&b"AC"[..], b"ACG", b"NA"][k % 3];
        let copies = [40, 300, 2500][k % 3];
        if k % 2 == 0 {
            record.extend(std::iter::repeat_n(b'T', 30));
        }
        for _ in 0..copies {
            record.extend_from_slice(unit);
        }
        record.extend(dna(&mut rng, 100));
        records.push(record);
    }
    check("stretches with a short period", &records)
}
