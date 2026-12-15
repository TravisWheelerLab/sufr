//! Every small input built under every flag set, checked against a
//! reference that applies the rules to the FASTA bytes and never calls
//! the build.

use libsufr::{SeedMask, SoftMask, SuffixArray, SuffixArrayBuilder};
use std::borrow::Cow;
use std::fs;
use tempfile::NamedTempFile;

type Result<T, E = Box<dyn std::error::Error>> = std::result::Result<T, E>;

const SENTINEL: u8 = b'$';

/// One build of the table.
struct Case {
    input: &'static str,

    soft_mask: SoftMask,

    /// `None` to index every suffix.
    starts: Option<&'static [u8]>,

    delimiter: u8,

    mask: Option<&'static str>,

    general_alphabet: bool,
}

/// The text the build should index: the records joined by the
/// delimiter with the sentinel last, lowercase rewritten by `soft_mask`.
fn reference_text(
    fasta: &[u8],
    delimiter: u8,
    soft_mask: SoftMask,
) -> (Vec<u8>, Vec<usize>, Vec<String>) {
    let mut text = Vec::new();
    let mut starts = Vec::new();
    let mut names = Vec::new();
    for record in fasta.split(|&b| b == b'>').skip(1) {
        let mut lines = record.split(|&b| b == b'\n');
        let header = String::from_utf8_lossy(lines.next().unwrap_or(&[]));
        if !starts.is_empty() {
            text.push(delimiter);
        }
        starts.push(text.len());
        names.push(header.split_whitespace().next().unwrap_or("").to_string());
        for &b in lines.flatten() {
            if b == b'\r' {
                continue;
            }
            text.push(match soft_mask {
                _ if !b.is_ascii_lowercase() => b,
                SoftMask::Fold => b.to_ascii_uppercase(),
                SoftMask::Preserve => b,
                SoftMask::Replace(with) => with,
                other => panic!("no reference for {other:?}"),
            });
        }
    }
    text.push(SENTINEL);
    (text, starts, names)
}

/// The positions the build should index: those starting with a byte of
/// `starts` or the sentinel, or every position.
fn kept(text: &[u8], starts: Option<&[u8]>) -> Vec<usize> {
    (0..text.len())
        .filter(|&p| {
            starts.is_none_or(|starts| text[p] == SENTINEL || starts.contains(&text[p]))
        })
        .collect()
}

/// What the suffix at `p` sorts by: the whole suffix, or the bytes at
/// the mask's positions that fall inside the text.
fn key<'a>(text: &'a [u8], p: usize, mask: Option<&[usize]>) -> Cow<'a, [u8]> {
    match mask {
        Some(positions) => positions
            .iter()
            .map(|&offset| p + offset)
            .take_while(|&i| i < text.len())
            .map(|i| text[i])
            .collect(),
        None => Cow::Borrowed(&text[p..]),
    }
}

/// The number of leading units two keys share.
fn shared(a: &[u8], b: &[u8]) -> usize {
    a.iter().zip(b).take_while(|(x, y)| x == y).count()
}

fn check(case: &Case, force_64bit: bool) -> Result<()> {
    let Case {
        input,
        soft_mask,
        starts: start_bytes,
        delimiter,
        mask,
        general_alphabet,
    } = *case;
    let label = format!(
        "{} soft_mask={soft_mask:?} starts={:?} delimiter={} mask={mask:?} \
         general_alphabet={general_alphabet} force_64bit={force_64bit}",
        if input.starts_with('>') {
            "inline"
        } else {
            input
        },
        start_bytes.map(String::from_utf8_lossy),
        delimiter as char
    );
    // an input starting with > is a FASTA string, not a file name
    let inline;
    let path = if input.starts_with('>') {
        inline = NamedTempFile::new()?;
        fs::write(inline.path(), input)?;
        inline.path().to_string_lossy().to_string()
    } else {
        format!("../data/inputs/{input}.fa")
    };
    let mask = mask.map(str::parse::<SeedMask>).transpose()?;
    let positions = mask.as_ref().map(|m| m.positions().to_vec());

    let (text, starts, names) = reference_text(&fs::read(&path)?, delimiter, soft_mask);
    let mut order = kept(&text, start_bytes);

    // under a mask, suffixes with equal keys go shortest first, which is
    // the latest start first; without one, every key is unique
    order.sort_by(|&a, &b| {
        key(&text, a, positions.as_deref())
            .cmp(&key(&text, b, positions.as_deref()))
            .then(b.cmp(&a))
    });

    let mut builder = SuffixArrayBuilder::from_sequence_file(&path, delimiter)?
        .with_soft_mask(soft_mask)
        .with_force_64bit(force_64bit)
        .with_general_alphabet(general_alphabet)
        .with_write_lcp(true);
    if let Some(start_bytes) = start_bytes {
        builder = builder.with_starts(start_bytes);
    }
    if let Some(mask) = mask {
        builder = builder.with_seed_mask(mask);
    }
    let outfile = NamedTempFile::new()?;
    let outpath = outfile.path().to_string_lossy().to_string();
    builder.build_to_file(&outpath)?;

    let built = SuffixArray::open(&outpath)?;
    let header = built.header();
    assert_eq!(header.text_len, text.len(), "{label}: text_len");
    assert_eq!(built.text(0..text.len())?, text, "{label}: text");
    assert_eq!(header.sequence_starts, starts, "{label}: sequence_starts");
    assert_eq!(header.sequence_names, names, "{label}: sequence_names");
    assert_eq!(header.num_suffixes, order.len(), "{label}: num_suffixes");

    let n = order.len();
    let suffixes = built.suffixes(0..n)?;
    let lcps = built.lcps(0..n)?;
    for rank in 0..n {
        assert_eq!(
            suffixes[rank], order[rank],
            "{label}: suffix at rank {rank}"
        );

        let lcp = if rank == 0 {
            0
        } else {
            shared(
                &key(&text, order[rank - 1], positions.as_deref()),
                &key(&text, order[rank], positions.as_deref()),
            )
        };
        assert_eq!(lcps[rank], lcp, "{label}: lcp at rank {rank}");
    }
    Ok(())
}

const DNA_INPUTS: [&str; 7] = [
    "1",
    "2",
    "3",
    "smol",
    "mostlya1",
    "mostlya2",
    "spaced_input",
];

fn dna(input: &'static str) -> Case {
    Case {
        input,
        soft_mask: SoftMask::Fold,
        starts: Some(b"ACGT"),
        delimiter: b'%',
        mask: None,
        general_alphabet: false,
    }
}

fn bytes(input: &'static str) -> Case {
    Case {
        input,
        soft_mask: SoftMask::Fold,
        starts: None,
        delimiter: b'%',
        mask: None,
        general_alphabet: false,
    }
}

fn table() -> Vec<Case> {
    let mut cases = Vec::new();
    for input in DNA_INPUTS {
        cases.push(dna(input));
        cases.push(bytes(input));
        for soft_mask in [SoftMask::Preserve, SoftMask::Replace(b'N')] {
            cases.push(Case {
                soft_mask,
                ..dna(input)
            });
            cases.push(Case {
                soft_mask,
                ..bytes(input)
            });
        }
    }
    // the input 3 holds N in a sequence
    cases.push(Case {
        delimiter: b'N',
        ..dna("2")
    });
    for input in ["2", "smol", "mostlya1", "mostlya2", "spaced_input"] {
        for mask in ["1", "111", "101", "1101", "11011", "10111011"] {
            cases.push(Case {
                mask: Some(mask),
                ..dna(input)
            });
            cases.push(Case {
                mask: Some(mask),
                ..bytes(input)
            });
        }
    }
    // a key holds 21 characters of DNA at 3 bits and 12 of protein at
    // 5, so a mask's care positions fall short of the key or fill it;
    // the PatternHunter seed is the usual shape
    for input in ["2", "smol", "spaced_input"] {
        for mask in [
            "111111111111111111101",
            "1111111111111111111101",
            "111111111111111111111",
            "111010010100110111",
        ] {
            cases.push(Case {
                mask: Some(mask),
                ..dna(input)
            });
            cases.push(Case {
                mask: Some(mask),
                ..bytes(input)
            });
        }
    }
    // two runs of A, of 12,000 and 9,000, put about 21,000
    // suffixes in one bucket. the bucket holds more than
    // PAR_GRAIN_SIZE suffixes. order_runs splits it where
    // the keys that hold only A end.
    let a_runs = format!(
        ">a\n{long}C{short}GT\n",
        long = "A".repeat(12000),
        short = "A".repeat(9000)
    );
    let a_runs: &'static str = Box::leak(a_runs.into_boxed_str());
    cases.push(dna(a_runs));
    cases.push(bytes(a_runs));
    cases.push(Case {
        mask: Some("101"),
        ..dna(a_runs)
    });
    // two runs of 1200 N with equal remaining lengths, whose LCP is
    // the run plus what follows it
    let n_runs = format!(
        ">r\nACGT{n}\nGATTACATTTT\n{n}\nGATTACA\n",
        n = "N".repeat(1200)
    );
    let n_runs: &'static str = Box::leak(n_runs.into_boxed_str());
    cases.push(dna(n_runs));
    cases.push(bytes(n_runs));
    // runs of N that end at a record boundary, so suffixes start
    // with N and the delimiter from runs of different lengths
    let n_ends = format!(
        ">a\nACGT{long}\n>b\nGATTACA{short}\n>c\nTTGA\n",
        long = "N".repeat(1200),
        short = "N".repeat(1100)
    );
    let n_ends: &'static str = Box::leak(n_ends.into_boxed_str());
    cases.push(dna(n_ends));
    cases.push(bytes(n_ends));
    cases.push(bytes("abba"));
    cases.push(bytes("uniprot"));
    for mask in [
        "10111011",
        "111111111101",
        "1111111111101",
        "111111111111",
        "111010010100110111",
    ] {
        cases.push(Case {
            mask: Some(mask),
            ..bytes("uniprot")
        });
    }
    // ! sorts below $, so ! takes rank 0. rank 0 also pads a key
    // past the end of the text. under the mask, the $ of ACGT$ falls
    // on a position that the mask skips. the padding of ACGT$ then
    // meets the ! of ACGTA!C%CACGT$ at the next care position.
    cases.push(Case {
        general_alphabet: true,
        mask: Some("1111011"),
        ..bytes(">a\nACGTA!C\n>b\nCACGT\n")
    });
    // with $ as the delimiter and no mask, the padding of
    // ACGTACG$ meets the ! of ACGTACG$!ACGTACG$.
    cases.push(Case {
        general_alphabet: true,
        delimiter: SENTINEL,
        ..bytes(">a\nACGTACG\n>b\n!ACGTACG\n")
    });
    cases
}

#[test]
fn every_build_matches_the_reference() -> Result<()> {
    for case in table() {
        check(&case, false)?;
        check(&case, true)?;
    }
    Ok(())
}
