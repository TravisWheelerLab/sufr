//! A parallel reader for uncompressed FASTA files.
//!
//! The file is cut into chunks of a fixed number of bytes, wherever the
//! cuts fall. A first pass over the chunks finds the records and counts
//! their sequence bytes, which gives the place of every chunk in the
//! text. A second pass copies the sequence bytes there. Both passes run
//! one task per chunk, so a record of any length is read in parallel.

use crate::{
    build::{SequenceFileData, SENTINEL_CHARACTER},
    io::read_exact_at,
};
use memchr::{memchr, memchr_iter};
use rayon::prelude::*;
use std::{fs::File, io, mem, path::Path};

/// The bytes of the file one task reads.
pub(crate) const CHUNK_LEN: usize = 1 << 20;

/// A part of a chunk.
enum Piece<'a> {
    /// The rest of a line that starts in an earlier chunk, without its
    /// newline: sequence or header, which only the chunks before tell.
    Head(&'a [u8]),

    /// A sequence line, or as much of it as is in the chunk, without its
    /// newline.
    Sequence(&'a [u8]),

    /// A header line, which starts at `start` in the chunk and whose
    /// newline is at `end` if that is in the chunk.
    Header { start: usize, end: Option<usize> },
}

/// Visit the pieces of the chunk `buf` in order. `at_line_start` is
/// whether the chunk starts a line. Returns whether the chunk ends inside
/// a header line, or `None` if no line starts in it.
//
// A line that starts with `>` starts a record and any other line is
// sequence, as needletail has it, so a `>` elsewhere is sequence.
fn walk<'a>(
    buf: &'a [u8],
    at_line_start: bool,
    mut visit: impl FnMut(Piece<'a>) -> io::Result<()>,
) -> io::Result<Option<bool>> {
    let mut pos = 0;
    if !at_line_start {
        let newline = memchr(b'\n', buf);
        visit(Piece::Head(&buf[..newline.unwrap_or(buf.len())]))?;
        match newline {
            Some(newline) => pos = newline + 1,
            None => return Ok(None),
        }
    }
    let mut ends_in_header = None;
    while pos < buf.len() {
        let newline = memchr(b'\n', &buf[pos..]).map(|i| pos + i);
        if buf[pos] == b'>' {
            visit(Piece::Header {
                start: pos,
                end: newline,
            })?;
            ends_in_header = Some(newline.is_none());
        } else {
            visit(Piece::Sequence(&buf[pos..newline.unwrap_or(buf.len())]))?;
            ends_in_header = Some(false);
        }
        pos = newline.map_or(buf.len(), |newline| newline + 1);
    }
    Ok(ends_in_header)
}

/// A record whose header starts in a chunk.
struct Record {
    /// The first word of the header, if it has one.
    name: Option<String>,

    /// The sequence bytes of the record in the chunk.
    len: usize,

    /// The offset in the file of the newline that ends the header, or the
    /// length of the file if there is none.
    header_end: u64,
}

/// What the first pass finds in a chunk.
struct ChunkScan {
    /// The bytes of the chunk's `Piece::Head` that the text would take.
    head: usize,

    /// The sequence bytes on the lines that start in the chunk before
    /// its first record, which belong to the last record before it.
    carry: usize,

    records: Vec<Record>,

    /// The result of `walk`.
    ends_in_header: Option<bool>,
}

/// Where the second pass writes a chunk.
struct ChunkPlan {
    /// The offset in the text of the chunk's first byte there.
    text_start: usize,

    /// Whether the chunk starts inside a header line.
    in_header: bool,
}

/// Fill `buf` with the chunk of `file` at `start` and the byte before it,
/// if there is one. Returns whether the chunk starts a line and the
/// offset of the chunk in `buf`.
fn read_chunk(
    file: &File,
    file_len: u64,
    chunk_len: usize,
    start: u64,
    buf: &mut Vec<u8>,
) -> io::Result<(bool, usize)> {
    let before = usize::from(start > 0);
    let len = (file_len - start).min(chunk_len as u64) as usize;
    buf.resize(before + len, 0);
    read_exact_at(file, buf, start - before as u64)?;
    Ok((before == 0 || buf[0] == b'\n', before))
}

/// The bytes of a header from `offset` in `file` up to its newline or the
/// end of the file.
fn read_header_rest(
    file: &File,
    file_len: u64,
    mut offset: u64,
) -> io::Result<Vec<u8>> {
    let mut rest = vec![];
    let mut block = [0u8; 4096];
    while offset < file_len {
        let block = &mut block[..(file_len - offset).min(4096) as usize];
        read_exact_at(file, block, offset)?;
        if let Some(newline) = memchr(b'\n', block) {
            rest.extend_from_slice(&block[..newline]);
            break;
        }
        rest.extend_from_slice(block);
        offset += block.len() as u64;
    }
    Ok(rest)
}

/// The number of bytes of `bytes` that go into the text. `any_cr` is
/// whether the chunk has a carriage return at all.
fn text_len(bytes: &[u8], any_cr: bool) -> usize {
    if any_cr {
        bytes.len() - memchr_iter(b'\r', bytes).count()
    } else {
        bytes.len()
    }
}

/// The first pass over the chunk `buf`, which is at `start` in `file`.
fn scan_chunk(
    file: &File,
    file_len: u64,
    start: u64,
    buf: &[u8],
    at_line_start: bool,
) -> io::Result<ChunkScan> {
    let any_cr = memchr(b'\r', buf).is_some();
    let mut head = 0;
    let mut carry = 0;
    let mut records: Vec<Record> = vec![];
    let ends_in_header = walk(buf, at_line_start, |piece| {
        match piece {
            Piece::Head(bytes) => head = text_len(bytes, any_cr),
            Piece::Sequence(bytes) => match records.last_mut() {
                Some(record) => record.len += text_len(bytes, any_cr),
                None => carry += text_len(bytes, any_cr),
            },
            Piece::Header { start: at, end } => {
                let chunk_end = start + buf.len() as u64;
                let rest;
                let (id, header_end) = match end {
                    Some(end) => (&buf[at + 1..end], start + end as u64),
                    None => {
                        let tail = read_header_rest(file, file_len, chunk_end)?;
                        let header_end = chunk_end + tail.len() as u64;
                        rest = [&buf[at + 1..], &tail].concat();
                        (rest.as_slice(), header_end)
                    }
                };
                // needletail takes one carriage return off the header,
                // and the name is the ID up to its first whitespace
                let id = id.strip_suffix(b"\r").unwrap_or(id);
                let name = String::from_utf8_lossy(id)
                    .split_whitespace()
                    .next()
                    .map(|v| v.to_string());
                records.push(Record {
                    name,
                    len: 0,
                    header_end,
                });
            }
        }
        Ok(())
    })?;
    Ok(ChunkScan {
        head,
        carry,
        records,
        ends_in_header,
    })
}

/// Copy `bytes` without its carriage returns to the front of `out`, and
/// cut that front off `out`.
fn put(out: &mut &mut [u8], bytes: &[u8], any_cr: bool) -> io::Result<()> {
    let len = text_len(bytes, any_cr);
    let (front, rest) = mem::take(out)
        .split_at_mut_checked(len)
        .ok_or_else(changed)?;
    if len == bytes.len() {
        front.copy_from_slice(bytes);
    } else {
        let kept = bytes.iter().filter(|&&b| b != b'\r');
        for (to, &b) in front.iter_mut().zip(kept) {
            *to = b;
        }
    }
    *out = rest;
    Ok(())
}

/// The error for a file that the second pass finds different from what
/// the first pass found.
fn changed() -> io::Error {
    io::Error::other("the input changed while it was read")
}

/// The second pass over the chunk `buf`, which is at `start` in the file:
/// write its sequence bytes and delimiters to `out`, which they fill.
fn copy_chunk(
    start: u64,
    buf: &[u8],
    at_line_start: bool,
    plan: &ChunkPlan,
    delimiter: u8,
    mut out: &mut [u8],
) -> io::Result<()> {
    let any_cr = memchr(b'\r', buf).is_some();
    walk(buf, at_line_start, |piece| match piece {
        Piece::Head(_) if plan.in_header => Ok(()),
        Piece::Head(bytes) | Piece::Sequence(bytes) => put(&mut out, bytes, any_cr),
        // the delimiter goes before every record but the first
        Piece::Header { start: 0, .. } if start == 0 => Ok(()),
        Piece::Header { .. } => put(&mut out, &[delimiter], false),
    })?;
    if out.is_empty() {
        Ok(())
    } else {
        Err(changed())
    }
}

/// Read the sequences in the uncompressed FASTA file at `path`, joined by
/// `delimiter`, with one task per `chunk_len` bytes of the file.
///
/// Returns `None` for anything else: a compressed file, a FASTQ file, an
/// input that is not a regular file, or a file needletail would reject.
/// The caller then reads the file with needletail, which is where the
/// errors come from. The result is the same as needletail's.
pub(crate) fn read_fasta(
    path: &Path,
    delimiter: u8,
    chunk_len: usize,
) -> io::Result<Option<SequenceFileData>> {
    let file = File::open(path)?;
    let metadata = file.metadata()?;
    let file_len = metadata.len();
    if !metadata.is_file() || file_len < 2 {
        return Ok(None);
    }
    // no compressed format starts with this byte
    let mut first = [0u8];
    read_exact_at(&file, &mut first, 0)?;
    if first[0] != b'>' {
        return Ok(None);
    }

    let chunk_starts: Vec<u64> = (0..file_len).step_by(chunk_len).collect();
    let scans = chunk_starts
        .par_iter()
        .map_init(Vec::new, |buf, &start| {
            let (at_line_start, chunk) =
                read_chunk(&file, file_len, chunk_len, start, buf)?;
            scan_chunk(&file, file_len, start, &buf[chunk..], at_line_start)
        })
        .collect::<io::Result<Vec<_>>>()?;

    // place the records and the chunks in the text
    let mut plans = Vec::with_capacity(scans.len());
    let mut start_positions = vec![];
    let mut sequence_names: Vec<String> = vec![];
    let mut text_len = 0;
    let mut in_header = false;
    let mut last_header_end = file_len;
    for scan in scans {
        plans.push(ChunkPlan {
            text_start: text_len,
            in_header,
        });
        text_len += scan.carry + if in_header { 0 } else { scan.head };
        for record in scan.records {
            if !sequence_names.is_empty() {
                text_len += 1;
            }
            start_positions.push(text_len);
            // the serial reader's name for a record without one
            let name = record
                .name
                .unwrap_or_else(|| (sequence_names.len() + 2).to_string());
            sequence_names.push(name);
            text_len += record.len;
            last_header_end = record.header_end;
        }
        in_header = scan.ends_in_header.unwrap_or(in_header);
    }
    // needletail rejects a last record with nothing after its header
    if last_header_end + 1 >= file_len {
        return Ok(None);
    }

    // The allocator gets a zeroed text of more than a few megabytes from
    // the system as fresh pages and does not write to them (glibc does
    // this; other allocators were not checked). The tasks below are then
    // the first to touch the pages, and the system places each page on
    // the memory node of the thread that touches it.
    let mut seq = vec![0u8; text_len + 1];
    seq[text_len] = SENTINEL_CHARACTER;
    let mut outs = Vec::with_capacity(plans.len());
    let mut rest = &mut seq[..text_len];
    for pair in plans.windows(2) {
        let (out, after) = rest.split_at_mut(pair[1].text_start - pair[0].text_start);
        outs.push(out);
        rest = after;
    }
    outs.push(rest);
    (chunk_starts.par_iter().zip(&plans).zip(outs)).try_for_each_init(
        Vec::new,
        |buf, ((&start, plan), out)| {
            let (at_line_start, chunk) =
                read_chunk(&file, file_len, chunk_len, start, buf)?;
            copy_chunk(start, &buf[chunk..], at_line_start, plan, delimiter, out)
        },
    )?;

    Ok(Some(SequenceFileData {
        seq,
        start_positions,
        sequence_names,
    }))
}

#[cfg(test)]
mod tests {
    use super::read_fasta;
    use crate::build::{
        read_sequence_file_serial, SequenceFileData, SuffixArrayBuilder,
    };
    use pretty_assertions::assert_eq;
    use std::io::Write;
    use tempfile::NamedTempFile;

    type Result<T, E = Box<dyn std::error::Error>> = std::result::Result<T, E>;

    /// Check that the parallel reader gives what the serial reader gives
    /// for a file of `contents`, at several chunk lengths: one byte, a
    /// few bytes, and one chunk for the whole file. Returns the number of
    /// records, or `None` if the serial reader rejects the file.
    fn check(contents: &[u8]) -> Result<Option<usize>> {
        let mut file = NamedTempFile::new()?;
        file.write_all(contents)?;
        file.flush()?;
        let expected = read_sequence_file_serial(file.path(), b'%').ok();
        let whole = contents.len().max(1);
        for chunk_len in [1, 2, 3, 5, 7, 16, 61, 1000, whole, whole + 1] {
            let actual = read_fasta(file.path(), b'%', chunk_len)?;
            let shown = String::from_utf8_lossy(contents);
            match (&expected, &actual) {
                (Some(expected), Some(actual)) => {
                    assert_eq!(
                        String::from_utf8_lossy(&actual.seq),
                        String::from_utf8_lossy(&expected.seq),
                        "text of {shown:?} at chunk length {chunk_len}"
                    );
                    assert_eq!(actual.seq, expected.seq);
                    assert_eq!(
                        actual.start_positions, expected.start_positions,
                        "starts of {shown:?} at chunk length {chunk_len}"
                    );
                    assert_eq!(
                        actual.sequence_names, expected.sequence_names,
                        "names of {shown:?} at chunk length {chunk_len}"
                    );
                }
                (None, None) => {}
                _ => panic!(
                    "serial read {} and parallel read {} for {shown:?} \
                     at chunk length {chunk_len}",
                    if expected.is_some() { "ok" } else { "failed" },
                    if actual.is_some() { "ok" } else { "fell back" },
                ),
            }
        }
        Ok(expected.map(|data| data.start_positions.len()))
    }

    #[test]
    fn test_multi_line_records() -> Result<()> {
        let records = check(b">a desc\nACGT\nAC\nG\n>b\nTT\nGGGG\n\nCC\n")?;
        assert_eq!(records, Some(2));
        Ok(())
    }

    #[test]
    fn test_crlf() -> Result<()> {
        assert_eq!(check(b">a desc\r\nACGT\r\nAC\r\n>b\r\nTT\r\n")?, Some(2));
        assert_eq!(check(b">a\r\nACGT\r\nAC\r\n>b\r\nTT")?, Some(2));
        // a carriage return that ends no line is dropped from a sequence
        // and kept in a header
        assert_eq!(check(b">a\rb\r\nAC\rGT\r\r\nAC\n>b\n\rTT\r")?, Some(2));
        Ok(())
    }

    #[test]
    fn test_no_trailing_newline() -> Result<()> {
        assert_eq!(check(b">a\nACGT\n>b\nTTGA")?, Some(2));
        assert_eq!(check(b">a\nACGT\n>b\nTT\nGA")?, Some(2));
        Ok(())
    }

    #[test]
    fn test_empty_sequence() -> Result<()> {
        assert_eq!(check(b">a\n>b\nACGT\n>c\n\n>d\nAC\n")?, Some(4));
        assert_eq!(check(b">a\n>b\n>c\n\n")?, Some(3));
        Ok(())
    }

    #[test]
    fn test_gt_inside_line() -> Result<()> {
        assert_eq!(check(b">a >x\nAC>GT\nA>\n>b>\nTT>\n")?, Some(2));
        Ok(())
    }

    #[test]
    fn test_single_record() -> Result<()> {
        assert_eq!(check(b">a\nACGT\n")?, Some(1));
        assert_eq!(check(b">a\nACGTACGTACGTACGTACGTACGTACGTACGT")?, Some(1));
        Ok(())
    }

    #[test]
    fn test_many_tiny_records() -> Result<()> {
        let mut contents = vec![];
        for i in 0..2000 {
            writeln!(contents, ">r{i}\n{}", ["A", "CG", "", "TTT"][i % 4])?;
        }
        assert_eq!(check(&contents)?, Some(2000));
        Ok(())
    }

    #[test]
    fn test_lowercase() -> Result<()> {
        assert_eq!(check(b">a\nacgtNNac\nACgt\n>B\nnnnn\n")?, Some(2));
        Ok(())
    }

    #[test]
    fn test_more_chunks_than_records() -> Result<()> {
        // every chunk length in `check` below the file's gives more
        // chunks than this file has records
        assert_eq!(check(b">a\nAC\n>b\nGT\n")?, Some(2));
        Ok(())
    }

    #[test]
    fn test_names() -> Result<()> {
        // a header without a word gets a number
        assert_eq!(
            check(b">\nAC\n> \nGT\n>\tx y\nAA\n>\xff\xfe z\nCC\n")?,
            Some(4)
        );
        Ok(())
    }

    #[test]
    fn test_falls_back() -> Result<()> {
        // files the serial reader rejects
        for contents in [
            &b""[..],
            b">",
            b">a",
            b">a\n",
            b">a\nAC\n>b",
            b">a\nAC\n>b\n",
            b"\n>a\nAC\n",
            b"ACGT\n",
        ] {
            assert_eq!(check(contents)?, None);
        }
        // FASTQ and gzip are left to the serial reader
        let mut file = NamedTempFile::new()?;
        file.write_all(b"@a\nACGT\n+\nIIII\n")?;
        file.flush()?;
        assert!(read_fasta(file.path(), b'%', 4)?.is_none());
        let mut file = NamedTempFile::new()?;
        file.write_all(&[0x1f, 0x8b, 8, 0, 0, 0, 0, 0])?;
        file.flush()?;
        assert!(read_fasta(file.path(), b'%', 4)?.is_none());
        Ok(())
    }

    #[test]
    fn test_inputs() -> Result<()> {
        for name in [
            "1.fa",
            "2.fa",
            "3.fa",
            "abba.fa",
            "smol.fa",
            "spaced_input.fa",
        ] {
            let contents = std::fs::read(format!("../data/inputs/{name}"))?;
            assert!(check(&contents)?.is_some(), "{name}");
        }
        Ok(())
    }

    /// The file a build of `data` writes, or its error as text.
    fn build(
        data: SequenceFileData,
        dna: bool,
        general: bool,
    ) -> Result<Vec<u8>, String> {
        let sequences = data
            .start_positions
            .into_iter()
            .zip(data.sequence_names)
            .collect();
        let outfile = NamedTempFile::new().unwrap();
        SuffixArrayBuilder::new(data.seq, sequences)
            .with_dna(dna)
            .with_general_alphabet(general)
            .build_to_file(outfile.path())
            .map_err(|e| e.to_string())?;
        Ok(std::fs::read(outfile.path()).unwrap())
    }

    #[test]
    fn test_alphabet_check() -> Result<()> {
        // both readers take a header joined to a sequence line as
        // sequence, so the alphabet check names the same record and
        // position after either
        let mut file = NamedTempFile::new()?;
        file.write_all(b">r1\nACGT\nacgt\n>r2\nGGATC>r3.c_1 len=8\nACGTACGT\n")?;
        file.flush()?;
        for (dna, general) in [(false, false), (true, false), (false, true)] {
            let serial =
                build(read_sequence_file_serial(file.path(), b'%')?, dna, general);
            for chunk_len in [1, 3, 7, 16, 1000] {
                let data = read_fasta(file.path(), b'%', chunk_len)?.unwrap();
                assert_eq!(build(data, dna, general), serial);
            }
            match serial {
                Ok(_) => assert!(general),
                Err(error) => {
                    assert!(!general);
                    assert!(error.contains("position 6 of record 'r2'"), "{error}");
                }
            }
        }
        Ok(())
    }

    /// A xorshift generator, so the test needs no crate.
    struct Random(u64);

    impl Random {
        fn below(&mut self, n: usize) -> usize {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            (self.0 % n as u64) as usize
        }
    }

    #[test]
    fn test_random() -> Result<()> {
        let mut read = 0;
        for seed in 1..=40 {
            let mut random = Random(seed * 0x9e37_79b9_7f4a_7c15);
            let newline: &[u8] = if seed % 4 == 0 { b"\r\n" } else { b"\n" };
            let mut contents = vec![];
            let num_records = 1 + random.below(30);
            for i in 0..num_records {
                contents.push(b'>');
                for _ in 0..random.below(40) {
                    contents.push(b"abc XYZ_|>\t9"[random.below(12)]);
                }
                contents.extend_from_slice(newline);
                // a tenth of the records are long and a tenth are empty
                let len = match random.below(10) {
                    0 => 0,
                    1 => 2000 + random.below(3000),
                    _ => random.below(200),
                };
                let mut left = len;
                while left > 0 {
                    let line = left.min(1 + random.below(90));
                    for _ in 0..line {
                        contents.push(b"ACGTacgtN>"[random.below(10)]);
                    }
                    left -= line;
                    // the last line of the file may lack its newline
                    if left > 0 || i + 1 < num_records || random.below(2) == 0 {
                        contents.extend_from_slice(newline);
                    }
                    // a blank line now and then
                    if left > 0 && random.below(20) == 0 {
                        contents.extend_from_slice(newline);
                    }
                }
            }
            // a file that ends in a header is rejected, which `check`
            // covers as well
            read += usize::from(check(&contents)?.is_some());
        }
        assert!(read >= 30, "{read} files read");
        Ok(())
    }
}
