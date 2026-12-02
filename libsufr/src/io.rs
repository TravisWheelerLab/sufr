//! Positioned file reads and writes, and the byte casts of the arrays

use rayon::prelude::*;
use std::{
    fmt::Debug,
    fs::File,
    io,
    ops::{Add, Sub},
    panic, slice,
    sync::mpsc::{self, SyncSender},
    thread,
};

mod sealed {
    pub trait Sealed {}
    impl Sealed for u8 {}
    impl Sealed for u32 {}
    impl Sealed for u64 {}
}

/// An element of a _.sufr_ array: `u8` for the text, and `u32` or `u64`
/// for the suffix and LCP arrays.
///
/// The trait is sealed because the byte casts in this module rely on
/// `u8`, `u32` and `u64` having no padding and no invalid bit patterns.
pub trait Int:
    Copy
    + Default
    + Ord
    + Debug
    + Send
    + Sync
    + 'static
    + Add<Output = Self>
    + Sub<Output = Self>
    + Into<u64>
    + sealed::Sealed
{
    /// The value as a `usize`.
    fn to_usize(self) -> usize {
        self.into() as usize
    }

    /// The value of `val`, truncated to `Self`.
    fn from_usize(val: usize) -> Self;
}

impl Int for u8 {
    fn from_usize(val: usize) -> Self {
        val as Self
    }
}

impl Int for u32 {
    fn from_usize(val: usize) -> Self {
        val as Self
    }
}

impl Int for u64 {
    fn from_usize(val: usize) -> Self {
        val as Self
    }
}

/// The bytes of `buffer`, in native byte order.
pub(crate) fn as_bytes_mut<T: Int>(buffer: &mut [T]) -> &mut [u8] {
    // TODO: rework - endianness-dependent
    // SAFETY: T is u8, u32 or u64, which have no padding and
    //         accept every bit pattern, and the byte length is
    //         the length of `buffer`
    unsafe {
        slice::from_raw_parts_mut(
            buffer.as_mut_ptr() as *mut _,
            std::mem::size_of_val(buffer),
        )
    }
}

/// The bytes of `vec`, in native byte order.
pub(crate) fn as_bytes<T: Int>(vec: &[T]) -> &[u8] {
    // TODO: rework - endianness-dependent
    // SAFETY: T is u8, u32 or u64, which have no padding, and
    //         the byte length is the length of `vec`
    unsafe {
        slice::from_raw_parts(vec.as_ptr() as *const _, std::mem::size_of_val(vec))
    }
}

// the positioned reads and writes below take an absolute offset
// and leave the file cursor alone, so several threads may use
// one file at once

/// Write from `buf` at `offset`, returning the number of bytes written,
/// which may be fewer than requested.
#[cfg(unix)]
fn write_at(file: &File, buf: &[u8], offset: u64) -> io::Result<usize> {
    use std::os::unix::fs::FileExt;

    file.write_at(buf, offset)
}

#[cfg(windows)]
fn write_at(file: &File, buf: &[u8], offset: u64) -> io::Result<usize> {
    use std::os::windows::fs::FileExt;

    file.seek_write(buf, offset)
}

#[cfg(unix)]
pub(crate) fn read_exact_at(
    file: &File,
    buf: &mut [u8],
    offset: u64,
) -> io::Result<()> {
    use std::os::unix::fs::FileExt;

    file.read_exact_at(buf, offset)
}

// the loop of std's unix read_exact_at, over seek_read
#[cfg(windows)]
pub(crate) fn read_exact_at(
    file: &File,
    mut buf: &mut [u8],
    mut offset: u64,
) -> io::Result<()> {
    use std::os::windows::fs::FileExt;

    while !buf.is_empty() {
        match file.seek_read(buf, offset) {
            Ok(0) => break,
            Ok(n) => {
                buf = &mut buf[n..];
                offset += n as u64;
            }
            Err(ref e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }
    if !buf.is_empty() {
        Err(io::Error::new(
            io::ErrorKind::UnexpectedEof,
            "failed to fill whole buffer",
        ))
    } else {
        Ok(())
    }
}

/// Fill `buf` from `offset`, in parallel 64 MB chunks.
pub(crate) fn read_all_at(file: &File, buf: &mut [u8], offset: u64) -> io::Result<()> {
    const CHUNK_LEN: usize = 1 << 26;
    buf.par_chunks_mut(CHUNK_LEN)
        .enumerate()
        .try_for_each(|(i, chunk)| {
            read_exact_at(file, chunk, offset + (i * CHUNK_LEN) as u64)
        })
}

/// Write all of `buf` at `offset`, in parallel 64 MB chunks.
pub(crate) fn write_all_at(file: &File, buf: &[u8], offset: u64) -> io::Result<()> {
    const CHUNK_LEN: usize = 1 << 26;
    if buf.len() <= CHUNK_LEN {
        return write_whole_at(file, buf, offset);
    }
    buf.par_chunks(CHUNK_LEN)
        .enumerate()
        .try_for_each(|(i, chunk)| {
            write_whole_at(file, chunk, offset + (i * CHUNK_LEN) as u64)
        })
}

fn write_whole_at(file: &File, mut buf: &[u8], mut offset: u64) -> io::Result<()> {
    while !buf.is_empty() {
        let n = write_at(file, buf, offset)?;
        if n == 0 {
            return Err(io::ErrorKind::WriteZero.into());
        }
        buf = &buf[n..];
        offset += n as u64;
    }
    Ok(())
}

/// The writes to one file, made in turn by one thread for the threads
/// that queue them.
//
// buffered writes to one file take turns in the kernel however many
// threads make them: ext4 holds the inode's lock for the length of each.
// threads that wait there use CPU, and all of them together write
// slower than one does. when 32 threads appended 63 Mbp to a 3 Gbp
// genome, they wrote the merged suffix array at 1.3 to 1.5 GB/s between
// them, and this one thread wrote it at 1.85 GB/s
pub(crate) struct Writer<'a> {
    queue: SyncSender<Write<'a>>,
}

type Write<'a> = Box<dyn FnOnce(&File) -> io::Result<()> + Send + 'a>;

impl<'a> Writer<'a> {
    /// The value of `work`, run with a writer to `file`, once every write
    /// queued is made. An error is that of a write.
    pub(crate) fn scope<T>(
        file: &'a File,
        work: impl FnOnce(&Writer<'a>) -> T,
    ) -> io::Result<T> {
        thread::scope(|scope| {
            // a queue of as many writes as there are threads keeps this
            // one busy while the others start their next arrays, at the
            // cost of holding that many more arrays in memory
            let (queue, writes) =
                mpsc::sync_channel::<Write<'a>>(rayon::current_num_threads());
            let writing = scope
                .spawn(move || writes.into_iter().try_for_each(|write| write(file)));
            let writer = Writer { queue };
            let value = work(&writer);
            drop(writer);
            writing
                .join()
                .unwrap_or_else(|panic| panic::resume_unwind(panic))?;
            Ok(value)
        })
    }

    /// Queue the write of `values` at `offset`. An error means a write
    /// before this one failed, and `scope` returns that failure.
    pub(crate) fn write<T: Int>(&self, values: Vec<T>, offset: u64) -> io::Result<()> {
        self.push(Box::new(move |file| {
            write_whole_at(file, as_bytes(&values), offset)
        }))
    }

    /// Queue the write of `bytes` at `offset`, as `write` does.
    pub(crate) fn write_bytes(&self, bytes: &'a [u8], offset: u64) -> io::Result<()> {
        self.push(Box::new(move |file| write_whole_at(file, bytes, offset)))
    }

    fn push(&self, write: Write<'a>) -> io::Result<()> {
        self.queue
            .send(write)
            .map_err(|_| io::Error::other("an earlier write failed"))
    }
}

#[cfg(test)]
mod tests {
    use super::{as_bytes, as_bytes_mut, Writer};
    use pretty_assertions::assert_eq;
    use rayon::prelude::*;
    use std::fs::{self, File};
    use tempfile::NamedTempFile;

    type Result<T, E = Box<dyn std::error::Error>> = std::result::Result<T, E>;

    #[test]
    fn writer_makes_the_writes_of_many_threads() -> Result<()> {
        let out = NamedTempFile::new()?;
        let head = b"head".as_slice();
        let queued = Writer::scope(out.as_file(), |writer| {
            writer.write_bytes(head, 0)?;
            (0..100u32).into_par_iter().try_for_each(|i| {
                writer.write(vec![i, i], head.len() as u64 + 8 * i as u64)
            })
        })?;
        queued?;

        let expected: Vec<u32> = (0..100).flat_map(|i| [i, i]).collect();
        let written = fs::read(out.path())?;
        assert_eq!(&written[..head.len()], head);
        assert_eq!(&written[head.len()..], as_bytes(&expected));
        Ok(())
    }

    #[test]
    fn writer_returns_a_failed_write() -> Result<()> {
        // a file opened to read refuses the first write, and the
        // writes queued after it find the writer gone
        let out = NamedTempFile::new()?;
        let read_only = File::open(out.path())?;
        let result = Writer::scope(&read_only, |writer| {
            for i in 0..100u64 {
                let _ = writer.write(vec![i], 8 * i);
            }
        });
        let error = result.expect_err("the write was refused");
        assert_ne!(error.to_string(), "an earlier write failed");
        Ok(())
    }

    #[test]
    fn test_as_bytes_mut() -> Result<()> {
        let mut buf: Vec<u32> = vec![1];
        as_bytes_mut(&mut buf).copy_from_slice(&[0, 0, 0, 0]);
        assert_eq!(buf, &[0u32]);

        let mut buf: Vec<u64> = vec![1];
        as_bytes_mut(&mut buf).copy_from_slice(&[0, 0, 0, 0, 0, 0, 0, 0]);
        assert_eq!(buf, &[0u64]);

        let mut buf: Vec<u32> = vec![1];
        as_bytes_mut(&mut buf).copy_from_slice(&[1, 0, 0, 0]);
        assert_eq!(buf, &[1u32]);

        let mut buf: Vec<u64> = vec![1];
        as_bytes_mut(&mut buf).copy_from_slice(&[1, 0, 0, 0, 0, 0, 0, 0]);
        assert_eq!(buf, &[1u64]);

        let mut buf: Vec<u32> = vec![1];
        as_bytes_mut(&mut buf).copy_from_slice(&[255, 255, 255, 255]);
        assert_eq!(buf, &[u32::MAX]);

        let mut buf: Vec<u64> = vec![1];
        as_bytes_mut(&mut buf)
            .copy_from_slice(&[255, 255, 255, 255, 255, 255, 255, 255]);
        assert_eq!(buf, &[u64::MAX]);

        let mut buf: Vec<u32> = vec![1, 1];
        as_bytes_mut(&mut buf).copy_from_slice(&[0, 0, 0, 0, 255, 255, 255, 255]);
        assert_eq!(buf, &[0u32, u32::MAX]);

        let mut buf: Vec<u64> = vec![1, 1];
        as_bytes_mut(&mut buf).copy_from_slice(&[
            0, 0, 0, 0, 0, 0, 0, 0, 255, 255, 255, 255, 255, 255, 255, 255,
        ]);
        assert_eq!(buf, &[0u64, u64::MAX]);

        Ok(())
    }

    #[test]
    fn test_as_bytes() -> Result<()> {
        let res = as_bytes(&[0u32]);
        assert_eq!(res, &[0, 0, 0, 0]);

        let res = as_bytes(&[0u64]);
        assert_eq!(res, &[0, 0, 0, 0, 0, 0, 0, 0]);

        let res = as_bytes(&[1u32]);
        assert_eq!(res, &[1, 0, 0, 0]);

        let res = as_bytes(&[1u64]);
        assert_eq!(res, &[1, 0, 0, 0, 0, 0, 0, 0]);

        let res = as_bytes(&[u32::MAX]);
        assert_eq!(res, &[255, 255, 255, 255]);

        let res = as_bytes(&[u64::MAX]);
        assert_eq!(res, &[255, 255, 255, 255, 255, 255, 255, 255]);

        let res = as_bytes(&[0u32, u32::MAX]);
        assert_eq!(res, &[0, 0, 0, 0, 255, 255, 255, 255]);

        let res = as_bytes(&[0u64, u64::MAX]);
        assert_eq!(
            res,
            &[0, 0, 0, 0, 0, 0, 0, 0, 255, 255, 255, 255, 255, 255, 255, 255]
        );

        Ok(())
    }
}
