use libsufr::{BuildError, SuffixArray, SuffixArrayBuilder};
use std::fs;
use tempfile::tempdir;

type Result<T, E = Box<dyn std::error::Error>> = std::result::Result<T, E>;

fn names(dir: &std::path::Path) -> Result<Vec<String>> {
    let mut names = fs::read_dir(dir)?
        .map(|entry| Ok(entry?.file_name().to_string_lossy().to_string()))
        .collect::<Result<Vec<_>>>()?;
    names.sort();
    Ok(names)
}

#[test]
fn a_build_replaces_the_old_file_and_leaves_no_other_file() -> Result<()> {
    let dir = tempdir()?;
    let out = dir.path().join("out.sufr");
    fs::write(&out, b"old")?;
    SuffixArrayBuilder::from_sequence_file("../data/inputs/1.fa", b'%')?
        .build_to_file(&out)?;
    assert_eq!(names(dir.path())?, ["out.sufr"]);
    assert_eq!(SuffixArray::open(&out)?.header().text_len, 11);
    Ok(())
}

// the rename of the finished file onto a directory fails after the
// build wrote the whole file
#[test]
fn a_failed_build_leaves_the_old_path_and_no_other_file() -> Result<()> {
    let dir = tempdir()?;
    let out = dir.path().join("out.sufr");
    fs::create_dir(&out)?;
    fs::write(out.join("old"), b"old")?;
    let result = SuffixArrayBuilder::from_sequence_file("../data/inputs/1.fa", b'%')?
        .build_to_file(&out);
    assert!(matches!(result, Err(BuildError::Io { .. })));
    assert_eq!(names(dir.path())?, ["out.sufr"]);
    assert_eq!(fs::read(out.join("old"))?, b"old");
    Ok(())
}

// the build creates its file before it checks the text
#[test]
fn a_refused_text_leaves_the_old_file_and_no_other_file() -> Result<()> {
    let dir = tempdir()?;
    let out = dir.path().join("out.sufr");
    fs::write(&out, b"old")?;
    let result =
        SuffixArrayBuilder::from_sequences([("one", "AC%GT"), ("two", "GG")], b'%')
            .build_to_file(&out);
    assert!(matches!(
        result,
        Err(BuildError::DelimiterInSequence { .. })
    ));
    assert_eq!(names(dir.path())?, ["out.sufr"]);
    assert_eq!(fs::read(&out)?, b"old");
    Ok(())
}
