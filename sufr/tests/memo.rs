//! A build forced into several turns writes the same file with the run
//! table and without it, and the run table uses its snapshot.

use anyhow::Result;
use assert_cmd::Command;
use regex::Regex;
use std::fs;
use tempfile::TempDir;

/// A random backbone with 16 copies of one 30 kb segment, each copy with
/// 3 SNPs, between random spacers, so that runs between copies are far
/// longer than the 1,024 bytes the memo needs.
fn repeats_fasta(path: &std::path::Path) -> Result<()> {
    let mut x: u64 = 7;
    let mut next = move || {
        x = x
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        x >> 33
    };
    let random = |n: usize, next: &mut dyn FnMut() -> u64| -> Vec<u8> {
        (0..n).map(|_| b"ACGT"[(next() % 4) as usize]).collect()
    };
    let segment = random(30_000, &mut next);
    let mut seq = random(100_000, &mut next);
    for _ in 0..16 {
        let mut copy = segment.clone();
        for _ in 0..3 {
            let at = (next() % copy.len() as u64) as usize;
            copy[at] = match copy[at] {
                b'A' => b'C',
                b'C' => b'G',
                b'G' => b'T',
                _ => b'A',
            };
        }
        seq.extend_from_slice(&copy);
        seq.extend(random(5_000, &mut next));
    }
    let mut fasta = b">repeats\n".to_vec();
    for line in seq.chunks(80) {
        fasta.extend_from_slice(line);
        fasta.push(b'\n');
    }
    fs::write(path, fasta)?;
    Ok(())
}

#[test]
fn the_run_table_changes_nothing_in_the_file_over_several_turns() -> Result<()> {
    let dir = TempDir::new()?;
    let input = dir.path().join("repeats.fa");
    repeats_fasta(&input)?;
    let turns_re = Regex::new(r"Sorted partitions")?;
    let snapshot_re = Regex::new(r"snapshot_hits=(\d+)")?;
    let mut reference: Option<Vec<u8>> = None;
    // the default build, and the hidden switch that turns the run table
    // off for benchmarks
    let variants: [(&str, &[(&str, &str)]); 2] =
        [("default", &[]), ("off", &[("SUFR_MEMO", "off")])];
    for (i, (mode, envs)) in variants.iter().enumerate() {
        let mode = *mode;
        let output = dir.path().join(format!("{i}.sufr"));
        let run = Command::cargo_bin("sufr")?
            .envs(envs.iter().copied())
            .args([
                "create",
                "-t",
                "4",
                "--log",
                "debug",
                "--write-lcp",
                "--memory-budget",
                "1",
                "-o",
                output.to_str().unwrap(),
                input.to_str().unwrap(),
            ])
            .output()?;
        assert!(
            run.status.success(),
            "{mode}: {}",
            String::from_utf8_lossy(&run.stderr)
        );
        let log = format!(
            "{}{}",
            String::from_utf8_lossy(&run.stdout),
            String::from_utf8_lossy(&run.stderr)
        );
        let turns = turns_re.find_iter(&log).count();
        assert!(turns >= 3, "{mode}: {turns} turns, want several");
        if mode == "default" {
            let hits: u64 = snapshot_re
                .captures(&log)
                .and_then(|c| c[1].parse().ok())
                .expect("a run table line with snapshot_hits");
            assert!(hits > 0, "the snapshot gave no hits");
        }
        let bytes = fs::read(&output)?;
        match &reference {
            None => reference = Some(bytes),
            Some(r) => assert!(
                *r == bytes,
                "{mode}: the file differs from the default build"
            ),
        }
    }
    Ok(())
}

/// Six 150 kb runs of N between 50 kb of random bases. Every suffix in
/// the runs shares one key, so one tie group spans all of them.
fn n_runs_fasta(path: &std::path::Path) -> Result<()> {
    let mut x: u64 = 11;
    let mut seq = vec![];
    for k in 0..7 {
        for _ in 0..50_000 {
            x = x
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            seq.push(b"ACGT"[(x >> 62) as usize]);
        }
        if k < 6 {
            seq.extend(std::iter::repeat_n(b'N', 150_000));
        }
    }
    let mut fasta = b">n_runs\n".to_vec();
    for line in seq.chunks(80) {
        fasta.extend_from_slice(line);
        fasta.push(b'\n');
    }
    fs::write(path, fasta)?;
    Ok(())
}

#[test]
fn several_runs_of_n_store_few_runs_and_change_nothing() -> Result<()> {
    // an LCP merge over the suffixes in runs of N makes most comparisons
    // with a long known prefix and a byte or two to compare; storing those
    // added a run at a new distance for each and stalled hg38
    let dir = TempDir::new()?;
    let input = dir.path().join("n_runs.fa");
    n_runs_fasta(&input)?;
    let stores_re = Regex::new(r"Run table: .*stores=(\d+)")?;
    let mut files = vec![];
    for (i, envs) in [vec![], vec![("SUFR_MEMO", "off")]].iter().enumerate() {
        let output = dir.path().join(format!("{i}.sufr"));
        let run = Command::cargo_bin("sufr")?
            .envs(envs.iter().copied())
            .args([
                "create",
                "-t",
                "4",
                "--log",
                "debug",
                "--write-lcp",
                "-o",
                output.to_str().unwrap(),
                input.to_str().unwrap(),
            ])
            .output()?;
        assert!(
            run.status.success(),
            "{}",
            String::from_utf8_lossy(&run.stderr)
        );
        if envs.is_empty() {
            let log = String::from_utf8_lossy(&run.stderr).to_string()
                + &String::from_utf8_lossy(&run.stdout);
            let stores: u64 = stores_re
                .captures(&log)
                .and_then(|c| c[1].parse().ok())
                .expect("a run table line with stores");
            assert!(stores < 10_000, "{stores} stores");
        }
        files.push(fs::read(&output)?);
    }
    assert!(
        files[0] == files[1],
        "the file differs without the run table"
    );
    Ok(())
}
