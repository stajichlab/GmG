//! Inputs given as symbolic links (issue #218): working links are followed like files, and broken links are named in
//! the error instead of a bare "no sample could be read". Small random genomes in a temp folder; no external data.
#![cfg(unix)]

use popsketch::demo::random_genome;
use popsketch::pipeline::{run, Options, Status};
use std::fs;
use std::os::unix::fs::symlink;
use std::path::{Path, PathBuf};

fn setup(name: &str) -> PathBuf {
    let dir =
        std::env::temp_dir().join(format!("popsketch_symlinks_{name}_{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    let genomes = dir.join("genomes");
    fs::create_dir_all(&genomes).unwrap();
    for i in 0..3u64 {
        let g = random_genome(50_000, 100 + i);
        let mut s = b">c1\n".to_vec();
        s.extend_from_slice(&g);
        s.push(b'\n');
        fs::write(genomes.join(format!("G{i}.fna")), s).unwrap();
    }
    dir
}

fn opts(input: &Path, out: PathBuf) -> Options {
    Options {
        inputs: vec![input.to_path_buf()],
        out,
        scaled: 10,
        max_bases: 0,
        quiet: true,
        threads: Some(2),
        ..Options::default()
    }
}

#[test]
fn a_folder_of_symlinks_is_read() {
    let dir = setup("ok");
    let links = dir.join("links");
    fs::create_dir_all(&links).unwrap();
    for i in 0..3 {
        // one absolute and two relative links (relative to the link's own folder)
        let target = if i == 0 {
            dir.join("genomes/G0.fna")
        } else {
            PathBuf::from(format!("../genomes/G{i}.fna"))
        };
        symlink(target, links.join(format!("G{i}.fna"))).unwrap();
    }
    let r = run(&opts(&links, dir.join("out"))).unwrap();
    let mut ids: Vec<&str> = r.rows.iter().map(|x| x.id.as_str()).collect();
    ids.sort();
    assert_eq!(ids, ["G0", "G1", "G2"]);
    assert!(
        r.rows.iter().all(|x| !matches!(x.status, Status::Error)),
        "{:?}",
        r.warnings
    );
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn broken_symlinks_are_named_in_the_error() {
    let dir = setup("broken");
    let links = dir.join("links");
    fs::create_dir_all(&links).unwrap();
    // the usual mistake: `ln -s genomes/G0.fna links/` makes a link to links/genomes/G0.fna, which does not exist
    for i in 0..2 {
        symlink(format!("genomes/G{i}.fna"), links.join(format!("G{i}.fna"))).unwrap();
    }
    let Err(e) = run(&opts(&links, dir.join("out"))) else {
        panic!("a folder of broken links should fail");
    };
    let m = format!("{e:#}");
    assert!(m.contains("no sample could be read (2 failed)"), "{m}");
    assert!(m.contains("broken symbolic link"), "{m}");
    for i in 0..2 {
        assert!(m.contains(&format!("G{i}.fna -> genomes/G{i}.fna")), "{m}");
    }

    // one good link among broken ones: the run goes on, and the broken one's row says why
    symlink(dir.join("genomes/G2.fna"), links.join("G2.fna")).unwrap();
    let r = run(&opts(&links, dir.join("out2"))).unwrap();
    let bad = r.rows.iter().find(|x| x.id == "G0").unwrap();
    assert!(matches!(bad.status, Status::Error));
    assert!(bad
        .message
        .as_deref()
        .is_some_and(|m| m.contains("broken symbolic link")));
    let _ = fs::remove_dir_all(&dir);
}
