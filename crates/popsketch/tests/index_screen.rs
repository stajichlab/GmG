//! `--index` flags for samples the index does not call as the cohort's organism (#217): a genome with no match at any rank
//! (`no_reference_match`) and one whose best hit is a non-fungal decoy (`not_fungal`) are flagged and excluded by default, with
//! the reason in qc.tsv, at any cohort size (the cohort-relative `unrelated_to_cohort` check needs 8 samples). Synthetic
//! genomes and a small index built in the test; no external data.

use gmg_core::{FracSketch, GenomeMeta, IndexBuilder, DEFAULT_SEED};
use popsketch::demo::{mutate, random_genome};
use popsketch::pipeline::{run, Options, Results, Status};
use std::fs;
use std::path::{Path, PathBuf};

const GLEN: usize = 100_000;
const SCALED: u32 = 10;

fn hashes(g: &[u8]) -> Vec<u64> {
    let mut s = FracSketch::new(21, SCALED, DEFAULT_SEED);
    s.add_sequence(g);
    s.finish()
}

fn meta(id: &str, lineage: [&str; 6]) -> GenomeMeta {
    GenomeMeta {
        id: id.into(),
        taxid: 1,
        lineage: lineage.map(String::from),
        ..Default::default()
    }
}

fn fasta(p: &Path, g: &[u8]) {
    fs::write(p, format!(">x\n{}\n", String::from_utf8_lossy(g))).unwrap();
}

struct Fx {
    dir: PathBuf,
    index: PathBuf,
    cocci: Vec<u8>,
    plant: Vec<u8>,
}

/// An index of two Coccidioides genomes, an Aspergillus and a plant decoy (listed as non-fungal in the manifest).
fn fixture(name: &str) -> Fx {
    let dir = std::env::temp_dir().join(format!("popsketch_ix_{name}_{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    let cocci = random_genome(GLEN, 1);
    let posa = mutate(&cocci, 0.08, 2);
    let asp = random_genome(GLEN, 3);
    let plant = random_genome(GLEN, 4);
    let fungus = |g, s| {
        [
            "Ascomycota",
            "Eurotiomycetes",
            "Onygenales",
            "Onygenaceae",
            g,
            s,
        ]
    };
    let mut b = IndexBuilder::new(21, SCALED, DEFAULT_SEED);
    b.add(
        meta("ci", fungus("Coccidioides", "Coccidioides immitis")),
        hashes(&cocci),
    );
    b.add(
        meta("cp", fungus("Coccidioides", "Coccidioides posadasii")),
        hashes(&posa),
    );
    b.add(
        meta(
            "af",
            [
                "Ascomycota",
                "Eurotiomycetes",
                "Eurotiales",
                "Aspergillaceae",
                "Aspergillus",
                "Aspergillus fumigatus",
            ],
        ),
        hashes(&asp),
    );
    b.add(
        meta(
            "at",
            [
                "Streptophyta",
                "Magnoliopsida",
                "Brassicales",
                "Brassicaceae",
                "Arabidopsis",
                "Arabidopsis thaliana",
            ],
        ),
        hashes(&plant),
    );
    let mut ix = b.build(4);
    ix.set_manifest(r#"{"non_fungal_phyla":["Streptophyta"]}"#.into());
    let index = dir.join("ix.gmgi");
    ix.write(&mut fs::File::create(&index).unwrap()).unwrap();
    fs::create_dir_all(dir.join("in")).unwrap();
    Fx {
        dir,
        index,
        cocci,
        plant,
    }
}

fn opts(f: &Fx) -> Options {
    Options {
        inputs: vec![f.dir.join("in")],
        out: f.dir.join("out"),
        index: Some(f.index.clone()),
        scaled: SCALED,
        max_bases: 0,
        quiet: true,
        threads: Some(2),
        ..Options::default()
    }
}

fn add_cocci(f: &Fx, n: usize) {
    for i in 0..n {
        fasta(
            &f.dir.join(format!("in/cocci{i}.fa")),
            &mutate(&f.cocci, 0.003, 100 + i as u64),
        );
    }
}

fn row<'a>(r: &'a Results, id: &str) -> &'a popsketch::pipeline::SampleRow {
    r.rows
        .iter()
        .find(|x| x.id == id)
        .unwrap_or_else(|| panic!("no sample {id}"))
}

fn has(r: &Results, id: &str, code: &str) -> bool {
    row(r, id).flags().iter().any(|f| f.code == code)
}

fn codes(r: &Results, id: &str) -> Vec<&'static str> {
    row(r, id).flags().iter().map(|f| f.code).collect()
}

/// 3 or 9 Coccidioides plus one genome with no match and one plant: both are flagged and excluded, the rest are not.
#[test]
fn no_match_and_non_fungal_are_flagged_at_any_cohort_size() {
    for n in [3, 9] {
        let f = fixture(&format!("mix{n}"));
        add_cocci(&f, n);
        fasta(&f.dir.join("in/ecoli.fa"), &random_genome(GLEN, 99));
        fasta(&f.dir.join("in/plant.fa"), &mutate(&f.plant, 0.003, 98));
        let r = run(&opts(&f)).unwrap();
        assert!(
            has(&r, "ecoli", "no_reference_match"),
            "n={n}: {:?}",
            codes(&r, "ecoli")
        );
        assert_eq!(row(&r, "ecoli").status, Status::Excluded, "n={n}");
        assert!(
            has(&r, "plant", "not_fungal"),
            "n={n}: {:?}",
            codes(&r, "plant")
        );
        assert!(
            !has(&r, "plant", "no_reference_match"),
            "a decoy hit is a call, not no match"
        );
        assert_eq!(row(&r, "plant").status, Status::Excluded, "n={n}");
        for i in 0..n {
            let id = format!("cocci{i}");
            assert!(
                row(&r, &id).flags().is_empty(),
                "n={n} {id}: {:?}",
                codes(&r, &id)
            );
            assert_eq!(row(&r, &id).status, Status::Included, "n={n} {id}");
        }
        assert_eq!(r.included.len(), n);
        // the reason is written next to the flag
        let qc = fs::read_to_string(f.dir.join("out/qc.tsv")).unwrap();
        let line = qc.lines().find(|l| l.starts_with("ecoli\t")).unwrap();
        assert!(
            line.contains("no_reference_match")
                && line.contains("the index calls nothing at any rank"),
            "{line}"
        );
        let line = qc.lines().find(|l| l.starts_with("plant\t")).unwrap();
        assert!(
            line.contains("not_fungal") && line.contains("Arabidopsis"),
            "{line}"
        );
        let _ = fs::remove_dir_all(&f.dir);
    }
}

/// A cohort of an organism the index lacks: most samples have no match, so none is flagged; a warning says why.
#[test]
fn a_cohort_the_index_lacks_is_not_excluded_whole() {
    let f = fixture("absent");
    let other = random_genome(GLEN, 7);
    for i in 0..4 {
        fasta(
            &f.dir.join(format!("in/x{i}.fa")),
            &mutate(&other, 0.003, 200 + i as u64),
        );
    }
    add_cocci(&f, 1);
    let r = run(&opts(&f)).unwrap();
    for i in 0..4 {
        assert!(!has(&r, &format!("x{i}"), "no_reference_match"));
    }
    assert!(
        r.warnings
            .iter()
            .any(|w| w.contains("not flagged no_reference_match")),
        "{:?}",
        r.warnings
    );
    let _ = fs::remove_dir_all(&f.dir);
}
