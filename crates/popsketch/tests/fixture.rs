//! End-to-end test on simulated reads with planted truth: three groups of clean samples (a known population) plus planted
//! problems (low coverage, a foreign genome, half the content, a second genome mixed in) and one swapped label. The
//! generator is deterministic (fixed seeds) and needs no external data or tool.

use popsketch::cluster::Verdict;
use popsketch::pipeline::{run, FlagMode, Options, ReportFormat, Results, Status};
use std::collections::HashSet;
use std::fs;
use std::path::{Path, PathBuf};

use popsketch::demo::{generate, mutate, random_genome, reads, Rng};

const GLEN: usize = 120_000;
const COV: f64 = 12.0;

struct Truth {
    dir: PathBuf,
    labels: PathBuf,
    problems: HashSet<String>,
    swapped: String,
    group_of: Vec<(String, usize)>,
}

fn build(name: &str) -> Truth {
    let dir = std::env::temp_dir().join(format!("popsketch_fx_{name}_{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    let d = generate(&dir, GLEN, COV).unwrap();
    Truth {
        dir,
        labels: d.labels,
        problems: d.problems.into_iter().collect(),
        swapped: d.swapped,
        group_of: d.group_of,
    }
}

/// Exact copies of the reads of `k` clean samples, written as `<id>c.fastq` next to them: a planted duplicate has sketch
/// distance 0 from its original, so any collapse rule must merge the pair. Returns (clone id, original id, group).
fn add_clones(t: &Truth, k: usize) -> Vec<(String, String, usize)> {
    let reads = t.dir.join("reads");
    let mut out = Vec::new();
    for (id, g) in t
        .group_of
        .iter()
        .filter(|(id, _)| !t.problems.contains(id) && *id != t.swapped)
        .take(k)
    {
        fs::copy(
            reads.join(format!("{id}.fastq")),
            reads.join(format!("{id}c.fastq")),
        )
        .unwrap();
        out.push((format!("{id}c"), id.clone(), *g));
    }
    out
}

fn opts(t: &Truth, name: &str) -> Options {
    Options {
        inputs: vec![t.dir.join("reads")],
        labels: Some(t.labels.clone()),
        out: t.dir.join(format!("out_{name}")),
        scaled: 5,
        max_bases: 0,
        quiet: true,
        floor_samples: 20,
        threads: Some(4),
        ..Options::default()
    }
}

fn status<'a>(r: &'a Results, id: &str) -> &'a Status {
    &r.rows
        .iter()
        .find(|x| x.id == id)
        .unwrap_or_else(|| panic!("no sample {id}"))
        .status
}

fn flagged(r: &Results) -> HashSet<String> {
    r.rows
        .iter()
        .filter(|x| x.qc.as_ref().is_some_and(|q| q.flagged()))
        .map(|x| x.id.clone())
        .collect()
}

fn cleanup(t: &Truth) {
    if std::env::var_os("POPSKETCH_KEEP").is_some() {
        eprintln!("kept: {}", t.dir.display());
        return;
    }
    let _ = fs::remove_dir_all(&t.dir);
}

fn exists(p: &Path) -> bool {
    p.exists() && fs::metadata(p).map(|m| m.len() > 0).unwrap_or(false)
}

#[test]
fn audit_finds_exactly_the_planted_problems_and_the_structure_is_recovered() {
    let t = build("main");
    let r = run(&opts(&t, "main")).unwrap();
    // 1. every planted problem and nothing else is flagged
    let f = flagged(&r);
    assert_eq!(f, t.problems, "flagged {:?}", {
        let mut v: Vec<_> = r
            .rows
            .iter()
            .filter(|x| x.qc.as_ref().is_some_and(|q| q.flagged()))
            .map(|x| {
                (
                    x.id.clone(),
                    x.flags().iter().map(|f| f.code).collect::<Vec<_>>(),
                )
            })
            .collect();
        v.sort();
        v
    });
    for id in &t.problems {
        assert_eq!(*status(&r, id), Status::Excluded, "{id}");
    }
    let code = |id: &str, c: &str| {
        r.rows
            .iter()
            .find(|x| x.id == id)
            .unwrap()
            .flags()
            .iter()
            .any(|f| f.code == c)
    };
    assert!(code("lowcov0", "low_coverage") && code("lowcov1", "low_coverage"));
    assert!(code("half", "size_low"));
    assert!(code("mixed", "size_high"));
    assert!(code("foreign", "unrelated_to_cohort"));
    // 2. the 27 clean samples are in the analysis
    assert_eq!(r.included.len(), 27);
    // 3. noise floor measured from split halves
    assert_eq!(r.floor.source, "split_half", "{:?}", r.floor);
    assert!(
        r.floor.n >= 8 && r.floor.value > 0.0 && r.floor.value < 0.01,
        "{:?}",
        r.floor
    );
    // 4. three clear clusters that match the planted groups
    let gap = r.gap.as_ref().unwrap();
    assert_eq!(gap.verdict, Verdict::Clear(3), "{gap:?}");
    let cl = r.clusters.as_ref().unwrap();
    for (i, &row) in r.included.iter().enumerate() {
        let id = &r.rows[row].id;
        let truth = t.group_of.iter().find(|x| &x.0 == id).unwrap().1;
        let mate = r
            .included
            .iter()
            .position(|&rr| t.group_of.iter().find(|x| x.0 == r.rows[rr].id).unwrap().1 == truth)
            .unwrap();
        assert_eq!(cl[i], cl[mate], "{id} is not with its group");
    }
    // 5. the PCA separates the groups (the first two PCs: between-group centroid distance >> within-group spread)
    let ord = r.ordination.as_ref().unwrap();
    let pt = |i: usize| (ord.coords[i][0], ord.coords[i][1]);
    let centroid = |g: usize| {
        let idx: Vec<usize> = (0..r.included.len())
            .filter(|&i| {
                t.group_of
                    .iter()
                    .find(|x| x.0 == r.rows[r.included[i]].id)
                    .unwrap()
                    .1
                    == g
            })
            .collect();
        let n = idx.len() as f64;
        (
            idx.iter().map(|&i| pt(i).0).sum::<f64>() / n,
            idx.iter().map(|&i| pt(i).1).sum::<f64>() / n,
            idx,
        )
    };
    let cs: Vec<_> = (0..3).map(centroid).collect();
    let spread = cs
        .iter()
        .flat_map(|c| {
            c.2.iter()
                .map(|&i| ((pt(i).0 - c.0).powi(2) + (pt(i).1 - c.1).powi(2)).sqrt())
        })
        .fold(0.0, f64::max);
    for a in 0..3 {
        for b in (a + 1)..3 {
            let d = ((cs[a].0 - cs[b].0).powi(2) + (cs[a].1 - cs[b].1).powi(2)).sqrt();
            assert!(
                d > 3.0 * spread,
                "groups {a} and {b}: {d} vs spread {spread}"
            );
        }
    }
    assert!(ord.var_frac[0] + ord.var_frac[1] > 0.5);
    // 6. the swapped label is the only conflict, and the nearest sample is in the group the data say
    let rep = &r.label_reports[0];
    assert_eq!(rep.conflicts.len(), 1, "{:?}", rep.conflicts);
    assert_eq!(rep.conflicts[0].id, t.swapped);
    assert_eq!(rep.conflicts[0].label, "group1");
    assert_eq!(rep.conflicts[0].other_label, "group0");
    // DAPC on the primary label column: two axes for three groups, and only the swapped sample lands in another group
    let dp = r.dapc.as_ref().expect("dapc");
    assert_eq!(dp.column, "group");
    assert_eq!(dp.dapc.eigenvalues.len(), 2);
    let pos = r
        .included
        .iter()
        .position(|&x| r.rows[x].id == t.swapped)
        .unwrap();
    assert_eq!(
        dp.dapc.assigned[pos].map(|g| dp.dapc.groups[g].as_str()),
        Some("group0"),
        "{:?}",
        dp.dapc.groups
    );
    let elsewhere: Vec<usize> = (0..r.included.len())
        .filter(|&i| {
            dp.dapc.assigned[i].map(|g| dp.dapc.groups[g].as_str()) != dp.labels[i].as_deref()
        })
        .collect();
    assert_eq!(elsewhere, vec![pos]);
    // leave-one-out: the swapped sample is also nearest to group0 from the fit without it
    assert_eq!(
        dp.dapc.assigned_loo[pos].map(|g| dp.dapc.groups[g].as_str()),
        Some("group0")
    );
    assert!(dp.dapc.accuracy_loo <= dp.dapc.accuracy + 1e-12 && dp.dapc.accuracy_loo > 0.8);
    assert!(
        (dp.dapc.accuracy - 26.0 / 27.0).abs() < 1e-9,
        "{}",
        dp.dapc.accuracy
    );
    // the second label column has blanks: its groups are judged only from labelled samples
    assert_eq!(r.label_reports.len(), 2);
    assert!(r.label_reports[1].n_labelled < r.included.len());
    // 7. outputs
    let out = t.dir.join("out_main");
    for f in [
        "dapc.tsv",
        "qc.tsv",
        "ani.tsv",
        "mash.tsv",
        "pca.tsv",
        "clusters.tsv",
        "tree.nwk",
        "label_check.tsv",
        "popsketch.json",
        "report.html",
    ] {
        assert!(exists(&out.join(f)), "{f} missing");
    }
    let nwk = fs::read_to_string(out.join("tree.nwk")).unwrap();
    assert_eq!(nwk.matches('(').count(), nwk.matches(')').count());
    for id in &t.problems {
        assert!(!nwk.contains(id.as_str()), "{id} is in the tree");
    }
    assert!(nwk.contains("g1s4"));

    // 7b. Relational output integrity: cross-table count, ID order, and metric parity
    let qc_txt = fs::read_to_string(out.join("qc.tsv")).unwrap();
    let qc_lines: Vec<&str> = qc_txt.lines().collect();
    assert!(qc_lines[0].starts_with("id\tkind\tstatus\t"));
    let mut qc_included_ids = Vec::new();
    let mut qc_all_ids = Vec::new();
    for l in &qc_lines[1..] {
        let cols: Vec<&str> = l.split('\t').collect();
        qc_all_ids.push(cols[0].to_string());
        if cols[2] == "included" {
            qc_included_ids.push(cols[0].to_string());
        }
    }
    assert_eq!(qc_included_ids.len(), 27);
    assert_eq!(qc_all_ids.len(), r.rows.len());

    // Check ani.tsv and mash.tsv header and row parity
    for matrix_file in ["ani.tsv", "mash.tsv"] {
        let m_txt = fs::read_to_string(out.join(matrix_file)).unwrap();
        let m_lines: Vec<&str> = m_txt.lines().collect();
        assert_eq!(m_lines.len(), 28, "{matrix_file} row count");
        let header: Vec<&str> = m_lines[0].split('\t').collect();
        assert_eq!(header[0], "id");
        assert_eq!(
            &header[1..],
            &qc_included_ids[..],
            "{matrix_file} header IDs"
        );
        for (i, row_str) in m_lines[1..].iter().enumerate() {
            let row_cols: Vec<&str> = row_str.split('\t').collect();
            assert_eq!(row_cols[0], qc_included_ids[i], "{matrix_file} row {i} ID");
            assert_eq!(row_cols.len(), 28, "{matrix_file} row {i} col count");
            if matrix_file == "ani.tsv" {
                let diag: f64 = row_cols[i + 1].parse().unwrap();
                assert!((diag - 1.0).abs() < 1e-4, "ani diagonal at {i} is {diag}");
            } else {
                let diag: f64 = row_cols[i + 1].parse().unwrap();
                assert!(diag.abs() < 1e-4, "mash diagonal at {i} is {diag}");
            }
        }
    }

    // Check clusters.tsv
    let cl_txt = fs::read_to_string(out.join("clusters.tsv")).unwrap();
    let cl_lines: Vec<&str> = cl_txt.lines().collect();
    assert_eq!(cl_lines[0], "id\tcluster");
    assert_eq!(cl_lines.len(), 28);
    for (i, l) in cl_lines[1..].iter().enumerate() {
        let cols: Vec<&str> = l.split('\t').collect();
        assert_eq!(cols[0], qc_included_ids[i]);
        assert!(cols[1].parse::<usize>().is_ok());
    }

    // Check pca.tsv
    let pca_txt = fs::read_to_string(out.join("pca.tsv")).unwrap();
    let pca_lines: Vec<&str> = pca_txt.lines().collect();
    assert!(pca_lines[0].starts_with("id\tstatus\tPC1\t"));
    assert_eq!(pca_lines.len(), 28);
    for (i, l) in pca_lines[1..].iter().enumerate() {
        let cols: Vec<&str> = l.split('\t').collect();
        assert_eq!(cols[0], qc_included_ids[i]);
        assert_eq!(cols[1], "included");
        assert_eq!(
            cols[cols.len() - 1],
            cl_lines[i + 1].split('\t').nth(1).unwrap()
        );
    }

    // Check tree.nwk tip parity
    let tree = popsketch::compare::parse_newick(&nwk).unwrap();
    let mut tree_tips = tree.names.clone();
    tree_tips.sort();
    let mut expected_tips = qc_included_ids.clone();
    expected_tips.sort();
    assert_eq!(
        tree_tips, expected_tips,
        "tree tip names match included samples"
    );
    let html = fs::read_to_string(out.join("report.html")).unwrap();
    assert!(
        !html.contains("The set spans distant genomes"),
        "the note appears for a single-species set"
    );
    assert!(
        html.contains("1. Audit")
            && html.contains("DAPC on the labels of group")
            && html.contains("What the audit cannot see")
            && html.contains("group1")
            && html.contains("g0s0")
    );
    // #216: a cohort of 8 or more runs the size and unrelated-to-cohort checks, and the report does not call them skipped.
    // (The shoulder check is skipped here, correctly: at about 12x the shoulder window cannot be measured.)
    for check in ["size check (reads)", "unrelated-to-cohort check"] {
        assert!(
            r.cohort_checks
                .iter()
                .any(|c| c.check == check && c.skipped.is_none()),
            "{:?}",
            r.cohort_checks
        );
        assert!(!html.contains(&format!("{check} skipped")));
    }
    // DAPC outputs label both accuracies: resubstitution and leave-one-out
    assert!(html.contains("Leave-one-out") && html.contains("Resubstitution"));
    let tsv = fs::read_to_string(out.join("dapc.tsv")).unwrap();
    assert!(
        tsv.lines().next().unwrap().starts_with(
            "id\tlabel\tassigned\tmatches_label\tLD1\tLD2\tassigned_loo\tmatches_label_loo"
        ),
        "{}",
        tsv.lines().next().unwrap()
    );
    let js: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(out.join("popsketch.json")).unwrap()).unwrap();
    let jd = &js["dapc"];
    assert_eq!(jd["accuracy"], jd["accuracy_resubstitution"]);
    assert!(jd["accuracy_loo"].as_f64().unwrap() > 0.8);
    assert!(
        jd["accuracy_note"]
            .as_str()
            .unwrap()
            .contains("leave-one-out")
            || jd["accuracy_note"]
                .as_str()
                .unwrap()
                .contains("accuracy_loo")
    );
    // 8. resume reuses the sketches and gives the same answer
    let mut o2 = opts(&t, "main");
    o2.resume = true;
    let r2 = run(&o2).unwrap();
    assert_eq!(flagged(&r2), t.problems);
    assert_eq!(r2.clusters, r.clusters);
    cleanup(&t);
}

/// #216: below 8 samples the size, shoulder and unrelated-to-cohort checks cannot run; the results and the report say so,
/// with the count and the threshold.
#[test]
fn a_small_cohort_reports_which_checks_were_skipped() {
    let t = build("small");
    let reads = t.dir.join("reads");
    let keep: Vec<String> = t
        .group_of
        .iter()
        .filter(|(id, _)| !t.problems.contains(id) && *id != t.swapped)
        .take(3)
        .map(|(id, _)| format!("{id}.fastq"))
        .collect();
    for e in fs::read_dir(&reads).unwrap() {
        let p = e.unwrap().path();
        if !keep.contains(&p.file_name().unwrap().to_string_lossy().to_string()) {
            fs::remove_file(p).unwrap();
        }
    }
    let mut o = opts(&t, "small");
    o.labels = None;
    o.report_format = ReportFormat::Md;
    let r = run(&o).unwrap();
    assert_eq!(r.rows.len(), 3);
    let skipped: Vec<String> = r
        .cohort_checks
        .iter()
        .filter(|c| c.skipped.is_some())
        .map(|c| c.describe())
        .collect();
    for needle in [
        "size check (reads) skipped: 3 samples with enough coverage, need 8",
        "abundance shoulder check skipped: ",
        "unrelated-to-cohort check skipped: 3 unflagged samples, need 8",
    ] {
        assert!(
            skipped.iter().any(|s| s.starts_with(needle)),
            "{needle:?} not in {skipped:?}"
        );
    }
    let md = fs::read_to_string(t.dir.join("out_small/report.md")).unwrap();
    assert!(md.contains("Cohort-relative checks skipped"), "{md}");
    assert!(md.contains("size check (reads) skipped: 3 samples with enough coverage, need 8"));
    let json = fs::read_to_string(t.dir.join("out_small/popsketch.json")).unwrap();
    assert!(json.contains("cohort_checks"));
    cleanup(&t);
}

#[test]
fn mark_keeps_flagged_samples_in_and_decontaminate_puts_the_mixed_one_back() {
    let t = build("modes");
    let mut o = opts(&t, "mark");
    o.flagged = FlagMode::Mark;
    let r = run(&o).unwrap();
    assert_eq!(*status(&r, "mixed"), Status::Marked);
    assert_eq!(*status(&r, "half"), Status::Marked);
    assert!(r.included.len() > 27);
    // the unrelated genome stays in, so the set spans distant genomes and the report says so
    assert_eq!(*status(&r, "foreign"), Status::Marked);
    let html = fs::read_to_string(t.dir.join("out_mark/report.html")).unwrap();
    assert!(
        html.contains("The set spans distant genomes"),
        "no distant-genomes note"
    );
    let mut o = opts(&t, "decon");
    o.flagged = FlagMode::Decontaminate;
    let r = run(&o).unwrap();
    assert_eq!(
        *status(&r, "mixed"),
        Status::Decontaminated,
        "{:?}",
        r.rows.iter().find(|x| x.id == "mixed").map(|x| x
            .flags()
            .iter()
            .map(|f| f.code)
            .collect::<Vec<_>>())
    );
    assert_eq!(*status(&r, "half"), Status::Excluded); // not a contamination flag
    assert_eq!(*status(&r, "lowcov0"), Status::Excluded);
    assert_eq!(*status(&r, "foreign"), Status::Excluded);
    // the decontaminated sample joins its own group (group 1)
    let cl = r.clusters.as_ref().unwrap();
    let pos = |id: &str| r.included.iter().position(|&x| r.rows[x].id == id).unwrap();
    assert_eq!(cl[pos("mixed")], cl[pos("g1s3")]);
    cleanup(&t);
}

#[test]
fn a_clonal_set_is_one_population_and_too_many_samples_are_refused() {
    let dir = std::env::temp_dir().join(format!("popsketch_fx_clone_{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(dir.join("reads")).unwrap();
    let base = random_genome(GLEN, 5);
    for s in 0..12 {
        let mut t = String::new();
        reads(
            &mutate(&base, 0.00003, 600 + s),
            0,
            GLEN,
            COV,
            40_000 + s,
            &mut t,
            &format!("c{s}_"),
        );
        fs::write(dir.join("reads").join(format!("clone{s:02}.fastq")), t).unwrap();
    }
    let o = Options {
        inputs: vec![dir.join("reads")],
        out: dir.join("out"),
        scaled: 5,
        max_bases: 0,
        quiet: true,
        threads: Some(4),
        ..Options::default()
    };
    let r = run(&o).unwrap();
    assert_eq!(r.included.len(), 12);
    assert_eq!(
        r.gap.as_ref().unwrap().verdict,
        Verdict::Single,
        "{:?} floor {:?}",
        r.gap,
        r.floor
    );
    assert_eq!(r.k_used, Some(1));
    let html = fs::read_to_string(dir.join("out/report.html")).unwrap();
    assert!(html.contains("one population"));
    let too_many = Options {
        max_samples: 5,
        out: dir.join("out2"),
        ..o.clone()
    };
    let err = run(&too_many).err().unwrap().to_string();
    assert!(err.contains("--max-samples"), "{err}");
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn comparison_with_an_external_tree_and_pcs_reports_clades_and_matching_planes() {
    let t = build("compare");
    // an external "SNP" tree with the three planted groups as clades, and PC scores that place the groups apart
    let clean: Vec<&(String, usize)> = t.group_of.iter().collect();
    let mut nwk = String::from("(");
    for g in 0..3 {
        if g > 0 {
            nwk.push(',');
        }
        nwk.push('(');
        let members: Vec<String> = clean
            .iter()
            .filter(|x| x.1 == g)
            .map(|x| format!("{}:0.001", x.0))
            .collect();
        nwk.push_str(&members.join(","));
        nwk.push_str("):0.01");
    }
    nwk.push_str(");");
    fs::write(t.dir.join("snp.nwk"), nwk).unwrap();
    let centre = [(-10.0, 0.0), (5.0, 8.0), (5.0, -8.0)];
    let mut pcs = String::from("id\tPC1\tPC2\tPC3\n");
    let mut r = Rng(4242);
    for (id, g) in &t.group_of {
        pcs.push_str(&format!(
            "{id}\t{:.4}\t{:.4}\t{:.4}\n",
            centre[*g].0 + r.f() - 0.5,
            centre[*g].1 + r.f() - 0.5,
            r.f() - 0.5
        ));
    }
    fs::write(t.dir.join("snp_pcs.tsv"), pcs).unwrap();
    let mut o = opts(&t, "compare");
    o.compare_tree = Some(t.dir.join("snp.nwk"));
    o.compare_pcs = Some(t.dir.join("snp_pcs.tsv"));
    o.report_format = ReportFormat::All;
    let r = run(&o).unwrap();
    // the only warning is DAPC's PC-count check: groups of 8-10 samples with the default 10 PCs
    let other: Vec<&String> = r
        .warnings
        .iter()
        .filter(|w| !w.starts_with("DAPC used 10 PCs"))
        .collect();
    assert!(other.is_empty(), "{:?}", r.warnings);
    assert_eq!(r.warnings.len(), 1, "{:?}", r.warnings);
    let tc = r.tree_comparison.as_ref().expect("tree comparison");
    assert_eq!(tc.shared, 27);
    assert_eq!(tc.clusters.len(), 3);
    assert!(
        tc.clusters.iter().all(|c| c.exact_clade),
        "{:?}",
        tc.clusters
    );
    assert!(tc.spearman_all > 0.7, "{}", tc.spearman_all);
    let pc = r.pcs_comparison.as_ref().expect("pcs comparison");
    assert_eq!(pc.shared, 27);
    let top2 = &pc.cosines.iter().find(|c| c.0 == 2).unwrap().1;
    assert!(top2.iter().all(|&c| c > 0.9), "{top2:?}");
    assert!(pc.procrustes_top3.is_some());
    let json: serde_json::Value = serde_json::from_str(
        &fs::read_to_string(t.dir.join("out_compare/popsketch.json")).unwrap(),
    )
    .unwrap();
    assert_eq!(
        json["compare"]["tree"]["clusters"]
            .as_array()
            .unwrap()
            .len(),
        3
    );
    let html = fs::read_to_string(t.dir.join("out_compare/report.html")).unwrap();
    assert!(
        html.contains("Comparison with the supplied SNP results")
            && html.contains("is a clade of the tree")
    );
    // the Markdown report: the same sections, figures as standalone SVG files
    let md = fs::read_to_string(t.dir.join("out_compare/report.md")).unwrap();
    for needle in [
        "# popsketch: sample audit and coarse structure",
        "## 1. Audit",
        "## 2. Coarse structure (secondary)",
        "## 4. Comparison with the supplied SNP results",
        "| flag | samples | which |",
        "![size_vs_coverage](figures/size_vs_coverage.svg)",
        "![pca](figures/pca_1.svg)",
        "![tree](figures/tree.svg)",
        "What the audit cannot see.",
    ] {
        assert!(md.contains(needle), "report.md lacks {needle:?}");
    }
    for f in [
        "size_vs_coverage.svg",
        "pca_1.svg",
        "pca_2.svg",
        "distances.svg",
        "tree.svg",
    ] {
        let svg = fs::read_to_string(t.dir.join("out_compare/figures").join(f))
            .unwrap_or_else(|_| panic!("{f} missing"));
        assert!(
            svg.starts_with("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\""),
            "{f}: {}",
            &svg[..60.min(svg.len())]
        );
        assert!(svg.contains("<style>") && svg.ends_with("</svg>"), "{f}");
    }
    // the PDF report (written by `All`): a real PDF with pages
    let pdf = fs::read(t.dir.join("out_compare/report.pdf")).unwrap();
    assert!(
        pdf.starts_with(b"%PDF-") && pdf.len() > 5_000,
        "report.pdf: {} bytes",
        pdf.len()
    );
    // the page objects are inside compressed streams: check the trailer instead (the pages were checked with pdfinfo and pdftotext)
    assert!(
        pdf.windows(5).rev().take(64).any(|w| w == b"%%EOF"),
        "no %%EOF trailer"
    );
    assert!(String::from_utf8_lossy(&pdf).contains("startxref"));
    // the default writes the HTML only
    assert!(!t.dir.join("out_main").join("report.md").exists());
    // a missing file is a warning, not a failure
    let mut o2 = opts(&t, "compare2");
    o2.compare_tree = Some(t.dir.join("nope.nwk"));
    let r2 = run(&o2).unwrap();
    assert!(r2.warnings.iter().any(|w| w.contains("--compare-tree")));
    cleanup(&t);
}

#[test]
fn labels_that_do_not_follow_the_structure_give_no_conflicts_and_no_dapc() {
    let t = build("noise");
    // alternate two labels across the samples: neither is a coherent cluster of the sketches
    let mut labels = String::from("id\tnoise\n");
    for (i, (id, _)) in t.group_of.iter().enumerate() {
        labels.push_str(&format!("{id}\t{}\n", if i % 2 == 0 { "X" } else { "Y" }));
    }
    let lp = t.dir.join("noise_labels.tsv");
    fs::write(&lp, labels).unwrap();
    let mut o = opts(&t, "noise");
    o.labels = Some(lp);
    let r = run(&o).unwrap();
    let rep = &r.label_reports[0];
    assert!(rep.conflicts.is_empty(), "{:?}", rep.conflicts);
    assert_eq!(rep.unchecked, vec!["X".to_string(), "Y".to_string()]);
    assert!(r.dapc.is_none());
    assert!(
        r.warnings
            .iter()
            .any(|w| w.contains("DAPC") && w.contains("coherent")),
        "{:?}",
        r.warnings
    );
    cleanup(&t);
}

/// A recombining population: every genome is a random mosaic of blocks of three founders (about 1.5% from the root each), with a
/// little private variation. There are no groups, so the tool must not call a clear cut.
#[test]
fn a_recombining_population_is_not_split_into_clusters() {
    let dir = std::env::temp_dir().join(format!("popsketch_fx_recomb_{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(dir.join("reads")).unwrap();
    let root = random_genome(GLEN, 3);
    let founders: Vec<Vec<u8>> = (0..3).map(|f| mutate(&root, 0.015, 900 + f)).collect();
    let block = 4_000;
    let mut r = Rng(31337);
    for s in 0..24u64 {
        let mut g: Vec<u8> = Vec::with_capacity(GLEN);
        let mut start = 0;
        while start < GLEN {
            let end = (start + block).min(GLEN);
            g.extend_from_slice(&founders[r.below(3)][start..end]);
            start = end;
        }
        let genome = mutate(&g, 0.0015, 4000 + s);
        let mut t = String::new();
        reads(&genome, 0, GLEN, COV, 50_000 + s, &mut t, &format!("m{s}_"));
        fs::write(dir.join("reads").join(format!("mosaic{s:02}.fastq")), t).unwrap();
    }
    let o = Options {
        inputs: vec![dir.join("reads")],
        out: dir.join("out"),
        scaled: 5,
        max_bases: 0,
        quiet: true,
        threads: Some(4),
        ..Options::default()
    };
    let res = run(&o).unwrap();
    assert_eq!(
        res.included.len(),
        24,
        "nothing should be flagged in a clean recombining set"
    );
    let gap = res.gap.as_ref().unwrap();
    assert!(
        !matches!(gap.verdict, Verdict::Clear(_)),
        "a recombining population has no groups, yet: {:?} (jump {:.1} floors, floor {:.5})",
        gap.verdict,
        gap.gap_over_floor,
        res.floor.value
    );
    eprintln!(
        "recombining set: verdict {:?}, jump {:.2} floors, ratio {:.2}, floor {:.5}, top merge {:.5}",
        gap.verdict, gap.gap_over_floor, gap.ratio, res.floor.value, gap.top_height
    );
    let html = fs::read_to_string(dir.join("out/report.html")).unwrap();
    assert!(html.contains("No single clear cut") || html.contains("one population"));
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn threshold_options_and_no_pca_take_effect() {
    let t = build("thr");
    // a size threshold nothing can reach: the size flags (half, mixed) go away, the other planted problems stay
    let mut o = opts(&t, "thr");
    o.size_z = 1e6;
    o.no_pca = true;
    let r = run(&o).unwrap();
    let f = flagged(&r);
    assert!(!f.contains("half") && !f.contains("mixed"), "{f:?}");
    assert!(f.contains("lowcov0") && f.contains("foreign"), "{f:?}");
    // --no-pca: distances and clusters, no ordination, no DAPC, and the report says so
    assert!(r.dist.is_some() && r.clusters.is_some());
    assert!(r.ordination.is_none() && r.dapc.is_none());
    let html = fs::read_to_string(t.dir.join("out_thr/report.html")).unwrap();
    assert!(html.contains("--no-pca"));
    assert!(!t.dir.join("out_thr/pca.tsv").exists());
    // a lower floor multiple makes the clear cut easier to call; an impossible one makes it impossible
    let mut hard = opts(&t, "thr_hard");
    hard.min_floors = 1e6;
    hard.no_pca = true;
    let r2 = run(&hard).unwrap();
    assert!(
        matches!(r2.gap.as_ref().unwrap().verdict, Verdict::NoClearCut),
        "{:?}",
        r2.gap.as_ref().unwrap().verdict
    );
    assert!(r2.clusters.is_none());
    cleanup(&t);
}

#[test]
fn analysing_a_folder_of_sketches_gives_the_same_results_as_analysing_the_reads() {
    use popsketch::sketch_io::{cache_init, cache_write, sketch_sample, SketchParams};
    let t = build("fromsk");
    let direct = run(&opts(&t, "direct")).unwrap();
    // sketch every sample on its own, as the per-run jobs do (with halves), then forget the reads
    let params = SketchParams {
        scaled: 5,
        max_bases: 0,
        ..SketchParams::default()
    };
    let skdir = t.dir.join("sk");
    cache_init(&skdir, &params).unwrap();
    for e in fs::read_dir(t.dir.join("reads")).unwrap() {
        let p = e.unwrap().path();
        let id = p.file_stem().unwrap().to_string_lossy().to_string();
        let s = sketch_sample(&id, "reads", &[p], &params, true).unwrap();
        cache_write(&skdir, &s, &params).unwrap();
    }
    fs::remove_dir_all(t.dir.join("reads")).unwrap();
    let mut o = opts(&t, "fromsk");
    o.inputs = vec![];
    o.from_sketches = Some(skdir.clone());
    let r = run(&o).unwrap();
    assert_eq!(flagged(&r), flagged(&direct));
    assert_eq!(r.included.len(), direct.included.len());
    assert_eq!(r.floor.value, direct.floor.value);
    assert_eq!(r.clusters, direct.clusters);
    // other parameters than the sketches were made with are refused
    let mut bad = opts(&t, "fromsk_bad");
    bad.inputs = vec![];
    bad.from_sketches = Some(skdir);
    bad.scaled = 7;
    let err = match run(&bad) {
        Ok(_) => panic!("mismatched parameters were accepted"),
        Err(e) => e.to_string(),
    };
    assert!(err.contains("other parameters"), "{err}");
    cleanup(&t);
}

#[test]
fn label_tests_find_the_real_grouping_stay_inside_strata_and_can_be_turned_off() {
    let t = build("permanova");
    // group: the planted groups; study: spread over the samples so every group occurs in every study; noise: alternating
    let mut labels = String::from("id\tgroup\tstudy\tnoise\n");
    for (i, (id, g)) in t.group_of.iter().enumerate() {
        labels.push_str(&format!(
            "{id}\tg{g}\tstudy{}\t{}\n",
            i % 3,
            if i % 2 == 0 { "X" } else { "Y" }
        ));
    }
    let lp = t.dir.join("perm_labels.tsv");
    fs::write(&lp, labels).unwrap();
    let mut o = opts(&t, "permanova");
    o.labels = Some(lp.clone());
    o.strata = Some("study".into());
    o.permutations = 199;
    let r = run(&o).unwrap();
    let cols: Vec<&str> = r.group_tests.iter().map(|g| g.column.as_str()).collect();
    assert_eq!(cols, ["group", "noise"], "the strata column is not tested");
    let grp = r.group_tests[0].result.as_ref().unwrap();
    assert!(grp.p.unwrap() <= 0.05, "planted groups, p = {:?}", grp.p);
    assert!(grp.r2 > 0.3, "r2 = {}", grp.r2);
    assert_eq!(r.group_tests[0].strata.as_deref(), Some("study"));
    let noise = r.group_tests[1].result.as_ref().unwrap();
    assert!(noise.p.unwrap() > 0.01, "noise p = {:?}", noise.p);
    let tsv = fs::read_to_string(o.out.join("group_tests.tsv")).unwrap();
    assert!(tsv.starts_with("label_column\tstrata\t"), "{tsv}");
    assert_eq!(tsv.lines().count(), 3);
    // the report is `report.html` (this test once read `popsketch.html`, which is never written, and asserted nothing)
    let html = fs::read_to_string(o.out.join("report.html")).expect("report.html is written");
    let json = fs::read_to_string(o.out.join("popsketch.json")).unwrap();
    assert!(json.contains("\"group_tests\""));
    assert!(
        html.contains("Do the labels explain the distances?"),
        "the report has a label-test section"
    );
    // a strata column that does not exist: warning, free permutation
    let mut o2 = opts(&t, "permanova2");
    o2.labels = Some(lp.clone());
    o2.strata = Some("nope".into());
    o2.permutations = 99;
    let r2 = run(&o2).unwrap();
    assert!(r2
        .warnings
        .iter()
        .any(|w| w.contains("no such label column")));
    assert_eq!(r2.group_tests.len(), 4 - 1);
    // permutations 0: no tests, no file
    let mut o3 = opts(&t, "permanova3");
    o3.labels = Some(lp);
    o3.permutations = 0;
    let r3 = run(&o3).unwrap();
    assert!(r3.group_tests.is_empty());
    assert!(!exists(&o3.out.join("group_tests.tsv")));
    cleanup(&t);
}

#[test]
fn collapse_runs_the_analysis_on_representatives_writes_collapse_tsv_and_tests_labels_on_all_samples(
) {
    let t = build("collapse");
    let clones = add_clones(&t, 3);
    let mut labels = String::from("id\tgroup\n");
    for (id, g) in t.group_of.iter() {
        labels.push_str(&format!("{id}\tg{g}\n"));
    }
    for (c, _, g) in &clones {
        labels.push_str(&format!("{c}\tg{g}\n"));
    }
    let lp = t.dir.join("collapse_labels.tsv");
    fs::write(&lp, labels).unwrap();
    // without --collapse: nothing is written and nothing is weighted
    let mut base = opts(&t, "collapse_off");
    base.labels = Some(lp.clone());
    base.permutations = 49;
    base.floor_samples = 1000;
    let off = run(&base).unwrap();
    assert!(off.collapse.is_none());
    assert!(!exists(&base.out.join("collapse.tsv")));
    // a very loose rule must still keep at least 3 representatives or skip; a normal one gives a consistent table
    let mut o = opts(&t, "collapse_on");
    o.labels = Some(lp);
    o.permutations = 49;
    o.floor_samples = 1000;
    o.collapse = Some(popsketch::collapse::Rule::Mean);
    let r = run(&o).unwrap();
    let c = r.collapse.as_ref().expect("collapse ran");
    // the three planted exact copies are merged into their originals (distance 0 is within any threshold)
    assert!(
        c.kept >= 3 && c.kept + 3 <= c.input,
        "kept {} of {}",
        c.kept,
        c.input
    );
    for (copy, orig, _) in &clones {
        let rep_of = |id: &str| {
            c.rows
                .iter()
                .find(|x| x.id == id)
                .map(|x| x.representative.clone())
                .unwrap()
        };
        assert_eq!(rep_of(copy), rep_of(orig), "{copy} is a copy of {orig}");
    }
    assert_eq!(c.input, off.included.len());
    assert_eq!(
        r.included.len(),
        c.kept,
        "the analysis runs on the representatives"
    );
    assert_eq!(c.rows.len(), c.input);
    assert_eq!(
        c.rows.iter().filter(|x| x.is_representative).count(),
        c.kept
    );
    // every representative's size is the number of rows that name it
    for row in &c.rows {
        let (id, rep, size, is_rep) = (
            &row.id,
            &row.representative,
            &row.cluster_size,
            row.is_representative,
        );
        assert_eq!(
            *size,
            c.rows.iter().filter(|x| &x.representative == rep).count(),
            "{id}"
        );
        assert_eq!(is_rep, id == rep);
    }
    let tsv = fs::read_to_string(o.out.join("collapse.tsv")).unwrap();
    assert!(
        tsv.starts_with("id\trepresentative\tcluster_size\t"),
        "{tsv}"
    );
    assert_eq!(tsv.lines().count(), c.input + 1);
    let json = fs::read_to_string(o.out.join("popsketch.json")).unwrap();
    assert!(json.contains("\"collapse\"") && json.contains("\"representatives\""));
    // the ordination, tree and distances have one row per representative
    assert_eq!(r.dist.as_ref().unwrap().n, c.kept);
    // the clusters that span label values are listed, one summary per label column
    assert_eq!(r.collapse_mix.len(), 1);
    assert_eq!(r.collapse_mix[0].column, "group");
    assert!(r.collapse_mix[0].mixed <= r.collapse_mix[0].multi);
    assert_eq!(r.mixed_clusters.len(), r.collapse_mix[0].mixed);
    let cl = fs::read_to_string(o.out.join("collapse_labels.tsv")).unwrap();
    assert!(
        cl.starts_with("label_column\trepresentative\tcluster_size\tdistinct_values\tvalues"),
        "{cl}"
    );
    assert_eq!(cl.lines().count(), 1 + r.mixed_clusters.len());
    // the label test runs on all samples, not on the representatives, and is not weighted
    let g = r.group_tests[0].result.as_ref().unwrap();
    assert!(!g.weighted);
    assert_eq!(g.n, off.group_tests[0].result.as_ref().unwrap().n);
    // every sample has halves here, so none is imputed; the column says so
    let ct = fs::read_to_string(o.out.join("collapse.tsv")).unwrap();
    assert!(
        ct.lines().next().unwrap().ends_with("\tsplit_half_imputed"),
        "{ct}"
    );
    assert!(c.rows.iter().all(|x| !x.imputed));
    assert!(!r.warnings.iter().any(|w| w.contains("species median")));
    // with halves for only 5 samples the others get the species median: marked, and warned about
    let mut few = opts(&t, "collapse_few_halves");
    few.labels = None;
    few.permutations = 0;
    few.floor_samples = 5;
    few.collapse = Some(popsketch::collapse::Rule::Mean);
    let rf = run(&few).unwrap();
    let cf = rf.collapse.as_ref().expect("collapse ran");
    let imputed = cf.rows.iter().filter(|x| x.imputed).count();
    assert!(
        imputed > 0 && imputed < cf.input,
        "{imputed} of {}",
        cf.input
    );
    assert!(
        rf.warnings.iter().any(
            |w| w.contains(&format!("{imputed} of {} samples", cf.input))
                && w.contains("species median")
        ),
        "{:?}",
        rf.warnings
    );
    cleanup(&t);
}

#[test]
fn label_aware_collapse_never_merges_samples_with_different_labels() {
    let t = build("collapse_within");
    let clones = add_clones(&t, 3);
    // a label that does not follow the structure, so near-identical samples often differ in it; each planted copy gets the
    // other batch than its original, so the free collapse must produce mixed clusters and the label-aware one none
    let mut labels = String::from("id\tgroup\tbatch\n");
    let mut batch = std::collections::HashMap::new();
    for (i, (id, g)) in t.group_of.iter().enumerate() {
        labels.push_str(&format!("{id}\tg{g}\tb{}\n", i % 2));
        batch.insert(id.clone(), i % 2);
    }
    for (c, orig, g) in &clones {
        labels.push_str(&format!("{c}\tg{g}\tb{}\n", 1 - batch[orig]));
    }
    let lp = t.dir.join("within_labels.tsv");
    fs::write(&lp, labels).unwrap();
    let mk = |name: &str, within: &[&str]| {
        let mut o = opts(&t, name);
        o.labels = Some(lp.clone());
        o.permutations = 0;
        o.floor_samples = 1000;
        o.collapse = Some(popsketch::collapse::Rule::Max);
        o.collapse_within = within.iter().map(|s| s.to_string()).collect();
        o
    };
    let free = run(&mk("within_none", &[])).unwrap();
    let o = mk("within_batch", &["batch"]);
    let aware = run(&o).unwrap();
    let c = aware.collapse.as_ref().unwrap();
    assert_eq!(c.within, vec!["batch".to_string()]);
    // every cluster has one batch: a sample's batch equals its representative's
    let batch_of: std::collections::HashMap<String, String> = fs::read_to_string(&lp)
        .unwrap()
        .lines()
        .skip(1)
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (f[0].to_string(), f[2].to_string())
        })
        .collect();
    for row in &c.rows {
        let (id, rep) = (&row.id, &row.representative);
        assert_eq!(batch_of[id], batch_of[rep], "{id} merged into {rep}");
    }
    // no cluster of the restricted collapse spans two batches; the free collapse can
    let mix = |r: &popsketch::pipeline::Results| {
        r.collapse_mix
            .iter()
            .find(|m| m.column == "batch")
            .unwrap()
            .mixed
    };
    assert_eq!(mix(&aware), 0);
    assert!(aware.mixed_clusters.iter().all(|m| m.column != "batch"));
    // the free collapse merged each copy with its original, across batches
    assert!(
        mix(&free) >= 1,
        "free collapse mixed clusters: {}",
        mix(&free)
    );
    assert!(free.mixed_clusters.iter().any(|m| m.column == "batch"));
    // (leader clustering gives no guarantee about the number of representatives of the restricted collapse: not asserted)
    // `all` uses every label column; an unknown column is ignored with a warning
    let all = run(&mk("within_all", &["all"])).unwrap();
    assert_eq!(all.collapse.as_ref().unwrap().within, ["group", "batch"]);
    let bad = run(&mk("within_bad", &["nope"])).unwrap();
    assert!(bad
        .warnings
        .iter()
        .any(|w| w.contains("no such label column")));
    assert!(bad.collapse.as_ref().unwrap().within.is_empty());
    cleanup(&t);
}
