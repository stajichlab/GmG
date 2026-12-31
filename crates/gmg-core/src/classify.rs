//! Building the result record of one input (and the TSV views of many) from a sketch: the single implementation behind
//! `gmg run` and the browser (gmg-wasm), so both produce the same `results.jsonl` / `results.tsv` for the same input.
//! Feature `json`.

use crate::{downsample, guess, guess_json, RefIndex, SketchFile, Thresholds, RANKS};
use serde_json::{json, Value};
use std::collections::HashMap;

/// Bump when a column of results.tsv / hits.tsv or a key of results.jsonl / run.json changes meaning.
pub const SCHEMA_VERSION: u32 = 12; // 12: qc.species_close and flag species_close_in_complex (#290). 11: species-complex table from PopSeq; guess.species_complex gains code, resolved, margin, other_species; qc.complex_mixture and flag complex_mixture_suspected; complex floor 0.97 (#294). 10: species_complex (record guess.species_complex and TSV column; FOSC species calls withheld as species_complex). 9: routing_hint in the record (results.jsonl, Python, wasm; the TSV columns are unchanged). 8: explained_fraction, second_taxon, second_explained_fraction columns, mixture_suspected flag. 7: coverage_est column (reads). 6: taxid_<rank> columns, top_hit_label. 5: withheld column. 4: expected, expected_match columns (sample sheet). 2: tentative_genus column; balanced default thresholds. 3: error_code column, plain error messages

/// Species ANI cutoff for read sets (#32): repeated sequencing errors lower the containment ANI of a read set, so the
/// assembly cutoff (0.9938) leaves 8-15% of correct species unnamed. With *C. immitis* left out of the reference its reads
/// match *C. posadasii* at ANI 0.976-0.980 and are named at 0.99 in 0.6% of sets; at 0.985 also 0.6%, at 0.98 10%.
/// Only lowers a cutoff that is above this value and is still reachable (<= 1.0, so `novel` stays off).
pub const READS_SPECIES_MIN_ANI: f64 = 0.99;

pub use crate::fastx::SeqStats;

/// Expected genome size range (Mb) of the called phylum, from the reference (`RefIndex::size_range_mb`), by phylum name.
pub type SizeRanges = HashMap<String, Option<(f64, f64, String)>>;

/// Per-reference facts used when classifying: expected genome size ranges, and the phyla that are not fungi
/// (decoy genomes added to the reference, listed in the manifest as `non_fungal_phyla`).
pub struct Context {
    pub ranges: SizeRanges,
    pub non_fungal: Vec<String>,
}

impl Context {
    pub fn new(ix: &RefIndex) -> Context {
        let non_fungal = ix.non_fungal.clone();
        Context {
            ranges: size_ranges(ix),
            non_fungal,
        }
    }
}

/// What identifies an input in its record.
pub struct Item<'a> {
    pub id: &'a str,
    /// as shown in results (the CLI passes the file path; the browser the file name)
    pub path: &'a str,
    pub size_bytes: u64,
    /// `assembly` or `reads`
    pub kind: &'a str,
}

/// Best-hit ANI below which a phylum call is marked `weak_phylum` (assemblies). Measured on the RefSeq truth set (index 2026.10.3):
/// phylum precision is 0.998 for leave-one-out and 0.981 for leave-genus-out at best-hit ANI >= 0.85, and 0.858 for leave-genus-out overall; all
/// wrong leave-one-out phylum calls are chance hits below 0.86. The call is kept (the user chose to flag, not withhold).
pub const WEAK_PHYLUM_ANI: f64 = 0.85;
/// reads: `high_error_reads` when the k-mer survival estimated from the abundance histogram (coverage_est over the base coverage of the
/// nearest reference genome) is at most this, i.e. an error rate of about 3.3% or more ((1-e)^21 <= 0.5); only judged from this base coverage up
/// (below it the estimate is too noisy: 2% errors at 0.25x read like 5%). reports/validation/long_reads.md (#44).
pub const HIGH_ERROR_SURVIVAL: f64 = 0.5;
pub const HIGH_ERROR_MIN_COVERAGE: f64 = 1.0;

/// Best-hit ANI to a non-fungal decoy at or above which an input is flagged `not_fungal` (the largest ANI of a real fungus to a
/// decoy in the 1,257-genome post-freeze set plus IndigoAg was 0.881; non-fungal relatives of a decoy are well above 0.9).
pub const NOT_FUNGAL_MIN_ANI: f64 = 0.90;

/// Mixture detector (#31): the genus that explains most of the query hashes the genus of the best hit does not explain
/// is a second taxon when it explains at least this fraction of ALL query hashes, at least `MIXTURE_MIN_HASHES` hashes, and
/// at least `MIXTURE_MIN_CONCENTRATION` of those hashes sit in one of its genomes (one organism, not conserved sequence
/// scattered over many genomes). Chosen from data: reports/validation/mixture_detector.md.
pub const MIXTURE_MIN_FRACTION: f64 = 0.01;
pub const MIXTURE_MIN_HASHES: u32 = 20;
pub const MIXTURE_MIN_CONCENTRATION: f64 = 0.5;
/// and at least this share of the hashes the best hit's genus does not explain (a pure input of a novel species leaves most
/// hashes unexplained, so a small second genus is a small share of the rest; a mixture of known organisms leaves little else).
pub const MIXTURE_MIN_FRACTION_OF_REST: f64 = 0.3;

/// Species-complex mixture check (#294): when a complex is reported, the other complex that explains most of the query
/// hashes no genome of the called complex has is a second complex when it explains at least this fraction of ALL query
/// hashes, at least `COMPLEX_MIXTURE_MIN_HASHES` hashes, at least `COMPLEX_MIXTURE_MIN_CONCENTRATION` of them sit in
/// one of its genomes, and it holds at least `COMPLEX_MIXTURE_MIN_FRACTION_OF_REST` of the hashes the called complex does
/// not explain. The last rule matters here: a complex with few reference genomes leaves much of a clean genome
/// unexplained, and a sister complex with one genome then has a small share of that rest at high concentration.
/// 0.5, not the genus detector's 0.3: with each genome's species hidden, six F. proliferatum genomes reached 0.35-0.38
/// (2% FOSC hashes), while every detected in-silico mixture had 0.58 or more.
/// The genus detector cannot see this mixture: both complexes are in one genus. Chosen from data:
/// reports/validation/complex_mixture.md.
pub const COMPLEX_MIXTURE_MIN_FRACTION: f64 = 0.01;
pub const COMPLEX_MIXTURE_MIN_HASHES: u32 = 20;
pub const COMPLEX_MIXTURE_MIN_CONCENTRATION: f64 = 0.5;
pub const COMPLEX_MIXTURE_MIN_FRACTION_OF_REST: f64 = 0.5;

/// `min_abund` value that asks for the abundance cutoff chosen from the histogram of a read set (`--min-abund auto`).
pub const MIN_ABUND_AUTO: u32 = u32::MAX;

/// Classify one sketched input. Returns the record (the line of `results.jsonl`) and the query hashes it was classified
/// with, or a message when the input cannot be classified (too short, k/seed mismatch).
#[allow(clippy::too_many_arguments)]
pub fn classify(
    ix: &RefIndex,
    th: &Thresholds,
    ctx: &Context,
    item: &Item,
    sk: SketchFile,
    st: &SeqStats,
    min_abund: u32,
    top: usize,
    skip: &dyn Fn(u32) -> bool,
) -> Result<(Value, Vec<u64>), String> {
    let reads = item.kind == "reads";
    if st.total_len == 0 {
        return Err("no sequence records".into());
    }
    if st.total_len < ix.ksize as u64 {
        return Err("input is too short for one k-mer window".into());
    }
    // reads: the abundance cutoff may be chosen from the histogram, and the coverage is estimated from it
    let cov = if reads {
        sk.abunds.as_deref().and_then(crate::coverage::profile)
    } else {
        None
    };
    let min_abund = if min_abund == MIN_ABUND_AUTO {
        match sk.abunds.as_deref() {
            Some(a) if reads => crate::coverage::auto_min_abund(a),
            _ => 1,
        }
    } else {
        min_abund
    };
    let coverage_est = cov.as_ref().map(|c| {
        let mean_len = st.total_len as f64 / st.n_records.max(1) as f64;
        let v = crate::coverage::base_coverage(c.kmer, mean_len, ix.ksize);
        (v, c.basis)
    });
    let hist = if reads {
        abundance_hist(&sk, min_abund)
    } else {
        None
    };
    let hashes = query_hashes_from(ix, sk, min_abund)?;
    let reads_th;
    let th = if reads && th.min_ani[5] > READS_SPECIES_MIN_ANI && th.min_ani[5] <= 1.0 {
        let mut t = th.clone();
        t.min_ani[5] = READS_SPECIES_MIN_ANI;
        reads_th = t;
        &reads_th
    } else {
        th
    };
    let is_decoy = |gi: u32| {
        let ph = &ix.genomes[gi as usize].lineage[0];
        ctx.non_fungal.iter().any(|n| n == ph)
    };
    let mut g = guess(ix, &hashes, skip, th);
    // the input is nearest to non-fungal decoys: its phylum call, or failing that its best hit, is one of the listed phyla.
    // A real relative (ANI >= NOT_FUNGAL_MIN_ANI) says "not a fungus". A distant best hit says nothing either way, because a
    // divergent fungus and a divergent non-fungus both land on whichever decoy is nearest by chance (ANI 0.75-0.88): the call
    // is then made again without the decoys, so a divergent fungus gets the call it would get from an index without them
    // (instead of e.g. a Chordata phylum), and the flag `distant_non_fungal_hit` records what happened.
    let near_decoy = !ctx.non_fungal.is_empty()
        && (g.calls[0]
            .as_deref()
            .is_some_and(|p| ctx.non_fungal.iter().any(|n| n == p))
            // a best hit alone (no phylum call, e.g. 2 shared hashes of a bacterium) is not "nearest to a decoy": nothing was called from it
            || (g.calls[0].is_some() && g.top.as_ref().is_some_and(|t| is_decoy(t.genome))));
    let top_ani = g.top.as_ref().map_or(0.0, |t| t.ani);
    let not_fungal = near_decoy && top_ani >= NOT_FUNGAL_MIN_ANI;
    let distant_decoy = near_decoy && !not_fungal;
    if distant_decoy {
        g = guess(ix, &hashes, &|gi| skip(gi) || is_decoy(gi), th);
    }
    let mut gj = guess_json(ix, &g, item.path, top);
    gj["withheld"] = withheld_json(&g, th);
    let (best, status) = status_of(&g);
    let split = ix.phylum_exclusive(&hashes, skip);
    // mixture detector: what the genus of the best hit explains, and what another genus explains of the rest. Flag only,
    // the call is not changed. Not for inputs that are nearest to a non-fungal decoy; decoys are invisible to the pass.
    let mixture = if not_fungal {
        None
    } else {
        mixture_scan(ix, &g, &hashes, &|gi| skip(gi) || is_decoy(gi))
    };
    let complex_mixture = if not_fungal {
        None
    } else {
        complex_mixture_scan(ix, &g, &hashes, th, &|gi| skip(gi) || is_decoy(gi))
    };
    let est_mb = hashes.len() as f64 * ix.scaled as f64 / 1e6;
    let range = if reads {
        None
    } else {
        g.calls[0]
            .as_deref()
            .and_then(|ph| ctx.ranges.get(ph))
            .filter(|r| r.is_some())
            .or_else(|| ctx.ranges.get(""))
            .and_then(|r| r.as_ref())
    };
    let mut flags = qc_flags(
        item.kind,
        st,
        hashes.len(),
        gj.get("top").filter(|t| !t.is_null()),
        range.map(|r| (est_mb, r)),
    );
    if not_fungal {
        flags.push("not_fungal");
    } else if distant_decoy {
        flags.push("distant_non_fungal_hit");
    }
    if mixture.as_ref().is_some_and(|m| m.suspected) {
        flags.push("mixture_suspected");
    }
    if complex_mixture.as_ref().is_some_and(|m| m.suspected) {
        flags.push("complex_mixture_suspected");
    }
    // another species of the same complex is as close as the top hit (#290); the species call stays
    if g.species_close.as_ref().is_some_and(|c| c.flagged()) {
        flags.push("species_close_in_complex");
    }
    // reads are left out: sequencing errors lower their ANI without the genome being distant
    if !reads && g.calls[0].is_some() && g.top.as_ref().is_some_and(|t| t.ani < WEAK_PHYLUM_ANI) {
        flags.push("weak_phylum");
    }
    // reads: error rate from the k-mer survival: the abundance histogram sees only the k-mers without an error, a fraction (1-e)^k of the
    // genome's, so coverage_est / (bases / genome size) = (1-e)^k; the genome size is that of the nearest reference genome (hashes x scaled)
    let mut error_est = None;
    if reads {
        if let (Some((cov, _)), Some(t)) = (coverage_est, g.top.as_ref()) {
            let ref_size = ix.genomes[t.genome as usize].n_hashes as f64 * ix.scaled as f64;
            let base_cov = if ref_size > 0.0 {
                st.total_len as f64 / ref_size
            } else {
                0.0
            };
            if base_cov >= HIGH_ERROR_MIN_COVERAGE {
                let surv = (cov / base_cov).clamp(0.0, 1.0);
                error_est = Some((1.0 - surv.powf(1.0 / ix.ksize as f64), surv));
                if surv <= HIGH_ERROR_SURVIVAL {
                    flags.push("high_error_reads");
                }
            }
        }
    }
    let mut qc = json!({"n_records": st.n_records, "total_bases": st.total_len, "n50": st.n50,
               "non_acgt_fraction": if st.total_len > 0 { st.non_acgt as f64 / st.total_len as f64 } else { 0.0 },
               "n_hashes": hashes.len(), "min_abund": min_abund});
    if let Some(h) = hist {
        qc["abundance_hist"] = h;
    }
    if let Some((e, surv)) = error_est {
        qc["error_est"] = json!((e * 1000.0).round() / 1000.0);
        qc["kmer_survival_est"] = json!((surv * 1000.0).round() / 1000.0);
    }
    if let Some((v, basis)) = coverage_est {
        qc["coverage_est"] = json!((v * 100.0).round() / 100.0);
        qc["coverage_basis"] = json!(basis);
    }
    if let Some((lo, hi, basis)) = range {
        qc["size_est_mb"] = json!((est_mb * 100.0).round() / 100.0);
        qc["size_range_mb"] = json!([(lo * 100.0).round() / 100.0, (hi * 100.0).round() / 100.0]);
        qc["size_range_basis"] = json!(basis);
    }
    if let Some(m) = &mixture {
        qc["mixture"] = m.to_json();
    }
    if let Some(m) = &complex_mixture {
        qc["complex_mixture"] = m.to_json();
    }
    if let Some(c) = &g.species_close {
        qc["species_close"] = species_close_json(ix, c);
    }
    qc["phylum_split"] = json!(split
        .iter()
        .take(3)
        .map(|(p, c)| json!({"phylum": p, "hashes": c}))
        .collect::<Vec<_>>());
    let rec = json!({
        "schema_version": SCHEMA_VERSION, "id": item.id, "path": item.path, "size_bytes": item.size_bytes, "kind": item.kind,
        "status": status, "best_rank": best.map(|i| RANKS[i]), "message": null,
        "qc": qc, "qc_flags": flags, "guess": gj,
    });
    let mut rec = rec;
    rec["routing_hint"] = routing_hint(&rec);
    Ok((rec, hashes))
}

/// `qc.species_close` (#290): the best hit of another species of the complex of the species vote. `flagged` is the flag
/// `species_close_in_complex`: `close` (the ANI gap is at most `SPECIES_CLOSE_MARGIN`) and `species_called`.
pub fn species_close_json(ix: &RefIndex, c: &crate::SpeciesClose) -> Value {
    let r4 = |x: f64| (x * 10_000.0).round() / 10_000.0;
    let o = c.other.as_ref();
    json!({"species": c.species, "code": c.code,
           "other_species": o.map(|o| o.species.as_str()),
           "other_genome": o.map(|o| ix.genomes[o.genome as usize].id.as_str()),
           "other_ani": o.map(|o| r4(o.ani)), "ani_gap": o.map(|o| r4(o.gap)),
           "margin": crate::SPECIES_CLOSE_MARGIN,
           "close": c.close, "species_called": c.species_called, "flagged": c.flagged()})
}

/// Outcome of the mixture scan (`qc.mixture`).
pub struct Mixture {
    /// genus of the best hit and the fraction of the query hashes found in any of its genomes
    pub primary: String,
    pub explained_fraction: f64,
    /// the other genus that explains most of the remaining hashes, with its phylum
    pub second: Option<Second>,
    pub suspected: bool,
}

pub struct Second {
    pub taxon: String,
    pub phylum: String,
    pub hashes: u32,
    /// of all query hashes
    pub fraction: f64,
    /// of the remaining (not explained by the primary genus) query hashes
    pub fraction_of_rest: f64,
    /// share of the genome of that genus with most of those hashes that they cover
    pub ref_coverage: f64,
    /// share of the hashes of that genus found in its single best genome: near 1 for one organism, low for scattered
    /// conserved sequence spread over many genomes of the genus
    pub concentration: f64,
}

impl Mixture {
    pub fn to_json(&self) -> Value {
        let r4 = |x: f64| (x * 10_000.0).round() / 10_000.0;
        let mut v = json!({"primary": self.primary, "explained_fraction": r4(self.explained_fraction),
                           "suspected": self.suspected});
        if let Some(s) = &self.second {
            v["second"] = json!({"taxon": s.taxon, "rank": "genus", "phylum": s.phylum, "hashes": s.hashes,
                                 "explained_fraction": r4(s.fraction), "fraction_of_rest": r4(s.fraction_of_rest),
                                 "ref_coverage": r4(s.ref_coverage), "concentration": r4(s.concentration)});
        }
        v
    }
}

/// One pass over the query hashes: the share explained by the genus of the best hit, and the other genus that explains
/// most of the rest. `skip` hides reference genomes (exclusion masks, decoys). `None` without a best hit or a genus.
pub fn mixture_scan(
    ix: &RefIndex,
    g: &crate::Guess,
    hashes: &[u64],
    skip: &dyn Fn(u32) -> bool,
) -> Option<Mixture> {
    let top = g.top.as_ref()?;
    let primary = ix.lineage_ids[top.genome as usize][4];
    if primary == 0 || hashes.is_empty() {
        return None;
    }
    let e = ix.explained_by_genus(hashes, primary, skip);
    let n = hashes.len() as f64;
    let rest = hashes.len() as f64 - e.primary as f64;
    let best = e
        .genus
        .iter()
        .enumerate()
        .skip(1)
        .filter(|&(_, &c)| c > 0)
        .max_by_key(|&(i, &c)| (c, std::cmp::Reverse(i)));
    let second = best.map(|(gid, &c)| {
        let gid = gid as u32;
        let (gi, shared) = e
            .genome
            .iter()
            .enumerate()
            .filter(|&(i, _)| ix.lineage_ids[i][4] == gid)
            .max_by_key(|&(i, &c)| (c, std::cmp::Reverse(i)))
            .map(|(i, &c)| (i, c))
            .unwrap_or((0, 0));
        let any = ix
            .lineage_ids
            .iter()
            .position(|l| l[4] == gid)
            .unwrap_or(gi);
        let gi = if shared > 0 { gi } else { any };
        Second {
            taxon: ix.taxa[4][gid as usize].clone(),
            phylum: ix.genomes[gi].lineage[0].clone(),
            hashes: c,
            fraction: c as f64 / n,
            fraction_of_rest: if rest > 0.0 { c as f64 / rest } else { 0.0 },
            ref_coverage: shared as f64 / ix.genomes[gi].n_hashes.max(1) as f64,
            concentration: shared as f64 / c.max(1) as f64,
        }
    });
    let suspected = second.as_ref().is_some_and(|s| {
        s.fraction >= MIXTURE_MIN_FRACTION
            && s.hashes >= MIXTURE_MIN_HASHES
            && s.concentration >= MIXTURE_MIN_CONCENTRATION
            && s.fraction_of_rest >= MIXTURE_MIN_FRACTION_OF_REST
    });
    Some(Mixture {
        primary: ix.taxa[4][primary as usize].clone(),
        explained_fraction: e.primary as f64 / n,
        second,
        suspected,
    })
}

/// Outcome of the species-complex mixture check (`qc.complex_mixture`, #294).
pub struct ComplexMixture {
    /// code of the called complex and the fraction of the query hashes found in any genome of a species of it
    pub primary: String,
    pub explained_fraction: f64,
    pub second: Option<ComplexSecond>,
    pub suspected: bool,
}

pub struct ComplexSecond {
    pub code: String,
    pub complex: String,
    /// the species of the genome of that complex with most of those hashes
    pub species: String,
    pub hashes: u32,
    /// of all query hashes
    pub fraction: f64,
    /// of the hashes the called complex does not explain
    pub fraction_of_rest: f64,
    /// share of the second complex's hashes found in that one genome
    pub concentration: f64,
}

impl ComplexMixture {
    pub fn to_json(&self) -> Value {
        let r4 = |x: f64| (x * 10_000.0).round() / 10_000.0;
        let mut v = json!({"primary": self.primary, "explained_fraction": r4(self.explained_fraction),
                           "suspected": self.suspected});
        if let Some(s) = &self.second {
            v["second"] = json!({"code": s.code, "complex": s.complex, "species": s.species, "hashes": s.hashes,
                                 "explained_fraction": r4(s.fraction), "fraction_of_rest": r4(s.fraction_of_rest),
                                 "concentration": r4(s.concentration)});
        }
        v
    }
}

/// One pass over the query hashes, grouping reference genomes by the complex of their species: the share explained by
/// the called complex, and the other complex that explains most of the rest. Only when a resolved complex is reported.
/// Genomes whose species is not in the table, or has a provisional name, are in no group.
pub fn complex_mixture_scan(
    ix: &RefIndex,
    g: &crate::Guess,
    hashes: &[u64],
    th: &crate::Thresholds,
    skip: &dyn Fn(u32) -> bool,
) -> Option<ComplexMixture> {
    let called = g.species_complex.as_ref().filter(|c| c.resolved)?;
    let table = th.species_complexes.as_deref()?;
    if hashes.is_empty() {
        return None;
    }
    let mut codes: Vec<&str> = vec![""];
    let mut names: Vec<&str> = vec![""];
    let group: Vec<u32> = ix
        .genomes
        .iter()
        .map(|gm| {
            let sp = &gm.lineage[5];
            if sp.is_empty() || crate::index::is_placeholder_species(sp) {
                return 0;
            }
            let Some(e) = crate::complexes::lookup(table, sp) else {
                return 0;
            };
            match codes.iter().position(|c| *c == e.code) {
                Some(i) => i as u32,
                None => {
                    codes.push(&e.code);
                    names.push(&e.complex);
                    (codes.len() - 1) as u32
                }
            }
        })
        .collect();
    let primary = codes.iter().position(|c| *c == called.code)? as u32;
    let group_of = |gi: u32| group.get(gi as usize).copied().unwrap_or(0);
    let e = ix.explained_by_group(hashes, &group_of, codes.len(), primary, skip);
    let n = hashes.len() as f64;
    let rest = n - e.primary as f64;
    let second = e
        .genus
        .iter()
        .enumerate()
        .skip(1)
        .filter(|&(i, &c)| c > 0 && i as u32 != primary)
        .max_by_key(|&(i, &c)| (c, std::cmp::Reverse(i)))
        .map(|(gid, &c)| {
            let (gi, shared) = e
                .genome
                .iter()
                .enumerate()
                .filter(|&(i, _)| group[i] == gid as u32)
                .max_by_key(|&(i, &c)| (c, std::cmp::Reverse(i)))
                .map(|(i, &c)| (i, c))
                .unwrap_or((0, 0));
            ComplexSecond {
                code: codes[gid].to_string(),
                complex: names[gid].to_string(),
                species: ix.genomes[gi].lineage[5].clone(),
                hashes: c,
                fraction: c as f64 / n,
                fraction_of_rest: if rest > 0.0 { c as f64 / rest } else { 0.0 },
                concentration: shared as f64 / c.max(1) as f64,
            }
        });
    let suspected = second.as_ref().is_some_and(|s| {
        s.fraction >= COMPLEX_MIXTURE_MIN_FRACTION
            && s.hashes >= COMPLEX_MIXTURE_MIN_HASHES
            && s.concentration >= COMPLEX_MIXTURE_MIN_CONCENTRATION
            && s.fraction_of_rest >= COMPLEX_MIXTURE_MIN_FRACTION_OF_REST
    });
    Some(ComplexMixture {
        primary: called.code.clone(),
        explained_fraction: e.primary as f64 / n,
        second,
        suspected,
    })
}

/// The record of an input that could not be processed.
pub fn error_record(item: &Item, code: &str, message: &str, action: &str) -> Value {
    json!({"schema_version": SCHEMA_VERSION, "id": item.id, "path": item.path, "size_bytes": item.size_bytes, "kind": item.kind,
           "status": "error", "best_rank": null, "error_code": code, "message": message,
           "error_action": action, "qc": null, "qc_flags": [], "guess": null,
           "routing_hint": routing_hint_error()})
}

/// What a consumer that needs a phylum (MATPredict) should take from a record (`routing_hint`). `usable` is true only when the
/// phylum is called with the thresholds in force, is not flagged `not_fungal` and is not a `weak_phylum` call (best-hit ANI below
/// `WEAK_PHYLUM_ANI`, about 4 in 5 right for divergent genomes): a consumer that searches by phylum loses more from a wrong phylum than
/// from none. `phylum`/`deepest_*` are reported whenever a call exists, so a consumer may apply its own rule; `reason` is a short
/// code when `usable` is false (`no_phylum_call`, `not_fungal`, `weak_phylum`, `error`), else null. `deepest_taxid` is null when the
/// reference carries no NCBI taxid at that rank.
pub fn routing_hint(rec: &Value) -> Value {
    let calls = &rec["guess"]["calls"];
    let flag = |f: &str| {
        rec["qc_flags"]
            .as_array()
            .is_some_and(|a| a.iter().any(|x| x == f))
    };
    let phylum = calls["phylum"]["taxon"].as_str();
    let deepest = RANKS.iter().rev().find(|r| calls[**r]["taxon"].is_string());
    let reason = if phylum.is_none() {
        Some("no_phylum_call")
    } else if flag("not_fungal") {
        Some("not_fungal")
    } else if flag("weak_phylum") {
        Some("weak_phylum")
    } else {
        None
    };
    json!({
        "usable": reason.is_none(),
        "reason": reason,
        "phylum": phylum,
        "phylum_taxid": calls["phylum"]["taxid"],
        "deepest_rank": deepest,
        "deepest_taxid": deepest.map_or(Value::Null, |r| calls[*r]["taxid"].clone()),
    })
}

fn routing_hint_error() -> Value {
    json!({"usable": false, "reason": "error", "phylum": null, "phylum_taxid": null,
           "deepest_rank": null, "deepest_taxid": null})
}

/// Why a file held in memory cannot be read as FASTA/FASTQ (the browser has no file system to inspect; gzip is
/// decompressed before this). Mirrors the codes of the CLI (`docs/results-schema.md`).
pub fn bytes_error(bytes: &[u8], reason: &str) -> (&'static str, &'static str, &'static str) {
    if bytes.is_empty() {
        return (
            "empty_file",
            "The file is empty (0 bytes).",
            "Re-download or re-copy it.",
        );
    }
    match bytes.iter().find(|b| !b.is_ascii_whitespace()) {
        None => (
            "no_sequence_records",
            "The file has no sequence records (only blank content).",
            "Check that it is the right file.",
        ),
        Some(b'>') | Some(b'@') => {
            if reason.contains("too short") {
                (
                    "too_short",
                    "The input has fewer bases than one k-mer window.",
                    "Provide a real genome or read set.",
                )
            } else {
                (
                    "no_sequence_records",
                    "The file has a header but no sequence.",
                    "Check that the download or conversion finished.",
                )
            }
        }
        Some(_) => (
            "not_sequence_file",
            "The file does not look like FASTA or FASTQ.",
            "GmG reads FASTA (starting with '>') or FASTQ (starting with '@'), optionally gzipped.",
        ),
    }
}

pub fn size_ranges(ix: &RefIndex) -> SizeRanges {
    let mut m: SizeRanges = HashMap::new();
    m.insert(String::new(), ix.size_range_mb(None));
    for ph in ix.taxa[0].iter().skip(1) {
        m.insert(ph.clone(), ix.size_range_mb(Some(ph)));
    }
    m
}

/// QC flags explain a result, they never change a call (docs/qc.md has the rationale for every threshold).
pub fn qc_flags(
    kind: &str,
    st: &SeqStats,
    n_hashes: usize,
    top: Option<&Value>,
    size: Option<(f64, &(f64, f64, String))>,
) -> Vec<&'static str> {
    let mut f = Vec::new();
    if kind == "assembly" {
        // size: the sketch-based estimate against the 1st-99th percentile of the called phylum in the reference
        // (0.5th-99.5th of all genomes when no phylum is called or the phylum is small)
        if let Some((est, (lo, hi, _))) = size {
            if est < *lo {
                f.push("short_genome");
            }
            if est > *hi {
                f.push("long_genome");
            }
        }
        if st.n50 < 10_000 {
            f.push("fragmented");
        }
        // reads in a FASTA file are scored as an assembly (#226): many short records whose total is several times the
        // estimated genome size is a read set, which the cutoffs for assemblies do not describe (use --kind reads)
        if let Some((est, _)) = size {
            if st.n_records >= 1000 && st.n50 < 5_000 && (st.total_len as f64) > 3.0 * est * 1e6 {
                f.push("read_like_fasta");
            }
        }
        if st.total_len > 0 && st.non_acgt as f64 / st.total_len as f64 > 0.05 {
            f.push("high_N");
        }
    }
    if n_hashes < 100 {
        f.push("few_hashes");
    }
    if let Some(t) = top {
        let ani = t["ani"].as_f64().unwrap_or(0.0);
        let cr = t["containment_ref"].as_f64().unwrap_or(0.0);
        if kind == "assembly" && ani >= 0.9999 && cr >= 0.999 {
            f.push("identical_to_reference");
        }
    }
    f
}

/// How many times each sketch hash of a read set was seen (1..=12, then 13+), the abundance cutoff, and the median
/// abundance of the hashes kept (an estimate of k-mer coverage). Only for sketches that carry abundances.
pub fn abundance_hist(sk: &SketchFile, min_abund: u32) -> Option<Value> {
    let ab = sk.abunds.as_ref()?;
    let mut counts = [0u64; 12];
    let mut over = 0u64;
    let mut kept: Vec<u32> = Vec::new();
    for &a in ab {
        match a {
            1..=12 => counts[a as usize - 1] += 1,
            _ => over += 1,
        }
        if a >= min_abund {
            kept.push(a);
        }
    }
    kept.sort_unstable();
    let median = kept.get(kept.len() / 2).copied().unwrap_or(0);
    Some(json!({"counts": counts, "over12": over, "min_abund": min_abund, "median_kept": median}))
}

pub fn tsv_cell(v: &Value) -> String {
    let s = match v {
        Value::Null => String::new(),
        Value::String(s) => s.clone(),
        other => other.to_string(),
    };
    s.replace(['\t', '\n', '\r'], " ")
}

pub fn results_tsv(results: &[Value]) -> (Vec<String>, Vec<Vec<String>>) {
    let mut header: Vec<String> = ["query_id", "path", "kind", "status", "best_rank"]
        .iter()
        .map(|s| s.to_string())
        .collect();
    for r in RANKS {
        header.push(format!("call_{r}"));
    }
    for r in RANKS {
        header.push(format!("taxid_{r}"));
    }
    header.push("tentative_genus".to_string());
    for r in RANKS {
        header.push(format!("conf_{r}"));
    }
    for c in [
        "top_hit",
        "top_hit_species",
        "top_hit_label",
        "top_hit_taxid",
        "ani",
        "containment_query",
        "containment_ref",
        "shared",
        "cluster",
        "n_hashes",
        "total_bases",
        "n50",
        "qc_flags",
        "message",
        "error_code",
        "withheld",
        "expected",
        "expected_match",
        "coverage_est",
        "explained_fraction",
        "second_taxon",
        "second_explained_fraction",
        "species_complex",
        "schema_version",
    ] {
        header.push(c.to_string());
    }
    let mut rows = Vec::new();
    for r in results {
        let g = &r["guess"];
        let top = &g["top"];
        let top_hit = &g["hits"][0];
        let mut row = vec![
            tsv_cell(&r["id"]),
            tsv_cell(&r["path"]),
            tsv_cell(&r["kind"]),
            tsv_cell(&r["status"]),
            tsv_cell(&r["best_rank"]),
        ];
        for k in RANKS {
            row.push(tsv_cell(&g["calls"][k]["taxon"]));
        }
        for k in RANKS {
            row.push(tsv_cell(&g["calls"][k]["taxid"]));
        }
        row.push(tsv_cell(&g["tentative_genus"]["taxon"]));
        for k in RANKS {
            row.push(if g.is_null() {
                String::new()
            } else {
                format!(
                    "{:.3}",
                    g["calls"][k]["consistency"].as_f64().unwrap_or(0.0)
                )
            });
        }
        let fmt = |v: &Value| v.as_f64().map(|x| format!("{x:.4}")).unwrap_or_default();
        let suspected = r["qc"]["mixture"]["suspected"].as_bool() == Some(true);
        row.extend([
            tsv_cell(&top["id"]),
            tsv_cell(&top_hit["lineage"][5]),
            tsv_cell(&top_hit["label"]),
            tsv_cell(&top_hit["taxid"]),
            fmt(&top["ani"]),
            fmt(&top["containment_query"]),
            fmt(&top["containment_ref"]),
            tsv_cell(&top["shared"]),
            tsv_cell(&top["cluster"]),
            tsv_cell(&r["qc"]["n_hashes"]),
            tsv_cell(&r["qc"]["total_bases"]),
            tsv_cell(&r["qc"]["n50"]),
            r["qc_flags"]
                .as_array()
                .map(|a| {
                    a.iter()
                        .filter_map(|x| x.as_str())
                        .collect::<Vec<_>>()
                        .join(",")
                })
                .unwrap_or_default(),
            tsv_cell(&r["message"]),
            tsv_cell(&r["error_code"]),
            withheld_text(&r["guess"]["withheld"]),
            tsv_cell(&r["expected"]),
            expected_match(r),
            // two decimals, whatever the JSON text was (a round trip through JavaScript turns 5.0 into 5)
            r["qc"]["coverage_est"]
                .as_f64()
                .map(|v| format!("{v:.2}"))
                .unwrap_or_default(),
            fmt(&r["qc"]["mixture"]["explained_fraction"]),
            // the second taxon is a column only when it passed the rule (the JSON keeps the best candidate, below it too)
            if suspected {
                tsv_cell(&r["qc"]["mixture"]["second"]["taxon"])
            } else {
                String::new()
            },
            if suspected {
                fmt(&r["qc"]["mixture"]["second"]["explained_fraction"])
            } else {
                String::new()
            },
            tsv_cell(&g["species_complex"]["complex"]),
            SCHEMA_VERSION.to_string(),
        ]);
        rows.push(row);
    }
    (header, rows)
}

/// `yes` when the expected label is the call at some rank (case-insensitive), `no` when it is not, blank when none was given.
pub fn expected_match(r: &Value) -> String {
    let Some(e) = r["expected"].as_str().filter(|e| !e.is_empty()) else {
        return String::new();
    };
    let hit = RANKS.iter().any(|k| {
        r["guess"]["calls"][k]["taxon"]
            .as_str()
            .is_some_and(|t| t.eq_ignore_ascii_case(e))
    }) || r["guess"]["species_complex"]["complex"]
        .as_str()
        .is_some_and(|c| c.eq_ignore_ascii_case(e));
    if hit { "yes" } else { "no" }.to_string()
}

pub fn hits_tsv(results: &[Value]) -> (Vec<String>, Vec<Vec<String>>) {
    let mut header: Vec<String> = ["query_id", "hit_rank", "hit_id", "taxid", "shared"]
        .iter()
        .map(|s| s.to_string())
        .collect();
    header.extend(RANKS.iter().map(|r| r.to_string()));
    header.extend(["cluster".to_string(), "schema_version".to_string()]);
    let mut rows = Vec::new();
    for r in results {
        if let Some(hits) = r["guess"]["hits"].as_array() {
            for (i, h) in hits.iter().enumerate() {
                let mut row = vec![
                    tsv_cell(&r["id"]),
                    (i + 1).to_string(),
                    tsv_cell(&h["id"]),
                    tsv_cell(&h["taxid"]),
                    tsv_cell(&h["shared"]),
                ];
                for k in 0..6 {
                    row.push(tsv_cell(&h["lineage"][k]));
                }
                row.push(tsv_cell(&h["cluster"]));
                row.push(SCHEMA_VERSION.to_string());
                rows.push(row);
            }
        }
    }
    (header, rows)
}

/// Why the first uncalled rank was withheld, as JSON (`null` when a species was called).
pub fn withheld_json(g: &crate::Guess, th: &Thresholds) -> serde_json::Value {
    match g.withheld(th) {
        Some(w) => serde_json::json!({"rank": RANKS[w.rank], "code": w.code, "detail": w.detail}),
        None => serde_json::Value::Null,
    }
}

/// `genus: ani_below_cutoff (ANI 0.8870 < 0.9000)`, or an empty string.
pub fn withheld_text(v: &serde_json::Value) -> String {
    match (v["rank"].as_str(), v["code"].as_str(), v["detail"].as_str()) {
        (Some(r), Some(c), Some(d)) => format!("{r}: {c} ({d})"),
        _ => String::new(),
    }
}

/// `no_match` / `low_confidence` / `ok` from the deepest rank called.
pub fn status_of(g: &crate::Guess) -> (Option<usize>, &'static str) {
    let best = g.calls.iter().rposition(|c| c.is_some());
    let status = match best {
        None => "no_match",
        Some(i) if i >= 4 => "ok",
        Some(_) => "low_confidence",
    };
    (best, status)
}

/// Check a sketch against the index (k, seed, scaled), drop hashes seen fewer than `min_abund` times, downsample to the index.
pub fn query_hashes_from(
    ix: &RefIndex,
    sk: SketchFile,
    min_abund: u32,
) -> Result<Vec<u64>, String> {
    if sk.ksize != ix.ksize || sk.seed != ix.seed {
        return Err(format!(
            "{}: k/seed ({}/{}) do not match the index ({}/{})",
            sk.name, sk.ksize, sk.seed, ix.ksize, ix.seed
        ));
    }
    if sk.scaled > ix.scaled {
        return Err(format!(
            "{}: query scaled {} is coarser than the index scaled {}",
            sk.name, sk.scaled, ix.scaled
        ));
    }
    let mut pairs: Vec<(u64, u32)> = match &sk.abunds {
        Some(a) => sk.hashes.iter().copied().zip(a.iter().copied()).collect(),
        None => sk.hashes.iter().map(|&h| (h, 1)).collect(),
    };
    let min_abund = if min_abund == MIN_ABUND_AUTO {
        sk.abunds
            .as_deref()
            .map_or(1, crate::coverage::auto_min_abund)
    } else {
        min_abund
    };
    pairs.retain(|&(_, a)| a >= min_abund);
    let h: Vec<u64> = pairs.into_iter().map(|(h, _)| h).collect();
    Ok(if sk.scaled < ix.scaled {
        downsample(&h, ix.scaled)
    } else {
        h
    })
}

/// Label of an assembly in the relationship heatmap: its species call, else its genus call, else its id.
pub fn relationship_label(r: &Value) -> String {
    let g = &r["guess"]["calls"];
    g["species"]["taxon"]
        .as_str()
        .or(g["genus"]["taxon"].as_str())
        .or(r["id"].as_str())
        .unwrap_or("")
        .to_string()
}

/// Pairwise ANI between assemblies (id, label, hashes): the `relationships.json` of a run, ordered by label so related
/// genomes sit next to each other.
pub fn relationships(k: u32, items: &[(String, String, Vec<u64>)]) -> Value {
    // order by taxon label so related genomes sit next to each other (species blocks along the diagonal)
    let mut items: Vec<&(String, String, Vec<u64>)> = items.iter().collect();
    items.sort_by(|a, b| a.1.cmp(&b.1).then(a.0.cmp(&b.0)));
    let n = items.len();
    let mut m = vec![vec![1.0f64; n]; n];
    for i in 0..n {
        for j in (i + 1)..n {
            let (a, b) = (&items[i].2, &items[j].2);
            let v = (crate::containment(a, b) * crate::containment(b, a))
                .sqrt()
                .powf(1.0 / k as f64);
            let v = (v * 10_000.0).round() / 10_000.0;
            m[i][j] = v;
            m[j][i] = v;
        }
    }
    json!({"ids": items.iter().map(|t| t.0.clone()).collect::<Vec<_>>(), "labels": items.iter().map(|t| t.1.clone()).collect::<Vec<_>>(), "ani": m})
}

/// How much of the reference a query may not see (validation of queries that are themselves in the reference).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ExcludeLevel {
    /// only the query's own reference genome
    SelfOnly,
    /// every reference genome of the query's species
    Species,
    /// every reference genome of the query's genus
    Genus,
}

impl std::str::FromStr for ExcludeLevel {
    type Err = String;
    fn from_str(s: &str) -> Result<Self, String> {
        match s {
            "self" => Ok(Self::SelfOnly),
            "species" => Ok(Self::Species),
            "genus" => Ok(Self::Genus),
            _ => Err(format!(
                "unknown exclusion level '{s}' (self, species or genus)"
            )),
        }
    }
}

/// Reference genomes to hide from one query: the ids in `ids`, plus (when `level` is given) the query's own genome
/// (`ref_id`), or every genome sharing its species or genus. The species/genus come from the reference genome `ref_id`
/// when it is in the index, otherwise from `expected` ("Genus species" or a genus). Returns a flag per genome.
pub fn exclusion_mask(
    ix: &RefIndex,
    ids: &std::collections::HashSet<String>,
    level: Option<ExcludeLevel>,
    ref_id: Option<&str>,
    expected: Option<&str>,
) -> Vec<bool> {
    let mut mask: Vec<bool> = ix.genomes.iter().map(|g| ids.contains(&g.id)).collect();
    let Some(level) = level else { return mask };
    let own = ref_id.and_then(|r| ix.genomes.iter().position(|g| g.id == r));
    if let Some(i) = own {
        mask[i] = true;
    }
    if level == ExcludeLevel::SelfOnly {
        return mask;
    }
    let rank = if level == ExcludeLevel::Species { 5 } else { 4 };
    let target: Option<String> = match own {
        Some(i) => Some(ix.genomes[i].lineage[rank].clone()).filter(|t| !t.is_empty()),
        None => expected.map(|e| {
            let e = e.trim();
            if rank == 4 {
                e.split_whitespace().next().unwrap_or(e).to_string()
            } else {
                e.to_string()
            }
        }),
    };
    if let Some(t) = target {
        for (i, g) in ix.genomes.iter().enumerate() {
            if g.lineage[rank] == t {
                mask[i] = true;
            }
        }
    }
    mask
}

#[cfg(test)]
mod routing_hint_tests {
    use super::*;

    fn rec(phylum: Option<&str>, genus: Option<&str>, flags: &[&str]) -> Value {
        json!({"qc_flags": flags, "guess": {"calls": {
            "phylum": {"taxon": phylum, "taxid": phylum.map(|_| 4890)},
            "class": {"taxon": null, "taxid": null},
            "order": {"taxon": null, "taxid": null},
            "family": {"taxon": null, "taxid": null},
            "genus": {"taxon": genus, "taxid": genus.map(|_| 5052)},
            "species": {"taxon": null, "taxid": null}}}})
    }

    #[test]
    fn usable_call_names_the_deepest_rank() {
        let h = routing_hint(&rec(
            Some("Ascomycota"),
            Some("Aspergillus"),
            &["short_genome"],
        ));
        assert_eq!(h["usable"], true);
        assert!(h["reason"].is_null());
        assert_eq!(h["phylum"], "Ascomycota");
        assert_eq!(h["phylum_taxid"], 4890);
        assert_eq!(h["deepest_rank"], "genus");
        assert_eq!(h["deepest_taxid"], 5052);
    }

    #[test]
    fn phylum_only_call() {
        let h = routing_hint(&rec(Some("Ascomycota"), None, &[]));
        assert_eq!(h["usable"], true);
        assert_eq!(h["deepest_rank"], "phylum");
        assert_eq!(h["deepest_taxid"], 4890);
    }

    #[test]
    fn blocked_calls_say_why_and_keep_the_call() {
        let h = routing_hint(&rec(None, None, &[]));
        assert_eq!(
            (h["usable"].clone(), h["reason"].clone()),
            (json!(false), json!("no_phylum_call"))
        );
        assert!(
            h["phylum"].is_null() && h["deepest_rank"].is_null() && h["deepest_taxid"].is_null()
        );
        let h = routing_hint(&rec(Some("Chordata"), None, &["not_fungal"]));
        assert_eq!(
            (h["usable"].clone(), h["reason"].clone()),
            (json!(false), json!("not_fungal"))
        );
        assert_eq!(h["phylum"], "Chordata");
        let h = routing_hint(&rec(Some("Ascomycota"), None, &["weak_phylum"]));
        assert_eq!(
            (h["usable"].clone(), h["reason"].clone()),
            (json!(false), json!("weak_phylum"))
        );
        assert_eq!(h["phylum"], "Ascomycota");
    }

    #[test]
    fn error_records_have_a_hint() {
        let h = routing_hint_error();
        assert_eq!(
            (h["usable"].clone(), h["reason"].clone()),
            (json!(false), json!("error"))
        );
    }
}

#[cfg(test)]
mod read_like_fasta_tests {
    use super::*;

    fn stats(n_records: u64, total_len: u64, n50: u64) -> SeqStats {
        SeqStats {
            n_records,
            total_len,
            non_acgt: 0,
            n50,
        }
    }

    #[test]
    fn many_short_records_several_times_the_genome_are_flagged() {
        let range = (1.0, 100.0, String::new());
        // 26,667 reads of 150 bp (4 Mb) against an estimated 1 Mb genome
        let f = qc_flags(
            "assembly",
            &stats(26_667, 4_000_000, 150),
            5_000,
            None,
            Some((1.0, &range)),
        );
        assert!(f.contains(&"read_like_fasta"), "{f:?}");
    }

    #[test]
    fn a_genome_is_not_flagged() {
        let range = (1.0, 100.0, String::new());
        let f = qc_flags(
            "assembly",
            &stats(40, 40_000_000, 900_000),
            5_000,
            None,
            Some((40.0, &range)),
        );
        assert!(!f.contains(&"read_like_fasta"), "{f:?}");
    }

    #[test]
    fn a_draft_with_few_records_is_not_read_like() {
        let range = (1.0, 100.0, String::new());
        let f = qc_flags(
            "assembly",
            &stats(300, 4_000_000, 4_000),
            5_000,
            None,
            Some((1.0, &range)),
        );
        assert!(!f.contains(&"read_like_fasta"), "{f:?}");
    }
}

#[cfg(test)]
mod complex_mixture_tests {
    use super::*;
    use crate::index::{GenomeMeta, IndexBuilder};

    fn m(id: &str, species: &str) -> GenomeMeta {
        let mut l: [String; 6] = Default::default();
        l[0] = "Ascomycota".into();
        l[4] = "Fusarium".into();
        l[5] = species.into();
        GenomeMeta {
            id: id.into(),
            taxid: 1,
            lineage: l,
            ..Default::default()
        }
    }

    #[test]
    fn a_second_complex_in_the_same_genus_is_flagged() {
        let mut b = IndexBuilder::new(21, 1, 42);
        b.add(m("o1", "Fusarium oxysporum"), (0..1000).collect());
        b.add(m("o2", "Fusarium nirenbergiae"), (0..990).collect());
        b.add(m("s1", "Fusarium solani"), (5000..6000).collect());
        b.add(m("u1", "Fusarium sp. Z"), (8000..9000).collect());
        let ix = b.build(4);
        let th = crate::Thresholds {
            min_shared: [1; 6],
            species_complexes: Some(std::sync::Arc::new(crate::complexes::parse(
                "species,complex,complex_code,parent_code,collapse\n\
                 Fusarium oxysporum,Fusarium oxysporum species complex (FOSC),FOSC,,1\n\
                 Fusarium nirenbergiae,Fusarium oxysporum species complex (FOSC),FOSC,,1\n\
                 Fusarium solani,Neocosmospora (formerly Fusarium solani species complex),FSSC,,0\n",
            ))),
            ..Default::default()
        };
        let scan = |q: Vec<u64>| {
            let g = crate::guess(&ix, &q, &|_| false, &th);
            assert!(g
                .species_complex
                .as_ref()
                .is_some_and(|c| c.resolved && c.code == "FOSC"));
            complex_mixture_scan(&ix, &g, &q, &th, &|_| false).expect("scan")
        };
        // clean FOSC genome: everything explained by FOSC
        let c = scan((0..1000).collect());
        assert!(!c.suspected && c.second.is_none() && (c.explained_fraction - 1.0).abs() < 1e-9);
        // 100 FSSC hashes on top (about 9% of the input): flagged, second complex named
        let c = scan((0..1000).chain(5000..5100).collect());
        assert!(c.suspected, "{:?}", c.to_json());
        let s = c.second.as_ref().unwrap();
        assert_eq!(
            (s.code.as_str(), s.species.as_str(), s.hashes),
            ("FSSC", "Fusarium solani", 100)
        );
        assert!((s.concentration - 1.0).abs() < 1e-9);
        // 5 FSSC hashes: below COMPLEX_MIXTURE_MIN_HASHES, reported but not flagged
        let c = scan((0..1000).chain(5000..5005).collect());
        assert!(!c.suspected && c.second.is_some());
        // 100 FSSC hashes, but most of what FOSC does not explain is unknown (400 hashes in no reference genome): the
        // second complex is 100 / 500 = 0.2 of the rest, below COMPLEX_MIXTURE_MIN_FRACTION_OF_REST (0.5)
        let c = scan((0..1000).chain(5000..5100).chain(30000..30400).collect());
        assert!(
            !c.suspected && c.second.as_ref().unwrap().fraction_of_rest < 0.3,
            "{:?}",
            c.to_json()
        );
        // hashes of a genome with a provisional name belong to no complex
        let c = scan((0..1000).chain(8000..8100).collect());
        assert!(!c.suspected && c.second.is_none());
        // no complex call, no scan
        let q: Vec<u64> = (5000..6000).collect();
        let g = crate::guess(
            &ix,
            &q,
            &|_| false,
            &crate::Thresholds {
                min_shared: [1; 6],
                ..Default::default()
            },
        );
        assert!(complex_mixture_scan(&ix, &g, &q, &th, &|_| false).is_none());
    }
}

#[cfg(test)]
mod mixture_rest_rule_tests {
    use super::*;
    use crate::index::{GenomeMeta, IndexBuilder};

    fn m(id: &str, phylum: &str, genus: &str) -> GenomeMeta {
        let mut l: [String; 6] = Default::default();
        l[0] = phylum.into();
        l[4] = genus.into();
        l[5] = format!("{genus} sp1");
        GenomeMeta {
            id: id.into(),
            taxid: 1,
            lineage: l,
            ..Default::default()
        }
    }

    /// The genus detector needs the second genus to hold `MIXTURE_MIN_FRACTION_OF_REST` of the hashes the genus of the
    /// best hit does not explain (#300: the rule was documented and measured, but not applied).
    #[test]
    fn a_second_genus_needs_its_share_of_the_rest() {
        let mut b = IndexBuilder::new(21, 1, 42);
        b.add(m("a1", "Ascomycota", "Aspergillus"), (0..1000).collect());
        b.add(m("m1", "Mucoromycota", "Mucor"), (5000..6000).collect());
        let ix = b.build(4);
        let th = crate::Thresholds {
            min_shared: [1; 6],
            ..Default::default()
        };
        let scan = |q: Vec<u64>| {
            let g = crate::guess(&ix, &q, &|_| false, &th);
            let x = mixture_scan(&ix, &g, &q, &|_| false).expect("scan");
            assert_eq!(x.primary, "Aspergillus");
            x
        };
        // 100 Mucor hashes and 300 hashes in no reference genome: the second genus passes fraction (100 / 1400 = 0.071),
        // hashes (100) and concentration (1.0) but is 100 / 400 = 0.25 of the rest: reported, not flagged
        let x = scan((0..1000).chain(5000..5100).chain(30000..30300).collect());
        let s = x.second.as_ref().expect("second genus is reported");
        assert_eq!((s.taxon.as_str(), s.hashes), ("Mucor", 100));
        assert!(s.fraction >= MIXTURE_MIN_FRACTION && s.hashes >= MIXTURE_MIN_HASHES);
        assert!(s.concentration >= MIXTURE_MIN_CONCENTRATION);
        assert!((s.fraction_of_rest - 0.25).abs() < 1e-9);
        assert!(!x.suspected, "{:?}", x.to_json());
        // a novel genome that shares a little with one genus: 30 of 1,030 unexplained hashes, far below the rule
        let x = scan((0..1000).chain(5000..5030).chain(30000..31000).collect());
        assert!(!x.suspected && x.second.is_some(), "{:?}", x.to_json());
        // at the limit: 90 Mucor hashes of 300 unexplained = 0.3 exactly, flagged (the rule is >=)
        let x = scan((0..1000).chain(5000..5090).chain(30000..30210).collect());
        let s = x.second.as_ref().unwrap();
        assert_eq!(s.fraction_of_rest, MIXTURE_MIN_FRACTION_OF_REST);
        assert!(x.suspected, "{:?}", x.to_json());
        // nothing else unexplained: the second genus is all of the rest, flagged
        let x = scan((0..1000).chain(5000..5100).collect());
        assert!(
            x.suspected && (x.second.as_ref().unwrap().fraction_of_rest - 1.0).abs() < 1e-9,
            "{:?}",
            x.to_json()
        );
    }
}
