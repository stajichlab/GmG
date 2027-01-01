//! Turn raw search hits into per-rank taxon calls with confidence features.

use crate::complexes::ComplexTable;
use crate::index::{is_placeholder_species, Hit, RefIndex, RANKS};
use std::sync::Arc;

/// Per-rank acceptance thresholds. The defaults are placeholders; calibrate them with the
/// leave-one-out benchmark (`gmg bench`) and load the result with `Thresholds::from_json_like`.
#[derive(Clone, Debug)]
pub struct Thresholds {
    pub min_shared: [u32; 6],
    pub min_ani: [f64; 6],
    pub min_consistency: [f64; 6],
    /// Hits within `margin` x the top shared count vote on the call (at most `top_n` of them).
    pub margin: f64,
    pub top_n: usize,
    /// A genus whose evidence is below `min_ani[4]` but at least this ANI (and passes the other gates) is reported as
    /// `tentative_genus`, never as a call: in that band a named genus is right only ~80% of the time even when the genus is in the
    /// reference, and wrong whenever it is not. Set above 1.0 to switch the field off.
    pub tentative_genus_min_ani: f64,
    /// Reference-size cap in base pairs (n_hashes x scaled): a top hit to a reference larger than this, with ANI below
    /// `CAP_EXEMPT_ANI` and not a non-fungal decoy, withholds every rank (`reference_too_large`, genus and species included;
    /// a tentative genus is withheld too). Default `DEFAULT_MAX_REF_BP`; infinity (`null` in a threshold file) switches it off.
    /// Above 1e8 bp the best hit is almost always a chance match (docs/recalibration.md, issue #227).
    pub max_ref_bp: f64,
    /// Species complexes (FusariumID-derived, not shipped: see `complexes`). `None` = no table loaded, no complex is reported.
    pub species_complexes: Option<Arc<ComplexTable>>,
}

/// Default reference-size cap: 1e8 bp, about 10,000 hashes at scaled 10000 or 5,000 at scaled 20000 (the cap is in bp so it
/// transfers across scalings). Chosen on the BFD leave-genus-out runs; see docs/recalibration.md.
pub const DEFAULT_MAX_REF_BP: f64 = 1e8;

/// Hits at or above this ANI are never capped, and the classifier's `not_fungal` rule uses the same value (classify.rs).
pub const CAP_EXEMPT_ANI: f64 = 0.90;

impl Default for Thresholds {
    /// The `balanced` set (the CLI's `known` default; `data/thresholds/bfd_s10000.balanced.json` is the same set without `tentative_genus_min_ani`): calibrated on BFD (23,669 genomes, scaled=10000) to ~95% precision per rank for the common case that
    /// the reference holds close relatives (species/genus from leave-one-out, family and above from leave-species-out), with the genus
    /// cutoff raised from ANI 0.7765 to 0.90 so that a genus absent from the reference is named for 18% of queries instead of 58%
    /// (`reports/validation/novelty_curve.md`, issue #57); the 0.7765-0.90 band is kept as `tentative_genus`.
    /// Genus carries a safety margin (issue #58): the stricter of the current cutoff and a fit at precision 0.97 instead of 0.95
    /// on the same held-out protocol (genus vote consistency 0.5 -> 0.9; the genus ANI
    /// stays at 0.90, already above the 0.97 fit of 0.8033). A family margin (ANI 0.8837) was tried and reverted: it cost 6-27 points of family calls for ~1 point of precision. The other ranks are unchanged (`reports/validation/margin_validation.md`).
    /// `data/thresholds/bfd_s10000.known.json`; the earlier permissive genus cutoff is `bfd_s10000.permissive.json`;
    /// for genomes that may belong to a genus absent from the reference use `bfd_s10000.novel.json`.
    fn default() -> Self {
        Self {
            min_shared: [5, 5, 5, 5, 5, 5],
            min_ani: [0.7109, 0.7109, 0.7109, 0.7715, 0.90, 0.9938],
            min_consistency: [0.5, 0.5, 0.6, 0.9, 0.9, 0.9],
            margin: 0.9,
            top_n: 10,
            tentative_genus_min_ani: 0.7765,
            max_ref_bp: DEFAULT_MAX_REF_BP,
            species_complexes: None,
        }
    }
}

#[derive(Clone, Debug)]
pub struct RankVote {
    pub rank: &'static str,
    /// taxon with the most vote weight (None if no voting hit has this rank)
    pub taxon: Option<String>,
    /// fraction of the (known-rank) vote weight that agrees with `taxon`
    pub consistency: f64,
}

#[derive(Clone, Debug)]
pub struct TopHit {
    pub genome: u32,
    pub shared: u32,
    pub containment_query: f64,
    pub containment_ref: f64,
    /// containment ANI estimate from the query's containment in the hit, containment_query^(1/k).
    /// (Not max(cq, cr): a small reference fully contained in a large query would then score ~1.)
    pub ani: f64,
    /// the reference is larger than `Thresholds::max_ref_bp` and the hit is below `CAP_EXEMPT_ANI` (withholds the call)
    pub ref_too_large: bool,
}

/// A genus the evidence points to but does not support as a call (see `Thresholds::tentative_genus_min_ani`).
#[derive(Clone, Debug)]
pub struct Tentative {
    pub taxon: String,
    pub ani: f64,
    pub consistency: f64,
}

/// The species complex the species vote belongs to (`crate::complexes`), reported when the genus is called and the top hit
/// is within `complexes::COMPLEX_MIN_ANI`.
#[derive(Clone, Debug, PartialEq)]
pub struct ComplexCall {
    pub complex: String,
    /// the complex's code (`FOSC`, `FGSC`, ...)
    pub code: String,
    /// the species the near-best hits vote for (kept even when it is not called)
    pub nearest_species: String,
    /// true when the complex replaces the species call (its species are not separable from a genome sketch); never true
    /// when `resolved` is false
    pub collapsed: bool,
    /// best in-complex hit ANI minus best hit ANI of another complex (`complexes::COMPLEX_MIN_MARGIN`); None when no hit of
    /// another complex lies within `COMPLEX_MARGIN_WINDOW` of the best in-complex hit. Hits whose species is not in the
    /// table, or has a provisional name, do not count as another complex: their complex is unknown.
    pub margin: Option<f64>,
    /// the species of that best hit of another complex
    pub other_species: Option<String>,
    /// false when `margin` is below `COMPLEX_MIN_MARGIN`: the query sits between two complexes and none is reported
    pub resolved: bool,
}

/// How far below the best in-complex hit (ANI) the search for a hit of another complex goes.
pub const COMPLEX_MARGIN_WINDOW: f64 = 0.1;

/// Species of one complex are close to call from a genome sketch even where the complex does not collapse: *Fusarium
/// solani* and *F. falciforme* (FSSC), *Rhizopus delemar* and *R. arrhizus* (RAC). The species named is `flagged` when the
/// best hit of another species of the same complex is within this ANI of the top hit (issue #290; flag
/// `species_close_in_complex`, the call is not changed). 0.01 was measured in
/// `bench/F290_species_close/` (1,003 reference genomes hidden in turn, 2026-12-31) and kept by the owner: it marks 53 of
/// 60 right RAC calls (the two species are nearly inseparable), 2 of the 3 wrong ones, and no FSSC species call.
pub const SPECIES_CLOSE_MARGIN: f64 = 0.01;

/// The nearest other species of the complex of the species vote (`qc.species_close`, issue #290).
#[derive(Clone, Debug, PartialEq)]
pub struct SpeciesClose {
    /// the species the near-best hits vote for
    pub species: String,
    /// code of its complex
    pub code: String,
    /// the best hit of another species of that complex: species, genome (index into `RefIndex::genomes`) and ANI. None
    /// when no such hit lies within `COMPLEX_MARGIN_WINDOW` of the top hit. Hits with a provisional species name, or a
    /// species that is not in the table, are not counted: their complex is unknown.
    pub other: Option<SpeciesCloseHit>,
    /// `gap <= SPECIES_CLOSE_MARGIN`
    pub close: bool,
    /// the species is called (`Guess::calls[5]`); false when the complex replaces it (FOSC) or a threshold withheld it
    pub species_called: bool,
}

#[derive(Clone, Debug, PartialEq)]
pub struct SpeciesCloseHit {
    pub species: String,
    pub genome: u32,
    pub ani: f64,
    /// ANI of the top hit minus `ani` (0 when the top hit itself is of the other species)
    pub gap: f64,
}

impl SpeciesClose {
    /// The flag `species_close_in_complex`: a species is called and another species of its complex is as close.
    pub fn flagged(&self) -> bool {
        self.close && self.species_called
    }
}

#[derive(Clone, Debug)]
pub struct Guess {
    pub query_hashes: usize,
    pub top: Option<TopHit>,
    /// raw per-rank vote (before thresholds)
    pub votes: Vec<RankVote>,
    /// thresholded, hierarchical calls: Some(taxon) only if this and every higher rank passed
    pub calls: Vec<Option<String>>,
    pub hits: Vec<(u32, u32)>,
    /// set only when the genus was NOT called because its ANI is below `min_ani[4]`, but the vote, the higher ranks and
    /// `tentative_genus_min_ani` all hold
    pub tentative_genus: Option<Tentative>,
    pub species_complex: Option<ComplexCall>,
    /// the nearest other species of the complex of the species vote; set when a table is loaded, the genus or the
    /// species is called and the species vote is in a complex
    pub species_close: Option<SpeciesClose>,
    /// a provisional species name (`sp.`, `cf.`, `aff.`, `nr.`, `spp.`) of a near-best hit, set only when that name is why the
    /// species vote is empty (#241); `withheld` then says so (code `placeholder_species`, #280)
    pub placeholder_species: Option<String>,
}

/// Why a rank was not called: the first rank whose vote exists but failed its threshold (or no hit at all).
#[derive(Clone, Debug, PartialEq)]
pub struct Withheld {
    /// index into `RANKS`
    pub rank: usize,
    /// `no_hits`, `too_few_shared_hashes`, `ani_below_cutoff`, `low_agreement` or `species_complex`
    pub code: &'static str,
    /// plain text with the numbers, e.g. `ANI 0.8870 < 0.9000`
    pub detail: String,
}

impl Guess {
    /// The reason the first uncalled rank was withheld; None when a species was called (or no rank has a taxon to call).
    pub fn withheld(&self, th: &Thresholds) -> Option<Withheld> {
        let Some(top) = &self.top else {
            return Some(Withheld {
                rank: 0,
                code: "no_hits",
                detail: "no reference genome shares a sketch hash with the input".into(),
            });
        };
        for (r, v) in self.votes.iter().enumerate() {
            if self.calls[r].is_some() {
                continue;
            }
            if v.taxon.is_none() {
                if let (5, Some(name)) = (r, &self.placeholder_species) {
                    return Some(Withheld {
                        rank: 5,
                        code: "placeholder_species",
                        detail: format!(
                            "the species of a near-best hit is provisional ('{name}'): it does not vote as a species (#241)"
                        ),
                    });
                }
                continue;
            }
            if r == 5 {
                if let Some(c) = self
                    .species_complex
                    .as_ref()
                    .filter(|c| c.collapsed && c.resolved)
                {
                    return Some(Withheld {
                        rank: 5,
                        code: "species_complex",
                        detail: format!(
                            "{}: its species are not separable from a genome sketch (nearest: {})",
                            c.complex, c.nearest_species
                        ),
                    });
                }
            }
            return Some(if top.ref_too_large {
                Withheld {
                    rank: r,
                    code: "reference_too_large",
                    detail: format!(
                        "the best hit is a reference larger than the cap of {:.0} bp at ANI {:.4} < {CAP_EXEMPT_ANI}",
                        th.max_ref_bp, top.ani
                    ),
                }
            } else if top.shared < th.min_shared[r] {
                Withheld {
                    rank: r,
                    code: "too_few_shared_hashes",
                    detail: format!("{} shared hashes < {}", top.shared, th.min_shared[r]),
                }
            } else if top.ani < th.min_ani[r] {
                Withheld {
                    rank: r,
                    code: "ani_below_cutoff",
                    detail: format!("ANI {:.4} < {:.4}", top.ani, th.min_ani[r]),
                }
            } else {
                Withheld {
                    rank: r,
                    code: "low_agreement",
                    detail: format!(
                        "the near-best hits agree on {:.2} < {:.2}",
                        v.consistency, th.min_consistency[r]
                    ),
                }
            });
        }
        None
    }
}

pub fn guess(
    index: &RefIndex,
    query: &[u64],
    skip: &dyn Fn(u32) -> bool,
    th: &Thresholds,
) -> Guess {
    let hits = index.search(query, skip);
    guess_from_hits(index, query.len(), &hits, th)
}

/// The complex call for species `sp` (entry `e`): the margin between the best hit in the complex and the best hit of
/// another complex, and whether it is resolved.
fn complex_call(
    index: &RefIndex,
    qlen: usize,
    hits: &[Hit],
    table: &crate::complexes::ComplexTable,
    e: &crate::complexes::ComplexEntry,
    sp: &str,
) -> ComplexCall {
    let ani_of = |h: &Hit| (h.shared as f64 / qlen.max(1) as f64).powf(1.0 / index.ksize as f64);
    let code_of = |h: &Hit| {
        let name = &index.genomes[h.genome as usize].lineage[5];
        if name.is_empty() || is_placeholder_species(name) {
            return None;
        }
        crate::complexes::lookup(table, name).map(|c| (c.code.as_str(), name))
    };
    // hits are sorted by shared hashes, so by ANI
    let mut best_in = None;
    let mut other = None;
    for h in hits {
        let a = ani_of(h);
        if best_in.is_some_and(|b: f64| a < b - COMPLEX_MARGIN_WINDOW) {
            break;
        }
        match code_of(h) {
            Some((c, _)) if c == e.code => best_in = best_in.or(Some(a)),
            Some((_, name)) if other.is_none() => other = Some((a, name.clone())),
            _ => {}
        }
        if best_in.is_some() && other.is_some() {
            break;
        }
    }
    let margin = match (best_in, &other) {
        (Some(i), Some((o, _))) if *o >= i - COMPLEX_MARGIN_WINDOW => Some(i - o),
        // a hit of another complex above every in-complex hit
        (None, Some(_)) => Some(f64::NEG_INFINITY),
        _ => None,
    };
    let resolved = margin.is_none_or(|m| m >= crate::complexes::COMPLEX_MIN_MARGIN);
    ComplexCall {
        complex: e.complex.clone(),
        code: e.code.clone(),
        nearest_species: sp.to_string(),
        collapsed: e.collapse && resolved,
        margin: margin.filter(|m| m.is_finite()),
        other_species: other.filter(|_| margin.is_some()).map(|(_, n)| n),
        resolved,
    }
}

/// The best hit of another species of the complex of `sp` (entry `e`), and whether it is within `SPECIES_CLOSE_MARGIN`
/// of the top hit. The same walk as `complex_call`, within one complex across species instead of across complexes.
fn species_close(
    index: &RefIndex,
    qlen: usize,
    hits: &[Hit],
    table: &crate::complexes::ComplexTable,
    e: &crate::complexes::ComplexEntry,
    sp: &str,
    species_called: bool,
) -> SpeciesClose {
    let ani_of = |h: &Hit| (h.shared as f64 / qlen.max(1) as f64).powf(1.0 / index.ksize as f64);
    let top_ani = hits.first().map_or(0.0, ani_of);
    // hits are sorted by shared hashes, so by ANI: the first hit of another species of the complex is its best
    let other = hits
        .iter()
        .map(|h| (h, ani_of(h)))
        .take_while(|&(_, a)| a >= top_ani - COMPLEX_MARGIN_WINDOW)
        .find_map(|(h, a)| {
            let name = &index.genomes[h.genome as usize].lineage[5];
            if name.is_empty() || name == sp || is_placeholder_species(name) {
                return None;
            }
            let c = crate::complexes::lookup(table, name)?;
            (c.code == e.code).then(|| SpeciesCloseHit {
                species: name.clone(),
                genome: h.genome,
                ani: a,
                gap: (top_ani - a).max(0.0),
            })
        });
    SpeciesClose {
        species: sp.to_string(),
        code: e.code.clone(),
        close: other
            .as_ref()
            .is_some_and(|o| o.gap <= SPECIES_CLOSE_MARGIN),
        other,
        species_called,
    }
}

pub fn guess_from_hits(index: &RefIndex, qlen: usize, hits: &[Hit], th: &Thresholds) -> Guess {
    let empty_votes = || {
        RANKS
            .iter()
            .map(|r| RankVote {
                rank: r,
                taxon: None,
                consistency: 0.0,
            })
            .collect::<Vec<_>>()
    };
    let Some(top) = hits.first() else {
        return Guess {
            query_hashes: qlen,
            top: None,
            votes: empty_votes(),
            calls: vec![None; 6],
            hits: vec![],
            tentative_genus: None,
            species_complex: None,
            species_close: None,
            placeholder_species: None,
        };
    };
    let g = &index.genomes[top.genome as usize];
    let cq = top.shared as f64 / qlen.max(1) as f64;
    let cr = top.shared as f64 / g.n_hashes.max(1) as f64;
    let ani = cq.powf(1.0 / index.ksize as f64);
    let ref_bp = g.n_hashes as f64 * index.scaled as f64;
    let ref_too_large = th.max_ref_bp.is_finite()
        && ani < CAP_EXEMPT_ANI
        && ref_bp > th.max_ref_bp
        && !index.non_fungal.iter().any(|p| *p == g.lineage[0]);
    let topinfo = TopHit {
        genome: top.genome,
        shared: top.shared,
        containment_query: cq,
        containment_ref: cr,
        ani,
        ref_too_large,
    };

    let cutoff = (top.shared as f64 * th.margin).ceil() as u32;
    let voters: Vec<&Hit> = hits
        .iter()
        .take(th.top_n)
        .filter(|h| h.shared >= cutoff)
        .collect();
    let mut votes = Vec::with_capacity(6);
    let mut calls = vec![None; 6];
    let mut open = true;
    let mut tentative = false;
    for r in 0..6 {
        // weight per interned taxon id (0 = unknown, ignored)
        let mut w: Vec<(u32, f64)> = Vec::new();
        let mut total = 0.0;
        for h in &voters {
            let id = index.lineage_ids[h.genome as usize][r];
            if id == 0 {
                continue;
            }
            let wt = h.shared as f64;
            total += wt;
            match w.iter_mut().find(|e| e.0 == id) {
                Some(e) => e.1 += wt,
                None => w.push((id, wt)),
            }
        }
        let best = w
            .iter()
            .cloned()
            .max_by(|a, b| a.1.partial_cmp(&b.1).unwrap().then(b.0.cmp(&a.0)));
        let (taxon, cons) = match best {
            Some((id, wt)) => (Some(index.taxa[r][id as usize].clone()), wt / total),
            None => (None, 0.0),
        };
        // A rank with no taxon on any voting hit (blank in the metadata) is skipped, not failed,
        // so it does not block calls at deeper ranks. Only a failed threshold closes the gate.
        if taxon.is_some() {
            let pass = !ref_too_large
                && top.shared >= th.min_shared[r]
                && ani >= th.min_ani[r]
                && cons >= th.min_consistency[r];
            if r == 4 {
                tentative = open
                    && !pass
                    && !ref_too_large
                    && top.shared >= th.min_shared[4]
                    && cons >= th.min_consistency[4]
                    && ani >= th.tentative_genus_min_ani;
            }
            if open && pass {
                calls[r] = taxon.clone();
            } else {
                open = false;
            }
        }
        votes.push(RankVote {
            rank: RANKS[r],
            taxon,
            consistency: cons,
        });
    }
    let tentative_genus = if tentative {
        votes[4].taxon.clone().map(|taxon| Tentative {
            taxon,
            ani,
            consistency: votes[4].consistency,
        })
    } else {
        None
    };
    // species complex: annotate when the genus is called, the top hit is close and no hit of another complex is nearly as
    // close; a collapsing complex replaces the species call
    let species_complex = votes[5]
        .taxon
        .as_ref()
        .filter(|_| calls[4].is_some() && ani >= crate::complexes::COMPLEX_MIN_ANI)
        .and_then(|sp| {
            let table = th.species_complexes.as_deref()?;
            let e = crate::complexes::lookup(table, sp)?;
            Some(complex_call(index, qlen, hits, table, e, sp))
        });
    if species_complex.as_ref().is_some_and(|c| c.collapsed) {
        calls[5] = None;
    }
    // another species of the same complex as close as the top hit (#290): flag only. Computed after the collapse, so a
    // collapsed complex reports the numbers with `species_called` false.
    let species_close = votes[5]
        .taxon
        .as_ref()
        .filter(|_| calls[4].is_some() || calls[5].is_some())
        .and_then(|sp| {
            let table = th.species_complexes.as_deref()?;
            let e = crate::complexes::lookup(table, sp)?;
            Some(species_close(
                index,
                qlen,
                hits,
                table,
                e,
                sp,
                calls[5].is_some(),
            ))
        });
    // the species vote is empty because a near-best hit has a provisional species name (#241, #280)
    let placeholder_species = if votes[5].taxon.is_none() {
        voters.iter().find_map(|h| {
            let name = &index.genomes[h.genome as usize].lineage[5];
            (!name.is_empty() && is_placeholder_species(name)).then(|| name.clone())
        })
    } else {
        None
    };
    Guess {
        query_hashes: qlen,
        top: Some(topinfo),
        votes,
        calls,
        tentative_genus,
        species_complex,
        species_close,
        placeholder_species,
        hits: hits
            .iter()
            .take(th.top_n)
            .map(|h| (h.genome, h.shared))
            .collect(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::index::{GenomeMeta, IndexBuilder};

    fn m(id: &str, genus: &str, species: &str) -> GenomeMeta {
        let mut l: [String; 6] = Default::default();
        l[0] = "Ascomycota".into();
        l[4] = genus.into();
        l[5] = species.into();
        GenomeMeta {
            id: id.into(),
            taxid: 1,
            lineage: l,
            n_hashes: 0,
            cluster: String::new(),
            ..Default::default()
        }
    }

    #[test]
    fn species_complex_collapses_fosc_and_annotates_others() {
        let mut b = IndexBuilder::new(21, 1, 42);
        b.add(
            m("o1", "Fusarium", "Fusarium oxysporum"),
            (0..1000).collect(),
        );
        b.add(
            m("g1", "Fusarium", "Fusarium graminearum"),
            (5000..6000).collect(),
        );
        b.add(
            m("a1", "Aspergillus", "Aspergillus fumigatus"),
            (9000..10000).collect(),
        );
        let ix = b.build(4);
        let table = crate::complexes::parse(
            "species\tcomplex\tcollapse\n\
             Fusarium oxysporum\tFusarium oxysporum species complex (FOSC)\t1\n\
             Fusarium graminearum\tFusarium graminearum species complex (FSAMSC)\t0\n",
        );
        let th = Thresholds {
            min_shared: [1; 6],
            species_complexes: Some(std::sync::Arc::new(table)),
            ..Default::default()
        };
        // identical to the FOSC genome: species withheld, complex reported, nearest species kept
        let g = guess(&ix, &(0..1000).collect::<Vec<_>>(), &|_| false, &th);
        assert_eq!(g.calls[4].as_deref(), Some("Fusarium"));
        assert_eq!(g.calls[5], None);
        let c = g.species_complex.as_ref().expect("complex");
        assert!(c.collapsed && c.complex.contains("FOSC"));
        assert_eq!(c.nearest_species, "Fusarium oxysporum");
        assert_eq!(g.withheld(&th).map(|w| w.code), Some("species_complex"));
        // FSAMSC: species still called, complex as annotation
        let g = guess(&ix, &(5000..6000).collect::<Vec<_>>(), &|_| false, &th);
        assert_eq!(g.calls[5].as_deref(), Some("Fusarium graminearum"));
        let c = g.species_complex.as_ref().expect("complex");
        assert!(!c.collapsed && c.complex.contains("FSAMSC"));
        assert_eq!(g.withheld(&th), None);
        // not in the table
        let g = guess(&ix, &(9000..10000).collect::<Vec<_>>(), &|_| false, &th);
        assert!(g.species_complex.is_none());
        // too far from the FOSC genome (containment 0.4 -> ANI ~0.957 < 0.97): no complex claimed
        let q: Vec<u64> = (0..400).chain(20000..20600).collect();
        let g = guess(&ix, &q, &|_| false, &th);
        assert!(g.species_complex.is_none());
    }

    #[test]
    fn species_complex_needs_a_margin_over_other_complexes() {
        let table = std::sync::Arc::new(crate::complexes::parse(
            "species,complex,complex_code,parent_code,collapse\n\
             Fusarium oxysporum,Fusarium oxysporum species complex (FOSC),FOSC,,1\n\
             Fusarium commune,Fusarium nisikadoi species complex (FNSC),FNSC,,0\n",
        ));
        let th = Thresholds {
            min_shared: [1; 6],
            species_complexes: Some(table),
            ..Default::default()
        };
        let q: Vec<u64> = (0..1000).collect();
        let run = |other: (&str, std::ops::Range<u64>)| {
            let mut b = IndexBuilder::new(21, 1, 42);
            b.add(
                m("o1", "Fusarium", "Fusarium oxysporum"),
                (0..1000).collect(),
            );
            b.add(m("x1", "Fusarium", other.0), other.1.collect());
            guess(&b.build(4), &q, &|_| false, &th)
        };
        // another complex 0.017 below the FOSC hit (containment 0.7 -> ANI 0.983): resolved, collapsed
        let g = run(("Fusarium commune", 0..700));
        let c = g.species_complex.as_ref().expect("complex");
        assert!(c.resolved && c.collapsed && c.code == "FOSC");
        assert!((c.margin.unwrap() - (1.0 - 0.7f64.powf(1.0 / 21.0))).abs() < 1e-9);
        assert_eq!(c.other_species.as_deref(), Some("Fusarium commune"));
        // another complex almost as close (ANI 0.9998): not resolved, not collapsed, no species_complex withholding
        let g = run(("Fusarium commune", 0..995));
        let c = g.species_complex.as_ref().expect("complex");
        assert!(!c.resolved && !c.collapsed);
        assert!(c.margin.unwrap() < crate::complexes::COMPLEX_MIN_MARGIN);
        assert_ne!(g.withheld(&th).map(|w| w.code), Some("species_complex"));
        // a provisional name or a species missing from the table is not another complex
        for name in ["Fusarium sp. Z", "Fusarium unlisted"] {
            let g = run((name, 0..999));
            let c = g.species_complex.as_ref().expect("complex");
            assert!(
                c.resolved && c.margin.is_none() && c.other_species.is_none(),
                "{name}"
            );
        }
        // another complex below the window (ANI 0.5^(1/21) = 0.967 > 1.0 - 0.1, so inside it; 0.05 -> 0.867, outside)
        let g = run(("Fusarium commune", 0..50));
        assert!(g.species_complex.as_ref().unwrap().margin.is_none());
    }

    #[test]
    fn another_species_of_the_complex_as_close_as_the_top_hit_is_flagged() {
        // issue #290: F. solani / F. falciforme (FSSC) and R. delemar / R. arrhizus (RAC) are close; the call stays
        let table = std::sync::Arc::new(crate::complexes::parse(
            "species,complex,complex_code,parent_code,collapse\n\
             Fusarium solani,Neocosmospora (formerly Fusarium solani species complex),FSSC,,0\n\
             Fusarium falciforme,Neocosmospora (formerly Fusarium solani species complex),FSSC,,0\n\
             Fusarium oxysporum,Fusarium oxysporum species complex (FOSC),FOSC,,1\n\
             Fusarium nirenbergiae,Fusarium oxysporum species complex (FOSC),FOSC,,1\n",
        ));
        let th = Thresholds {
            min_shared: [1; 6],
            species_complexes: Some(table),
            ..Default::default()
        };
        let q: Vec<u64> = (0..1000).collect();
        let run = |top: &str, other: (&str, &str, std::ops::Range<u64>), th: &Thresholds| {
            let mut b = IndexBuilder::new(21, 1, 42);
            let genus = top.split(' ').next().unwrap();
            b.add(m("t1", genus, top), (0..1000).collect());
            b.add(m("x1", other.0, other.1), other.2.collect());
            guess(&b.build(4), &q, &|_| false, th)
        };
        let ani = |shared: f64| (shared / 1000.0).powf(1.0 / 21.0);
        // F. falciforme 0.0055 below the F. solani hit (containment 0.89 -> ANI 0.9945): flagged, the species call stays.
        // (At 0.9 of the top hit's shared hashes or more it would also vote, `Thresholds::margin`.)
        let g = run(
            "Fusarium solani",
            ("Fusarium", "Fusarium falciforme", 0..890),
            &th,
        );
        assert_eq!(g.calls[5].as_deref(), Some("Fusarium solani"));
        let c = g.species_close.as_ref().expect("species_close");
        assert!(c.close && c.species_called && c.flagged());
        assert_eq!(
            (c.species.as_str(), c.code.as_str()),
            ("Fusarium solani", "FSSC")
        );
        let o = c.other.as_ref().unwrap();
        assert_eq!((o.species.as_str(), o.genome), ("Fusarium falciforme", 1));
        assert!((o.ani - ani(890.0)).abs() < 1e-9 && (o.gap - (1.0 - ani(890.0))).abs() < 1e-9);
        assert!(o.gap <= SPECIES_CLOSE_MARGIN);
        // F. falciforme 0.017 below (containment 0.7 -> ANI 0.983): reported, not flagged
        let g = run(
            "Fusarium solani",
            ("Fusarium", "Fusarium falciforme", 0..700),
            &th,
        );
        let c = g.species_close.as_ref().expect("species_close");
        assert!(!c.close && !c.flagged() && c.other.as_ref().unwrap().gap > SPECIES_CLOSE_MARGIN);
        assert_eq!(g.calls[5].as_deref(), Some("Fusarium solani"));
        // below the window (containment 0.05 -> ANI 0.867): no other species
        let g = run(
            "Fusarium solani",
            ("Fusarium", "Fusarium falciforme", 0..50),
            &th,
        );
        let c = g.species_close.as_ref().expect("species_close");
        assert!(c.other.is_none() && !c.flagged());
        // a close genome of another complex, of a provisional name, of a species missing from the table, or of the
        // same species is not another species of the complex
        for name in [
            "Fusarium oxysporum",
            "Fusarium sp. Z",
            "Fusarium unlisted",
            "Fusarium solani",
        ] {
            let g = run("Fusarium solani", ("Fusarium", name, 0..890), &th);
            let c = g.species_close.as_ref().expect("species_close");
            assert!(c.other.is_none() && !c.flagged(), "{name}");
        }
        // a species that is in no complex is never flagged, however close its neighbour
        let g = run(
            "Aspergillus fumigatus",
            ("Aspergillus", "Aspergillus fischeri", 0..890),
            &th,
        );
        assert_eq!(g.calls[5].as_deref(), Some("Aspergillus fumigatus"));
        assert!(g.species_close.is_none());
        // a collapsing complex: the species is not called, so no flag; the numbers are still reported
        let g = run(
            "Fusarium oxysporum",
            ("Fusarium", "Fusarium nirenbergiae", 0..890),
            &th,
        );
        assert!(g.calls[5].is_none());
        let c = g.species_close.as_ref().expect("species_close");
        assert!(c.close && !c.species_called && !c.flagged());
        // a hit that also votes (containment 0.95) and is outvoted: the species is called and flagged, gap 0.0024
        let lenient = Thresholds {
            min_consistency: [0.5; 6],
            ..th.clone()
        };
        let g = run(
            "Fusarium solani",
            ("Fusarium", "Fusarium falciforme", 0..950),
            &lenient,
        );
        assert_eq!(g.calls[5].as_deref(), Some("Fusarium solani"));
        assert!(g.species_close.as_ref().is_some_and(|c| c.flagged()));
        // without a table nothing is reported
        let plain = Thresholds {
            min_shared: [1; 6],
            ..Default::default()
        };
        let g = run(
            "Fusarium solani",
            ("Fusarium", "Fusarium falciforme", 0..890),
            &plain,
        );
        assert!(g.species_close.is_none());
    }

    #[test]
    fn placeholder_species_do_not_vote_and_real_species_still_do() {
        // issue #241: a near-identical "Aspergillus sp. X" genome used to split the species vote (consistency ~0.5)
        let mut b = IndexBuilder::new(21, 1, 42);
        b.add(
            m("a1", "Aspergillus", "Aspergillus fumigatus"),
            (0..1000).collect(),
        );
        b.add(
            m("p1", "Aspergillus", "Aspergillus sp. X"),
            (0..990).collect(),
        );
        b.add(
            m("p2", "Aspergillus", "Aspergillus cf. niger"),
            (5000..6000).collect(),
        );
        let ix = b.build(4);
        let th = Thresholds {
            min_shared: [1; 6],
            ..Default::default()
        };
        let g = guess(&ix, &(0..1000).collect::<Vec<_>>(), &|_| false, &th);
        assert_eq!(g.hits.len(), 2); // both genomes are voters
        assert_eq!(g.calls[5].as_deref(), Some("Aspergillus fumigatus"));
        assert_eq!(g.votes[5].consistency, 1.0);
        // only a placeholder genome matches: genus called, no species voted or called, the hit keeps its name
        let g = guess(&ix, &(5000..6000).collect::<Vec<_>>(), &|_| false, &th);
        assert_eq!(g.calls[4].as_deref(), Some("Aspergillus"));
        assert_eq!(g.votes[5].taxon, None);
        assert_eq!(g.calls[5], None);
        let top = g.top.as_ref().unwrap().genome as usize;
        assert_eq!(ix.genomes[top].lineage[5], "Aspergillus cf. niger");
    }

    #[test]
    fn hierarchical_calls() {
        let mut b = IndexBuilder::new(21, 1, 42);
        b.add(
            m("a1", "Aspergillus", "Aspergillus fumigatus"),
            (0..100).collect(),
        );
        b.add(
            m("a2", "Aspergillus", "Aspergillus flavus"),
            (50..150).collect(),
        );
        b.add(
            m("f1", "Fusarium", "Fusarium oxysporum"),
            (1000..1100).collect(),
        );
        let ix = b.build(4);
        let th = Thresholds {
            min_shared: [1; 6],
            ..Default::default()
        };
        // identical to a1
        let g = guess(&ix, &(0..100).collect::<Vec<_>>(), &|_| false, &th);
        assert_eq!(g.calls[5].as_deref(), Some("Aspergillus fumigatus"));
        assert_eq!(g.calls[0].as_deref(), Some("Ascomycota"));
        // leave a1 out: best remaining is a2 (shares 50..100) -> genus ok, species is a2's
        let g = guess(&ix, &(0..100).collect::<Vec<_>>(), &|i| i == 0, &th);
        assert_eq!(g.calls[4].as_deref(), Some("Aspergillus"));
        // nothing shared -> no calls
        let g = guess(&ix, &[5000, 5001], &|_| false, &th);
        assert!(g.calls.iter().all(|c| c.is_none()));
    }

    #[test]
    fn a_provisional_species_name_is_named_as_the_reason_its_species_is_withheld() {
        let mut b = IndexBuilder::new(21, 1, 42);
        b.add(m("p1", "Fusarium", "Fusarium sp. X1"), (0..1000).collect());
        let ix = b.build(4);
        let th = Thresholds {
            min_shared: [1; 6],
            ..Default::default()
        };
        let g = guess(&ix, &(0..1000).collect::<Vec<_>>(), &|_| false, &th);
        assert_eq!(g.calls[4].as_deref(), Some("Fusarium"));
        assert_eq!(g.calls[5], None);
        let w = g.withheld(&th).expect("withheld");
        assert_eq!((w.rank, w.code), (5, "placeholder_species"), "{w:?}");
        assert!(w.detail.contains("Fusarium sp. X1"));
        // a named species that is not provisional keeps its own code
        let mut b = IndexBuilder::new(21, 1, 42);
        b.add(
            m("o1", "Fusarium", "Fusarium oxysporum"),
            (0..1000).collect(),
        );
        let ix = b.build(4);
        let g = guess(&ix, &(0..1000).collect::<Vec<_>>(), &|_| false, &th);
        assert_eq!(g.placeholder_species, None);
        assert_eq!(g.calls[5].as_deref(), Some("Fusarium oxysporum"));
    }

    #[test]
    fn withheld_names_the_first_failed_rank_and_why() {
        let mut b = IndexBuilder::new(21, 1, 42);
        b.add(
            m("a1", "Aspergillus", "Aspergillus fumigatus"),
            (0..100).collect(),
        );
        let ix = b.build(1);
        let th = Thresholds {
            min_shared: [1; 6],
            ..Default::default()
        };
        // identical: everything called, nothing withheld
        let g = guess(&ix, &(0..100).collect::<Vec<_>>(), &|_| false, &th);
        assert_eq!(g.withheld(&th), None);
        // 60% of the hashes: containment 0.6 -> ANI 0.976, below the species cutoff
        let g = guess(
            &ix,
            &(0..60).chain(500..540).collect::<Vec<_>>(),
            &|_| false,
            &th,
        );
        let w = g.withheld(&th).unwrap();
        assert_eq!((w.rank, w.code), (5, "ani_below_cutoff"), "{w:?}");
        // nothing shared
        let g = guess(&ix, &[7000, 7001], &|_| false, &th);
        assert_eq!(g.withheld(&th).unwrap().code, "no_hits");
    }

    #[test]
    fn tentative_genus_in_the_band_between_the_cutoffs() {
        let mut b = IndexBuilder::new(21, 1, 42);
        b.add(
            m("a1", "Aspergillus", "Aspergillus fumigatus"),
            (0..1000).collect(),
        );
        let ix = b.build(2);
        let th = Thresholds::default();
        // 33 of 1000 query hashes found in the reference: containment 0.033, ANI = 0.033^(1/21) ~ 0.85
        let q: Vec<u64> = (0..33).chain(5000..5967).collect();
        let g = guess(&ix, &q, &|_| false, &th);
        let ani = g.top.as_ref().unwrap().ani;
        assert!(ani > 0.8 && ani < 0.9, "ani {ani}");
        assert!(
            g.calls[4].is_none(),
            "genus must not be called below the 0.90 cutoff"
        );
        assert_eq!(g.calls[0].as_deref(), Some("Ascomycota"));
        let t = g.tentative_genus.expect("tentative genus");
        assert_eq!(t.taxon, "Aspergillus");
        assert!((t.ani - ani).abs() < 1e-12);
        // identical query: genus is a real call, so no tentative field
        let g = guess(&ix, &(0..1000).collect::<Vec<_>>(), &|_| false, &th);
        assert_eq!(g.calls[4].as_deref(), Some("Aspergillus"));
        assert!(g.tentative_genus.is_none());
        let off = Thresholds {
            tentative_genus_min_ani: 2.0,
            ..Thresholds::default()
        };
        let q: Vec<u64> = (0..33).chain(5000..5967).collect();
        assert!(guess(&ix, &q, &|_| false, &off).tentative_genus.is_none());
        // a failed higher rank closes the gate: no tentative genus either
        let strict = Thresholds {
            min_ani: [0.99, 0.99, 0.99, 0.99, 0.90, 0.9938],
            ..Thresholds::default()
        };
        assert!(guess(&ix, &q, &|_| false, &strict)
            .tentative_genus
            .is_none());
    }

    #[cfg(feature = "json")]
    #[test]
    fn default_thresholds_match_the_known_file() {
        let k = Thresholds::from_json_str(include_str!(
            "../../../data/thresholds/bfd_s10000.known.json"
        ))
        .unwrap();
        let d = Thresholds::default();
        assert_eq!(k.min_ani, d.min_ani);
        assert_eq!(k.min_consistency, d.min_consistency);
    }

    #[test]
    fn default_thresholds_carry_the_genus_margin_only() {
        let d = Thresholds::default();
        // margin at genus only (the family margin was reverted); phylum..order and species keep their pre-margin cutoffs
        assert_eq!(d.min_ani[..3], [0.7109; 3]);
        assert_eq!(d.min_consistency[..3], [0.5, 0.5, 0.6]);
        assert_eq!((d.min_ani[5], d.min_consistency[5]), (0.9938, 0.9));
        assert_eq!((d.min_ani[3], d.min_consistency[3]), (0.7715, 0.9));
        assert_eq!((d.min_ani[4], d.min_consistency[4]), (0.90, 0.9));
    }

    #[test]
    fn genus_needs_the_margin_consistency() {
        // two Aspergillus genomes and one Fusarium genome with the same sketch: the genus vote is 2/3 Aspergillus
        let mut b = IndexBuilder::new(21, 1, 42);
        b.add(
            m("a1", "Aspergillus", "Aspergillus fumigatus"),
            (0..1000).collect(),
        );
        b.add(
            m("a2", "Aspergillus", "Aspergillus flavus"),
            (0..1000).collect(),
        );
        b.add(
            m("f1", "Fusarium", "Fusarium oxysporum"),
            (0..1000).collect(),
        );
        let ix = b.build(3);
        let q: Vec<u64> = (0..1000).collect();
        let th = Thresholds::default();
        let g = guess(&ix, &q, &|_| false, &th);
        assert!((g.top.as_ref().unwrap().ani - 1.0).abs() < 1e-9);
        assert!(
            g.calls[4].is_none(),
            "consistency 0.67 < 0.9: no genus call"
        );
        // the pre-margin genus consistency (0.5) would have called it
        let old = Thresholds {
            min_consistency: [0.5, 0.5, 0.6, 0.9, 0.5, 0.9],
            ..Thresholds::default()
        };
        assert_eq!(
            guess(&ix, &q, &|_| false, &old).calls[4].as_deref(),
            Some("Aspergillus")
        );
    }

    #[test]
    fn min_shared_stops_deeper_ranks() {
        let mut b = IndexBuilder::new(21, 1, 42);
        b.add(
            m("a1", "Aspergillus", "Aspergillus fumigatus"),
            (0..100).collect(),
        );
        let ix = b.build(1);
        let th = Thresholds {
            min_shared: [1, 1, 1, 1, 1, 500],
            ..Default::default()
        };
        let g = guess(&ix, &(0..100).collect::<Vec<_>>(), &|_| false, &th);
        assert_eq!(g.calls[4].as_deref(), Some("Aspergillus"));
        assert!(g.calls[5].is_none());
    }
}

/// The reference-size cap (#227): a top hit to a large reference below ANI 0.90 withholds every rank, a non-fungal decoy and a
/// hit at ANI 0.90 or above are never capped, and the default (infinity) changes nothing.
#[cfg(test)]
mod ref_cap_tests {
    use super::*;
    use crate::index::{GenomeMeta, IndexBuilder};

    fn genome(id: &str, phylum: &str) -> GenomeMeta {
        let mut l: [String; 6] = Default::default();
        l[0] = phylum.into();
        l[4] = format!("g_{id}");
        l[5] = format!("s_{id}");
        GenomeMeta {
            id: id.into(),
            taxid: 1,
            lineage: l,
            ..Default::default()
        }
    }

    /// A 6,000-hash reference "B" (phylum `phylum`) and a query of `shared` of its hashes plus unrelated hashes, 10,000 in all.
    fn case(phylum: &str, shared: u64) -> (RefIndex, Vec<u64>) {
        let mut b = IndexBuilder::new(21, 1, 42);
        b.add(genome("B", phylum), (0..6000).collect());
        let ix = b.build(4);
        let mut q: Vec<u64> = (0..shared).collect();
        q.extend(100_000..(100_000 + 10_000 - shared));
        (ix, q)
    }

    fn capped(max_ref_bp: f64) -> Thresholds {
        Thresholds {
            min_shared: [1; 6],
            max_ref_bp,
            ..Default::default()
        }
    }

    #[test]
    fn a_large_fungal_reference_below_ani_090_is_withheld_at_every_rank() {
        // 92 shared of 10,000 -> containment 0.0092 -> ANI ~0.80, below 0.90
        let (ix, q) = case("Basidiomycota", 92);
        let off = guess(&ix, &q, &|_| false, &capped(f64::INFINITY));
        assert!(
            off.calls[0].is_some(),
            "without the cap the phylum is called"
        );
        let on = guess(&ix, &q, &|_| false, &capped(5_000.0));
        assert!(on.top.as_ref().is_some_and(|t| t.ref_too_large));
        assert!(on.calls.iter().all(|c| c.is_none()));
        let w = on.withheld(&capped(5_000.0)).expect("withheld");
        assert_eq!((w.rank, w.code), (0, "reference_too_large"));
    }

    #[test]
    fn a_reference_under_the_cap_is_not_affected() {
        let (ix, q) = case("Basidiomycota", 92);
        let g = guess(&ix, &q, &|_| false, &capped(10_000.0));
        assert!(g.calls[0].is_some());
    }

    #[test]
    fn a_hit_at_ani_090_or_above_is_never_capped() {
        // 1,200 shared of 10,000 -> containment 0.12 -> ANI ~0.906
        let (ix, q) = case("Basidiomycota", 1_200);
        let g = guess(&ix, &q, &|_| false, &capped(5_000.0));
        assert!(!g.top.as_ref().unwrap().ref_too_large);
        assert!(g.calls[0].is_some());
    }

    #[test]
    fn a_non_fungal_decoy_is_never_capped() {
        let (mut ix, q) = case("Chordata", 92);
        ix.non_fungal = vec!["Chordata".into()];
        let g = guess(&ix, &q, &|_| false, &capped(5_000.0));
        assert!(
            !g.top.as_ref().unwrap().ref_too_large,
            "decoys keep the classifier's re-call path"
        );
        assert!(g.calls[0].is_some());
    }
}
