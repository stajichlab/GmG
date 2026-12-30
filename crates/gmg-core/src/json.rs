//! JSON rendering of a guess (feature `json`); shared by the CLI and the wasm wrapper so both print the same thing.

use crate::{Guess, RefIndex, Thresholds, RANKS};
use serde_json::{json, Map, Value};

pub fn guess_json(index: &RefIndex, g: &Guess, query: &str, top: usize) -> Value {
    let hits: Vec<Value> = g
        .hits
        .iter()
        .take(top)
        .map(|&(gi, sh)| {
            let m = &index.genomes[gi as usize];
            json!({"id": m.id, "taxid": m.taxid, "shared": sh, "lineage": m.lineage, "cluster": m.cluster, "label": m.label})
        })
        .collect();
    let calls: Map<String, Value> = RANKS
        .iter()
        .enumerate()
        .zip(&g.calls)
        .zip(&g.votes)
        .map(|(((ri, r), c), v)| {
            // NCBI taxid of the called taxon (null when the reference carries none)
            let taxid = c.as_ref().and_then(|_| {
                let name = v.taxon.as_ref()?;
                let id = index.taxa[ri].iter().position(|t| t == name)?;
                Some(index.taxon_taxids[ri][id]).filter(|t| *t != 0)
            });
            (
                r.to_string(),
                json!({"taxon": c, "taxid": taxid, "vote": v.taxon, "consistency": v.consistency}),
            )
        })
        .collect();
    let top_json = g.top.as_ref().map(|t| {
        json!({"id": index.genomes[t.genome as usize].id, "cluster": index.genomes[t.genome as usize].cluster,
               "label": index.genomes[t.genome as usize].label,
               "shared": t.shared, "ani": t.ani, "containment_query": t.containment_query,
               "containment_ref": t.containment_ref})
    });
    let tentative = g
        .tentative_genus
        .as_ref()
        .map(|t| json!({"taxon": t.taxon, "ani": t.ani, "consistency": t.consistency}));
    let complex = g.species_complex.as_ref().map(|c| {
        json!({"complex": c.complex, "code": c.code, "nearest_species": c.nearest_species, "collapsed": c.collapsed,
               "resolved": c.resolved, "margin": c.margin, "other_species": c.other_species})
    });
    json!({"query": query, "query_hashes": g.query_hashes, "top": top_json, "calls": calls, "tentative_genus": tentative,
           "species_complex": complex, "hits": hits})
}

/// Keys a threshold file may carry; any other key is an error unless it starts with `_` (a comment, e.g. `_note`).
const THRESHOLD_KEYS: [&str; 7] = [
    "min_shared",
    "min_ani",
    "min_consistency",
    "margin",
    "top_n",
    "tentative_genus_min_ani",
    "max_ref_bp",
];

/// Names of the built-in threshold sets, accepted by `Thresholds::builtin` (and so by the CLI, Python and WASM).
pub const BUILTIN_THRESHOLD_NAMES: [&str; 4] = ["known", "permissive", "novel", "markers"];

impl Thresholds {
    /// A built-in threshold set by name: `known` (the default, the balanced set), `permissive` (the earlier, lower genus
    /// cutoff), `novel` (stricter, for queries that may belong to a genus absent from the reference) or `markers` (marker
    /// sequences against a FusariumID marker index). `None` for any other name. The JSON files are compiled in.
    pub fn builtin(name: &str) -> Option<Thresholds> {
        let text = match name {
            "known" => return Some(Thresholds::default()),
            "permissive" => include_str!("../../../data/thresholds/bfd_s10000.permissive.json"),
            "novel" => include_str!("../../../data/thresholds/bfd_s10000.novel.json"),
            "markers" => include_str!("../../../data/thresholds/fusariumid_markers.json"),
            _ => return None,
        };
        // The shipped files are checked by the test below, so this cannot fail at run time.
        Some(Thresholds::from_json_str(text).expect("built-in threshold file parses"))
    }

    /// Parse thresholds from a JSON object with optional keys `min_shared[6]`, `min_ani[6]`, `min_consistency[6]`,
    /// `margin`, `top_n`, `tentative_genus_min_ani` (as written by `scripts/release_checks/analyze_bench.py`); missing keys keep the
    /// defaults. Keys starting with `_` are comments and are ignored. An unknown key, an array that is not 6 long, or a
    /// value of the wrong type is an error that names the key, so a typo never falls back to the defaults silently.
    /// Values are not range-checked: shipped files set `min_ani` above 1 on purpose to switch a rank off.
    pub fn from_json_str(text: &str) -> Result<Thresholds, String> {
        let v: Value = serde_json::from_str(text).map_err(|e| e.to_string())?;
        let obj = v.as_object().ok_or("thresholds: expected a JSON object")?;
        for k in obj.keys() {
            if !k.starts_with('_') && !THRESHOLD_KEYS.contains(&k.as_str()) {
                return Err(format!(
                    "thresholds: unknown key \"{k}\" (expected one of {}; keys starting with _ are comments)",
                    THRESHOLD_KEYS.join(", ")
                ));
            }
        }
        let mut th = Thresholds::default();
        let arr = |k: &str| -> Result<Option<&Vec<Value>>, String> {
            match obj.get(k) {
                None => Ok(None),
                Some(a) => {
                    let a = a.as_array().ok_or_else(|| {
                        format!("thresholds: \"{k}\" must be an array of 6 numbers")
                    })?;
                    if a.len() != 6 {
                        return Err(format!(
                            "thresholds: \"{k}\" has {} values; it needs 6 (one per rank)",
                            a.len()
                        ));
                    }
                    Ok(Some(a))
                }
            }
        };
        let bad = |k: &str, what: &str| format!("thresholds: \"{k}\" must hold {what}");
        if let Some(a) = arr("min_shared")? {
            for (i, x) in a.iter().enumerate() {
                th.min_shared[i] = x
                    .as_u64()
                    .and_then(|n| u32::try_from(n).ok())
                    .ok_or_else(|| bad("min_shared", "non-negative integers"))?;
            }
        }
        if let Some(a) = arr("min_ani")? {
            for (i, x) in a.iter().enumerate() {
                th.min_ani[i] = x.as_f64().ok_or_else(|| bad("min_ani", "numbers"))?;
            }
        }
        if let Some(a) = arr("min_consistency")? {
            for (i, x) in a.iter().enumerate() {
                th.min_consistency[i] = x
                    .as_f64()
                    .ok_or_else(|| bad("min_consistency", "numbers"))?;
            }
        }
        if let Some(m) = obj.get("margin") {
            th.margin = m.as_f64().ok_or_else(|| bad("margin", "a number"))?;
        }
        if let Some(n) = obj.get("top_n") {
            th.top_n = n
                .as_u64()
                .ok_or_else(|| bad("top_n", "a non-negative integer"))?
                as usize;
        }
        if let Some(t) = obj.get("tentative_genus_min_ani") {
            th.tentative_genus_min_ani = t
                .as_f64()
                .ok_or_else(|| bad("tentative_genus_min_ani", "a number"))?;
        }
        if let Some(t) = obj.get("max_ref_bp") {
            // `null` switches the reference-size cap off (infinity); a number is the cap in base pairs
            th.max_ref_bp = if t.is_null() {
                f64::INFINITY
            } else {
                t.as_f64().ok_or_else(|| {
                    bad(
                        "max_ref_bp",
                        "a number (base pairs), or null to switch the cap off",
                    )
                })?
            };
        }
        Ok(th)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_shipped_threshold_file_loads() {
        for (name, text) in [
            (
                "balanced",
                include_str!("../../../data/thresholds/bfd_s10000.balanced.json"),
            ),
            (
                "known",
                include_str!("../../../data/thresholds/bfd_s10000.known.json"),
            ),
            (
                "novel",
                include_str!("../../../data/thresholds/bfd_s10000.novel.json"),
            ),
            (
                "permissive",
                include_str!("../../../data/thresholds/bfd_s10000.permissive.json"),
            ),
            (
                "markers",
                include_str!("../../../data/thresholds/fusariumid_markers.json"),
            ),
        ] {
            Thresholds::from_json_str(text).unwrap_or_else(|e| panic!("{name}: {e}"));
        }
    }

    #[test]
    fn a_valid_file_sets_every_value() {
        let th = Thresholds::from_json_str(
            r#"{"min_shared": [1,2,3,4,5,6], "min_ani": [0.5,0.6,0.7,0.8,0.9,1.01],
                "min_consistency": [0.1,0.2,0.3,0.4,0.5,0.6], "margin": 0.02, "top_n": 7,
                "tentative_genus_min_ani": 2.0}"#,
        )
        .unwrap();
        assert_eq!(th.min_shared, [1, 2, 3, 4, 5, 6]);
        assert_eq!(th.min_ani[5], 1.01);
        assert_eq!(th.min_consistency[0], 0.1);
        assert_eq!(th.margin, 0.02);
        assert_eq!(th.top_n, 7);
        assert_eq!(th.tentative_genus_min_ani, 2.0);
        let capped = Thresholds::from_json_str(r#"{"max_ref_bp": 1e8}"#).unwrap();
        assert_eq!(capped.max_ref_bp, 1e8);
        assert!(Thresholds::from_json_str(r#"{"max_ref_bp": "big"}"#).is_err());
        assert_eq!(
            Thresholds::default().max_ref_bp,
            crate::call::DEFAULT_MAX_REF_BP
        );
        // a threshold file without the key keeps the default cap; null switches it off
        assert_eq!(
            Thresholds::from_json_str(r#"{"top_n": 3}"#)
                .unwrap()
                .max_ref_bp,
            1e8
        );
        assert!(Thresholds::from_json_str(r#"{"max_ref_bp": null}"#)
            .unwrap()
            .max_ref_bp
            .is_infinite());
    }

    #[test]
    fn unknown_key_is_rejected_and_named() {
        let e =
            Thresholds::from_json_str(r#"{"min_anis": [0.8,0.8,0.8,0.9,0.95,0.97]}"#).unwrap_err();
        assert!(e.contains("\"min_anis\""), "{e}");
    }

    #[test]
    fn five_value_array_is_rejected_and_named() {
        let e = Thresholds::from_json_str(r#"{"min_ani": [0.8,0.8,0.8,0.9,0.95]}"#).unwrap_err();
        assert!(e.contains("\"min_ani\"") && e.contains("5 values"), "{e}");
    }

    #[test]
    fn underscore_keys_are_comments() {
        let th =
            Thresholds::from_json_str(r#"{"_note": "free text", "_x": [1], "top_n": 3}"#).unwrap();
        assert_eq!(th.top_n, 3);
    }

    #[test]
    fn wrong_types_are_rejected_and_named() {
        for (text, key) in [
            (r#"{"min_ani": 0.9}"#, "min_ani"),
            (r#"{"margin": "0.1"}"#, "margin"),
            (r#"{"top_n": -1}"#, "top_n"),
            (r#"{"min_shared": [1,2,3,4,5,6.5]}"#, "min_shared"),
        ] {
            let e = Thresholds::from_json_str(text).unwrap_err();
            assert!(e.contains(key), "{text}: {e}");
        }
        assert!(Thresholds::from_json_str("[1,2]").is_err());
    }
}

#[cfg(test)]
mod builtin_threshold_tests {
    use super::*;

    #[test]
    fn every_builtin_name_resolves_and_unknown_is_none() {
        for name in BUILTIN_THRESHOLD_NAMES {
            assert!(Thresholds::builtin(name).is_some(), "{name} should resolve");
        }
        assert!(Thresholds::builtin("balanced").is_none());
        assert!(Thresholds::builtin("").is_none());
    }

    #[test]
    fn known_is_the_default_set() {
        let k = Thresholds::builtin("known").unwrap();
        let d = Thresholds::default();
        assert_eq!(format!("{k:?}"), format!("{d:?}"));
    }
}
