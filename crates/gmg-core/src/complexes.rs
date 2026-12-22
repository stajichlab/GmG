//! Species complexes: named groups of species (e.g. the *Fusarium oxysporum* species complex, FOSC) that gmg reports
//! next to the species, and for some (`collapse`) instead of it.
//!
//! The table is NOT shipped: it is derived from the FusariumID database (https://www.fusarium.org/page/ID), whose terms
//! apply to the copy you make. Build it with `scripts/fetch_species_complexes.sh` and pass the file to `gmg run` or
//! `gmg guess` with `--species-complexes`. Without a table no complex is reported, so a Fusarium species name from a
//! genome sketch is not collapsed (the run records that it had no table). Why FOSC collapses: FusariumID species inside
//! FOSC are 99.6-99.99% genome ANI apart and 38% of FOSC genomes have a genome of another FOSC species above the species
//! ANI cutoff (`bench/F1_fusariumid/README.md`), so a species name from a sketch would be a coin toss between close names.

use std::collections::HashMap;
use std::path::Path;

/// A complex is reported only when the top hit is at least this close (ANI). FOSC genomes sit >= 0.99 from their nearest
/// FOSC reference; other complexes of the genus are ~0.90-0.95 away, so 0.98 keeps an unknown relative from inheriting a
/// complex it may not belong to.
pub const COMPLEX_MIN_ANI: f64 = 0.98;

#[derive(Clone, Debug, PartialEq)]
pub struct ComplexEntry {
    pub complex: String,
    pub collapse: bool,
}

/// species name -> its complex
pub type ComplexTable = HashMap<String, ComplexEntry>;

/// Parse `species<TAB>complex<TAB>collapse` lines (header and `#` comments skipped).
pub fn parse(text: &str) -> ComplexTable {
    text.lines()
        .filter(|l| !l.starts_with('#') && !l.starts_with("species\t") && !l.trim().is_empty())
        .filter_map(|l| {
            let mut f = l.split('\t');
            let sp = f.next()?.trim();
            let cx = f.next()?.trim();
            let col = f.next().map(|c| c.trim() == "1").unwrap_or(false);
            (!sp.is_empty() && !cx.is_empty()).then(|| {
                (
                    sp.to_string(),
                    ComplexEntry {
                        complex: cx.to_string(),
                        collapse: col,
                    },
                )
            })
        })
        .collect()
}

/// Read a table written by `scripts/make_species_complexes.py`.
pub fn load(path: &Path) -> std::io::Result<ComplexTable> {
    Ok(parse(&std::fs::read_to_string(path)?))
}

/// The complex of a species name, if the table lists it.
pub fn lookup<'a>(table: &'a ComplexTable, species: &str) -> Option<&'a ComplexEntry> {
    table.get(species)
}

#[cfg(test)]
mod tests {
    use super::*;

    const FIXTURE: &str = "# c\nspecies\tcomplex\tcollapse\n\
        Fusarium oxysporum\tFusarium oxysporum species complex (FOSC)\t1\n\
        Fusarium graminearum\tFusarium graminearum species complex (FGSC)\t0\n";

    #[test]
    fn fixture_table_has_collapse_flags() {
        let t = parse(FIXTURE);
        let e = lookup(&t, "Fusarium oxysporum").expect("listed");
        assert!(e.collapse);
        assert!(e.complex.contains("FOSC"));
        assert!(!lookup(&t, "Fusarium graminearum").unwrap().collapse);
        assert!(lookup(&t, "Aspergillus fumigatus").is_none());
    }

    #[test]
    fn parse_skips_comments_and_header() {
        let t = parse("# c\nspecies\tcomplex\tcollapse\nA b\tX complex\t1\nC d\tY\t0\nbad\n");
        assert_eq!(t.len(), 2);
        assert!(t["A b"].collapse && !t["C d"].collapse);
    }

    #[test]
    fn load_reads_a_file_and_missing_file_is_an_error() {
        let dir = std::env::temp_dir().join(format!("gmg_cx_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let f = dir.join("sc.tsv");
        std::fs::write(&f, FIXTURE).unwrap();
        assert_eq!(load(&f).unwrap().len(), 2);
        assert!(load(&dir.join("missing.tsv")).is_err());
        let _ = std::fs::remove_dir_all(&dir);
    }
}
