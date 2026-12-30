//! Species complexes: named groups of species (e.g. the *Fusarium oxysporum* species complex, FOSC) that gmg reports
//! next to the species, and for some (`collapse`) instead of it.
//!
//! The table lives in PopSeq (`catalog/labels/species_complexes.csv` in <https://github.com/stajichlab/PopSeq>; columns
//! and rules in PopSeq `specifications/009-curated-species-labels.md`, section "Species complexes"). FusariumID is its
//! authority for every complex except the *F. graminearum* species complex (FGSC), which comes from a published list
//! (Aoki et al. 2012). gmg does not embed it: `scripts/fetch_species_complexes.sh` downloads it, and `gmg run` /
//! `gmg guess` read it with `--species-complexes`. Without a table no complex is reported, so a Fusarium species name
//! from a genome sketch is not collapsed. Why FOSC collapses: FusariumID species inside FOSC are 99.6-99.99% genome ANI
//! apart and 38% of FOSC genomes have a genome of another FOSC species above the species ANI cutoff
//! (`bench/F1_fusariumid/README.md`), so a species name from a sketch would be a coin toss between close names.
//!
//! The older three-column TSV (`species complex collapse`) is still read.

use std::collections::HashMap;
use std::path::Path;

/// A complex is reported only when the top hit is at least this close (ANI). Measured on 2,111 fusarioid genomes
/// (all-pairs genome ANI, issue #294): the nearest genome of another complex is at most 0.957 from a FOSC genome
/// (*F. commune*, FNSC), and the weakest link between FOSC species is 0.981. 0.97 sits between the two.
pub const COMPLEX_MIN_ANI: f64 = 0.97;

/// ...and only when the best hit in the complex is at least this much closer (ANI) than the best hit outside it. A query
/// between two complexes (an undescribed lineage, or a hybrid) is then left without a complex: `ComplexCall::resolved`
/// is false. With the floor above, a FOSC query is at least 0.013 closer to FOSC than to FNSC; the margin guards the
/// case the floor cannot see, a close hit of another complex. Not yet calibrated by holding out species (issue #294).
pub const COMPLEX_MIN_MARGIN: f64 = 0.01;

#[derive(Clone, Debug, PartialEq)]
pub struct ComplexEntry {
    /// display name, e.g. `Fusarium oxysporum species complex (FOSC)`
    pub complex: String,
    /// short code that identifies the complex (`FOSC`, `FGSC`, `FSSC`, ...): two species are in the same complex when
    /// their codes are equal
    pub code: String,
    /// the enclosing complex (`FSAMSC` for the FGSC), else empty
    pub parent: String,
    pub collapse: bool,
}

/// species name -> its complex
pub type ComplexTable = HashMap<String, ComplexEntry>;

/// One line of a CSV file (RFC 4180 quoting), or of a TSV file (no quoting).
fn split_fields(line: &str, sep: char) -> Vec<String> {
    if sep == '\t' {
        return line.split('\t').map(|s| s.trim().to_string()).collect();
    }
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut quoted = false;
    let mut chars = line.chars().peekable();
    while let Some(c) = chars.next() {
        match (c, quoted) {
            ('"', true) if chars.peek() == Some(&'"') => {
                cur.push('"');
                chars.next();
            }
            ('"', _) => quoted = !quoted,
            (',', false) => out.push(std::mem::take(&mut cur).trim().to_string()),
            _ => cur.push(c),
        }
    }
    out.push(cur.trim().to_string());
    out
}

/// The code inside a complex name, `... (FOSC)` -> `FOSC`; the whole name when it has none.
fn code_of(complex: &str) -> String {
    complex
        .rsplit_once('(')
        .map(|(_, t)| t.trim_end_matches(')').trim())
        .filter(|c| !c.is_empty() && !c.contains(' ') && c.ends_with("SC"))
        .unwrap_or(complex)
        .to_string()
}

/// Parse the PopSeq CSV (`species,complex,complex_code,parent_code,collapse,...`) or the older TSV
/// (`species complex collapse`). The header names the columns; `#` lines and malformed rows are skipped.
pub fn parse(text: &str) -> ComplexTable {
    let mut lines = text
        .lines()
        .map(|l| l.trim_end_matches('\r'))
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty());
    let Some(first) = lines.next() else {
        return ComplexTable::new();
    };
    let sep = if first.contains('\t') { '\t' } else { ',' };
    let head = split_fields(first, sep);
    let has_header = head.first().is_some_and(|h| h == "species");
    let col = |name: &str, default: Option<usize>| {
        if has_header {
            head.iter().position(|h| h == name)
        } else {
            default
        }
    };
    let (i_sp, i_cx, i_col) = (
        col("species", Some(0)),
        col("complex", Some(1)),
        col("collapse", Some(2)),
    );
    let (i_code, i_parent) = (col("complex_code", None), col("parent_code", None));
    let rows: Box<dyn Iterator<Item = &str>> = if has_header {
        Box::new(lines)
    } else {
        Box::new(std::iter::once(first).chain(lines))
    };
    let mut table = ComplexTable::new();
    for l in rows {
        let f = split_fields(l, sep);
        let get = |i: Option<usize>| i.and_then(|i| f.get(i)).map(String::as_str).unwrap_or("");
        let (sp, cx) = (get(i_sp), get(i_cx));
        if sp.is_empty() || cx.is_empty() {
            continue;
        }
        let code = match get(i_code) {
            "" => code_of(cx),
            c => c.to_string(),
        };
        table.insert(
            sp.to_string(),
            ComplexEntry {
                complex: cx.to_string(),
                code,
                parent: get(i_parent).to_string(),
                collapse: get(i_col) == "1",
            },
        );
    }
    table
}

/// Read a table downloaded by `scripts/fetch_species_complexes.sh` (PopSeq `catalog/labels/species_complexes.csv`).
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

    const POPSEQ: &str = "species,complex,complex_code,parent_code,collapse,name_source,source_id\n\
        Fusarium falciforme,Neocosmospora (formerly Fusarium solani species complex),FSSC,,0,synonym_rule,synonym_rule (Neocosmospora falciformis)\n\
        Fusarium graminearum,Fusarium graminearum species complex (FGSC),FGSC,FSAMSC,0,published_list,aoki_2012_fgsc\n\
        Fusarium oxysporum,Fusarium oxysporum species complex (FOSC),FOSC,,1,fusariumid,fusariumid_2026-06-23\n\
        \"Fusarium quoted, name\",\"A \"\"quoted\"\" complex (FQSC)\",,,0,fusariumid,x\n";

    #[test]
    fn fixture_table_has_collapse_flags() {
        let t = parse(FIXTURE);
        let e = lookup(&t, "Fusarium oxysporum").expect("listed");
        assert!(e.collapse);
        assert_eq!(e.code, "FOSC");
        assert!(!lookup(&t, "Fusarium graminearum").unwrap().collapse);
        assert!(lookup(&t, "Aspergillus fumigatus").is_none());
    }

    #[test]
    fn popseq_csv_gives_codes_parents_and_handles_quotes() {
        let t = parse(POPSEQ);
        assert_eq!(t.len(), 4);
        assert_eq!(t["Fusarium falciforme"].code, "FSSC");
        assert_eq!(t["Fusarium graminearum"].parent, "FSAMSC");
        assert!(t["Fusarium oxysporum"].collapse && !t["Fusarium graminearum"].collapse);
        let q = &t["Fusarium quoted, name"];
        assert_eq!(q.complex, "A \"quoted\" complex (FQSC)");
        assert_eq!(
            q.code, "FQSC",
            "code taken from the name when the column is empty"
        );
    }

    #[test]
    fn code_of_falls_back_to_the_name() {
        assert_eq!(code_of("Fusarium oxysporum species complex (FOSC)"), "FOSC");
        assert_eq!(
            code_of("Neocosmospora (formerly Fusarium solani species complex)"),
            "Neocosmospora (formerly Fusarium solani species complex)"
        );
        assert_eq!(code_of("Bisifusarium"), "Bisifusarium");
    }

    #[test]
    fn parse_skips_comments_and_header() {
        let t = parse("# c\nspecies\tcomplex\tcollapse\nA b\tX complex\t1\nC d\tY\t0\nbad\n");
        assert_eq!(t.len(), 2);
        assert!(t["A b"].collapse && !t["C d"].collapse);
        // a headerless TSV is read as species, complex, collapse
        assert_eq!(parse("A b\tX (XSC)\t1\n")["A b"].code, "XSC");
        assert!(parse("").is_empty());
    }

    #[test]
    fn load_reads_a_file_and_missing_file_is_an_error() {
        let dir = std::env::temp_dir().join(format!("gmg_cx_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let f = dir.join("sc.tsv");
        std::fs::write(&f, FIXTURE).unwrap();
        assert_eq!(load(&f).unwrap().len(), 2);
        let c = dir.join("sc.csv");
        std::fs::write(&c, POPSEQ).unwrap();
        assert_eq!(load(&c).unwrap().len(), 4);
        assert!(load(&dir.join("missing.tsv")).is_err());
        let _ = std::fs::remove_dir_all(&dir);
    }
}
