//! Does the structure follow the sequencing rather than the biology? The clusters and the leading PCs are compared with
//! the sequencing covariates of each sample (k-mer coverage, mean read length, estimated size) and, when labels are given,
//! with a label column (`--strata`). A "clear" cut or a PC that tracks a covariate is reported with a warning.
//!
//! The thresholds are judgement calls, not measured error rates: a share of variance of 0.5 or more between clusters, or a
//! Spearman correlation of 0.7 or more with a PC, counts as following the covariate. The fixture test in this module is a
//! logic test (one genome at two depths gives clusters that follow coverage); it does not sketch reads.

/// One sequencing covariate, one value per analysed sample (None when the sketch does not know it).
#[derive(Clone, Debug)]
pub struct Covariate {
    pub name: &'static str,
    pub values: Vec<Option<f64>>,
}

/// What the structure follows, for one covariate.
#[derive(Clone, Debug)]
pub struct Association {
    pub covariate: &'static str,
    /// share of the covariate's variance lying between clusters (eta squared), when there is a cluster cut
    pub eta2: Option<f64>,
    /// |Spearman| of the covariate with PC1, PC2, PC3 (fewer when there are fewer PCs)
    pub pc_rho: Vec<f64>,
    /// true when the cut or a PC follows the covariate
    pub follows: bool,
}

#[derive(Clone, Debug, Default)]
pub struct Confounds {
    pub rows: Vec<Association>,
    /// one sentence per covariate that the structure follows
    pub warnings: Vec<String>,
}

pub const ETA2_LIMIT: f64 = 0.5;
pub const RHO_LIMIT: f64 = 0.7;

/// Share of the variance of `values` lying between `groups` (eta squared). None when fewer than two groups have a value,
/// or when the values do not vary.
pub fn eta2(values: &[f64], groups: &[usize]) -> Option<f64> {
    if values.len() != groups.len() || values.len() < 3 {
        return None;
    }
    let mean = values.iter().sum::<f64>() / values.len() as f64;
    let total: f64 = values.iter().map(|v| (v - mean).powi(2)).sum();
    if total <= 0.0 {
        return None;
    }
    let ng = groups.iter().copied().max()? + 1;
    let mut sum = vec![0.0; ng];
    let mut cnt = vec![0usize; ng];
    for (&v, &g) in values.iter().zip(groups) {
        sum[g] += v;
        cnt[g] += 1;
    }
    let mut between = 0.0;
    let mut used = 0;
    for g in 0..ng {
        if cnt[g] > 0 {
            used += 1;
            let gm = sum[g] / cnt[g] as f64;
            between += cnt[g] as f64 * (gm - mean).powi(2);
        }
    }
    if used < 2 {
        return None;
    }
    Some(between / total)
}

/// Spearman rank correlation (ties get the average rank). None for fewer than three pairs or a constant side.
pub fn spearman(x: &[f64], y: &[f64]) -> Option<f64> {
    if x.len() != y.len() || x.len() < 3 {
        return None;
    }
    let (rx, ry) = (ranks(x), ranks(y));
    pearson(&rx, &ry)
}

fn ranks(v: &[f64]) -> Vec<f64> {
    let mut idx: Vec<usize> = (0..v.len()).collect();
    idx.sort_by(|&a, &b| v[a].total_cmp(&v[b]));
    let mut r = vec![0.0; v.len()];
    let mut i = 0;
    while i < idx.len() {
        let mut j = i;
        while j + 1 < idx.len() && v[idx[j + 1]] == v[idx[i]] {
            j += 1;
        }
        let avg = (i + j) as f64 / 2.0 + 1.0;
        for &k in &idx[i..=j] {
            r[k] = avg;
        }
        i = j + 1;
    }
    r
}

fn pearson(x: &[f64], y: &[f64]) -> Option<f64> {
    let n = x.len() as f64;
    let (mx, my) = (x.iter().sum::<f64>() / n, y.iter().sum::<f64>() / n);
    let (mut sxy, mut sxx, mut syy) = (0.0, 0.0, 0.0);
    for (a, b) in x.iter().zip(y) {
        sxy += (a - mx) * (b - my);
        sxx += (a - mx).powi(2);
        syy += (b - my).powi(2);
    }
    if sxx <= 0.0 || syy <= 0.0 {
        return None;
    }
    Some(sxy / (sxx * syy).sqrt())
}

/// Compare the clusters and the leading PCs with each covariate. `clusters` is None when no cut is made; `pcs` holds one
/// column per component (`pcs[c][sample]`), possibly empty. `clear` says the cut is a clear one (only a clear cut is
/// warned about as a cut; a PC that tracks a covariate is always warned about).
pub fn check(
    covs: &[Covariate],
    clusters: Option<&[usize]>,
    clear: bool,
    pcs: &[Vec<f64>],
) -> Confounds {
    let mut out = Confounds::default();
    for cov in covs {
        // only samples with the covariate take part in each comparison
        let keep: Vec<usize> = (0..cov.values.len())
            .filter(|&i| cov.values[i].is_some())
            .collect();
        let vals: Vec<f64> = keep.iter().map(|&i| cov.values[i].unwrap()).collect();
        if vals.len() < 3 {
            continue;
        }
        let e = clusters.and_then(|c| {
            let g: Vec<usize> = keep.iter().filter_map(|&i| c.get(i).copied()).collect();
            if g.len() == vals.len() {
                eta2(&vals, &g)
            } else {
                None
            }
        });
        let rho: Vec<f64> = pcs
            .iter()
            .take(3)
            .filter_map(|pc| {
                let p: Vec<f64> = keep.iter().filter_map(|&i| pc.get(i).copied()).collect();
                if p.len() == vals.len() {
                    spearman(&vals, &p).map(f64::abs)
                } else {
                    None
                }
            })
            .collect();
        let cut_follows = clear && e.is_some_and(|x| x >= ETA2_LIMIT);
        let pc_follows = rho.iter().any(|&r| r >= RHO_LIMIT);
        let follows = cut_follows || pc_follows;
        if cut_follows {
            out.warnings.push(format!(
                "the clear cut separates samples by {}: {:.0}% of its variance lies between clusters",
                cov.name,
                100.0 * e.unwrap()
            ));
        }
        if pc_follows {
            let top = rho
                .iter()
                .enumerate()
                .fold((0, 0.0f64), |b, (i, &r)| if r > b.1 { (i, r) } else { b });
            out.warnings.push(format!(
                "PC{} tracks {} (|Spearman| {:.2}); the leading axes may describe sequencing, not the samples",
                top.0 + 1,
                cov.name,
                top.1
            ));
        }
        out.rows.push(Association {
            covariate: cov.name,
            eta2: e,
            pc_rho: rho,
            follows,
        });
    }
    out
}

/// Label purity of the clusters: the sample-weighted share of each cluster (of 2+ samples) that its most common label value
/// covers. Near 1 means the clusters follow the label. None when fewer than two labels are present.
pub fn purity(clusters: &[usize], labels: &[Option<String>]) -> Option<f64> {
    let mut distinct: Vec<&str> = labels.iter().flatten().map(|s| s.as_str()).collect();
    distinct.sort();
    distinct.dedup();
    if distinct.len() < 2 {
        return None;
    }
    let ng = clusters.iter().copied().max()? + 1;
    let (mut covered, mut total) = (0usize, 0usize);
    for g in 0..ng {
        let members: Vec<&str> = (0..clusters.len())
            .filter(|&i| clusters[i] == g)
            .filter_map(|i| labels.get(i).and_then(|l| l.as_deref()))
            .collect();
        if members.len() < 2 {
            continue;
        }
        let best = distinct
            .iter()
            .map(|d| members.iter().filter(|m| *m == d).count())
            .max()
            .unwrap_or(0);
        covered += best;
        total += members.len();
    }
    (total > 0).then(|| covered as f64 / total as f64)
}

/// Warning for label purity of 0.9 or more with at least two label values (`column` is the `--strata` column).
pub fn label_warning(column: &str, purity: f64) -> Option<String> {
    (purity >= 0.9).then(|| {
        format!(
            "the clusters follow the {column} labels ({:.0}% of each cluster's samples share one value): structure may be {column}, not the population",
            100.0 * purity
        )
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// One genome sequenced at two depths: the two clusters are the two depths, so the cut follows the coverage.
    #[test]
    fn one_genome_at_two_depths_is_flagged() {
        let cov = Covariate {
            name: "k-mer coverage",
            values: vec![
                Some(5.0),
                Some(5.2),
                Some(4.9),
                Some(30.0),
                Some(31.5),
                Some(29.0),
            ],
        };
        let clusters = [0, 0, 0, 1, 1, 1];
        let c = check(&[cov], Some(&clusters), true, &[]);
        assert_eq!(c.warnings.len(), 1, "{:?}", c.warnings);
        assert!(c.rows[0].follows);
        assert!(c.rows[0].eta2.unwrap() > 0.9);
    }

    /// Clusters that do not follow coverage (alternating depths within each cluster) raise no warning.
    #[test]
    fn unrelated_clusters_are_not_flagged() {
        let cov = Covariate {
            name: "k-mer coverage",
            values: vec![
                Some(5.0),
                Some(30.0),
                Some(6.0),
                Some(29.0),
                Some(5.5),
                Some(31.0),
            ],
        };
        let clusters = [0, 0, 1, 1, 2, 2];
        let c = check(&[cov], Some(&clusters), true, &[]);
        assert!(c.warnings.is_empty(), "{:?}", c.warnings);
        assert!(!c.rows[0].follows);
    }

    /// A cut that is not clear is not warned about as a cut, but a PC tracking the covariate still is.
    #[test]
    fn pc_tracking_read_length_is_flagged_even_without_a_clear_cut() {
        let cov = Covariate {
            name: "mean read length",
            values: vec![
                Some(100.0),
                Some(150.0),
                Some(200.0),
                Some(250.0),
                Some(300.0),
            ],
        };
        let pc1 = vec![-2.0, -1.0, 0.1, 1.2, 2.1];
        let c = check(&[cov], None, false, &[pc1]);
        assert_eq!(c.warnings.len(), 1);
        assert!(c.warnings[0].contains("PC1 tracks mean read length"));
    }

    #[test]
    fn purity_is_one_when_clusters_are_one_label() {
        let clusters = [0, 0, 1, 1];
        let labels: Vec<Option<String>> = ["a", "a", "b", "b"]
            .iter()
            .map(|s| Some(s.to_string()))
            .collect();
        assert_eq!(purity(&clusters, &labels), Some(1.0));
        assert!(label_warning("study", 1.0).is_some());
    }

    #[test]
    fn spearman_of_monotone_is_one() {
        let r = spearman(&[1.0, 2.0, 3.0, 4.0], &[10.0, 20.0, 30.0, 40.0]).unwrap();
        assert!((r - 1.0).abs() < 1e-12);
    }
}
