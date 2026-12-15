//! T2/T3 threshold selection, gene-level calls, TF clustering and specificity.
//!
//! The hand-calculated expectations in `docs/design/T2-T3-TEST-VECTORS.md`
//! are encoded in the tests below and must not be changed.

use std::collections::{BTreeMap, BTreeSet};

use anyhow::{bail, Result};

pub const ALPHA_ERR: &str = "alpha must be in (0, 1]";
pub const K_ERR: &str = "k must be >= 1";

/// One binding site: closed interval `[start, end]` and p-value.
#[derive(Clone, Debug, PartialEq)]
pub struct Site {
    pub start: i64,
    pub end: i64,
    pub p: f64,
}

impl Site {
    pub fn new(start: i64, end: i64, p: f64) -> Result<Self> {
        if start > end {
            bail!("site start must be <= end (got start={start}, end={end})");
        }
        validate_p(p)?;
        Ok(Self { start, end, p })
    }
}

fn validate_p(p: f64) -> Result<()> {
    if !p.is_finite() || p < 0.0 {
        bail!("p value must be finite and non-negative (got {p})");
    }
    Ok(())
}

fn validate_k(k: usize) -> Result<()> {
    if k == 0 {
        bail!("{K_ERR}");
    }
    Ok(())
}

fn validate_alpha(alpha: f64) -> Result<()> {
    if !(alpha > 0.0 && alpha <= 1.0) {
        bail!("{ALPHA_ERR}");
    }
    Ok(())
}

/// Maximum set of non-overlapping closed intervals: sort by end (then start),
/// greedily accept when `start > last_end`.
pub fn independent_interval_count(intervals: &[(i64, i64)]) -> Result<usize> {
    let mut v: Vec<(i64, i64)> = Vec::with_capacity(intervals.len());
    for &(start, end) in intervals {
        if start > end {
            bail!("site start must be <= end (got start={start}, end={end})");
        }
        v.push((start, end));
    }
    v.sort_by_key(|&(start, end)| (end, start));
    let mut count = 0usize;
    let mut last_end: Option<i64> = None;
    for (start, end) in v {
        if last_end.is_none_or(|le| start > le) {
            count += 1;
            last_end = Some(end);
        }
    }
    Ok(count)
}

/// Independent sites from raw p-values treated as non-overlapping windows.
/// Used by the T2 empirical-FPR vectors where intervals are not supplied.
fn count_passing_nonoverlapping(ps: &[f64], t: f64, k: usize) -> Result<usize> {
    let mut n = 0usize;
    for &p in ps {
        validate_p(p)?;
        if p <= t {
            n += 1;
        }
    }
    let _ = k;
    Ok(n)
}

/// Empirical per-decoy false positive rate E(t, k) from per-decoy p-value
/// lists whose sites are pairwise non-overlapping.
pub fn empirical_fpr(decoy: &[Vec<f64>], t: f64, k: usize) -> Result<f64> {
    validate_k(k)?;
    validate_p(t)?;
    if decoy.is_empty() {
        return Ok(0.0);
    }
    let mut passing = 0usize;
    for ps in decoy {
        if count_passing_nonoverlapping(ps, t, k)? >= k {
            passing += 1;
        }
    }
    Ok(passing as f64 / decoy.len() as f64)
}

/// Empirical per-decoy false positive rate using the independent-site rule.
pub fn empirical_fpr_sites(decoy: &[Vec<Site>], t: f64, k: usize) -> Result<f64> {
    validate_k(k)?;
    validate_p(t)?;
    if decoy.is_empty() {
        return Ok(0.0);
    }
    let mut passing = 0usize;
    for sites in decoy {
        let hits: Vec<(i64, i64)> = sites
            .iter()
            .filter(|s| s.p <= t)
            .map(|s| (s.start, s.end))
            .collect();
        if independent_interval_count(&hits)? >= k {
            passing += 1;
        }
    }
    Ok(passing as f64 / decoy.len() as f64)
}

#[derive(Clone, Debug, PartialEq)]
pub struct ThresholdChoice {
    /// Site p-value threshold (inclusive: p <= t passes).
    pub t: f64,
    pub k: usize,
    pub e: f64,
    /// True when the analytic fallback `t = alpha / (2L), k = 1` was used.
    pub fallback: bool,
}

/// Analytic fallback from design 3.2: `t = alpha / (2L)`, `k = 1`.
pub fn analytic_fallback(alpha: f64, promoter_len: usize) -> Result<ThresholdChoice> {
    validate_alpha(alpha)?;
    if promoter_len == 0 {
        bail!("promoter_len must be > 0");
    }
    Ok(ThresholdChoice {
        t: alpha / (2.0 * promoter_len as f64),
        k: 1,
        e: 0.0,
        fallback: true,
    })
}

/// Pick the most permissive (t, k) with E(t, k) <= alpha: largest t first,
/// then smallest k. With no decoy data (N_decoy == 0) returns the analytic
/// fallback. Returns Ok(None) when no grid combination satisfies alpha.
pub fn select_threshold(
    decoy: &[Vec<f64>],
    grid_t: &[f64],
    grid_k: &[usize],
    alpha: f64,
    promoter_len: usize,
) -> Result<Option<ThresholdChoice>> {
    validate_alpha(alpha)?;
    for &k in grid_k {
        validate_k(k)?;
    }
    for &t in grid_t {
        validate_p(t)?;
    }
    if decoy.is_empty() {
        return analytic_fallback(alpha, promoter_len).map(Some);
    }
    let mut best: Option<ThresholdChoice> = None;
    for &t in grid_t {
        for &k in grid_k {
            let e = empirical_fpr(decoy, t, k)?;
            if e <= alpha {
                let better = match &best {
                    None => true,
                    Some(b) => t > b.t || (t == b.t && k < b.k),
                };
                if better {
                    best = Some(ThresholdChoice { t, k, e, fallback: false });
                }
            }
        }
    }
    Ok(best)
}

/// Same selection rule as `select_threshold`, but over per-decoy site lists
/// (uses the independent-site count for E(t, k)).
pub fn select_threshold_sites(
    decoy: &[Vec<Site>],
    grid_t: &[f64],
    grid_k: &[usize],
    alpha: f64,
    promoter_len: usize,
) -> Result<Option<ThresholdChoice>> {
    validate_alpha(alpha)?;
    for &k in grid_k {
        validate_k(k)?;
    }
    for &t in grid_t {
        validate_p(t)?;
    }
    if decoy.is_empty() {
        return analytic_fallback(alpha, promoter_len).map(Some);
    }
    let mut best: Option<ThresholdChoice> = None;
    for &t in grid_t {
        for &k in grid_k {
            let e = empirical_fpr_sites(decoy, t, k)?;
            if e <= alpha {
                let better = match &best {
                    None => true,
                    Some(b) => t > b.t || (t == b.t && k < b.k),
                };
                if better {
                    best = Some(ThresholdChoice { t, k, e, fallback: false });
                }
            }
        }
    }
    Ok(best)
}

/// Gene-level motif call: among sites with p <= t (inclusive), count
/// independent sites with the interval rule and require >= k.
pub fn gene_motif_hit(sites: &[Site], t: f64, k: usize) -> Result<bool> {
    validate_k(k)?;
    validate_p(t)?;
    for s in sites {
        if s.start > s.end {
            bail!("site start must be <= end");
        }
        validate_p(s.p)?;
    }
    let hits: Vec<(i64, i64)> = sites
        .iter()
        .filter(|s| s.p <= t)
        .map(|s| (s.start, s.end))
        .collect();
    Ok(independent_interval_count(&hits)? >= k)
}

/// Union of target-gene sets across a TF's motifs (a gene is counted once).
pub fn union_targets(motif_hits: &[BTreeSet<String>]) -> BTreeSet<String> {
    motif_hits.iter().flatten().cloned().collect()
}

/// Jaccard index of two target sets. Two empty sets are identical (1.0).
pub fn jaccard(a: &BTreeSet<String>, b: &BTreeSet<String>) -> f64 {
    let inter = a.intersection(b).count();
    let union = a.union(b).count();
    if union == 0 {
        1.0
    } else {
        inter as f64 / union as f64
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct TfCluster {
    pub members: Vec<String>,
    pub targets: BTreeSet<String>,
}

/// Merge TFs whose target sets have Jaccard >= threshold. TFs are processed in
/// sorted order; each is joined to the first compatible existing cluster.
pub fn merge_tf_clusters(
    tf_targets: &BTreeMap<String, BTreeSet<String>>,
    threshold: f64,
) -> Vec<TfCluster> {
    let mut clusters: Vec<TfCluster> = Vec::new();
    for (tf, targets) in tf_targets {
        let mut joined = false;
        for c in clusters.iter_mut() {
            if jaccard(&c.targets, targets) >= threshold {
                c.members.push(tf.clone());
                for g in targets {
                    c.targets.insert(g.clone());
                }
                joined = true;
                break;
            }
        }
        if !joined {
            clusters.push(TfCluster { members: vec![tf.clone()], targets: targets.clone() });
        }
    }
    clusters
}

/// Specificity safety net: target fraction strictly greater than `cutoff`.
pub fn is_nonspecific(target_count: usize, total_genes: usize, cutoff: f64) -> bool {
    if total_genes == 0 {
        return false;
    }
    (target_count as f64 / total_genes as f64) > cutoff
}

/// T4: total information content of a probability PWM:
/// sum over positions of `2 + sum_b p_b log2 p_b`.
pub fn pwm_information_content(matrix: &[[f64; 4]]) -> Result<f64> {
    let mut total = 0.0;
    for (i, row) in matrix.iter().enumerate() {
        let mut pos = 2.0;
        for &p in row {
            if !p.is_finite() || p < 0.0 {
                bail!("PWM position {i} has invalid probability {p}");
            }
            if p > 0.0 {
                pos += p * p.log2();
            }
        }
        total += pos;
    }
    Ok(total)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sites(v: &[(i64, i64)]) -> Vec<(i64, i64)> {
        v.to_vec()
    }

    #[test]
    fn independent_site_vectors_i1_to_i5() {
        assert_eq!(independent_interval_count(&sites(&[(10, 17), (15, 22), (30, 37)])).unwrap(), 2);
        assert_eq!(independent_interval_count(&sites(&[(10, 17), (18, 25)])).unwrap(), 2);
        assert_eq!(independent_interval_count(&sites(&[(1, 10), (2, 3), (4, 5)])).unwrap(), 2);
        assert_eq!(independent_interval_count(&sites(&[(5, 10), (5, 10)])).unwrap(), 1);
        assert_eq!(independent_interval_count(&[]).unwrap(), 0);
    }

    fn decoy_d() -> Vec<Vec<f64>> {
        vec![vec![3e-5, 8e-5], vec![5e-6], vec![], vec![2e-4, 6e-5, 9e-5]]
    }

    #[test]
    fn empirical_fpr_vectors_e1_to_e5() {
        let d = decoy_d();
        assert!((empirical_fpr(&d, 1e-4, 1).unwrap() - 0.75).abs() < 1e-12); // E-1
        assert!((empirical_fpr(&d, 1e-4, 2).unwrap() - 0.5).abs() < 1e-12); // E-2
        assert!((empirical_fpr(&d, 1e-5, 1).unwrap() - 0.25).abs() < 1e-12); // E-3
        assert!((empirical_fpr(&d, 1e-5, 2).unwrap() - 0.0).abs() < 1e-12); // E-4
        assert!((empirical_fpr(&d, 1e-6, 1).unwrap() - 0.0).abs() < 1e-12); // E-5
    }

    #[test]
    fn threshold_selection_vectors_s1_to_s7() {
        let d = decoy_d();
        let gt = [1e-4, 1e-5, 1e-6];
        let gk = [1usize, 2];
        let s1 = select_threshold(&d, &gt, &gk, 0.3, 1000).unwrap().unwrap();
        assert_eq!((s1.t, s1.k), (1e-5, 1));
        assert!((s1.e - 0.25).abs() < 1e-12);
        let s2 = select_threshold(&d, &gt, &gk, 0.6, 1000).unwrap().unwrap();
        assert_eq!((s2.t, s2.k), (1e-4, 2));
        assert!((s2.e - 0.5).abs() < 1e-12);
        let s3 = select_threshold(&d, &gt, &gk, 0.1, 1000).unwrap().unwrap();
        assert_eq!((s3.t, s3.k), (1e-5, 2));
        assert!((s3.e - 0.0).abs() < 1e-12);
        let s4 = select_threshold(&d, &gt, &gk, 0.0001, 1000).unwrap().unwrap();
        assert_eq!((s4.t, s4.k), (1e-5, 2));
        let s5 = select_threshold(&d, &gt, &gk, 0.25, 1000).unwrap().unwrap();
        assert_eq!((s5.t, s5.k), (1e-5, 1));
        assert!((s5.e - 0.25).abs() < 1e-12);
        // S-6: every (t,k) has E = 1.0 > 0.5 -> none
        let x = vec![vec![1e-7, 1e-7], vec![1e-7, 1e-7]];
        assert!(select_threshold(&x, &gt, &gk, 0.5, 1000).unwrap().is_none());
        // S-7: no decoy -> analytic fallback t = 0.01 / (2*1000) = 5e-6, k = 1
        let s7 = select_threshold(&[], &gt, &gk, 0.01, 1000).unwrap().unwrap();
        assert!(s7.fallback);
        assert_eq!(s7.k, 1);
        assert!((s7.t - 5e-6).abs() < 1e-18);
    }

    fn site(start: i64, end: i64, p: f64) -> Site {
        Site::new(start, end, p).unwrap()
    }

    #[test]
    fn gene_level_vectors_g1_to_g5() {
        let t = 1e-5;
        let k = 2;
        // G-1
        let g1_a = vec![site(10, 17, 5e-6), site(18, 25, 1e-5)];
        let g1_b = vec![site(40, 47, 1e-5)];
        assert!(gene_motif_hit(&g1_a, t, k).unwrap());
        assert!(!gene_motif_hit(&g1_b, t, k).unwrap());
        // G-2: one site each, cannot add across motifs
        assert!(!gene_motif_hit(&[site(10, 17, 1e-5)], t, k).unwrap());
        assert!(!gene_motif_hit(&[site(40, 47, 1e-5)], t, k).unwrap());
        // G-3
        let g3_a = vec![site(10, 17, 5e-6), site(18, 25, 1e-5), site(30, 37, 8e-6)];
        let g3_b = vec![site(40, 47, 5e-6), site(50, 57, 5e-6)];
        assert!(gene_motif_hit(&g3_a, t, k).unwrap());
        assert!(gene_motif_hit(&g3_b, t, k).unwrap());
        // G-4
        assert!(!gene_motif_hit(&[site(10, 17, 1e-5)], t, k).unwrap());
        // G-5: p = 1e-4 > t is not counted
        assert!(!gene_motif_hit(&[site(10, 17, 1e-4)], t, k).unwrap());
        assert!(!gene_motif_hit(&[site(18, 25, 1e-4)], t, k).unwrap());
    }

    #[test]
    fn tf_union_vector_u1() {
        let a: BTreeSet<String> = ["g1", "g3"].iter().map(|s| s.to_string()).collect();
        let b: BTreeSet<String> = ["g3", "g7"].iter().map(|s| s.to_string()).collect();
        let u = union_targets(&[a, b]);
        assert_eq!(u.len(), 3);
        assert!(u.contains("g1") && u.contains("g3") && u.contains("g7"));
    }

    #[test]
    fn cluster_and_specificity_vectors_m_and_p() {
        let set = |xs: &[&str]| -> BTreeSet<String> { xs.iter().map(|s| s.to_string()).collect() };
        let g1_10: Vec<&str> = vec!["g1", "g2", "g3", "g4", "g5", "g6", "g7", "g8", "g9", "g10"];
        let mut tfs = BTreeMap::new();
        tfs.insert("TF1".to_string(), set(&g1_10));
        tfs.insert("TF2".to_string(), set(&g1_10));
        tfs.insert(
            "TF3".to_string(),
            set(&["g1", "g2", "g3", "g4", "g5", "g6", "g7", "g8", "g9", "g11"]),
        );
        tfs.insert("TF4".to_string(), set(&g1_10));
        assert!((jaccard(&tfs["TF1"], &tfs["TF2"]) - 1.0).abs() < 1e-12);
        assert!((jaccard(&tfs["TF1"], &tfs["TF3"]) - 9.0 / 11.0).abs() < 1e-12);
        let clusters = merge_tf_clusters(&tfs, 0.95);
        assert_eq!(clusters.len(), 2);
        assert_eq!(clusters[0].members, vec!["TF1", "TF2", "TF4"]);
        assert_eq!(clusters[0].targets.len(), 10);
        assert_eq!(clusters[1].members, vec!["TF3"]);
        assert!(!is_nonspecific(10, 100, 0.10)); // P-1: exactly 10% is not flagged
        assert!(is_nonspecific(11, 100, 0.10)); // P-2
    }

    #[test]
    fn site_list_threshold_selection_uses_independent_sites() {
        // G-1-like: two non-overlapping sites pass t=1e-5, overlapping pair counts once.
        let decoy = vec![
            vec![site(10, 17, 5e-6), site(18, 25, 1e-5)], // 2 independent
            vec![site(10, 17, 5e-6), site(15, 22, 1e-5)], // 1 independent
        ];
        let choice = select_threshold_sites(&decoy, &[1e-5], &[1, 2], 0.5, 1000)
            .unwrap()
            .unwrap();
        assert_eq!((choice.t, choice.k), (1e-5, 2));
        assert_eq!(choice.e, 0.5); // 1 of 2 decoys has >= 2 independent sites
    }

    #[test]
    fn error_vectors_x1_to_x5() {
        let d = decoy_d();
        let gt = [1e-4, 1e-5, 1e-6];
        let gk = [1usize, 2];
        for alpha in [0.0, 1.5] {
            let err = select_threshold(&d, &gt, &gk, alpha, 1000).unwrap_err().to_string();
            assert!(err.contains(ALPHA_ERR), "unexpected error: {err}");
        }
        let err = select_threshold(&d, &gt, &[0usize, 2], 0.3, 1000).unwrap_err().to_string();
        assert!(err.contains(K_ERR), "unexpected error: {err}");
        assert!(Site::new(10, 5, 1e-5).is_err()); // X-4 start > end
        assert!(Site::new(1, 2, f64::NAN).is_err()); // X-5
        assert!(Site::new(1, 2, -1e-5).is_err());
    }

    #[test]
    fn t4_information_content_uniform_and_conserved() {
        let uniform = [[0.25; 4], [0.25; 4]];
        assert!(pwm_information_content(&uniform).unwrap().abs() < 1e-12);
        let conserved = [[1.0, 0.0, 0.0, 0.0], [0.0, 0.0, 0.0, 1.0]];
        assert!((pwm_information_content(&conserved).unwrap() - 4.0).abs() < 1e-12);
    }
}
