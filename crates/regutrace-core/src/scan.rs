//! PWM scanning with an exact score distribution (discretized) for p-values.

use std::collections::BTreeMap;

use crate::promoter::reverse_complement;
use crate::pwm::Pwm;

#[derive(Clone, Debug)]
pub struct RawHit {
    /// 1-based inclusive position in the oriented promoter sequence.
    pub start: u64,
    pub end: u64,
    pub strand: char,
    pub score: f64,
    pub p_value: f64,
}

#[derive(Clone, Debug)]
struct PwmNull {
    /// Sorted (discretized score, upper-tail probability P(null >= score)).
    /// The tail is accumulated directly in descending score order to avoid
    /// catastrophic cancellation for very small p-values.
    sorted: Vec<(i32, f64)>,
    /// Quantized per-position scores used to build `sorted`. Observed scores
    /// must be summed from this same table so the p-value tail is consistent.
    rows: Vec<[i32; 4]>,
    /// `rem_max[k]` = sum over positions j >= k of the largest quantized score
    /// at j. An upper bound on the score still to come, used for exact pruning.
    rem_max: Vec<i32>,
}

/// Dinucleotide null: the probability of a base depends on its predecessor, so
/// an A/T-rich motif is charged for the A/T tracts it actually sits in. A
/// zero-order null cannot represent that, which is why A/T-rich motifs stayed
/// saturated after the composition-calibrated (zero-order) null shipped.
#[derive(Clone, Debug)]
struct Markov1Null {
    /// Sorted (discretized score, upper-tail probability), same convention as
    /// `PwmNull`. Aggregated over the last base of the window.
    sorted: Vec<(i32, f64)>,
    /// `rows[position][previous_base][base]`, quantized. The first position
    /// already encodes the stationary prior, so no separate copy is kept.
    rows: Vec<[[i32; 4]; 4]>,
    /// As `PwmNull::rem_max`, maximised over the previous base as well.
    rem_max: Vec<i32>,
}

/// Smallest integer observed score with `pvalue(observed) <= p_threshold`.
/// `pvalue` is a non-increasing step function of the observed score, so the
/// set of qualifying scores is an upward-closed interval starting here. Scores
/// below this cannot produce a hit, which makes early pruning exact.
fn min_observed(sorted: &[(i32, f64)], p_threshold: f64) -> i32 {
    if sorted.is_empty() {
        return if 1.0 <= p_threshold { i32::MIN } else { i32::MAX };
    }
    for (i, &(_, p)) in sorted.iter().enumerate() {
        if p.clamp(0.0, 1.0) <= p_threshold {
            return if i == 0 { i32::MIN } else { sorted[i - 1].0 + 1 };
        }
    }
    sorted[sorted.len() - 1].0 + 1
}

fn remaining_max(per_position_max: &[i32]) -> Vec<i32> {
    let mut rem = vec![0_i32; per_position_max.len()];
    let mut acc = 0_i32;
    for k in (0..per_position_max.len()).rev() {
        acc += per_position_max[k];
        rem[k] = acc;
    }
    rem
}

impl Markov1Null {
    fn pvalue(&self, observed: i32) -> f64 {
        if self.sorted.is_empty() {
            return 1.0;
        }
        let idx = self.sorted.partition_point(|(s, _)| *s < observed);
        if idx >= self.sorted.len() {
            return 0.0;
        }
        self.sorted[idx].1.clamp(0.0, 1.0)
    }
}

fn build_markov1_null(
    pwm: &Pwm,
    stationary: &[f64; 4],
    transition: &[[f64; 4]; 4],
    scale: f64,
) -> Markov1Null {
    let len = pwm.matrix.len();
    let mut rows: Vec<[[i32; 4]; 4]> = Vec::with_capacity(len);
    for (j, col) in pwm.matrix.iter().enumerate() {
        let mut table = [[0_i32; 4]; 4];
        for a in 0..4 {
            for b in 0..4 {
                // Position 0 has no predecessor inside the window, so it is
                // scored against the stationary base distribution; later
                // positions use the conditional probability.
                let denom = if j == 0 { stationary[b] } else { transition[a][b] };
                let value = (col[b].max(1e-9) / denom.max(1e-9)).log2() * scale;
                table[a][b] = value.round() as i32;
            }
        }
        rows.push(table);
    }

    // Exact null by dynamic programming over (score, previous base). BTreeMap
    // keeps the summation order deterministic, as in `build_null`.
    let mut dist: BTreeMap<(i32, usize), f64> = BTreeMap::new();
    for b in 0..4 {
        if stationary[b] <= 0.0 {
            continue;
        }
        *dist.entry((rows[0][0][b], b)).or_insert(0.0) += stationary[b];
    }
    for j in 1..len {
        let mut next: BTreeMap<(i32, usize), f64> = BTreeMap::new();
        for (&(s, a), &p) in &dist {
            for b in 0..4 {
                let w = transition[a][b];
                if w <= 0.0 {
                    continue;
                }
                *next.entry((s + rows[j][a][b], b)).or_insert(0.0) += p * w;
            }
        }
        dist = next;
    }
    let mut agg: BTreeMap<i32, f64> = BTreeMap::new();
    for (&(s, _b), &p) in &dist {
        *agg.entry(s).or_insert(0.0) += p;
    }
    let mut sorted: Vec<(i32, f64)> = agg.into_iter().collect();
    let mut tail = 0.0;
    for i in (0..sorted.len()).rev() {
        tail += sorted[i].1;
        sorted[i].1 = tail;
    }
    let per_pos: Vec<i32> = rows
        .iter()
        .map(|r| r.iter().flat_map(|row| row.iter()).copied().max().unwrap())
        .collect();
    let rem_max = remaining_max(&per_pos);
    Markov1Null { sorted, rows, rem_max }
}

#[derive(Clone, Debug)]
enum ScanKind {
    ZeroOrder {
        log_odds: Vec<[f64; 4]>,
        null: PwmNull,
    },
    Markov1 {
        /// `log_odds[position][previous_base][base]`, in bits.
        log_odds: Vec<[[f64; 4]; 4]>,
        null: Markov1Null,
    },
}

/// A PWM bound to its log-odds table and null distribution. Constructing the
/// scanner from one PWM guarantees the two tables cannot be mismatched.
#[derive(Clone, Debug)]
pub struct Scanner {
    kind: ScanKind,
}

impl Scanner {
    /// False only when no sequence can produce a hit at `p_threshold`, i.e. the
    /// best attainable score already has a null tail above the threshold.
    pub fn can_reach(&self, p_threshold: f64) -> bool {
        let (sorted, rem_max) = match &self.kind {
            ScanKind::ZeroOrder { null, .. } => (&null.sorted, &null.rem_max),
            ScanKind::Markov1 { null, .. } => (&null.sorted, &null.rem_max),
        };
        match rem_max.first() {
            Some(&best) => min_observed(sorted, p_threshold) <= best,
            None => false,
        }
    }

    pub fn new(pwm: &Pwm, background: &[f64; 4], scale: f64) -> Self {
        Self {
            kind: ScanKind::ZeroOrder {
                log_odds: pwm.log_odds(background),
                null: build_null(pwm, background, scale),
            },
        }
    }

    /// Composition- and dinucleotide-calibrated scanner. `stationary` is the
    /// base composition used for the first position; `transition[a][b]` is
    /// `P(base = b | previous = a)`.
    pub fn new_markov1(
        pwm: &Pwm,
        stationary: &[f64; 4],
        transition: &[[f64; 4]; 4],
        scale: f64,
    ) -> Self {
        let mut log_odds: Vec<[[f64; 4]; 4]> = Vec::with_capacity(pwm.matrix.len());
        for (j, col) in pwm.matrix.iter().enumerate() {
            let mut table = [[0.0_f64; 4]; 4];
            for a in 0..4 {
                for b in 0..4 {
                    let denom = if j == 0 { stationary[b] } else { transition[a][b] };
                    table[a][b] = (col[b].max(1e-9) / denom.max(1e-9)).log2();
                }
            }
            log_odds.push(table);
        }
        Self {
            kind: ScanKind::Markov1 {
                log_odds,
                null: build_markov1_null(pwm, stationary, transition, scale),
            },
        }
    }

    /// Smallest p-value this PWM can produce under the scanner's background
    /// discretization. A user threshold below this value cannot yield hits for
    /// any promoter sequence.
    pub fn min_pvalue(&self) -> f64 {
        match &self.kind {
            ScanKind::ZeroOrder { null, .. } => {
                let best_score: i32 = null
                    .rows
                    .iter()
                    .map(|row| row.iter().copied().max().unwrap_or(0))
                    .sum();
                null.pvalue(best_score)
            }
            // Tails are accumulated in descending score order, so the last
            // entry carries the smallest attainable p.
            ScanKind::Markov1 { null, .. } => {
                null.sorted.last().map(|(_, p)| p.clamp(0.0, 1.0)).unwrap_or(1.0)
            }
        }
    }

    pub fn scan(
        &self,
        promoter: &[u8],
        p_threshold: f64,
        min_score: Option<f64>,
        both_strands: bool,
    ) -> Vec<RawHit> {
        match &self.kind {
            ScanKind::ZeroOrder { log_odds, null } => scan_promoter(
                promoter,
                log_odds,
                null,
                p_threshold,
                min_score,
                both_strands,
            ),
            ScanKind::Markov1 { log_odds, null } => scan_promoter_markov1(
                promoter,
                log_odds,
                null,
                p_threshold,
                min_score,
                both_strands,
            ),
        }
    }
}

fn scan_one_strand_markov1(
    seq: &[u8],
    log_odds: &[[[f64; 4]; 4]],
    null: &Markov1Null,
    p_threshold: f64,
    min_score: Option<f64>,
    strand: char,
) -> Vec<RawHit> {
    let l = log_odds.len();
    if seq.len() < l {
        return Vec::new();
    }
    let min_q = min_observed(&null.sorted, p_threshold);
    let mut out = Vec::new();
    for offset in 0..=seq.len() - l {
        let mut score = 0.0;
        let mut qscore = 0_i32;
        let mut valid = true;
        let mut prev: Option<usize> = None;
        for (k, table) in log_odds.iter().enumerate() {
            if qscore + null.rem_max[k] < min_q {
                valid = false;
                break;
            }
            let Some(b) = base_index(seq[offset + k]) else {
                valid = false;
                break;
            };
            let a = prev.unwrap_or(0);
            score += table[a][b];
            qscore += null.rows[k][a][b];
            prev = Some(b);
        }
        if !valid {
            continue;
        }
        if min_score.is_some_and(|m| score < m) {
            continue;
        }
        let p = null.pvalue(qscore);
        if p <= p_threshold {
            out.push(RawHit {
                start: offset as u64 + 1,
                end: (offset + l) as u64,
                strand,
                score,
                p_value: p,
            });
        }
    }
    out
}

fn scan_promoter_markov1(
    promoter: &[u8],
    log_odds: &[[[f64; 4]; 4]],
    null: &Markov1Null,
    p_threshold: f64,
    min_score: Option<f64>,
    both_strands: bool,
) -> Vec<RawHit> {
    if log_odds.is_empty() || null.rows.len() != log_odds.len() {
        return Vec::new();
    }
    let mut hits = scan_one_strand_markov1(promoter, log_odds, null, p_threshold, min_score, '+');
    if both_strands {
        let n = promoter.len();
        let l = log_odds.len();
        let rc = reverse_complement(promoter);
        for hit in scan_one_strand_markov1(&rc, log_odds, null, p_threshold, min_score, '-') {
            let rc_start0 = (hit.start - 1) as usize;
            let start0 = n.saturating_sub(rc_start0 + l);
            hits.push(RawHit {
                start: start0 as u64 + 1,
                end: (start0 + l) as u64,
                strand: '-',
                score: hit.score,
                p_value: hit.p_value,
            });
        }
    }
    hits.sort_by(|a, b| {
        a.start
            .cmp(&b.start)
            .then(a.end.cmp(&b.end))
            .then(a.strand.cmp(&b.strand))
    });
    hits
}

fn base_index(b: u8) -> Option<usize> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

fn build_null(pwm: &Pwm, background: &[f64; 4], scale: f64) -> PwmNull {
    let log_odds = pwm.log_odds(background);
    let mut rows: Vec<[i32; 4]> = Vec::with_capacity(log_odds.len());
    for row in &log_odds {
        let mut r = [0_i32; 4];
        for b in 0..4 {
            r[b] = (row[b] * scale).round() as i32;
        }
        rows.push(r);
    }

    // BTreeMap makes the DP summation order deterministic across runs.
    let mut dist: BTreeMap<i32, f64> = BTreeMap::new();
    dist.insert(0, 1.0);
    for row in &rows {
        let mut next: BTreeMap<i32, f64> = BTreeMap::new();
        for (&s, &p) in &dist {
            for b in 0..4 {
                let bg = background[b];
                if bg <= 0.0 {
                    continue;
                }
                *next.entry(s + row[b]).or_insert(0.0) += p * bg;
            }
        }
        dist = next;
    }

    let mut sorted: Vec<(i32, f64)> = dist.into_iter().collect();
    sorted.sort_by_key(|(s, _)| *s);
    // Accumulate P(null >= score) directly from the largest score down. This
    // keeps tiny tail probabilities accurate instead of computing 1 - CDF.
    let mut tail = 0.0;
    for i in (0..sorted.len()).rev() {
        tail += sorted[i].1;
        sorted[i].1 = tail;
    }
    let per_pos: Vec<i32> = rows.iter().map(|r| *r.iter().max().unwrap()).collect();
    let rem_max = remaining_max(&per_pos);
    PwmNull { sorted, rows, rem_max }
}

impl PwmNull {
    /// P(null discretized score >= `observed`). `observed` must be the sum of
    /// the same per-position quantized scores used to build the null.
    fn pvalue(&self, observed: i32) -> f64 {
        if self.sorted.is_empty() {
            return 1.0;
        }
        let idx = self.sorted.partition_point(|(s, _)| *s < observed);
        if idx >= self.sorted.len() {
            return 0.0;
        }
        self.sorted[idx].1.clamp(0.0, 1.0)
    }
}

fn scan_one_strand(
    seq: &[u8],
    log_odds: &[[f64; 4]],
    null: &PwmNull,
    p_threshold: f64,
    min_score: Option<f64>,
    strand: char,
) -> Vec<RawHit> {
    let l = log_odds.len();
    if seq.len() < l {
        return Vec::new();
    }
    let min_q = min_observed(&null.sorted, p_threshold);
    let mut out = Vec::new();
    for offset in 0..=seq.len() - l {
        let mut score = 0.0;
        let mut qscore = 0_i32;
        let mut valid = true;
        for (k, row) in log_odds.iter().enumerate() {
            if qscore + null.rem_max[k] < min_q {
                valid = false;
                break;
            }
            let Some(b) = base_index(seq[offset + k]) else {
                valid = false;
                break;
            };
            score += row[b];
            qscore += null.rows[k][b];
        }
        if !valid {
            continue;
        }
        if min_score.is_some_and(|m| score < m) {
            continue;
        }
        let p = null.pvalue(qscore);
        if p <= p_threshold {
            out.push(RawHit {
                start: offset as u64 + 1,
                end: (offset + l) as u64,
                strand,
                score,
                p_value: p,
            });
        }
    }
    out
}

/// Scan an oriented promoter on both strands. Hit coordinates refer to the
/// oriented promoter sequence (5' -> 3' in the gene's direction).
fn scan_promoter(
    promoter: &[u8],
    log_odds: &[[f64; 4]],
    null: &PwmNull,
    p_threshold: f64,
    min_score: Option<f64>,
    both_strands: bool,
) -> Vec<RawHit> {
    if log_odds.is_empty() || null.rows.len() != log_odds.len() {
        return Vec::new();
    }
    let mut hits = scan_one_strand(promoter, log_odds, null, p_threshold, min_score, '+');
    if both_strands {
        let n = promoter.len();
        let l = log_odds.len();
        let rc = reverse_complement(promoter);
        for hit in scan_one_strand(&rc, log_odds, null, p_threshold, min_score, '-') {
            let rc_start0 = (hit.start - 1) as usize;
            let start0 = n.saturating_sub(rc_start0 + l);
            hits.push(RawHit {
                start: start0 as u64 + 1,
                end: (start0 + l) as u64,
                strand: '-',
                score: hit.score,
                p_value: hit.p_value,
            });
        }
    }
    hits.sort_by(|a, b| {
        a.start
            .cmp(&b.start)
            .then(a.end.cmp(&b.end))
            .then(a.strand.cmp(&b.strand))
    });
    hits
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashMap;

    fn pwm() -> Pwm {
        Pwm {
            id: "M1".into(),
            name: "test".into(),
            matrix: vec![
                [0.97, 0.01, 0.01, 0.01],
                [0.01, 0.97, 0.01, 0.01],
            ],
        }
    }

    #[test]
    fn detects_consensus_and_pvalue_is_small() {
        let bg = [0.25; 4];
        let pwm = pwm();
        let log_odds = pwm.log_odds(&bg);
        let null = build_null(&pwm, &bg, 10.0);
        let hits = scan_promoter(b"TTACGTT", &log_odds, &null, 0.1, None, true);
        assert!(hits.iter().any(|h| h.strand == '+' && h.start == 3));
        for h in &hits {
            assert!(h.p_value <= 0.1);
        }
    }

    #[test]
    fn pvalue_is_monotonic() {
        let bg = [0.25; 4];
        let pwm = pwm();
        let null = build_null(&pwm, &bg, 10.0);
        let low = null.pvalue(0);
        let high = null.pvalue(200);
        assert!(low >= high);
    }

    #[test]
    fn null_distribution_matches_exact_enumeration() {
        let bg = [0.25; 4];
        let pwm = Pwm {
            id: "M2".into(),
            name: "test".into(),
            matrix: vec![
                [0.7, 0.1, 0.1, 0.1],
                [0.4, 0.3, 0.2, 0.1],
            ],
        };
        let scale = 10.0;
        let log_odds = pwm.log_odds(&bg);
        let null = build_null(&pwm, &bg, scale);
        let rows: Vec<[i32; 4]> = log_odds
            .iter()
            .map(|r| {
                let mut out = [0_i32; 4];
                for b in 0..4 {
                    out[b] = (r[b] * scale).round() as i32;
                }
                out
            })
            .collect();
        let mut dist: HashMap<i32, f64> = HashMap::new();
        for a in 0..4 {
            for b in 0..4 {
                let s = rows[0][a] + rows[1][b];
                *dist.entry(s).or_insert(0.0) += 0.25 * 0.25;
            }
        }
        for (&s, _) in &dist {
            let exact: f64 = dist
                .iter()
                .filter(|(t, _)| **t >= s)
                .map(|(_, &q)| q)
                .sum();
            let got = null.pvalue(s);
            assert!((got - exact).abs() < 1e-12, "score {s}: got {got}, exact {exact}");
        }
    }

    #[test]
    fn long_consensus_tail_keeps_precision() {
        let bg = [0.25; 4];
        let pwm = Pwm {
            id: "M5".into(),
            name: "A30".into(),
            matrix: vec![[0.97, 0.01, 0.01, 0.01]; 30],
        };
        let null = build_null(&pwm, &bg, 10.0);
        let q: i32 = (0..30).map(|k| null.rows[k][0]).sum();
        let p = null.pvalue(q);
        let exact = 0.25_f64.powi(30);
        assert!(
            (p - exact).abs() / exact < 1e-12,
            "p={p}, exact={exact}"
        );
    }

    #[test]
    fn scanner_binds_log_odds_and_null() {
        let bg = [0.25; 4];
        let scanner = Scanner::new(&pwm(), &bg, 10.0);
        let hits = scanner.scan(b"TTACGTT", 0.1, None, true);
        assert!(hits.iter().any(|h| h.strand == '+' && h.start == 3));
    }

    #[test]
    fn single_mismatch_pvalue_is_not_tail_collapsed() {
        let bg = [0.25; 4];
        let cons = 0.875;
        let misc = (1.0 - cons) / 3.0;
        // Motif ACGTAC with the consensus base at 87.5% and the other three at
        // 4.17%. A sequence with one mismatch should have p ~ 4.6e-3, not the
        // p of the perfect site (0.25^6 = 2.44e-4).
        let pwm = Pwm {
            id: "M4".into(),
            name: "ACGTAC".into(),
            matrix: vec![
                [cons, misc, misc, misc],
                [misc, cons, misc, misc],
                [misc, misc, cons, misc],
                [misc, misc, misc, cons],
                [cons, misc, misc, misc],
                [misc, cons, misc, misc],
            ],
        };
        let log_odds = pwm.log_odds(&bg);
        let null = build_null(&pwm, &bg, 10.0);
        // 5 consensus positions (one base at 25% background each) and one
        // mismatch (three bases, 75% total): P(>=64) = 6*0.25^5*0.75 + 0.25^6.
        let mut q = 0;
        for (k, &b) in b"ACGTAA".iter().enumerate() {
            let idx = match b {
                b'A' => 0,
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                _ => unreachable!(),
            };
            q += null.rows[k][idx];
        }
        let p = null.pvalue(q);
        assert!((p - 0.004638671875).abs() < 1e-12, "p={p}");
        let hits = scan_promoter(b"ACGTAA", &log_odds, &null, 1e-3, None, true);
        assert!(hits.is_empty(), "{hits:?}");
    }

    #[test]
    fn scans_lowercase_sequence() {
        let bg = [0.25; 4];
        let pwm = pwm();
        let log_odds = pwm.log_odds(&bg);
        let null = build_null(&pwm, &bg, 10.0);
        let hits = scan_promoter(b"ttacgtt", &log_odds, &null, 0.1, None, true);
        assert!(hits.iter().any(|h| h.strand == '+' && h.start == 3));
    }

    #[test]
    fn minus_strand_hit_uses_oriented_promoter_coordinates() {
        let bg = [0.25; 4];
        let pwm = Pwm {
            id: "M3".into(),
            name: "AAGC".into(),
            matrix: vec![
                [0.97, 0.01, 0.01, 0.01],
                [0.97, 0.01, 0.01, 0.01],
                [0.01, 0.01, 0.97, 0.01],
                [0.01, 0.97, 0.01, 0.01],
            ],
        };
        let log_odds = pwm.log_odds(&bg);
        let null = build_null(&pwm, &bg, 10.0);
        // Forward promoter contains GCTT at 1-based 3..6 (0-based 2..5),
        // whose reverse complement is the motif AAGC.
        let hits = scan_promoter(b"TTGCTTTT", &log_odds, &null, 0.5, None, true);
        let minus = hits.iter().find(|h| h.strand == '-').expect("minus hit");
        assert_eq!(minus.start, 3);
        assert_eq!(minus.end, 6);
    }

    fn independent_transition(bg: &[f64; 4]) -> [[f64; 4]; 4] {
        // Every row equals the marginal: no dinucleotide dependence, so the
        // Markov-1 model must coincide with the zero-order model exactly.
        let mut t = [[0.0_f64; 4]; 4];
        for row in t.iter_mut() {
            *row = *bg;
        }
        t
    }

    #[test]
    fn markov1_degenerates_to_zero_order_without_dependence() {
        let bg = [0.31, 0.19, 0.19, 0.31];
        let pwm = Pwm {
            id: "M4".into(),
            name: "degenerate".into(),
            matrix: vec![
                [0.6, 0.2, 0.1, 0.1],
                [0.1, 0.1, 0.2, 0.6],
                [0.3, 0.3, 0.2, 0.2],
            ],
        };
        let zero = Scanner::new(&pwm, &bg, 10.0);
        let m1 = Scanner::new_markov1(&pwm, &bg, &independent_transition(&bg), 10.0);
        assert!((zero.min_pvalue() - m1.min_pvalue()).abs() < 1e-12);
        let seq = b"ACGTTGCAACGTACGTT";
        let a = zero.scan(seq, 0.05, None, true);
        let b = m1.scan(seq, 0.05, None, true);
        assert_eq!(a.len(), b.len());
        for (x, y) in a.iter().zip(b.iter()) {
            assert_eq!(x.start, y.start);
            assert_eq!(x.strand, y.strand);
            assert!((x.p_value - y.p_value).abs() < 1e-12);
            assert!((x.score - y.score).abs() < 1e-12);
        }
    }

    #[test]
    fn markov1_null_matches_exact_enumeration() {
        // Two positions: enumerate all 16 dinucleotides and compare the exact
        // null tail with the dynamic-programming result.
        let bg = [0.35, 0.15, 0.15, 0.35];
        let mut t = [[0.0_f64; 4]; 4];
        let rowsvals = [[0.55, 0.10, 0.05, 0.30], [0.05, 0.05, 0.10, 0.80],
                        [0.40, 0.20, 0.20, 0.20], [0.10, 0.40, 0.40, 0.10]];
        t.copy_from_slice(&rowsvals);
        let pwm = Pwm {
            id: "M5".into(),
            name: "two".into(),
            matrix: vec![[0.7, 0.1, 0.1, 0.1], [0.1, 0.1, 0.1, 0.7]],
        };
        let null = build_markov1_null(&pwm, &bg, &t, 10.0);
        let log_odds = Scanner::new_markov1(&pwm, &bg, &t, 10.0);
        // Recompute the distribution by brute force.
        let mut brute: BTreeMap<i32, f64> = BTreeMap::new();
        for x in 0..4 {
            for y in 0..4 {
                let s0 = (pwm.matrix[0][x].max(1e-9) / bg[x].max(1e-9)).log2() * 10.0;
                let s1 = (pwm.matrix[1][y].max(1e-9) / t[x][y].max(1e-9)).log2() * 10.0;
                let q = s0.round() as i32 + s1.round() as i32;
                *brute.entry(q).or_insert(0.0) += bg[x] * t[x][y];
            }
        }
        let total: f64 = brute.values().sum();
        assert!((total - 1.0).abs() < 1e-12);
        let mut tail = 0.0;
        let mut brute_tail: BTreeMap<i32, f64> = BTreeMap::new();
        for (&s, &p) in brute.iter().rev() {
            tail += p;
            brute_tail.insert(s, tail);
        }
        for (&s, &p) in &brute_tail {
            assert!(
                (null.pvalue(s) - p).abs() < 1e-12,
                "score {s}: dp {} brute {}",
                null.pvalue(s),
                p
            );
        }
        let _ = log_odds;
    }

    #[test]
    fn markov1_charges_a_tract_for_being_a_tract() {
        // Real promoters over-represent A/T homopolymer runs relative to the
        // marginal, so a null that models them must charge a tract motif for
        // sitting in one. The correction is two-sided: with the same transition
        // matrix an *alternating* A/T motif becomes rarer, not commoner, so the
        // model must not simply tighten everything (see the companion test).
        let bg = [0.303, 0.197, 0.197, 0.303];
        let mut t = [[0.0_f64; 4]; 4];
        let self_p = 0.34;
        let other = (1.0 - self_p) / 3.0;
        for (a, row) in t.iter_mut().enumerate() {
            for (b, cell) in row.iter_mut().enumerate() {
                *cell = if a == b { self_p } else { other };
            }
        }
        let tract = Pwm {
            id: "M6".into(),
            name: "polyA".into(),
            matrix: vec![[0.85, 0.05, 0.05, 0.05]; 6],
        };
        let zero = Scanner::new(&tract, &bg, 10.0);
        let m1 = Scanner::new_markov1(&tract, &bg, &t, 10.0);
        assert!(
            m1.min_pvalue() > zero.min_pvalue(),
            "tract motif: m1 {} should be more demanding than zero-order {}",
            m1.min_pvalue(),
            zero.min_pvalue()
        );
        // The same sequence must therefore produce no more hits.
        let tract_rich = b"AAAAAAAAAAAAAAAAAAAATTTTTTTTTTTTTTTTTTTT";
        assert!(
            m1.scan(tract_rich, 0.01, None, false).len()
                <= zero.scan(tract_rich, 0.01, None, false).len()
        );
    }

    #[test]
    fn markov1_assessment_is_two_sided_not_merely_stricter() {
        // With homopolymer attraction, an alternating A/T consensus is the rare
        // pattern, so the dinucleotide null must be *less* demanding for it
        // than the marginal null. A model that only ever tightens thresholds
        // would be a bug, not a calibration.
        let bg = [0.303, 0.197, 0.197, 0.303];
        let mut t = [[0.0_f64; 4]; 4];
        let self_p = 0.34;
        let other = (1.0 - self_p) / 3.0;
        for (a, row) in t.iter_mut().enumerate() {
            for (b, cell) in row.iter_mut().enumerate() {
                *cell = if a == b { self_p } else { other };
            }
        }
        let mut matrix = Vec::new();
        for j in 0..6 {
            matrix.push(if j % 2 == 0 {
                [0.85, 0.05, 0.05, 0.05]
            } else {
                [0.05, 0.05, 0.05, 0.85]
            });
        }
        let alternating = Pwm {
            id: "M8".into(),
            name: "ATATAT".into(),
            matrix,
        };
        let zero = Scanner::new(&alternating, &bg, 10.0);
        let m1 = Scanner::new_markov1(&alternating, &bg, &t, 10.0);
        assert!(
            m1.min_pvalue() < zero.min_pvalue(),
            "alternating motif: m1 {} should be less demanding than zero-order {}",
            m1.min_pvalue(),
            zero.min_pvalue()
        );
    }

    #[test]
    fn markov1_detects_consensus_and_coordinates_match() {
        let bg = [0.25; 4];
        let t = independent_transition(&bg);
        let pwm = Pwm {
            id: "M7".into(),
            name: "AAGC".into(),
            matrix: vec![
                [0.97, 0.01, 0.01, 0.01],
                [0.97, 0.01, 0.01, 0.01],
                [0.01, 0.01, 0.97, 0.01],
                [0.01, 0.97, 0.01, 0.01],
            ],
        };
        let scanner = Scanner::new_markov1(&pwm, &bg, &t, 10.0);
        let hits = scanner.scan(b"TTGCTTTT", 0.5, None, true);
        let minus = hits.iter().find(|h| h.strand == '-').expect("minus hit");
        assert_eq!(minus.start, 3);
        assert_eq!(minus.end, 6);
    }
}
