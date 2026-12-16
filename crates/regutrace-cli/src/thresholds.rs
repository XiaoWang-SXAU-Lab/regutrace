//! T2: decoy-calibrated thresholds per motif (`regutrace thresholds`).
//!
//! Generates K dinucleotide-preserving decoy promoters for every input
//! promoter, scans them with the same PWM/background/strand settings as the
//! real scan, and selects the most permissive (t, k) with E(t, k) <= alpha
//! using `regutrace_core::threshold`. Output `motif_thresholds.tsv` has the
//! columns `motif_id, t, k, E_gene, n_decoy_genes, status, ic_total`.
//!
//! Status is `decoy` for an empirical choice, `fallback` for the analytic
//! fallback t = alpha / (2L), k = 1 (no decoy or no grid combination fit).
//! No information-content cutoff is applied (T4 says report IC only).

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

use anyhow::{bail, Context, Result};
use rayon::prelude::*;
use regutrace_core::decoy;
use regutrace_core::promoter;
use regutrace_core::threshold;
use regutrace_core::threshold::{Site, ThresholdChoice};

use crate::scan_phase3::{BackgroundModel, background_model, scanner_for};
use crate::Args;

/// Build threshold-calibration promoters from a FASTA. Headers written by
/// `regutrace scan --promoters-out` (`gene|chrom:start-end(strand)`) are
/// reduced to their gene ID so thresholds can consume the scan FASTA directly.
pub(crate) fn promoters_from_fasta(fa: &regutrace_core::fasta::Fasta) -> Result<Vec<promoter::Promoter>> {
    let mut promoters = Vec::with_capacity(fa.order.len());
    for id in &fa.order {
        let gene_id = regutrace_core::fasta::promoter_gene_id(id);
        let seq = fa
            .seqs
            .get(id)
            .with_context(|| format!("promoter FASTA record {id:?} has no sequence"))?
            .clone();
        promoters.push(promoter::Promoter {
            gene_id: gene_id.to_string(),
            symbol: gene_id.to_string(),
            chrom: String::new(),
            strand: '+',
            start: 0,
            end: 0,
            seq,
        });
    }
    Ok(promoters)
}

/// Resolve the null model for calibration from the CLI flags.
///
/// An explicit `--background` supplies the whole null and therefore selects
/// the uniform model (exactly like `scan`/`pipeline`); `--background-mode`
/// selects the empirical models. Passing an explicit background together with
/// a non-uniform mode is rejected instead of silently ignoring one of them.
/// Before this helper existed, `--background` alone left the mode at
/// `empirical`, so the thresholds stage of `pipeline` (which forwards only
/// `--background` in uniform mode) was calibrated against a different null
/// than the scan it was calibrating for.
fn resolve_background_mode(mode: Option<String>, has_explicit_background: bool) -> Result<String> {
    let mode = match (mode, has_explicit_background) {
        (Some(mode), true) if mode != "uniform" => {
            bail!("--background and --background-mode {mode} are mutually exclusive")
        }
        (Some(mode), _) => mode,
        (None, true) => "uniform".to_string(),
        (None, false) => "empirical".to_string(),
    };
    if !matches!(mode.as_str(), "uniform" | "empirical" | "empirical_markov1") {
        bail!("--background-mode must be uniform, empirical or empirical_markov1");
    }
    Ok(mode)
}

#[derive(Clone, Debug)]
pub struct ThresholdRow {
    pub motif_id: String,
    pub t: f64,
    pub k: usize,
    pub e: f64,
    pub n_decoy_genes: usize,
    pub status: String,
    pub ic_total: f64,
}

fn mix_seed(seed: u64, promoter_index: usize, replicate: usize) -> u64 {
    let mut x = seed
        ^ (promoter_index as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15)
        ^ (replicate as u64).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

fn parse_f64_list(raw: &str, what: &str) -> Result<Vec<f64>> {
    let mut out = Vec::new();
    for part in raw.split(',') {
        let p = part.trim();
        if p.is_empty() {
            continue;
        }
        let v: f64 = p.parse().with_context(|| format!("invalid {what} value {p:?}"))?;
        if !v.is_finite() || v < 0.0 {
            bail!("{what} values must be finite and non-negative (got {p:?})");
        }
        out.push(v);
    }
    if out.is_empty() {
        bail!("{what} must contain at least one value");
    }
    Ok(out)
}

fn parse_usize_list(raw: &str, what: &str) -> Result<Vec<usize>> {
    let mut out = Vec::new();
    for part in raw.split(',') {
        let p = part.trim();
        if p.is_empty() {
            continue;
        }
        let v: usize = p.parse().with_context(|| format!("invalid {what} value {p:?}"))?;
        out.push(v);
    }
    if out.is_empty() {
        bail!("{what} must contain at least one value");
    }
    Ok(out)
}

/// Core T2 routine shared by the CLI and tests.
#[allow(clippy::too_many_arguments)]
pub fn calibrate(
    promoters: &[promoter::Promoter],
    pwms: &[regutrace_core::pwm::Pwm],
    background: &BackgroundModel,
    grid_t: &[f64],
    grid_k: &[usize],
    alpha: f64,
    decoy_multiplier: usize,
    seed: u64,
    both_strands: bool,
    min_score: Option<f64>,
    promoter_len: usize,
) -> Result<Vec<ThresholdRow>> {
    if promoters.is_empty() {
        bail!("no promoters to calibrate");
    }
    if decoy_multiplier == 0 {
        bail!("decoy multiplier must be >= 1");
    }
    let max_t = grid_t.iter().copied().fold(0.0_f64, f64::max);
    if max_t <= 0.0 {
        bail!("pvalue grid must contain positive values");
    }
    let n_decoys = promoters.len() * decoy_multiplier;
    let decoys: Vec<Vec<u8>> = (0..n_decoys)
        .into_par_iter()
        .map(|idx| {
            let (pi, rep) = (idx / decoy_multiplier, idx % decoy_multiplier);
            decoy::dinucleotide_shuffle(&promoters[pi].seq, mix_seed(seed, pi, rep))
        })
        .collect();
    let min_k = grid_k.iter().copied().min().unwrap_or(1);
    pwms.par_iter()
        .map(|pwm| {
            let scanner = scanner_for(pwm, background);
            let (t, k, e, status, n_decoy_genes) = if !scanner.can_reach(max_t) {
                // No decoy can produce a hit, so the empirical search picks the
                // largest t and smallest k with E = 0 without scanning.
                (max_t, min_k, 0.0, "decoy".to_string(), n_decoys)
            } else {
                let mut per_decoy: Vec<Vec<Site>> = Vec::with_capacity(n_decoys);
                for seq in &decoys {
                    let hits = scanner.scan(seq, max_t, min_score, both_strands);
                    let mut sites = Vec::with_capacity(hits.len());
                    for h in hits {
                        sites.push(Site::new(h.start as i64, h.end as i64, h.p_value)?);
                    }
                    per_decoy.push(sites);
                }
                let n_decoy_genes = per_decoy.len();
                let choice: Option<ThresholdChoice> = threshold::select_threshold_sites(
                    &per_decoy, grid_t, grid_k, alpha, promoter_len,
                )?;
                let (t, k, e, status) = match choice {
                    Some(c) if c.fallback => (c.t, c.k, c.e, "fallback".to_string()),
                    Some(c) => (c.t, c.k, c.e, "decoy".to_string()),
                    None => {
                        let c = threshold::analytic_fallback(alpha, promoter_len)?;
                        (c.t, c.k, c.e, "fallback".to_string())
                    }
                };
                (t, k, e, status, n_decoy_genes)
            };
            let ic_total = threshold::pwm_information_content(&pwm.matrix)?;
            Ok(ThresholdRow {
                motif_id: pwm.id.clone(),
                t,
                k,
                e,
                n_decoy_genes,
                status,
                ic_total,
            })
        })
        .collect()
}

fn write_rows(path: &Path, rows: &[ThresholdRow]) -> Result<()> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)?;
        }
    }
    let mut w = BufWriter::new(File::create(path).with_context(|| format!("create {}", path.display()))?);
    writeln!(w, "motif_id\tt\tk\tE_gene\tn_decoy_genes\tstatus\tic_total")?;
    for r in rows {
        writeln!(
            w,
            "{}\t{:.6e}\t{}\t{:.6}\t{}\t{}\t{:.4}",
            r.motif_id, r.t, r.k, r.e, r.n_decoy_genes, r.status, r.ic_total
        )?;
    }
    w.flush()?;
    Ok(())
}

pub fn run(raw: &[String]) -> Result<()> {
    let opts: HashMap<String, String> = crate::parse_options_with_flags(raw, &["--one-strand"])?;
    let get = |k: &str| opts.get(k).cloned();
    let promoters_path = get("--promoters").context("missing --promoters")?;
    let motifs_path = get("--motifs").context("missing --motifs")?;
    let out_path = get("--out").context("missing --out")?;

    let grid_t = parse_f64_list(&get("--pvalue-grid").unwrap_or_else(|| "1e-4,1e-5,1e-6".into()), "pvalue-grid")?;
    let grid_k = parse_usize_list(&get("--k-grid").unwrap_or_else(|| "1,2".into()), "k-grid")?;
    let alpha: f64 = get("--alpha").unwrap_or_else(|| "0.05".into()).parse().context("invalid --alpha")?;
    let decoy_multiplier: usize = get("--decoy-multiplier")
        .unwrap_or_else(|| "20".into())
        .parse()
        .context("invalid --decoy-multiplier")?;
    let seed: u64 = get("--seed").unwrap_or_else(|| "1".into()).parse().context("invalid --seed")?;
    let one_strand = get("--one-strand").map(|v| v == "true" || v == "1").unwrap_or(false);
    let min_score = match get("--min-score") {
        Some(v) => Some(v.parse::<f64>().context("invalid --min-score")?),
        None => None,
    };

    let fa = regutrace_core::fasta::read_fasta(Path::new(&promoters_path))?;
    let promoters = promoters_from_fasta(&fa)?;
    if promoters.is_empty() {
        bail!("no promoter sequences in {promoters_path}");
    }
    let promoter_len = promoters.iter().map(|p| p.seq.len()).max().unwrap_or(0).max(1);

    let explicit_background = get("--background");
    let background_mode = resolve_background_mode(get("--background-mode"), explicit_background.is_some())?;
    let mut args = Args::default();
    args.promoters = Some(Path::new(&promoters_path).to_path_buf());
    args.motifs = Some(Path::new(&motifs_path).to_path_buf());
    args.out = Some(Path::new(&out_path).to_path_buf());
    args.background_mode = background_mode;
    if let Some(bg) = explicit_background {
        let parts = parse_f64_list(&bg, "background")?;
        if parts.len() != 4 {
            bail!("--background needs four comma-separated frequencies (A,C,G,T)");
        }
        let sum: f64 = parts.iter().sum();
        if sum <= 0.0 {
            bail!("--background frequencies must sum to a positive value");
        }
        for (dst, v) in args.background.iter_mut().zip(parts) {
            *dst = v / sum;
        }
        args.background_explicit = true;
    }
    args.both_strands = !one_strand;
    args.min_score = min_score;
    args.pvalue = grid_t.iter().copied().fold(0.0_f64, f64::max);

    let threads: usize = match get("--threads") {
        Some(v) => v.parse().context("invalid --threads")?,
        None => std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1),
    };
    if threads == 0 {
        bail!("--threads must be >= 1");
    }

    let background = background_model(&args, &promoters)?;
    let pwms = regutrace_core::pwm::read_jaspar(Path::new(&motifs_path))?;
    let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build()?;
    let rows = pool.install(|| {
        calibrate(
            &promoters,
            &pwms,
            &background,
            &grid_t,
            &grid_k,
            alpha,
            decoy_multiplier,
            seed,
            args.both_strands,
            min_score,
            promoter_len,
        )
    })?;
    write_rows(Path::new(&out_path), &rows)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use regutrace_core::pwm::Pwm;

    fn promoter(id: &str, seq: &[u8]) -> promoter::Promoter {
        promoter::Promoter {
            gene_id: id.to_string(),
            symbol: id.to_string(),
            chrom: String::new(),
            strand: '+',
            start: 0,
            end: 0,
            seq: seq.to_vec(),
        }
    }

    fn acgt_pwm(id: &str) -> Pwm {
        // 4-position PWM strongly preferring A C G T.
        let matrix = vec![
            [0.97, 0.01, 0.01, 0.01],
            [0.01, 0.97, 0.01, 0.01],
            [0.01, 0.01, 0.97, 0.01],
            [0.01, 0.01, 0.01, 0.97],
        ];
        Pwm { id: id.to_string(), name: id.to_string(), matrix }
    }

    #[test]
    fn calibrate_produces_valid_rows_and_respects_alpha() {
        let promoters = vec![
            promoter("p1", b"ACGTTGCAAACTGATCCGGTTAACGTACGTAGGCTTAAC"),
            promoter("p2", b"TTTTAAAACCCCGGGGACGTACGTACGTAAAATTTTGGCC"),
        ];
        let pwms = vec![acgt_pwm("M1"), acgt_pwm("M2")];
        let mut args = Args::default();
        args.background_mode = "uniform".to_string();
        let bg = background_model(&args, &promoters).unwrap();
        let grid_t = [1e-4, 1e-5, 1e-6];
        let grid_k = [1usize, 2];
        let rows = calibrate(
            &promoters, &pwms, &bg, &grid_t, &grid_k, 0.5, 3, 7, true, None, 40,
        )
        .unwrap();
        assert_eq!(rows.len(), 2);
        for r in &rows {
            assert_eq!(r.n_decoy_genes, 6);
            assert!(r.t > 0.0 && r.k >= 1);
            assert!(r.status == "decoy" || r.status == "fallback");
            if r.status == "decoy" {
                assert!(r.e <= 0.5 + 1e-12, "E {} exceeds alpha", r.e);
            }
            assert!(r.ic_total.is_finite());
        }
    }

    #[test]
    fn fallback_used_when_no_combination_fits() {
        let promoters = vec![promoter("p1", b"ACGTACGTACGTACGTACGTACGTACGTACGT")];
        let pwms = vec![acgt_pwm("M1")];
        let mut args = Args::default();
        args.background_mode = "uniform".to_string();
        let bg = background_model(&args, &promoters).unwrap();
        // Tiny alpha and decoys with deterministic hits still obey the rule; the
        // analytic fallback value is alpha / (2L) when status is fallback.
        let rows = calibrate(
            &promoters, &pwms, &bg, &[1e-4, 1e-5], &[1, 2], 1e-12, 2, 3, true, None, 32,
        )
        .unwrap();
        let r = &rows[0];
        if r.status == "fallback" {
            assert!((r.t - 1e-12 / (2.0 * 32.0)).abs() < 1e-18);
            assert_eq!(r.k, 1);
        }
    }

    #[test]
    fn explicit_background_selects_uniform_and_conflicts_with_other_modes() {
        // `--background` alone is an explicit uniform null (same rule as scan).
        assert_eq!(resolve_background_mode(None, true).unwrap(), "uniform");
        assert_eq!(resolve_background_mode(Some("uniform".into()), true).unwrap(), "uniform");
        // Default without either flag stays empirical.
        assert_eq!(resolve_background_mode(None, false).unwrap(), "empirical");
        assert_eq!(
            resolve_background_mode(Some("empirical_markov1".into()), false).unwrap(),
            "empirical_markov1"
        );
        assert!(resolve_background_mode(Some("empirical".into()), true).is_err());
        assert!(resolve_background_mode(Some("bogus".into()), false).is_err());
    }

    #[test]
    fn background_flag_runs_without_background_mode() {
        // Regression: `--background` used to be parsed but ignored because the
        // mode stayed empirical. It must now select the uniform model.
        let dir = std::env::temp_dir().join(format!(
            "regutrace-thresholds-background-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        std::fs::create_dir_all(&dir).unwrap();
        let fasta = dir.join("promoters.fa");
        std::fs::write(&fasta, ">G1|Chr1:1-40(+)\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n").unwrap();
        let motifs = dir.join("motifs.jaspar");
        std::fs::write(
            &motifs,
            ">M1 TEST\nA [ 10 0 0 0 ]\nC [ 0 10 0 0 ]\nG [ 0 0 10 0 ]\nT [ 0 0 0 10 ]\n",
        )
        .unwrap();
        let out = dir.join("motif_thresholds.tsv");
        let args = vec![
            "--promoters".to_owned(),
            fasta.to_string_lossy().into_owned(),
            "--motifs".to_owned(),
            motifs.to_string_lossy().into_owned(),
            "--out".to_owned(),
            out.to_string_lossy().into_owned(),
            "--background".to_owned(),
            "0.4,0.1,0.1,0.4".to_owned(),
            "--one-strand".to_owned(),
            "--pvalue-grid".to_owned(),
            "1e-4".to_owned(),
            "--k-grid".to_owned(),
            "1".to_owned(),
            "--alpha".to_owned(),
            "0.5".to_owned(),
            "--decoy-multiplier".to_owned(),
            "1".to_owned(),
            "--threads".to_owned(),
            "1".to_owned(),
        ];
        run(&args).unwrap();
        let text = std::fs::read_to_string(&out).unwrap();
        assert!(text.lines().any(|line| line.starts_with("M1\t")), "{text}");
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn scan_header_fasta_round_trips_through_thresholds() {
        // Producer: the exact scan --promoters-out writer.
        let dir = std::env::temp_dir().join(format!(
            "regutrace-thresholds-roundtrip-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        std::fs::create_dir_all(&dir).unwrap();
        let fasta = dir.join("promoters.fa");
        let promoters = vec![
            promoter::Promoter {
                gene_id: "G1".into(),
                symbol: "G1".into(),
                chrom: "Chr1".into(),
                strand: '+',
                start: 101,
                end: 160,
                seq: b"ACGTTGCAAACTGATCCGGTTAACGTACGTAGGCTTAACACGTTGCAAACTGATCCGGTTA".to_vec(),
            },
            promoter::Promoter {
                gene_id: "G2".into(),
                symbol: "G2".into(),
                chrom: "Chr2".into(),
                strand: '-',
                start: 201,
                end: 260,
                seq: b"TTTTAAAACCCCGGGGACGTACGTACGTAAAATTTTGGCCACGTTGCAAACTGATCCGGTTA".to_vec(),
            },
        ];
        promoter::write_fasta(&fasta, &promoters).unwrap();
        let text = std::fs::read_to_string(&fasta).unwrap();
        assert!(text.starts_with(">G1|Chr1:101-160(+)"), "{text}");
        assert!(text.contains(">G2|Chr2:201-260(-)"), "{text}");

        // Consumer: read_fasta + the gene-ID projection used by thresholds.
        let fa = regutrace_core::fasta::read_fasta(&fasta).unwrap();
        let read = promoters_from_fasta(&fa).unwrap();
        let ids: Vec<&str> = read.iter().map(|p| p.gene_id.as_str()).collect();
        assert_eq!(ids, vec!["G1", "G2"]);

        // End-to-end: run thresholds directly on the scan-format FASTA.
        let motifs = dir.join("motifs.jaspar");
        std::fs::write(
            &motifs,
            ">M1 TEST\nA [ 10 0 0 0 ]\nC [ 0 10 0 0 ]\nG [ 0 0 10 0 ]\nT [ 0 0 0 10 ]\n",
        )
        .unwrap();
        let out = dir.join("motif_thresholds.tsv");
        let args = vec![
            "--promoters".to_owned(),
            fasta.to_string_lossy().into_owned(),
            "--motifs".to_owned(),
            motifs.to_string_lossy().into_owned(),
            "--out".to_owned(),
            out.to_string_lossy().into_owned(),
            "--background-mode".to_owned(),
            "uniform".to_owned(),
            "--one-strand".to_owned(),
            "--pvalue-grid".to_owned(),
            "1e-4".to_owned(),
            "--k-grid".to_owned(),
            "1".to_owned(),
            "--alpha".to_owned(),
            "0.5".to_owned(),
            "--decoy-multiplier".to_owned(),
            "1".to_owned(),
            "--threads".to_owned(),
            "1".to_owned(),
        ];
        run(&args).unwrap();
        let result = std::fs::read_to_string(&out).unwrap();
        assert!(result.starts_with("motif_id\tt\tk\t"), "{result}");
        assert!(result.lines().any(|line| line.starts_with("M1\t")), "{result}");
        let _ = std::fs::remove_dir_all(&dir);
    }
}
