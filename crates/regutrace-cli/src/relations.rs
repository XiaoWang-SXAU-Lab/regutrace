//! `regutrace relations`: finalize a schema-v3 regulatory background database
//! into the default / extended / catalogue TF-target relation tables.
//!
//! This is the single place where the default-scheme filtering rules are
//! applied (REGUTRACE-DEFAULT-SCHEME-2026-12-17): strict mapping only,
//! representative cluster members, `target_fraction <= 2%` for the default
//! layer, `<= 10%` for the extended layer, and a per-TF cap of 2,000 targets
//! by `best_p` / `n_sites` / `target_id`. The raw background database is opened
//! read-only and never modified.
//!
//! Outputs in `--out-dir`:
//! - `tf_target_relations.tsv` (default layer)
//! - `tf_target_relations.extended.tsv` (<=10% layer)
//! - `tf_target_relations.full.tsv` (optional, `--full`, uncapped raw pairs)
//! - `tf_catalogue.tsv` (all TF catalogue rows with exclusion reasons)
//! - `manifest.json` (window, alpha, policy, cap, rules version, hashes, counts)
//! - `tf_target_relations.db` (SQLite with `tf_target_relations`,
//!   `tf_target_relations_extended`, optional `tf_target_relations_full`,
//!   `tf_catalogue`, `promoter`, `meta`)

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};
use std::time::Instant;

use anyhow::{bail, Context, Result};
use rusqlite::params_from_iter;
use sha2::{Digest, Sha256};

use super::*;

pub(crate) const RELATIONS_SCHEMA: &str = "regutrace-tf-target-relations-v1";
pub(crate) const RELATIONS_MANIFEST_SCHEMA: &str = "regutrace-tf-target-relations-manifest-v1";
pub(crate) const RULES_VERSION: &str = "regutrace-default-scheme-2026-12-17";
pub(crate) const METHOD_VERSION: &str = "regutrace-relations-v1";
pub(crate) const CONFIDENCE_POLICY: &str = "site_tier=high iff best_p<=t/100 else medium; mapping_tier strict_rbh=high, calibrated=medium, exploratory=low; confidence_label=min(mapping_tier,site_tier); stat_weight=clamp(log10(t/best_p),0,4)";
pub(crate) const MAPPING_POLICY: &str = "strict_rbh_only";
pub(crate) const ORDERING: &str = "best_p ASC, n_sites DESC, target_id ASC";
pub(crate) const TARGET_SYMBOL_POLICY: &str =
    "pairs.target_symbol when non-empty, otherwise target_id (source DB stores empty target_symbol)";
pub(crate) const EXCLUDED_REASONS: [&str; 7] = [
    "overbroad",
    "broad",
    "cluster_nonrepresentative",
    "no_target",
    "no_motif",
    "ambiguous",
    "tied",
];

pub(crate) const RELATIONS_COLUMNS: [&str; 26] = [
    "tf_id",
    "tf_symbol",
    "family",
    "target_id",
    "target_symbol",
    "motif_id",
    "motif_name",
    "evidence_level",
    "mapping_status",
    "mapping_tier",
    "n_sites",
    "n_supporting_motifs",
    "best_p",
    "best_score",
    "motif_threshold_t",
    "site_tier",
    "confidence_label",
    "stat_weight",
    "target_rank",
    "truncated",
    "n_targets_before_cap",
    "target_fraction",
    "broad",
    "cluster_id",
    "is_representative",
    "method_version",
];

pub(crate) const CATALOGUE_COLUMNS: [&str; 21] = [
    "tf_id",
    "tf_symbol",
    "family",
    "identification_status",
    "source",
    "motif_status",
    "mapping_status",
    "mapping_tier",
    "motif_id",
    "motif_count",
    "target_count",
    "target_fraction",
    "broad",
    "overbroad",
    "cluster_id",
    "is_representative",
    "in_default",
    "in_extended",
    "in_full",
    "excluded_reason",
    "method_version",
];

const DEFAULT_OUTPUT: &str = "tf_target_relations.tsv";
const EXTENDED_OUTPUT: &str = "tf_target_relations.extended.tsv";
const FULL_OUTPUT: &str = "tf_target_relations.full.tsv";
const CATALOGUE_OUTPUT: &str = "tf_catalogue.tsv";
const MANIFEST_OUTPUT: &str = "manifest.json";
const DB_OUTPUT: &str = "tf_target_relations.db";

fn option_flag(opts: &HashMap<String, String>, key: &str) -> bool {
    opts.get(key).is_some_and(|v| {
        matches!(v.trim().to_ascii_lowercase().as_str(), "true" | "1" | "yes")
    })
}

/// Locate the `tf_motif_policy_config` row that belongs to a background DB.
///
/// `meta.policy` is the human label (`best@0.8` in the current runs) while the
/// config table's `policy` column stores the short family (`best`); the
/// versioned label lives in `policy_version`. The original lookup
/// (`WHERE policy = meta.policy`) therefore matched no row and silently wrote
/// `manifest.pack.policy_config = null`. Match on the exact `policy_version`
/// first, then on the exact / short policy, and report which key matched.
/// Returns `(row JSON, "matched_by=matched_value")`.
fn load_policy_config(
    conn: &Connection,
    policy: &str,
    policy_version: &str,
) -> Result<Option<(serde_json::Value, String)>> {
    if !table_exists(conn, "tf_motif_policy_config")? {
        return Ok(None);
    }
    let short = |s: &str| s.trim().split('@').next().unwrap_or("").trim().to_string();
    let p = policy.trim().to_string();
    let pv = policy_version.trim().to_string();
    let p_short = short(&p);
    let pv_short = short(&pv);
    let mut candidates: Vec<(&'static str, String)> = Vec::new();
    if !pv.is_empty() {
        candidates.push(("policy_version", pv.clone()));
    }
    if !p.is_empty() {
        candidates.push(("policy", p.clone()));
        if !p_short.is_empty() && p_short != p {
            candidates.push(("policy_prefix", p_short.clone()));
        }
    }
    if !pv_short.is_empty() && pv_short != p && pv_short != p_short {
        candidates.push(("policy_prefix_from_version", pv_short));
    }
    for (matched_by, value) in candidates {
        // The column name is one of two static strings chosen by `matched_by`,
        // never user input; the value is bound as a parameter.
        let column = if matched_by == "policy_version" {
            "policy_version"
        } else {
            "policy"
        };
        let mut stmt = conn.prepare(&format!(
            "SELECT policy, policy_version, parameters_json, source_file, source_sha256,
                    coordinate_source, coordinate_sha256, row_count
             FROM tf_motif_policy_config WHERE {column} = ?1 LIMIT 1"
        ))?;
        let mut rows = stmt.query([value.as_str()])?;
        if let Some(row) = rows.next()? {
            let parameters: String = row.get(2)?;
            let config = serde_json::json!({
                "policy": row.get::<_, String>(0)?,
                "policy_version": row.get::<_, String>(1)?,
                "parameters": serde_json::from_str::<serde_json::Value>(&parameters).unwrap_or(serde_json::Value::Null),
                "source_file": row.get::<_, String>(3)?,
                "source_sha256": row.get::<_, String>(4)?,
                "coordinate_source": row.get::<_, String>(5)?,
                "coordinate_sha256": row.get::<_, String>(6)?,
                "row_count": row.get::<_, i64>(7)?,
                "matched_by": matched_by,
                "matched_value": value,
            });
            return Ok(Some((config, format!("{matched_by}={value}"))));
        }
    }
    Ok(None)
}

fn table_exists(conn: &Connection, name: &str) -> Result<bool> {
    Ok(conn.query_row(
        "SELECT COUNT(*) FROM sqlite_master WHERE type='table' AND name=?1",
        [name],
        |r| r.get::<_, i64>(0),
    )? > 0)
}

fn read_meta(conn: &Connection, key: &str) -> Result<Option<String>> {
    let exists = conn.query_row(
        "SELECT COUNT(*) FROM sqlite_master WHERE type='table' AND name='meta'",
        [],
        |r| r.get::<_, i64>(0),
    )? > 0;
    if !exists {
        return Ok(None);
    }
    let mut stmt = conn.prepare("SELECT value FROM meta WHERE key=?1")?;
    let mut rows = stmt.query([key])?;
    if let Some(row) = rows.next()? {
        Ok(Some(row.get::<_, String>(0)?))
    } else {
        Ok(None)
    }
}

fn read_meta_or_empty(conn: &Connection, key: &str) -> Result<String> {
    Ok(read_meta(conn, key)?.unwrap_or_default())
}

fn sha256_file(path: &Path) -> Result<String> {
    let mut file = File::open(path).with_context(|| format!("open {}", path.display()))?;
    let mut hasher = Sha256::new();
    let mut buffer = [0u8; 1024 * 1024];
    loop {
        let n = std::io::Read::read(&mut file, &mut buffer)?;
        if n == 0 {
            break;
        }
        hasher.update(&buffer[..n]);
    }
    Ok(format!("{:x}", hasher.finalize()))
}

fn fmt_exp(v: f64) -> String {
    format!("{v:e}")
}

fn parse_meta_json(conn: &Connection, key: &str) -> Result<serde_json::Value> {
    match read_meta(conn, key)? {
        Some(raw) if !raw.trim().is_empty() => {
            serde_json::from_str(&raw).with_context(|| format!("parse meta.{key} JSON"))
        }
        _ => Ok(serde_json::Value::Null),
    }
}

#[derive(Clone, Debug)]
struct TfInfo {
    tf_id: String,
    family: String,
    motif_id: String,
    mapping_method: String,
    mapping_status: String,
}

#[derive(Clone, Debug)]
struct ThresholdInfo {
    t: f64,
    k: usize,
}

#[derive(Clone, Debug)]
struct TfClass {
    tf_id: String,
    tf_symbol: String,
    family: String,
    identification_status: String,
    source: String,
    motif_status: String,
    mapping_status: String,
    mapping_tier: String,
    motif_id: String,
    motif_count: i64,
    target_count: u64,
    target_fraction: f64,
    broad: bool,
    overbroad: bool,
    cluster_id: String,
    is_representative: bool,
    in_default: bool,
    in_extended: bool,
    in_full: bool,
    excluded_reason: String,
}

#[derive(Clone, Debug)]
struct RelRow {
    tf_id: String,
    tf_symbol: String,
    family: String,
    target_id: String,
    target_symbol: String,
    motif_id: String,
    motif_name: String,
    evidence_level: String,
    mapping_status: String,
    mapping_tier: String,
    n_sites: i64,
    n_supporting_motifs: i64,
    best_p: f64,
    best_score: f64,
    motif_threshold_t: f64,
    site_tier: String,
    confidence_label: String,
    stat_weight: f64,
    target_rank: i64,
    truncated: bool,
    n_targets_before_cap: i64,
    target_fraction: f64,
    broad: bool,
    cluster_id: String,
    is_representative: bool,
    method_version: String,
}

impl RelRow {
    fn fields(&self) -> [String; 26] {
        [
            self.tf_id.clone(),
            self.tf_symbol.clone(),
            self.family.clone(),
            self.target_id.clone(),
            self.target_symbol.clone(),
            self.motif_id.clone(),
            self.motif_name.clone(),
            self.evidence_level.clone(),
            self.mapping_status.clone(),
            self.mapping_tier.clone(),
            self.n_sites.to_string(),
            self.n_supporting_motifs.to_string(),
            fmt_exp(self.best_p),
            fmt_exp(self.best_score),
            fmt_exp(self.motif_threshold_t),
            self.site_tier.clone(),
            self.confidence_label.clone(),
            format!("{}", self.stat_weight),
            self.target_rank.to_string(),
            if self.truncated { "1".into() } else { "0".into() },
            self.n_targets_before_cap.to_string(),
            format!("{}", self.target_fraction),
            if self.broad { "1".into() } else { "0".into() },
            self.cluster_id.clone(),
            if self.is_representative { "1".into() } else { "0".into() },
            self.method_version.clone(),
        ]
    }
}

impl TfClass {
    fn fields(&self) -> [String; 21] {
        [
            self.tf_id.clone(),
            self.tf_symbol.clone(),
            self.family.clone(),
            self.identification_status.clone(),
            self.source.clone(),
            self.motif_status.clone(),
            self.mapping_status.clone(),
            self.mapping_tier.clone(),
            self.motif_id.clone(),
            self.motif_count.to_string(),
            self.target_count.to_string(),
            format!("{}", self.target_fraction),
            if self.broad { "1".into() } else { "0".into() },
            if self.overbroad { "1".into() } else { "0".into() },
            self.cluster_id.clone(),
            if self.is_representative { "1".into() } else { "0".into() },
            if self.in_default { "1".into() } else { "0".into() },
            if self.in_extended { "1".into() } else { "0".into() },
            if self.in_full { "1".into() } else { "0".into() },
            self.excluded_reason.clone(),
            METHOD_VERSION.to_string(),
        ]
    }
}

#[derive(Clone, Copy)]
struct Limits {
    max_fraction: f64,
    cap: usize,
    allow_broad: bool,
}

#[derive(Default, Clone)]
struct LayerStats {
    tf_count: u64,
    pair_count: u64,
    truncated_tfs: u64,
    high: u64,
    medium: u64,
    low: u64,
    site_high: u64,
    site_medium: u64,
    mapping_high: u64,
    mapping_medium: u64,
    mapping_low: u64,
    weight_zero: u64,
    weight_four: u64,
    weight_min: Option<f64>,
    weight_max: Option<f64>,
    max_target_fraction: f64,
    max_rows_per_tf: u64,
    rows_above_motif_threshold: u64,
    n_sites_below_min_sites: u64,
    violations: BTreeMap<String, u64>,
}

fn bump(map: &mut BTreeMap<String, u64>, key: &str, condition: bool) {
    if condition {
        *map.entry(key.to_string()).or_insert(0) += 1;
    }
}

impl LayerStats {
    fn observe(&mut self, row: &RelRow, cls: &TfClass, limits: Limits, min_sites: u64) {
        self.pair_count += 1;
        match row.confidence_label.as_str() {
            "high" => self.high += 1,
            "medium" => self.medium += 1,
            _ => self.low += 1,
        }
        match row.site_tier.as_str() {
            "high" => self.site_high += 1,
            "medium" => self.site_medium += 1,
            _ => {}
        }
        match row.mapping_tier.as_str() {
            "high" => self.mapping_high += 1,
            "medium" => self.mapping_medium += 1,
            _ => self.mapping_low += 1,
        }
        if row.stat_weight == 0.0 {
            self.weight_zero += 1;
        }
        if row.stat_weight >= 4.0 {
            self.weight_four += 1;
        }
        self.weight_min = Some(match self.weight_min {
            Some(v) => v.min(row.stat_weight),
            None => row.stat_weight,
        });
        self.weight_max = Some(match self.weight_max {
            Some(v) => v.max(row.stat_weight),
            None => row.stat_weight,
        });
        if row.target_fraction > self.max_target_fraction {
            self.max_target_fraction = row.target_fraction;
        }
        if row.n_sites < min_sites as i64 {
            self.n_sites_below_min_sites += 1;
        }
        if row.best_p > row.motif_threshold_t * (1.0 + 1e-9) {
            self.rows_above_motif_threshold += 1;
            bump(
                &mut self.violations,
                "best_p_above_motif_threshold",
                true,
            );
        }
        bump(
            &mut self.violations,
            "target_fraction_above_limit",
            row.target_fraction > limits.max_fraction + 1e-12,
        );
        bump(
            &mut self.violations,
            "rows_above_target_cap",
            row.target_rank > limits.cap as i64,
        );
        bump(
            &mut self.violations,
            "broad_rows",
            row.broad && !limits.allow_broad,
        );
        bump(&mut self.violations, "overbroad_rows", cls.overbroad);
        bump(
            &mut self.violations,
            "cluster_nonrepresentative_rows",
            !cls.is_representative || !row.is_representative,
        );
        bump(
            &mut self.violations,
            "non_strict_mapping_rows",
            row.mapping_tier != "high",
        );
        bump(
            &mut self.violations,
            "low_confidence_rows",
            row.confidence_label == "low",
        );
        bump(
            &mut self.violations,
            "invalid_confidence_label",
            !matches!(row.confidence_label.as_str(), "high" | "medium" | "low"),
        );
        bump(
            &mut self.violations,
            "stat_weight_out_of_range",
            !(0.0..=4.0).contains(&row.stat_weight),
        );
    }

    fn violation_names(&self) -> Vec<String> {
        self.violations
            .iter()
            .filter(|(_, v)| **v > 0)
            .map(|(k, v)| format!("{k}={v}"))
            .collect()
    }

    fn to_json(&self) -> serde_json::Value {
        serde_json::json!({
            "tf_count": self.tf_count,
            "pair_count": self.pair_count,
            "truncated_tfs": self.truncated_tfs,
            "max_rows_per_tf": self.max_rows_per_tf,
            "max_target_fraction": self.max_target_fraction,
            "confidence_label_counts": {"high": self.high, "medium": self.medium, "low": self.low},
            "site_tier_counts": {"high": self.site_high, "medium": self.site_medium},
            "mapping_tier_counts": {"high": self.mapping_high, "medium": self.mapping_medium, "low": self.mapping_low},
            "stat_weight": {
                "min": self.weight_min,
                "max": self.weight_max,
                "rows_at_zero": self.weight_zero,
                "rows_clamped_at_four": self.weight_four,
            },
            "rows_above_motif_threshold": self.rows_above_motif_threshold,
            "n_sites_below_min_sites": self.n_sites_below_min_sites,
            "violations": self.violations,
        })
    }
}

/// Normalize `tf_motif.mapping_status` / `mapping_method` into the canonical
/// status and tier. The current background stores an empty `mapping_status`
/// with `mapping_method=reciprocal_protein_similarity` for the 467 strict rows;
/// those are `strict_rbh` (tier high). Tied candidates are never strict.
fn resolve_mapping(info: &TfInfo) -> (String, String, bool) {
    let raw = info.mapping_status.trim();
    let lower = raw.to_ascii_lowercase();
    let method = info.mapping_method.trim().to_ascii_lowercase();
    if !lower.is_empty() {
        if lower.contains("strict") {
            return ("strict_rbh".into(), "high".into(), true);
        }
        if lower.contains("calibrated") {
            return ("calibrated".into(), "medium".into(), false);
        }
        if lower.contains("exploratory") {
            return ("exploratory".into(), "low".into(), false);
        }
        if lower.contains("tied") {
            return ("tied_candidate".into(), String::new(), false);
        }
        return (raw.to_string(), String::new(), false);
    }
    if method.contains("tied") {
        return ("tied_candidate".into(), String::new(), false);
    }
    if method.contains("calibrated") {
        return ("calibrated".into(), "medium".into(), false);
    }
    if method.contains("exploratory") {
        return ("exploratory".into(), "low".into(), false);
    }
    if method.contains("reciprocal_protein") || method.contains("strict") {
        return ("strict_rbh".into(), "high".into(), true);
    }
    ("unspecified".into(), String::new(), false)
}

fn tier_rank(tier: &str) -> u8 {
    match tier {
        "high" => 2,
        "medium" => 1,
        "low" => 0,
        _ => 0,
    }
}

fn confidence_label(mapping_tier: &str, site_tier: &str) -> String {
    if mapping_tier.is_empty() {
        return site_tier.to_string();
    }
    let rank = tier_rank(mapping_tier).min(tier_rank(site_tier));
    match rank {
        2 => "high".into(),
        1 => "medium".into(),
        _ => "low".into(),
    }
}

fn stat_weight(t: f64, p: f64) -> f64 {
    if p <= 0.0 {
        return 4.0;
    }
    let ratio = t / p;
    if ratio.is_finite() {
        let w = ratio.log10().clamp(0.0, 4.0);
        if w.is_nan() { 0.0 } else { w }
    } else {
        4.0
    }
}

fn load_thresholds(path: &Path) -> Result<(BTreeMap<String, ThresholdInfo>, BTreeMap<String, usize>)> {
    let text = std::fs::read_to_string(path)
        .with_context(|| format!("read thresholds {}", path.display()))?;
    let mut lines = text.lines();
    let header = lines.next().context("thresholds file is empty")?;
    let columns: Vec<&str> = header.split('\t').map(str::trim).collect();
    let find = |name: &str| columns.iter().position(|c| *c == name);
    let mi = find("motif_id").context("thresholds file lacks motif_id column")?;
    let ti = find("t").context("thresholds file lacks t column")?;
    let ki = find("k");
    let si = find("status");
    let mut map = BTreeMap::new();
    let mut status_counts: BTreeMap<String, usize> = BTreeMap::new();
    for (i, line) in lines.enumerate() {
        if line.trim().is_empty() {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() <= mi || fields.len() <= ti {
            bail!("thresholds line {} has too few columns", i + 2);
        }
        let motif = fields[mi].trim();
        if motif.is_empty() {
            bail!("thresholds line {} has an empty motif_id", i + 2);
        }
        let t: f64 = fields[ti]
            .trim()
            .parse()
            .with_context(|| format!("invalid t on thresholds line {}", i + 2))?;
        if !t.is_finite() || t <= 0.0 {
            bail!("thresholds t must be finite and > 0 (line {})", i + 2);
        }
        let k = match ki.and_then(|idx| fields.get(idx)) {
            Some(value) => value
                .trim()
                .parse::<usize>()
                .with_context(|| format!("invalid k on thresholds line {}", i + 2))?,
            None => 0,
        };
        if k == 0 {
            bail!("thresholds k must be >= 1 (line {})", i + 2);
        }
        let status = si
            .and_then(|idx| fields.get(idx))
            .map(|v| v.trim().to_string())
            .filter(|v| !v.is_empty())
            .unwrap_or_else(|| "unknown".into());
        if map.insert(motif.to_string(), ThresholdInfo { t, k }).is_some() {
            bail!("thresholds file has duplicate motif_id {motif}");
        }
        *status_counts.entry(status).or_insert(0) += 1;
    }
    if map.is_empty() {
        bail!("thresholds file has no rows: {}", path.display());
    }
    Ok((map, status_counts))
}

#[derive(Default)]
struct Warnings {
    items: Vec<String>,
}

impl Warnings {
    fn push(&mut self, message: impl Into<String>) {
        self.items.push(message.into());
    }
}

fn format_utc(secs: u64) -> String {
    let days = (secs / 86400) as i64;
    let rem = secs % 86400;
    let z = days + 719468;
    let era = if z >= 0 { z } else { z - 146096 } / 146097;
    let doe = (z - era * 146097) as u64;
    let yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;
    let mut year = yoe as i64 + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let day = doy - (153 * mp + 2) / 5 + 1;
    let month = if mp < 10 { mp + 3 } else { mp - 9 };
    if month <= 2 {
        year += 1;
    }
    format!(
        "{year:04}-{month:02}-{day:02}T{:02}:{:02}:{:02}Z",
        rem / 3600,
        (rem % 3600) / 60,
        rem % 60
    )
}

fn now_utc_rfc3339() -> String {
    let secs = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|d| d.as_secs())
        .unwrap_or(0);
    format_utc(secs)
}

fn insert_sql(table: &str, columns: usize) -> String {
    let placeholders = std::iter::repeat_n("?", columns).collect::<Vec<_>>().join(",");
    format!("INSERT INTO {table} VALUES ({placeholders})")
}

fn relations_table_sql(table: &str) -> String {
    format!(
        "CREATE TABLE {table} (
            tf_id TEXT NOT NULL,
            tf_symbol TEXT NOT NULL,
            family TEXT NOT NULL,
            target_id TEXT NOT NULL,
            target_symbol TEXT NOT NULL,
            motif_id TEXT NOT NULL,
            motif_name TEXT NOT NULL,
            evidence_level TEXT NOT NULL,
            mapping_status TEXT NOT NULL,
            mapping_tier TEXT NOT NULL,
            n_sites INTEGER NOT NULL,
            n_supporting_motifs INTEGER NOT NULL,
            best_p REAL NOT NULL,
            best_score REAL NOT NULL,
            motif_threshold_t REAL NOT NULL,
            site_tier TEXT NOT NULL,
            confidence_label TEXT NOT NULL,
            stat_weight REAL NOT NULL,
            target_rank INTEGER NOT NULL,
            truncated INTEGER NOT NULL,
            n_targets_before_cap INTEGER NOT NULL,
            target_fraction REAL NOT NULL,
            broad INTEGER NOT NULL,
            cluster_id TEXT NOT NULL,
            is_representative INTEGER NOT NULL,
            method_version TEXT NOT NULL,
            PRIMARY KEY (tf_id, target_id)
        )"
    )
}

fn catalogue_table_sql() -> String {
    "CREATE TABLE tf_catalogue (
        tf_id TEXT PRIMARY KEY,
        tf_symbol TEXT NOT NULL,
        family TEXT NOT NULL,
        identification_status TEXT NOT NULL,
        source TEXT NOT NULL,
        motif_status TEXT NOT NULL,
        mapping_status TEXT NOT NULL,
        mapping_tier TEXT NOT NULL,
        motif_id TEXT NOT NULL,
        motif_count INTEGER NOT NULL,
        target_count INTEGER NOT NULL,
        target_fraction REAL NOT NULL,
        broad INTEGER NOT NULL,
        overbroad INTEGER NOT NULL,
        cluster_id TEXT NOT NULL,
        is_representative INTEGER NOT NULL,
        in_default INTEGER NOT NULL,
        in_extended INTEGER NOT NULL,
        in_full INTEGER NOT NULL,
        excluded_reason TEXT NOT NULL,
        method_version TEXT NOT NULL
    )"
    .to_string()
}

struct TmpPaths {
    default: PathBuf,
    extended: PathBuf,
    full: PathBuf,
    catalogue: PathBuf,
    manifest: PathBuf,
    db: PathBuf,
}

impl TmpPaths {
    fn new(out_dir: &Path) -> Self {
        let default_out = out_dir.join(DEFAULT_OUTPUT);
        let extended_out = out_dir.join(EXTENDED_OUTPUT);
        let full_out = out_dir.join(FULL_OUTPUT);
        let catalogue_out = out_dir.join(CATALOGUE_OUTPUT);
        let manifest_out = out_dir.join(MANIFEST_OUTPUT);
        let db_out = out_dir.join(DB_OUTPUT);
        Self {
            default: temp_output_path(&default_out),
            extended: temp_output_path(&extended_out),
            full: temp_output_path(&full_out),
            catalogue: temp_output_path(&catalogue_out),
            manifest: temp_output_path(&manifest_out),
            db: temp_output_path(&db_out),
        }
    }
    fn cleanup(&self) {
        for path in [&self.default, &self.extended, &self.full, &self.catalogue, &self.manifest, &self.db] {
            cleanup_output_temp(path);
        }
    }
}

struct BuildRequest {
    db: PathBuf,
    thresholds: Option<PathBuf>,
    alpha: f64,
    alpha_source: &'static str,
    pack_version: Option<String>,
    promoter_upstream: usize,
    promoter_downstream: usize,
    window_source: &'static str,
    target_cap: usize,
    max_target_fraction: f64,
    extended_max_target_fraction: f64,
    overbroad_target_fraction: f64,
    overbroad_target_count: u64,
    full: bool,
    generated_at: String,
}

struct Built {
    manifest: serde_json::Value,
    summary: String,
}

fn build(req: &BuildRequest, tmp: &TmpPaths) -> Result<Built> {
    let src = Connection::open_with_flags(&req.db, OpenFlags::SQLITE_OPEN_READ_ONLY)
        .with_context(|| format!("open source DB {}", req.db.display()))?;
    let schema = read_meta_or_empty(&src, "schema_version")?;
    if schema != V3_SCHEMA {
        bail!(
            "relations requires a schema-v3 regulatory background database (meta.schema_version={V3_SCHEMA}); got {:?}",
            schema
        );
    }
    for table in [
        "pairs",
        "promoter",
        "tf_catalogue",
        "tf_motif",
        "tf_motif_selected",
        "tf_clusters",
        "tf_nonspecific",
    ] {
        if !table_exists(&src, table)? {
            bail!("source database is missing required table {table}");
        }
    }
    let meta_policy = read_meta_or_empty(&src, "policy")?;
    let meta_policy_version = read_meta_or_empty(&src, "policy_version")?;
    let meta_evidence_level = {
        let v = read_meta_or_empty(&src, "evidence_level")?;
        if v.trim().is_empty() { "D".to_string() } else { v }
    };
    let meta_window_upstream: usize = read_meta_or_empty(&src, "promoter_upstream_bp")?
        .trim()
        .parse()
        .unwrap_or(0);
    let meta_window_downstream: usize = read_meta_or_empty(&src, "promoter_downstream_bp")?
        .trim()
        .parse()
        .unwrap_or(0);
    let meta_pvalue: Option<f64> = read_meta_or_empty(&src, "pvalue")?
        .trim()
        .parse()
        .ok();
    let meta_inputs = parse_meta_json(&src, "inputs")?;
    let meta_target_admission = parse_meta_json(&src, "target_admission")?;
    let min_sites: u64 = meta_target_admission
        .get("min_sites_per_motif")
        .and_then(|v| v.as_u64())
        .unwrap_or(2);
    let mut warnings = Warnings::default();

    let n_promoters: usize = src.query_row("SELECT COUNT(*) FROM promoter", [], |r| r.get::<_, i64>(0))? as usize;
    if n_promoters == 0 {
        bail!("source database promoter table is empty; target_fraction has no denominator");
    }
    let total_pairs: usize = src.query_row("SELECT COUNT(*) FROM pairs", [], |r| r.get::<_, i64>(0))? as usize;

    // ---- thresholds -------------------------------------------------------
    let auto_thresholds = meta_target_admission
        .get("thresholds_file")
        .and_then(|v| v.as_str())
        .map(|name| req.db.parent().unwrap_or_else(|| Path::new(".")).join(name));
    let thresholds_path = req
        .thresholds
        .clone()
        .or(auto_thresholds)
        .context("missing --thresholds <motif_thresholds.tsv> (and meta.target_admission.thresholds_file is unavailable)")?;
    if !thresholds_path.exists() {
        bail!(
            "thresholds file not found: {}; pass --thresholds <motif_thresholds.tsv>",
            thresholds_path.display()
        );
    }
    let thresholds_sha = sha256_file(&thresholds_path)?;
    let (thresholds, threshold_status_counts) = load_thresholds(&thresholds_path)?;
    if let Some(n_fallback) = threshold_status_counts.get("fallback") {
        if *n_fallback > 0 {
            warnings.push(format!(
                "{n_fallback} threshold row(s) are analytic fallback rather than empirical decoy choices; see motif_thresholds status column"
            ));
        }
    }

    // ---- source metadata maps --------------------------------------------
    let mut tf_motifs: BTreeMap<String, Vec<TfInfo>> = BTreeMap::new();
    {
        let mut stmt = src.prepare(
            "SELECT tf_id, COALESCE(family,''), motif_id, COALESCE(mapping_method,''), COALESCE(mapping_status,'')
             FROM tf_motif ORDER BY tf_id, motif_id",
        )?;
        let mut rows = stmt.query([])?;
        while let Some(row) = rows.next()? {
            let info = TfInfo {
                tf_id: row.get(0)?,
                family: row.get(1)?,
                motif_id: row.get(2)?,
                mapping_method: row.get(3)?,
                mapping_status: row.get(4)?,
            };
            tf_motifs.entry(info.tf_id.clone()).or_default().push(info);
        }
    }
    let mut selected_pairs: BTreeSet<(String, String)> = BTreeSet::new();
    {
        let mut stmt = src.prepare("SELECT tf_id, motif_id FROM tf_motif_selected")?;
        let mut rows = stmt.query([])?;
        while let Some(row) = rows.next()? {
            selected_pairs.insert((row.get::<_, String>(0)?, row.get::<_, String>(1)?));
        }
    }
    // Every selected motif must have a per-motif threshold: silently falling
    // back to a fixed p is not allowed.
    let missing_thresholds: Vec<(String, String)> = selected_pairs
        .iter()
        .filter(|(_, motif)| !thresholds.contains_key(motif))
        .cloned()
        .collect();
    if !missing_thresholds.is_empty() {
        let examples = missing_thresholds
            .iter()
            .take(5)
            .map(|(tf, motif)| format!("{tf}:{motif}"))
            .collect::<Vec<_>>()
            .join(", ");
        bail!(
            "thresholds file {} has no row for {} selected motif(s) (examples: {examples}); refusing to fall back to a fixed p",
            thresholds_path.display(),
            missing_thresholds.len()
        );
    }

    let mut nonrep: BTreeMap<String, (String, bool)> = BTreeMap::new();
    {
        let mut stmt = src.prepare("SELECT cluster_id, member_tf_id, is_representative FROM tf_clusters ORDER BY cluster_id, member_tf_id")?;
        let mut rows = stmt.query([])?;
        while let Some(row) = rows.next()? {
            let cluster_id: String = row.get(0)?;
            let member: String = row.get(1)?;
            let is_rep: i64 = row.get(2)?;
            nonrep.insert(member, (cluster_id, is_rep != 0));
        }
    }
    let mut nonspecific: BTreeSet<String> = BTreeSet::new();
    {
        let mut stmt = src.prepare("SELECT tf_id FROM tf_nonspecific")?;
        let mut rows = stmt.query([])?;
        while let Some(row) = rows.next()? {
            nonspecific.insert(row.get(0)?);
        }
    }
    let mut pairs_counts: BTreeMap<String, u64> = BTreeMap::new();
    {
        let mut stmt = src.prepare("SELECT tf_id, COUNT(*) FROM pairs GROUP BY tf_id")?;
        let mut rows = stmt.query([])?;
        while let Some(row) = rows.next()? {
            pairs_counts.insert(row.get::<_, String>(0)?, row.get::<_, i64>(1)? as u64);
        }
    }

    // ---- classify all catalogue TFs --------------------------------------
    let mut classes: BTreeMap<String, TfClass> = BTreeMap::new();
    let mut catalogue_target_count_mismatches = 0usize;
    {
        let mut stmt = src.prepare(
            "SELECT tf_id, COALESCE(tf_symbol,''), COALESCE(family,''), COALESCE(identification_status,''), COALESCE(source,''), motif_count, target_count
             FROM tf_catalogue ORDER BY tf_id",
        )?;
        let mut rows = stmt.query([])?;
        while let Some(row) = rows.next()? {
            let tf_id: String = row.get(0)?;
            let tf_symbol: String = row.get(1)?;
            let family: String = row.get(2)?;
            let identification_status: String = row.get(3)?;
            let source: String = row.get(4)?;
            let motif_count: i64 = row.get(5)?;
            let cat_target_count: i64 = row.get(6)?;
            let target_count = pairs_counts.get(&tf_id).copied().unwrap_or(0);
            if cat_target_count.max(0) as u64 != target_count {
                catalogue_target_count_mismatches += 1;
            }
            let fraction = target_count as f64 / n_promoters as f64;
            let infos = tf_motifs.get(&tf_id);
            let primary: Option<&TfInfo> = infos.and_then(|list| {
                list.iter()
                    .find(|i| selected_pairs.contains(&(i.tf_id.clone(), i.motif_id.clone())))
                    .or_else(|| list.first())
            });
            let (motif_status, mapping_status, mapping_tier, motif_id, is_strict) = match primary {
                None => ("none".to_string(), String::new(), String::new(), String::new(), false),
                Some(info) => {
                    let selected = selected_pairs.contains(&(info.tf_id.clone(), info.motif_id.clone()));
                    let (status, tier, strict) = resolve_mapping(info);
                    (
                        if selected { "selected".to_string() } else if status == "tied_candidate" { "tied_candidate".to_string() } else { "unselected".to_string() },
                        status,
                        tier,
                        info.motif_id.clone(),
                        selected && strict,
                    )
                }
            };
            let overbroad = target_count > 0
                && (nonspecific.contains(&tf_id)
                    || fraction > req.overbroad_target_fraction
                    || target_count > req.overbroad_target_count);
            let broad = target_count > 0
                && fraction > req.max_target_fraction
                && fraction <= req.overbroad_target_fraction
                && !overbroad;
            let (cluster_id, is_representative) = nonrep
                .get(&tf_id)
                .map(|(id, rep)| (id.clone(), *rep))
                .unwrap_or_else(|| (String::new(), true));
            let excluded_reason = if infos.is_none() || primary.is_none() {
                if identification_status == "ambiguous" {
                    "ambiguous".to_string()
                } else {
                    "no_motif".to_string()
                }
            } else if motif_status != "selected" {
                if motif_status == "tied_candidate" { "tied".to_string() } else { "unselected_mapping".to_string() }
            } else if !is_strict {
                "non_strict_mapping".to_string()
            } else if overbroad {
                "overbroad".to_string()
            } else if !is_representative {
                "cluster_nonrepresentative".to_string()
            } else if target_count == 0 {
                "no_target".to_string()
            } else if fraction > req.max_target_fraction {
                "broad".to_string()
            } else {
                String::new()
            };
            let in_default = excluded_reason.is_empty();
            let in_extended = in_default
                || (is_strict
                    && !overbroad
                    && is_representative
                    && target_count > 0
                    && fraction <= req.extended_max_target_fraction);
            let in_full = target_count > 0;
            classes.insert(
                tf_id.clone(),
                TfClass {
                    tf_id,
                    tf_symbol,
                    family,
                    identification_status,
                    source,
                    motif_status,
                    mapping_status,
                    mapping_tier,
                    motif_id,
                    motif_count,
                    target_count,
                    target_fraction: fraction,
                    broad,
                    overbroad,
                    cluster_id,
                    is_representative,
                    in_default,
                    in_extended,
                    in_full,
                    excluded_reason,
                },
            );
        }
    }
    for tf in pairs_counts.keys() {
        if !classes.contains_key(tf) {
            bail!("pairs contains TF {tf} that is absent from tf_catalogue");
        }
    }
    if catalogue_target_count_mismatches > 0 {
        warnings.push(format!(
            "{catalogue_target_count_mismatches} tf_catalogue.target_count value(s) differ from pairs counts; relations uses recomputed pairs counts"
        ));
    }

    let mut excluded_all: BTreeMap<String, u64> = EXCLUDED_REASONS.iter().map(|k| (k.to_string(), 0u64)).collect();
    for cls in classes.values() {
        if cls.excluded_reason.is_empty() {
            continue;
        }
        *excluded_all.entry(cls.excluded_reason.clone()).or_insert(0) += 1;
    }
    let catalogue_count = classes.len() as u64;
    let cat_in_default = classes.values().filter(|c| c.in_default).count() as u64;
    let cat_in_extended = classes.values().filter(|c| c.in_extended).count() as u64;
    let cat_in_full = classes.values().filter(|c| c.in_full).count() as u64;

    // ---- open outputs ------------------------------------------------------
    let mut out_conn = Connection::open(&tmp.db)
        .with_context(|| format!("create {}", tmp.db.display()))?;
    out_conn.execute_batch("PRAGMA journal_mode=OFF; PRAGMA synchronous=OFF; PRAGMA temp_store=MEMORY;")?;
    let mut schema_sql = String::new();
    schema_sql.push_str(&relations_table_sql("tf_target_relations"));
    schema_sql.push(';');
    schema_sql.push_str(&relations_table_sql("tf_target_relations_extended"));
    schema_sql.push(';');
    if req.full {
        schema_sql.push_str(&relations_table_sql("tf_target_relations_full"));
        schema_sql.push(';');
    }
    schema_sql.push_str(&catalogue_table_sql());
    schema_sql.push(';');
    schema_sql.push_str("CREATE TABLE promoter (gene_id TEXT PRIMARY KEY);");
    schema_sql.push_str("CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT NOT NULL);");
    out_conn.execute_batch(&schema_sql)?;

    let mut def_w = BufWriter::new(File::create(&tmp.default)?);
    let mut ext_w = BufWriter::new(File::create(&tmp.extended)?);
    let mut full_w = if req.full {
        Some(BufWriter::new(File::create(&tmp.full)?))
    } else {
        None
    };
    let mut cat_w = BufWriter::new(File::create(&tmp.catalogue)?);
    writeln!(def_w, "{}", RELATIONS_COLUMNS.join("\t"))?;
    writeln!(ext_w, "{}", RELATIONS_COLUMNS.join("\t"))?;
    if let Some(w) = full_w.as_mut() {
        writeln!(w, "{}", RELATIONS_COLUMNS.join("\t"))?;
    }
    writeln!(cat_w, "{}", CATALOGUE_COLUMNS.join("\t"))?;

    let tx = out_conn.transaction()?;
    // catalogue rows first
    {
        let mut ins_cat = tx.prepare(&insert_sql("tf_catalogue", CATALOGUE_COLUMNS.len()))?;
        for cls in classes.values() {
            let fields = cls.fields();
            writeln!(cat_w, "{}", fields.join("\t"))?;
            ins_cat.execute(params_from_iter(fields.iter()))?;
        }
    }
    // promoter universe
    {
        let mut select = src.prepare("SELECT gene_id FROM promoter ORDER BY gene_id")?;
        let mut rows = select.query([])?;
        let mut insert = tx.prepare("INSERT INTO promoter VALUES (?)")?;
        while let Some(row) = rows.next()? {
            insert.execute([row.get::<_, String>(0)?])?;
        }
    }

    let mut def_stats = LayerStats::default();
    let mut ext_stats = LayerStats::default();
    let mut target_symbol_fallback_rows = 0u64;
    let mut missing_motif_name_rows = 0u64;
    let mut pair_consistency_mismatches = 0u64;
    let mut full_pair_count = 0u64;
    let mut full_tf_count = 0u64;

    let mut target_stmt = src.prepare(
        "SELECT p.target_id, COALESCE(p.target_symbol,''), p.n_motifs, p.best_p, p.best_score, p.evidence_levels,
                p.n_sites, mt.motif_id, COALESCE(mt.n_sites,0), mt.best_p, mt.best_score, COALESCE(r.motif_name,'')
         FROM pairs p
         JOIN tf_motif_selected s ON s.tf_id = p.tf_id
         JOIN motif_target mt ON mt.motif_id = s.motif_id AND mt.target_id = p.target_id
         LEFT JOIN motif_registry r ON r.motif_id = mt.motif_id
         WHERE p.tf_id = ?1
         ORDER BY p.target_id ASC, mt.best_p ASC, mt.n_sites DESC, mt.motif_id ASC",
    )?;
    let mut ins_def = tx.prepare(&insert_sql("tf_target_relations", RELATIONS_COLUMNS.len()))?;
    let mut ins_ext = tx.prepare(&insert_sql("tf_target_relations_extended", RELATIONS_COLUMNS.len()))?;
    let mut ins_full = if req.full {
        Some(tx.prepare(&insert_sql("tf_target_relations_full", RELATIONS_COLUMNS.len()))?)
    } else {
        None
    };

    let def_limits = Limits {
        max_fraction: req.max_target_fraction,
        cap: req.target_cap,
        allow_broad: false,
    };
    let ext_limits = Limits {
        max_fraction: req.extended_max_target_fraction,
        cap: req.target_cap,
        allow_broad: true,
    };

    for cls in classes.values() {
        if !cls.in_full {
            continue;
        }
        full_tf_count += 1;
        // Group joined supporting-motif rows by target. The first row per
        // target is the strongest motif (lowest best_p, then most sites, then
        // motif id), which supplies motif_id / n_sites / threshold. The other
        // rows only increase n_supporting_motifs and may raise best_score.
        let mut rels: Vec<RelRow> = Vec::new();
        {
            let mut rows = target_stmt.query([&cls.tf_id])?;
            let mut current_target = String::new();
            // pairs.n_sites is the SUM of independent sites over all
            // supporting motifs; the relation row's `n_sites` is the strongest
            // motif's count. Track the joined sum separately so a valid
            // multi-motif TF does not raise a false consistency warning.
            let mut pair_n_sites = 0i64;
            let mut joined_n_sites_sum = 0i64;
            let mut pair_n_motifs = 0i64;
            let mut pair_best_p = f64::INFINITY;
            let mut pair_best_score = f64::NEG_INFINITY;
            while let Some(row) = rows.next()? {
                let target_id: String = row.get(0)?;
                let target_symbol_raw: String = row.get(1)?;
                let n_motifs: i64 = row.get(2)?;
                let p_best_p: f64 = row.get(3)?;
                let p_best_score: f64 = row.get(4)?;
                let evidence_levels: String = row.get(5)?;
                let p_n_sites: i64 = row.get(6)?;
                let motif_id: String = row.get(7)?;
                let mt_n_sites: i64 = row.get(8)?;
                let mt_best_p: f64 = row.get(9)?;
                let mt_best_score: f64 = row.get(10)?;
                let motif_name: String = row.get(11)?;
                if target_id != current_target {
                    // finalize the previous target's consistency values into its row
                    if let Some(prev) = rels.last_mut() {
                        if prev.n_supporting_motifs != pair_n_motifs
                            || (prev.best_p - pair_best_p).abs() > 1e-30
                            || (prev.best_score - pair_best_score).abs() > 1e-9
                            || pair_n_sites != joined_n_sites_sum
                        {
                            pair_consistency_mismatches += 1;
                        }
                        prev.best_score = prev.best_score.max(pair_best_score);
                        // pairs.best_p is the minimum over supporting motifs;
                        // the strongest motif is chosen by the same key, so the
                        // two should agree; keep the strongest-motif value for
                        // tier/weight and record any discrepancy above.
                    }
                    current_target = target_id.clone();
                    pair_n_sites = p_n_sites;
                    joined_n_sites_sum = mt_n_sites;
                    pair_n_motifs = n_motifs;
                    pair_best_p = p_best_p;
                    pair_best_score = p_best_score;
                    if target_symbol_raw.trim().is_empty() {
                        target_symbol_fallback_rows += 1;
                    }
                    if motif_name.trim().is_empty() {
                        missing_motif_name_rows += 1;
                    }
                    let threshold = thresholds
                        .get(&motif_id)
                        .with_context(|| format!("thresholds file lacks motif {motif_id} used by pairs"))?;
                    let t = threshold.t;
                    let site_tier = if mt_best_p <= t / 100.0 { "high" } else { "medium" }.to_string();
                    let (mapping_status, mapping_tier) = if selected_pairs.contains(&(cls.tf_id.clone(), motif_id.clone())) {
                        let primary = tf_motifs
                            .get(&cls.tf_id)
                            .and_then(|list| list.iter().find(|i| i.motif_id == motif_id));
                        match primary {
                            Some(info) => {
                                let (s, ti, _) = resolve_mapping(info);
                                (s, ti)
                            }
                            None => (cls.mapping_status.clone(), cls.mapping_tier.clone()),
                        }
                    } else {
                        (cls.mapping_status.clone(), cls.mapping_tier.clone())
                    };
                    let family = tf_motifs
                        .get(&cls.tf_id)
                        .and_then(|list| list.iter().find(|i| i.motif_id == motif_id))
                        .map(|i| i.family.clone())
                        .filter(|f| !f.trim().is_empty())
                        .unwrap_or_else(|| cls.family.clone());
                    let evidence_level = if evidence_levels.trim().is_empty() {
                        meta_evidence_level.clone()
                    } else {
                        evidence_levels.trim().to_string()
                    };
                    rels.push(RelRow {
                        tf_id: cls.tf_id.clone(),
                        tf_symbol: if cls.tf_symbol.trim().is_empty() { cls.tf_id.clone() } else { cls.tf_symbol.clone() },
                        family,
                        target_id: target_id.clone(),
                        target_symbol: if target_symbol_raw.trim().is_empty() { target_id.clone() } else { target_symbol_raw.clone() },
                        motif_id,
                        motif_name,
                        evidence_level,
                        mapping_status,
                        mapping_tier: mapping_tier.clone(),
                        n_sites: mt_n_sites,
                        n_supporting_motifs: 1,
                        best_p: mt_best_p,
                        best_score: mt_best_score,
                        motif_threshold_t: t,
                        site_tier: site_tier.clone(),
                        confidence_label: confidence_label(&mapping_tier, &site_tier),
                        stat_weight: stat_weight(t, mt_best_p),
                        target_rank: 0,
                        truncated: false,
                        n_targets_before_cap: 0,
                        target_fraction: cls.target_fraction,
                        broad: cls.broad,
                        cluster_id: cls.cluster_id.clone(),
                        is_representative: cls.is_representative,
                        method_version: METHOD_VERSION.to_string(),
                    });
                } else if let Some(last) = rels.last_mut() {
                    last.n_supporting_motifs += 1;
                    last.best_score = last.best_score.max(mt_best_score);
                    joined_n_sites_sum += mt_n_sites;
                }
            }
            // finalize the last target's consistency values
            if let Some(last) = rels.last_mut() {
                if last.n_supporting_motifs != pair_n_motifs
                    || (last.best_p - pair_best_p).abs() > 1e-30
                    || (last.best_score - pair_best_score).abs() > 1e-9
                    || pair_n_sites != joined_n_sites_sum
                {
                    pair_consistency_mismatches += 1;
                }
                last.best_score = last.best_score.max(pair_best_score);
            }
        }
        let total = cls.target_count as usize;
        if rels.len() != total {
            bail!(
                "TF {}: pairs reports {} targets but motif_target join returned {}; run relations against a consistent background DB",
                cls.tf_id,
                total,
                rels.len()
            );
        }
        rels.sort_by(|a, b| {
            a.best_p
                .total_cmp(&b.best_p)
                .then_with(|| b.n_sites.cmp(&a.n_sites))
                .then_with(|| a.target_id.cmp(&b.target_id))
        });
        let kept = total.min(req.target_cap);
        let truncated = total > req.target_cap;
        if cls.in_default {
            def_stats.tf_count += 1;
            def_stats.max_rows_per_tf = def_stats.max_rows_per_tf.max(kept as u64);
            if truncated {
                def_stats.truncated_tfs += 1;
            }
        }
        if cls.in_extended {
            ext_stats.tf_count += 1;
            ext_stats.max_rows_per_tf = ext_stats.max_rows_per_tf.max(kept as u64);
            if truncated {
                ext_stats.truncated_tfs += 1;
            }
        }
        for (idx, rel) in rels.iter_mut().enumerate() {
            let rank = (idx + 1) as i64;
            rel.target_rank = rank;
            rel.n_targets_before_cap = total as i64;
            rel.truncated = truncated;
            let fields = rel.fields();
            if cls.in_default && idx < kept {
                writeln!(def_w, "{}", fields.join("\t"))?;
                ins_def.execute(params_from_iter(fields.iter()))?;
                def_stats.observe(rel, cls, def_limits, min_sites);
            }
            if cls.in_extended && idx < kept {
                writeln!(ext_w, "{}", fields.join("\t"))?;
                ins_ext.execute(params_from_iter(fields.iter()))?;
                ext_stats.observe(rel, cls, ext_limits, min_sites);
            }
            if let Some(ins) = ins_full.as_mut() {
                // raw layer: uncapped, broad/overbroad/cluster members kept,
                // truncated=false and n_targets_before_cap=total.
                let mut full_row = rel.clone();
                full_row.truncated = false;
                let full_fields = full_row.fields();
                if let Some(w) = full_w.as_mut() {
                    writeln!(w, "{}", full_fields.join("\t"))?;
                }
                ins.execute(params_from_iter(full_fields.iter()))?;
                full_pair_count += 1;
            }
        }
    }
    drop(ins_full);
    drop(ins_ext);
    drop(ins_def);
    drop(target_stmt);
    drop(cat_w);
    drop(full_w);
    drop(ext_w);
    drop(def_w);

    // Fail closed if a filter invariant was violated.
    for (name, stats) in [("default", &def_stats), ("extended", &ext_stats)] {
        let violations = stats.violation_names();
        if !violations.is_empty() {
            bail!("{name} layer invariant violation(s): {}", violations.join(", "));
        }
    }
    if def_stats.tf_count != cat_in_default || ext_stats.tf_count != cat_in_extended {
        bail!(
            "catalogue/layer TF count mismatch: catalogue in_default={cat_in_default}, emitted={}; in_extended={cat_in_extended}, emitted={}",
            def_stats.tf_count,
            ext_stats.tf_count
        );
    }
    if req.full && full_pair_count as usize != total_pairs {
        bail!(
            "full layer pair count {} differs from source pairs {}",
            full_pair_count,
            total_pairs
        );
    }
    if req.full && full_tf_count != cat_in_full {
        bail!("full layer TF count {full_tf_count} differs from catalogue in_full {cat_in_full}");
    }

    tx.commit()?;
    out_conn.execute_batch(
        "CREATE INDEX IF NOT EXISTS ttr_tf ON tf_target_relations(tf_id);
         CREATE INDEX IF NOT EXISTS ttr_target ON tf_target_relations(target_id);
         CREATE INDEX IF NOT EXISTS ttre_tf ON tf_target_relations_extended(tf_id);
         CREATE INDEX IF NOT EXISTS ttre_target ON tf_target_relations_extended(target_id);",
    )?;
    if req.full {
        out_conn.execute_batch(
            "CREATE INDEX IF NOT EXISTS ttrf_tf ON tf_target_relations_full(tf_id);
             CREATE INDEX IF NOT EXISTS ttrf_target ON tf_target_relations_full(target_id);",
        )?;
    }
    out_conn.execute(
        "CREATE INDEX IF NOT EXISTS tfcat_reason ON tf_catalogue(excluded_reason)",
        [],
    )?;

    // ---- manifest / meta ---------------------------------------------------
    let input_db_sha = sha256_file(&req.db)?;
    let file_desc = |final_name: &str, tmp_path: &Path, rows: Option<u64>, table: Option<&str>| -> Result<serde_json::Value> {
        let bytes = std::fs::metadata(tmp_path)?.len();
        let mut v = serde_json::json!({
            "file": final_name,
            "sha256": sha256_file(tmp_path)?,
            "bytes": bytes,
        });
        if let Some(r) = rows {
            v["rows"] = serde_json::json!(r);
        }
        if let Some(t) = table {
            v["table"] = serde_json::json!(t);
        }
        Ok(v)
    };
    let full_pair_count_for_manifest = full_pair_count;
    let mut outputs = serde_json::Map::new();
    outputs.insert(
        DEFAULT_OUTPUT.to_string(),
        file_desc(DEFAULT_OUTPUT, &tmp.default, Some(def_stats.pair_count), Some("tf_target_relations"))?,
    );
    outputs.insert(
        EXTENDED_OUTPUT.to_string(),
        file_desc(EXTENDED_OUTPUT, &tmp.extended, Some(ext_stats.pair_count), Some("tf_target_relations_extended"))?,
    );
    if req.full {
        outputs.insert(
            FULL_OUTPUT.to_string(),
            file_desc(FULL_OUTPUT, &tmp.full, Some(full_pair_count_for_manifest), Some("tf_target_relations_full"))?,
        );
    }
    outputs.insert(
        CATALOGUE_OUTPUT.to_string(),
        file_desc(CATALOGUE_OUTPUT, &tmp.catalogue, Some(catalogue_count), Some("tf_catalogue"))?,
    );
    // The DB hash cannot be known until the connection is fully closed (the
    // meta table is written after this map is built). The embedded manifest
    // copy carries a placeholder; the final manifest.json gets the real hash.
    outputs.insert(
        DB_OUTPUT.to_string(),
        serde_json::json!({
            "file": DB_OUTPUT,
            "table": "tf_target_relations.db",
            "note": "SQLite database; final sha256/bytes are recorded in manifest.json (the manifest copy embedded in meta omits its own file's self-hash)",
        }),
    );

    let counts = serde_json::json!({
        "default": {
            "tf_count": def_stats.tf_count,
            "pair_count": def_stats.pair_count,
            "truncated_tfs": def_stats.truncated_tfs,
        },
        "extended": {
            "tf_count": ext_stats.tf_count,
            "pair_count": ext_stats.pair_count,
            "truncated_tfs": ext_stats.truncated_tfs,
        },
        "full": {
            "tf_count": full_tf_count,
            "pair_count": total_pairs,
            "truncated_tfs": 0,
            "emitted": req.full,
        },
        "catalogue": {
            "tf_count": catalogue_count,
            "in_default": cat_in_default,
            "in_extended": cat_in_extended,
            "in_full": cat_in_full,
        },
    });
    let excluded_json = serde_json::to_value(&excluded_all)?;

    let has_policy_config_table = table_exists(&src, "tf_motif_policy_config")?;
    let (policy_config, policy_config_match) = match load_policy_config(
        &src,
        &meta_policy,
        &meta_policy_version,
    )? {
        Some((value, matched)) => (value, Some(matched)),
        None => (serde_json::Value::Null, None),
    };
    if policy_config.is_null() {
        if has_policy_config_table {
            warnings.push(format!(
                "tf_motif_policy_config has no row matching meta.policy={meta_policy:?} / meta.policy_version={meta_policy_version:?}; manifest.pack.policy_config is null"
            ));
        } else {
            warnings.push(
                "source DB has no tf_motif_policy_config table; manifest.pack.policy_config is null".to_string(),
            );
        }
    }
    let scan_motif_library = if table_exists(&src, "scan_config")? {
        let mut stmt = src.prepare("SELECT value FROM scan_config WHERE key='motif_library'")?;
        let mut rows = stmt.query([])?;
        rows.next()?.map(|row| row.get::<_, String>(0)).transpose()?.unwrap_or_default()
    } else {
        String::new()
    };
    let motif_library = if !scan_motif_library.is_empty() {
        scan_motif_library
    } else {
        meta_inputs
            .get("motifs")
            .and_then(|v| v.get("file"))
            .and_then(|v| v.as_str())
            .unwrap_or("")
            .to_string()
    };

    if meta_window_upstream != req.promoter_upstream || meta_window_downstream != req.promoter_downstream {
        warnings.push(format!(
            "input DB meta records promoter window {}/{} but relations was finalized with {}/{}; manifest and relations SQLite record the declared window and the raw DB was not modified",
            meta_window_upstream, meta_window_downstream, req.promoter_upstream, req.promoter_downstream
        ));
    }
    if target_symbol_fallback_rows > 0 {
        warnings.push(format!(
            "{target_symbol_fallback_rows} relation row(s) had an empty pairs.target_symbol and fell back to target_id"
        ));
    }
    if missing_motif_name_rows > 0 {
        warnings.push(format!(
            "{missing_motif_name_rows} relation row(s) had no motif_registry.motif_name"
        ));
    }
    if pair_consistency_mismatches > 0 {
        warnings.push(format!(
            "{pair_consistency_mismatches} TF-target row(s) had pairs aggregates differing from the supporting-motif join; relations uses the strongest-motif join values"
        ));
    }
    if def_stats.n_sites_below_min_sites > 0 {
        warnings.push(format!(
            "default layer contains {} row(s) with n_sites < min_sites={} (no global n_sites filter is applied; this is informational)",
            def_stats.n_sites_below_min_sites, min_sites
        ));
    }
    let k_counts: BTreeMap<String, usize> = {
        let mut m = BTreeMap::new();
        for info in thresholds.values() {
            *m.entry(info.k.to_string()).or_insert(0) += 1;
        }
        m
    };

    let meta_pairs: Vec<(&'static str, String)> = vec![
        ("schema_version", RELATIONS_SCHEMA.to_string()),
        ("manifest_schema_version", RELATIONS_MANIFEST_SCHEMA.to_string()),
        ("rules_version", RULES_VERSION.to_string()),
        ("method_version", METHOD_VERSION.to_string()),
        ("confidence_policy", CONFIDENCE_POLICY.to_string()),
        ("mapping_policy", MAPPING_POLICY.to_string()),
        ("policy", meta_policy.clone()),
        ("policy_version", meta_policy_version.clone()),
        (
            "pack_version",
            req.pack_version
                .clone()
                .unwrap_or_else(|| "unknown".to_string()),
        ),
        ("alpha", format!("{}", req.alpha)),
        ("promoter_upstream_bp", req.promoter_upstream.to_string()),
        ("promoter_downstream_bp", req.promoter_downstream.to_string()),
        ("target_cap", req.target_cap.to_string()),
        ("max_target_fraction", format!("{}", req.max_target_fraction)),
        ("extended_max_target_fraction", format!("{}", req.extended_max_target_fraction)),
        ("overbroad_target_fraction", format!("{}", req.overbroad_target_fraction)),
        ("overbroad_target_count", req.overbroad_target_count.to_string()),
        ("min_sites", min_sites.to_string()),
        ("target_fraction_denominator", n_promoters.to_string()),
        ("target_fraction_denominator_source", "COUNT(*) FROM promoter".to_string()),
        ("ordering", ORDERING.to_string()),
        ("boolean_encoding", "1/0".to_string()),
        ("target_symbol_policy", TARGET_SYMBOL_POLICY.to_string()),
        ("motif_library", motif_library.clone()),
        ("thresholds_file", thresholds_path.file_name().and_then(|n| n.to_str()).unwrap_or("").to_string()),
        ("thresholds_sha256", thresholds_sha.clone()),
        ("input_db_sha256", input_db_sha.clone()),
        ("generated_at", req.generated_at.clone()),
        ("counts", counts.to_string()),
        ("excluded", excluded_json.to_string()),
        ("target_admission", meta_target_admission.to_string()),
        ("inputs", meta_inputs.to_string()),
    ];
    {
        let mut ins_meta = out_conn.prepare("INSERT OR REPLACE INTO meta VALUES (?,?)")?;
        for (key, value) in &meta_pairs {
            ins_meta.execute(params![*key, value])?;
        }
    }

    let window_declared = serde_json::json!({
        "upstream": req.promoter_upstream,
        "downstream": req.promoter_downstream,
        "total": req.promoter_upstream + req.promoter_downstream,
        "declared_by": req.window_source,
    });
    let mut manifest = serde_json::json!({
        "schema_version": RELATIONS_MANIFEST_SCHEMA,
        "rules_version": RULES_VERSION,
        "method_version": METHOD_VERSION,
        "confidence_policy": CONFIDENCE_POLICY,
        "mapping_policy": MAPPING_POLICY,
        "generated_at": req.generated_at,
        "alpha": req.alpha,
        "alpha_source": req.alpha_source,
        "promoter_window": window_declared,
        "promoter_upstream_bp": req.promoter_upstream,
        "promoter_downstream_bp": req.promoter_downstream,
        "target_cap": req.target_cap,
        "max_target_fraction": req.max_target_fraction,
        "extended_max_target_fraction": req.extended_max_target_fraction,
        "overbroad_target_fraction": req.overbroad_target_fraction,
        "overbroad_target_count": req.overbroad_target_count,
        "min_sites": min_sites,
        "target_fraction_denominator": n_promoters,
        "target_fraction_denominator_source": "COUNT(*) FROM promoter",
        "ordering": ORDERING,
        "boolean_encoding": "1/0",
        "target_symbol_policy": TARGET_SYMBOL_POLICY,
        "motif_library": motif_library,
        "pack_version": req.pack_version,
        "pack": {
            "pack_version": req.pack_version,
            "policy": meta_policy,
            "policy_version": meta_policy_version,
            "policy_config": policy_config,
            "policy_config_match": policy_config_match,
            "motif_library": motif_library,
            "motif_library_file": meta_inputs.get("motifs").and_then(|v| v.get("file")).cloned().unwrap_or(serde_json::Value::Null),
            "motif_library_sha256": meta_inputs.get("motifs").and_then(|v| v.get("sha256")).cloned().unwrap_or(serde_json::Value::Null),
            "scan_manifest": meta_inputs.get("scan_manifest").cloned().unwrap_or(serde_json::Value::Null),
            "inputs": meta_inputs,
            "target_admission": meta_target_admission,
            "note": "pack_version is recorded from --pack-version (background DB has no pack_version column); policy_version + motif library hash identify the transfer/pack inputs",
        },
        "inputs": {
            "background_db": {
                "file": req.db.file_name().and_then(|n| n.to_str()).unwrap_or("").to_string(),
                "sha256": input_db_sha,
                "schema_version": schema,
                "pairs": total_pairs,
                "promoter_count": n_promoters,
                "tf_catalogue_rows": catalogue_count,
                "meta_window": {"upstream": meta_window_upstream, "downstream": meta_window_downstream},
                "pvalue": meta_pvalue,
                "evidence_level": meta_evidence_level,
            },
            "thresholds": {
                "file": thresholds_path.file_name().and_then(|n| n.to_str()).unwrap_or("").to_string(),
                "sha256": thresholds_sha,
                "rows": thresholds.len(),
                "status_counts": threshold_status_counts,
                "k_counts": k_counts,
                "alpha_columns": false,
                "note": "thresholds TSV has no alpha column; alpha is recorded from --alpha (default 0.05) and must match the run that produced the thresholds file",
            },
        },
        "rules": {
            "mapping": "strict only (strict_rbh = strict high; calibrated/exploratory/tied excluded from default and extended)",
            "representative_only": true,
            "default_keep": "strict AND representative AND target_fraction <= max_target_fraction",
            "extended_keep": "strict AND representative AND target_fraction <= extended_max_target_fraction AND not overbroad",
            "overbroad": "target_fraction > overbroad_target_fraction OR target_count > overbroad_target_count OR flagged tf_nonspecific",
            "broad": "max_target_fraction < target_fraction <= overbroad_target_fraction (factual flag; excluded from default by target_fraction rule)",
            "excluded_reason_priority": ["no_motif/ambiguous", "tied/unselected_mapping", "non_strict_mapping", "overbroad", "cluster_nonrepresentative", "no_target", "broad"],
            "target_cap": req.target_cap,
            "cap_scope": "per TF in default and extended; full is uncapped; truncated=1 for every kept row of a capped TF; n_targets_before_cap is the uncapped target count",
            "target_rank": "1-based rank within the TF after ordering; kept rows have target_rank 1..min(n_targets_before_cap, target_cap)",
            "n_sites": "independent site count of the strongest supporting motif (lowest motif best_p, then most sites, then motif_id); strongest motif supplies motif_id/motif_name/motif_threshold_t; n_supporting_motifs counts all selected motifs supporting the TF-target; pairs.n_sites is SUM over motifs and equals this value only for single-motif TFs (all TFs in the current policy)",
            "n_supporting_motifs": "number of selected motifs supporting the TF-target (joined from tf_motif_selected + motif_target)",
            "n_sites_filter": "NO extra global n_sites>=2 filter is applied; the default layer naturally has n_sites>=2 in the current data, while extended retains k=1 motif rows with n_sites=1",
            "mapping_status_normalization": "empty tf_motif.mapping_status with mapping_method=reciprocal_protein_similarity => strict_rbh; tied candidates => tied_candidate",
            "mapping_tier": {"strict_rbh": "high", "calibrated": "medium", "exploratory": "low"},
            "site_tier": "best_p <= t/100 => high else medium",
            "confidence_label": "min(mapping_tier, site_tier)",
            "stat_weight": "clamp(log10(t_motif / best_p), 0, 4)",
            "evidence_level": "D (predicted; source pairs.evidence_levels)",
            "target_fraction": "target_count / promoter_count (0-1 fraction; target_count from pairs before cap)",
        },
        "counts": counts,
        "excluded": excluded_json,
        "validation": {
            "default": def_stats.to_json(),
            "extended": ext_stats.to_json(),
            "pair_consistency_mismatches": pair_consistency_mismatches,
            "target_symbol_fallback_rows": target_symbol_fallback_rows,
            "missing_motif_name_rows": missing_motif_name_rows,
            "catalogue_target_count_mismatches": catalogue_target_count_mismatches,
            "catalogue_in_default": cat_in_default,
            "catalogue_in_extended": cat_in_extended,
            "catalogue_in_full": cat_in_full,
        },
        "warnings": warnings.items,
        "outputs": serde_json::Value::Object(outputs),
        "tables": {
            "sqlite": ["tf_target_relations", "tf_target_relations_extended", if req.full { "tf_target_relations_full" } else { "(full not emitted)" }, "tf_catalogue", "promoter", "meta"],
            "schema_version": RELATIONS_SCHEMA,
        },
    });

    // Store the full manifest inside the SQLite meta table as well.
    {
        let mut ins_meta = out_conn.prepare("INSERT OR REPLACE INTO meta VALUES (?,?)")?;
        ins_meta.execute(["manifest", &serde_json::to_string(&manifest)?])?;
    }
    drop(out_conn);
    // Connection is closed and journal_mode=OFF, so the DB file is final now.
    let db_bytes = std::fs::metadata(&tmp.db)?.len();
    let db_sha = sha256_file(&tmp.db)?;
    manifest["outputs"][DB_OUTPUT] = serde_json::json!({
        "file": DB_OUTPUT,
        "sha256": db_sha,
        "bytes": db_bytes,
        "table": "tf_target_relations.db",
    });

    let summary = format!(
        "default {} TFs / {} pairs ({} capped TF(s)); extended {} TFs / {} pairs ({} capped TF(s)); full {} TFs / {} pairs ({}); catalogue {} TFs",
        def_stats.tf_count,
        def_stats.pair_count,
        def_stats.truncated_tfs,
        ext_stats.tf_count,
        ext_stats.pair_count,
        ext_stats.truncated_tfs,
        full_tf_count,
        total_pairs,
        if req.full { "emitted" } else { "not emitted" },
        catalogue_count,
    );
    Ok(Built { manifest, summary })
}

pub(crate) fn run(raw: &[String]) -> Result<()> {
    let opts = parse_options_with_flags(raw, &["--full"])?;
    for key in opts.keys() {
        if !matches!(
            key.as_str(),
            "--db"
                | "--out-dir"
                | "--thresholds"
                | "--alpha"
                | "--pack-version"
                | "--promoter-upstream"
                | "--promoter-downstream"
                | "--target-cap"
                | "--max-target-fraction"
                | "--extended-max-target-fraction"
                | "--overbroad-target-fraction"
                | "--overbroad-target-count"
                | "--full"
                | "--generated-at"
        ) {
            bail!("unknown option: {key}");
        }
    }
    let db = PathBuf::from(opts.get("--db").context("missing --db")?);
    let out_dir = PathBuf::from(opts.get("--out-dir").context("missing --out-dir")?);
    if !db.is_file() {
        bail!("background DB not found: {}", db.display());
    }
    let out_db = out_dir.join(DB_OUTPUT);
    if same_path(
        &db.to_string_lossy(),
        &out_db.to_string_lossy(),
    ) {
        bail!("--out-dir must not overwrite the input background DB");
    }
    let parse_usize = |key: &str, default: usize| -> Result<usize> {
        match opts.get(key) {
            Some(v) => v.parse::<usize>().with_context(|| format!("invalid {key}")),
            None => Ok(default),
        }
    };
    let parse_f64 = |key: &str, default: f64| -> Result<f64> {
        match opts.get(key) {
            Some(v) => {
                let x: f64 = v.parse().with_context(|| format!("invalid {key}"))?;
                if !x.is_finite() || x < 0.0 {
                    bail!("{key} must be finite and non-negative");
                }
                Ok(x)
            }
            None => Ok(default),
        }
    };
    let alpha = parse_f64("--alpha", 0.05)?;
    if alpha <= 0.0 || alpha >= 1.0 {
        bail!("--alpha must be in (0, 1)");
    }
    let pack_version = opts
        .get("--pack-version")
        .map(|v| v.trim().to_string())
        .filter(|v| !v.is_empty());
    let promoter_upstream = parse_usize("--promoter-upstream", 500)?;
    let promoter_downstream = parse_usize("--promoter-downstream", 100)?;
    let window_source = if opts.contains_key("--promoter-upstream") || opts.contains_key("--promoter-downstream") {
        "cli"
    } else {
        "default"
    };
    let target_cap = parse_usize("--target-cap", 2000)?;
    if target_cap == 0 {
        bail!("--target-cap must be >= 1");
    }
    let max_target_fraction = parse_f64("--max-target-fraction", 0.02)?;
    let extended_max_target_fraction = parse_f64("--extended-max-target-fraction", 0.10)?;
    let overbroad_target_fraction = parse_f64("--overbroad-target-fraction", 0.10)?;
    if !(max_target_fraction <= extended_max_target_fraction && max_target_fraction <= overbroad_target_fraction) {
        bail!("fraction limits must satisfy max <= extended_max and max <= overbroad");
    }
    let overbroad_target_count = parse_usize("--overbroad-target-count", 10_000)? as u64;
    let full = option_flag(&opts, "--full");
    let generated_at = opts
        .get("--generated-at")
        .cloned()
        .unwrap_or_else(now_utc_rfc3339);
    fs::create_dir_all(&out_dir)
        .with_context(|| format!("create output directory {}", out_dir.display()))?;
    let req = BuildRequest {
        db,
        thresholds: opts.get("--thresholds").map(PathBuf::from),
        alpha,
        alpha_source: if opts.contains_key("--alpha") { "cli" } else { "default" },
        pack_version,
        promoter_upstream,
        promoter_downstream,
        window_source,
        target_cap,
        max_target_fraction,
        extended_max_target_fraction,
        overbroad_target_fraction,
        overbroad_target_count,
        full,
        generated_at,
    };
    let tmp = TmpPaths::new(&out_dir);
    let started = Instant::now();
    let built = match build(&req, &tmp) {
        Ok(b) => b,
        Err(e) => {
            tmp.cleanup();
            return Err(e);
        }
    };
    // Publish data files then write the manifest (last) with final timing.
    let mut manifest = built.manifest;
    manifest["runtime_seconds"] = serde_json::json!(started.elapsed().as_secs_f64());
    let manifest_bytes = serde_json::to_vec_pretty(&manifest)?;
    {
        let mut w = BufWriter::new(File::create(&tmp.manifest)?);
        w.write_all(&manifest_bytes)?;
        w.write_all(b"\n")?;
        w.flush()?;
    }
    let publish = || -> Result<()> {
        publish_temp(&tmp.default, &out_dir.join(DEFAULT_OUTPUT))?;
        publish_temp(&tmp.extended, &out_dir.join(EXTENDED_OUTPUT))?;
        if full {
            publish_temp(&tmp.full, &out_dir.join(FULL_OUTPUT))?;
        } else {
            let stale = out_dir.join(FULL_OUTPUT);
            if stale.exists() {
                let _ = fs::remove_file(&stale);
            }
        }
        publish_temp(&tmp.catalogue, &out_dir.join(CATALOGUE_OUTPUT))?;
        publish_temp(&tmp.db, &out_dir.join(DB_OUTPUT))?;
        publish_temp(&tmp.manifest, &out_dir.join(MANIFEST_OUTPUT))?;
        Ok(())
    };
    if let Err(e) = publish() {
        tmp.cleanup();
        return Err(e);
    }
    println!("relations: {}", built.summary);
    if let Some(excluded) = manifest.get("excluded").and_then(|v| v.as_object()) {
        let parts: Vec<String> = excluded
            .iter()
            .filter(|(_, v)| v.as_u64().unwrap_or(0) > 0)
            .map(|(k, v)| format!("{k}={}", v.as_u64().unwrap_or(0)))
            .collect();
        if !parts.is_empty() {
            println!("excluded: {}", parts.join(", "));
        }
    }
    if let Some(warnings) = manifest.get("warnings").and_then(|v| v.as_array()) {
        for w in warnings {
            if let Some(s) = w.as_str() {
                eprintln!("warning: {s}");
            }
        }
    }
    println!("outputs: {}", out_dir.display());
    Ok(())
}

// ---------------------------------------------------------------------------
// validate-db support for the final relations database
// ---------------------------------------------------------------------------

fn required_columns(conn: &Connection, table: &str) -> Result<Vec<String>> {
    let mut stmt = conn.prepare(&format!("PRAGMA table_info({table})"))?;
    let cols = stmt
        .query_map([], |r| r.get::<_, String>(1))?
        .collect::<std::result::Result<Vec<_>, _>>()?;
    Ok(cols)
}

fn table_count(conn: &Connection, table: &str) -> Result<i64> {
    Ok(conn.query_row(&format!("SELECT COUNT(*) FROM {table}"), [], |r| r.get(0))?)
}

fn scalar_count(conn: &Connection, sql: &str) -> Result<i64> {
    Ok(conn.query_row(sql, [], |r| r.get(0))?)
}

fn meta_required(conn: &Connection, key: &str) -> Result<String> {
    read_meta(conn, key)?.with_context(|| format!("relations DB meta is missing {key}"))
}

fn parse_meta_f64(conn: &Connection, key: &str) -> Result<f64> {
    let raw = meta_required(conn, key)?;
    raw.trim().parse::<f64>().with_context(|| format!("meta.{key} is not a number: {raw:?}"))
}

fn parse_meta_u64(conn: &Connection, key: &str) -> Result<u64> {
    let raw = meta_required(conn, key)?;
    raw.trim().parse::<u64>().with_context(|| format!("meta.{key} is not an integer: {raw:?}"))
}

fn check_relations_types(conn: &Connection, table: &str) -> Result<()> {
    let bad: i64 = conn.query_row(
        &format!(
            "SELECT COUNT(*) FROM {table} WHERE
             typeof(tf_id)<>'text' OR typeof(tf_symbol)<>'text' OR typeof(family)<>'text' OR
             typeof(target_id)<>'text' OR typeof(target_symbol)<>'text' OR typeof(motif_id)<>'text' OR
             typeof(motif_name)<>'text' OR typeof(evidence_level)<>'text' OR typeof(mapping_status)<>'text' OR
             typeof(mapping_tier)<>'text' OR typeof(n_sites)<>'integer' OR typeof(n_supporting_motifs)<>'integer' OR
             typeof(best_p) NOT IN ('integer','real') OR typeof(best_score) NOT IN ('integer','real') OR
             typeof(motif_threshold_t) NOT IN ('integer','real') OR typeof(site_tier)<>'text' OR
             typeof(confidence_label)<>'text' OR typeof(stat_weight) NOT IN ('integer','real') OR
             typeof(target_rank)<>'integer' OR typeof(truncated)<>'integer' OR
             typeof(n_targets_before_cap)<>'integer' OR typeof(target_fraction) NOT IN ('integer','real') OR
             typeof(broad)<>'integer' OR typeof(cluster_id)<>'text' OR typeof(is_representative)<>'integer' OR
             typeof(method_version)<>'text'"
        ),
        [],
        |r| r.get(0),
    )?;
    if bad != 0 {
        bail!("table {table} has {bad} row(s) with invalid column types");
    }
    Ok(())
}

fn check_layer_shape(
    conn: &Connection,
    table: &str,
    max_fraction: f64,
    cap: u64,
    allow_broad: bool,
) -> Result<i64> {
    // Row-level invariants.
    let violations: i64 = conn.query_row(
        &format!(
            "SELECT COUNT(*) FROM {table} WHERE
             target_fraction > ?1 + 1e-12 OR
             target_rank < 1 OR target_rank > ?2 OR
             n_targets_before_cap < target_rank OR
             broad = 1 AND ?3 = 0 OR
             is_representative <> 1 OR
             confidence_label NOT IN ('high','medium') OR
             mapping_status NOT IN ('strict_rbh','strict') OR
             stat_weight < -1e-12 OR stat_weight > 4.0 + 1e-12 OR
             site_tier NOT IN ('high','medium') OR
             (confidence_label = 'high' AND NOT (mapping_tier = 'high' AND site_tier = 'high')) OR
             (confidence_label = 'medium' AND NOT (mapping_tier IN ('high','medium') AND (site_tier = 'medium' OR mapping_tier = 'medium'))) OR
             best_p > motif_threshold_t * (1.0 + 1e-9)"
        ),
        rusqlite::params![max_fraction, cap as i64, if allow_broad { 1 } else { 0 }],
        |r| r.get(0),
    )?;
    if violations != 0 {
        bail!("table {table} has {violations} row(s) violating layer invariants");
    }
    // Per-TF rank/cap/truncation invariants.
    let mut stmt = conn.prepare(&format!(
        "SELECT tf_id, COUNT(*), MIN(target_rank), MAX(target_rank), MIN(truncated), MAX(truncated),
                MIN(n_targets_before_cap), MAX(n_targets_before_cap)
         FROM {table} GROUP BY tf_id"
    ))?;
    let mut rows = stmt.query([])?;
    while let Some(row) = rows.next()? {
        let tf: String = row.get(0)?;
        let n: i64 = row.get(1)?;
        let min_rank: i64 = row.get(2)?;
        let max_rank: i64 = row.get(3)?;
        let min_trunc: i64 = row.get(4)?;
        let max_trunc: i64 = row.get(5)?;
        let min_before: i64 = row.get(6)?;
        let max_before: i64 = row.get(7)?;
        if n > cap as i64 {
            bail!("table {table} TF {tf} has {n} rows, above target cap {cap}");
        }
        if min_rank != 1 || max_rank != n {
            bail!("table {table} TF {tf} has non-contiguous target_rank ({min_rank}..={max_rank} for {n} rows)");
        }
        if min_trunc != max_trunc || min_before != max_before {
            bail!("table {table} TF {tf} has inconsistent truncated/n_targets_before_cap across rows");
        }
        if max_before < n {
            bail!("table {table} TF {tf} n_targets_before_cap {max_before} < kept rows {n}");
        }
        let expected_trunc = if max_before > cap as i64 { 1 } else { 0 };
        if max_trunc != expected_trunc {
            bail!("table {table} TF {tf} truncated={max_trunc} disagrees with n_targets_before_cap={max_before} and cap={cap}");
        }
        if expected_trunc == 0 && n != max_before {
            bail!("table {table} TF {tf} is not truncated but kept rows {n} != n_targets_before_cap {max_before}");
        }
    }
    Ok(0)
}

/// Validate a final relations database (called from `validate-db`). Returns a
/// human-readable summary of layer counts.
pub(crate) fn validate_relations_db(conn: &Connection) -> Result<String> {
    let mut integrity = conn.prepare("PRAGMA integrity_check")?;
    for message in integrity.query_map([], |r| r.get::<_, String>(0))? {
        let message = message?;
        if message != "ok" {
            bail!("database integrity check failed: {message}");
        }
    }
    for table in ["tf_target_relations", "tf_target_relations_extended", "tf_catalogue", "promoter", "meta"] {
        if !table_exists(conn, table)? {
            bail!("relations database is missing required table {table}");
        }
    }
    for table in ["tf_target_relations", "tf_target_relations_extended"] {
        let cols = required_columns(conn, table)?;
        let missing: Vec<&str> = RELATIONS_COLUMNS.iter().copied().filter(|c| !cols.iter().any(|x| x == c)).collect();
        if !missing.is_empty() {
            bail!("table {table} is missing columns: {}", missing.join(", "));
        }
        check_relations_types(conn, table)?;
    }
    {
        let cols = required_columns(conn, "tf_catalogue")?;
        let missing: Vec<&str> = CATALOGUE_COLUMNS.iter().copied().filter(|c| !cols.iter().any(|x| x == c)).collect();
        if !missing.is_empty() {
            bail!("table tf_catalogue is missing columns: {}", missing.join(", "));
        }
    }
    let cap = parse_meta_u64(conn, "target_cap")?;
    let max_fraction = parse_meta_f64(conn, "max_target_fraction")?;
    let ext_max_fraction = parse_meta_f64(conn, "extended_max_target_fraction")?;
    let denominator = parse_meta_u64(conn, "target_fraction_denominator")?;
    check_layer_shape(conn, "tf_target_relations", max_fraction, cap, false)?;
    check_layer_shape(conn, "tf_target_relations_extended", ext_max_fraction, cap, true)?;

    let default_tfs = scalar_count(conn, "SELECT COUNT(DISTINCT tf_id) FROM tf_target_relations")?;
    let default_pairs = table_count(conn, "tf_target_relations")?;
    let ext_tfs = scalar_count(conn, "SELECT COUNT(DISTINCT tf_id) FROM tf_target_relations_extended")?;
    let ext_pairs = table_count(conn, "tf_target_relations_extended")?;
    let cat_count = table_count(conn, "tf_catalogue")?;
    let promoter_count = table_count(conn, "promoter")?;
    if promoter_count as u64 != denominator {
        bail!("promoter table count {promoter_count} != meta.target_fraction_denominator {denominator}");
    }
    // Default must be a subset of extended.
    let leaked: i64 = conn.query_row(
        "SELECT COUNT(*) FROM tf_target_relations d WHERE NOT EXISTS (
            SELECT 1 FROM tf_target_relations_extended e WHERE e.tf_id=d.tf_id AND e.target_id=d.target_id)",
        [],
        |r| r.get(0),
    )?;
    if leaked != 0 {
        bail!("{leaked} default row(s) are missing from the extended layer");
    }
    // Catalogue consistency with layers.
    let cat_default: i64 = conn.query_row("SELECT COUNT(*) FROM tf_catalogue WHERE in_default=1", [], |r| r.get(0))?;
    let cat_ext: i64 = conn.query_row("SELECT COUNT(*) FROM tf_catalogue WHERE in_extended=1", [], |r| r.get(0))?;
    if cat_default != default_tfs {
        bail!("catalogue in_default count {cat_default} != default TF count {default_tfs}");
    }
    if cat_ext != ext_tfs {
        bail!("catalogue in_extended count {cat_ext} != extended TF count {ext_tfs}");
    }
    let cat_bad: i64 = conn.query_row(
        "SELECT COUNT(*) FROM tf_catalogue WHERE
            (in_default=1 AND excluded_reason <> '') OR
            (in_default=0 AND excluded_reason = '') OR
            (in_default=1 AND (broad=1 OR overbroad=1 OR is_representative=0 OR in_extended=0)) OR
            (in_extended=1 AND (overbroad=1 OR is_representative=0)) OR
            (in_default=1 AND NOT EXISTS (SELECT 1 FROM tf_target_relations r WHERE r.tf_id=tf_catalogue.tf_id)) OR
            (in_default=0 AND EXISTS (SELECT 1 FROM tf_target_relations r WHERE r.tf_id=tf_catalogue.tf_id)) OR
            (in_extended=1 AND NOT EXISTS (SELECT 1 FROM tf_target_relations_extended r WHERE r.tf_id=tf_catalogue.tf_id)) OR
            (in_extended=0 AND EXISTS (SELECT 1 FROM tf_target_relations_extended r WHERE r.tf_id=tf_catalogue.tf_id))",
        [],
        |r| r.get(0),
    )?;
    if cat_bad != 0 {
        bail!("tf_catalogue has {cat_bad} row(s) inconsistent with layer membership/flags");
    }
    // Every catalogue excluded_reason is a known key (or an explicit extra).
    let mut stmt = conn.prepare("SELECT DISTINCT excluded_reason FROM tf_catalogue WHERE excluded_reason <> ''")?;
    let reasons: Vec<String> = stmt.query_map([], |r| r.get::<_, String>(0))?.collect::<std::result::Result<_, _>>()?;
    let known = ["overbroad", "broad", "cluster_nonrepresentative", "no_target", "no_motif", "ambiguous", "tied", "unselected_mapping", "non_strict_mapping"];
    for reason in &reasons {
        if !known.contains(&reason.as_str()) {
            bail!("tf_catalogue has unknown excluded_reason {reason:?}");
        }
    }
    let counts_json: Option<serde_json::Value> = match read_meta(conn, "counts")? {
        Some(raw) => serde_json::from_str::<serde_json::Value>(&raw).ok(),
        None => None,
    };
    // The audit (`--full`) layer is optional. When it is emitted, validate its
    // shape and membership too; a DB whose meta says `full.emitted=true` must
    // not silently carry a missing or inconsistent full table.
    let full_emitted = counts_json
        .as_ref()
        .and_then(|counts| counts.pointer("/full/emitted").and_then(|v| v.as_bool()))
        .unwrap_or(false);
    let full_exists = table_exists(conn, "tf_target_relations_full")?;
    if full_emitted && !full_exists {
        bail!("meta.counts.full.emitted is true but tf_target_relations_full table is missing");
    }
    if !full_emitted && full_exists {
        bail!("tf_target_relations_full exists but meta.counts.full.emitted is not true");
    }
    if full_exists {
        let cols = required_columns(conn, "tf_target_relations_full")?;
        let missing: Vec<&str> = RELATIONS_COLUMNS.iter().copied().filter(|c| !cols.iter().any(|x| x == c)).collect();
        if !missing.is_empty() {
            bail!("table tf_target_relations_full is missing columns: {}", missing.join(", "));
        }
        check_relations_types(conn, "tf_target_relations_full")?;
        let full_tfs = scalar_count(conn, "SELECT COUNT(DISTINCT tf_id) FROM tf_target_relations_full")?;
        let cat_full: i64 = scalar_count(conn, "SELECT COUNT(*) FROM tf_catalogue WHERE in_full=1")?;
        if full_tfs != cat_full {
            bail!("tf_target_relations_full TF count {full_tfs} != tf_catalogue in_full count {cat_full}");
        }
        let bad_rows: i64 = scalar_count(
            conn,
            "SELECT COUNT(*) FROM tf_target_relations_full WHERE
                truncated <> 0 OR target_rank < 1 OR n_targets_before_cap < target_rank OR
                is_representative NOT IN (0, 1) OR broad NOT IN (0, 1)",
        )?;
        if bad_rows != 0 {
            bail!("tf_target_relations_full has {bad_rows} row(s) with invalid audit-layer flags/ranks");
        }
        let mut stmt = conn.prepare(
            "SELECT tf_id, COUNT(*), MIN(target_rank), MAX(target_rank), MIN(n_targets_before_cap), MAX(n_targets_before_cap)
             FROM tf_target_relations_full GROUP BY tf_id",
        )?;
        let mut groups = stmt.query([])?;
        while let Some(row) = groups.next()? {
            let tf: String = row.get(0)?;
            let n: i64 = row.get(1)?;
            let min_rank: i64 = row.get(2)?;
            let max_rank: i64 = row.get(3)?;
            let min_before: i64 = row.get(4)?;
            let max_before: i64 = row.get(5)?;
            if min_rank != 1 || max_rank != n || min_before != n || max_before != n {
                bail!(
                    "tf_target_relations_full TF {tf} has inconsistent ranks/pre-cap counts (rows={n}, ranks={min_rank}..={max_rank}, before_cap={min_before}..={max_before})"
                );
            }
        }
        let leaked: i64 = scalar_count(
            conn,
            "SELECT COUNT(*) FROM tf_target_relations_full f WHERE NOT EXISTS (
                SELECT 1 FROM tf_catalogue c WHERE c.tf_id=f.tf_id AND c.in_full=1)",
        )?;
        if leaked != 0 {
            bail!("{leaked} full-layer TF(s) are not marked in_full in tf_catalogue");
        }
        let missing_full: i64 = scalar_count(
            conn,
            "SELECT COUNT(*) FROM tf_catalogue c WHERE c.in_full=1 AND NOT EXISTS (
                SELECT 1 FROM tf_target_relations_full f WHERE f.tf_id=c.tf_id)",
        )?;
        if missing_full != 0 {
            bail!("{missing_full} catalogue TF(s) are marked in_full but have no full-layer rows");
        }
    }
    // If meta.counts is present it must agree with the tables.
    if let Some(counts) = &counts_json {
        let expect = |path: &[&str]| -> Option<u64> {
            let mut v = counts;
            for key in path {
                v = v.get(*key)?;
            }
            v.as_u64()
        };
        for (label, actual, path) in [
            ("default.tf_count", default_tfs as u64, ["default", "tf_count"]),
            ("default.pair_count", default_pairs as u64, ["default", "pair_count"]),
            ("extended.tf_count", ext_tfs as u64, ["extended", "tf_count"]),
            ("extended.pair_count", ext_pairs as u64, ["extended", "pair_count"]),
            ("catalogue.tf_count", cat_count as u64, ["catalogue", "tf_count"]),
            ("catalogue.in_default", cat_default as u64, ["catalogue", "in_default"]),
            ("catalogue.in_extended", cat_ext as u64, ["catalogue", "in_extended"]),
            ("catalogue.in_full", scalar_count(conn, "SELECT COUNT(*) FROM tf_catalogue WHERE in_full=1")? as u64, ["catalogue", "in_full"]),
        ] {
            if let Some(expected) = expect(&path) {
                if expected != actual {
                    bail!("meta.counts.{label}={expected} disagrees with actual {actual}");
                }
            }
        }
        if full_emitted {
            let full_pairs = table_count(conn, "tf_target_relations_full")?;
            let full_tfs = scalar_count(conn, "SELECT COUNT(DISTINCT tf_id) FROM tf_target_relations_full")?;
            if let Some(expected) = expect(&["full", "pair_count"]) {
                if expected != full_pairs as u64 {
                    bail!("meta.counts.full.pair_count={expected} disagrees with tf_target_relations_full rows {full_pairs}");
                }
            }
            if let Some(expected) = expect(&["full", "tf_count"]) {
                if expected != full_tfs as u64 {
                    bail!("meta.counts.full.tf_count={expected} disagrees with tf_target_relations_full TFs {full_tfs}");
                }
            }
        }
    }
    let excluded: BTreeMap<String, i64> = {
        let mut stmt = conn.prepare("SELECT excluded_reason, COUNT(*) FROM tf_catalogue WHERE excluded_reason <> '' GROUP BY excluded_reason ORDER BY excluded_reason")?;
        let rows = stmt.query_map([], |r| Ok((r.get::<_, String>(0)?, r.get::<_, i64>(1)?)))?;
        rows.collect::<std::result::Result<_, _>>()?
    };
    let excluded_summary: Vec<String> = excluded.iter().map(|(k, v)| format!("{k}={v}")).collect();
    Ok(format!(
        "default {default_tfs} TFs / {default_pairs} pairs; extended {ext_tfs} TFs / {ext_pairs} pairs; catalogue {cat_count} TFs ({})",
        excluded_summary.join(", ")
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tmp_dir(tag: &str) -> PathBuf {
        let dir = std::env::temp_dir().join(format!(
            "regutrace-relations-{tag}-{}-{}",
            std::process::id(),
            SystemTime::now()
                .duration_since(UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        fs::create_dir_all(&dir).unwrap();
        dir
    }

    fn sv(args: &[&str]) -> Vec<String> {
        args.iter().map(|s| s.to_string()).collect()
    }

    fn thresholds_text() -> String {
        let mut text = "motif_id\tt\tk\tE_gene\tn_decoy_genes\tstatus\tic_total\n".to_string();
        for i in 1..=10 {
            text.push_str(&format!("M{i}\t1e-4\t2\t0.01\t1000\tdecoy\t10.0\n"));
        }
        text
    }

    /// Synthetic schema-v3 background with the same shape as the real DB:
    /// 200 promoters; 10 catalogue TFs covering every exclusion reason and
    /// boundary (2% exactly, 10% exactly, 10.5% overbroad, non-representative
    /// cluster member, no target, no motif, ambiguous, tied candidate).
    fn make_fixture_db(path: &Path) {
        let conn = Connection::open(path).unwrap();
        conn.execute_batch(
            "CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT NOT NULL);
             CREATE TABLE promoter (gene_id TEXT PRIMARY KEY);
             CREATE TABLE tf_catalogue (tf_id TEXT PRIMARY KEY, tf_symbol TEXT, family TEXT, identification_status TEXT, source TEXT, motif_count INTEGER, target_count INTEGER);
             CREATE TABLE tf_motif (tf_id TEXT, tf_symbol TEXT, family TEXT, motif_id TEXT, mapping_method TEXT, mapping_status TEXT);
             CREATE TABLE tf_motif_selected (tf_id TEXT, motif_id TEXT);
             CREATE TABLE tf_clusters (cluster_id TEXT, member_tf_id TEXT, is_representative INTEGER);
             CREATE TABLE tf_nonspecific (tf_id TEXT);
             CREATE TABLE motif_registry (motif_id TEXT PRIMARY KEY, motif_name TEXT, pwm_hash TEXT);
             CREATE TABLE motif_target (motif_id TEXT, target_id TEXT, n_sites INTEGER, best_p REAL, best_score REAL);
             CREATE TABLE pairs (tf_id TEXT, tf_symbol TEXT, target_id TEXT, target_symbol TEXT, n_sites INTEGER, n_motifs INTEGER, best_p REAL, best_score REAL, motifs TEXT, evidence_levels TEXT);
             CREATE TABLE scan_config (key TEXT PRIMARY KEY, value TEXT);
             CREATE TABLE tf_motif_policy_config (policy TEXT, policy_version TEXT, parameters_json TEXT,
                 source_file TEXT, source_sha256 TEXT, coordinate_source TEXT, coordinate_sha256 TEXT, row_count INTEGER);",
        )
        .unwrap();
        for i in 0..200 {
            conn.execute("INSERT INTO promoter VALUES (?)", params![format!("g{i:03}")]).unwrap();
        }
        conn.execute("INSERT INTO scan_config VALUES ('motif_library','TEST_JASPAR')", []).unwrap();
        // Mirrors the real DB: meta.policy is the `best@0.8` label while the
        // config table stores the short policy `best` plus the versioned label.
        conn.execute(
            "INSERT INTO tf_motif_policy_config VALUES ('best','best@0.8-test','{\"rule\":\"test-policy-config\"}','tf_map.tsv','deadbeef','none','',19)",
            [],
        )
        .unwrap();

        let add_tf = |id: &str,
                      family: &str,
                      motif: &str,
                      selected: bool,
                      method: &str,
                      ident: &str,
                      targets: &[(&str, f64, i64)]| {
            let motif_count: i64 = if motif.is_empty() { 0 } else { 1 };
            let target_count = targets.len() as i64;
            conn.execute(
                "INSERT INTO tf_catalogue VALUES (?,?,?,?,?,?,?)",
                params![id, id, family, ident, "test", motif_count, target_count],
            )
            .unwrap();
            if !motif.is_empty() {
                conn.execute(
                    "INSERT INTO tf_motif VALUES (?,?,?,?,?,?)",
                    params![id, id, family, motif, method, ""],
                )
                .unwrap();
                conn.execute(
                    "INSERT OR IGNORE INTO motif_registry (motif_id, motif_name) VALUES (?,?)",
                    params![motif, format!("Motif {motif}")],
                )
                .unwrap();
                if selected {
                    conn.execute("INSERT INTO tf_motif_selected VALUES (?,?)", params![id, motif]).unwrap();
                }
            }
            for (target, p, n_sites) in targets {
                let score = 10.0 + *n_sites as f64;
                conn.execute(
                    "INSERT INTO motif_target VALUES (?,?,?,?,?)",
                    params![motif, target, n_sites, p, score],
                )
                .unwrap();
                conn.execute(
                    "INSERT INTO pairs VALUES (?,?,?,?,?,?,?,?,?,?)",
                    params![id, id, target, "", n_sites, 1i64, p, score, motif, "D"],
                )
                .unwrap();
            }
        };
        let sim = "reciprocal_protein_similarity";
        let tied = "reciprocal_protein_tied_candidate";
        add_tf("T1", "MYB", "M1", true, sim, "identified", &[("g000", 1e-6, 3), ("g001", 1e-5, 2)]);
        add_tf(
            "T2",
            "bHLH",
            "M2",
            true,
            sim,
            "identified",
            &[
                ("g020", 1e-7, 2),
                ("g021", 1e-7, 3),
                ("g022", 1e-7, 3),
                ("g023", 1e-4, 2),
                ("g024", 1e-5, 2),
            ],
        );
        let t3: Vec<(String, f64, i64)> = (30..51).map(|i| (format!("g{i:03}"), 1e-5, 2)).collect();
        let t3_refs: Vec<(&str, f64, i64)> = t3.iter().map(|(t, p, n)| (t.as_str(), *p, *n)).collect();
        add_tf("T3", "ERF", "M3", true, sim, "identified", &t3_refs);
        add_tf("T4", "NAC", "M4", true, sim, "identified", &[("g060", 1e-6, 2)]);
        add_tf("T5", "WRKY", "M5", true, sim, "identified", &[]);
        add_tf("T6", "MYB", "", false, "", "identified", &[]);
        add_tf("T7", "MYB", "", false, "", "ambiguous", &[]);
        add_tf("T8", "MYB", "M8", false, tied, "identified", &[]);
        add_tf(
            "T9",
            "bZIP",
            "M9",
            true,
            sim,
            "identified",
            &[
                ("g009", 1e-9, 2),
                ("g010", 1e-4, 1),
                ("g011", 1e-6, 4),
                ("g012", 5e-5, 2),
            ],
        );
        let t10: Vec<(String, f64, i64)> = (70..90).map(|i| (format!("g{i:03}"), 1e-5, 2)).collect();
        let t10_refs: Vec<(&str, f64, i64)> = t10.iter().map(|(t, p, n)| (t.as_str(), *p, *n)).collect();
        add_tf("T10", "C2H2", "M10", true, sim, "identified", &t10_refs);
        conn.execute("INSERT INTO tf_clusters VALUES ('C0001','T1',1)", []).unwrap();
        conn.execute("INSERT INTO tf_clusters VALUES ('C0002','T9',1)", []).unwrap();
        conn.execute("INSERT INTO tf_clusters VALUES ('C0999','T4',0)", []).unwrap();
        conn.execute("INSERT INTO tf_nonspecific VALUES ('T3')", []).unwrap();
        let meta = [
            ("schema_version", V3_SCHEMA.to_string()),
            ("policy", "best@0.8".to_string()),
            ("policy_version", "best@0.8-test".to_string()),
            ("evidence_level", "D".to_string()),
            ("promoter_upstream_bp", "1000".to_string()),
            ("promoter_downstream_bp", "0".to_string()),
            ("pvalue", "0.0001".to_string()),
            (
                "target_admission",
                r#"{"min_sites_per_motif":2,"thresholds_file":"motif_thresholds.tsv","nonspecific_target_ratio":0.1}"#.to_string(),
            ),
            (
                "inputs",
                r#"{"motifs":{"file":"test.jaspar","sha256":"abc"}}"#.to_string(),
            ),
        ];
        for (key, value) in meta {
            conn.execute("INSERT INTO meta VALUES (?,?)", params![key, value]).unwrap();
        }
    }

    fn query_i64(conn: &Connection, sql: &str) -> i64 {
        conn.query_row(sql, [], |r| r.get(0)).unwrap()
    }

    #[test]
    fn synthetic_finalize_applies_all_rules_and_validates() {
        let dir = tmp_dir("synthetic");
        let db = dir.join("background.db");
        make_fixture_db(&db);
        fs::write(dir.join("motif_thresholds.tsv"), thresholds_text()).unwrap();
        let raw_before = sha256_file(&db).unwrap();
        let out = dir.join("out");
        let args = sv(&[
            "--db",
            db.to_str().unwrap(),
            "--out-dir",
            out.to_str().unwrap(),
            "--promoter-upstream",
            "500",
            "--promoter-downstream",
            "100",
            "--alpha",
            "0.05",
            "--pack-version",
            "TEST_PACK",
            "--target-cap",
            "2",
            "--full",
            "--generated-at",
            "2026-12-17T00:00:00Z",
        ]);
        run(&args).unwrap();
        // Raw DB must be byte-identical after finalize.
        assert_eq!(sha256_file(&db).unwrap(), raw_before);

        let final_db = out.join(DB_OUTPUT);
        let conn = Connection::open(&final_db).unwrap();
        assert_eq!(query_i64(&conn, "SELECT COUNT(*) FROM tf_target_relations"), 4);
        assert_eq!(query_i64(&conn, "SELECT COUNT(DISTINCT tf_id) FROM tf_target_relations"), 2);
        assert_eq!(query_i64(&conn, "SELECT COUNT(*) FROM tf_target_relations_extended"), 8);
        assert_eq!(query_i64(&conn, "SELECT COUNT(DISTINCT tf_id) FROM tf_target_relations_extended"), 4);
        assert_eq!(query_i64(&conn, "SELECT COUNT(*) FROM tf_target_relations_full"), 53);
        assert_eq!(query_i64(&conn, "SELECT COUNT(DISTINCT tf_id) FROM tf_target_relations_full"), 6);
        assert_eq!(query_i64(&conn, "SELECT COUNT(*) FROM tf_catalogue"), 10);
        assert_eq!(query_i64(&conn, "SELECT COUNT(*) FROM promoter"), 200);

        // Default layer = T1 (2 targets, not capped) + T9 (kept 2 of 4, capped).
        let t1: Vec<(String, i64, String, String, String, f64, i64)> = conn
            .prepare("SELECT target_id, target_rank, site_tier, confidence_label, mapping_status, stat_weight, truncated FROM tf_target_relations WHERE tf_id='T1' ORDER BY target_rank")
            .unwrap()
            .query_map([], |r| Ok((r.get(0)?, r.get(1)?, r.get(2)?, r.get(3)?, r.get(4)?, r.get(5)?, r.get(6)?)))
            .unwrap()
            .collect::<std::result::Result<_, _>>()
            .unwrap();
        assert_eq!(t1.len(), 2);
        assert_eq!(t1[0].0, "g000");
        assert_eq!((t1[0].2.as_str(), t1[0].3.as_str()), ("high", "high"));
        assert!((t1[0].5 - 2.0).abs() < 1e-12, "weight {}", t1[0].5);
        assert_eq!(t1[0].6, 0);
        assert_eq!(t1[1].0, "g001");
        assert_eq!((t1[1].2.as_str(), t1[1].3.as_str()), ("medium", "medium"));
        assert!((t1[1].5 - 1.0).abs() < 1e-12);
        let t9: Vec<(String, i64, String, f64, i64, i64, i64)> = conn
            .prepare("SELECT target_id, target_rank, confidence_label, stat_weight, truncated, n_targets_before_cap, n_sites FROM tf_target_relations WHERE tf_id='T9' ORDER BY target_rank")
            .unwrap()
            .query_map([], |r| Ok((r.get(0)?, r.get(1)?, r.get(2)?, r.get(3)?, r.get(4)?, r.get(5)?, r.get(6)?)))
            .unwrap()
            .collect::<std::result::Result<_, _>>()
            .unwrap();
        assert_eq!(t9.len(), 2);
        assert_eq!(t9[0].0, "g009");
        assert_eq!(t9[0].2, "high");
        assert_eq!(t9[0].3, 4.0, "weight clamp at 4");
        assert_eq!((t9[0].4, t9[0].5, t9[0].6), (1, 4, 2));
        assert_eq!(t9[1].0, "g011");
        assert_eq!(t9[1].3, 2.0);
        assert_eq!(t9[1].6, 4, "n_sites is the strongest motif's independent site count");

        // Default/extended text invariants.
        for table in ["tf_target_relations", "tf_target_relations_extended"] {
            assert_eq!(
                query_i64(&conn, &format!("SELECT COUNT(*) FROM {table} WHERE mapping_status<>'strict_rbh' OR mapping_tier<>'high' OR is_representative<>1 OR confidence_label='low' OR n_supporting_motifs<>1")),
                0,
                "{table}"
            );
        }
        assert_eq!(
            query_i64(&conn, "SELECT COUNT(*) FROM tf_target_relations WHERE broad=1 OR target_fraction>0.02"),
            0
        );
        assert_eq!(
            query_i64(&conn, "SELECT COUNT(*) FROM tf_target_relations_extended WHERE target_fraction>0.10"),
            0
        );
        assert_eq!(query_i64(&conn, "SELECT COUNT(*) FROM tf_target_relations WHERE confidence_label='high'"), 3);
        assert_eq!(query_i64(&conn, "SELECT COUNT(*) FROM tf_target_relations WHERE confidence_label='medium'"), 1);

        // Extended: cap + tie-break ordering (n_sites DESC then target_id ASC), broad flag.
        let t2: Vec<(String, i64, i64, i64, i64)> = conn
            .prepare("SELECT target_id, target_rank, broad, truncated, n_targets_before_cap FROM tf_target_relations_extended WHERE tf_id='T2' ORDER BY target_rank")
            .unwrap()
            .query_map([], |r| Ok((r.get(0)?, r.get(1)?, r.get(2)?, r.get(3)?, r.get(4)?)))
            .unwrap()
            .collect::<std::result::Result<_, _>>()
            .unwrap();
        assert_eq!(t2, vec![("g021".to_string(), 1, 1, 1, 5), ("g022".to_string(), 2, 1, 1, 5)]);
        let t10_targets: Vec<String> = conn
            .prepare("SELECT target_id FROM tf_target_relations_extended WHERE tf_id='T10' ORDER BY target_rank")
            .unwrap()
            .query_map([], |r| r.get(0))
            .unwrap()
            .collect::<std::result::Result<_, _>>()
            .unwrap();
        assert_eq!(t10_targets, vec!["g070".to_string(), "g071".to_string()]);
        assert_eq!(query_i64(&conn, "SELECT COUNT(*) FROM tf_target_relations_extended WHERE tf_id IN ('T2','T10') AND broad<>1"), 0);
        assert_eq!(query_i64(&conn, "SELECT COUNT(*) FROM tf_target_relations_extended WHERE confidence_label='high'"), 5);
        assert_eq!(query_i64(&conn, "SELECT COUNT(*) FROM tf_target_relations_extended WHERE confidence_label='medium'"), 3);
        // Full layer is uncapped, keeps broad/cluster/overbroad rows, truncated=false.
        assert_eq!(query_i64(&conn, "SELECT COUNT(*) FROM tf_target_relations_full WHERE tf_id='T9'"), 4);
        assert_eq!(query_i64(&conn, "SELECT COUNT(*) FROM tf_target_relations_full WHERE tf_id='T10'"), 20);
        assert_eq!(query_i64(&conn, "SELECT COUNT(*) FROM tf_target_relations_full WHERE tf_id IN ('T3','T4')"), 22);
        assert_eq!(query_i64(&conn, "SELECT COUNT(*) FROM tf_target_relations_full WHERE truncated<>0"), 0);
        assert_eq!(query_i64(&conn, "SELECT COUNT(*) FROM tf_target_relations_full WHERE tf_id='T9' AND target_rank=4 AND site_tier='medium' AND stat_weight=0"), 1);

        // Catalogue reasons / flags.
        let cat = |tf: &str| -> (String, String, String, i64, i64, i64, String) {
            conn.query_row(
                "SELECT motif_status, mapping_status, excluded_reason, in_default, in_extended, in_full, cluster_id FROM tf_catalogue WHERE tf_id=?1",
                [tf],
                |r| Ok((r.get(0)?, r.get(1)?, r.get(2)?, r.get(3)?, r.get(4)?, r.get(5)?, r.get(6)?)),
            )
            .unwrap()
        };
        assert_eq!(cat("T2"), ("selected".into(), "strict_rbh".into(), "broad".into(), 0, 1, 1, "".into()));
        assert_eq!(cat("T3"), ("selected".into(), "strict_rbh".into(), "overbroad".into(), 0, 0, 1, "".into()));
        assert_eq!(cat("T4"), ("selected".into(), "strict_rbh".into(), "cluster_nonrepresentative".into(), 0, 0, 1, "C0999".into()));
        assert_eq!(cat("T5"), ("selected".into(), "strict_rbh".into(), "no_target".into(), 0, 0, 0, "".into()));
        assert_eq!(cat("T6"), ("none".into(), "".into(), "no_motif".into(), 0, 0, 0, "".into()));
        assert_eq!(cat("T7"), ("none".into(), "".into(), "ambiguous".into(), 0, 0, 0, "".into()));
        assert_eq!(cat("T8"), ("tied_candidate".into(), "tied_candidate".into(), "tied".into(), 0, 0, 0, "".into()));
        assert_eq!(cat("T1"), ("selected".into(), "strict_rbh".into(), "".into(), 1, 1, 1, "C0001".into()));
        assert_eq!(cat("T9"), ("selected".into(), "strict_rbh".into(), "".into(), 1, 1, 1, "C0002".into()));
        assert_eq!(cat("T10"), ("selected".into(), "strict_rbh".into(), "broad".into(), 0, 1, 1, "".into()));
        assert_eq!(query_i64(&conn, "SELECT COUNT(*) FROM tf_catalogue WHERE overbroad=1"), 1);
        assert_eq!(query_i64(&conn, "SELECT COUNT(*) FROM tf_catalogue WHERE is_representative=0"), 1);
        assert_eq!(query_i64(&conn, "SELECT COUNT(*) FROM tf_catalogue WHERE target_count<>0 AND in_default=0 AND in_extended=1"), 2);

        // Manifest: window, alpha, counts, hashes, warnings.
        let manifest: serde_json::Value = serde_json::from_str(&fs::read_to_string(out.join(MANIFEST_OUTPUT)).unwrap()).unwrap();
        assert_eq!(manifest["promoter_upstream_bp"], 500);
        assert_eq!(manifest["promoter_downstream_bp"], 100);
        assert_eq!(manifest["alpha"], 0.05);
        assert_eq!(manifest["pack"]["pack_version"], "TEST_PACK");
        assert_eq!(manifest["pack_version"], "TEST_PACK");
        // The config table row is found by versioned label even though
        // meta.policy is `best@0.8` and the table's policy column is `best`.
        assert_eq!(manifest["pack"]["policy_config"]["policy"], "best");
        assert_eq!(manifest["pack"]["policy_config"]["policy_version"], "best@0.8-test");
        assert_eq!(manifest["pack"]["policy_config"]["parameters"]["rule"], "test-policy-config");
        assert_eq!(manifest["pack"]["policy_config"]["row_count"], 19);
        assert_eq!(manifest["pack"]["policy_config"]["matched_by"], "policy_version");
        assert_eq!(manifest["pack"]["policy_config_match"], "policy_version=best@0.8-test");
        assert_eq!(manifest["target_cap"], 2);
        assert_eq!(manifest["counts"]["default"]["tf_count"], 2);
        assert_eq!(manifest["counts"]["default"]["pair_count"], 4);
        assert_eq!(manifest["counts"]["extended"]["tf_count"], 4);
        assert_eq!(manifest["counts"]["extended"]["pair_count"], 8);
        assert_eq!(manifest["counts"]["extended"]["truncated_tfs"], 3);
        assert_eq!(manifest["counts"]["full"]["tf_count"], 6);
        assert_eq!(manifest["counts"]["full"]["pair_count"], 53);
        assert_eq!(manifest["excluded"]["overbroad"], 1);
        assert_eq!(manifest["excluded"]["broad"], 2);
        assert_eq!(manifest["excluded"]["cluster_nonrepresentative"], 1);
        assert_eq!(manifest["excluded"]["no_target"], 1);
        assert_eq!(manifest["excluded"]["no_motif"], 1);
        assert_eq!(manifest["excluded"]["ambiguous"], 1);
        assert_eq!(manifest["excluded"]["tied"], 1);
        let warnings = manifest["warnings"].to_string();
        assert!(warnings.contains("1000/0"), "{warnings}");
        assert!(warnings.contains("500/100"), "{warnings}");
        for name in [DEFAULT_OUTPUT, EXTENDED_OUTPUT, FULL_OUTPUT, CATALOGUE_OUTPUT, DB_OUTPUT] {
            let entry = &manifest["outputs"][name];
            assert_eq!(entry["file"], name, "manifest file name for {name}");
            let actual_bytes = fs::metadata(out.join(name)).unwrap().len();
            assert_eq!(entry["bytes"].as_u64().unwrap(), actual_bytes, "manifest bytes for {name}");
            assert_eq!(entry["sha256"].as_str().unwrap(), sha256_file(&out.join(name)).unwrap(), "manifest sha for {name}");
        }
        // Reloading the embedded manifest copy must parse and agree on counts.
        let embedded: serde_json::Value = serde_json::from_str(&read_meta(&conn, "manifest").unwrap().unwrap()).unwrap();
        assert_eq!(embedded["counts"]["default"]["pair_count"], 4);
        assert_eq!(read_meta(&conn, "promoter_upstream_bp").unwrap().as_deref(), Some("500"));
        assert_eq!(read_meta(&conn, "promoter_downstream_bp").unwrap().as_deref(), Some("100"));
        assert_eq!(read_meta(&conn, "alpha").unwrap().as_deref(), Some("0.05"));
        assert_eq!(read_meta(&conn, "pack_version").unwrap().as_deref(), Some("TEST_PACK"));
        assert_eq!(read_meta(&conn, "schema_version").unwrap().as_deref(), Some(RELATIONS_SCHEMA));
        drop(conn);

        // validate-db accepts the final relations DB.
        crate::cmd_validate_db(&sv(&["--db", final_db.to_str().unwrap()])).unwrap();
        // ...and rejects an inconsistent audit/full layer.
        let tampered = dir.join("tampered_full.db");
        fs::copy(&final_db, &tampered).unwrap();
        {
            let c = Connection::open(&tampered).unwrap();
            c.execute(
                "UPDATE tf_target_relations_full SET target_rank=999 WHERE tf_id='T9' AND target_rank=1",
                [],
            )
            .unwrap();
        }
        let err = crate::cmd_validate_db(&sv(&["--db", tampered.to_str().unwrap()]))
            .unwrap_err()
            .to_string();
        assert!(err.contains("tf_target_relations_full"), "{err}");

        // Determinism: same input + same --generated-at -> identical TSVs and
        // manifest (timing is the only varying field).
        let out2 = dir.join("out2");
        let mut args2 = args.clone();
        let pos = args2.iter().position(|a| a == "--out-dir").unwrap();
        args2[pos + 1] = out2.to_str().unwrap().to_string();
        run(&args2).unwrap();
        for name in [DEFAULT_OUTPUT, EXTENDED_OUTPUT, FULL_OUTPUT, CATALOGUE_OUTPUT] {
            assert_eq!(
                fs::read(out.join(name)).unwrap(),
                fs::read(out2.join(name)).unwrap(),
                "deterministic {name}"
            );
        }
        let mut m1: serde_json::Value = serde_json::from_str(&fs::read_to_string(out.join(MANIFEST_OUTPUT)).unwrap()).unwrap();
        let mut m2: serde_json::Value = serde_json::from_str(&fs::read_to_string(out2.join(MANIFEST_OUTPUT)).unwrap()).unwrap();
        m1.as_object_mut().unwrap().remove("runtime_seconds");
        m2.as_object_mut().unwrap().remove("runtime_seconds");
        assert_eq!(m1, m2, "manifest deterministic apart from runtime_seconds");
        // DB row content deterministic too.
        for table in ["tf_target_relations", "tf_target_relations_extended", "tf_target_relations_full", "tf_catalogue"] {
            let dump = |p: &Path| -> Vec<Vec<String>> {
                let c = Connection::open(p).unwrap();
                let mut stmt = c.prepare(&format!("SELECT * FROM {table}")).unwrap();
                let n = stmt.column_count();
                let rows = stmt
                    .query_map([], |r| {
                        (0..n).map(|i| Ok(format!("{:?}", r.get::<_, rusqlite::types::Value>(i)?))).collect::<std::result::Result<Vec<_>, rusqlite::Error>>()
                    })
                    .unwrap();
                rows.collect::<std::result::Result<Vec<_>, _>>().unwrap()
            };
            assert_eq!(dump(&final_db), dump(&out2.join(DB_OUTPUT)), "deterministic DB table {table}");
        }

        // Missing threshold for a selected motif is a hard error (no fixed-p fallback).
        let bad_th = dir.join("bad_thresholds.tsv");
        let bad_text: String = thresholds_text().lines().filter(|l| !l.starts_with("M1\t")).collect::<Vec<_>>().join("\n") + "\n";
        fs::write(&bad_th, bad_text).unwrap();
        let bad_out = dir.join("bad_out");
        let bad_args = sv(&[
            "--db",
            db.to_str().unwrap(),
            "--out-dir",
            bad_out.to_str().unwrap(),
            "--thresholds",
            bad_th.to_str().unwrap(),
            "--promoter-upstream",
            "500",
            "--promoter-downstream",
            "100",
            "--target-cap",
            "2",
        ]);
        let err = run(&bad_args).unwrap_err().to_string();
        assert!(err.contains("selected motif"), "{err}");
        assert!(!bad_out.join(DEFAULT_OUTPUT).exists(), "no partial default TSV on failure");
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn multi_motif_tf_uses_strongest_motif_sites_and_counts_all_support() {
        let dir = tmp_dir("multi-motif");
        let db = dir.join("multi.db");
        let conn = Connection::open(&db).unwrap();
        conn.execute_batch(
            "CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT NOT NULL);
             CREATE TABLE promoter (gene_id TEXT PRIMARY KEY);
             CREATE TABLE tf_catalogue (tf_id TEXT PRIMARY KEY, tf_symbol TEXT, family TEXT, identification_status TEXT, source TEXT, motif_count INTEGER, target_count INTEGER);
             CREATE TABLE tf_motif (tf_id TEXT, tf_symbol TEXT, family TEXT, motif_id TEXT, mapping_method TEXT, mapping_status TEXT);
             CREATE TABLE tf_motif_selected (tf_id TEXT, motif_id TEXT);
             CREATE TABLE tf_clusters (cluster_id TEXT, member_tf_id TEXT, is_representative INTEGER);
             CREATE TABLE tf_nonspecific (tf_id TEXT);
             CREATE TABLE motif_registry (motif_id TEXT PRIMARY KEY, motif_name TEXT, pwm_hash TEXT);
             CREATE TABLE motif_target (motif_id TEXT, target_id TEXT, n_sites INTEGER, best_p REAL, best_score REAL);
             CREATE TABLE pairs (tf_id TEXT, tf_symbol TEXT, target_id TEXT, target_symbol TEXT, n_sites INTEGER, n_motifs INTEGER, best_p REAL, best_score REAL, motifs TEXT, evidence_levels TEXT);
             CREATE TABLE scan_config (key TEXT PRIMARY KEY, value TEXT);",
        )
        .unwrap();
        for i in 0..200 {
            conn.execute("INSERT INTO promoter VALUES (?)", params![format!("g{i:03}")]).unwrap();
        }
        conn.execute("INSERT INTO scan_config VALUES ('motif_library','MULTI_TEST')", []).unwrap();
        conn.execute("INSERT INTO tf_catalogue VALUES ('X','X','MYB','identified','test',2,3)", []).unwrap();
        for motif in ["M1", "M2"] {
            conn.execute(
                "INSERT INTO tf_motif VALUES ('X','X','MYB',?,'reciprocal_protein_similarity','')",
                params![motif],
            )
            .unwrap();
            conn.execute("INSERT INTO tf_motif_selected VALUES ('X',?)", params![motif]).unwrap();
            conn.execute(
                "INSERT INTO motif_registry (motif_id, motif_name) VALUES (?,?)",
                params![motif, format!("Motif {motif}")],
            )
            .unwrap();
        }
        // (motif, target, n_sites, best_p, best_score): strongest motif by
        // best_p, then n_sites DESC, then motif_id ASC.
        let targets = [
            ("g000", [("M1", 5, 2e-7, 10.0), ("M2", 9, 1e-7, 20.0)]),
            ("g001", [("M1", 4, 1e-7, 15.0), ("M2", 2, 1e-7, 12.0)]),
            ("g002", [("M1", 3, 5e-6, 8.0), ("M2", 3, 5e-6, 9.0)]),
        ];
        for (target, ms) in targets {
            let sum_sites: i64 = ms.iter().map(|(_, n, _, _)| *n).sum();
            let best_p = ms.iter().map(|(_, _, p, _)| *p).fold(f64::INFINITY, f64::min);
            let best_score = ms.iter().map(|(_, _, _, s)| *s).fold(f64::NEG_INFINITY, f64::max);
            for (motif, n_sites, p, score) in ms {
                conn.execute(
                    "INSERT INTO motif_target VALUES (?,?,?,?,?)",
                    params![motif, target, n_sites, p, score],
                )
                .unwrap();
            }
            conn.execute(
                "INSERT INTO pairs VALUES ('X','X',?,'',?,2,?,?,'M1,M2','D')",
                params![target, sum_sites, best_p, best_score],
            )
            .unwrap();
        }
        for (k, v) in [
            ("schema_version", V3_SCHEMA.to_string()),
            ("policy", "best@0.8".to_string()),
            ("policy_version", "best@0.8-multi".to_string()),
            ("evidence_level", "D".to_string()),
            ("promoter_upstream_bp", "500".to_string()),
            ("promoter_downstream_bp", "100".to_string()),
            (
                "target_admission",
                r#"{"min_sites_per_motif":2,"thresholds_file":"motif_thresholds.tsv"}"#.to_string(),
            ),
        ] {
            conn.execute("INSERT INTO meta VALUES (?,?)", params![k, v]).unwrap();
        }
        drop(conn);
        fs::write(
            dir.join("motif_thresholds.tsv"),
            "motif_id\tt\tk\tE_gene\tn_decoy_genes\tstatus\tic_total\n\
             M1\t1e-3\t2\t0.01\t1000\tdecoy\t10.0\n\
             M2\t1e-4\t2\t0.01\t1000\tdecoy\t10.0\n",
        )
        .unwrap();
        let out = dir.join("out");
        run(&sv(&[
            "--db",
            db.to_str().unwrap(),
            "--out-dir",
            out.to_str().unwrap(),
            "--promoter-upstream",
            "500",
            "--promoter-downstream",
            "100",
        ]))
        .unwrap();
        let manifest: serde_json::Value =
            serde_json::from_str(&fs::read_to_string(out.join(MANIFEST_OUTPUT)).unwrap()).unwrap();
        // Correct multi-motif rows must not raise a consistency warning: pairs
        // n_sites is the sum over supporting motifs while the relation row's
        // n_sites is the strongest motif's count.
        assert_eq!(manifest["validation"]["pair_consistency_mismatches"], 0);
        assert_eq!(manifest["counts"]["default"]["pair_count"], 3);
        let conn = Connection::open(out.join(DB_OUTPUT)).unwrap();
        let rows: Vec<(String, String, i64, i64, f64, f64, String, String, f64, f64, i64)> = conn
            .prepare(
                "SELECT target_id, motif_id, n_sites, n_supporting_motifs, best_p, motif_threshold_t,
                        site_tier, confidence_label, stat_weight, best_score, target_rank
                 FROM tf_target_relations ORDER BY target_rank",
            )
            .unwrap()
            .query_map([], |r| {
                Ok((
                    r.get(0)?, r.get(1)?, r.get(2)?, r.get(3)?, r.get(4)?, r.get(5)?,
                    r.get(6)?, r.get(7)?, r.get(8)?, r.get(9)?, r.get(10)?,
                ))
            })
            .unwrap()
            .collect::<std::result::Result<_, _>>()
            .unwrap();
        assert_eq!(rows.len(), 3);
        // g000: M2 wins on best_p; n_sites=9 (not the sum 14), 2 supporting motifs.
        assert_eq!(
            (rows[0].0.as_str(), rows[0].1.as_str(), rows[0].2, rows[0].3),
            ("g000", "M2", 9, 2)
        );
        assert!((rows[0].4 - 1e-7).abs() < 1e-30);
        assert!((rows[0].8 - 3.0).abs() < 1e-12, "weight {}", rows[0].8);
        assert!((rows[0].9 - 20.0).abs() < 1e-12);
        // g001: same best_p; M1 wins on n_sites 4 > 2; t=1e-3 -> weight clamps at 4.
        assert_eq!(
            (rows[1].0.as_str(), rows[1].1.as_str(), rows[1].2, rows[1].3),
            ("g001", "M1", 4, 2)
        );
        assert!((rows[1].8 - 4.0).abs() < 1e-12, "weight {}", rows[1].8);
        assert!((rows[1].9 - 15.0).abs() < 1e-12);
        // g002: same best_p and same n_sites; motif_id ASC picks M1.
        assert_eq!(
            (rows[2].0.as_str(), rows[2].1.as_str(), rows[2].2, rows[2].3),
            ("g002", "M1", 3, 2)
        );
        assert!((rows[2].8 - (200.0_f64).log10()).abs() < 1e-12);
        assert!((rows[2].9 - 9.0).abs() < 1e-12);
        assert!(rows.iter().all(|r| r.10 >= 1));
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn module_prior_reads_final_layers_and_omits_unenforced_min_sites() {
        let dir = tmp_dir("module-prior");
        let db = dir.join("background.db");
        make_fixture_db(&db);
        fs::write(dir.join("motif_thresholds.tsv"), thresholds_text()).unwrap();
        let out = dir.join("out");
        run(&sv(&[
            "--db",
            db.to_str().unwrap(),
            "--out-dir",
            out.to_str().unwrap(),
            "--promoter-upstream",
            "500",
            "--promoter-downstream",
            "100",
            "--target-cap",
            "2",
        ]))
        .unwrap();
        let final_db = out.join(DB_OUTPUT);
        let targets = dir.join("targets.txt");
        fs::write(&targets, "g000\ng001\ng009\ng010\ng011\ng030\n").unwrap();
        let universe = dir.join("universe.txt");
        fs::write(&universe, (0..100).map(|i| format!("g{i:03}\n")).collect::<String>()).unwrap();
        let mp = |name: &str, extra: &[&str]| -> Result<serde_json::Value> {
            let path = dir.join(name);
            let mut args = sv(&[
                "--db",
                final_db.to_str().unwrap(),
                "--targets",
                targets.to_str().unwrap(),
                "--universe",
                universe.to_str().unwrap(),
                "--out",
                path.to_str().unwrap(),
            ]);
            args.extend(extra.iter().map(|s| s.to_string()));
            crate::module_prior::run(&args)?;
            Ok(serde_json::from_str(&fs::read_to_string(&path).unwrap()).unwrap())
        };

        // Default prior: only tf_target_relations; the 2% layer keeps T1/T9.
        let v = mp("mp-default.json", &["--require-relations"]).unwrap();
        assert_eq!(v["prior_layer"], "default");
        assert_eq!(v["include_extended"], false);
        assert_eq!(v["layer"]["key"], "default");
        assert_eq!(v["layer"]["min_sites"], 2, "default enforces the 2-site admission rule");
        assert_eq!(v["layer"]["tf_count"], 2);
        assert_eq!(v["layer"]["pair_count"], 4);
        assert_eq!(v["layer"]["target_cap"], 2);
        assert_eq!(v["layer"]["max_target_fraction"], 0.02);
        assert_eq!(v["layer"]["promoter_upstream"], 500);
        assert_eq!(v["layer"]["promoter_downstream"], 100);
        assert_eq!(v["layer"]["target_fraction_denominator"], 200);
        assert_eq!(v["layer_counts"]["default"]["tf_count"], 2);
        assert_eq!(v["layer_counts"]["extended"]["tf_count"], 4);
        assert_eq!(v["excluded"]["in_default"], 2);
        assert_eq!(v["excluded"]["in_extended"], 4);
        assert_eq!(v["excluded"]["broad"], 2);
        assert_eq!(v["excluded"]["overbroad"], 1);
        assert_eq!(v["catalogue_available"], true);
        assert_eq!(v["catalogue_tf_count"], 10);
        let rows = v["rows"].as_array().unwrap();
        assert_eq!(rows.len(), 2);
        let t1 = rows.iter().find(|r| r["tf_id"] == "T1").unwrap();
        assert_eq!(t1["module_targets"], 2);
        assert_eq!(t1["truncated"], false);
        assert_eq!(t1["n_targets_before_cap"], 2);
        let t9 = rows.iter().find(|r| r["tf_id"] == "T9").unwrap();
        assert_eq!(t9["module_targets"], 2);
        assert_eq!(t9["truncated"], true);
        assert_eq!(t9["n_targets_before_cap"], 4);
        assert_eq!(t9["n_sites"], 2);
        assert_eq!(t9["confidence_label"], "high");
        let edges = v["edges"].as_array().unwrap();
        assert_eq!(edges.len(), 4, "edges are restricted to the selected layer and module");
        assert_eq!(v["edges_truncated"], false);
        assert!(edges.iter().all(|e| e["target_id"].as_str().unwrap().starts_with('g')));

        // Extended layer: reads only tf_target_relations_extended. It keeps
        // n_sites=1 rows (T9 g010), so it must NOT advertise the default-only
        // ">= 2 sites" rule via layer.min_sites.
        let ext = mp("mp-extended.json", &["--require-relations", "--include-extended"]).unwrap();
        assert_eq!(ext["prior_layer"], "extended");
        assert_eq!(ext["include_extended"], true);
        assert_eq!(ext["layer"]["key"], "extended");
        assert_eq!(ext["layer"]["max_target_fraction"], 0.1);
        assert!(ext["layer"]["min_sites"].is_null(), "extended does not enforce min_sites=2");
        assert_eq!(ext["layer"]["tf_count"], 4);
        assert_eq!(ext["layer"]["pair_count"], 8);
        assert_eq!(ext["rows"].as_array().unwrap().len(), 2);
        let ext_json = ext["rows"].as_array().unwrap().iter().find(|r| r["tf_id"] == "T9").unwrap();
        assert_eq!(ext_json["module_targets"], 2);

        // Raw pairs are rejected unless the caller explicitly opts into legacy
        // audit; the explicit opt-in is labelled prior_layer=legacy and never
        // carries final-layer metadata.
        let rejected = dir.join("mp-raw-rejected.json");
        let err = crate::module_prior::run(&sv(&[
            "--db",
            db.to_str().unwrap(),
            "--targets",
            targets.to_str().unwrap(),
            "--universe",
            universe.to_str().unwrap(),
            "--out",
            rejected.to_str().unwrap(),
            "--require-relations",
        ]))
        .unwrap_err()
        .to_string();
        assert!(err.contains("raw pairs are not an accepted default prior"), "{err}");
        assert!(!rejected.exists(), "rejected query must not publish an output file");

        let legacy_out = dir.join("mp-legacy.json");
        crate::module_prior::run(&sv(&[
            "--db",
            db.to_str().unwrap(),
            "--targets",
            targets.to_str().unwrap(),
            "--universe",
            universe.to_str().unwrap(),
            "--out",
            legacy_out.to_str().unwrap(),
        ]))
        .unwrap();
        let legacy: serde_json::Value =
            serde_json::from_str(&fs::read_to_string(&legacy_out).unwrap()).unwrap();
        assert_eq!(legacy["prior_layer"], "legacy");
        assert!(legacy["layer"].is_null());
        assert!(legacy["excluded"].is_null());
        assert!(legacy["edges"].is_null());
        assert_eq!(legacy["catalogue_available"], false);
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn policy_config_lookup_prefers_version_then_short_policy() {
        let conn = Connection::open_in_memory().unwrap();
        conn.execute_batch(
            "CREATE TABLE tf_motif_policy_config (policy TEXT, policy_version TEXT, parameters_json TEXT,
                source_file TEXT, source_sha256 TEXT, coordinate_source TEXT, coordinate_sha256 TEXT, row_count INTEGER);
             INSERT INTO tf_motif_policy_config VALUES
                ('best','best@0.8-run','{\"rule\":\"run\"}','tf_map.tsv','abc','none','',7);",
        )
        .unwrap();
        // Exact version wins.
        let (value, matched) = load_policy_config(&conn, "best@0.8", "best@0.8-run").unwrap().unwrap();
        assert_eq!(matched, "policy_version=best@0.8-run");
        assert_eq!(value["parameters"]["rule"], "run");
        assert_eq!(value["matched_by"], "policy_version");

        // Regression: meta.policy=`best@0.8` vs config.policy=`best` used to
        // return None. A stale/missing meta.policy_version must fall back to
        // the short policy family derived from the `@` label.
        let (value, matched) = load_policy_config(&conn, "best@0.8", "stale-version").unwrap().unwrap();
        assert_eq!(matched, "policy_prefix=best");
        assert_eq!(value["matched_by"], "policy_prefix");
        assert_eq!(value["policy"], "best");
        assert_eq!(value["row_count"], 7);

        // Meta policy absent: derive the family from the versioned label.
        let (_, matched) = load_policy_config(&conn, "", "best@0.8-run").unwrap().unwrap();
        assert_eq!(matched, "policy_version=best@0.8-run");
        let (_, matched) = load_policy_config(&conn, "", "best@0.9-run").unwrap().unwrap();
        assert_eq!(matched, "policy_prefix_from_version=best");

        // No match at all is reported as None (caller adds a warning), never a
        // silently fabricated row.
        assert!(load_policy_config(&conn, "other@0.8", "other@0.8-run").unwrap().is_none());
    }

    /// Real-data acceptance. Opt-in so normal `cargo test` stays fast:
    ///   $env:REGUTRACE_ACCEPTANCE_DB = "<background_best08_alpha005.db>"
    ///   cargo test --release acceptance_real_500_100_counts -- --nocapture
    #[test]
    fn acceptance_real_500_100_counts() {
        let Ok(db) = std::env::var("REGUTRACE_ACCEPTANCE_DB") else {
            return;
        };
        let db = PathBuf::from(db);
        if !db.is_file() {
            eprintln!("REGUTRACE_ACCEPTANCE_DB does not exist: {}", db.display());
            return;
        }
        let thresholds = std::env::var("REGUTRACE_ACCEPTANCE_THRESHOLDS")
            .map(PathBuf::from)
            .unwrap_or_else(|_| db.parent().unwrap().join("motif_thresholds_alpha005.tsv"));
        let out = std::env::var("REGUTRACE_ACCEPTANCE_OUT")
            .map(PathBuf::from)
            .unwrap_or_else(|_| std::env::temp_dir().join(format!("regutrace-acceptance-{}", std::process::id())));
        let raw_before = sha256_file(&db).unwrap();
        let args = sv(&[
            "--db",
            db.to_str().unwrap(),
            "--out-dir",
            out.to_str().unwrap(),
            "--thresholds",
            thresholds.to_str().unwrap(),
            "--promoter-upstream",
            "500",
            "--promoter-downstream",
            "100",
            "--alpha",
            "0.05",
            "--pack-version",
            "plant-jaspar-2024-rbh",
            "--full",
            "--generated-at",
            "2026-12-17T00:00:00Z",
        ]);
        run(&args).unwrap();
        assert_eq!(sha256_file(&db).unwrap(), raw_before, "raw background DB must not be modified");
        let final_db = out.join(DB_OUTPUT);
        let conn = Connection::open(&final_db).unwrap();
        assert_eq!(query_i64(&conn, "SELECT COUNT(*) FROM tf_target_relations"), 237_311);
        assert_eq!(query_i64(&conn, "SELECT COUNT(DISTINCT tf_id) FROM tf_target_relations"), 260);
        assert_eq!(query_i64(&conn, "SELECT COUNT(*) FROM tf_target_relations_extended"), 447_311);
        assert_eq!(query_i64(&conn, "SELECT COUNT(DISTINCT tf_id) FROM tf_target_relations_extended"), 365);
        assert_eq!(query_i64(&conn, "SELECT COUNT(*) FROM tf_target_relations_full"), 1_030_168);
        assert_eq!(query_i64(&conn, "SELECT COUNT(DISTINCT tf_id) FROM tf_target_relations_full"), 411);
        assert_eq!(query_i64(&conn, "SELECT COUNT(*) FROM tf_catalogue"), 6_028);
        assert_eq!(query_i64(&conn, "SELECT COUNT(*) FROM promoter"), 101_040);
        assert_eq!(query_i64(&conn, "SELECT COUNT(*) FROM tf_target_relations WHERE confidence_label='high'"), 7_204);
        assert_eq!(query_i64(&conn, "SELECT COUNT(*) FROM tf_target_relations WHERE confidence_label='medium'"), 230_107);
        assert_eq!(query_i64(&conn, "SELECT COUNT(*) FROM tf_target_relations WHERE truncated=1"), 4_000);
        assert_eq!(query_i64(&conn, "SELECT COUNT(DISTINCT tf_id) FROM tf_target_relations WHERE truncated=1"), 2);
        assert_eq!(query_i64(&conn, "SELECT COUNT(DISTINCT tf_id) FROM tf_target_relations_extended WHERE truncated=1"), 107);
        assert_eq!(query_i64(&conn, "SELECT COUNT(*) FROM tf_target_relations WHERE broad=1 OR is_representative=0 OR target_fraction>0.02 OR mapping_status<>'strict_rbh' OR confidence_label='low'"), 0);
        assert_eq!(query_i64(&conn, "SELECT COUNT(*) FROM tf_target_relations_extended WHERE is_representative=0 OR target_fraction>0.10 OR mapping_status<>'strict_rbh' OR confidence_label='low'"), 0);
        assert_eq!(query_i64(&conn, "SELECT COUNT(*) FROM tf_target_relations WHERE n_sites<2"), 0);
        assert_eq!(query_i64(&conn, "SELECT COUNT(*) FROM tf_target_relations_extended WHERE n_sites<2"), 27_491);
        let excluded: Vec<(String, i64)> = conn
            .prepare("SELECT excluded_reason, COUNT(*) FROM tf_catalogue WHERE excluded_reason<>'' GROUP BY excluded_reason ORDER BY excluded_reason")
            .unwrap()
            .query_map([], |r| Ok((r.get(0)?, r.get(1)?)))
            .unwrap()
            .collect::<std::result::Result<_, _>>()
            .unwrap();
        assert_eq!(
            excluded,
            vec![
                ("ambiguous".to_string(), 191),
                ("broad".to_string(), 105),
                ("cluster_nonrepresentative".to_string(), 25),
                ("no_motif".to_string(), 5_301),
                ("no_target".to_string(), 56),
                ("overbroad".to_string(), 21),
                ("tied".to_string(), 69),
            ]
        );
        drop(conn);
        crate::cmd_validate_db(&sv(&["--db", final_db.to_str().unwrap()])).unwrap();
    }
}
