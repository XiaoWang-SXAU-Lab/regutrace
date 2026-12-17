//! Module candidate enrichment, restricted to network genes with scanned promoters.
//!
//! Three prior modes are supported:
//! - the final relations database (`tf_target_relations` / `tf_target_relations_extended`),
//!   read only when that table exists (or required with `--require-relations`);
//!   enrichment is computed against the selected layer, never against raw `pairs`;
//! - a marked PlantRegMap external prior (`plantregmap_pairs` with schema
//!   `regutrace-plantregmap-prior-v1`), returned as `prior_layer: plantregmap`
//!   with enrichment against the network universe only (no confidence/site fields);
//! - the legacy raw background `pairs` table, only when the relations tables are
//!   absent and `--require-relations` was not passed (explicit legacy/audit use).
use std::collections::{BTreeMap, BTreeSet};

use super::*;

const EDGE_LIMIT: usize = 50_000;

#[derive(serde::Serialize)]
struct Row {
    tf_id: String,
    tf_symbol: String,
    family: String,
    module_targets: u64,
    background_targets: u64,
    n_sites: i64,
    best_p: Option<f64>,
    evidence_levels: String,
    expected_targets: Option<f64>,
    fold_enrichment: Option<f64>,
    enrichment_p: Option<f64>,
    fdr: Option<f64>,
    mapping_statuses: Vec<String>,
    motif_group: String,
    shared_group_tfs: usize,
    tf_in_network: bool,
    #[serde(skip_serializing_if = "Option::is_none")]
    motif_id: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    motif_name: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    best_score: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    motif_threshold_t: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    mapping_status: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    mapping_tier: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    site_tier: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    confidence_label: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    stat_weight: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    n_supporting_motifs: Option<i64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    target_fraction: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    truncated: Option<bool>,
    #[serde(skip_serializing_if = "Option::is_none")]
    n_targets_before_cap: Option<i64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    broad: Option<bool>,
    #[serde(skip_serializing_if = "Option::is_none")]
    cluster_id: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    is_representative: Option<bool>,
    #[serde(skip_serializing_if = "Option::is_none")]
    excluded_reason: Option<String>,
}

#[derive(serde::Serialize)]
struct Layer {
    key: String,
    tf_count: i64,
    pair_count: i64,
    promoter_upstream: Option<i64>,
    promoter_downstream: Option<i64>,
    alpha: Option<f64>,
    max_target_fraction: Option<f64>,
    target_cap: Option<i64>,
    min_sites: Option<i64>,
    mapping_policy: String,
    rules_version: String,
    method_version: String,
    confidence_policy: String,
    target_fraction_denominator: Option<i64>,
}

#[derive(serde::Serialize)]
struct LayerCount {
    tf_count: i64,
    pair_count: i64,
}

#[derive(serde::Serialize)]
struct Edge {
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
    site_tier: String,
    confidence_label: String,
    stat_weight: f64,
    n_sites: i64,
    n_supporting_motifs: i64,
    best_p: f64,
    best_score: f64,
    motif_threshold_t: f64,
    target_fraction: f64,
    truncated: bool,
    n_targets_before_cap: i64,
    target_rank: i64,
}

fn ids(path: &str) -> Result<BTreeSet<String>> {
    Ok(std::fs::read_to_string(path)?
        .lines()
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(str::to_string)
        .collect())
}

fn has_table(conn: &Connection, table: &str) -> bool {
    conn.query_row(
        "SELECT COUNT(*) FROM sqlite_master WHERE type='table' AND name=?1",
        [table],
        |r| r.get::<_, i64>(0),
    )
    .unwrap_or(0)
        > 0
}

fn write_json(out: &str, result: &serde_json::Value) -> Result<()> {
    let tmp = temp_output_path(Path::new(out));
    let write_result = (|| -> Result<()> {
        std::fs::write(&tmp, serde_json::to_vec(result)?)?;
        publish_temp(&tmp, Path::new(out))
    })();
    if write_result.is_err() {
        cleanup_output_temp(&tmp);
    }
    write_result
}

pub(crate) fn run(args: &[String]) -> Result<()> {
    let opts = parse_options_with_flags(args, &["--include-extended", "--require-relations"])?;
    for key in opts.keys() {
        if !matches!(
            key.as_str(),
            "--db" | "--targets" | "--universe" | "--out" | "--include-extended" | "--require-relations"
        ) {
            bail!("unknown option: {key}");
        }
    }
    let flag = |key: &str| -> bool {
        opts.get(key).is_some_and(|v| {
            matches!(v.trim().to_ascii_lowercase().as_str(), "true" | "1" | "yes")
        })
    };
    let include_extended = flag("--include-extended");
    let require_relations = flag("--require-relations");
    let db = opts.get("--db").context("missing --db")?;
    let target_path = opts.get("--targets").context("missing --targets")?;
    let universe_path = opts.get("--universe").context("missing --universe")?;
    let out = opts.get("--out").context("missing --out")?;
    if [db, target_path, universe_path].iter().any(|p| same_path(p, out)) {
        bail!("output must differ from inputs");
    }
    let requested = ids(target_path)?;
    let universe = ids(universe_path)?;
    if requested.is_empty() || universe.is_empty() || !requested.is_subset(&universe) {
        bail!("module must be a nonempty subset of the network universe");
    }
    let conn = Connection::open_with_flags(db, OpenFlags::SQLITE_OPEN_READ_ONLY)?;
    let is_plantregmap = meta_value(&conn, "schema_version")?.as_deref()
        == Some(super::plantregmap::SCHEMA);
    if is_plantregmap {
        if has_table(&conn, "tf_target_relations") {
            bail!("database contains both a PlantRegMap prior and ReguTrace final relations tables; refusing an ambiguous prior");
        }
        return run_plantregmap(&conn, &requested, &universe, out, include_extended);
    }
    let has_relations = has_table(&conn, "tf_target_relations");
    if has_relations {
        if include_extended && !has_table(&conn, "tf_target_relations_extended") {
            bail!(
                "database has tf_target_relations but no tf_target_relations_extended table; cannot serve --include-extended"
            );
        }
        run_relations(&conn, &opts, &requested, &universe, out, include_extended)
    } else {
        if require_relations {
            bail!(
                "database {db} has no tf_target_relations table: raw pairs are not an accepted default prior; import final tf_target_relations.db (default table tf_target_relations) instead"
            );
        }
        if include_extended {
            bail!(
                "database {db} has no tf_target_relations table; the extended prior layer requires the final relations database (tf_target_relations / tf_target_relations_extended)"
            );
        }
        run_legacy(&conn, &opts, &requested, &universe, out)
    }
}


fn normalize_plantregmap_evidence(raw: &str) -> String {
    let mut tokens: BTreeSet<String> = BTreeSet::new();
    for token in raw.split(',') {
        let token = token.trim();
        if !token.is_empty() {
            tokens.insert(token.to_string());
        }
    }
    tokens.into_iter().collect::<Vec<_>>().join(",")
}

/// PlantRegMap external prior: a separate prior_layer, never the ReguTrace
/// final-relations default. It has TF-target pairs and evidence categories
/// only (no sites / motif threshold / confidence / stat_weight). Enrichment
/// uses the current network gene universe because PlantRegMap provides no
/// scanned-promoter table to intersect against.
fn run_plantregmap(
    conn: &Connection,
    requested: &BTreeSet<String>,
    universe: &BTreeSet<String>,
    out: &str,
    include_extended: bool,
) -> Result<()> {
    if include_extended {
        bail!("PlantRegMap prior has no extended layer: --include-extended is only available for ReguTrace final relations databases");
    }
    let (n_total, n_module) = setup_universe(conn, requested, universe, false)?;
    let mut stmt = conn.prepare(
        "SELECT p.tf_id,
                COUNT(DISTINCT p.target_id),
                COUNT(DISTINCT m.id),
                GROUP_CONCAT(DISTINCT p.evidence),
                GROUP_CONCAT(DISTINCT CASE WHEN m.id IS NOT NULL THEN p.evidence END)
           FROM plantregmap_pairs p
           JOIN network_ids u ON u.id = p.target_id
           LEFT JOIN module_ids m ON m.id = p.target_id
          GROUP BY p.tf_id
          ORDER BY p.tf_id",
    )?;
    let mut rows: Vec<Row> = Vec::new();
    for record in stmt.query_map([], |r| {
        Ok((
            r.get::<_, String>(0)?,
            r.get::<_, i64>(1)? as u64,
            r.get::<_, i64>(2)? as u64,
            r.get::<_, Option<String>>(3)?,
            r.get::<_, Option<String>>(4)?,
        ))
    })? {
        let (id, k_total, k_module, _ev_all, ev_module) = record?;
        if k_total == 0 {
            continue;
        }
        let expected = n_module as f64 * k_total as f64 / n_total as f64;
        let fold = k_module as f64 / expected;
        let p = enrich::hypergeometric_sf(k_module, n_module, k_total, n_total);
        let evidence = normalize_plantregmap_evidence(ev_module.as_deref().unwrap_or(""));
        rows.push(Row {
            tf_in_network: universe.contains(&id),
            tf_id: id,
            tf_symbol: String::new(),
            family: String::new(),
            module_targets: k_module,
            background_targets: k_total,
            n_sites: 0,
            best_p: None,
            evidence_levels: evidence,
            expected_targets: Some(expected),
            fold_enrichment: Some(fold),
            enrichment_p: Some(p),
            fdr: None,
            mapping_statuses: Vec::new(),
            motif_group: String::new(),
            shared_group_tfs: 1,
            motif_id: None,
            motif_name: None,
            best_score: None,
            motif_threshold_t: None,
            mapping_status: None,
            mapping_tier: None,
            site_tier: None,
            confidence_label: None,
            stat_weight: None,
            n_supporting_motifs: None,
            target_fraction: None,
            truncated: None,
            n_targets_before_cap: None,
            broad: None,
            cluster_id: None,
            is_representative: None,
            excluded_reason: None,
        });
    }
    let tested_tfs = rows.len();
    let q = enrich::bh_qvalues(
        &rows.iter().map(|r| r.enrichment_p.unwrap_or(1.0)).collect::<Vec<_>>(),
    );
    for (row, q) in rows.iter_mut().zip(q) {
        row.fdr = Some(q);
    }
    rows.sort_by(|a, b| {
        a.fdr
            .partial_cmp(&b.fdr)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| {
                b.fold_enrichment
                    .partial_cmp(&a.fold_enrichment)
                    .unwrap_or(std::cmp::Ordering::Equal)
            })
            .then(a.tf_id.cmp(&b.tf_id))
    });
    rows.retain(|r| r.module_targets > 0);

    let covered: i64 = conn.query_row(
        "SELECT COUNT(DISTINCT p.target_id) FROM plantregmap_pairs p JOIN module_ids m ON m.id = p.target_id",
        [],
        |r| r.get(0),
    )?;
    let tf_count = meta_value(conn, "n_tfs")?.and_then(|v| v.parse::<i64>().ok()).unwrap_or(0);
    let pair_count = meta_value(conn, "n_pairs")?.and_then(|v| v.parse::<i64>().ok()).unwrap_or(0);
    let layer = Layer {
        key: "plantregmap".to_string(),
        tf_count,
        pair_count,
        promoter_upstream: None,
        promoter_downstream: None,
        alpha: None,
        max_target_fraction: None,
        target_cap: None,
        min_sites: None,
        mapping_policy: "PlantRegMap external prediction (evidence tags only; no ReguTrace mapping policy)".to_string(),
        rules_version: "plantregmap-regulation-merged-v1".to_string(),
        method_version: "PlantRegMap regulation_merged (external source)".to_string(),
        confidence_policy: "not applicable: PlantRegMap evidence tags are not calibrated confidence".to_string(),
        target_fraction_denominator: None,
    };
    let provenance = collect_provenance(
        conn,
        &[
            "schema_version",
            "format",
            "source",
            "species",
            "evidence_types",
            "n_pairs",
            "n_tfs",
            "n_targets",
            "n_rows_input",
            "input_sha256",
            "imported_at",
            "tool_version",
        ],
    )?;
    let mut warnings = base_warnings();
    warnings.push("PlantRegMap external prior: PlantRegMap predicted TF-target relations, not ReguTrace final relations layer. No confidence_label/stat_weight/motif-level thresholds; enrichment is exploratory (one-sided Fisher, BH) against the current network gene universe. PlantRegMap evidence tags are source categories, not calibrated confidence.".to_string());
    warnings.push("PlantRegMap provides no scanned-promoter table: the enrichment denominator is the current network gene universe (N), not a scanned-promoter subset.".to_string());
    let edge_total: i64 = conn.query_row(
        "SELECT COUNT(*) FROM plantregmap_pairs p JOIN module_ids m ON m.id = p.target_id",
        [],
        |r| r.get(0),
    )?;
    let edge_limit = EDGE_LIMIT as i64;
    let mut edges: Vec<serde_json::Value> = Vec::new();
    {
        let mut stmt = conn.prepare(
            "SELECT p.tf_id, p.target_id, p.evidence FROM plantregmap_pairs p
             JOIN module_ids m ON m.id = p.target_id
             ORDER BY p.tf_id, p.target_id LIMIT ?1",
        )?;
        let iter = stmt.query_map([edge_limit], |r| {
            Ok((
                r.get::<_, String>(0)?,
                r.get::<_, String>(1)?,
                r.get::<_, String>(2)?,
            ))
        })?;
        for rec in iter {
            let (tf, target, evidence) = rec?;
            edges.push(serde_json::json!({
                "tf_id": tf,
                "target_id": target,
                "evidence_level": evidence,
                "mapping_status": "plantregmap",
                "n_sites": 0,
            }));
        }
    }
    let edges_truncated = edge_total > edge_limit;
    if edges_truncated {
        warnings.push(format!(
            "PlantRegMap module edges are capped at {EDGE_LIMIT} of {edge_total} (ORDER BY tf_id, target_id); the hub TF-target overlay may be incomplete."
        ));
    }
    let result = serde_json::json!({
        "rows": rows,
        "gene_count": n_module,
        "requested_gene_count": requested.len(),
        "universe_size": n_total,
        "requested_universe_size": universe.len(),
        "tested_tfs": tested_tfs,
        "enrichment_available": true,
        "prior_layer": "plantregmap",
        "include_extended": false,
        "layer": layer,
        "excluded": serde_json::Value::Null,
        "catalogue_available": false,
        "catalogue_tf_count": 0,
        "edges": edges,
        "edges_truncated": edges_truncated,
        "module_coverage": {
            "module_genes": n_module,
            "covered_genes": covered,
            "fraction": covered as f64 / n_module as f64,
            "scanned_module_genes": n_module,
        },
        "provenance": provenance,
        "warnings": warnings,
    });
    write_json(out, &result)
}

fn base_warnings() -> Vec<String> {
    vec![
        "Exploratory one-sided Fisher test with BH across all TFs having background targets, including zero module overlaps. Motif sharing, promoter length and composition are not corrected; enrichment is not causal regulation.".to_string(),
    ]
}

fn setup_universe(
    conn: &Connection,
    requested: &BTreeSet<String>,
    universe: &BTreeSet<String>,
    scanned: bool,
) -> Result<(u64, u64)> {
    conn.execute_batch(
        "CREATE TEMP TABLE network_ids(id TEXT PRIMARY KEY);
         CREATE TEMP TABLE module_ids(id TEXT PRIMARY KEY);",
    )?;
    {
        let mut insert = conn.prepare("INSERT OR IGNORE INTO network_ids VALUES (?)")?;
        for id in universe {
            insert.execute([id])?;
        }
    }
    if scanned {
        conn.execute(
            "DELETE FROM network_ids WHERE NOT EXISTS (SELECT 1 FROM promoter p WHERE p.gene_id=network_ids.id)",
            [],
        )?;
    }
    {
        let mut insert = conn.prepare("INSERT OR IGNORE INTO module_ids SELECT id FROM network_ids WHERE id=?")?;
        for id in requested {
            insert.execute([id])?;
        }
    }
    let n_total: u64 = conn.query_row("SELECT COUNT(*) FROM network_ids", [], |r| r.get::<_, i64>(0))? as u64;
    let n_module: u64 = conn.query_row("SELECT COUNT(*) FROM module_ids", [], |r| r.get::<_, i64>(0))? as u64;
    if n_total == 0 || n_module == 0 {
        bail!("module/network gene IDs have no overlap with scanned promoters; check assembly and identifiers");
    }
    Ok((n_total, n_module))
}

fn run_legacy(
    conn: &Connection,
    _opts: &HashMap<String, String>,
    requested: &BTreeSet<String>,
    universe: &BTreeSet<String>,
    out: &str,
) -> Result<()> {
    let scanned = has_table(conn, "promoter");
    let mappings = has_table(conn, "tf_motif_selected")
        && has_table(conn, "tf_motif")
        && has_table(conn, "motif_registry");
    let has_meta = has_table(conn, "meta");
    let mut provenance = BTreeMap::<String, String>::new();
    if has_meta {
        for key in ["schema_version", "target_admission", "site_count_mode", "mapping_mode", "policy_version"] {
            if let Some(value) = meta_value(conn, key)? {
                provenance.insert(key.to_string(), value);
            }
        }
    }
    let mut statuses = BTreeMap::<String, BTreeSet<String>>::new();
    let mut signatures = BTreeMap::<String, BTreeSet<String>>::new();
    if mappings {
        let mut stmt = conn.prepare("SELECT DISTINCT s.tf_id, m.mapping_status, COALESCE(NULLIF(r.pwm_hash,''),s.motif_id) FROM tf_motif_selected s JOIN tf_motif m ON m.tf_id=s.tf_id AND m.motif_id=s.motif_id LEFT JOIN motif_registry r ON r.motif_id=s.motif_id ORDER BY s.tf_id")?;
        for row in stmt.query_map([], |r| Ok((r.get::<_, String>(0)?, r.get::<_, String>(1)?, r.get::<_, String>(2)?)))? {
            let (tf, status, pwm) = row?;
            statuses.entry(tf.clone()).or_default().insert(status);
            signatures.entry(tf).or_default().insert(pwm);
        }
    }
    use sha2::{Digest, Sha256};
    let group_ids: BTreeMap<String, String> = signatures
        .iter()
        .map(|(tf, pwms)| -> Result<(String, String)> {
            let sig = serde_json::to_vec(pwms)
                .with_context(|| format!("serialize PWM signature for {tf}"))?;
            Ok((
                tf.clone(),
                format!("PWM-{:x}", Sha256::digest(&sig))[..16].to_string(),
            ))
        })
        .collect::<Result<BTreeMap<_, _>>>()?;
    let mut group_counts = BTreeMap::<String, usize>::new();
    for group in group_ids.values() {
        *group_counts.entry(group.clone()).or_default() += 1;
    }
    let (n_total, n_module) = setup_universe(conn, requested, universe, scanned)?;
    let mut stmt = conn.prepare("SELECT p.tf_id, COALESCE(MAX(NULLIF(p.tf_symbol,'')),p.tf_id), COUNT(DISTINCT p.target_id), COUNT(DISTINCT m.id), COALESCE(SUM(CASE WHEN m.id IS NOT NULL THEN p.n_sites ELSE 0 END),0), MIN(CASE WHEN m.id IS NOT NULL THEN p.best_p END), GROUP_CONCAT(DISTINCT p.evidence_levels) FROM pairs p JOIN network_ids u ON u.id=p.target_id LEFT JOIN module_ids m ON m.id=p.target_id GROUP BY p.tf_id")?;
    let mut rows = Vec::new();
    for record in stmt.query_map([], |r| {
        Ok((
            r.get::<_, String>(0)?,
            r.get::<_, String>(1)?,
            r.get::<_, i64>(2)? as u64,
            r.get::<_, i64>(3)? as u64,
            r.get::<_, i64>(4)?,
            r.get::<_, Option<f64>>(5)?,
            r.get::<_, Option<String>>(6)?,
        ))
    })? {
        let (id, symbol, k_total, k_module, sites, best_p, levels) = record?;
        let expected = n_module as f64 * k_total as f64 / n_total as f64;
        let group = group_ids.get(&id).cloned().unwrap_or_default();
        rows.push(Row {
            tf_in_network: universe.contains(&id),
            tf_id: id.clone(),
            tf_symbol: symbol,
            family: String::new(),
            module_targets: k_module,
            background_targets: k_total,
            n_sites: sites,
            best_p,
            evidence_levels: normalize_levels(levels),
            expected_targets: scanned.then_some(expected),
            fold_enrichment: scanned.then_some(k_module as f64 / expected),
            enrichment_p: scanned.then(|| enrich::hypergeometric_sf(k_module, n_module, k_total, n_total)),
            fdr: None,
            mapping_statuses: statuses.get(&id).map(|s| s.iter().cloned().collect()).unwrap_or_default(),
            shared_group_tfs: group_counts.get(&group).copied().unwrap_or(1),
            motif_group: group,
            motif_id: None,
            motif_name: None,
            best_score: None,
            motif_threshold_t: None,
            mapping_status: None,
            mapping_tier: None,
            site_tier: None,
            confidence_label: None,
            stat_weight: None,
            n_supporting_motifs: None,
            target_fraction: None,
            truncated: None,
            n_targets_before_cap: None,
            broad: None,
            cluster_id: None,
            is_representative: None,
            excluded_reason: None,
        });
    }
    let tested_tfs = rows.len();
    if scanned {
        // All rows have a p-value when `scanned` is true; fall back to 1.0
        // instead of panicking if that invariant ever changes.
        let q = enrich::bh_qvalues(&rows.iter().map(|r| r.enrichment_p.unwrap_or(1.0)).collect::<Vec<_>>());
        for (row, q) in rows.iter_mut().zip(q) {
            row.fdr = Some(q);
        }
        rows.sort_by(|a, b| {
            a.fdr
                .partial_cmp(&b.fdr)
                .unwrap_or(std::cmp::Ordering::Equal)
                .then_with(|| {
                    b.fold_enrichment
                        .partial_cmp(&a.fold_enrichment)
                        .unwrap_or(std::cmp::Ordering::Equal)
                })
                .then(a.tf_id.cmp(&b.tf_id))
        });
    } else {
        rows.sort_by(|a, b| b.module_targets.cmp(&a.module_targets).then(a.tf_id.cmp(&b.tf_id)));
    }
    rows.retain(|r| r.module_targets > 0);
    let mut warnings = base_warnings();
    if provenance.get("site_count_mode").map(String::as_str) != Some("independent") {
        warnings.push("This imported background does not record independent site counting. Re-export with the current non-overlapping gate before interpreting multi-site support.".to_string());
    }
    if !scanned {
        warnings.push("Legacy prior has no scanned-promoter universe: enrichment/FDR disabled; counts only.".to_string());
    }
    warnings.push("Legacy raw pairs prior: not the filtered default relations layer. Import final tf_target_relations.db for Module Explorer defaults.".to_string());
    let result = serde_json::json!({
        "rows": rows,
        "gene_count": n_module,
        "requested_gene_count": requested.len(),
        "universe_size": n_total,
        "requested_universe_size": universe.len(),
        "tested_tfs": tested_tfs,
        "enrichment_available": scanned,
        "prior_layer": "legacy",
        "include_extended": false,
        "layer": serde_json::Value::Null,
        "layer_counts": serde_json::Value::Null,
        "excluded": serde_json::Value::Null,
        "catalogue_available": false,
        "catalogue_tf_count": 0,
        "provenance": provenance,
        "warnings": warnings,
    });
    write_json(out, &result)
}

/// Read string meta values; missing keys are simply absent from provenance.
fn collect_provenance(conn: &Connection, keys: &[&str]) -> Result<BTreeMap<String, String>> {
    let mut out = BTreeMap::new();
    for key in keys {
        if let Some(value) = meta_value(conn, key)? {
            out.insert((*key).to_string(), value);
        }
    }
    Ok(out)
}

fn run_relations(
    conn: &Connection,
    _opts: &HashMap<String, String>,
    requested: &BTreeSet<String>,
    universe: &BTreeSet<String>,
    out: &str,
    include_extended: bool,
) -> Result<()> {
    let layer_key = if include_extended { "extended" } else { "default" };
    let table = if include_extended { "tf_target_relations_extended" } else { "tf_target_relations" };
    let meta_i64 = |key: &str| -> Result<Option<i64>> {
        Ok(meta_value(conn, key)?.and_then(|v| v.trim().parse::<i64>().ok()))
    };
    let meta_f64 = |key: &str| -> Result<Option<f64>> {
        Ok(meta_value(conn, key)?.and_then(|v| v.trim().parse::<f64>().ok()))
    };

    let scanned = has_table(conn, "promoter");
    let (n_total, n_module) = setup_universe(conn, requested, universe, scanned)?;

    let (pair_count, tf_count): (i64, i64) = conn.query_row(
        &format!("SELECT COUNT(*), COUNT(DISTINCT tf_id) FROM {table}"),
        [],
        |r| Ok((r.get(0)?, r.get(1)?)),
    )?;
    let mut layer_counts = BTreeMap::new();
    for (key, t) in [("default", "tf_target_relations"), ("extended", "tf_target_relations_extended")] {
        if has_table(conn, t) {
            let (p, c): (i64, i64) = conn.query_row(
                &format!("SELECT COUNT(*), COUNT(DISTINCT tf_id) FROM {t}"),
                [],
                |r| Ok((r.get(0)?, r.get(1)?)),
            )?;
            layer_counts.insert(key.to_string(), LayerCount { tf_count: c, pair_count: p });
        }
    }

    // Catalogue aggregation owns the excluded breakdown.
    let (catalogue_available, catalogue_tf_count, excluded) = if has_table(conn, "tf_catalogue") {
        let mut map: BTreeMap<String, i64> = BTreeMap::new();
        {
            let mut stmt = conn.prepare(
                "SELECT excluded_reason, COUNT(*) FROM tf_catalogue WHERE excluded_reason <> '' GROUP BY excluded_reason ORDER BY excluded_reason",
            )?;
            for row in stmt.query_map([], |r| Ok((r.get::<_, String>(0)?, r.get::<_, i64>(1)?)))? {
                let (reason, count) = row?;
                map.insert(reason, count);
            }
        }
        let in_default: i64 = conn.query_row("SELECT COUNT(*) FROM tf_catalogue WHERE in_default=1", [], |r| r.get(0))?;
        let in_extended: i64 = if has_table(conn, "tf_target_relations_extended") {
            conn.query_row("SELECT COUNT(*) FROM tf_catalogue WHERE in_extended=1", [], |r| r.get(0))?
        } else {
            in_default
        };
        map.insert("in_default".to_string(), in_default);
        map.insert("in_extended".to_string(), in_extended);
        let total: i64 = conn.query_row("SELECT COUNT(*) FROM tf_catalogue", [], |r| r.get(0))?;
        (true, total, Some(map))
    } else {
        (false, 0, None)
    };

    // Motif groups: TFs sharing the same motif id in the selected layer.
    let mut motif_counts: BTreeMap<String, usize> = BTreeMap::new();
    {
        let mut stmt = conn.prepare(&format!(
            "SELECT motif_id, COUNT(DISTINCT tf_id) FROM {table} GROUP BY motif_id"
        ))?;
        for row in stmt.query_map([], |r| Ok((r.get::<_, String>(0)?, r.get::<_, i64>(1)?)))? {
            let (motif, count) = row?;
            motif_counts.insert(motif, count.max(0) as usize);
        }
    }

    // Aggregate module coverage per TF using the selected relations table only.
    let mut agg_stmt = conn.prepare(&format!(
        "SELECT r.tf_id, COALESCE(MAX(NULLIF(r.tf_symbol,'')), r.tf_id),
                COUNT(DISTINCT r.target_id),
                COUNT(DISTINCT m.id),
                GROUP_CONCAT(DISTINCT r.evidence_level),
                GROUP_CONCAT(DISTINCT r.mapping_status)
         FROM {table} r
         JOIN network_ids u ON u.id = r.target_id
         LEFT JOIN module_ids m ON m.id = r.target_id
         GROUP BY r.tf_id"
    ))?;
    let agg: Vec<(String, String, u64, u64, Option<String>, Option<String>)> = agg_stmt
        .query_map([], |r| {
            Ok((
                r.get::<_, String>(0)?,
                r.get::<_, String>(1)?,
                r.get::<_, i64>(2)? as u64,
                r.get::<_, i64>(3)? as u64,
                r.get::<_, Option<String>>(4)?,
                r.get::<_, Option<String>>(5)?,
            ))
        })?
        .collect::<std::result::Result<Vec<_>, _>>()?;
    drop(agg_stmt);

    let mut best_stmt = conn.prepare(&format!(
        "SELECT r.family, r.motif_id, r.motif_name, r.evidence_level, r.mapping_status, r.mapping_tier,
                r.site_tier, r.confidence_label, r.stat_weight, r.n_sites, r.n_supporting_motifs,
                r.best_p, r.best_score, r.motif_threshold_t, r.target_fraction, r.truncated,
                r.n_targets_before_cap, r.broad, r.cluster_id, r.is_representative, r.target_id
         FROM {table} r JOIN module_ids m ON m.id = r.target_id
         WHERE r.tf_id = ?1
         ORDER BY r.best_p ASC, r.n_sites DESC, r.target_id ASC
         LIMIT 1"
    ))?;

    let mut rows = Vec::new();
    for (tf_id, tf_symbol, k_total, k_module, evidence_concat, status_concat) in agg {
        let expected = n_module as f64 * k_total as f64 / n_total as f64;
        let enrichment_p = scanned.then(|| enrich::hypergeometric_sf(k_module, n_module, k_total, n_total));
        let fold = scanned.then_some(k_module as f64 / expected);
        let evidence_levels = normalize_levels(evidence_concat);
        let mapping_statuses: Vec<String> = status_concat
            .map(|s| {
                let mut v: Vec<String> = s.split(',').map(|x| x.trim().to_string()).filter(|x| !x.is_empty()).collect();
                v.sort();
                v.dedup();
                v
            })
            .unwrap_or_default();
        if k_module > 0 {
            let mut best = best_stmt.query([&tf_id])?;
            let Some(row) = best.next()? else {
                bail!("relation TF {tf_id} has module targets but no row could be read from {table}");
            };
            let family: String = row.get(0)?;
            let motif_id: String = row.get(1)?;
            let motif_name: String = row.get(2)?;
            let evidence_level: String = row.get(3)?;
            let mapping_status: String = row.get(4)?;
            let mapping_tier: String = row.get(5)?;
            let site_tier: String = row.get(6)?;
            let confidence_label: String = row.get(7)?;
            let stat_weight: f64 = row.get(8)?;
            let n_sites: i64 = row.get(9)?;
            let n_supporting_motifs: i64 = row.get(10)?;
            let best_p: f64 = row.get(11)?;
            let best_score: f64 = row.get(12)?;
            let motif_threshold_t: f64 = row.get(13)?;
            let target_fraction: f64 = row.get(14)?;
            let truncated: i64 = row.get(15)?;
            let n_targets_before_cap: i64 = row.get(16)?;
            let broad: i64 = row.get(17)?;
            let cluster_id: String = row.get(18)?;
            let is_representative: i64 = row.get(19)?;
            let _best_target: String = row.get(20)?;
            let shared = motif_counts.get(&motif_id).copied().unwrap_or(1);
            rows.push(Row {
                tf_in_network: universe.contains(&tf_id),
                tf_id,
                tf_symbol,
                family,
                module_targets: k_module,
                background_targets: k_total,
                n_sites,
                best_p: Some(best_p),
                evidence_levels: if evidence_levels.is_empty() { evidence_level } else { evidence_levels },
                expected_targets: scanned.then_some(expected),
                fold_enrichment: fold,
                enrichment_p,
                fdr: None,
                mapping_statuses,
                motif_group: motif_id.clone(),
                shared_group_tfs: shared,
                motif_id: Some(motif_id),
                motif_name: Some(motif_name),
                best_score: Some(best_score),
                motif_threshold_t: Some(motif_threshold_t),
                mapping_status: Some(mapping_status),
                mapping_tier: Some(mapping_tier),
                site_tier: Some(site_tier),
                confidence_label: Some(confidence_label),
                stat_weight: Some(stat_weight),
                n_supporting_motifs: Some(n_supporting_motifs),
                target_fraction: Some(target_fraction),
                truncated: Some(truncated != 0),
                n_targets_before_cap: Some(n_targets_before_cap),
                broad: Some(broad != 0),
                cluster_id: Some(cluster_id),
                is_representative: Some(is_representative != 0),
                excluded_reason: None,
            });
        } else {
            rows.push(Row {
                tf_in_network: universe.contains(&tf_id),
                tf_id,
                tf_symbol,
                family: String::new(),
                module_targets: 0,
                background_targets: k_total,
                n_sites: 0,
                best_p: None,
                evidence_levels,
                expected_targets: scanned.then_some(expected),
                fold_enrichment: fold,
                enrichment_p,
                fdr: None,
                mapping_statuses,
                motif_group: String::new(),
                shared_group_tfs: 1,
                motif_id: None,
                motif_name: None,
                best_score: None,
                motif_threshold_t: None,
                mapping_status: None,
                mapping_tier: None,
                site_tier: None,
                confidence_label: None,
                stat_weight: None,
                n_supporting_motifs: None,
                target_fraction: None,
                truncated: None,
                n_targets_before_cap: None,
                broad: None,
                cluster_id: None,
                is_representative: None,
                excluded_reason: None,
            });
        }
    }
    drop(best_stmt);

    let tested_tfs = rows.len();
    if scanned {
        let q = enrich::bh_qvalues(&rows.iter().map(|r| r.enrichment_p.unwrap_or(1.0)).collect::<Vec<_>>());
        for (row, q) in rows.iter_mut().zip(q) {
            row.fdr = Some(q);
        }
        rows.sort_by(|a, b| {
            a.fdr
                .partial_cmp(&b.fdr)
                .unwrap_or(std::cmp::Ordering::Equal)
                .then_with(|| {
                    b.fold_enrichment
                        .partial_cmp(&a.fold_enrichment)
                        .unwrap_or(std::cmp::Ordering::Equal)
                })
                .then(a.tf_id.cmp(&b.tf_id))
        });
    } else {
        rows.sort_by(|a, b| b.module_targets.cmp(&a.module_targets).then(a.tf_id.cmp(&b.tf_id)));
    }
    rows.retain(|r| r.module_targets > 0);

    // Edges: every relation row in the selected layer whose target is in the module.
    let mut edges: Vec<Edge> = Vec::new();
    let mut edges_truncated = false;
    {
        let mut stmt = conn.prepare(&format!(
            "SELECT r.tf_id, r.tf_symbol, r.family, r.target_id, r.target_symbol, r.motif_id, r.motif_name,
                    r.evidence_level, r.mapping_status, r.mapping_tier, r.site_tier, r.confidence_label,
                    r.stat_weight, r.n_sites, r.n_supporting_motifs, r.best_p, r.best_score,
                    r.motif_threshold_t, r.target_fraction, r.truncated, r.n_targets_before_cap, r.target_rank
             FROM {table} r JOIN module_ids m ON m.id = r.target_id
             ORDER BY r.stat_weight DESC, r.tf_id ASC, r.target_id ASC
             LIMIT {}",
            EDGE_LIMIT + 1
        ))?;
        let mut rows_iter = stmt.query([])?;
        while let Some(row) = rows_iter.next()? {
            if edges.len() >= EDGE_LIMIT {
                edges_truncated = true;
                break;
            }
            let truncated_raw: i64 = row.get(19)?;
            edges.push(Edge {
                tf_id: row.get(0)?,
                tf_symbol: row.get(1)?,
                family: row.get(2)?,
                target_id: row.get(3)?,
                target_symbol: row.get(4)?,
                motif_id: row.get(5)?,
                motif_name: row.get(6)?,
                evidence_level: row.get(7)?,
                mapping_status: row.get(8)?,
                mapping_tier: row.get(9)?,
                site_tier: row.get(10)?,
                confidence_label: row.get(11)?,
                stat_weight: row.get(12)?,
                n_sites: row.get(13)?,
                n_supporting_motifs: row.get(14)?,
                best_p: row.get(15)?,
                best_score: row.get(16)?,
                motif_threshold_t: row.get(17)?,
                target_fraction: row.get(18)?,
                truncated: truncated_raw != 0,
                n_targets_before_cap: row.get(20)?,
                target_rank: row.get(21)?,
            });
        }
    }

    let max_fraction = if include_extended {
        meta_f64("extended_max_target_fraction")?.unwrap_or(0.10)
    } else {
        meta_f64("max_target_fraction")?.unwrap_or(0.02)
    };
    // `min_sites` is the target-admission minimum that the selected layer
    // actually enforces. The default layer has no row below it; the extended
    // layer deliberately keeps k=1 motif rows (n_sites=1), so advertising the
    // default ">= 2 sites" rule for extended would be false (the UI renders
    // any non-null value as `>=N sites`). Omit it for extended.
    let min_sites = if include_extended {
        None
    } else {
        meta_i64("min_sites")?
    };
    let layer = Layer {
        key: layer_key.to_string(),
        tf_count,
        pair_count,
        promoter_upstream: meta_i64("promoter_upstream_bp")?,
        promoter_downstream: meta_i64("promoter_downstream_bp")?,
        alpha: meta_f64("alpha")?,
        max_target_fraction: Some(max_fraction),
        target_cap: meta_i64("target_cap")?,
        min_sites,
        mapping_policy: meta_value(conn, "mapping_policy")?.unwrap_or_else(|| "strict_rbh_only".to_string()),
        rules_version: meta_value(conn, "rules_version")?.unwrap_or_default(),
        method_version: meta_value(conn, "method_version")?.unwrap_or_default(),
        confidence_policy: meta_value(conn, "confidence_policy")?.unwrap_or_default(),
        target_fraction_denominator: meta_i64("target_fraction_denominator")?,
    };

    let provenance = collect_provenance(
        conn,
        &[
            "schema_version",
            "rules_version",
            "method_version",
            "confidence_policy",
            "mapping_policy",
            "policy",
            "policy_version",
            "pack_version",
            "alpha",
            "promoter_upstream_bp",
            "promoter_downstream_bp",
            "target_cap",
            "max_target_fraction",
            "extended_max_target_fraction",
            "min_sites",
            "target_fraction_denominator",
            "thresholds_file",
            "thresholds_sha256",
            "input_db_sha256",
            "generated_at",
        ],
    )?;

    let mut warnings = base_warnings();
    if !scanned {
        warnings.push("This prior has no scanned-promoter universe (`promoter` table): enrichment/FDR disabled; counts only.".to_string());
    }
    if include_extended {
        warnings.push("EXTENDED prior layer (explicit include_extended): target_fraction up to 10%, includes broad TFs. This is NOT the default prior and must not be mixed into default results.".to_string());
    }
    if !catalogue_available {
        warnings.push("tf_catalogue coverage is unavailable in this prior: excluded-reason counts cannot be aggregated (null).".to_string());
    }
    let result = serde_json::json!({
        "rows": rows,
        "gene_count": n_module,
        "requested_gene_count": requested.len(),
        "universe_size": n_total,
        "requested_universe_size": universe.len(),
        "tested_tfs": tested_tfs,
        "enrichment_available": scanned,
        "prior_layer": layer_key,
        "include_extended": include_extended,
        "layer": layer,
        "layer_counts": layer_counts,
        "excluded": excluded,
        "catalogue_available": catalogue_available,
        "catalogue_tf_count": catalogue_tf_count,
        "edges": edges,
        "edges_truncated": edges_truncated,
        "provenance": provenance,
        "warnings": warnings,
    });
    write_json(out, &result)
}
