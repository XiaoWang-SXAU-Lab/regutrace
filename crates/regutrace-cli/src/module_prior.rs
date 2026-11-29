//! Module candidate enrichment, restricted to network genes with scanned promoters.
use super::*;
use std::collections::{BTreeMap, BTreeSet};
use sha2::{Digest, Sha256};

#[derive(serde::Serialize)]
struct Row {
    tf_id: String, tf_symbol: String, module_targets: u64, background_targets: u64,
    n_sites: i64, best_p: Option<f64>, evidence_levels: String,
    expected_targets: Option<f64>, fold_enrichment: Option<f64>, enrichment_p: Option<f64>, fdr: Option<f64>,
    mapping_statuses: Vec<String>, motif_group: String, shared_group_tfs: usize,
}
fn ids(path: &str) -> Result<BTreeSet<String>> {
    Ok(std::fs::read_to_string(path)?.lines().map(str::trim).filter(|s| !s.is_empty()).map(str::to_string).collect())
}
pub(crate) fn run(args: &[String]) -> Result<()> {
    let opts = parse_options(args)?;
    let db = opts.get("--db").context("missing --db")?;
    let target_path = opts.get("--targets").context("missing --targets")?;
    let universe_path = opts.get("--universe").context("missing --universe")?;
    let out = opts.get("--out").context("missing --out")?;
    if [db, target_path, universe_path].iter().any(|p| same_path(p, out)) { bail!("output must differ from inputs"); }
    let requested = ids(target_path)?;
    let universe = ids(universe_path)?;
    if requested.is_empty() || universe.is_empty() || !requested.is_subset(&universe) { bail!("module must be a nonempty subset of the network universe"); }
    let mut conn = Connection::open_with_flags(db, OpenFlags::SQLITE_OPEN_READ_ONLY)?;
    let has = |table: &str| -> bool { conn.query_row("SELECT COUNT(*) FROM sqlite_master WHERE type='table' AND name=?", [table], |r| r.get::<_,i64>(0)).unwrap_or(0) > 0 };
    let scanned = has("promoter");
    let mappings = has("tf_motif_selected") && has("tf_motif") && has("motif_registry");
    let has_meta = has("meta");
    let mut provenance = BTreeMap::<String,String>::new();
    if has_meta {
        for key in ["schema_version", "target_admission", "site_count_mode", "mapping_mode", "policy_version"] {
            if let Some(value) = meta_value(&conn, key)? { provenance.insert(key.to_string(), value); }
        }
    }
    let mut statuses = BTreeMap::<String,BTreeSet<String>>::new();
    let mut signatures = BTreeMap::<String,BTreeSet<String>>::new();
    if mappings {
        let mut stmt = conn.prepare("SELECT DISTINCT s.tf_id, m.mapping_status, COALESCE(NULLIF(r.pwm_hash,''),s.motif_id) FROM tf_motif_selected s JOIN tf_motif m ON m.tf_id=s.tf_id AND m.motif_id=s.motif_id LEFT JOIN motif_registry r ON r.motif_id=s.motif_id ORDER BY s.tf_id")?;
        for row in stmt.query_map([], |r| Ok((r.get::<_,String>(0)?,r.get::<_,String>(1)?,r.get::<_,String>(2)?)))? {
            let (tf,status,pwm) = row?; statuses.entry(tf.clone()).or_default().insert(status); signatures.entry(tf).or_default().insert(pwm);
        }
    }
    let group_ids: BTreeMap<String,String> = signatures.iter().map(|(tf,pwms)| {
        let sig = serde_json::to_vec(pwms).unwrap();
        (tf.clone(), format!("PWM-{:x}", Sha256::digest(&sig))[..16].to_string())
    }).collect();
    let mut group_counts = BTreeMap::<String,usize>::new();
    for group in group_ids.values() { *group_counts.entry(group.clone()).or_default() += 1; }
    let tx = conn.transaction()?;
    tx.execute_batch("CREATE TEMP TABLE network_ids(id TEXT PRIMARY KEY); CREATE TEMP TABLE module_ids(id TEXT PRIMARY KEY);")?;
    {
        let mut insert = tx.prepare("INSERT INTO network_ids VALUES (?)")?;
        for id in &universe { insert.execute([id])?; }
    }
    if scanned { tx.execute("DELETE FROM network_ids WHERE NOT EXISTS (SELECT 1 FROM promoter p WHERE p.gene_id=network_ids.id)", [])?; }
    {
        let mut insert = tx.prepare("INSERT INTO module_ids SELECT id FROM network_ids WHERE id=?")?;
        for id in &requested { insert.execute([id])?; }
    }
    let n_total: u64 = tx.query_row("SELECT COUNT(*) FROM network_ids", [], |r| r.get::<_, i64>(0))? as u64;
    let n_module: u64 = tx.query_row("SELECT COUNT(*) FROM module_ids", [], |r| r.get::<_, i64>(0))? as u64;
    if n_total == 0 || n_module == 0 { bail!("module/network gene IDs have no overlap with scanned promoters; check assembly and identifiers"); }
    let mut stmt = tx.prepare("SELECT p.tf_id, COALESCE(MAX(NULLIF(p.tf_symbol,'')),p.tf_id), COUNT(DISTINCT p.target_id), COUNT(DISTINCT m.id), COALESCE(SUM(CASE WHEN m.id IS NOT NULL THEN p.n_sites ELSE 0 END),0), MIN(CASE WHEN m.id IS NOT NULL THEN p.best_p END), GROUP_CONCAT(DISTINCT p.evidence_levels) FROM pairs p JOIN network_ids u ON u.id=p.target_id LEFT JOIN module_ids m ON m.id=p.target_id GROUP BY p.tf_id")?;
    let mut rows = Vec::new();
    for record in stmt.query_map([], |r| Ok((r.get::<_,String>(0)?,r.get::<_,String>(1)?,r.get::<_,i64>(2)? as u64,r.get::<_,i64>(3)? as u64,r.get::<_,i64>(4)?,r.get::<_,Option<f64>>(5)?,r.get::<_,Option<String>>(6)?)))? {
        let (id,symbol,k_total,k_module,sites,best_p,levels) = record?;
        let expected = n_module as f64 * k_total as f64 / n_total as f64;
        let group = group_ids.get(&id).cloned().unwrap_or_default();
        rows.push(Row { tf_id:id.clone(), tf_symbol:symbol, module_targets:k_module, background_targets:k_total, n_sites:sites, best_p,
            evidence_levels:normalize_levels(levels), expected_targets:scanned.then_some(expected),
            fold_enrichment:scanned.then_some(k_module as f64 / expected),
            enrichment_p:scanned.then(|| enrich::hypergeometric_sf(k_module,n_module,k_total,n_total)), fdr:None,
            mapping_statuses:statuses.get(&id).map(|s| s.iter().cloned().collect()).unwrap_or_default(),
            shared_group_tfs:group_counts.get(&group).copied().unwrap_or(1), motif_group:group });
    }
    let tested_tfs = rows.len();
    if scanned {
        let q = enrich::bh_qvalues(&rows.iter().map(|r| r.enrichment_p.unwrap()).collect::<Vec<_>>());
        for (row,q) in rows.iter_mut().zip(q) { row.fdr = Some(q); }
        rows.sort_by(|a,b| a.fdr.partial_cmp(&b.fdr).unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| b.fold_enrichment.partial_cmp(&a.fold_enrichment).unwrap_or(std::cmp::Ordering::Equal)).then(a.tf_id.cmp(&b.tf_id)));
    } else { rows.sort_by(|a,b| b.module_targets.cmp(&a.module_targets).then(a.tf_id.cmp(&b.tf_id))); }
    rows.retain(|r| r.module_targets > 0);
    let mut warnings = vec!["Exploratory one-sided Fisher test with BH across all TFs having background targets, including zero module overlaps. Motif sharing, promoter length and composition are not corrected; enrichment is not causal regulation.".to_string()];
    if provenance.get("site_count_mode").map(String::as_str) != Some("independent") {
        warnings.push("This imported background does not record independent site counting. Re-export with the current non-overlapping gate before interpreting multi-site support.".to_string());
    }
    if !scanned { warnings.push("Legacy prior has no scanned-promoter universe: enrichment/FDR disabled; counts only.".to_string()); }
    let result = serde_json::json!({"rows":rows, "gene_count":n_module,"requested_gene_count":requested.len(),"universe_size":n_total,"requested_universe_size":universe.len(),"tested_tfs":tested_tfs,"enrichment_available":scanned,"provenance":provenance,"warnings":warnings});
    let tmp = temp_output_path(Path::new(out));
    let write_result = (|| -> Result<()> {
        std::fs::write(&tmp, serde_json::to_vec(&result)?)?;
        publish_temp(&tmp, Path::new(out))
    })();
    if write_result.is_err() { cleanup_output_temp(&tmp); }
    write_result
}
