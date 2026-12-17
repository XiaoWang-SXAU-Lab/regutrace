//! Import a PlantRegMap regulation_merged_<species>.txt TF-target file as an
//! external prior database, and validate that database.
//!
//! The PlantRegMap merged regulation download is a five-column, headerless TSV:
//!   tf_id <TAB> regulates <TAB> target_id <TAB> species <TAB> evidence tags
//! Example evidence tags: motif, motif_CE, FunTFBS (comma separated).
//! This is PlantRegMap's own predicted TF-target collection. It is NOT a
//! ReguTrace final-relations layer: there are no site counts, motif thresholds,
//! confidence labels or stat_weights. The database keeps that distinction in
//! its meta so module-prior can answer with prior_layer: plantregmap.

use super::*;

use std::collections::BTreeSet;
use std::io::Read;
use std::path::Path;

pub(crate) const SCHEMA: &str = "regutrace-plantregmap-prior-v1";

fn normalize_evidence(raw: &str) -> String {
    let mut tokens: BTreeSet<String> = BTreeSet::new();
    for token in raw.split(',') {
        let token = token.trim();
        if !token.is_empty() {
            tokens.insert(token.to_string());
        }
    }
    tokens.into_iter().collect::<Vec<_>>().join(",")
}

fn sha256_file(path: &Path) -> Result<String> {
    use sha2::{Digest, Sha256};
    let mut f = File::open(path).with_context(|| format!("open {}", path.display()))?;
    let mut hasher = Sha256::new();
    let mut buf = [0u8; 1 << 20];
    loop {
        let n = f.read(&mut buf)?;
        if n == 0 {
            break;
        }
        hasher.update(&buf[..n]);
    }
    Ok(format!("{:x}", hasher.finalize()))
}

pub(crate) fn import(args: &[String]) -> Result<()> {
    let opts = parse_options(args)?;
    for key in opts.keys() {
        if !matches!(key.as_str(), "--input" | "--out") {
            bail!("unknown option: {key}");
        }
    }
    let input = opts.get("--input").context("missing --input")?;
    let out = opts.get("--out").context("missing --out")?;
    if same_path(input, out) {
        bail!("--input and --out must be different files");
    }
    let input_path = Path::new(input);
    let input_sha256 = sha256_file(input_path)?;
    let reader = fasta::open_reader(input_path)?;
    let mut rdr = ReaderBuilder::new()
        .delimiter(b'\t')
        .has_headers(false)
        .flexible(false)
        .from_reader(reader);

    let tmp = temp_output_path(Path::new(out));
    let result = (|| -> Result<(u64, u64, u64, String, String)> {
        let mut conn = Connection::open(&tmp)?;
        conn.execute_batch(
            "PRAGMA journal_mode=OFF; PRAGMA synchronous=OFF;
             CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT NOT NULL);
             CREATE TABLE plantregmap_pairs (
                 tf_id TEXT NOT NULL,
                 target_id TEXT NOT NULL,
                 evidence TEXT NOT NULL DEFAULT '',
                 PRIMARY KEY (tf_id, target_id)
             );",
        )?;
        let tx = conn.transaction()?;
        let mut species: BTreeSet<String> = BTreeSet::new();
        let mut evidence_types: BTreeSet<String> = BTreeSet::new();
        let mut n_rows: u64 = 0;
        {
            let mut stmt = tx.prepare(
                "INSERT INTO plantregmap_pairs(tf_id, target_id, evidence) VALUES (?1, ?2, ?3)
                 ON CONFLICT(tf_id, target_id) DO UPDATE SET evidence =
                   CASE WHEN excluded.evidence = '' THEN plantregmap_pairs.evidence
                        WHEN plantregmap_pairs.evidence = '' THEN excluded.evidence
                        ELSE plantregmap_pairs.evidence || ',' || excluded.evidence END",
            )?;
            for (idx, record) in rdr.records().enumerate() {
                let line = idx + 1;
                let record = record.with_context(|| format!("read PlantRegMap row {line}"))?;
                if record.len() != 5 {
                    bail!(
                        "line {line}: expected 5 tab-separated columns (tf_id, regulates, target_id, species, evidence), got {}",
                        record.len()
                    );
                }
                let tf = record[0].trim();
                let verb = record[1].trim();
                let target = record[2].trim();
                let sp = record[3].trim();
                if tf.is_empty() || target.is_empty() {
                    bail!("line {line}: empty tf_id or target_id");
                }
                if !verb.eq_ignore_ascii_case("regulates") {
                    bail!("line {line}: column 2 must be 'regulates', got {verb:?}");
                }
                if sp.is_empty() {
                    bail!("line {line}: empty species column");
                }
                let evidence = normalize_evidence(record[4].trim());
                for token in evidence.split(',') {
                    if !token.is_empty() {
                        evidence_types.insert(token.to_string());
                    }
                }
                species.insert(sp.to_string());
                stmt.execute(params![tf, target, evidence])?;
                n_rows += 1;
            }
        }
        tx.commit()?;
        if n_rows == 0 {
            bail!("PlantRegMap input has no data rows");
        }
        if species.len() != 1 {
            bail!(
                "PlantRegMap input must contain exactly one species, found {}: {}",
                species.len(),
                species.iter().cloned().collect::<Vec<_>>().join("; ")
            );
        }
        let species = species.into_iter().next().unwrap();
        let evidence_types = evidence_types.into_iter().collect::<Vec<_>>().join(",");
        conn.execute_batch(
            "CREATE INDEX plantregmap_pairs_tf ON plantregmap_pairs(tf_id);
             CREATE INDEX plantregmap_pairs_target ON plantregmap_pairs(target_id);",
        )?;
        let n_pairs: u64 = conn.query_row("SELECT COUNT(*) FROM plantregmap_pairs", [], |r| r.get::<_, i64>(0))? as u64;
        let n_tfs: u64 = conn.query_row("SELECT COUNT(DISTINCT tf_id) FROM plantregmap_pairs", [], |r| r.get::<_, i64>(0))? as u64;
        let n_targets: u64 = conn.query_row("SELECT COUNT(DISTINCT target_id) FROM plantregmap_pairs", [], |r| r.get::<_, i64>(0))? as u64;
        for (key, value) in [
            ("schema_version", SCHEMA.to_string()),
            ("format", "plantregmap-prior".to_string()),
            ("source", "PlantRegMap".to_string()),
            ("species", species.clone()),
            ("evidence_types", evidence_types.clone()),
            ("n_rows_input", n_rows.to_string()),
            ("n_pairs", n_pairs.to_string()),
            ("n_tfs", n_tfs.to_string()),
            ("n_targets", n_targets.to_string()),
            ("input_sha256", input_sha256.clone()),
            ("imported_at", time::now_utc()),
            ("tool_version", env!("CARGO_PKG_VERSION").to_string()),
        ] {
            conn.execute("INSERT OR REPLACE INTO meta(key, value) VALUES (?1, ?2)", params![key, value])?;
        }
        drop(conn);
        Ok((n_pairs, n_tfs, n_targets, species, evidence_types))
    })();
    let (n_pairs, n_tfs, n_targets, species, evidence_types) = match result {
        Ok(v) => v,
        Err(err) => {
            cleanup_output_temp(&tmp);
            return Err(err);
        }
    };
    if let Err(err) = publish_temp(&tmp, Path::new(out)) {
        cleanup_output_temp(&tmp);
        return Err(err);
    }
    println!(
        "imported PlantRegMap prior: {n_pairs} TF-target pairs, {n_tfs} TFs, {n_targets} targets, species {species}, evidence [{evidence_types}] -> {out}"
    );
    Ok(())
}

/// Validate the PlantRegMap prior database contract (schema, types, counts).
pub(crate) fn validate_db(conn: &Connection) -> Result<String> {
    let required = ["tf_id", "target_id", "evidence"];
    let mut stmt = conn.prepare("PRAGMA table_info(plantregmap_pairs)")?;
    let names: HashSet<String> = stmt.query_map([], |r| r.get::<_, String>(1))?.collect::<std::result::Result<_, _>>()?;
    let missing: Vec<&str> = required.iter().copied().filter(|name| !names.contains(*name)).collect();
    if !missing.is_empty() {
        bail!("plantregmap_pairs is missing columns: {}", missing.join(", "));
    }
    let mut integrity = conn.prepare("PRAGMA integrity_check")?;
    for message in integrity.query_map([], |r| r.get::<_, String>(0))? {
        let message = message?;
        if message != "ok" {
            bail!("database integrity check failed: {message}");
        }
    }
    let bad: i64 = conn.query_row(
        "SELECT COUNT(*) FROM plantregmap_pairs
         WHERE typeof(tf_id) <> 'text' OR typeof(target_id) <> 'text' OR typeof(evidence) <> 'text'
            OR trim(tf_id) = '' OR trim(target_id) = ''",
        [],
        |r| r.get(0),
    )?;
    if bad != 0 {
        bail!("plantregmap_pairs has {bad} row(s) with invalid column types or empty IDs");
    }
    let dup: i64 = conn.query_row(
        "SELECT COUNT(*) FROM (SELECT tf_id, target_id FROM plantregmap_pairs GROUP BY tf_id, target_id HAVING COUNT(*) > 1)",
        [],
        |r| r.get(0),
    )?;
    if dup != 0 {
        bail!("plantregmap_pairs has {dup} duplicate TF-target pair(s)");
    }
    let n_pairs: i64 = conn.query_row("SELECT COUNT(*) FROM plantregmap_pairs", [], |r| r.get(0))?;
    let n_tfs: i64 = conn.query_row("SELECT COUNT(DISTINCT tf_id) FROM plantregmap_pairs", [], |r| r.get(0))?;
    let n_targets: i64 = conn.query_row("SELECT COUNT(DISTINCT target_id) FROM plantregmap_pairs", [], |r| r.get(0))?;
    if n_pairs == 0 || n_tfs == 0 || n_targets == 0 {
        bail!("plantregmap_pairs is empty");
    }
    for (key, actual) in [("n_pairs", n_pairs), ("n_tfs", n_tfs), ("n_targets", n_targets)] {
        if let Some(value) = meta_value(conn, key)? {
            if value.trim() != actual.to_string() {
                bail!("meta.{key}={value} does not match actual {actual}");
            }
        }
    }
    let species = meta_value(conn, "species")?.unwrap_or_default();
    let evidence = meta_value(conn, "evidence_types")?.unwrap_or_default();
    Ok(format!(
        "{n_pairs} pairs, {n_tfs} TFs, {n_targets} targets, species {species}, evidence [{evidence}]"
    ))
}
