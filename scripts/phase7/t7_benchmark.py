#!/usr/bin/env python3
"""Phase 7 T7 reproducible benchmark, validation and null-control summary.

Reads existing sync-drive run artifacts (no rescanning) and writes a JSON
summary plus optional stdout tables.  Paths are relative to --sync-root.
"""
import argparse
import collections
import csv
import json
import math
import os
import sqlite3
from pathlib import Path


def read_tsv(path):
    with open(path, encoding="utf-8", newline="") as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def sqlite_ro(path):
    return sqlite3.connect(Path(path).resolve().as_uri() + "?mode=ro", uri=True)


def qsummary(vals):
    vals = sorted(float(v) for v in vals)
    if not vals:
        return {"n": 0}
    def q(p):
        idx = (len(vals) - 1) * p
        lo = int(math.floor(idx))
        hi = int(math.ceil(idx))
        return vals[lo] + (vals[hi] - vals[lo]) * (idx - lo)
    return {
        "n": len(vals), "min": vals[0], "q1": q(0.25), "median": q(0.5),
        "q3": q(0.75), "max": vals[-1], "mean": sum(vals) / len(vals),
        "zero_count": sum(1 for v in vals if v == 0.0),
    }


def pair_set(path):
    conn = sqlite_ro(path)
    out = set(conn.execute("SELECT tf_id, target_id FROM pairs"))
    conn.close()
    return out


def db_metrics(path):
    conn = sqlite_ro(path)
    one = lambda sql: conn.execute(sql).fetchone()[0]
    promoter_count = one("SELECT count(*) FROM promoter")
    pairs = conn.execute("SELECT tf_id, target_id FROM pairs").fetchall()
    tf_targets = collections.defaultdict(set)
    for tf, target in pairs:
        tf_targets[tf].add(target)
    nonspecific = {r[0] for r in conn.execute("SELECT tf_id FROM tf_nonspecific")}
    cluster_rows = conn.execute(
        "SELECT cluster_id, representative_tf_id, member_tf_id, is_representative "
        "FROM tf_clusters").fetchall()
    cluster_sizes = collections.Counter()
    rep_of = {}
    reps = {}
    for cid, rep, member, is_rep in cluster_rows:
        cluster_sizes[cid] += 1
        if is_rep:
            reps[cid] = rep
        else:
            rep_of[member] = rep
    # Exclude nonspecific TFs, then collapse non-representative TFs to the cluster rep.
    collapsed = collections.defaultdict(set)
    for tf, target in pairs:
        if tf in nonspecific:
            continue
        collapsed[rep_of.get(tf, tf)].add(target)
    def ratio_stats(tfmap):
        ratios = [len(v) / promoter_count for v in tfmap.values() if promoter_count]
        return {
            "tfs": len(tfmap),
            "targets": len(set().union(*tfmap.values())) if tfmap else 0,
            "pairs": sum(len(v) for v in tfmap.values()),
            "max_target_ratio": max(ratios) if ratios else 0.0,
            "tfs_over_25pct": sum(1 for r in ratios if r > 0.25),
        }
    after_ns = {tf: ts for tf, ts in tf_targets.items() if tf not in nonspecific}
    sizes = sorted(cluster_sizes.values())
    out = {
        "promoter_count": promoter_count,
        "pairs": {
            "total": len(pairs),
            "tfs": len(tf_targets),
            "targets": one("SELECT count(DISTINCT target_id) FROM pairs"),
            "motif_target_rows": one("SELECT count(*) FROM motif_target"),
            "selected_tf_motif_rows": one("SELECT count(*) FROM tf_motif_selected"),
            "selected_tfs": one("SELECT count(DISTINCT tf_id) FROM tf_motif_selected"),
            "selected_motifs": one("SELECT count(DISTINCT motif_id) FROM tf_motif_selected"),
            "max_target_ratio": max((len(v) / promoter_count for v in tf_targets.values()), default=0.0),
            "tfs_over_25pct": sum(1 for v in tf_targets.values() if len(v) / promoter_count > 0.25),
        },
        "tf_nonspecific": {
            "count": len(nonspecific),
            "max_ratio": one("SELECT max(ratio) FROM tf_nonspecific") if nonspecific else 0.0,
        },
        "after_excluding_nonspecific": ratio_stats(after_ns),
        "tf_clusters": {
            "clusters": len(cluster_sizes),
            "members": len(cluster_rows),
            "non_representatives": len(rep_of),
            "size_distribution": dict(sorted(collections.Counter(sizes).items())),
            "size_summary": qsummary(sizes),
            "examples_multi_member": [
                {"cluster_id": cid, "representative": reps.get(cid),
                 "size": n}
                for cid, n in sorted(cluster_sizes.items(), key=lambda kv: (-kv[1], kv[0]))[:5]
                if n > 1
            ],
        },
        "after_cluster_and_nonspecific": ratio_stats(collapsed),
    }
    conn.close()
    return out


def threshold_stats(path):
    rows = list(read_tsv(path))
    e_vals = [float(r["E_gene"]) for r in rows]
    ic_vals = [float(r["ic_total"]) for r in rows]
    low20 = sorted(rows, key=lambda r: float(r["ic_total"]))[:20]
    return {
        "rows": len(rows),
        "status": dict(collections.Counter(r["status"] for r in rows)),
        "t_counts": dict(collections.Counter(r["t"] for r in rows)),
        "k_counts": dict(collections.Counter(r["k"] for r in rows)),
        "E_gene": qsummary(e_vals),
        "ic_total": qsummary(ic_vals),
        "lowest_ic20": [
            {"motif_id": r["motif_id"], "ic_total": float(r["ic_total"]),
             "E_gene": float(r["E_gene"]), "t": float(r["t"]),
             "k": int(r["k"]), "status": r["status"]}
            for r in low20
        ],
    }


def overlap(a, b):
    inter = a & b
    return {
        "a_pairs": len(a), "b_pairs": len(b), "intersection": len(inter),
        "jaccard": len(inter) / len(a | b) if (a | b) else 1.0,
        "a_retained_in_b": len(inter) / len(a) if a else None,
        "b_retained_in_a": len(inter) / len(b) if b else None,
    }


def load_orthologs(validation_dir, blast_name):
    aliases = {}
    with open(validation_dir / "alias2gene.tsv", encoding="utf-8") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2:
                aliases[parts[0]] = parts[1]
    hits = collections.defaultdict(list)
    blast_path = Path(blast_name)
    if not blast_path.is_absolute():
        blast_path = validation_dir / blast_path
    with open(blast_path, encoding="utf-8") as fh:
        for line in fh:
            q, s, pid, ln, qc, bs, ev = line.rstrip("\n").split("\t")
            hits[q.split(".")[0]].append((float(bs), float(pid), float(qc), s))
    orth = {}
    for agi, records in hits.items():
        best = max(r[0] for r in records)
        orth[agi] = {aliases[s] for bs, pid, cov, s in records
                     if s in aliases and bs >= 0.9 * best and pid >= 40 and cov >= 50}
    return orth


def independent_count(records, threshold):
    intervals = [(start, end) for start, end, p in records if p <= threshold]
    intervals.sort(key=lambda x: (x[1], x[0]))
    count = 0
    last_end = None
    for start, end in intervals:
        if last_end is None or start > last_end:
            count += 1
            last_end = end
    return count


def classify_case(row, orth, selected, thresholds, raw_sites, unreachable):
    tf_genes = sorted(orth.get(row["tf_agi"], set()))
    target_genes = sorted(orth.get(row["target_agi"], set()))
    if not tf_genes or not target_genes:
        return "no projected homolog", []
    combos = [(tf, motif, gene) for tf in tf_genes for motif in sorted(selected.get(tf, set()))
              for gene in target_genes]
    if not combos:
        return "no mapping/policy excluded", combos
    if not any(raw_sites.get((m, g)) for _, m, g in combos):
        if all(m in unreachable for _, m, _ in combos):
            return "all motifs unreachable", combos
        return "no raw site on target", combos
    counts = []
    for _, motif, gene in combos:
        t, k = thresholds[motif][:2]
        counts.append(independent_count(raw_sites.get((motif, gene), []), t) >= k)
    if any(counts):
        return "pass", combos
    passing_raw = [independent_count(raw_sites.get((m, g), []), thresholds[m][0])
                   for _, m, g in combos]
    if all(n == 0 for n in passing_raw):
        return "raw site but fails calibrated t", combos
    return "k only", combos


def verify_sha256sums(directory):
    sums = Path(directory) / "SHA256SUMS"
    if not sums.exists():
        return {"file": str(sums), "present": False}
    import hashlib
    checked = bad = 0
    for line in sums.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        digest, rel = line.split(None, 1)
        p = Path(directory) / rel.strip()
        if not p.exists():
            bad += 1
            continue
        checked += 1
        if hashlib.sha256(p.read_bytes()).hexdigest() != digest:
            bad += 1
    return {"file": str(sums), "present": True, "checked": checked, "bad": bad}


def null_control_summary(null_run, thresholds_alpha, policy_rows):
    selected_rows = list(read_tsv(policy_rows))
    out = {}
    for tag, thr_path in thresholds_alpha.items():
        db_path = null_run / f"background_best08_{tag}.db"
        if not db_path.exists():
            continue
        thr = {r["motif_id"]: float(r["E_gene"]) for r in read_tsv(thr_path)}
        conn = sqlite_ro(db_path)
        promoter_count = conn.execute("SELECT count(*) FROM promoter").fetchone()[0]
        observed_counts = dict(conn.execute(
            "SELECT motif_id, count(*) FROM motif_target GROUP BY motif_id"))
        pairs = conn.execute("SELECT count(*) FROM pairs").fetchone()[0]
        conn.close()
        obs_rates = {m: observed_counts.get(m, 0) / promoter_count for m in thr}
        e_vals = [thr[m] for m in sorted(thr)]
        o_vals = [obs_rates[m] for m in sorted(thr)]
        nz = [(thr[m], obs_rates[m]) for m in sorted(thr) if thr[m] > 0]
        # Pearson correlation over all motifs and over E>0 motifs.
        def pearson(xs, ys):
            if len(xs) < 2:
                return None
            mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
            num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
            den = math.sqrt(sum((x - mx) ** 2 for x in xs) * sum((y - my) ** 2 for y in ys))
            return num / den if den else None
        selected = {r["motif_id"] for r in selected_rows}
        policy_expected_assoc = sum(thr[r["motif_id"]] * promoter_count for r in selected_rows)
        policy_observed_assoc = sum(observed_counts.get(r["motif_id"], 0) for r in selected_rows)
        out[tag] = {
            "db": str(db_path),
            "promoter_count": promoter_count,
            "motif_count": len(thr),
            "sum_E_gene": sum(e_vals),
            "sum_observed_rate": sum(o_vals),
            "expected_gene_admissions": sum(e_vals) * promoter_count,
            "observed_gene_admissions": sum(observed_counts.get(m, 0) for m in thr),
            "observed_over_expected_rate": (
                sum(o_vals) / sum(e_vals) if sum(e_vals) else None),
            "pearson_all": pearson(e_vals, o_vals),
            "pearson_E_positive": pearson([x for x, _ in nz], [y for _, y in nz]),
            "median_observed_over_E_positive": (
                sorted(y / x for x, y in nz)[len(nz) // 2] if nz else None),
            "motifs_E_positive": len(nz),
            "motifs_observed_positive": sum(1 for x in o_vals if x > 0),
            "max_abs_rate_difference": max(
                (abs(o - e) for e, o in zip(e_vals, o_vals)), default=0.0),
            "selected_policy_rows": len(selected_rows),
            "selected_policy_motifs": len(selected),
            "selected_policy_expected_admissions": policy_expected_assoc,
            "selected_policy_observed_admissions": policy_observed_assoc,
            "pairs": pairs,
        }
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sync-root", default=os.environ.get("RSWGCNA_SYNC"),
                    help="rsWGCNA sync root (or set RSWGCNA_SYNC)")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    if not args.sync_root:
        ap.error("--sync-root or RSWGCNA_SYNC is required")
    root = Path(args.sync_root)
    win_t7 = root / "runs/windows-x64/regutrace-pipeline-2026-12-16"
    win_best = root / "runs/windows-x64/regutrace-policy-best08-2026-12-16"
    null_run = root / "runs/windows-x64/regutrace-t7-null-2026-12-16"
    audit_dir = root / "runs/macos-arm64/regutrace-recall-audit-d476337"
    val_dir = root / "reference/regutrace-validation-2026-12-15"
    old_frozen = root / "runs/macos-arm64/regutrace-t7-2026-12-16/scan-darmor/background_alpha005.db"

    def policy_paths(tag, base):
        return {"tag": tag, "alpha005": base / f"background{tag}_alpha005.db",
                "alpha001": base / f"background{tag}_alpha001.db"}
    # Best policy DB names are background_best08_alpha0XX.db; test DBs are background_alpha0XX.db.
    best_dbs = {"alpha005": win_best / "background_best08_alpha005.db",
                "alpha001": win_best / "background_best08_alpha001.db"}
    test_dbs = {"alpha005": win_t7 / "background_alpha005.db",
                "alpha001": win_t7 / "background_alpha001.db"}
    thresholds = {
        "alpha005": threshold_stats(win_t7 / "motif_thresholds_alpha005.tsv"),
        "alpha001": threshold_stats(win_t7 / "motif_thresholds_alpha001.tsv"),
    }
    thresholds_map = {
        tag: {r["motif_id"]: (float(r["t"]), int(r["k"]), r["status"], float(r["E_gene"]))
              for r in read_tsv(win_t7 / f"motif_thresholds_{tag}.tsv")}
        for tag in ("alpha005", "alpha001")
    }

    tf_genes = list(read_tsv(win_t7 / "tf_genes.tsv"))
    tf_map = list(read_tsv(win_t7 / "tf_map.tsv"))
    diag = {r["tf_id"]: r for r in read_tsv(win_t7 / "tf_map.diagnostics.tsv")}
    policy_best = list(read_tsv(win_best / "policy_rows.tsv"))
    policy_test = list(read_tsv(win_t7 / "scan-darmor/policy_rows.tsv"))

    bench = {}
    pair_sets = {}
    metrics = {}
    for policy, dbs in (("best@0.8", best_dbs), ("test", test_dbs)):
        bench[policy] = {}
        for tag, db_path in dbs.items():
            key = f"{policy}:{tag}"
            pair_sets[key] = pair_set(db_path)
            metrics[key] = db_metrics(db_path)
            bench[policy][tag] = {
                "db": str(db_path),
                "metrics": metrics[key],
                "thresholds": {k: thresholds[tag][k] for k in
                               ("rows", "status", "t_counts", "k_counts", "E_gene", "ic_total")},
            }
        for a, b in (("alpha005", "alpha001"),):
            bench[policy]["overlap_alpha005_vs_alpha001"] = overlap(
                pair_sets[f"{policy}:alpha005"], pair_sets[f"{policy}:alpha001"])
    frozen_pairs = pair_set(old_frozen) if old_frozen.exists() else set()
    overlaps_vs_frozen = {
        "frozen_db": str(old_frozen),
        "frozen_pairs": len(frozen_pairs),
        "test:alpha005": overlap(pair_sets["test:alpha005"], frozen_pairs),
        "best@0.8:alpha005": overlap(pair_sets["best@0.8:alpha005"], frozen_pairs),
        "best@0.8:alpha001": overlap(pair_sets["best@0.8:alpha001"], frozen_pairs),
        "best@0.8:alpha005_vs_test:alpha005": overlap(
            pair_sets["best@0.8:alpha005"], pair_sets["test:alpha005"]),
    }

    # ath_vs_darmor.tsv lives in the run validation dir, not the reference dir.
    orth = load_orthologs(win_t7 / "validation", "ath_vs_darmor.tsv")
    val_rows = list(read_tsv(val_dir / "VALIDATION-SET-ATH-v0.tsv"))
    val_status = collections.Counter(r["status"] for r in val_rows)
    raw_sites = collections.defaultdict(list)
    for r in read_tsv(audit_dir / "validation_sites.tsv"):
        raw_sites[(r["motif_id"], r["gene_id"])].append(
            (int(r["start"]), int(r["end"]), float(r["p_value"])))
    unreachable = {r["motif_id"] for r in read_tsv(win_t7 / "scan-darmor/motif_testability.tsv")
                   if r.get("attainable", "").lower() == "false"}
    selected_best = collections.defaultdict(set)
    conn = sqlite_ro(best_dbs["alpha005"])
    for tf, motif in conn.execute("SELECT tf_id, motif_id FROM tf_motif_selected"):
        selected_best[tf].add(motif)
    conn.close()
    selected_test = collections.defaultdict(set)
    conn = sqlite_ro(test_dbs["alpha005"])
    for tf, motif in conn.execute("SELECT tf_id, motif_id FROM tf_motif_selected"):
        selected_test[tf].add(motif)
    conn.close()

    validation = {"counts": dict(val_status), "total_rows": len(val_rows),
                  "recall": {}, "accepted_details": []}
    for status in ("accepted", "literature_supported"):
        validation["recall"][status] = {}
        for key, pairs in pair_sets.items():
            found = 0
            total = 0
            for r in val_rows:
                if r["status"] != status:
                    continue
                total += 1
                tg, gg = orth.get(r["tf_agi"], set()), orth.get(r["target_agi"], set())
                if any((t, g) in pairs for t in tg for g in gg):
                    found += 1
            validation["recall"][status][key] = {"found": found, "total": total}

    for r in val_rows:
        if r["status"] != "accepted":
            continue
        tg = sorted(orth.get(r["tf_agi"], set()))
        gg = sorted(orth.get(r["target_agi"], set()))
        item = {
            "tf_symbol": r["tf_symbol"], "target_symbol": r["target_symbol"],
            "tf_agi": r["tf_agi"], "target_agi": r["target_agi"], "pmid": r["pmid"],
            "tf_genes": tg, "target_genes": gg,
            "hits": {key: any((t, g) in pairs for t in tg for g in gg)
                     for key, pairs in pair_sets.items()},
        }
        reason_best, combos_best = classify_case(
            r, orth, selected_best, thresholds_map["alpha005"], raw_sites, unreachable)
        reason_test, _ = classify_case(
            r, orth, selected_test, thresholds_map["alpha005"], raw_sites, unreachable)
        item["reason_best_alpha005"] = reason_best
        item["reason_test_alpha005"] = reason_test
        # Coverage / missing-reference diagnostics for ortholog TF genes.
        item["tf_diagnostics"] = [
            {"tf_id": tf, "family": diag.get(tf, {}).get("family", ""),
             "mapping_status": diag.get(tf, {}).get("mapping_status", ""),
             "primary_reason": diag.get(tf, {}).get("primary_reason", "")}
            for tf in tg
        ]
        # Sanity: a classified pass should be present in the DB pairs.
        item["best05_pass_matches_db"] = (
            (reason_best == "pass") == item["hits"]["best@0.8:alpha005"])
        validation["accepted_details"].append(item)

    # Additional candidate table is NOT experimental validation, but its T7
    # recall is reported separately as the extended ATRM keyword-candidate layer.
    v1_path = val_dir / "VALIDATION-SET-ATH-v1-ATRM-keyword-candidates.tsv"
    v1_rows = list(read_tsv(v1_path)) if v1_path.exists() else []
    validation["v1_keyword_candidate_rows"] = len(v1_rows)
    # v1 keyword candidates use their own BLASTP results against Darmor peptides
    # (ath_vs_darmor.tsv covers the accepted/literature validation rows).
    mac_t7_val = root / "runs/macos-arm64/regutrace-t7-2026-12-16/validation"
    candidate_orth = orth
    if (mac_t7_val / "atrm_candidates_vs_darmor.tsv").exists():
        candidate_orth = load_orthologs(mac_t7_val, "atrm_candidates_vs_darmor.tsv")
    candidate = {
        "total_rows": len(v1_rows),
        "rows_with_projected_homolog": 0,
        "recall": {},
        "reason_counts": {},
    }
    for key, pairs in pair_sets.items():
        found = 0
        evaluable = 0
        for r in v1_rows:
            tg, gg = (candidate_orth.get(r["tf_agi"], set()),
                      candidate_orth.get(r["target_agi"], set()))
            if not tg or not gg:
                continue
            evaluable += 1
            if any((t, g) in pairs for t in tg for g in gg):
                found += 1
        candidate["recall"][key] = {
            "found": found, "evaluable": evaluable, "total_rows": len(v1_rows)}
    candidate["rows_with_projected_homolog"] = candidate["recall"].get(
        "best@0.8:alpha005", {}).get("evaluable", 0)
    candidate["fixed_policy_k1_alpha005"] = {}
    for policy_name, selected_map in (("best@0.8", selected_best), ("test", selected_test)):
        found = 0
        evaluable = 0
        for r in v1_rows:
            tg, gg = (candidate_orth.get(r["tf_agi"], set()),
                      candidate_orth.get(r["target_agi"], set()))
            if not tg or not gg:
                continue
            evaluable += 1
            hit = False
            for tf in tg:
                for motif in selected_map.get(tf, set()):
                    t = thresholds_map["alpha005"][motif][0]
                    for gene in gg:
                        if independent_count(raw_sites.get((motif, gene), []), t) >= 1:
                            hit = True
                            break
                    if hit:
                        break
                if hit:
                    break
            if hit:
                found += 1
        candidate["fixed_policy_k1_alpha005"][policy_name] = {
            "found": found, "evaluable": evaluable}
    for policy_name, selected_map in (("best@0.8", selected_best), ("test", selected_test)):
        for tag in ("alpha005", "alpha001"):
            key = f"{policy_name}:{tag}"
            counts = collections.Counter()
            for r in v1_rows:
                reason, _ = classify_case(
                    r, candidate_orth, selected_map, thresholds_map[tag],
                    raw_sites, unreachable)
                counts[reason] += 1
            candidate["reason_counts"][key] = dict(counts)
    validation["atrm_keyword_candidates"] = candidate

    null = null_control_summary(null_run, {
        "alpha005": win_t7 / "motif_thresholds_alpha005.tsv",
        "alpha001": win_t7 / "motif_thresholds_alpha001.tsv",
    }, win_best / "policy_rows.tsv") if null_run.exists() else {}

    # Measurement JSONs from the null-control runs (and any additional measure files).
    measurements = {}
    for p in sorted(null_run.glob("logs/*.measure.json")):
        try:
            d = json.loads(p.read_text(encoding="utf-8"))
            measurements[d.get("label", p.stem)] = {
                "wall_seconds": d.get("wall_seconds"),
                "peak_working_set_mib": d.get("peak_working_set_mib"),
                "exit_code": d.get("exit_code"),
            }
        except Exception:
            pass
    scan_manifest = json.loads((win_t7 / "scan-darmor/scan-manifest.json").read_text(encoding="utf-8"))
    null_manifest_path = null_run / "scan-darmor/scan-manifest.json"
    null_manifest = (json.loads(null_manifest_path.read_text(encoding="utf-8"))
                     if null_manifest_path.exists() else {})
    timings_txt = win_t7 / "logs/timings.txt"
    if timings_txt.exists():
        measurements["main_t7_run_timings_txt"] = timings_txt.read_text(encoding="utf-8")

    result = {
        "software": {"regutrace_commit": "d476337838f3a6a0558024bad9b6dec2c90e2172"},
        "inputs": {
            "t7_sha256": verify_sha256sums(root / "reference/regutrace-t7-2026-12-16"),
            "validation_sha256": verify_sha256sums(val_dir),
            "scan_manifest": {
                "promoters": scan_manifest.get("promoters"),
                "sites": scan_manifest.get("sites"),
                "testability": scan_manifest.get("testability"),
                "motifs": scan_manifest.get("motifs"),
                "background": scan_manifest.get("background"),
                "runtime": scan_manifest.get("runtime"),
            },
            "tf_genes": {
                "total": len(tf_genes),
                "by_status": dict(collections.Counter(r["identification_status"] for r in tf_genes)),
            },
            "tf_map": {
                "rows": len(tf_map),
                "distinct_tfs": len({r["tf_id"] for r in tf_map}),
                "distinct_motifs": len({r["motif_id"] for r in tf_map}),
                "methods": dict(collections.Counter(r["mapping_method"] for r in tf_map)),
            },
            "policy_rows": {
                "best@0.8": len(policy_best),
                "test": len(policy_test),
            },
            "motif_testability": scan_manifest.get("testability"),
            "null_scan_manifest": {
                "promoters": null_manifest.get("promoters"),
                "sites": null_manifest.get("sites"),
                "testability": null_manifest.get("testability"),
                "background": null_manifest.get("background"),
                "runtime": null_manifest.get("runtime"),
            } if null_manifest else {},
        },
        "benchmark": bench,
        "overlaps_vs_frozen": overlaps_vs_frozen,
        "thresholds": thresholds,
        "validation": validation,
        "null_control": null,
        "measurements": measurements,
    }
    Path(args.out).write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n",
                              encoding="utf-8")
    print(json.dumps({
        "out": args.out,
        "recall": validation["recall"],
        "null_control_keys": sorted(null.keys()),
        "overlaps": overlaps_vs_frozen,
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
