#!/usr/bin/env python3
"""Replay a single-motif fallback on a frozen Phase 5 best policy."""

import argparse
import csv
import json
import sqlite3
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "phase5"))
from aggregate_audit import dedup_exact, group_rows, read_coord_map


def choose_motif(selection, coordinate, hashes, testability):
    """Return the motif for a singleton best selection and the decision reason."""
    motif, role, source = selection
    if testability.get(motif) != "threshold_unattainable":
        return motif, "unchanged"
    if role != "exploratory" or source != "coordinate_rerun":
        return motif, "no_coordinate_selection"

    exploratory = [r for r in coordinate if r["mapping_status"] == "dbd_exploratory"]
    matching = [g for g in group_rows(exploratory, 0.8)
                if any(r["motif_id"] == motif for r in g)]
    if len(matching) != 1:
        return motif, "coordinate_group_unresolved"

    def rank(row):
        return row["_rank"], row["motif_id"]

    group = matching[0]
    original = max(dedup_exact(group, hashes), key=rank)
    if original["motif_id"] != motif:
        return motif, "frozen_ranking_unreproduced"

    eligible = [r for r in group if testability.get(r["motif_id"]) == "attainable"]
    alternative = max(dedup_exact(eligible, hashes), key=rank, default=None)
    if alternative is None:
        return motif, "no_attainable_alternative"
    return alternative["motif_id"], "selected_alternative"


def load_scan(scan_dir):
    mode = "empirical_promoter_strand_symmetric"
    manifest = json.loads((scan_dir / "scan-manifest.json").read_text(encoding="utf-8"))
    threshold = manifest["thresholds"]["requested_pvalue"]
    if (manifest["background"]["mode"] != mode or not manifest["null_model"]["calibrated"]
            or manifest["sites_only"] or manifest["inputs"]["tf_map"] is not None
            or manifest["thresholds"]["min_score"] is not None):
        raise ValueError("Expected a calibrated motif-level empirical evidence scan without a score cutoff")

    testability = {}
    with (scan_dir / "motif-testability.tsv").open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            motif = row["motif_id"]
            if (motif in testability or row["background_mode"] != mode
                    or float(row["requested_pvalue"]) != threshold):
                raise ValueError(f"Inconsistent testability data for {motif}")
            status = row["status"]
            if status in ("significant_hits", "no_significant_hits") and row["attainable"] == "true":
                status = "attainable"
            testability[motif] = status

    targets = {}
    row_count = 0
    with (scan_dir / "evidence.tsv").open(encoding="utf-8") as handle:
        header = next(handle).rstrip("\r\n").split("\t")
        motif_col = header.index("motif_id")
        target_col = header.index("target_id")
        for row_count, line in enumerate(handle, 1):
            fields = line.split("\t")
            motif = fields[motif_col]
            gene = fields[target_col].split("|", 1)[0]
            targets.setdefault(motif, set()).add(gene)

    if (row_count != manifest["sites"]["evidence_rows"]
            or len(testability) != manifest["testability"]["mapped_motif_ids"]
            or len(targets) != manifest["testability"]["motifs_with_hits"]
            or any(testability.get(motif) != "attainable" for motif in targets)):
        raise ValueError("Evidence, testability table and manifest disagree")
    return manifest, testability, targets


def replay(db, scan_dir, output):
    manifest, testability, targets = load_scan(scan_dir)
    with sqlite3.connect(db.resolve().as_uri() + "?mode=ro", uri=True) as conn:
        config = conn.execute(
            "SELECT policy_version FROM tf_motif_policy_config WHERE policy='best'"
        ).fetchone()
        if config != ("phase5-v1",):
            raise ValueError("Expected the frozen phase5-v1 best policy")
        by_tf = {}
        for tf, motif, role, source in conn.execute(
            """SELECT tf_id, motif_id, selection_role, selection_source
               FROM tf_motif_policy WHERE policy='best' ORDER BY tf_id, selection_order"""
        ):
            by_tf.setdefault(tf, []).append((motif, role, source))
        cohort = {tf for (tf,) in conn.execute("SELECT DISTINCT tf_id FROM pairs")}
        if not cohort or not cohort <= by_tf.keys():
            raise ValueError("Frozen pairs do not match the best policy")
        hashes = dict(conn.execute("SELECT motif_id, pwm_hash FROM motif_registry WHERE pwm_hash != ''"))
        cur = conn.execute("SELECT * FROM tf_motif_coordinate")
        with tempfile.TemporaryDirectory() as scratch:
            path = Path(scratch) / "coordinate.tsv"
            with path.open("w", encoding="utf-8", newline="") as handle:
                writer = csv.writer(handle, delimiter="\t")
                writer.writerow(col[0] for col in cur.description)
                writer.writerows(cur)
            coordinate = read_coord_map(path)

    decisions = []
    baseline_covered = proposed_covered = 0
    baseline_pairs = proposed_pairs = 0
    for tf, selections in by_tf.items():
        baseline = [m for m, _, _ in selections]
        proposed, reason = baseline, "multiple_best_motifs"
        if len(selections) == 1:
            motif, reason = choose_motif(selections[0], coordinate.get(tf, ()), hashes, testability)
            proposed = [motif]

        if len(baseline) == 1:
            before = len(targets.get(baseline[0], ()))
            after = len(targets.get(proposed[0], ()))
        else:
            before = after = len(set().union(*(targets.get(m, ()) for m in baseline)))
        if tf in cohort:
            baseline_covered += before > 0
            proposed_covered += after > 0
            baseline_pairs += before
            proposed_pairs += after
        decisions.append({
            "tf_id": tf,
            "in_frozen_cohort": int(tf in cohort),
            "frozen_best_motifs": ";".join(baseline),
            "proposed_motifs": ";".join(proposed),
            "decision": reason,
            "baseline_targets": before,
            "proposed_targets": after,
        })

    summary = {
        "policy": "phase6-empirical-fallback-replay-v1",
        "frozen_db": str(db.resolve()),
        "scan_dir": str(scan_dir.resolve()),
        "requested_pvalue": manifest["thresholds"]["requested_pvalue"],
        "background": manifest["background"],
        "frozen_cohort": len(cohort),
        "baseline_with_targets": baseline_covered,
        "proposed_with_targets": proposed_covered,
        "baseline_pairs": baseline_pairs,
        "proposed_pairs": proposed_pairs,
    }
    output.mkdir(parents=True)
    with (output / "motif-decisions.tsv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(decisions[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(decisions)
    (output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--frozen-db", required=True, type=Path)
    parser.add_argument("--scan-dir", required=True, type=Path)
    parser.add_argument("--out-dir", required=True, type=Path)
    args = parser.parse_args()
    replay(args.frozen_db, args.scan_dir, args.out_dir)


if __name__ == "__main__":
    main()
