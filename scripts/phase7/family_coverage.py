#!/usr/bin/env python3
"""Family-level plant TF-motif mapping coverage audit.

Reads the existing T7 run artifacts (no rescanning or remapping) and emits a
per-family table plus a JSON summary.  It keeps strict reciprocal mappings,
tied candidates, and identification-ambiguous catalogue rows separate; an
unmapped TF is a coverage limitation, not evidence that the TF lacks a motif.
"""
import argparse
import collections
import csv
import json
from pathlib import Path


def rows(path):
    with open(path, encoding="utf-8", newline="") as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def pct(n, d):
    return (100.0 * n / d) if d else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tf-genes", required=True)
    ap.add_argument("--tf-map", required=True)
    ap.add_argument("--diagnostics", required=True)
    ap.add_argument("--reference-map", required=True)
    ap.add_argument("--policy-rows", required=True,
                    help="best@0.8 policy rows (or any selected policy table)")
    ap.add_argument("--out-tsv", required=True)
    ap.add_argument("--out-json", required=True)
    args = ap.parse_args()

    genes = list(rows(args.tf_genes))
    tf_map = list(rows(args.tf_map))
    diag = {r["tf_id"]: r for r in rows(args.diagnostics)}
    ref = list(rows(args.reference_map))
    policy = list(rows(args.policy_rows))

    family_of = {r["gene_id"]: r["family"] for r in genes}
    status_of = {r["gene_id"]: r["identification_status"] for r in genes}

    # Reference donor catalogue per exact family label.
    ref_by_family = collections.defaultdict(list)
    for r in ref:
        ref_by_family[r["family"]].append(r)

    families = sorted(set(family_of.values()) | set(ref_by_family))
    stats = {}
    for fam in families:
        fgenes = [r for r in genes if r["family"] == fam]
        identified = [r for r in fgenes if r["identification_status"] == "identified"]
        ambiguous = [r for r in fgenes if r["identification_status"] != "identified"]
        strict = [r for r in tf_map if r["mapping_method"] == "reciprocal_protein_similarity"
                  and family_of.get(r["tf_id"]) == fam]
        tied = [r for r in tf_map if r["mapping_method"] == "reciprocal_protein_tied_candidate"
                and family_of.get(r["tf_id"]) == fam]
        selected = [r for r in policy if family_of.get(r["tf_id"]) == fam]
        selected_tfs = {r["tf_id"] for r in selected}
        mapped_any = {r["tf_id"] for r in strict + tied}
        unmapped_any = [r for r in identified if r["gene_id"] not in mapped_any]
        reasons = collections.Counter(
            diag[g["gene_id"]]["primary_reason"]
            for g in fgenes if g["gene_id"] in diag
        )
        donors = ref_by_family.get(fam, [])
        species = sorted({r["reference_species"] for r in donors})
        methods = collections.Counter(r["mapping_method"] for r in strict + tied)
        row = {
            "family": fam,
            "total_catalogue_genes": len(fgenes),
            "identified_genes": len(identified),
            "ambiguous_identification": len(ambiguous),
            "strict_mapped_tfs": len({r["tf_id"] for r in strict}),
            "tied_candidate_tfs": len({r["tf_id"] for r in tied}),
            "any_candidate_mapped_tfs": len(mapped_any),
            "unmapped_identified_tfs": len(unmapped_any),
            "best_policy_selected_tfs": len(selected_tfs),
            "best_policy_selected_motifs": len({r["motif_id"] for r in selected}),
            "strict_mapping_rate_pct": pct(len({r["tf_id"] for r in strict}), len(identified)),
            "any_candidate_mapping_rate_pct": pct(len(mapped_any), len(identified)),
            "best_policy_coverage_pct": pct(len(selected_tfs), len(identified)),
            "donor_count": len(donors),
            "donor_motif_count": len({r["motif_id"] for r in donors}),
            "donor_species_count": len(species),
            "donor_species": ";".join(species),
            "mapping_methods": ";".join(f"{k}:{v}" for k, v in sorted(methods.items())),
            "top_primary_reasons": ";".join(f"{k}:{v}" for k, v in reasons.most_common(4)),
        }
        stats[fam] = row

    checked_columns = [
        "family", "total_catalogue_genes", "identified_genes", "ambiguous_identification",
        "strict_mapped_tfs", "tied_candidate_tfs", "any_candidate_mapped_tfs",
        "unmapped_identified_tfs", "best_policy_selected_tfs",
        "best_policy_selected_motifs", "strict_mapping_rate_pct",
        "any_candidate_mapping_rate_pct", "best_policy_coverage_pct",
        "donor_count", "donor_motif_count", "donor_species_count", "donor_species",
        "mapping_methods", "top_primary_reasons",
    ]
    order = sorted(
        stats.values(),
        key=lambda r: (-r["identified_genes"], r["family"]),
    )
    out_tsv = Path(args.out_tsv)
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    with open(out_tsv, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=checked_columns, delimiter="\t",
                           lineterminator="\n")
        w.writeheader()
        w.writerows(order)

    identified_total = sum(r["identified_genes"] for r in order)
    strict_total = sum(r["strict_mapped_tfs"] for r in order)
    tied_total = sum(r["tied_candidate_tfs"] for r in order)
    any_total = sum(r["any_candidate_mapped_tfs"] for r in order)
    selected_total = sum(r["best_policy_selected_tfs"] for r in order)

    zero_donor = [r for r in order if r["identified_genes"] > 0 and r["donor_count"] == 0]
    has_donor_zero_mapped = [
        r for r in order if r["identified_genes"] > 0 and r["donor_count"] > 0
        and r["strict_mapped_tfs"] == 0
    ]
    poor_with_donor = sorted(
        [r for r in order if r["identified_genes"] > 0 and r["donor_count"] > 0
         and 0 < r["strict_mapping_rate_pct"] < 10.0],
        key=lambda r: (r["strict_mapping_rate_pct"], -r["identified_genes"]),
    )

    summary = {
        "inputs": {
            "tf_genes": str(args.tf_genes), "tf_map": str(args.tf_map),
            "diagnostics": str(args.diagnostics), "reference_map": str(args.reference_map),
            "policy_rows": str(args.policy_rows),
        },
        "global": {
            "catalogue_genes": len(genes),
            "identified_genes": identified_total,
            "ambiguous_identification": len(genes) - identified_total,
            "tf_map_rows": len(tf_map),
            "tf_map_distinct_tfs": len({r["tf_id"] for r in tf_map}),
            "strict_mapped_tfs": strict_total,
            "tied_candidate_tfs": tied_total,
            "any_candidate_mapped_tfs": any_total,
            "best_policy_selected_tfs": len({r["tf_id"] for r in policy}),
            "best_policy_rows": len(policy),
            "reference_donors": len(ref),
            "reference_donor_motifs": len({r["motif_id"] for r in ref}),
            "reference_donor_species": len({r["reference_species"] for r in ref}),
            "family_labels_in_catalogue": len(family_of and set(family_of.values())),
            "family_labels_in_reference": len(set(ref_by_family)),
            "strict_mapping_rate_pct": pct(strict_total, identified_total),
            "any_candidate_mapping_rate_pct": pct(any_total, identified_total),
            "best_policy_coverage_pct": pct(
                len({r["tf_id"] for r in policy}), identified_total),
            "dbd_calibrated_mappings_in_this_run": 0,
            "dbd_exploratory_mappings_in_this_run": 0,
        },
        "families": order,
        "zero_donor_families": [r["family"] for r in zero_donor],
        "has_donor_but_zero_strict_mapped": [r["family"] for r in has_donor_zero_mapped],
        "poor_coverage_with_donor_lt10pct": [
            {"family": r["family"], "identified": r["identified_genes"],
             "strict_mapped": r["strict_mapped_tfs"],
             "strict_rate_pct": round(r["strict_mapping_rate_pct"], 2)}
            for r in poor_with_donor
        ],
    }
    Path(args.out_json).write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({k: summary[k] for k in (
        "global", "zero_donor_families", "has_donor_but_zero_strict_mapped",
        "poor_coverage_with_donor_lt10pct")}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
