# Phase 7 scripts

Reproducible, read-only analysis scripts for the Phase 7 scientific audits. They use
only the Python standard library and read existing sync-drive run artifacts; they do not
rescan promoters or change ReguTrace outputs/schema/defaults.

- `t7_benchmark.py` — T7 benchmark metrics (best@0.8 and test policy, α=0.05/0.01),
  E_gene/IC distributions, pairwise overlap with the frozen baseline, validation recall
  and accepted-pair failure reasons, randomized-control admission vs E_gene, input
  SHA-256 verification. Usage:
  `python scripts/phase7/t7_benchmark.py --sync-root /path/to/rsWGCNA --out t7_results.json`
- `family_coverage.py` — per-family plant TF mapping coverage from `tf_genes.tsv`,
  `tf_map.tsv`, `tf_map.diagnostics.tsv`, `reference-map.tsv` and best@0.8 policy rows.
  Usage:
  `python scripts/phase7/family_coverage.py --tf-genes ... --tf-map ... --diagnostics ... --reference-map ... --policy-rows ... --out-tsv ... --out-json ...`
- `test_phase7.py` — unit tests for interval counting, quartiles, dinucleotide shuffle
  preservation and validation reason classification:
  `python -m unittest scripts.phase7.test_phase7`

Related: `scripts/phase5/null_shuffle.py` was extended (backward-compatible defaults)
to accept gzip promoter FASTA, `--limit 0` / `--min-length 0` for all promoters, and
`--verify` to assert exact dinucleotide preservation for every sequence. It generated
the 101,040-promoter shuffled negative control described in
`docs/development/phase7-t7-validation.md`.

Reports (checked into repository docs):
`docs/development/phase7-t7-validation.md`, `phase7-family-coverage.md` (+ `.tsv`),
`phase7-repository-audit.md`, `phase7-ui-refinement-plan.md`.
