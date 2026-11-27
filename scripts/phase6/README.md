# Phase 6 testability fallback replay

Run the proposed single-motif fallback against a frozen Phase 5 SQLite
background and the output of an empirical motif-level scan.

```bash
python3 scripts/phase6/replay_testability_fallback.py \
  --frozen-db path/to/hf1-background.db \
  --scan-dir path/to/scan \
  --out-dir path/to/new-replay-directory
```

The scan directory must contain `scan-manifest.json`, `motif-testability.tsv`
and `evidence.tsv` from the same calibrated empirical scan with no TF map or
minimum score override. Use the same motif library and promoter inputs as the
comparison baseline. The command reads the SQLite background in read-only mode.

The replay considers a TF for substitution when the frozen best policy selected
one exploratory motif from the coordinate rerun, and the scan explicitly flags
that motif as threshold-unattainable. It reuses the Phase 5 grouping at 0.8 DBD
overlap, exact PWM deduplication and alignment ranking. If it can verify the
original top motif in a unique coordinate group, it ranks the attainable motifs
in that group and selects one. Selection depends on attainability and alignment
rank. The replay counts candidate targets after selection, including zero-hit
alternatives. Missing motifs, base-map selections, fixed selections, and TFs
with multiple frozen best motifs retain the frozen mapping.

`motif-decisions.tsv` records the original and proposed motifs, reason, and
candidate-target count for each mapped TF. `summary.json` reports coverage and
TF–target pair counts on the original cohort defined by the frozen `pairs`
table. Use a new output directory for each run.

This is an opt-in analysis command. The original implementation and acceptance
remain frozen. HF1 replay uses the same data that motivated the fallback.
Validate target quality on independent evidence before promoting this rule to
the release policy.
