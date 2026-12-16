# Phase 1: default TF–target relations (2026-12-17)

Branch `explore/pfam-pack`; implementation on top of `83acd10` (phase7 freeze).
Commits were made locally without merge/branch switch; on 2026-12-17 the user
authorized pushing to the cloud for office handoff (`explore/pfam-pack`, the
frozen `main`, and tag `regutrace-phase7-freeze`). Dashboard repo was untouched
by this phase; its Phase 2 reader consumes the final DB + `module-prior` sidecar.

## Delivered

- `crates/regutrace-cli/src/relations.rs` — `regutrace relations` finalize
  stage, final-relations `validate-db` support, synthetic + opt-in real-DB
  acceptance tests.
- `crates/regutrace-cli/src/module_prior.rs` — final relations layer reader
  (`--require-relations`, `--include-extended`, `prior_layer`, `layer`,
  `layer_counts`, `excluded`, `catalogue_*`, `edges`, relation row fields,
  promoter-based enrichment) with the legacy `pairs` path kept for audit.
- `crates/regutrace-cli/src/pipeline.rs` — default window 500+100, pack
  window precedence, thresholds stage (`--thresholds-alpha`, default 0.05),
  `motif_thresholds.tsv` + `thresholds-motifs.jaspar`, pipeline-report
  window/thresholds/background parameters.
- `crates/regutrace-cli/src/thresholds.rs` — reads scan-format promoter FASTA
  headers directly via `fasta::promoter_gene_id`; write→read test.
- `crates/regutrace-core/src/{fasta,promoter}.rs` — `promoter_gene_id` and
  shared `promoter::write_fasta` (scan producer format).
- `crates/regutrace-cli/src/main.rs` — `relations` dispatch/usage,
  `validate-db` final relations schema branch, scan default 500+100.
- `README.md`, `NEWS.md` — usage/rules/contract summary.

## Finalize rules (single implementation)

Strict mapping only (`tf_motif.mapping_status` empty +
`mapping_method=reciprocal_protein_similarity` → `strict_rbh`;
`reciprocal_protein_tied_candidate` → tied, excluded); representative cluster
members only; default `target_count / COUNT(*) FROM promoter <= 0.02`; extended
`<= 0.10`; per-TF cap 2,000 by `best_p ASC, n_sites DESC, target_id ASC`;
`overbroad = tf_nonspecific OR target_fraction > 0.10 OR target_count > 10,000`;
`broad = 2% < target_fraction <= 10%` (factual flag). No global `n_sites>=2`
filter: default naturally has `n_sites>=2`, extended retains k=1 motif rows
(27,491 rows with `n_sites<2` in the current data).

`n_sites` = independent site count of the strongest supporting motif (lowest
motif `best_p`, most sites, motif id); `n_supporting_motifs` = number of
selected motifs supporting the TF–target (joined from `tf_motif_selected` +
`motif_target`). `mapping_tier` strict_rbh=high/calibrated=medium/exploratory=low;
`site_tier` high iff `best_p <= t/100`; `confidence_label=min(mapping_tier,
site_tier)`; `stat_weight=clamp(log10(t/best_p),0,4)`. `t` comes from the
thresholds file; every selected motif needs a threshold row or finalize fails.

## Real-data acceptance (500+100, alpha 0.05)

Input:
`runs/windows-x64/regutrace-plantregmap-500-100-2026-12-16/background_best08_alpha005.db`
(untouched; byte-identical before/after) and
`motif_thresholds_alpha005.tsv` (467 selected motifs: k=2 389, k=1 78; all
status `decoy`).

Output:
`runs/windows-x64/regutrace-relations-best08-500-100-2026-12-17/`
(`tf_target_relations.tsv`, `tf_target_relations.extended.tsv`,
`tf_target_relations.full.tsv`, `tf_catalogue.tsv`, `manifest.json`,
`tf_target_relations.db`).

Command:

```powershell
regutrace relations `
  --db <...>\background_best08_alpha005.db `
  --out-dir <...>\regutrace-relations-best08-500-100-2026-12-17 `
  --thresholds <...>\motif_thresholds_alpha005.tsv `
  --promoter-upstream 500 --promoter-downstream 100 --alpha 0.05 `
  --pack-version plant-jaspar-2024-rbh --full
```

| layer | TFs | pairs | capped TFs | high | medium |
|---|---:|---:|---:|---:|---:|
| default | 260 | 237,311 | 2 | 7,204 | 230,107 |
| extended | 365 | 447,311 | 107 | 36,701 | 410,610 |
| full | 411 | 1,030,168 | 0 | — | — |

Capped default TFs: `BnaA09g39870D` (2,017→2,000), `BnaC02g39310D`
(2,009→2,000). Extended truncated TFs: 107. Catalogue: 6,028 rows;
in_default 260, in_extended 365, in_full 411. Excluded reasons: overbroad 21,
broad 105, cluster_nonrepresentative 25, no_target 56, no_motif 5,301,
ambiguous 191, tied 69 (empty for 260 default members). Default max
`target_fraction` 0.0199624; extended max 0.0971991. Default `stat_weight`
min 0.000212, max 4.0, 169 rows clamped at 4. `n_sites<2`: default 0, extended
27,491.

`high=7,204` is the exact `best_p <= 1e-4/100` count; the data has no row with
`best_p == 1e-6` (so a strict `<` would give the same 7,204). The previously
estimated "~7,199" was approximate.

Window: source DB `meta` still says 1000/0 (stale from the earlier run); the
manifest and SQLite record 500/100 from explicit flags and warn about the
mismatch. No raw DB rewrite.

Manifest: `outputs` lists final filenames with SHA-256/bytes matching the
actual files; rules/confidence/cap/alpha/policy/motif-library hashes, threshold
k/status counts, counts, excluded breakdown, validation counters and warnings
are recorded. SQLite has `tf_target_relations`, `tf_target_relations_extended`,
`tf_target_relations_full`, `tf_catalogue`, `promoter` (101,040 gene IDs),
`meta`; `schema_version=regutrace-tf-target-relations-v1`. The manifest copy
embedded in `meta` omits the DB file's own hash (self-reference); `manifest.json`
has the final hash.

`--pack-version <label>` records the reference-pack label in
`manifest.pack.pack_version` and SQLite `meta.pack_version` (the background DB
has no pack-version column). The 500+100 output is labelled
`plant-jaspar-2024-rbh`; omitting the flag yields `null` in the manifest and
`unknown` in meta.

`validate-db` on final DB:
`valid TF-target relations database (default 260 TFs / 237311 pairs; extended
365 TFs / 447311 pairs; catalogue 6028 TFs (...))`; raw DB still
`valid schema-v3 regulatory background database`.

## Module prior sidecar

`module-prior --db tf_target_relations.db --targets ... --universe ... --out
... --require-relations` reads only `tf_target_relations`; `--include-extended`
reads only `tf_target_relations_extended` (and adds an explicit warning).
`--require-relations` on a raw `pairs` DB fails with "raw pairs are not an
accepted default prior; import final tf_target_relations.db...". Enrichment is
the same one-sided Fisher + BH over the network∩scanned universe using the
selected layer's targets; the copied `promoter` table keeps
`enrichment_available=true`. `excluded` includes the seven reason keys plus
`in_default`/`in_extended`; `edges` is capped at 50,000 with
`edges_truncated`. Smoke on real DB (universe 3,000 targets, module 200):
default rows 226 / edges 793; extended rows 331 / edges 1,456.

## Verification

- `cargo test --workspace`: 70 CLI unit + 9 `tests/cli.rs` + 2
  `tests/phase3.rs` + 88 core = 169 passed, 0 failed.
- Real-data acceptance (opt-in):
  `$env:REGUTRACE_ACCEPTANCE_DB=<500+100 db>; cargo test --release -p
  regutrace-cli --bin regutrace acceptance_real_500_100_counts -- --nocapture`
  → passed (asserts counts, labels, caps, exclusions, raw hash unchanged,
  `validate-db`).
- Synthetic fixture test covers every exclusion reason, 2%/10% boundaries,
  cap/tie ordering, confidence/weight/rank fields, window/alpha/warning,
  manifest hashes, `validate-db`, deterministic reruns (TSVs + manifest
  ignoring `runtime_seconds` + DB table dumps), and hard failure on a missing
  selected-motif threshold.
- `thresholds` write→read test: `promoter::write_fasta` →
  `>gene|chrom:start-end(strand)` → `thresholds run` → valid TSV.
- `pipeline` window precedence + motif-subset writer unit tests.
- `cargo check -p regutrace-cli`: clean (no warnings).
- `git diff --check`: clean; all changed files UTF-8 without BOM; encoding
  audit found no mojibake.

## Not run / limitations

- A full `regutrace pipeline` end-to-end run (HMMER/BLASTP + reference pack,
  then ~11 min thresholds) was **not** executed in this phase. Its new stages
  are covered by unit tests, `cargo` compilation and the same `thresholds`
  runner already validated in the 500+100 run; run one end-to-end job before
  release if a dashboard pipeline job is part of acceptance.
- `--alpha` is recorded from the CLI; the thresholds TSV has no alpha column,
  so mismatched alpha files are not detectable by finalize (documented in
  manifest).
- `target_symbol` is empty in the source `pairs` table; the relations fall back
  to `target_id` and record a warning (no annotation table exists in the DB).
- The sample provenance estimate high≈7,199 was approximate; exact rule count
  is 7,204 high / 230,107 medium (sum 237,311).

## Code review (2026-12-17, `reviewer-phase1`)

Reviewed `229e880` with `code-review-skill`; the review report (scope, findings,
verification, residual items) is at
`_rsWGCNA-local/reviews/phase1-review.md`. Review fixes in the follow-up commit:

- **`manifest.pack.policy_config` was always null (lead-reported, verified).**
  The lookup used `WHERE policy = meta.policy` (`best@0.8`) while
  `tf_motif_policy_config.policy` stores the short family `best` (the versioned
  label is in `policy_version`). Finalize now matches exact `policy_version`
  first, then exact/short policy (`best`, derived from the `@` label) and
  records `pack.policy_config_match`; missing table/row adds a warning instead
  of silently writing null. The 500+100 and clean-pack DBs both store
  `policy='best'` + a matching `policy_version`, so both are covered. Re-running
  the 500+100 finalize produces the same TSV counts/hashes with
  `policy_config_match=policy_version=best@0.8-darmor-2026-12-16` and the
  config row (`overlap_threshold=0.8`, `row_count=467`, source hash) present.
- **Thresholds null model diverged from the scan in uniform mode.**
  `thresholds` parsed `--background` but left the mode at `empirical`, while
  `pipeline` forwarded only `--background` in uniform mode (`pipeline` now
  forwards `--background-mode` explicitly too). An explicit `--background`
  now selects `uniform` in `thresholds` (same rule as `scan`), and passing it
  with a non-uniform `--background-mode` is rejected. Empirical /
  `empirical_markov1` still derive the same promoter-composition null in both
  stages.
- **`module-prior` advertised `>=2 sites` for the extended layer.** Extended
  deliberately retains k=1 motif rows with `n_sites=1` (27,491 rows in the
  500+100 DB), while `layer.min_sites` came from `min_sites_per_motif=2` and the
  dashboard renders any non-null value as `>=N sites`. `min_sites` is now
  emitted only for the default layer; extended omits it. Default still reports
  `min_sites=2`; no Go contract field is required (the dashboard's real-DB test
  does not assert `MinSites`).
- **`validate-db` did not check the audit/full layer.** When
  `--full` is emitted, `validate-db` now checks `tf_target_relations_full`
  columns/types, `tf_catalogue.in_full` membership both ways, contiguous
  ranks/`n_targets_before_cap`, `truncated=0`, and the `meta.counts.full`
  pair/TF counts; it also rejects a missing/unexpected full table.
- **Multi-motif consistency check false positive.** `pairs.n_sites` is the SUM
  over supporting motifs while the relation row's `n_sites` is the strongest
  motif's count; comparing the two flagged every correct multi-motif TF. The
  check now compares `pairs.n_sites` to the joined supporting-motif sum; a
  synthetic multi-motif test covers `n_supporting_motifs`, strongest-motif
  `n_sites`, tie-breaks (`best_p`, `n_sites DESC`, `motif_id ASC`), `best_score`
  max, threshold/tier/weight.
- **Small hardening:** `promoters_from_fasta` returns `Result` (no unwrap on a
  missing sequence); the motif-subset mismatch maths cannot underflow and its
  message says "mapped" (the scan skips motifs absent from the library);
  `module_prior` no longer unwraps serialization / enrichment p-values.

Review verification after fixes: `cargo test --workspace` **75 CLI unit +
9 `tests/cli.rs` + 2 `tests/phase3.rs` + 88 core = 174 passed, 0 failed**;
`cargo check --workspace --all-targets` clean (no warnings);
`cargo clippy`/`cargo fmt` unavailable (components not installed in this
toolchain); `git diff --check` clean.

Real 500+100 acceptance re-run into an independent temp out-dir (raw DB and
the implementer's output directory untouched) passed in 68s: default 260 /
237,311 (2 capped; high 7,204 / medium 230,107), extended 365 / 447,311
(107 capped), full 411 / 1,030,168, catalogue 6,028, excluded unchanged,
`pair_consistency_mismatches=0`, manifest hashes/bytes match every output,
raw DB SHA-256 unchanged, and `pack.policy_config_match` populated. The
existing 500+100 output directory was **not** overwritten: its manifest still
has `policy_config: null` and its embedded DB manifest predates this fix;
regenerate it with the fixed binary (`relations ... --pack-version
plant-jaspar-2024-rbh --full`) before publishing. The clean-pack
`plant-pfam-jaspar-v1` relations run likewise needs a re-run to pick up
`policy_config`; its counts are unchanged by these fixes.
