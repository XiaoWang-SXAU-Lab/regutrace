# Phase 7 repository audit and baseline

**Date:** 2026-12-16  
**Scope:** `regutrace`, `wgcna-dashboard`, `rs_WGCNA` local Git worktrees (`~/Bio-info-PRJ/*`).

## 1. Checkouts, worktrees and history

| Repo | Branch | HEAD | Worktree |
|---|---|---|---|
| regutrace | `main` | `d476337838f3a6a0558024bad9b6dec2c90e2172` | clean at audit start; Phase 7 scripts/docs are added in this task |
| wgcna-dashboard | `explore/project-copilot` | `87ca15ab2d49a3921b7fbf01dd225062a97dc119` | only pre-existing 0-byte untracked `frontend/_tmp_16_1fc2eb270591a453a55282bbed919652`; not changed |
| rs_WGCNA | `explore/project-copilot` | `3c83553cd37d01e13533e5d312f46ad12af72496` | clean; not changed |

Recent regutrace history 2026-12-16 (newest first): `d476337` (thresholds share decoys
across motifs + skip unattainable scans, adds `Scanner::can_reach`), `34e6495` (exact
scan early pruning), `4b8998c` (rayon parallel thresholds + `--threads`), `db692ef`
(handoff acceptance record), `e5808f9` (T1–T5 handoff), `b21815f`/`7217be1`/`6b82689`/
`f0ed528` (T1–T4 and background threshold gating), plus T5/T6 dashboard commits
`87ca15a`/`e3505c3`/`e39ed65`.

The optimized threshold implementation in `d476337` was independently re-verified at
audit time: a `cargo build --release -p regutrace-cli` at `d476337` reproduced both
office Mac `sub_seed1` threshold files byte-identically (α=0.05 and α=0.01).

## 2. Baseline tests (before Phase 7 changes)

| Repository | Command | Result |
|---|---|---|
| regutrace | `cargo test --workspace` | **162 passed, 0 failed** (64 CLI unit + 9 CLI integration + 2 Phase 3 + 87 core) |
| wgcna-dashboard | `cd backend && go test ./internal/...` | **all packages pass** (`ai`, `api`, `demo`, `enrich`, `evidence`, `project`, `regutrace`, `worker`; no test files in several packages) |
| rs_WGCNA | `cargo test --test trait_alignment`; `cargo test --bin rs-wgcna-worker` | **4/4 and 16/16 passed** (two pre-existing unused-import warnings in `src/bin/worker.rs`) |

Phase 7 script tests: `python -m unittest scripts.phase7.test_phase7` (4 tests: interval
counting, quartiles, dinucleotide shuffle on short sequences, validation reason
classification) pass after the scripts were added.

## 3. Implementation map

- **Core (`crates/regutrace-core`)**: FASTA/GFF/promoter, PWM/JASPAR parsing, scanner
  (`scan.rs`: zero-order and empirical-Markov1 null, both strands, exact early
  pruning), dinucleotide-preserving decoy shuffle (`decoy.rs`), threshold calibration
  math (`threshold.rs`: independent sites, E_gene, threshold selection, analytic
  fallback, TF clustering/specificity, IC_total), HMMER parsing, HMM family
  classification, evidence/SQLite store.
- **CLI (`crates/regutrace-cli`)**: `pipeline`, `identify-plant-tfs`/`map-tf-motifs`/
  `dbd-extract`/`map-dbd-motifs`, `scan` (genome+GFF or direct `--promoters`), `validate`
  diagnostics report, `thresholds`, `background --thresholds` + policy tables/cluster/
  nonspecific markers, `trace`, `prior`, `registry`, `validate-db`.
- **Reference pack `plant-jaspar-2024-rbh`**: legacy 615-donor whole-protein RBH pack
  (615 motifs, 15 species); registry marks donors `legacy_unverified` (no licenses or
  DBD coordinates); JASPAR 2024 CORE plants is the default motif library. Candidate
  JASPAR 2026 was built in Phase 1 but is not the default; CIS-BP redistribution is
  blocked; PlantTFDB redistribution is unverified.
- **Evidence database**: schema v3 (`pairs` = tf_motif_selected × motif_target
  reconstruction invariant), `tf_clusters`/`tf_nonspecific` are flag tables (rows are
  not deleted); `validate-db` enforces the invariant. Background export is filtered-only;
  prior export applies the unified filter in `phase4_provenance.go`/`prior_filter.go`.
- **Dashboard integration**: `/toolkits/regutrace` (Go handler/manager in
  `backend/internal/regutrace`, Vue view `ToolkitRegutraceView.vue`), presets
  Conservative/Recommended/Comprehensive, pre-run diagnostics schema and result
  queries/paginated site evidence; `phase7-ui-refinement-plan.md` audits the current UI
  surface.

## 4. Documentation status relative to implementation

| Document | Status / finding |
|---|---|
| `README.md` | Mostly current for empirical zero-order null, `--thresholds`/background export, diagnostics and plant-only scope; Phase 7 audit results are linked from NEWS/reports. |
| `NEWS.md` | **Outdated**: top `Unreleased (2026-11-28)` predates the 2026-12-15/16 T1–T7 threshold redesign, best@0.8 policy/audit fixes, and Phase 7 validation; this task adds an Unreleased 2026-12-16 entry. |
| `docs/design/HANDOFF-2026-12-16.md` | **Outdated in status**: says T7 pending and describes thresholds as serial per-motif decoy regeneration; current `d476337` has rayon threads + shared decoys + unattainable skip, and T7 artifacts exist. Historical task record remains useful; Phase 7 report supersedes its T7 status. |
| `docs/design/HANDOFF-2026-12-15.md` / validation README | Validation set counts changed on 2026-12-16 (8 accepted + 24 literature_supported + 1 unresolved); older references to 13 accepted / 19 literature_supported must not be used as current truth. |
| `reference/regutrace-t7-2026-12-16/README.md` | **Outdated**: lists 13 accepted and pre-optimization runtime note; current validation file has 8 accepted and optimized command path. |
| `docs/development/phase3-report.md` | **Outdated default**: says uniform remains the default; implementation now defaults to empirical promoter-composition null (NEWS 2026-11-26; README). |
| `docs/development/phase5-target-benchmark.md` | **Outdated default**: says "the default remains uniform"; superseded by the empirical default. Its DAP-seq limitations remain valid. |
| `docs/development/phase5-report.md` | Historical Phase 5 benchmark/freeze; valid for HF1 methodology, but its 200-promoter null-shuffle result is not a substitute for the full Phase 7 101,040-promoter negative control. |
| `docs/DIAGNOSTICS.md` | Current schema/codes; Phase 7 UI plan proposes surfacing the existing report pre-run without changing codes. |
| `docs/design/THRESHOLD-REDESIGN.md` / `T2-T3-TEST-VECTORS.md` | Statistical intent and hand-calculated vectors remain the reference; T7 results are in the Phase 7 report. |
| `scripts/phase5/README.md`, `scripts/phase2_6/*`, `scripts/phase3/*` | Historical phase scripts; Phase 5 `null_shuffle.py` is reused/extended for the Phase 7 negative control. |

## 5. Baseline scientific/engineering constraints confirmed

- Python-only outputs remain pure analysis scripts; Rust stays the scanning/thresholding
  core. No new dependencies were introduced (Python standard library only).
- No changes were made to motif IDs, reference-pack semantics, evidence schema,
  threshold math, dashboard/rs_WGCNA code, or user-required input model.
- Baseline tests and the two deterministic re-checks provide the regression baseline
  for the Stage B/C/D work.
