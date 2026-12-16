# Phase 7 UI refinement plan (rsWGCNA Toolkit ReguTrace)

**Status:** proposal only — no rsWGCNA or dashboard code was changed in this task.
**Grounded in:** `wgcna-dashboard` `explore/project-copilot` `87ca15a` and the actual
`frontend/src/views/ToolkitRegutraceView.vue`, `frontend/src/api/client.ts`,
`backend/internal/regutrace/{manager.go,parse.go,catalogue.go,phase4_views.go,prior_filter.go}`.

## 1. What already exists (keep and reuse)

- **Three presets already match the intended concepts** in
  `ToolkitRegutraceView.vue::applyStrategy`:
  - Conservative = `mapping_mode=strict` + `motif policy=best` (strict RBH, one supported
    motif per TF);
  - Recommended (default) = `mapping_mode=exploratory` + `policy=best`;
  - Comprehensive = `mapping_mode=exploratory` + `policy=all`.
  Presets also reset promoter length/p-value/empirical background and turn on the Phase 3
  artifacts needed for reference/custom pack runs. Keep the default `recommended`.
  Advanced parameters are already inside a collapsed `<details>` panel; ordinary users
  are not required to edit them.
- **Existing diagnostics, do not duplicate them.** `regutrace validate` / `scan --report-json`
  emits a stable `ReguTraceReport` (`tool`, `version`, `inputs`, `summary`, `diagnostics[]`
  with `severity`, `code`, `message`, `context`, `suggestion`). Go parses it in
  `parse.go::Report`; the job already carries `job.diagnostics`; the Vue page renders it in
  the Diagnostics tab and can copy/ask AI about codes. There is no need for a second
  frontend validation engine.
- **Inputs the ordinary user needs** are already the right three: genome FASTA, GFF3,
  protein/CDS FASTA (+ optional annotation). Reference-pack mode is the default; manual
  motif-only scans are explicitly labelled as not a WGCNA prior.
- **Scalable result path already exists.** The backend indexes the evidence table/SQLite
  and serves paginated `/query`, `/promoter`, `/tf`, `/site`; `getRegutraceSiteEvidence`
  fetches one promoter's sites on demand; full evidence is exported as SQLite/streamed
  TSV, not loaded into the page. `Summary` already has `tf_catalogue`,
  `tf_identified`, `tf_mapped`, `tfs_with_targets`, `tfs_with_testable_motifs`,
  `unattainable_motifs`, `mapping_status_counts`, `actual_target_coverage`, `top_tfs`,
  `top_motifs` and background/provenance fields. The background export endpoint now
  emits only the filtered layer and `phase4_provenance.go`/`prior_filter.go` apply
  threshold/cluster/nonspecific filtering for prior exports.
- **Provenance views** (`RegutraceProvenance.vue`, `RegutraceMotifExplorer.vue`,
  `RegutraceTFProfile.vue`) already expose mapping donors/methods and site-level detail.

## 2. Gaps to address (prioritised)

### P2.1 Pre-run diagnostics card (highest user value, lowest risk)

**Gap:** the "Validate inputs" action is only shown when Advanced is open and not in
reference-pack mode; a normal user clicks Run and only sees diagnostics after a job
exists/fails. `job.diagnostics` is rendered mainly in the Diagnostics tab after a result.

**Plan:**
1. On file selection (and on the existing `validate` call), show a compact **Pre-flight**
   card above Run: error/warning/info counts; blocking errors; grouped warnings with
   `code`, message, suggestion; explicit checks for:
   - FASTA vs GFF3 chromosome-name match (`CHROMOSOME_NAMES_NO_MATCH`,
     `CHROMOSOME_NAMES_PARTIAL`, aliases resolved);
   - gene-ID resolution (`GFF_INFERRED_MODELS`, `GFF_SKIPPED_RECORDS`,
     `ANNOTATION_ID_MISMATCH`, `ANNOTATION_NOT_CHECKED`);
   - promoter extraction risk (`PROMOTER_SUMMARY`, `PROMOTER_TRUNCATED`,
     `PROMOTER_SKIPPED`);
   - motif/testability context (`MOTIF_THRESHOLD_UNATTAINABLE`, motif count/length);
   - reference pack/tool compatibility already returned by `/toolkits/regutrace/info`
     (`tools[].status`, pack version, bundled JASPAR species/count).
2. Make "Validate inputs" available to ordinary pack-mode users as a secondary action
   next to Run (not only under Advanced); Run may still validate automatically, but
   display the same parsed report and keep blocking errors disabled.
3. Reuse `job.diagnostics` / `ReguTraceReport` fields exactly; no new diagnostic codes
   unless a real check is added in Rust later. Link warning codes to contextual help/AI
   ask as the existing diagnostics tab does.
4. Show a clear statement when the run is reference-pack mode: TF identification is
   HMM-domain based; motif mapping is inferred; results are level D candidates.

### P2.2 Mapping coverage and confidence summary (before/after run)

**Gap:** the overview already shows identified/mapped/testable/target funnel, but not a
family-level coverage breakdown with mapping confidence categories, and the pipeline's
existing per-TF/per-family `mapping-diagnostics.tsv` files are not surfaced in the
toolkit summary/UI. The family report generated in this Phase 7 demonstrates the need:
on Darmor only 467/5,837 identified TFs have strict RBH mappings (8.0%), and 24 families
have no reference donor in the current pack.

**Plan:**
1. Expose the existing pipeline diagnostic outputs (no duplicate engine):
   - add an additive `mapping_coverage` block to the Go `Summary` built from
     `mapping-diagnostics.family.tsv` and `mapping-diagnostics.tsv` when present
     (fields: identified, strict_mapped, tied/ambiguous, calibrated_dbd,
     exploratory_dbd, unsupported/unmapped, donors/motifs per family, top primary
     reason counts); keep omitted on legacy jobs so old responses remain compatible.
2. Add a "Family coverage" panel (Results → Overview/Diagnostics) with a searchable,
   paginated family table and a short warning banner for families with low coverage or
   no reference donor. Do not treat coverage as binding evidence and state "unmapped ≠
   no DNA-binding specificity".
3. Keep confidence categories separate in labels and colours:
   strict reciprocal (= strict RBH), tied/ambiguous candidate (excluded from best@0.8;
   never collapsed into one arbitrary TF), calibrated DBD, exploratory DBD, unsupported.
   Exploratory mappings must never be displayed or exported as calibrated/validated.

### P2.3 Result page: biological interpretation first

**Gap:** the overview has useful summary tiles/funnel but also exposes raw technical
magnitudes and pre-policy counts; ordinary users can misread raw candidate counts as
validated targets.

**Plan:**
1. Promote the interpretation summary at the top of Overview:
   identified TFs, mapped TFs (with strict/tied/DBD breakdown), unmapped TFs, candidate
   target genes, candidate TF–target pairs, ambiguous mappings, nonspecific flag count
   (if background/threshold metadata exists), and evidence-level distribution
   (all candidate links remain level D).
2. Label raw candidate counts as "before motif policy/site admission" and the policy-
   filtered view as "candidate targets under current policy"; show the active motif
   policy (`best`/`all`/`reps`) and any threshold/cluster/nonspecific filter state
   next to counts. Do not present `top_tfs` as a confidence ranking (already noted in
   the current template; keep it).
3. Keep evidence-level terminology strict everywhere: "candidate binding site",
   "inferred motif assignment", "predicted candidate TF–target relationship"; never
   "validated binding", "target regulation" or "ChIP-proven" without a separate evidence
   table. If user evidence is imported, show it as separate evidence categories A–E.
4. Keep drill-down hierarchy: overview → family/TF catalogue → promoter hits → on-demand
   `/site` rows; full tables via export. Do not fetch all sites/full leads into the
   browser for 10⁶–10⁷ rows. For large results keep the existing query-first guidance
   and SQLite/TSV exports.

### P2.4 Export and policy clarity

**Gap:** policy/exports are powerful but terminology can be dense for ordinary users.

**Plan:**
1. Keep the primary export as the filtered regulatory background `.db` (≥2 independent
   sites of one motif, thresholds applied when threshold file exists; `all` export
   stays removed). Explain in-place that `all`/`best`/`reps` remain provenance layers
   in the DB and that prior export excludes nonspecific/duplicate-cluster records via
   the existing filter.
2. Next to export buttons show what is included/excluded in plain language and keep
   the advanced policy selector collapsed; do not make statistical parameters required
   inputs.
3. Preserve provenance: pack version, motif library, policy version, background model,
   threshold/fallback status, and evidence level in exported manifest/JSON.

### P2.5 Small terminology/localization and accessibility fixes

- Ensure the default background label is **empirical promoter composition**
  (zero-order, strand-symmetric) rather than the stale "Uniform (default)" text in the
  advanced panel; a manual scan may still explicitly choose uniform.
- Show donor species/family source for a motif only from existing provenance tables;
  never substitute a donor ID for a local TF gene ID (existing `donors.go` contract).
- Keep bilingual labels in `i18n.ts`/`text()` untouched where already translated; new
  strings should be added there rather than hard-coded.

## 3. Suggested implementation order and files

1. **Pre-flight + diagnostics card** (frontend-only mostly):
   `frontend/src/views/ToolkitRegutraceView.vue`, `frontend/src/api/client.ts` types
   for `RegutraceReport` (already present), possibly `frontend/src/utils/i18n.ts`.
2. **Summary coverage block + family diagnostics parser**:
   `backend/internal/regutrace/parse.go` (`Summary` struct), `catalogue.go`/`manager.go`
   to read existing `mapping-diagnostics*.tsv`, `phase4_views.go` if needed; tests
   `parse_test.go`, `manager_integration_test.go`, `catalogue` tests.
3. **Overview wording/terminology and export help**: `ToolkitRegutraceView.vue`,
   `docs/DIAGNOSTICS.md`, `README.md`/`NEWS.md`.
4. **Verification:** `go test ./internal/...`, `vue-tsc -b`, `vite build`; add a small
   Vue/Go test for covering legacy jobs without the new summary field.

No change to Rust scanning semantics, default reference pack, evidence schema, or
threshold definitions is proposed by this UI plan. The user-facing guarantee remains:
**candidate prediction with explicit provenance, not experimental validation.**
