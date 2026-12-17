# News

## Unreleased (2026-12-17)

- **PlantRegMap external prior:** `regutrace import-plantregmap --input regulation_merged_*.txt --out plantregmap.db` imports the headerless 5-column PlantRegMap regulation file (tf_id, regulates, target_id, species, evidence; `.txt.gz` supported), writes the `plantregmap_pairs` + `meta` schema, and `validate-db` accepts it. `module-prior` on this DB returns `prior_layer=plantregmap` with exploratory one-sided Fisher/BH enrichment against the network gene universe (--universe), module coverage, and an explicit external-prior warning; it exposes no confidence_label/stat_weight/site thresholds/edges. `--include-extended` is rejected; `--require-relations` accepts the marked PlantRegMap prior and still rejects legacy raw pairs. Dashboard Data Import accepts the PlantRegMap `.txt`/`.txt.gz` file for the optional tf_target prior.
- **Phase 1 default TF–target relations:** new `regutrace relations --db
  <background.db> --out-dir <dir> [--thresholds <tsv>] [--full]` finalizes a
  schema-v3 background DB (opened read-only) into
  `tf_target_relations.tsv` (default), `tf_target_relations.extended.tsv`,
  `tf_catalogue.tsv`, `manifest.json`, `tf_target_relations.db`, and optional
  `tf_target_relations.full.tsv` (`--full`). Rules: strict_rbh mapping only,
  representative cluster members only, default `target_fraction <= 2%` using
  the scanned-promoter denominator, extended `<= 10%`, per-TF cap 2,000 by
  `best_p ASC, n_sites DESC, target_id ASC`; `broad`/`overbroad` flags and one
  `excluded_reason` per catalogue TF. Relations carry
  `mapping_tier`/`site_tier`/`confidence_label` (`min`, high/medium only in
  default/extended) and `stat_weight = clamp(log10(t_motif/best_p), 0, 4)`;
  `n_sites` is the strongest supporting motif's independent site count and
  `n_supporting_motifs` the selected-motif support count. No global
  `n_sites>=2` filter is added (default naturally has none below 2; extended
  retains k=1 motif rows). Empty `tf_motif.mapping_status` with
  `mapping_method=reciprocal_protein_similarity` normalizes to `strict_rbh`;
  tied candidates are excluded.
- **Verified on the 500+100 α=0.05 Darmor background:** default **260 TFs /
  237,311 pairs** (high 7,204, medium 230,107; 2 capped TFs), extended
  **365 / 447,311** (107 capped), full **411 / 1,030,168**; catalogue 6,028 TFs
  (overbroad 21, broad 105, cluster non-representative 25, no-target 56,
  no-motif 5,301, ambiguous 191, tied 69). The source DB's stale meta window
  (1000/0) is never rewritten: finalize accepts `--promoter-upstream 500
  --promoter-downstream 100`, records them in manifest/SQLite and warns about
  the mismatch; the raw DB stays byte-identical. `validate-db` now also
  recognizes the final relations schema (`regutrace-tf-target-relations-v1`).
  `--pack-version <label>` records the reference-pack label in
  `manifest.pack.pack_version` and SQLite `meta.pack_version` (the background
  DB has no pack-version column; the 500+100 run is labelled
  `plant-jaspar-2024-rbh`).
- **Default promoter window is now TSS −500/+100** in `scan` and `pipeline`.
  A reference-pack manifest only overrides the window when it declares both
  `defaults.promoter_len` and `defaults.downstream`; legacy packs with only
  `promoter_len` (the current 1000) are ignored, and explicit CLI flags always
  win. The shared reference pack was not edited.
- **Thresholds joined the default pipeline:** `pipeline` calibrates α=0.05
  decoy thresholds on the actually scanned motifs (`--thresholds-alpha
  <a>`, default 0.05) and writes `motif_thresholds.tsv` +
  `thresholds-motifs.jaspar`; failures abort rather than falling back to a
  fixed p. `pipeline-report.json` gains `promoter_window`, `thresholds` and a
  `background_parameters` block (window/thresholds/pvalue/background and all
  background input paths).
- **Promoter FASTA header round-trip fixed:** `scan --promoters-out` headers
  `>gene|chrom:start-end(strand)` are reduced to the gene ID by
  `fasta::promoter_gene_id`; `thresholds` reads the scan FASTA directly, so no
  gene-ID-only copy is needed. The writer lives in `promoter::write_fasta` and
  is shared with tests.
- **`module-prior` final relations layer:** default reads only
  `tf_target_relations`; `--include-extended` reads only
  `tf_target_relations_extended`; `--require-relations` rejects raw `pairs`
  DBs. Sidecar adds `prior_layer`, `layer`, `layer_counts`, `excluded`
  (reason counts + `in_default`/`in_extended`), `catalogue_available`,
  `catalogue_tf_count`, `edges` (module-restricted, `stat_weight` sorted, cap
  50,000 + `edges_truncated`), relation row fields, provenance and warnings.
  Enrichment uses the selected layer + the copied `promoter` universe.
- **Review fixes (Phase 1 code review):**
  - `relations` now fills `manifest.pack.policy_config` again: the config row is
    matched by exact `policy_version` first, then by the short policy family
    (`best`) when `meta.policy` is `best@0.8`; `policy_config_match` records the
    key that matched and a warning is emitted when the table/row is missing.
    Previously `WHERE policy = meta.policy` matched nothing and silently wrote
    `null`. `validate-db` also checks the optional full/audit table
    (`in_full` membership, column types, contiguous ranks/pre-cap counts).
  - The thresholds stage now uses the same null as the scan: an explicit
    `--background` alone selects the uniform model in `thresholds` (it used to
    stay `empirical`, so the pipeline's uniform-mode calibration was run
    against a different null). `--background` with a non-uniform
    `--background-mode` is rejected, and `pipeline` forwards the resolved mode
    explicitly.
  - `module-prior` omits `layer.min_sites` for the extended layer: extended
    keeps k=1 motif rows with `n_sites=1` (27,491 rows in the 500+100 DB), so
    the default `>=2 sites` admission rule must not be advertised for it. The
    default layer still reports `min_sites=2`.

## Unreleased (2026-12-16)

- **Threshold redesign T1–T6 landed:** dinucleotide-preserving decoy shuffles
  (`decoy.rs`), per-motif decoy-calibrated `regutrace thresholds` (empirical
  gene-level `E_gene`, independent-site `(t, k)` selection, `ic_total`),
  `background --thresholds` gene-level admission gate, `tf_clusters` /
  `tf_nonspecific` flag tables (rows kept for schema-v3 invariants), filtered-only
  background export, and unified dashboard prior filtering. The scanner uses exact
  early pruning and Rayon-parallel calibration; `d476337` shares decoy sequences across
  motifs and skips unattainable motifs with output-identical results (verified on
  `sub_seed1` for both alphas).
- **Phase 7 T7 validation report:** `docs/development/phase7-t7-validation.md`.
  On Darmor v5 (101,040 promoters, 805 motifs) best@0.8 α=0.05/0.01 yield
  1,624,099 / 338,319 pairs; 26 / 1 TFs are flagged nonspecific; all 805 motifs select
  `decoy` thresholds with `E_gene` max 0.048561 / 0.009952. Current canonical
  validation is 8 accepted + 24 literature_supported + 1 unresolved; accepted recall is
  0/8 at both alphas. The separate 280-pair ATRM keyword-candidate layer (274 with
  projected orthologs, not accepted validation) gives 39/274 (best@0.8 α=.05),
  19/274 (α=.01), 42/274 (test α=.05), 20/274 (test α=.01), and 84/274 with fixed
  best@0.8 policy k=1. A full 101,040-promoter dinucleotide-preserving shuffled control
  matches calibrated `E_gene` almost exactly at gene level (observed/expected 1.0004 at
  α=0.05, 1.0187 at α=0.01) but still yields 713,944 / 98,344 pairs (43.96% / 29.07%
  of the real output). **No threshold strategy or default reference pack is declared
  statistically validated**; per-motif E_gene is not a global FDR guarantee.
- **Phase 7 family coverage audit and UI plan:** `docs/development/phase7-family-coverage.md`
  (+ `.tsv`) and `docs/development/phase7-ui-refinement-plan.md`; repository/baseline
  audit in `docs/development/phase7-repository-audit.md`. Only 467/5,837 identified
  Darmor TFs (8.00%) have strict reciprocal motif mappings; 24 identified families have
  no reference donor in the 615-donor legacy pack. Analysis scripts are under
  `scripts/phase7/`; `scripts/phase5/null_shuffle.py` now accepts gzip, `--limit 0`,
  `--min-length 0` and optional `--verify`.

## Unreleased (2026-11-28)

- Added `--background-mode empirical_markov1`: a strand-symmetric **first-order
  (dinucleotide)** null, `P(base | previous base)`. A zero-order null cannot
  charge an A/T-rich motif for the A/T homopolymer runs it sits in, which is why
  Dof-family motifs stayed 2–3× above chance even after composition calibration.
  Measured on Arabidopsis promoters, the first-order null brings every A/T-rich
  motif ≥ 14 bp onto the chance level, improves the median distance from chance
  by 2.4× (0.066 → 0.027), and takes the worst case from 0.408 to 0.220
  coverage; the number of motifs unscannable at p = 1e-4 is unchanged
  (106 → 110 of 927). The correction is two-sided — short motifs that the
  marginal null over-penalised are raised toward chance — which is the signature
  of better calibration rather than a stricter threshold. The scan manifest
  records `background.order`, `background.transition_acgt` and the null
  description, and the scan cache key includes the transition matrix so a
  zero-order entry is never reused for a first-order scan.
  **Opt-in only**: not the default, and not yet benchmarked against DAP-seq.

## Unreleased (2026-11-26)

- **The scan null is now calibrated to the species.** `--background-mode`
  defaults to `empirical`, which fits a strand-symmetric zero-order null to the
  A/C/G/T composition of the scanned promoters. A uniform 0.25-per-base null
  mis-calibrates every p-value on genomes whose promoters are not 25 % each
  base: on HF1 (fitted composition ≈ 67 % AT) observed per-motif promoter
  coverage correlates with the composition-matched expectation at r = 0.94 and
  with the uniform expectation at only r = 0.24, and an A/T-rich Dof motif can
  collect 8 bits of score — over half its information content — from the mismatch
  alone. `--background-mode uniform` still works, warns, and is implied by an
  explicit `--background`. Results produced before this change are uniform-null
  results and are not directly comparable to a rescan. See
  `docs/development/phase6-null-model.md`.
- The scan manifest records `background.calibrated_to_promoter_composition` and a
  `null_model` block, including the chance-coverage floor (~17.8 % of promoters
  at p = 1e-4 on 1 kb promoters), so a result can never be read without knowing
  which null produced it.
- **A background's `n_sites` now counts independent sites.** `regutrace
  background` merges overlapping hit windows before counting, so a degenerate
  match that slides one base at a time is one binding event rather than thirty.
  Previously `n_sites` was `COUNT(*)` over hit windows, which inflated one
  measured motif by 5.0× and five others by 1.01–1.36×. `--site-count
  overlapping` restores the old counting exactly so pre-2026-11 artifacts can be
  rebuilt byte-for-byte; the mode is recorded in `meta.site_count_mode`. This
  changes the meaning of `motif_target.n_sites` and `pairs.n_sites`, so any
  rebuilt background needs a new version label and SHA-256. See
  `docs/development/phase6-target-admission-closure.md` §8.

## Unreleased (2026-11-17)

- Added the four-step ReguTrace pipeline: identify local TF genes, match
  reference TFs, map motifs, and scan local promoters. Outputs include the full
  catalogue, TF–motif provenance, site-level evidence, and an SQLite prior.
- Added a multi-species JASPAR 2024 plant reference with 615 donors and one
  representative motif per donor. The plant mapper ranks BLASTP hits within
  the TF family, collapses local isoforms at gene level, and keeps exact
  reciprocal best-hit ties.
- The pipeline accepts CDS or protein FASTA, genome, GFF3, and optional
  normalized gene annotation. Zero identified or mapped TFs produce empty
  evidence outputs with a valid report.
- On HF1, CDS found 1,908 identified TFs and PEP found 1,907. Both gave the
  same 260 TF–motif–donor triples and scanned 257 distinct matrices.
