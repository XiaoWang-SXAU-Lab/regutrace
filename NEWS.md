# News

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
