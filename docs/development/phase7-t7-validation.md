# Phase 7 T7 scientific validation report (Darmor v5)

**Date:** 2026-12-16  
**Software:** ReguTrace `main` `d476337838f3a6a0558024bad9b6dec2c90e2172` (workspace tests
64+9+2+87 pass). The full T7 artifacts were produced by the equivalent optimized
binary (`34e6495` + the decoy-sharing/unattainable-skip patch later reviewed as
`d476337`); a release rebuild at `d476337` reproduced both `sub_seed1` threshold files
byte-identically (see §3).  
**Status:** benchmark complete; **no new default alpha or regulatory-background policy is
declared statistically validated** (see §7–§8).

## 1. Inputs and reproducibility

| Item | Path (sync root `rsWGCNA/`) | Verification |
|---|---|---|
| Darmor v5 genome/GFF/CDS/PEP/annotation/GO/KEGG | `reference/regutrace-t7-2026-12-16/` | `SHA256SUMS`: **20/20 pass** |
| JASPAR 2024 CORE plants non-redundant motifs | `reference/regutrace-t7-2026-12-16/motifs/JASPAR2024_CORE_plants_non-redundant_pfms_jaspar.txt` | 805 motif records / 802 unique PWMs |
| Plant reference pack | `reference/regutrace-t7-2026-12-16/pack/plant-jaspar-2024-rbh/` (615 donors, 615 motifs, 15 species) | internal-only; PlantTFDB-derived rules/HMMs, redistribution not permitted |
| Validation set v0 | `reference/regutrace-validation-2026-12-15/VALIDATION-SET-ATH-v0.tsv` | `SHA256SUMS`: **50/50 pass** |
| T7 run artifacts (Windows) | `runs/windows-x64/regutrace-pipeline-2026-12-16/` | `MANIFEST.md`, `SHA256SUMS`; 64.9 MB DBs, large sites/evidence local-only |
| best@0.8 run artifacts (Windows) | `runs/windows-x64/regutrace-policy-best08-2026-12-16/` | `MANIFEST.md`, `SHA256SUMS`; Mac counterpart missed DBs, rebuilt here |
| Randomized control artifacts | `runs/windows-x64/regutrace-t7-null-2026-12-16/` | `MANIFEST.md`; shuffled promoters/sites/evidence local-only |
| Analysis script + machine-readable result | `scripts/phase7/t7_benchmark.py`; `runs/windows-x64/regutrace-phase7-audit-2026-12-16/t7_results.json` | run from repo with `--sync-root` |

**Validation-set count discrepancy (important):** the task brief / older handoff says
13 accepted + 19 literature_supported + 1 unresolved. The **current canonical**
`VALIDATION-SET-ATH-v0.tsv` has **8 accepted + 24 literature_supported + 1 unresolved**
(33 rows); five previously accepted rows were explicitly downgraded on 2026-12-16
because their evidence came from an AI first reading / paralog evidence. This report
uses the current canonical file and does **not** relabel downgraded rows as accepted.
`VALIDATION-SET-ATH-v1-ATRM-keyword-candidates.tsv` contains **280 ATRM keyword
candidates** (274 with projected Darmor homologs on both sides) from abstract keyword
screening; they are **not** experimentally accepted validation. Their T7 recall is
reported separately in §4.2 so both layers are visible without equating them.

## 2. What was compared

Two threshold settings, both with dinucleotide-preserving decoys (K=20, seed 1,
grid `t ∈ {1e-4, 1e-5, 1e-6}`, `k ∈ {1,2}`) calibrated on the 101,040 Darmor promoters
with the empirical strand-symmetric zero-order background:

- **α_gene = 0.05**: all 805 motifs selected `status=decoy`; no analytic fallback.
  703 motifs selected k=2 and 102 k=1; 793 selected t=1e-4 and 12 t=1e-5. Full
  calibration wall time 1,781 s.
- **α_gene = 0.01**: all 805 motifs `status=decoy`; 601 k=2 and 204 k=1; 305 t=1e-4
  and 500 t=1e-5. Exact reuse rule: 306 motifs already satisfying `E_gene≤0.01` at
  α=0.05 were reused; 499 motifs were re-calibrated on a JASPAR subset (1,394.8 s).
  The subset/merge procedure was pre-validated against the office Mac full-run result on
  `replicates/sub_seed1.fa` for both alphas, byte-for-byte.

Two policies are reported:

- **best@0.8** (product-style default policy): 467 strict reciprocal mappings selected;
  69 tied candidates excluded as ambiguous.
- **test** (diagnostic comparator from the earlier T7 package): all 536 candidate
  mappings (`467 strict + 69 tied`) selected, 501 distinct motifs.

The benchmark is a candidate-prediction benchmark: all exported rows remain
**evidence level D** (computational PWM candidates), not in vivo binding or regulatory
evidence.

## 3. Darmor benchmark results

### 3.1 Mapped TFs, scans, targets and pairs

Darmor v5 input: 101,040 genes/promoters, 22,544,257 motif-site hits; 805 motifs mapped,
714 testable and 91 unattainable at p=1e-4 (8 promoters shorter than 1 kb). New TF
catalogue: 6,028 TF genes (5,837 identified, 191 identification-ambiguous); 536
candidate TF–motif mappings (467 strict, 69 tied).

| Metric | best@0.8 α=0.05 | best@0.8 α=0.01 | test α=0.05 | test α=0.01 |
|---|---:|---:|---:|---:|
| Policy-selected TFs | 467 | 467 | 536 | 536 |
| Policy-selected motifs (distinct) | 467 | 467 | 501 | 501 |
| `pairs` (default DB table) | 1,624,099 | 338,319 | 1,942,027 | 399,119 |
| TF–target TFs in `pairs` | 425 | 366 | 492 | 425 |
| Target genes in `pairs` | 99,257 | 67,730 | 99,425 | 69,678 |
| `motif_target` rows | 2,649,196 | 559,651 | 2,649,196 | 559,651 |
| TFs with >25% target-gene coverage (raw `pairs`, target: 0) | **2** | **0** | **2** | **0** |
| Maximum target-gene fraction (raw `pairs`) | 34.23% | 11.35% | 34.23% | 11.35% |
| `tf_nonspecific` flagged TFs (>10% target genes) | 26 | 1 | 34 | 1 |
| After excluding nonspecific: TFs / targets / pairs | 399 / 98,436 / 1,247,693 | 365 / 66,865 / 326,847 | 458 / 98,636 / 1,457,163 | 424 / 68,899 / 387,647 |
| After excluding nonspecific: TFs >25% | **0** | **0** | **0** | **0** |
| `tf_clusters` (clusters / members / non-representatives) | 370 / 399 / 29 | 331 / 365 / 34 | 396 / 458 / 62 | 358 / 424 / 66 |
| Cluster size distribution | 1:358, 2:6, 3:4, 6:1, 11:1 | 1:316, 2:9, 3:3, 5:1, 6:1, 11:1 | 1:357, 2:31, 3:4, 5:2, 6:1, 11:1 | 1:314, 2:35, 3:6, 5:1, 6:1, 11:1 |
| After cluster collapse + nonspecific exclusion: TFs / targets / pairs | 370 / 98,436 / 1,187,043 | 331 / 66,865 / 287,994 | 396 / 98,636 / 1,284,387 | 358 / 68,899 / 316,861 |

All four DBs pass `regutrace validate-db` (`schema-v3 regulatory background database`).
The two α=0.05 **test-policy** pairs are identical to the previous frozen office
Darmor DB (`runs/macos-arm64/regutrace-t7-2026-12-16/scan-darmor/background_alpha005.db`,
1,942,027 pairs, Jaccard **1.000**); this reflects that all 805 α=0.05 t/k selections
matched the earlier 2000-promoter s1 subset calibration. The best@0.8 α=0.05 pairs are
a strict subset of the frozen test-policy pairs (all 1,624,099 retained; Jaccard
0.8363; 83.63% of frozen pairs).

### 3.2 Threshold calibration distributions

| Statistic | α=0.05 | α=0.01 |
|---|---:|---:|
| Status | 805 decoy, 0 fallback | 805 decoy, 0 fallback |
| E_gene min / Q1 / median / Q3 / max | 0 / 0.005877 / 0.013377 / 0.021626 / **0.048561** | 0 / 0.000095 / 0.000350 / 0.003116 / **0.009952** |
| E_gene mean / zero rows | 0.014399 / 91 | 0.001987 / 182 |
| IC_total (bits) min / Q1 / median / Q3 / max | 3.5207 / 10.4988 / 12.1604 / 13.9505 / 51.3197 | same (IC is motif-only) |
| IC_total mean | 12.2395 | 12.2395 |

No information-content cutoff was applied. The 20 lowest-IC motifs are reported only
for inspection; in this benchmark all 20 have `E_gene=0.000000`, `t=1e-4`, `k=1` under
both alphas (unattainable/zero-decoy-hit motifs; their IC values span 3.5207–5.1172
bits). Full lowest-20 records are in `t7_results.json` (`thresholds.*.lowest_ic20`).
Low IC is not itself a failure or pass criterion.

### 3.3 Threshold-strategy overlap

| Comparison | Intersection | Jaccard | Retention |
|---|---:|---:|---:|
| best@0.8 α=0.05 vs α=0.01 | 320,736 | 0.1954 | 19.75% of α=0.05 pairs remain at α=0.01; 94.80% of α=0.01 pairs are in α=0.05 |
| test α=0.05 vs α=0.01 | 380,076 | 0.1938 | 19.57% of α=0.05 pairs remain at α=0.01; 95.23% of α=0.01 pairs are in α=0.05 |
| best@0.8 α=0.05 vs previous frozen test α=0.05 | 1,624,099 | 0.8363 | 100% of best pairs are in frozen; 83.63% of frozen pairs remain |
| best@0.8 α=0.01 vs previous frozen test α=0.05 | 320,736 | 0.1637 | 16.52% of frozen pairs remain |

## 4. Experimental validation results

Current canonical validation set: **8 accepted / 24 literature_supported /
1 unresolved**. Recall (any ortholog-mapped Darmor TF gene × target gene present in
`pairs`, using the frozen Arabidopsis→Darmor ortholog rule bitscore≥0.9×best,
identity≥40%, query coverage≥50%):

| Validation category | n | best@0.8 α=0.05 | best@0.8 α=0.01 | test α=0.05 | test α=0.01 |
|---|---:|---:|---:|---:|---:|
| accepted (experimental) | 8 | 0/8 | 0/8 | 0/8 | 0/8 |
| literature_supported (reference only, not accepted) | 24 | 1/24 | 0/24 | 1/24 | 0/24 |

The single literature_supported hit is LHY→TOC1; it is not counted as accepted
validation. The 8 accepted pairs all fail under every tested policy/alpha:

| Accepted pair (TF→target) | Darmor TF ortholog(s) and mapping status | Target ortholog(s) in promoters | Failure reason (best@0.8 α=0.05, same for test) |
|---|---|---|---|
| WRKY47→BFN1 | `BnaCnng01360D` mapped (strict, MA1312.2); `BnaA09g00350D` unmapped (`NOT_RECIPROCAL_BEST`) | 4 genes present | **k only**: one target has 1 raw site (best p=6.61e-6) at t=1e-4, but k=2 needed |
| WRKY47→MC6 | same two WRKY orthologs | 2 genes present | **no raw site on target** |
| MYB2→CEP1 | `BnaC04g51450D` identified MYB, unmapped (`BELOW_IDENTITY_OR_COVERAGE`) | 2 genes present | **no mapping/policy excluded** |
| MYB73→FAE1 (KCS18) | `BnaC01g01660D` mapped (strict, MA1394.3); other ortholog unmapped (`NOT_RECIPROCAL_BEST`) | 2 genes present | **no raw site on target** |
| HB5→BDL (IAA12) | `BnaAnng04800D` mapped (strict, MA0110.4); 2 other orthologs unmapped (`NOT_RECIPROCAL_BEST`) | 5 genes present | **k only**: one target has 1 raw site (best p=3.74e-5), k=2 needed |
| HBI1→GASA6 | `BnaC06g01430D` mapped (strict, MA1025.2); 2 other orthologs unmapped (`NOT_RECIPROCAL_BEST`) | 1 gene present | **k only**: one raw site (best p=6.05e-5), k=2 needed |
| NAC1→E2Fa | `BnaA08g00130D`, `BnaC03g70990D` both identified NAC, both unmapped (`NOT_RECIPROCAL_BEST`) | 5 genes present | **no mapping/policy excluded** |
| MYC2→RD22 | `BnaC08g07580D` mapped (strict, MA0566.1) | 6 genes present | **k only**: one target has 1 raw site (best p=1.27e-5), k=2 needed |

**TF coverage and missing-reference cases:** all 8 pairs have target orthologs present
in the scanned promoters/promoter table; 6/8 have at least one mapped TF ortholog.
The two no-mapping cases (`MYB2`, `NAC1`) are mapping/confidence failures
(`BELOW_IDENTITY_OR_COVERAGE`, `NOT_RECIPROCAL_BEST`) in families that *do* have
reference donors—not absent families. Four accepted pairs are lost solely at the
per-motif `k=2` gene gate, two have no raw hit in the 1 kb promoter window under the
mapped motif, and two lack a policy-selected motif mapping. No accepted pair was lost
because a selected motif was unattainable. This table is descriptive; no α was tuned
to any individual validation pair.

### 4.2 Extended ATRM keyword-candidate evaluation (280 pairs; not experimentally accepted)

The v1 ATRM list has **280** keyword-candidate pairs; **274** have Darmor orthologs on
both the TF and target side (6 have no projected homolog on at least one side) and use
the dedicated `atrm_candidates_vs_darmor.tsv` BLASTP table (the accepted/literature
rows use `ath_vs_darmor.tsv`). These are keyword-screened literature candidates, not
accepted experimental validation; the table is reported for coverage/sensitivity
transparency.

| Metric on 280 ATRM keyword candidates | best@0.8 α=0.05 | best@0.8 α=0.01 | test α=0.05 | test α=0.01 |
|---|---:|---:|---:|---:|
| Found / evaluable (both sides ortholog) | **39/274 (14.2%)** | **19/274 (6.9%)** | **42/274 (15.3%)** | **20/274 (7.3%)** |
| Fixed best@0.8 policy, α=0.05 t but k=1 (sensitivity) | **84/274 (30.7%)** | — | 89/274 (32.5%, test policy k=1) | — |

Failure-reason distribution over all 280 rows (best@0.8):

| Reason | α=0.05 | α=0.01 |
|---|---:|---:|
| pass | 39 | 19 |
| no raw site on target in 1 kb promoter | 72 | 72 |
| k only (raw site(s) but below per-motif k) | 45 | 28 |
| no mapping/policy excluded | 114 | 114 |
| all candidate motifs unreachable at p=1e-4 | 3 | 3 |
| raw site but fails calibrated t | 1 | 38 |
| no projected homolog on at least one side | 6 | 6 |

Under test policy α=0.05/0.01 the corresponding pass counts are 42/20 (no raw site
80/80; k only 47/29; no mapping 94/94; raw site fails calibrated t 8/48; unreachable 3;
no homolog 6). These numbers reproduce the office recall audit (`39/274`, `19/274`,
`42/274`, fixed-policy k=1 `84/274`, test k=1 `89/274`).

The keyword-candidate layer shows the same qualitative pattern as accepted pairs:
coverage/mapping loss (114/280 no selected policy mapping; 72/280 no raw site in the
1 kb promoter), per-motif k gating (45/280), and a small but real gain from k=1
sensitivity (84/274), which still requires a global false-discovery decision because
it increases shuffled negative-control pairs as well. No α was selected by optimizing
these candidate rows.

## 5. Randomized negative control (dinucleotide-preserving shuffled promoters)

Method: the existing `scripts/phase5/null_shuffle.py` (extended to gzip input, all
promoter lengths, seed 17, and `--verify`) generated **101,040 shuffled promoters**
from the same Darmor promoter FASTA. Every sequence preserved exact dinucleotide
counts and length (verified for 101,040/101,040; total A/C/G/T/N counts and the fitted
empirical background are exactly equal to the real scan:
A=0.330348, C=G=0.169652, T=0.330348). The shuffled FASTA was scanned with the same
805 motifs, p=1e-4, empirical background, 16 threads:

- Shuffled scan: **13,385,803** unique PWM sites (vs 22,544,257 on real promoters;
  real promoters contain higher-order/repetitive structure beyond dinucleotide counts),
  714 testable / 91 unattainable motifs, wall **125.0 s**, peak working set
  **153.2 MiB**.
- Background DB built with best@0.8 policy, same thresholds and site gate, measured
  peak working set **261.5 MiB** for both alphas.

**Gene-level admission vs calibrated E_gene** (observed = fraction of the 101,040
shuffled promoters admitted per motif in `motif_target` after each motif's t/k gate;
this is a gene-level rate, not a site-level p-value):

| Metric | α=0.05 | α=0.01 |
|---|---:|---:|
| Sum of per-motif E_gene across 805 motifs | 11.591457 | 1.599682 |
| Sum of observed admitted-promoter rates | 11.595556 | 1.629582 |
| Expected gene admissions (E_gene × 101,040) | 1,171,200.8 | 161,631.9 |
| Observed gene admissions | 1,171,615 | 164,653 |
| Observed / expected | **1.0004** | **1.0187** |
| Pearson r (per-motif observed rate vs E_gene, all motifs) | 0.99932 | 0.99874 |
| Pearson r (E_gene>0 motifs) | 0.99912 | 0.99855 |
| Motifs with E_gene>0 / observed >0 | 714 / 714 | 623 / 623 |
| Median observed/E_gene (E_gene>0 motifs) | 1.0035 | 1.0258 |
| Max absolute per-motif rate difference | 0.00202 | 0.000815 |
| Selected best@0.8 policy: expected vs observed admissions (467 rows) | 713,789.2 vs 713,944 | 96,547.0 vs 98,344 |
| **Shuffled final `pairs`** | **713,944** (425 TFs, 94,362 targets; 0 nonspecific; 29 cluster nonreps) | **98,344** (366 TFs, 40,437 targets; 0 nonspecific; 34 cluster nonreps) |
| Real Darmor best@0.8 `pairs` (reference) | 1,624,099 | 338,319 |
| Shuffled / real pairs | **43.96%** | **29.07%** |

**Interpretation:** T2 decoy calibration is statistically coherent at the gene level:
the shuffled negative control's per-motif target admission rate matches `E_gene`
almost exactly (aggregate ratio 1.0004 at α=0.05; 1.0187 at α=0.01). However, the T7
6.3 idea that a randomized promoter control should produce "near zero" default exported
pairs is **not met** and is mathematically incompatible with `E_gene≤0.01` per motif
when applied across 805 motifs and 101,040 genes: even a perfectly calibrated 1%
per-motif admission yields ~161k expected shuffled gene admissions and ~98k shuffled
pairs at α=0.01 (29% of the real output), and 44% at α=0.05. The shuffled control
therefore demonstrates high residual candidate noise; per-motif `E_gene` is not a
global false-discovery guarantee, and site p-values must not be reported as gene-level
false-positive rates.

## 6. Runtime and memory

Wall times from the actual Windows runs (16 threads for scan/threshold; background
single process); measurements from `measure_peak_memory.py` where captured:

| Step | Wall time | Peak working set |
|---|---:|---:|
| `identify-plant-tfs` | 7.8 s | not instrumented |
| `map-tf-motifs` (BLASTP) | 94.5 s | not instrumented |
| `scan` real Darmor | 138.5 s (manifest 134.9 s) | not instrumented |
| `thresholds` α=0.05 full | 1,781.0 s | full peak not instrumented; observed process sample ~2.73 GiB working set (shared decoy cache ~2.02M sequences) |
| `thresholds` α=0.01 (306 reused + 499-motif subset) | 1,394.8 s | not instrumented |
| `background` test policy α=0.05 / 0.01 | 599.5 / 217.2 s | not instrumented |
| `background` best@0.8 α=0.05 / 0.01 | 620.4 / 231.3 s | not instrumented |
| `scan` shuffled control | 125.0 s | 153.2 MiB (measured) |
| `background` shuffled control α=0.05 / 0.01 | 492.1 / 151.6 s | 261.5 / 261.5 MiB (measured) |

The optimization in `d476337` shares each dinucleotide-preserving decoy across all
motifs and skips unattainable motifs without changing outputs; the cost of full
calibration is dominated by scanning the 2.02M decoy sequences against 805 motifs.
Peak memory was only instrumented for the randomized-control run; full T7 peak RSS
should be recorded in a future re-run before quoting memory budgets.

## 7. Limitations

1. **Validation sample is small and currently 8 accepted pairs** (not 13); the 24
   literature_supported rows are abstract/AI-triage references, not equivalent
   experimental validation. Accepted 0/8 cannot distinguish α=0.05 from α=0.01.
2. **High residual background:** shuffled promoters retain 44% (α=0.05) / 29%
   (α=0.01) as many pairs as real promoters. The dataset therefore does not support
   declaring either threshold strategy as a validated default for high-confidence
   regulatory links without a global false-discovery strategy.
3. **Mapping coverage dominates loss:** only 467/5,837 identified TFs (8.0%) have strict
   RBH motifs; 24 families have no reference donor; tied candidates (69) are excluded
   from best@0.8; calibrated/exploratory DBD mapping was not evaluated in this run.
4. **Annotation/ortholog projection limits:** 1 kb upstream only, no distal
   enhancers/chromatin, single representative transcript per gene, Arabidopsis→Darmor
   ortholog projection thresholds; four accepted failures have no raw site in the 1 kb
   window, and two have no mapped TF ortholog.
5. **Single genome/species/pack/seed:** Darmor v5 and the internal
   `plant-jaspar-2024-rbh` pack only; decoy seed 1, K=20, grid `1e-4/1e-5/1e-6`,
   k∈{1,2}; no independent DAP-seq/ChIP-seq target benchmark was included here.
6. **Runtime/peak memory:** original full-run peak memory was not instrumented;
   memory values above are measured only where indicated.
7. **Random-control scope:** shuffled promoters preserve dinucleotide counts but may
   not capture all genomic structure; the control is a diagnostic for calibration,
   not a biological negative set.

## 8. Recommendation

- **Do not promote either α setting as a statistically validated default yet.** The
  current architecture, best@0.8 exclusion of tied candidates, `tf_nonspecific`/cluster
  flags, and evidence-level-D labeling should remain; do not weaken them.
- If a threshold-gated background must be exported today, report α=0.01 as the more
  conservative option (0 TFs >25% raw pairs; all motifs E_gene≤0.01; shuffled pairs
  98,344) but clearly disclose the residual background; α=0.05 retains more signal in
  the 280-pair ATRM keyword-candidate layer (39/274 vs 19/274) and has two raw >25% TFs
  (both flagged nonspecific) and 713,944 shuffled pairs. Neither is validated for
  high-confidence regulatory claims.
- Before changing defaults, (i) expand experimentally validated pairs with fragment
  coordinates and independent ortholog evidence, (ii) add a global multiple-testing or
  target-level FDR criterion on top of per-motif E_gene, (iii) evaluate calibrated and
  exploratory DBD mappings for low-coverage families under the same benchmark, and
  (iv) re-run peak-memory instrumentation.

## 9. Commands (summary)

Full commands are in the three sync run directories (`commands.ps1`, `commands.sh`).
Core commands:

```bash
# T7 thresholds (full promoters), then background with per-motif threshold gate
regutrace thresholds --promoters Darmor_v5_promoters_1kb.fa.gz --motifs JASPAR...txt \
  --background-mode empirical --pvalue-grid 1e-4,1e-5,1e-6 --k-grid 1,2 \
  --alpha 0.05 --decoy-multiplier 20 --seed 1 --threads 16 --out motif_thresholds_alpha005.tsv
regutrace background --tf-genes tf_genes.tsv --tf-map tf_map.tsv --sites sites.tsv \
  --testability motif_testability.tsv --promoter-summary promoter-summary.tsv \
  --scan-manifest scan-manifest.json --motifs JASPAR...txt \
  --policy-rows policy_rows.tsv --policy-config policy_config.tsv \
  --policy-version best@0.8-darmor-2026-12-16 --pvalue 1e-4 --min-sites 2 \
  --site-count independent --thresholds motif_thresholds_alpha005.tsv --out background_best08_alpha005.db
regutrace validate-db --db background_best08_alpha005.db

# randomized control (full 101,040 shuffled promoters; see null run MANIFEST/commands)
python scripts/phase5/null_shuffle.py --promoters promoters_1kb.fa.gz \
  --out-fasta shuffled_promoters.fa --out-json null_input.json \
  --limit 0 --min-length 0 --seed 17 --verify
regutrace scan --promoters shuffled_promoters.fa --motifs JASPAR...txt \
  --background-mode empirical --pvalue 1e-4 --threads 16 \
  --sites-out sites.tsv --out evidence.tsv --motif-testability-out ... \
  --promoter-summary-out ... --scan-manifest ...

# reproducible analysis/report tables
python scripts/phase7/t7_benchmark.py --sync-root /path/to/rsWGCNA --out t7_results.json
```
