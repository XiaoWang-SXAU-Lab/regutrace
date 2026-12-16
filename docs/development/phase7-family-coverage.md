# Phase 7 plant TF-family motif mapping coverage audit

**Date:** 2026-12-16 · **Software:** ReguTrace `main` `d476337` · **Reproduce:** `scripts/phase7/family_coverage.py`

This audit reads existing Darmor T7 artifacts without rescanning or remapping:
`runs/windows-x64/regutrace-pipeline-2026-12-16/{tf_genes,tf_map,tf_map.diagnostics}.tsv`,
the best@0.8 policy table, and the plant pack `plant-jaspar-2024-rbh/reference-map.tsv`.
The full per-family table (including donor species lists and mapping methods) is
checked in as [`phase7-family-coverage.tsv`](phase7-family-coverage.tsv).

## Scope and decision

- ReguTrace identifies local TFs by PlantTFHunter family rules/HMMs; motif transfer is
  inferred, not experimental binding evidence. A TF-family lid is not an assay result.
- This audit uses the current **whole-protein strict reciprocal best-hit** run, plus its
  69 tied candidates. Calibrated DBD and exploratory DBD mappings were **not run** for
  this benchmark (`dbd_calibrated_mappings_in_this_run=0`,
  `dbd_exploratory_mappings_in_this_run=0`); their absence here is a benchmark scope
  limitation, not evidence that DBD transfer fails.
- **An unmapped TF is a coverage limitation, not evidence that the TF has no DNA-binding
  specificity.** Failure reasons are dominated by lack of a reciprocal best hit or
  identity/coverage filters; 24 identified families have no reference donor at all.
- No new default reference pack is proposed here. The current `plant-jaspar-2024-rbh`
  pack remains `legacy_unverified` in the registry (615 donors, 615 motifs, 15 donor
  species; no donor DBD coordinates or donor-level licenses recorded). JASPAR 2026 is
  CC BY 4.0 and a candidate pack was built in Phase 1, but donor re-audit and target-level
  benchmarking are still required before it can replace JASPAR 2024. CIS-BP 3.10 remains
  redistribution-blocked, and PlantTFDB redistribution is unverified (see
  `phase1-report.md` and `phase2.6-cisbp-method-review.md`).

## Global summary

| Metric | Value |
|---|---:|
| Darmor TF catalogue genes (all) | 6,028 |
| Identified TF genes | 5,837 |
| Identification-ambiguous (multi-family/composite labels) | 191 |
| `tf_map.tsv` rows / distinct TFs / distinct motifs | 536 / 536 / 501 |
| Strict reciprocal mappings (`reciprocal_protein_similarity`) | 467 / 5,837 identified = **8.00%** |
| Tied candidates (`reciprocal_protein_tied_candidate`) | 69 |
| Any candidate mapping (strict + tied) | 536 / 5,837 = 9.18% |
| Best@0.8 policy selected TFs (tied candidates excluded as ambiguous) | 467 |
| Reference pack | 615 donors, 615 motifs, 15 species, 34 family labels |
| Catalogue family labels | 64 (58 with identified local genes; 6 composite ambiguous labels) |
| Identified family labels with zero reference donors | 24 |
| Identified families with donors but zero strict mappings | 1 (`FAR1`) |

Confidence categories are kept distinct: strict reciprocal (`467`), tied/ambiguous
candidates (`69`, excluded by best@0.8), calibrated DBD (`0` in this run), exploratory
DBD (`0` in this run), and unmapped identified TF genes (`5,492`).

## Families with no reference donors

These 24 identified family labels (with local identified gene counts in parentheses) have
no donor in the current pack, so whole-protein transfer cannot map them:

C3H (165), GRAS (104), TALE (65), CO-like (48), WOX (48), NF-YB (47), NF-YA (41), GeBP (38),
SRS (35), NF-YC (27), YABBY (22), Whirly (9), HB-other (15), LSD (13), HB-PHD (8), NF-X1 (8),
S1Fa-like (12), ARR-B (12), DBB (33), G2-like (16), NZZ/SPL (4), HRT-like (5), SAP (2), STAT (2).

`FAR1` has 2 donors and 2 motifs but 0 strict mappings (11 `BELOW_IDENTITY_OR_COVERAGE`,
1 `NO_BLAST_HIT`), i.e. a donor-presence/sequence-divergence issue rather than an absent donor.

## Families with donors but low strict coverage (<10% of identified genes)

| Family | Identified | Strict mapped | Strict rate | Donors / motifs |
|---|---:|---:|---:|---:|
| M-type | 168 | 1 | 0.60% | 1 / 1 |
| LBD | 136 | 1 | 0.74% | 5 / 5 |
| B3 | 210 | 3 | 1.43% | 4 / 4 |
| Nin-like | 53 | 1 | 1.89% | 1 / 1 |
| C2H2 | 361 | 19 | 5.26% | 21 / 21 |
| bHLH | 561 | 31 | 5.53% | 36 / 36 |
| MYB-related | 272 | 16 | 5.88% | 21 / 21 |
| ARF | 63 | 4 | 6.35% | 13 / 13 |
| GATA | 122 | 9 | 7.38% | 12 / 12 |
| ZF-HD | 62 | 5 | 8.06% | 5 / 5 |
| EIL | 23 | 2 | 8.70% | 3 / 3 |
| GRF | 34 | 3 | 8.82% | 3 / 3 |
| HSF | 96 | 9 | 9.38% | 10 / 10 |
| Trihelix | 111 | 11 | 9.91% | 13 / 13 |

The largest absolute gaps among donor-present families are bHLH (561 identified, 31
mapped), C2H2 (361, 19), MYB-related (272, 16), B3 (210, 3), M-type (168, 1), LBD (136, 1),
and GATA (122, 9). Families with multiple donor species (for example TCP has 7 donor
species, ERF 4, and many families only Arabidopsis donors) and per-family species lists are
listed in the TSV.

## Complete per-family table

`Ident` = identified local genes; `Strict` = reciprocal protein RBH; `Tied` = tied
reciprocal candidates (mapped in test policy, excluded by best@0.8); `Best` = best@0.8
selected TFs; `Unmapped` = identified genes without any strict/tied mapping; `Donors` /
`Motifs` / `Species` = reference donor counts; `Top reasons` = primary diagnostics from the
per-TF diagnostic table (up to four).

| Family | Ident | Strict | Tied | Best@0.8 | Unmapped | Ambig | Donors | Motifs | Species | Top primary reasons |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| bHLH | 561 | 31 | 0 | 31 | 530 | 0 | 36 | 36 | 3 | BELOW_IDENTITY_OR_COVERAGE:365;NOT_RECIPROCAL_BEST:108;NO_BLAST_HIT:57;MAPPED:31 |
| MYB | 501 | 58 | 12 | 58 | 431 | 0 | 69 | 69 | 3 | NOT_RECIPROCAL_BEST:281;BELOW_IDENTITY_OR_COVERAGE:143;MAPPED:58;MAPPED_TIED:12 |
| ERF | 451 | 65 | 12 | 65 | 374 | 0 | 95 | 95 | 4 | NOT_RECIPROCAL_BEST:306;BELOW_IDENTITY_OR_COVERAGE:68;MAPPED:65;MAPPED_TIED:12 |
| NAC | 411 | 45 | 8 | 45 | 358 | 0 | 53 | 53 | 1 | NOT_RECIPROCAL_BEST:216;BELOW_IDENTITY_OR_COVERAGE:137;MAPPED:45;MAPPED_TIED:8 |
| C2H2 | 361 | 19 | 0 | 19 | 342 | 0 | 21 | 21 | 2 | BELOW_IDENTITY_OR_COVERAGE:123;NO_BLAST_HIT:112;NOT_RECIPROCAL_BEST:107;MAPPED:19 |
| WRKY | 285 | 40 | 8 | 40 | 237 | 0 | 46 | 46 | 1 | NOT_RECIPROCAL_BEST:169;BELOW_IDENTITY_OR_COVERAGE:68;MAPPED:40;MAPPED_TIED:8 |
| MYB-related | 272 | 16 | 2 | 16 | 254 | 0 | 21 | 21 | 3 | FAMILY_MISMATCH:72;NOT_RECIPROCAL_BEST:70;NO_BLAST_HIT:59;BELOW_IDENTITY_OR_COVERAGE:53 |
| bZIP | 267 | 30 | 7 | 30 | 230 | 0 | 47 | 47 | 6 | NOT_RECIPROCAL_BEST:139;BELOW_IDENTITY_OR_COVERAGE:85;MAPPED:30;MAPPED_TIED:7 |
| B3 | 210 | 3 | 0 | 3 | 207 | 0 | 4 | 4 | 2 | NO_BLAST_HIT:153;BELOW_IDENTITY_OR_COVERAGE:42;NOT_RECIPROCAL_BEST:7;FAMILY_MISMATCH:5 |
| HD-ZIP | 191 | 23 | 2 | 23 | 166 | 0 | 27 | 27 | 2 | NOT_RECIPROCAL_BEST:130;BELOW_IDENTITY_OR_COVERAGE:27;MAPPED:23;NO_BLAST_HIT:9 |
| M-type | 168 | 1 | 0 | 1 | 167 | 0 | 1 | 1 | 1 | BELOW_IDENTITY_OR_COVERAGE:79;FAMILY_MISMATCH:61;NO_BLAST_HIT:19;NOT_RECIPROCAL_BEST:8 |
| C3H | 165 | 0 | 0 | 0 | 165 | 0 | 0 | 0 | 0 | NO_REFERENCE_DONOR:165 |
| Dof | 156 | 21 | 2 | 21 | 133 | 0 | 31 | 31 | 3 | NOT_RECIPROCAL_BEST:108;BELOW_IDENTITY_OR_COVERAGE:25;MAPPED:21;MAPPED_TIED:2 |
| MIKC | 142 | 15 | 4 | 15 | 123 | 0 | 19 | 19 | 3 | NOT_RECIPROCAL_BEST:116;MAPPED:15;BELOW_IDENTITY_OR_COVERAGE:7;MAPPED_TIED:4 |
| LBD | 136 | 1 | 4 | 1 | 131 | 0 | 5 | 5 | 2 | BELOW_IDENTITY_OR_COVERAGE:112;NOT_RECIPROCAL_BEST:18;MAPPED_TIED:4;MAPPED:1 |
| GATA | 122 | 9 | 0 | 9 | 113 | 0 | 12 | 12 | 1 | NOT_RECIPROCAL_BEST:71;BELOW_IDENTITY_OR_COVERAGE:42;MAPPED:9 |
| Trihelix | 111 | 11 | 0 | 11 | 100 | 0 | 13 | 13 | 3 | BELOW_IDENTITY_OR_COVERAGE:49;NOT_RECIPROCAL_BEST:33;NO_BLAST_HIT:18;MAPPED:11 |
| GRAS | 104 | 0 | 0 | 0 | 104 | 0 | 0 | 0 | 0 | NO_REFERENCE_DONOR:104 |
| HSF | 96 | 9 | 2 | 9 | 85 | 0 | 10 | 10 | 1 | NOT_RECIPROCAL_BEST:45;BELOW_IDENTITY_OR_COVERAGE:40;MAPPED:9;MAPPED_TIED:2 |
| TCP | 76 | 14 | 4 | 14 | 58 | 0 | 30 | 30 | 7 | NOT_RECIPROCAL_BEST:43;BELOW_IDENTITY_OR_COVERAGE:15;MAPPED:14;MAPPED_TIED:4 |
| TALE | 65 | 0 | 0 | 0 | 65 | 0 | 0 | 0 | 0 | NO_REFERENCE_DONOR:65 |
| ARF | 63 | 4 | 2 | 4 | 57 | 0 | 13 | 13 | 2 | BELOW_IDENTITY_OR_COVERAGE:33;NOT_RECIPROCAL_BEST:24;MAPPED:4;MAPPED_TIED:2 |
| SBP | 63 | 10 | 0 | 10 | 53 | 0 | 15 | 15 | 2 | NOT_RECIPROCAL_BEST:44;MAPPED:10;BELOW_IDENTITY_OR_COVERAGE:9 |
| ZF-HD | 62 | 5 | 0 | 5 | 57 | 0 | 5 | 5 | 1 | NOT_RECIPROCAL_BEST:40;BELOW_IDENTITY_OR_COVERAGE:17;MAPPED:5 |
| Nin-like | 53 | 1 | 0 | 1 | 52 | 0 | 1 | 1 | 1 | BELOW_IDENTITY_OR_COVERAGE:43;NOT_RECIPROCAL_BEST:8;MAPPED:1;NO_BLAST_HIT:1 |
| AP2 | 48 | 5 | 0 | 5 | 43 | 0 | 7 | 7 | 2 | BELOW_IDENTITY_OR_COVERAGE:25;NOT_RECIPROCAL_BEST:18;MAPPED:5 |
| CO-like | 48 | 0 | 0 | 0 | 48 | 0 | 0 | 0 | 0 | NO_REFERENCE_DONOR:48 |
| WOX | 48 | 0 | 0 | 0 | 48 | 0 | 0 | 0 | 0 | NO_REFERENCE_DONOR:48 |
| NF-YB | 47 | 0 | 0 | 0 | 47 | 0 | 0 | 0 | 0 | NO_REFERENCE_DONOR:47 |
| NF-YA | 41 | 0 | 0 | 0 | 41 | 0 | 0 | 0 | 0 | NO_REFERENCE_DONOR:41 |
| GeBP | 38 | 0 | 0 | 0 | 38 | 0 | 0 | 0 | 0 | NO_REFERENCE_DONOR:38 |
| SRS | 35 | 0 | 0 | 0 | 35 | 0 | 0 | 0 | 0 | NO_REFERENCE_DONOR:35 |
| CPP | 34 | 4 | 0 | 4 | 30 | 0 | 4 | 4 | 1 | NOT_RECIPROCAL_BEST:15;BELOW_IDENTITY_OR_COVERAGE:15;MAPPED:4 |
| GRF | 34 | 3 | 0 | 3 | 31 | 0 | 3 | 3 | 2 | BELOW_IDENTITY_OR_COVERAGE:25;NOT_RECIPROCAL_BEST:6;MAPPED:3 |
| DBB | 33 | 0 | 0 | 0 | 33 | 0 | 0 | 0 | 0 | NO_REFERENCE_DONOR:33 |
| E2F/DP | 32 | 4 | 0 | 4 | 28 | 0 | 4 | 4 | 1 | NOT_RECIPROCAL_BEST:16;NO_BLAST_HIT:9;MAPPED:4;BELOW_IDENTITY_OR_COVERAGE:3 |
| BES1 | 30 | 6 | 0 | 6 | 24 | 0 | 6 | 6 | 1 | NOT_RECIPROCAL_BEST:22;MAPPED:6;BELOW_IDENTITY_OR_COVERAGE:2 |
| NF-YC | 27 | 0 | 0 | 0 | 27 | 0 | 0 | 0 | 0 | NO_REFERENCE_DONOR:27 |
| BBR-BPC | 25 | 3 | 0 | 3 | 22 | 0 | 3 | 3 | 1 | NOT_RECIPROCAL_BEST:17;BELOW_IDENTITY_OR_COVERAGE:5;MAPPED:3 |
| CAMTA | 25 | 4 | 0 | 4 | 21 | 0 | 4 | 4 | 1 | BELOW_IDENTITY_OR_COVERAGE:12;NOT_RECIPROCAL_BEST:8;MAPPED:4;NO_BLAST_HIT:1 |
| RAV | 25 | 3 | 0 | 3 | 22 | 0 | 3 | 3 | 1 | NOT_RECIPROCAL_BEST:21;MAPPED:3;BELOW_IDENTITY_OR_COVERAGE:1 |
| EIL | 23 | 2 | 0 | 2 | 21 | 0 | 3 | 3 | 3 | BELOW_IDENTITY_OR_COVERAGE:12;NOT_RECIPROCAL_BEST:9;MAPPED:2 |
| YABBY | 22 | 0 | 0 | 0 | 22 | 0 | 0 | 0 | 0 | NO_REFERENCE_DONOR:22 |
| G2-like | 16 | 0 | 0 | 0 | 16 | 0 | 0 | 0 | 0 | NO_REFERENCE_DONOR:16 |
| HB-other | 15 | 0 | 0 | 0 | 15 | 0 | 0 | 0 | 0 | NO_REFERENCE_DONOR:15 |
| LSD | 13 | 0 | 0 | 0 | 13 | 0 | 0 | 0 | 0 | NO_REFERENCE_DONOR:13 |
| ARR-B | 12 | 0 | 0 | 0 | 12 | 0 | 0 | 0 | 0 | NO_REFERENCE_DONOR:12 |
| FAR1 | 12 | 0 | 0 | 0 | 12 | 0 | 2 | 2 | 1 | BELOW_IDENTITY_OR_COVERAGE:11;NO_BLAST_HIT:1 |
| S1Fa-like | 12 | 0 | 0 | 0 | 12 | 0 | 0 | 0 | 0 | NO_REFERENCE_DONOR:12 |
| Whirly | 9 | 0 | 0 | 0 | 9 | 0 | 0 | 0 | 0 | NO_REFERENCE_DONOR:9 |
| HB-PHD | 8 | 0 | 0 | 0 | 8 | 0 | 0 | 0 | 0 | NO_REFERENCE_DONOR:8 |
| NF-X1 | 8 | 0 | 0 | 0 | 8 | 0 | 0 | 0 | 0 | NO_REFERENCE_DONOR:8 |
| VOZ | 8 | 1 | 0 | 1 | 7 | 0 | 1 | 1 | 1 | NOT_RECIPROCAL_BEST:7;MAPPED:1 |
| HRT-like | 5 | 0 | 0 | 0 | 5 | 0 | 0 | 0 | 0 | NO_REFERENCE_DONOR:5 |
| LFY | 4 | 1 | 0 | 1 | 3 | 0 | 1 | 1 | 1 | NOT_RECIPROCAL_BEST:3;MAPPED:1 |
| NZZ/SPL | 4 | 0 | 0 | 0 | 4 | 0 | 0 | 0 | 0 | NO_REFERENCE_DONOR:4 |
| SAP | 2 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 0 | NO_REFERENCE_DONOR:2 |
| STAT | 2 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 0 | NO_REFERENCE_DONOR:2 |
| ARR-B;MYB-related | 0 | 0 | 0 | 0 | 0 | 34 | 0 | 0 | 0 | AMBIGUOUS_EXCLUDED:34 |
| B3;C3H | 0 | 0 | 0 | 0 | 0 | 3 | 0 | 0 | 0 | AMBIGUOUS_EXCLUDED:3 |
| G2-like;MYB-related | 0 | 0 | 0 | 0 | 0 | 151 | 0 | 0 | 0 | AMBIGUOUS_EXCLUDED:151 |
| HD-ZIP;bZIP | 0 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | AMBIGUOUS_EXCLUDED:1 |
| MYB-related;Trihelix | 0 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | AMBIGUOUS_EXCLUDED:1 |
| NF-YB;Trihelix | 0 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | AMBIGUOUS_EXCLUDED:1 |

## Interpretation and limits

1. The largest loss is before any promoter scan: only 536/5,837 (9.18%) identified TFs
   have a candidate motif under whole-protein transfer. This dominates the final target
   coverage; scanning cannot recover an unmapped TF.
2. Reference donor absence (24 families, 779 identified genes) is a pack-completeness gap,
   not a biological negative. Adding donors requires license verification, sequence/DBD
   provenance, and independent target-level benchmarking before changing the default.
3. Even donor-present families show low strict transfer rates (e.g. bHLH 5.5%, C2H2 5.3%),
   indicating divergence/paralogy/whole-protein stringency rather than lack of TF family
   binding domains. Calibrated/exploratory DBD mapping is the relevant next evaluation,
   but must not be presented as validated without independent target benchmarking.
4. Tied candidates are not collapsed or relabelled as strict. They remain in
   `tf_map.tsv` as `reciprocal_protein_tied_candidate`, and best@0.8 excludes them.
