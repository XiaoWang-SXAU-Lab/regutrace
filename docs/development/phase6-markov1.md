# Phase 6 — first-order (dinucleotide) null, `--background-mode empirical_markov1`

**Date:** 2026-11-28
**Status:** implemented, compiled, tested, and run end-to-end on real data.
**Opt-in only — not the default.** Not benchmarked against DAP-seq. No policy version. Nothing here
authorises a default change.

## 1. Why a zero-order null is not enough

The Phase 6 composition-calibrated (`empirical`, zero-order) null fixed the species-wide base
composition error. It cannot fix **dinucleotide structure**: A/T homopolymer runs occur above what
the marginal predicts, so an A/T-rich motif collects score for sitting in a tract rather than for
being specific. Measured on Arabidopsis promoters: `P(A|A) = 0.343` vs `P(A) = 0.303`,
`P(T|T) = 0.344` vs `P(T) = 0.304`.

The consequence is visible after the zero-order fix shipped: Dof-family motifs remain 2–3× above the
0.18 chance level (MA1274.1 at 0.546 of HF1 promoters, 0.347 of Arabidopsis promoters), and the
Phase 6 rescan flagged this as the open item.

## 2. The model

`transition[a][b] = P(base = b | previous = a)`, strand-symmetrized
(`T[a][b] = (M[a][b] + M[comp a][comp b]) / 2` with `comp` = `3 - i` for A↔T, C↔G) and fitted from
the scanned promoters with one pseudocount per cell, so every log-odds stays finite.

Scoring:

```
position 0 : log2( pfm_0[b] / stationary[b] )        (no predecessor inside the window)
position j : log2( pfm_j[b] / transition[a][b] )
```

The null is exact, by dynamic programming over `(score, previous base)`, quantized at scale 10 and
aggregated over the last base before the tail is accumulated — the same discretization contract as
`build_null`.

**The correction is two-sided, and that is the point.** A model that only ever tightened thresholds
would be a bug. With homopolymer attraction, an *alternating* A/T consensus becomes rarer, not
commoner, so the first-order null is *less* demanding for it. Both directions are covered by tests
(`markov1_charges_a_tract_for_being_a_tract`, `markov1_assessment_is_two_sided_not_merely_stricter`).

## 3. Measured effect

**Calibration** (Arabidopsis, paired rescan of the same 500 promoters, 30 testable motifs,
chance = 0.180):

| | zero-order | first-order |
|---|---:|---:|
| Median coverage | 0.189 | 0.164 |
| Median \|coverage − chance\| | 0.066 | **0.027** |
| Maximum coverage | 0.408 | **0.220** |
| Motifs above 2× chance | 6 | **0** |
| Motifs within ±0.05 of chance | 13 / 30 | **23 / 30** |

**Testability is unchanged, not worsened** (all 927 JASPAR 2026 plant CORE motifs, p = 1e-4):
uniform 108 unscannable, zero-order 106, first-order 110. Relative to zero-order, 14 become
unscannable (13 heptamers, 1 octamer) and 10 are recovered. The shortest attainable motif length is
6 under both.

So the trade-off is not calibration-versus-testability. `p = 1e-4` remains length-blind and no null
order fixes that; the per-motif attainable-floor policy is a **separate, additive** fix.

## 4. Implementation

| File | Change |
|---|---|
| `crates/regutrace-core/src/scan.rs` | `Markov1Null`, `build_markov1_null`, `scan_promoter_markov1`, `Scanner::new_markov1`; `Scanner` now holds a `ScanKind` enum so the zero-order path is byte-for-byte unchanged |
| `crates/regutrace-cli/src/scan_phase3.rs` | `BackgroundModel.transition`; the `empirical_markov1` arm fits it; `scanner_for()` is the single place that picks a kernel, so the null and the score table cannot diverge; `ScanKeyBase` hashes the transition |
| `crates/regutrace-cli/src/main.rs` | accepts the mode, usage text, widened mutual-exclusion check |
| `crates/regutrace-cli/src/pipeline.rs` | accepts the mode |

Two invariants worth keeping:

- **Cache safety.** The transition matrix is part of the scan key, so a zero-order cache entry can
  never be reused for a first-order scan. A flag byte distinguishes the two null families.
- **Provenance.** The manifest records `background.order`, `background.transition_acgt` and a
  `null_model.description` naming the order, so no result can be read without knowing which null
  produced it.

Tests added (7): degeneracy to zero-order when the transition is independent, exact enumeration
against a 2-position brute force, two-sidedness, tract charging, coordinate agreement, mode
acceptance, and mutual exclusion with an explicit `--background`.

## 5. End-to-end check on real data

Rust, 33,309 Arabidopsis promoters, both strands, p = 1e-4, 4 motifs:

| Motif | Length | zero-order | first-order | reduction |
|---|---:|---:|---:|---:|
| MA1274.1 (Dof3.6) | 21 | 0.344 | 0.228 | 0.34 |
| MA1267.2 (Dof) | 19 | 0.336 | 0.221 | 0.34 |
| MA0559.1 | 14 | 0.334 | 0.221 | 0.34 |
| MA1039.1 (MYB 8-mer) | 8 | 0.169 | 0.133 | 0.21 |

Total unique PWM sites fell 53,908 → 32,389. Manifest reports
`mode = empirical_promoter_markov1`, `order = 1`, transition rows summing to 1 and strand-symmetric.
Independent Python modelling predicted the same direction and a slightly larger reduction (0.46) on
a 500-promoter sample over a different promoter set; absolute values are not comparable between the
two because the promoter sets differ (33,309 vs 27,628).

## 6. What is deliberately not done

- **Not the default.** `empirical` remains the default. Switching requires a DAP-seq benchmark: a
  null can be perfectly calibrated and still rank targets badly.
- **No policy version.** `phase5-v1` and schema v3 are untouched.
- **No full HF1 rescan under the first-order null**, and no installer rebuild.
- The transition is global per scan, not per promoter. A per-promoter model would remove more
  structure but costs a separate null per promoter.

## 7. Verification

```bash
cd ~/Bio-info-PRJ/regutrace
cargo test --workspace          # 143 passed: 59 CLI unit + 8 cli.rs + 2 phase3.rs + 74 core

# end to end, and the manifest must name the order
regutrace scan --genome g.fa --gff a.gff3 --motifs m.jaspar --out e.tsv \
  --scan-manifest man.json --background-mode empirical_markov1
python3 -c "import json;d=json.load(open('man.json'));print(d['background']['order'], d['null_model']['order'], d['background']['transition_acgt'])"
```

Rollback is `--background-mode empirical`, which is also the default.
