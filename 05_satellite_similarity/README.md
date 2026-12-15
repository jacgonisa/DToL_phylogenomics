# 05 — Satellite similarity decay & half-life (325 species)

How fast centromeric satellite sequences diverge, as a function of species
divergence time (from the calibrated chronogram in `01_species_tree/`).

> **Paths:** scripts carry absolute paths from the original analysis directory;
> edit the `ROOT`/`PUB` variables to run elsewhere.

## 0. Sample satellite repeats
```
python3 scripts/sample_satellite_repeats.py
```
From the final (November 2026) filtered TRASH repeat tables: the repeats of each species'
centromeric satellite families, ≥ 50 bp, random 10% capped at 1,000 per species (seed 42).

## 1. Pairwise satellite similarity (BLASTN all-vs-all)
```
python3 scripts/seqsim_blastn_melters_325sp.py
```
BLASTN all-vs-all of the sampled satellite monomers between species (Melters
et al. 2013 style); species with at least 50 sampled repeats. Output: `data/seqsim_blastn_melters_325sp.tsv`
(`spA, spB, mya, mean_pct_id, frac_sig, n_hits, group`).

## 2. Decay curve & half-life
```
python3 scripts/halflife_chronos_correlated_325sp.py
```
- Divergence time `mya` recomputed per pair as the MRCA age in the
  **chronos-correlated λ=0.1** chronogram (`01_species_tree/data/full_325sp_calibrated_correlatedlambda01.nwk`).
- Node-averaged (one point per MRCA), then fit `H = A·exp(−λt) + C`
  (empirical floor `C` free); half-life `t½ = ln(2)/λ`.

Output: `figures/seqsim_halflife_chronos_correlated_325sp.{png,pdf}` +
`data/halflife_chronos_correlated_325sp.tsv`.

## Result (paper tree, final satellite tables)
| Clade | half-life | floor | nodes |
|---|---|---|---|
| Chordata | 9.4 My | 28.7% | 23 |
| Invertebrates | 20.4 My | 31.1% | 84 |
| Viridiplantae | 6.1 My | 31.9% | 50 |

Mean of the three ≈ 12 My. The per-clade values depend on the dating: across 21 chronos
re-runs the mean stays within 10–18 My, but the invertebrate value ranges 14–33 My, and on
the MCMCTree-dated tree the three clades are 8.0 / 11.2 / 10.4 My. The overall half-life
(roughly 10 My) and the ~30% floor are robust; the ranking of the clades is not.

**Note:** an earlier "oldest node still ≥60% identity" marker was removed — it was
driven by over-dated shallow nodes (e.g. *Schoenoplectus lacustris × tabernaemontani*
is dated 17.6 My in-tree but ~3.4 My in TimeTree), so it overstated satellite
persistence.
