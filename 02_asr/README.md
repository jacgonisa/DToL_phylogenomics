# 02 — Ancestral state reconstruction of centromere architecture (325 species)

Fits Markov (Mk) models of centromere-type evolution on the calibrated
chronogram and tests the α–ω cyclical hypothesis (can centromere type cycle
between Satellite- and Transposon-based states?). Run on the **chronos-correlated**
tree from `01_species_tree/`.

States: **H** Holocentric · **Mixed** (Sat/Transposon) · **Sat** Satellite · **Trans** Transposon.

**The analysis reported in the paper is the 3-state comparison** (H / Sat / Trans, 277
species; section "3-state model set" below). The 4-state pipeline described first, which
keeps Mixed as its own state, is the earlier exploratory version.

> **Paths:** scripts use `getwd()` = parent of the ASR root and carry absolute
> paths from the original analysis dir; edit accordingly to run elsewhere.

## Inputs (`inputs/{full,metazoa,viridiplantae}_chronos_correlated/`)
- `tree_renamed.nw` — the chronos-correlated chronogram, pruned to each clade.
- `branch_symbol_anno.tsv` — per-species architecture annotation.
Built by `scripts/00_prepare_inputs.R`.

## Pipeline (`scripts/`, run in order)
- `37_test_cyclical_ARD_irrevH.R` — fit ER/ARD/ARD_irrevH/TerminalTrans, LRT, stochastic maps
- `38_find_reversals.R`, `39_independent_cycles.R` — detect X→Y→X reversals, count independent cycles
- `40_all_models_table.R` — AICc table for ER/SYM/ARD/ARD_irrevH/TerminalTrans (+ `44_model_table.R` formats it)
- `41_Qmatrix_plots.R` — rate-matrix visualisations
- `43_cycles_tree_mk_parsimony.R` — Mk (phytools `ancr`) + Fitch parsimony ASR on the tree
- `02_custom_models.R` — design matrices (incl. `ARD_irrevH`: H is an irreversible sink)

## Results on the converged chronos-correlated tree (`outputs/`)
Model comparison (Akaike weights):

| Dataset | Best model | weight | note |
|---|---|---|---|
| Full tree | **ARD_irrevH** | 0.76 | H irreversible |
| Metazoa | **ARD_irrevH** | 0.97 | H irreversible |
| Viridiplantae | **SYM** | 0.59 | ARD_irrevH within ΔAICc 1.7 (comparable) |

Cycles (Mk ASR):
- **Metazoa**: 1 broad Sat→Trans→Sat (Hymenoptera/Diptera/Coleoptera/…, 67 tips) + 1 Trans→Sat→Trans (12 tips).
- **Viridiplantae**: 2 Trans→Sat→Trans (Monocots+Dicots; Bryophyta), 0 Sat→Trans→Sat.

Figures: `outputs/all_models/model_comparison_table.{png,pdf}`,
`outputs/cycles_mk_parsimony/{dataset}_chronos_correlated_{mk,parsimony}_{rectangular,fan}.{png,pdf}`.

## 3-state model set (H / Sat / Trans) — the analysis in the paper

The 4-state table above (`40_all_models_table.R`) fits only 5 models. For the
paper we use the **3-state** analysis: Mixed (Satellite/transposon, n=11) and
Unknown/Monocentric-unknown taxa (n=37) are pruned, leaving 277 species (41 H, 147 Sat,
89 Trans), and **seven models** are fit:
ER, SYM, ARD, ARD_irrevH, ARD_irrevH_noDirectST, ARD_irrevH_noSatToTrans,
ARD_irrevH_noTransToSat.

Pruning removes tips only. The dated tree is not re-estimated; the topology and every
divergence time among the remaining species are identical to the full 325-species tree
(the pruned tree is simply the subtree spanning the 277 species, so its root is their
common ancestor).

Scripts: `scripts/40b_all_models_3state.R` (reads this repo's own
`inputs/{ds}_chronos_correlated/`; AICc + AIC Akaike weights),
`scripts/40c_all_models_3state_mcmctree.R` (same on the MCMCTree-dated tree) and
`scripts/40d_transition_rates_3state.R` (fitted rates →
`outputs/all_models_3state/transition_rates_3state.tsv`).

### Results on the chronos-correlated tree (`outputs/all_models_3state/`)
| Dataset | Best (AICc) | w | note |
|---|---|---|---|
| Full tree (n=277) | **ARD_irrevH** | 0.49 | SYM within ΔAICc 0.18 (w = 0.44) |
| Metazoa (n=165) | **ARD_irrevH** | 0.89 | H irreversible |
| Viridiplantae (n=77) | **SYM** | 0.65 | ARD_irrevH ΔAICc 2.1 (w = 0.23) |

The two one-directional models (noSatToTrans / noTransToSat) always carry
≈0 weight — evidence for **bidirectional Satellite<->Transposon cycling**.
Figures: `outputs/all_models_3state/all_models_3state_weights.{png,pdf}`;
model diagrams (allowed transitions per model): `outputs/all_models_3state/model_schematics_3state.{png,pdf}`;
rate-flow diagrams (ARD_irrevH, the Sat<->Trans cycle): `outputs/all_models_3state/flow_diagrams_3state_ARD_irrevH.{png,pdf}`.
