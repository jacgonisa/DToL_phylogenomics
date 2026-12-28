# HyphAeon-Gen on CENH3 / CENP-A (367 copies)

Applies `hyphaeon-gen` (v0.5.0, Kosakovsky Pond / Weaver / Frost; https://github.com/spond/hyphaeon-gen)
to the curated CENP-A/CENH3 set. The tool needs in-frame coding DNA, so CDS were recovered first.

## Inputs
- **CDS, 367 of the 422 curated copies.** 146 come from the existing HPC sets
  (`CDS_onlyCenpA_Feb2024/PAL2NAL`, `CDS_onlyCenpA_Apr2025`). 221 were extracted with
  `scripts/extract_missing_cenh3_cds.py` (Helixer GFF + genome via `gffread -x`, transcript-level).
  All 367 translate to the curated protein (untrimmed `cenpa430_H3_archaea10.aligned.fasta`), with no internal stops.
- **55 copies unrecovered** (`inputs/unrecovered_55_no_helixer_match.txt`): 29 miniprot-"rescue" loci
  (no Helixer model), 18 other, 8 ENA/chr/SUPER loci with no matching Helixer GFF. Not yet extracted.
- **Protein alignment**: the curated untrimmed 422-copy MSA restricted to these 367 rows; columns kept
  if present in >=50% of sequences -> 135 codons (histone-fold core). Full width was 2734 columns, mostly gap
  (a few long-tailed models, e.g. 593 aa, stretch it).
- **Codon alignment** (`cenh3_codon_367_core.fas`): back-translated from the CDS, verified (367/367 translate to the core protein).
- **Tree**: IQ-TREE 2, VT+G4, on the 135-column protein alignment (`cenh3_367_core_vtg4.treefile`).

## Run
`hyphaeon-gen analyze --fasta cenh3_codon_367_core.fas --tree cenh3_367_core_vtg4.treefile --gene-id CENH3_367 --device auto`
(CUDA, ~2 min; ESM-2 650M prior.)

## Results
Model ladder (BIC, lower = better):

| Model | BIC |
|---|---|
| Rung0 MG94 | 175,292 |
| Rung1 FEL (sitewise) | 171,644 |
| Rung2a ESM-2 dispersed K=4 | 167,065 |
| Rung2b ExcessFEL | 166,656 |
| **Rung3 HyphAeon site** | **165,366 (best)** |

- No site has ω > 1. FEL gives p<0.05 at 124/135 sites (ExcessFEL 95/135), and the significant sites are all purifying (ω 0.005–0.75).
  The core is under strong purifying selection; no positive selection signal.
- Strongest epistatic pairs (Sparse-J, `outputs/epistatic_pairs.csv`): F69–A91, Q57–A91, A94–Q96, Q57–S59.
  Their ESM-2 contact scores are small (<0.1), so they are not obviously contacts.

## Caveats
- Coordinates are codon positions of the 135-column core alignment, not CENH3 residue numbers. Mapping to CENH3
  numbering or to the six GroupSim specificity positions still needs doing.
- Trimming to >=50%-occupied columns drops the N-/C-tails, so tail divergence is not analysed here.
- 55 copies are missing, so this is 87% of the curated set.
- Several long models (593, 566, 492 aa) are in the curated set as-is; they were not re-checked.
- Licence: hyphaeon-gen code is PolyForm Noncommercial 1.0.0; the checkpoint is CC-BY-NC-4.0.

## Files
- `inputs/`: CDS fasta (367), codon alignment, core protein alignment, treefile, HPC extraction report (276 rows), unrecovered list
- `outputs/`: `sites.csv` (per-site FEL/ExcessFEL/Rung3), `epistatic_pairs.csv`, `summary.json`, `tree.nwk`, `analyze.log`
- `scripts/`: HPC extraction script + SLURM file (ran as job 42929175 on icelake, account HENDERSON-SL3-CPU)
- Full `landscape.npz` (2.7 MB) and `landscape.hyphy3.json` are left in the scratchpad, not in the repo.
