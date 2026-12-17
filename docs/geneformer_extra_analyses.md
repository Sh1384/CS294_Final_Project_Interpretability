# Geneformer: depth analyses A–E

Analyses that existed for scGPT only (REPORT §5.4, §5.5, §5.7, §5.9, §5.13, §5.14), run for Geneformer
(18 layers, d = 1152; `--model geneformer --max_len 2048 --bs 64`). Readout for V = Geneformer's masked-gene
head on the final `<cls>` state (REPORT §5.16); every composite below is hmean(E, S, V), two-fold unless
stated. Because additive steering barely works on Geneformer while SAE clamping does (REPORT §5.8 / §5.16),
tier 3 (SAE clamping) was run next to tier 1 everywhere.

Method labels: `diffmeans`, `probe`, `pca|ica|sae:top1`, `pca|ica|sae:combo10` (top-10 additive combination),
`random` (tier 1, additive); `sae:clamp1|10|50` (set the top-M label-associated SAE features to their mean
train target-state activation, per token), `sae:top1pos` (tier 3). SAE rows are means over 5 seeds.

All pipeline jobs (`logs/dg_*`) finished with exit 0, except the first tier-3 donor bootstrap, which crashed
and was rerun (see "Script changes").

## Summary

| Analysis | scGPT conclusion | Geneformer |
|---|---|---|
| A. PBMC interferon, 8 cell types | one diff-of-means direction steers every cell type (E 0.56–0.85); SAE top-10 competitive | **Does not hold.** Nothing steers the interferon response: best composite 0.15 (clamp-1, L8); diff-of-means 0.02 / 0.09; clamp-10 / 50 ≤ 0.03 and move cells *away* from stimulated cells. The clamping advantage seen on T cells does not carry over. |
| B. Transfer to Szabo / Soskic | direction transfers, dose does not (Szabo E = 0 zero-shot, 0.29 oracle); Soskic 5 d zero-shot E 0.46–0.51 for diff-of-means / PCA / ICA | **Holds for SAE clamps, not for additive directions.** Soskic 5 d zero-shot clamp-10 E 0.49, V 0.49 (in-distribution 0.49 / 0.42); Szabo E = 0 zero-shot, 0.16–0.22 with oracle dose; additive ≤ 0.19 zero-shot everywhere. |
| C. 106 donors (63 / 21 / 22) | headline replicates, ±0.01 across donors | **Replicates.** clamp-10 0.46 [0.46, 0.47] / 0.38 [0.37, 0.38] at L5 / L8; diff-of-means 0.09 / 0.10; best additive 0.24–0.26. |
| D. Atlas-trained dictionaries | atlas ≤ in-distribution; all below diff-of-means | **Holds for clamps** (clamp-10 0.32 vs 0.52; clamp-50 0.35 vs 0.49); additive directions are weak from either source (≤ 0.21). Atlas clamps still beat additive diff-of-means (0.13). |
| E(i). Cell-level dictionaries | PCA / ICA top-1 (0.65–0.68) ≥ diff-of-means (0.61) | **Does not hold.** PCA / ICA top-1 0.12 / 0.14 ≈ diff-of-means 0.14; everything additive is weak. |
| E(ii). Random-init model | best AUROC 1.00 → 0.60; ≈ 70 % of features still pass enrichment | **Holds.** best AUROC 1.00 → 0.63–0.64; enrichment 86–100 % → 57–63 % (random directions 100 % → 75 %). |

## A. Diverse cell types: interferon-β in PBMCs (Kang)

Run `pbmc_geneformer`, layers 5 and 8.

- Extraction: `01_extract.py --dataset pbmc --n_train 12000 --n_val 4000 --n_test 4000 --tok_per_cell 40 --layers 5 8`
  (40 instead of 48 tokens per cell for disk; 640,000 tokens kept, 480,000 train). Cells: train 6,034 control /
  5,966 stimulated (4 donors), val 1,975 / 2,025 (2 donors), test 1,995 / 2,005 (2 donors).
- Dictionaries (`02`, defaults): PCA-128 val FVU 0.40 (L5) / 0.42 (L8); SAE-2048 val FVU 0.23. Best train AUROC for
  the stimulation label at L5: SAE 0.98–0.99, PCA 0.90, ICA 0.87 (L8: SAE 0.99–1.00).
- Steering: tiers 1 and 3, `--alphas 0.25 0.5 1 2 3 4 6 8 12 16 24 32 --n_val 800 --n_test 1200 --n_tgt 1200`.
- V ceiling on this dataset (real stimulated − control through the readout vs measured logFC): 0.46 (val), 0.47 (test).

Composite / E / S / V (two-fold; `results/report/geneformer_extra_pbmc.csv`):

| Method | L5 comp | E | S | V | L8 comp | E | S | V |
|---|---|---|---|---|---|---|---|---|
| Diff-of-means | 0.02 | 0.02 | 0.98 | 0.02 | 0.09 | 0.11 | 0.97 | 0.05 |
| Logistic probe | 0.00 | 0.00 | 1.00 | 0.01 | 0.10 | 0.09 | 0.98 | 0.06 |
| PCA top-10 | 0.00 | 0.00 | 1.00 | 0.00 | 0.08 | 0.04 | 0.99 | 0.09 |
| ICA top-10 | 0.08 | 0.04 | 0.99 | 0.08 | 0.00 | 0.00 | 1.00 | 0.02 |
| SAE top-10 | 0.00 | 0.00 | 1.00 | 0.00 | 0.01 | 0.02 | 0.99 | 0.01 |
| PCA / ICA / SAE top-1 | 0.00 | ≤ 0.001 | 1.00 | ≤ 0.01 | 0.00 | ≤ 0.01 | 1.00 | 0.02–0.11 |
| Random | 0.02 | 0.01 | 1.00 | 0.05 | 0.02 | 0.02 | 0.97 | 0.02 |
| SAE clamp-1 | 0.04 | 0.06 | 0.94 | 0.02 | 0.15 | 0.27 | 0.86 | 0.08 |
| SAE clamp-10 | 0.02 | 0.01 | 0.95 | 0.03 | 0.03 | 0.04 | 0.91 | 0.02 |
| SAE clamp-50 | 0.00 | 0.00 | 1.00 | 0.00 | 0.00 | 0.00 | 0.99 | 0.00 |

- Since V ≈ 0 makes the composite (and therefore α selection) nearly uninformative, the best E at *any* strength
  was also tabulated (`geneformer_extra_pbmc_bestE.csv`, mean of val and test): diff-of-means 0.03 / 0.11 (L5 / L8),
  SAE top-10 0.01 / 0.08, clamp-1 0.06 / 0.32 (at α ≈ 22, S 0.88), clamp-10 0.00 / 0.05, clamp-50 −0.02 / −0.02
  (negative at every α; e.g. L8 clamp-50 energy-distance reduction −0.18 at α = 1 and −2.5 at α = 12).
- Per-cell-type E (unclipped, at the two-fold selected α; `scripts/dg_celltype_breakdown.py --min_n 20`, which
  generalises `14_subtype_breakdown.py` to tier 3; 7 of 8 types, megakaryocytes have 1–5 cells per split;
  mean n per fold: B 102 / 134 source / target, CD14 mono 262 / 322, CD4 T 302 / 373, CD8 T 174 / 178, DC 23 / 34,
  FCGR3A mono 45 / 56, NK 92 / 101):

| L8 | B | CD14 mono | CD4 T | CD8 T | DC | FCGR3A mono | NK |
|---|---|---|---|---|---|---|---|
| Diff-of-means | 0.12 | 0.06 | 0.14 | 0.13 | 0.06 | 0.04 | 0.11 |
| SAE top-10 | 0.01 | 0.01 | 0.02 | 0.01 | 0.01 | 0.00 | 0.02 |
| SAE clamp-1 | 0.25 | 0.25 | 0.24 | 0.24 | 0.24 | −0.02 | 0.28 |
| SAE clamp-10 | 0.03 | 0.02 | 0.07 | 0.07 | 0.02 | −0.35 | 0.05 |
| SAE clamp-50 | −0.01 | −0.03 | −0.01 | 0.01 | −0.03 | −0.08 | 0.00 |
| Random | 0.01 | 0.03 | −0.02 | −0.01 | 0.02 | 0.03 | 0.02 |

  At L5 every entry is ≤ 0.05 except clamp-1 in CD14 mono / DC / FCGR3A mono (0.13–0.15); clamp-10 is −0.20 in
  FCGR3A monocytes.

**Verdict.** The scGPT result (one global direction steers every cell type, per-type E 0.56–0.85, composite
0.35–0.51) does not hold on Geneformer, and the SAE-clamping advantage does not hold for the interferon
response: the only intervention above 0.1 is a single clamped SAE feature at layer 8 (E 0.27 pooled, 0.24–0.28
in six cell types, none in FCGR3A monocytes), and it has no expression-level validity (V 0.08 against a
ceiling of 0.46). Clamping 10 or 50 features moves cells away from the stimulated state. Not tested: why — a
candidate is that clamp targets are means over all cell types' stimulated tokens.

## B. Transfer of T-cell directions to independent datasets (layer 5)

Directions, SAE clamp targets and strengths fixed on Cano-Gamez (`--dict_run tcell_geneformer --ref_run
tcell_geneformer --clamp_acts_run tcell_geneformer`, `--alpha_from results/eval/tcell_geneformer/L5_token_tier{1,3}_selected.parquet`),
`--n_test 1500 --n_tgt 1500` (1,500 resting source and 1,500 target cells in every subset). Meta-only
extractions: Szabo 30,000 cells; Soskic 40,000 cells (instead of 80,000, for disk). E in the Cano-Gamez
embedding space. "Oracle" = best α on the target dataset (not zero-shot). V ceilings on the target sets:
Szabo blood 0.69, tissue 0.66; Soskic 16 h 0.73, 40 h 0.76, 5 d 0.69. Table: `geneformer_extra_transfer.csv`.

| Method | Szabo blood E zero / oracle | Szabo tissue | Soskic 16 h | 40 h | 5 d | V zero-shot: Szabo blood / Soskic 5 d |
|---|---|---|---|---|---|---|
| Diff-of-means | 0.00 / 0.00 | 0.00 / 0.03 | 0.00 / 0.02 | 0.00 / 0.08 | 0.05 / 0.13 | 0.00 / 0.05 |
| PCA top-10 | 0.00 / 0.01 | 0.00 / 0.03 | 0.00 / 0.03 | 0.04 / 0.12 | 0.12 / 0.22 | 0.05 / 0.11 |
| SAE top-10 | 0.00 / 0.00 | 0.00 / 0.02 | 0.02 / 0.03 | 0.10 / 0.11 | 0.16 / 0.17 | 0.01 / 0.09 |
| SAE top-1 | 0.00 / 0.01 | 0.00 / 0.01 | 0.03 / 0.04 | 0.10 / 0.11 | 0.15 / 0.17 | 0.05 / 0.16 |
| PCA top-1 | 0.00 / 0.00 | 0.00 / 0.00 | 0.00 / 0.03 | 0.11 / 0.11 | 0.19 / 0.19 | 0.04 / 0.12 |
| Random | 0.00 / 0.00 | 0.00 / 0.00 | 0.02 / 0.02 | 0.05 / 0.05 | 0.07 / 0.08 | 0.03 / 0.07 |
| SAE clamp-1 | 0.01 / 0.19 | 0.05 / 0.20 | 0.13 / 0.19 | 0.24 / 0.26 | 0.34 / 0.38 | 0.29 / 0.39 |
| SAE clamp-10 | 0.00 / 0.22 | 0.00 / 0.16 | 0.23 / 0.24 | 0.36 / 0.37 | 0.49 / 0.49 | 0.31 / 0.49 |
| SAE clamp-50 | 0.00 / 0.12 | 0.00 / 0.09 | 0.22 / 0.22 | 0.30 / 0.35 | 0.42 / 0.47 | 0.26 / 0.45 |

- **Soskic (same lab, 106 unseen donors): SAE clamps transfer zero-shot.** With Cano-calibrated clamp strength,
  clamp-10 reaches E 0.49 and V 0.49 at 5 d (in-distribution Cano-Gamez: E 0.49, V 0.42), zero-shot composite
  0.50 (clamp-50 0.52); E falls with shorter stimulation (0.36 at 40 h, 0.23 at 16 h), as on scGPT. The oracle
  dose adds ≤ 0.05, i.e. the clamp dose transfers too. S is 0.55 (clamp-10) to 0.83 (clamp-50).
- **Szabo (other lab, 16 h, blood and tissue): direction transfers, dose does not** — the scGPT pattern, for
  clamps only. Zero-shot E = 0 (overshoot; clamp-10 flips 90 % / 81 % of cells to "activated" by the probe
  classifier) with V 0.26–0.31; with the dose re-tuned (clamp-10 α 0.6–0.9 instead of 2) E = 0.22 blood /
  0.16 tissue. scGPT diff-of-means: 0.29 / 0.23 with oracle dose.
- **Additive directions do not transfer because they do not work in the first place:** ≤ 0.19 zero-shot and
  ≤ 0.22 oracle on Soskic, ≤ 0.035 oracle on Szabo, V ≤ 0.21.

**Verdict.** scGPT's conclusion holds on Geneformer with SAE clamping in the role diff-of-means plays on
scGPT; clamp-10 at 5 d (0.49) matches scGPT's diff-of-means (0.46). Caveats: one layer; S uses the Cano-Gamez
subtype classifier; Soskic is the same laboratory.

## C. 106-donor replication (Soskic 5 d as a primary dataset)

Run `soskic5d_geneformer`, layers 5 and 8; donors 63 train / 21 val / 22 test.

- Extraction: `--n_train 24000 --n_val 8000 --n_test 9000 --tok_per_cell 32` (32 instead of 64 tokens per
  cell for disk; the dataset yields 40,000 cells: train 11,853 resting / 11,715 activated, val 3,980 / 3,761,
  test 4,167 / 4,524). PCA-128 val FVU 0.44, SAE 0.21 (L5).
- Steering tiers 1 and 3: same α grid, `--n_val 1500 --n_test 1500 --n_tgt 1500` (scGPT used 1500 / 2500 / 2000).
- Donor bootstrap: `10_bootstrap.py --run soskic5d_geneformer --layers 5 8 --cluster donor --B 200 --max_n 1500`
  for tier 1 and `--tier 3` (V held fixed, as in that script; 21–22 source and 17–22 target donors per fold).
- V ceiling 0.67–0.68. Table `geneformer_extra_soskic.csv` (two-fold values + bootstrap columns).

| Method | L5 composite [95 %] | E | S | V | L8 composite [95 %] | E | S | V |
|---|---|---|---|---|---|---|---|---|
| Diff-of-means | 0.09 [0.08, 0.10] | 0.11 | 0.35 | 0.05 | 0.10 [0.10, 0.10] | 0.15 | 0.88 | 0.04 |
| PCA top-10 | 0.07 [0.07, 0.07] | 0.18 | 0.33 | 0.03 | 0.09 [0.09, 0.10] | 0.15 | 0.80 | 0.04 |
| ICA top-10 | 0.06 [0.06, 0.07] | 0.10 | 0.56 | 0.03 | 0.13 [0.12, 0.13] | 0.17 | 0.94 | 0.06 |
| SAE top-10 | 0.19 [0.18, 0.20] | 0.15 | 0.90 | 0.13 | 0.18 [0.17, 0.18] | 0.17 | 0.88 | 0.10 |
| PCA top-1 | 0.24 [0.24, 0.25] | 0.23 | 0.78 | 0.15 | 0.12 [0.11, 0.12] | 0.07 | 0.96 | 0.10 |
| ICA top-1 | 0.00 | 0.04 | 0.87 | 0.00 | 0.26 [0.26, 0.26] | 0.21 | 0.89 | 0.18 |
| SAE top-1 | 0.20 [0.20, 0.20] | 0.14 | 0.91 | 0.15 | 0.21 [0.20, 0.21] | 0.18 | 0.92 | 0.13 |
| Logistic probe | 0.00 | 0.00 | 0.81 | 0.01 | 0.09 [0.07, 0.10] | 0.08 | 0.75 | 0.06 |
| Random | 0.06 | 0.06 | 0.87 | 0.05 | 0.02 | 0.02 | 0.93 | 0.05 |
| SAE clamp-1 | 0.31 [0.30, 0.31] | 0.24 | 0.88 | 0.25 | 0.23 [0.23, 0.23] | 0.22 | 0.71 | 0.19 |
| **SAE clamp-10** | **0.46 [0.46, 0.47]** | 0.42 | 0.83 | 0.36 | 0.38 [0.37, 0.38] | 0.34 | 0.60 | 0.31 |
| SAE clamp-50 | 0.39 [0.37, 0.39] | 0.40 | 0.50 | 0.33 | 0.41 [0.40, 0.42] | 0.36 | 0.58 | 0.38 |
| SAE top-1 that fires in activated cells (additive) | 0.16 | 0.12 | 0.87 | 0.13 | 0.18 | 0.15 | 0.94 | 0.12 |

Cano-Gamez values for comparison (L5 / L8): diff-of-means 0.13 / 0.09, SAE top-1 0.20 / 0.23, clamp-10
0.52 / 0.50, clamp-50 0.49 / 0.46, clamp-1 0.43 / 0.25.

**Verdict.** The Geneformer result replicates with many donors: additive steering is weak (E ≤ 0.23, every
additive composite ≤ 0.26), SAE clamping roughly doubles to quadruples it (clamp-10 / 50: 0.38–0.46, E 0.34–0.42,
V 0.31–0.38), and single additive SAE features are not worse than diff-of-means (0.20 vs 0.09) — the reverse of
scGPT, where diff-of-means leads at 0.57–0.66 and clamps reach 0.08–0.34. Donor resampling moves composites by
about ±0.01. Differences from Cano-Gamez: clamp composites are 0.06–0.12 lower, mostly through S (0.50–0.60 for
clamp-50 and for clamp-10 at L8), and the selected clamp strengths are larger (clamp-10 α ≈ 4–6 vs 2). Caveats:
the bootstrap interval covers donor sampling only (V fixed; dictionary-fit variation not included); the tier-3
bootstrap has no paired difference to diff-of-means (separate tier), but the intervals do not come near each other.

## D. Atlas-trained dictionaries (scBaseCount 244k, layer 5)

- Extraction with `scripts/dg_atlas_extract.py` (new; model-generic copy of `09_atlas_extract.py` that also
  drops Geneformer's `<eos>` from sampled tokens and stores only token arrays): all 243,573 cells in one GPU
  job (28 min, no sharding needed), **6 tokens per cell → 1,461,438 tokens** (1,389,156 train / 72,282 val), fp16,
  3.2 GB. This is below the 2.5–3 M tokens of the brief, for disk. Median gene tokens per atlas cell: 2,046
  (the 2,048 cap).
- Fit: `09_atlas_fit.py --run atlas_geneformer --ood_run tcell_geneformer --layer 5 --ica_max_iter 300 --sae_wide 0`
  (PCA-128, ICA-128, SAE-2048 × 5 seeds; no wide SAE). Selection on Cano-Gamez train donors
  (`09_atlas_link.py … --combined tcell_geneformer_atlas`, `03 --dict_run tcell_geneformer_atlas`); steering tier 1
  (1,500 val / 1,206 test resting cells, 2,000 activated per donor) and tier 3 (`--clamp_acts_run tcell_geneformer --n_val 700 --n_test 700`), tag `_atlas`.

FVU (atlas val tokens / T-cell tokens): atlas-trained PCA 0.48 / 0.49, ICA 0.47 / 0.48, SAE 0.27 / 0.29;
in-distribution PCA 0.51 / 0.45, ICA 0.51 / 0.45, SAE 0.39 / 0.21. Best train AUROC of atlas features for
activation: PCA 0.994, ICA 0.997, SAE 0.995–0.998 (in-distribution 0.996–1.000).

Composite (E) — in-distribution vs atlas (`geneformer_extra_atlas.csv`):

| Method | In-distribution | Atlas-244k |
|---|---|---|
| PCA top-1 | 0.17 (0.21) | 0.17 (0.13) |
| ICA top-1 | 0.19 (0.14) | 0.18 (0.16) |
| SAE top-1 | 0.20 (0.16) | 0.21 (0.19) |
| PCA top-10 | 0.18 (0.17) | 0.17 (0.22) |
| ICA top-10 | 0.08 (0.18) | 0.12 (0.25) |
| SAE top-10 | 0.17 (0.18) | 0.07 (0.16; S 0.08) |
| SAE clamp-1 | 0.43 (0.36) | 0.14 (0.07) |
| SAE clamp-10 | 0.52 (0.49) | 0.32 (0.24) |
| SAE clamp-50 | 0.49 (0.41) | 0.35 (0.30) |
| Diff-of-means (shared) | 0.13 (0.19) | |
| Random (shared) | 0.06 (0.05) | |

**Verdict.** As on scGPT, atlas-trained dictionaries steer worse than or equal to in-distribution ones where
steering works at all: clamping atlas SAE features loses 0.14–0.30 composite (V 0.26 vs 0.40–0.42). Additive
directions are equally weak from both sources. Unlike scGPT, the atlas SAE clamps (0.32–0.35) are still above
diff-of-means (0.13), because diff-of-means itself fails on Geneformer. Association without control again: atlas
features reach AUROC ≥ 0.994. Caveats: one layer; half the token budget of the scGPT atlas run; PCA / ICA single fits;
tier 3 on 700 cells per donor; no wide SAE.

## E. Controls (layer 5)

**(i) Cell-level dictionaries** (`run_pipeline.sh tcell_geneformer tcell "5" cell "1"`, tier 1, Geneformer flags and α grid;
dictionaries fit on per-cell mean activations of the 20,239 train cells; 1,500 / 1,206 source cells). Composite (E / S / V):

| Method | Cell-level | Token-level (reference) |
|---|---|---|
| Diff-of-means | 0.14 (0.19 / 0.75 / 0.07) | 0.13 (0.19 / 0.73 / 0.06) |
| PCA top-1 | 0.12 (0.14 / 0.83 / 0.06) | 0.17 (0.21 / 0.71 / 0.09) |
| ICA top-1 | 0.14 (0.19 / 0.71 / 0.07) | 0.19 (0.14 / 0.55 / 0.20) |
| SAE top-1 | 0.07 (0.09 / 0.66 / 0.04) | 0.20 (0.16 / 0.75 / 0.16) |
| PCA / ICA / SAE top-10 | 0.14 / 0.13 / 0.11 | 0.18 / 0.08 / 0.17 |
| Random | 0.03 | 0.06 |

Single cell-level PCA / ICA features match diff-of-means (0.12 / 0.14 vs 0.14), so in that narrow sense the
scGPT observation holds, but at a level where nothing steers (scGPT: 0.65–0.68 vs 0.61): the cell-level
activation axis is no better a handle on Geneformer than the token-level one. Best train AUROC of cell-level
features: PCA 0.97, ICA 0.94, SAE 0.95–0.98. Tier 3 was not run at cell level (clamps act on tokens).

**(ii) Random-initialised Geneformer** (`01 --random_init --run tcell_geneformer_rand --layers 5 --n_train 8000
--n_val 2000 --n_test 500 --tok_per_cell 48`, then `02`, `03`; 480,000 tokens — fewer cells and tokens per
cell than the pretrained run (20,239 train / 6,000 val cells × 64), for disk). `--random_init` was verified to
re-initialise the network: all 298 tensors (316,354,867 parameters) of the saved state differ from the pretrained
checkpoint (PyTorch default `reset_parameters`, not BERT's initialiser; LayerNorm reset to weight 1 / bias 0).
The 1.3 GB `random_init_state.pt` copy was deleted after this check (reproducible: `torch.manual_seed(0)`).

| Layer 5, token level | Pretrained | Random init |
|---|---|---|
| Best feature AUROC for activation (PCA / ICA / SAE, train) | 1.00 / 1.00 / 1.00 | 0.63 / 0.64 / 0.61–0.63 |
| Features with AUROC > 0.9 (SAE seed 0 of 2048; PCA of 128) | 19; 20 | 0; 0 |
| Features passing the enrichment test (PCA / ICA / SAE) | 100 % / 99 % / 86–88 % | 63 % / 63 % / 57–59 % |
| Random directions passing the enrichment test | 100 % | 75 % |
| Val FVU (PCA-128 / SAE) | 0.45 / 0.21 | 0.64 / 0.04 |

Same conclusion as scGPT: activation-tracking features depend on pretraining, but about 60 % of features of an
untrained network still pass the gene-set-enrichment test, so that test is too permissive. (The SAE reconstructs
the untrained network's activations better, FVU 0.04, i.e. they are simpler, not more meaningful.) Caveat:
the pretrained and random-init runs differ in cell and token counts.

## Settings that differ from the brief (all for the 18 GB disk budget; total new output 17.4 GB)

- PBMC 40 (not 48) tokens per cell; Soskic-5d 32 (not 64); atlas 6 tokens per cell = 1.46 M tokens (not 2.5–3 M);
  Soskic transfer meta from 40,000 (not 80,000) cells; random-init run on 10,500 cells × 48 tokens.
- Soskic-5d steering on 1,500 source cells per fold (both tiers). Atlas / T-cell tier 3 on 700 cells per donor.
- Layer 5 only for B, D, E.

## Script changes

- New: `scripts/dg_atlas_extract.py`, `scripts/dg_celltype_breakdown.py`, `scripts/dg_readout_ceiling.py`,
  `scripts/dg_tables.py` (builds every `geneformer_extra_*.csv`).
- Edited: `scripts/10_bootstrap.py` — 3-line guarded change so that a tier without a diff-of-means row (tier 3)
  reports NaN for the "difference to diff-of-means" columns instead of raising `KeyError`; output for tiers with
  diff-of-means is unchanged. Shared scripts 01–05 / 08 and `src/scsteer` were not edited.

## Files

- Tables: `results/report/geneformer_extra_{pbmc,transfer,soskic,atlas,controls}.csv`; also
  `geneformer_extra_pbmc_per_celltype{,_tier1,_tier3}.csv`, `geneformer_extra_pbmc_bestE.csv`,
  `{pbmc,soskic5d}_geneformer_tier{1,3}_by_layer.csv`, `soskic5d_geneformer_tier{1,3}_bootstrap_bydonor.csv`.
- Runs: `results/{acts,dicts,steer,eval}/{pbmc,soskic5d,tcell_indep,tcell_soskic}_geneformer`,
  `results/acts/atlas_geneformer`, `results/dicts/{atlas_geneformer,tcell_geneformer_atlas,tcell_geneformer_rand}`,
  `results/{dicts,steer,eval}/tcell_geneformer/L5_cell*`, `…/L5_token_atlas*`. Logs: `logs/dg_*`.
