# UCE: depth analyses A–E (previously scGPT-only)

Model: UCE 33-layer (d = 1280), `--model uce --bs 64`. Layers 16 and 22 where two layers were asked for, layer 22
(UCE's best additive layer on Cano-Gamez) otherwise. Composite = hmean(E, S, V) with V from UCE's native binary
expression decoder. Steering strengths α ∈ {0.25, 0.5, 1, 2, 3, 4, 6, 8, 16} everywhere (as the existing UCE tier 1).
All tables are two-fold (α chosen on one held-out split, metrics on the other, both directions averaged) unless
stated; SAE rows are means over 5 seeds, "random" over 6 directions; PCA / ICA / diff-of-means / probe are single
directions, so differences of a few hundredths between them are not established.

Caveats that apply to every number here:
- UCE's tokenisation resamples 1,024 genes per cell (seeded per cell), so the same cell gives a slightly different
  embedding under a different seed; this adds noise to every metric. The cell embedding is unit-norm (steering can
  only rotate it).
- Disk budget (18 GB for all of this; 17 GB used) forced fewer tokens than the brief's defaults because d = 1280:
  PBMC 40 tokens/cell (brief: 48), Soskic-5d 28 (brief: 64), atlas 5 (1.22 M tokens; brief: 2.5–3 M), random-init
  control 16. SAE reconstructions are correspondingly worse than on the original T-cell run (val FVU 0.39–0.41 PBMC,
  0.33–0.34 Soskic-5d, vs 0.27 on `tcell_uce`).
- FastICA hit the 1,000-iteration cap (did not converge) at layer 22 for both `pbmc_uce` and `soskic5d_uce`;
  it converged at layer 16 and in all other fits.

Tables: `results/report/uce_extra_{pbmc,pbmc_per_celltype,transfer,soskic,atlas,controls}.csv`
(built by `scripts/uce_extra_tables.py`; console output in `logs/du_tables.log`), plus
`soskic5d_uce_tier1_bootstrap_bydonor.csv` and `pbmc_uce_subtype_breakdown.csv`. Job logs: `logs/du_*`.

## A. Diverse cell types: interferon-β in PBMCs (Kang; run `pbmc_uce`)

Run: `01_extract.py --dataset pbmc --model uce --bs 64 --n_train 12000 --n_val 4000 --n_test 4000 --tok_per_cell 40
--layers 16 22` (12,000 / 4,000 / 4,000 cells; 480,000 train tokens per layer), `02`, `03`, then
`04 --tier 1 --n_val 800 --n_test 1200 --n_tgt 1200` (800 val + 1,200 test control cells; 1,200 stimulated targets per
split) and `05`.

| Method | Composite L16 | L22 | E L16 | L22 | V L16 | L22 |
|---|---|---|---|---|---|---|
| Diff-of-means | 0.60 | 0.64 | 0.82 | 0.84 | 0.37 | 0.40 |
| PCA top-10 | 0.60 | 0.63 | 0.81 | 0.82 | 0.36 | 0.40 |
| ICA top-10 | 0.58 | 0.62 | 0.79 | 0.81 | 0.35 | 0.39 |
| SAE top-10 | 0.53 | 0.53 | 0.71 | 0.62 | 0.31 | 0.34 |
| ICA top-1 | 0.47 | 0.48 | 0.57 | 0.50 | 0.28 | 0.31 |
| PCA top-1 | 0.42 | 0.11 | 0.48 | 0.18 | 0.25 | 0.06 |
| SAE top-1 | 0.36 | 0.32 | 0.35 | 0.26 | 0.23 | 0.24 |
| Probe | 0.37 | 0.39 | 0.36 | 0.40 | 0.23 | 0.24 |
| Random | 0.02 | 0.06 | 0.01 | 0.05 | 0.05 | 0.04 |

S is 0.96–1.00 for every method (cell type is almost never changed). Composite is capped by V (≤ 0.40), as on scGPT.

Per-cell-type E of the single global direction (unclipped; steered control cells of type c vs real stimulated cells
of type c; two-fold mean; layer 22):

| Method | B | CD14 mono | CD4 T | CD8 T | FCGR3A mono | NK |
|---|---|---|---|---|---|---|
| Diff-of-means | 0.76 | 0.82 | 0.58 | 0.38 | 0.82 | 0.51 |
| PCA top-10 | 0.73 | 0.83 | 0.52 | 0.32 | 0.80 | 0.46 |
| ICA top-10 | 0.74 | 0.80 | 0.54 | 0.33 | 0.80 | 0.47 |
| SAE top-10 | 0.50 | 0.61 | 0.36 | 0.21 | 0.69 | 0.38 |
| ICA top-1 | 0.41 | 0.48 | 0.32 | 0.13 | 0.56 | 0.28 |
| SAE top-1 | 0.18 | 0.27 | 0.13 | 0.01 | 0.29 | 0.08 |
| Random | 0.02 | 0.05 | −0.01 | −0.02 | 0.05 | −0.01 |

(Layer 16 is similar: diff-of-means 0.77 / 0.80 / 0.58 / 0.32 / 0.85 / 0.47; SAE top-10 0.64 / 0.63 / 0.53 / 0.37 /
0.74 / 0.49.) n per type and fold: 42–316 source cells; FCGR3A monocytes only in one fold (68 cells).
**Six of eight types could be scored**: dendritic cells (85 held-out control cells in total) and megakaryocytes (3)
fell below the 30-cell minimum per fold. `14_subtype_breakdown.py --col cell_type` handles the multi-type case and
gives the same same-type numbers (clipped at 0).

**Does the scGPT conclusion hold? Mostly.** One global direction steers every scored cell type (diff-of-means E
0.38–0.82), but less uniformly than on scGPT (0.56–0.85): myeloid and B cells move most, CD8 T cells least. SAE
top-10 is 0.07–0.11 below diff-of-means in composite (scGPT: within 0.07 at layers 1–9) and a single SAE feature
(0.32–0.36) does not come close to diff-of-means, unlike scGPT layer 7 (0.40 vs 0.42). On UCE the PCA / ICA top-10
combinations, not SAEs, match diff-of-means.

## B. Transfer of Cano-Gamez directions (layer 22; directions and α fixed on Cano-Gamez)

Runs: `01 --dataset tcell_indep --n_test 30000 --tok_per_cell 2 --layers 22` (30,000 Szabo cells) and
`01 --dataset tcell_soskic --n_test 40000 …` (40,000 Soskic cells; brief suggested 80,000, halved for disk);
`04 --dict_run tcell_uce --ref_run tcell_uce --tier 1 --n_test 1500 --n_tgt 1500 --subset …` with tags `_blood`,
`_tissue`, `_16h`, `_40h`, `_5d`; `05 --ref_run tcell_uce --alpha_from results/eval/tcell_uce/L22_token_tier1_selected.parquet`.
1,500 resting source cells and 1,500 target cells per subset. Oracle = best α on the target dataset (not zero-shot).

| Method | Szabo E zero-shot blood / tissue | Szabo E oracle | Szabo V zero-shot | Soskic E zero-shot 16 h / 40 h / 5 d | Soskic E oracle | Soskic V zero-shot 5 d |
|---|---|---|---|---|---|---|
| Diff-of-means | 0.00 / 0.00 | 0.29 / 0.41 | 0.46 / 0.46 | 0.00 / 0.27 / 0.48 | 0.22 / 0.31 / 0.49 | 0.59 |
| ICA top-10 | 0.00 / 0.00 | 0.31 / 0.43 | 0.46 / 0.47 | 0.00 / 0.29 / 0.49 | 0.25 / 0.32 / 0.49 | 0.57 |
| PCA top-10 | 0.00 / 0.00 | 0.28 / 0.39 | 0.45 / 0.46 | 0.00 / 0.24 / 0.43 | 0.21 / 0.30 / 0.47 | 0.57 |
| SAE top-10 | 0.00 / 0.00 | 0.26 / 0.37 | 0.30 / 0.35 | 0.00 / 0.17 / 0.42 | 0.17 / 0.24 / 0.43 | 0.42 |
| ICA top-1 | 0.00 / 0.00 | 0.25 / 0.27 | 0.46 / 0.43 | 0.07 / 0.32 / 0.48 | 0.15 / 0.32 / 0.48 | 0.48 |
| PCA top-1 | 0.27 / 0.29 | 0.27 / 0.29 | 0.41 / 0.41 | 0.10 / 0.19 / 0.31 | 0.10 / 0.19 / 0.31 | 0.46 |
| SAE top-1 | 0.05 / 0.10 | 0.19 / 0.31 | 0.21 / 0.27 | 0.06 / 0.15 / 0.31 | 0.13 / 0.18 / 0.31 | 0.31 |
| Probe | 0.00 / 0.00 | 0.07 / 0.13 | 0.16 / 0.18 | 0.05 / 0.10 / 0.26 | 0.05 / 0.10 / 0.26 | 0.40 |
| Random | 0.00 / 0.00 | −0.02 / −0.02 | 0.05 / 0.04 | 0.00 / 0.00 / 0.03 | 0.00 / 0.00 / 0.01 | 0.09 |

The Cano-calibrated α is 2 for diff-of-means and the combinations; the oracle α is 1 on every target (PCA top-1
scores zero-shot on Szabo only because its Cano α already is 1).

**Does the scGPT conclusion hold? Yes.** The direction transfers, the dose does not: on the 16-h datasets (Szabo,
Soskic 16 h) zero-shot E is 0 for the strong methods while V stays 0.44–0.47, and halving α recovers E 0.22–0.43;
at the matching 5-day time scale zero-shot E is 0.42–0.49 with V 0.57–0.59 (scGPT: 0.46–0.51, V 0.54–0.56), and E
falls with shorter stimulation. Method ordering is preserved, except that on UCE SAE top-10 transfers almost as well
as the linear combinations (5 d: 0.42 vs 0.43–0.49; scGPT 0.33 vs 0.47–0.51).

## C. 106-donor replication (Soskic 5 d as primary dataset; run `soskic5d_uce`)

Run: `01 --dataset soskic5d --n_train 24000 --n_val 8000 --n_test 9000 --tok_per_cell 28 --layers 16 22`
(23,568 train / 7,741 val / 8,691 test cells from 63 / 21 / 22 donors; 660 k train tokens per layer), `02`, `03`,
`04 --tier 1` and `--tier 3` with `--n_val 1500 --n_test 1500 --n_tgt 1500`, `05 --indep szabo2019_blood_CD4_act_vs_rest.csv`,
`10_bootstrap.py --run soskic5d_uce --layers 16 22 --cluster donor --B 200 --max_n 1500`.

Composite with donor-level bootstrap 95 % interval:

| Method | L16 | L22 |
|---|---|---|
| Diff-of-means | 0.68 [0.67, 0.68] | 0.74 [0.73, 0.74] |
| PCA top-10 | 0.67 [0.66, 0.68] | 0.73 [0.72, 0.74] |
| PCA top-1 | 0.56 [0.55, 0.57] | 0.70 [0.69, 0.70] |
| ICA top-10 | 0.62 [0.60, 0.62] | 0.67 [0.65, 0.67] |
| SAE top-10 (5 seeds) | 0.48 [0.47, 0.49] | 0.47 [0.46, 0.48] |
| ICA top-1 | 0.25 [0.23, 0.26] | 0.39 [0.38, 0.40] |
| Probe | 0.25 [0.23, 0.26] | 0.22 [0.20, 0.24] |
| SAE top-1 (5 seeds) | 0.06 [0.06, 0.07] | 0.06 [0.05, 0.06] |
| Random | 0.00 | 0.00 |

Diff-of-means E / S / V: 0.63 / 0.94 / 0.57 (L16), 0.73 / 0.92 / 0.62 (L22). Every method is separated from
diff-of-means by the paired donor bootstrap (PCA top-10 by only −0.007 / −0.006). Tier 3 (SAE-native):
clamp-50 0.60 / 0.58, clamp-10 0.43 / 0.41, clamp-1 0.12 / 0.13, best activated-firing feature 0.13 / 0.15.

**Does the Cano-Gamez UCE result replicate? Partly.**
- Replicates: steering works (diff-of-means 0.68 / 0.74 vs 0.63 / 0.68 on Cano-Gamez), diff-of-means and the linear
  top-10 combinations lead, the probe is poor, random does nothing, and donor-to-donor variation is about ±0.01.
- Does **not** replicate: the UCE-specific finding that SAEs are competitive. With 63 train donors SAE top-10 is 0.20–0.26
  below diff-of-means (Cano-Gamez: 0.05–0.10 below) and single SAE features collapse to 0.06 (Cano-Gamez: 0.41–0.50).
  SAE clamp-50 (0.58–0.60) is the best SAE intervention but stays 0.08–0.16 below diff-of-means, whereas it was on par
  on Cano-Gamez (0.62 / 0.55 vs 0.63 / 0.68).
- As on scGPT (§5.14), a single PCA feature is nearly as good as diff-of-means on this dataset (0.56 / 0.70) and
  SAE top-1 is among the weakest handles; unlike scGPT, ICA top-10 stays strong (0.62 / 0.67 vs 0.35–0.37).
- Confound: these SAEs were fit on 660 k tokens (28 per cell) against 1.30 M on Cano-Gamez and reconstruct worse
  (val FVU 0.33–0.34 vs 0.27), so part of the SAE drop may be a token-budget effect rather than a dataset effect;
  this was not separated.

## D. Atlas-trained dictionaries (scBaseCount 244k, layer 22)

Run: `scripts/09_atlas_extract_generic.py --model uce --run atlas_uce --layers 22 --tok_per_cell 5 --bs 64 --skip_cell`
(all 243,573 cells, one GPU job, 29 min; 1,217,865 gene tokens, fp16, 3.0 GB; 1,157,630 train / 60,235 held-out),
`09_atlas_fit.py --run atlas_uce --ood_run tcell_uce --layer 22 --sae_wide 0 --ica_max_iter 300` (PCA-128, ICA-128,
SAE 2048 × 5 seeds; no wide SAE), `09_atlas_link.py --run tcell_uce --atlas_run atlas_uce --combined tcell_uce_atlas`,
`03 --run tcell_uce --dict_run tcell_uce_atlas` (selection on Cano-Gamez train donors),
`04 --tier 1 --dict_run tcell_uce_atlas --tag _atlas` (800 source cells per held-out donor, 1,500 targets), `05 --tag _atlas`.

| Method | Composite in-distribution | atlas | E in-dist / atlas | V in-dist / atlas | cos with diff-of-means in-dist / atlas |
|---|---|---|---|---|---|
| PCA top-10 | 0.67 | 0.50 | 0.74 / 0.47 | 0.54 / 0.42 | 0.99 / 0.72 |
| ICA top-10 | 0.67 | 0.51 | 0.74 / 0.42 | 0.53 / 0.45 | 0.99 / 0.68 |
| SAE top-10 | 0.58 | 0.32 | 0.63 / 0.21 | 0.42 / 0.31 | 0.87 / 0.53 |
| PCA top-1 | 0.45 | 0.25 | 0.33 / 0.14 | 0.39 / 0.24 | 0.61 / 0.34 |
| ICA top-1 | 0.61 | 0.15 | 0.57 / 0.07 | 0.46 / 0.23 | 0.81 / 0.20 |
| SAE top-1 | 0.41 | 0.07 | 0.43 / 0.04 | 0.32 / 0.08 | 0.58 / 0.23 |
| Diff-of-means (reference) | 0.68 | | | | |
| Random (reference) | 0.04 | | | | |

FVU (fraction of variance unexplained):

| Dictionary | atlas-trained: atlas tokens / T-cell tokens | T-cell-trained: atlas tokens / T-cell tokens |
|---|---|---|
| PCA-128 | 0.25 / 0.31 | 0.41 / 0.18 |
| ICA-128 | 0.25 / 0.31 | 0.41 / 0.18 |
| SAE-2048 (5 seeds) | 0.27 / 0.47 | 0.67 / 0.22 |

Best train AUROC of atlas features for activation: PCA 0.997, ICA 0.970, SAE 0.997 (in-distribution 0.989–1.000).
Mean pairwise cosine of the SAE top-1 direction across seeds: 0.33 atlas vs 0.40 in-distribution.

**Does the scGPT conclusion hold? Yes, and more strongly.** Atlas dictionaries read the activation label nearly as
well as in-distribution ones but steer worse in every row and stay below diff-of-means: top-10 combinations lose
0.16–0.27, single features 0.21–0.46 (scGPT: SAE top-10 roughly flat, PCA / ICA top-10 −0.2 to −0.3). The atlas SAE
generalises poorly to T-cell tokens (FVU 0.47 vs 0.22 in-distribution). Not run: wide SAEs, atlas-1M / full, tiers 2–3,
and only 1.2 M tokens (scGPT 244k arm: 2.8 M).

## E. Controls (layer 22)

**(i) Cell-level dictionaries** (`run_pipeline.sh tcell_uce tcell "22" cell "1"`; dictionaries fit on per-cell mean
activations of 20,239 train cells; 800 source cells per held-out donor):

| Method | Composite cell-level | token-level | E cell / token | S cell / token | cos with diff-of-means cell / token |
|---|---|---|---|---|---|
| Diff-of-means | 0.68 | 0.68 | 0.76 / 0.76 | 0.78 / 0.78 | 1 / 1 |
| PCA top-1 | 0.67 | 0.45 | 0.65 / 0.33 | 0.93 / 0.97 | 0.97 / 0.61 |
| ICA top-1 | 0.65 | 0.61 | 0.69 / 0.57 | 0.83 / 0.96 | 0.94 / 0.81 |
| PCA top-10 | 0.67 | 0.67 | 0.74 / 0.74 | 0.77 / 0.77 | 1.00 / 1.00 |
| ICA top-10 | 0.64 | 0.67 | 0.75 / 0.74 | 0.67 / 0.82 | 0.99 / 0.99 |
| SAE top-10 | 0.63 | 0.58 | 0.66 / 0.63 | 0.84 / 0.87 | 0.94 / 0.87 |
| SAE top-1 | 0.43 | 0.41 | 0.35 / 0.43 | 0.86 / 0.75 | 0.49 / 0.58 |

**Holds:** at cell level the leading PCA / ICA component is essentially the activation axis (cosine 0.97 / 0.94) and
a single such feature matches diff-of-means (0.67 / 0.65 vs 0.68), with higher specificity (0.93 vs 0.78 for PCA).
Unlike scGPT it does not exceed diff-of-means.

**(ii) Random-initialised UCE** (select only; no steering). `01_extract.py --random_init` is **incomplete for UCE**:
its loop calls `reset_parameters()`, which `nn.MultiheadAttention` does not have, so the attention input projections
of all 33 blocks would stay pretrained (scGPT is unaffected: all 163 tensors of its saved random state differ from the
checkpoint), and it would save a ~5.6 GB state dict. `scripts/uce_rand_extract.py` (copy of 01) therefore also calls
`MultiheadAttention._reset_parameters()` and stores a per-tensor fingerprint instead of the weights. Two variants,
because UCE's token table is the frozen ESM-2 protein embedding (an input, not trained by UCE):
"table kept" (432 / 433 tensors changed; 47.5 % of parameters, the rest is the table) and "everything" (433 / 433,
100 %). All arms below except the first use the same reduced settings (`--n_train 8000 --n_val 1500 --n_test 500
--tok_per_cell 16`, 128,000 train tokens, 2 SAE seeds), including a token-matched pretrained arm (`tcell_uce_pre16`).

| | Pretrained (existing, 1.30 M tokens) | Pretrained, token-matched | Random init, ESM-2 table kept | Random init, everything |
|---|---|---|---|---|
| SAE val FVU | 0.27 | 0.41 | 0.35 | 0.51 |
| Best feature AUROC (PCA / ICA / SAE) | 1.00 / 0.99 / 1.00 | 1.00 / 0.87 / 1.00 | 1.00 / 0.80 / 0.91 | 0.96 / 0.73 / 0.66 |
| SAE features with AUROC > 0.9 (of 2,048, mean over seeds) | 25.6 | 27.5 | 0.5 | 0 |
| Features passing enrichment (PCA / ICA / SAE) | 90 % / 95 % / 91 % | 70 % / 92 % / 91 % | 91 % / 89 % / 83 % | 88 % / 96 % / 69 % |
| Random directions passing enrichment | 100 % | 100 % | 100 % | 94 % |
| Final-embedding probe AUROC (val) | 1.000 | 1.000 | 0.993 | 0.973 |

**Holds, with one difference.** Activation-tracking SAE features depend on pretraining (26–28 features above 0.9
vs 0–0.5), and the enrichment test is uninformative: 69–96 % of features of an untrained network pass it, as do
94–100 % of random directions. Difference from scGPT: a single PCA component of the untrained network still
separates the states (AUROC 0.96–1.00; scGPT 0.60), because UCE's input sampling itself encodes the contrast (the
number of distinct genes per sentence separates resting from activated cells with AUROC 0.999, REPORT §5.10b), and
the untrained final embedding reaches probe AUROC 0.97–0.99.

## Script changes

No shared script was edited. New files: `scripts/09_atlas_extract_generic.py` (model-generic copy of
`09_atlas_extract.py`: drops Geneformer `<eos>` / UCE chromosome tokens from the gene-token mask, `--skip_cell`,
`--shard`), `scripts/uce_rand_extract.py` (see E), `scripts/uce_extra_tables.py`.
