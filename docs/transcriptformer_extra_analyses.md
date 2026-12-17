# TranscriptFormer: the analyses that existed for scGPT only (A–E)

Model: TranscriptFormer tf-sapiens (12 layers, d = 2048), `--model transcriptformer --max_len 2047 --bs 16`, native
expression readout (count head), composite = hmean(E, S, V). All runs 2026-12-11; 47 Slurm jobs, none failed.
Chains: `scripts/slurm/dt_chain.sh`; tables: `scripts/dt_tables.py`; job ids: `logs/dt_jobids.txt`; logs `logs/dt_*`.

Common settings
- Steering alphas `0.25 0.5 0.75 1 1.5 2 3 4 8` (as the tier-1 T-cell runs); slow nodes excluded
  (`--exclude=GPUCACE,GPUCA6E,GPU7130,GPU70A0`); ICA capped with `--ica_max_iter 300`.
- Two-fold tables: alpha chosen per direction on val and reported on test, and the reverse; mean over folds, then
  over the directions of a method (5 SAE seeds, 6 random directions). PCA / ICA / diff-of-means are single fits.
- Token counts were cut for disk (d = 2048, 4 kB per fp16 token): 24 tokens per cell on PBMC, 20 on Soskic,
  8 on the atlas (the brief's defaults were 48 / 64 / ~12). New output totals 17.7 GiB.

Sequence-length cap (2,046 genes), fraction of cells at the cap (`transcriptformer_extra_seqlen_cap.csv`):

| Dataset | Source cells | Target cells |
|---|---|---|
| Cano-Gamez (existing run) | 0.2 % (median 1,098 genes) | 94.8 % |
| PBMC (Kang) | 0 % (median 504) | 0 % (median 527) |
| Soskic resting vs 5 d | 0.1 % (median 813) | 63 % |
| Soskic 16 h / 40 h / 5 d targets | 0.1 % | 41 % / 72 % / 62 % |
| Szabo blood / tissue | 1.3 % / 0.3 % | 17 % / 6 % |
| scBaseCount atlas (110k cells) | 61 % (median 2,046) | – |

So the T-cell contrasts are confounded with sequence length on this model (on Cano-Gamez the number of gene tokens
alone gives AUROC 0.999); PBMC is not, and Szabo only weakly.

## A. Diverse cell types: PBMC interferon (Kang, 8 cell types)

`01 --dataset pbmc --n_train 12000 --n_val 4000 --n_test 4000 --tok_per_cell 24 --layers 3 7` (384,000 tokens;
4 / 2 / 2 donors), `02`, `03`, `04 --tier 1 --n_val 800 --n_test 1200 --n_tgt 1200`, `05`.
Steered cells: 800 val + 1,200 test controls; targets 1,200 + 1,200.

Composite (E / S / V), two-fold — `results/report/transcriptformer_extra_pbmc.csv`:

| Method | L3 | L7 |
|---|---|---|
| Diff-of-means | 0.60 (0.72 / 0.97 / 0.39) | 0.59 (0.85 / 0.99 / 0.35) |
| SAE top-10 (5 seeds) | 0.60 (0.82 / 0.97 / 0.37) | 0.52 (0.75 / 0.99 / 0.30) |
| PCA top-10 | 0.45 | 0.60 |
| ICA top-10 | 0.56 | 0.57 |
| SAE top-1 (5 seeds) | 0.43 | 0.38 |
| PCA top-1 | 0.09 | 0.58 |
| ICA top-1 | 0.00 | 0.37 |
| Probe | 0.39 | 0.31 |
| Random | 0.03 | 0.02 |

Per-cell-type E of the single global direction, layer 7 (`scripts/14_subtype_breakdown.py --run
pbmc_transcriptformer --col cell_type`; `transcriptformer_extra_pbmc_per_celltype.csv`):

| Method | B | CD14 mono | CD4 T | CD8 T | FCGR3A mono | NK |
|---|---|---|---|---|---|---|
| Diff-of-means | 0.87 | 0.58 | 0.92 | 0.89 | 0.62 | 0.82 |
| PCA top-10 | 0.84 | 0.55 | 0.90 | 0.87 | 0.57 | 0.79 |
| SAE top-10 | 0.80 | 0.51 | 0.78 | 0.75 | 0.57 | 0.74 |
| SAE top-1 | 0.59 | 0.36 | 0.52 | 0.49 | 0.41 | 0.50 |
| PCA top-1 | 0.78 | 0.67 | 0.65 | 0.68 | 0.66 | 0.71 |
| Random | 0.01 | 0.02 | 0.01 | 0.01 | 0.02 | 0.01 |

At layer 3, SAE top-10 is the best per-type handle (0.66–0.80 vs diff-of-means 0.51–0.70).
Against stimulated cells of the *other* types the same directions give E 0.07–0.31, so the move is type-faithful.

- The script handles any number of types but needs ≥ 30 source and ≥ 30 target cells per type and fold: 6 of 8
  types are covered (FCGR3A monocytes in one fold only: 68 / 59 cells); dendritic cells and megakaryocytes had too
  few steered cells. Cells per type and fold: 42–316 source, 59–424 target.
- **scGPT conclusion holds, more strongly.** One global interferon direction steers every tested type (0.58–0.92;
  scGPT 0.56–0.85 at its best layer), S = 0.97–0.99 (scGPT 0.89). SAE top-10 is competitive with diff-of-means
  (equal at L3, −0.07 at L7; scGPT within 0.07). V is low (0.30–0.39), as on scGPT (≈ 0.25).
- Unlike scGPT (best single SAE feature 0.40 vs 0.42), a single SAE feature is 0.17–0.21 below diff-of-means here;
  at layer 7 a single PCA component matches it (0.58).

## B. Transfer of Cano-Gamez directions (layer 7; directions and alphas fixed on Cano-Gamez)

Meta-only extractions: Szabo `--n_test 30000`, Soskic `--n_test 40000` (reduced from 80,000 for disk),
`--tok_per_cell 2 --layers 7`. Steering: `04 --dict_run tcell_transcriptformer --ref_run tcell_transcriptformer
--tier 1 --subset … --n_test 1500 --n_tgt 1500`; evaluation with `--alpha_from
results/eval/tcell_transcriptformer/L7_token_native_tier1_selected.parquet --ref_run tcell_transcriptformer`.
n = 1,500 source and 1,500 target cells in every subset. Oracle = alpha with the highest E on the target
dataset (not zero-shot). `results/report/transcriptformer_extra_transfer.csv`.

| Method | Szabo blood E zero / oracle | Szabo tissue | Soskic 16 h | Soskic 40 h | Soskic 5 d | V zero-shot blood / 5 d |
|---|---|---|---|---|---|---|
| Diff-of-means | 0.00 / 0.42 | 0.00 / 0.35 | 0.46 / 0.54 | 0.68 / 0.68 | 0.86 / 0.86 | 0.43 / 0.55 |
| PCA top-10 | 0.00 / 0.41 | 0.00 / 0.34 | 0.53 / 0.53 | 0.58 / 0.65 | 0.74 / 0.85 | 0.40 / 0.55 |
| ICA top-10 | 0.00 / 0.40 | 0.00 / 0.34 | 0.51 / 0.51 | 0.58 / 0.66 | 0.73 / 0.84 | 0.39 / 0.56 |
| SAE top-10 | 0.00 / 0.42 | 0.00 / 0.35 | 0.40 / 0.42 | 0.54 / 0.54 | 0.69 / 0.69 | 0.41 / 0.57 |
| ICA top-1 | 0.00 / 0.36 | 0.00 / 0.32 | 0.43 / 0.43 | 0.54 / 0.54 | 0.71 / 0.71 | 0.42 / 0.58 |
| PCA top-1 | 0.00 / 0.31 | 0.00 / 0.27 | 0.28 / 0.37 | 0.53 / 0.53 | 0.56 / 0.56 | 0.42 / 0.60 |
| SAE top-1 | 0.00 / 0.31 | 0.00 / 0.26 | 0.18 / 0.33 | 0.42 / 0.43 | 0.52 / 0.54 | 0.38 / 0.51 |
| Probe | 0.00 / 0.29 | 0.00 / 0.34 | 0.30 / 0.31 | 0.33 / 0.33 | 0.39 / 0.39 | 0.32 / 0.50 |
| Random | 0.00 / 0.00 | 0.00 / 0.00 | 0.01 / 0.02 | 0.04 / 0.04 | 0.05 / 0.05 | 0.10 / 0.11 |

- **Szabo: same conclusion as scGPT — the direction transfers, the dose does not.** Zero-shot E = 0 for every
  method (unclipped energy-distance reduction −0.3 to −2.6: overshoot), while steered cells are classified as
  activated (81–100 % of cells per method; random 2–10 %) and V = 0.38–0.43 (scGPT 0.31–0.40). With the dose re-tuned (alpha 0.25,
  the smallest on the grid, so the oracle may be bounded by the grid) E = 0.42 blood / 0.35 tissue for
  diff-of-means (scGPT 0.29 / 0.23).
- **Soskic: same conclusion, with higher values.** Zero-shot E rises with stimulation time (diff-of-means
  0.46 → 0.68 → 0.86; scGPT 0.00 → 0.38 → 0.46); ordering diff-of-means ≥ PCA/ICA top-10 > SAE top-10 > single
  SAE feature > random at 5 d; V at 5 d 0.55 (scGPT 0.56).
- Differences from scGPT: SAE top-10 equals diff-of-means on Szabo at the oracle dose (scGPT 0.15 vs 0.29); single
  features transfer far better (SAE top-1 0.52 at 5 d vs 0.14); the 16-h Soskic target is reached zero-shot.
- Caveat: target cells of the 40-h / 5-d Soskic subsets are mostly at the sequence cap, like the Cano-Gamez
  activated cells, whereas Szabo targets are not (17 % / 6 %) — the pattern "works on Soskic, overshoots on Szabo"
  coincides with that, so sequence length cannot be separated from stimulation time here.

## C. 106-donor replication (Soskic resting vs 5 d as primary dataset)

`01 --dataset soskic5d --n_train 24000 --n_val 8000 --n_test 9000 --tok_per_cell 20 --layers 3 7`: the dataset has
40,000 cells, so 23,568 train (63 donors) / 7,741 val (21) / 8,691 test (22); 626,180 tokens. `02`, `03`,
`04 --tier 1` and `--tier 3` with `--n_val 800 --n_test 800 --n_tgt 1500`, `05`,
`10_bootstrap.py --layers 3 7 --cluster donor --B 200 --max_n 1500`.
`results/report/transcriptformer_extra_soskic.csv`, `soskic5d_transcriptformer_tier1_bootstrap_bydonor.csv`.

Composite [95 % donor-bootstrap interval]; Cano-Gamez value of the same model in parentheses:

| Method | L3 | L7 |
|---|---|---|
| Diff-of-means | 0.60 [0.58, 0.61] (0.57) | 0.73 [0.72, 0.74] (0.67) |
| PCA top-10 | 0.62 [0.60, 0.63] (0.60) | 0.73 [0.72, 0.73] (0.67) |
| PCA top-1 | 0.38 [0.37, 0.40] (0.51) | 0.73 [0.72, 0.73] (0.71) |
| ICA top-10 | 0.49 [0.48, 0.50] (0.62) | 0.68 [0.67, 0.68] (0.65) |
| ICA top-1 | 0.38 [0.37, 0.39] (0.56) | 0.55 [0.54, 0.56] (0.67) |
| SAE top-10 (5 seeds) | 0.55 [0.54, 0.56] (0.64) | 0.43 [0.42, 0.44] (0.66) |
| SAE top-1 (5 seeds) | 0.45 [0.43, 0.46] (0.49) | 0.26 [0.25, 0.27] (0.54) |
| Probe | 0.27 [0.25, 0.29] (0.29) | 0.43 [0.42, 0.44] (0.54) |
| Random | 0.08 (0.04) | 0.17 (0.06) |

Diff-of-means at L7: E 0.87, S 0.88, V 0.55. Tier 3 (SAE clamping): clamp-50 0.52 / 0.56, clamp-10 0.48 / 0.45,
clamp-1 0.38 / 0.17, top-1-positive 0.53 / 0.27 (L3 / L7).

- **Partly replicates.** Diff-of-means and the linear top-10 / top-1 PCA directions replicate within 0.06 and the
  donor bootstrap moves composites by about ±0.01 (as on scGPT). The Cano-Gamez finding that TranscriptFormer's
  SAE directions nearly match diff-of-means does **not** replicate at layer 7: SAE top-10 0.43 vs 0.73 and SAE
  top-1 0.26 (Cano-Gamez 0.66 and 0.54); at layer 3 the gap is small (0.55 vs 0.60). Clamping 50 SAE features
  (0.56) beats additive SAE top-10 at layer 7 but stays below diff-of-means — on scGPT clamping was below additive.
- With many donors this model therefore shows the scGPT pattern (supervised direction and PCA lead, SAE top-10
  0.34–0.46 on scGPT, single SAE features weakest).
- Caveats: fewer tokens than the Cano-Gamez fit (626k vs 1.68M); ICA at layer 7 stopped at the 300-iteration cap;
  random directions reach 0.17 at layer 7; 63 % of target cells are at the sequence cap vs 95 % on Cano-Gamez.

## D. Atlas-trained dictionaries (scBaseCount, layer 7)

`09_atlas_extract.py --model transcriptformer --run atlas_transcriptformer --layers 7 --n_cells 110000
--tok_per_cell 8`: **110,000 of the 243,573 atlas cells** (random; 59 tissues, 163 experiments), one GPU job
(47 cells/s, 40 min; no sharding needed), **880,000 tokens** (836,352 train / 43,648 held-out) — below the
2.5–3 M of the brief because of the disk budget. `09_atlas_fit.py --sae_wide 0 --ica_max_iter 300` (PCA-128,
ICA-128, SAE 2048 × 5), selection on Cano-Gamez train donors (`scripts/dt_atlas_select.py`), `04 --dict_run
tcell_transcriptformer_atlas --tag _atlas` (800 / 800 source, 1,500 / 1,500 target), `05`.
`results/report/transcriptformer_extra_atlas.csv`.

| Method | In-distribution | Atlas | scGPT L7 (in-dist / atlas-244k) |
|---|---|---|---|
| PCA top-10 | 0.67 | 0.40 | 0.64 / 0.42 |
| ICA top-10 | 0.65 | 0.54 | 0.64 / 0.41 |
| SAE top-10 (5 seeds) | 0.66 | 0.43 | 0.39 / 0.38 |
| PCA top-1 | 0.71 | 0.18 | 0.45 / 0.25 |
| ICA top-1 | 0.67 | 0.21 | 0.26 / 0.25 |
| SAE top-1 (5 seeds) | 0.54 | 0.19 | 0.11 / 0.14 |
| Diff-of-means (reference) | 0.67 | | 0.61 |
| Random (reference) | 0.06 | | |

| FVU | on held-out atlas tokens | on T-cell tokens |
|---|---|---|
| Atlas PCA / ICA / SAE | 0.19 / 0.19 / 0.16 | 0.29 / 0.29 / 0.36 |
| In-distribution PCA / ICA / SAE | 0.40 / 0.40 / 0.52 | 0.13 / 0.13 / 0.12 |

- **scGPT conclusion holds:** atlas dictionaries steer worse than in-distribution ones and all stay below
  diff-of-means, although their best features still track activation (train AUROC 0.995–1.00). The loss is
  larger than on scGPT (SAE top-10 −0.23, single features −0.33 to −0.53); atlas top-1 features point away from
  the activation axis (cosine with diff-of-means 0.12–0.31 vs 0.64–0.77).
- Atlas dictionaries reconstruct T-cell tokens much worse on this model (SAE FVU 0.36 vs 0.12 in-distribution;
  scGPT 0.17–0.19 vs 0.09–0.10).
- Caveats: 0.88 M tokens from 110k cells, about a third of the scGPT atlas-244k fit; one layer; no wide SAE, no
  tier 2 / 3; 61 % of atlas cells are at the sequence cap.

## E. Controls (layer 7)

(i) Cell-level dictionaries (`02 / 03 / 04 / 05 --level cell`, fit on per-cell mean activations of the 20,239
train cells; 800 / 800 source, 1,500 / 1,500 target). Composite, cell-level vs token-level:

| Method | Cell level | Token level |
|---|---|---|
| PCA top-1 | 0.70 | 0.71 |
| ICA top-1 | 0.71 | 0.67 |
| Diff-of-means | 0.68 | 0.67 |
| PCA top-10 / ICA top-10 | 0.67 / 0.63 | 0.67 / 0.65 |
| SAE top-10 | 0.61 | 0.66 |
| SAE top-1 | 0.45 | 0.54 |
| Random | 0.21 | 0.06 |

**Holds:** single cell-level PCA / ICA components match or slightly exceed diff-of-means (0.70 / 0.71 vs 0.68;
scGPT 0.68 / 0.68 vs 0.61) and are the activation axis (cosine 0.99). Unlike scGPT, token-level single components
already did this on TranscriptFormer, so the cell level adds little. Cell-level ICA stopped at 300 iterations.

(ii) Random-initialised network (`01 --random_init --run tcell_transcriptformer_rand --layers 7 --n_train 8000
--n_val 2000 --n_test 200 --tok_per_cell 24`, fit, select). Re-initialisation verified
(`scripts/dt_check_random_init.py`): 0 of 141 tensors (430 M parameters) equal the checkpoint, including the
ESM-2 gene-embedding table, which is an `nn.Embedding` and is therefore also randomised.

| | Pretrained | Random init | scGPT (pre / rand) |
|---|---|---|---|
| SAE val FVU | 0.12 | 0.40 | 0.09 / 0.23 |
| Best feature AUROC, PCA / ICA / SAE | 1.00 / 0.99 / 1.00 | 0.76 / 0.91 / 0.72 (SAE seeds 0.63–0.82) | 1.00 ×3 / 0.60, 0.60, 0.61 |
| SAE seed-0 features with AUROC > 0.9 | 74 | 0 | 70 / 0 |
| Features passing enrichment, PCA / ICA / SAE | 94 % / 93 % / 87 % | 91 % / 81 % / 45 % | 99, 98, 94 % / 72, 72, 68 % |

**Holds, with one exception:** activation-tracking SAE features need pretraining, and many features of the
untrained network still pass the enrichment test (PCA 91 %). The exception is one ICA component of the untrained
network with AUROC 0.91 (val 0.90). The untrained network's cell embedding separates the states with AUROC
1.000, and gene-token count alone gives 0.999.
Caveats: the random-init run uses fewer cells and tokens than the pretrained reference (8,000 train cells × 24
tokens = 240,000 tokens vs 20,239 × 64 = 1.68 M), which by itself lowers per-cell AUROC and SAE quality; in the
pretrained model 5 of 16 random directions also exceed AUROC 0.9.

## Skipped / reduced
- Token counts and cell counts reduced as stated above (disk); Soskic transfer extraction 40,000 instead of 80,000 cells.
- Atlas: 110k of 244k cells, no wide SAE, tier 1 only. Random-init control: reduced extraction.
- Own intermediate files removed to stay within budget: `cls_L*.npy` of the new runs, the atlas `cell_L7.npy` /
  `final_emb.npy`, and `random_init_state.pt` (1.7 GB, after the check). No pre-existing file was touched.

## Script changes
No shared script was edited. New: `scripts/slurm/dt_chain.sh`, `scripts/dt_atlas_select.py`,
`scripts/dt_tables.py`, `scripts/dt_check_random_init.py`. `09_atlas_extract.py` already had `--model`.
