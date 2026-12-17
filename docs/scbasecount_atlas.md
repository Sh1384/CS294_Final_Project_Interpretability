# Atlas arm: dictionaries learned on scBaseCount, evaluated by steering T-cell activation

**Question.** Do PCA / ICA / SAE dictionaries learned on a broad, unlabeled atlas (which is never shown the
resting-vs-activated contrast) yield features that steer CD4 T-cell activation in scGPT as well as dictionaries
learned on the Cano-Gamez activations themselves ("in-distribution", REPORT.md §5.1)?

**Answer.** No — in this experiment they are worse or, at best, equal. Atlas features *read* the activation label
as well as in-distribution features (train AUROC 0.997–1.000) but are less aligned with the diff-of-means
direction and steer less well: the top-10 combinations lose 0.17–0.29 composite for PCA/ICA at all three layers;
SAE top-10 is equal at layer 7 and 0.06–0.13 lower at layers 5 and 9; no atlas single feature beats its
in-distribution counterpart by more than SAE seed noise. An 8192-latent SAE did not help. n = 1 direction for
PCA/ICA/wide SAE, 5 seeds for the 2048 SAE, two donor folds.

**Follow-up (§5–§6).** Scaling the atlas to 1,054,736 cells / 12.0 M train tokens (and adding 8192 × 2 seeds and a
16384-latent, k = 64 SAE) did **not** close the gap: reconstruction of T-cell tokens improves (FVU down to 0.07–0.08
for the 16384 SAE), but steering composites stay at the 244k level and the 16384 SAE is the *worst* steering
dictionary. Tier-2/3 results for the 244k atlas dictionaries are in §6. Sections 1–4 below describe the original
243,573-cell arm and are unchanged except where marked.

## 1. Data actually obtained

- **Source: scBaseCount itself (no fallback).** Public bucket, anonymous HTTPS:
  `https://storage.googleapis.com/arc-institute-virtual-cell-atlas/scbasecount/2025-02-25/`
  (`gs://arc-institute-virtual-cell-atlas/scbasecount/2025-02-25/`). The name `gs://arc-scbasecount/` (still written
  in the `file_path` column of the release metadata) is **not** anonymously readable; `gsutil` asked for
  re-authentication and was not used. Verified layout:
  `h5ad/{Gene,GeneFull,GeneFull_Ex50pAS,GeneFull_ExonOverIntron,Velocyto}/<Organism>/<SRX>.h5ad`,
  `metadata/<feature_type>/<Organism>/sample_metadata.parquet` (per experiment: tissue, disease, perturbation,
  cell_line, lib_prep, tech_10x, cell_prep, obs_count, CZI collection) and `obs_metadata.parquet` (per cell: gene_count,
  umi_count, SRX, barcode — **no cell-type labels**). A second release `2026-01-12` exists (35,263 human experiments,
  free-text tissues) and was not used.
- Downloaded: `metadata/GeneFull_Ex50pAS/Homo_sapiens/sample_metadata.parquet` of both releases (kept in
  `data/raw/scbasecount/metadata/`) and 163 files `h5ad/GeneFull_Ex50pAS/Homo_sapiens/<SRX>.h5ad` of release
  2025-02-25 (6.7 GB; URLs in `data/raw/scbasecount/urls.txt`, accessions in `manifest.csv`; the h5ad files were
  deleted after the build).
- Selection (`scripts/data/scbasecount_select.py`): of 16,077 human experiments, 6,414 are 10x 3' GEX, single-cell,
  1,500–12,000 cells, with one named tissue and no perturbation text matching T-cell stimulation; up to 3 per tissue
  at random → **163 experiments from 59 tissues**.
- Build (`scripts/data/scbasecount_build.py`, Slurm job 4040578): QC ≥ 500 UMIs, ≥ 200 genes, < 20 % mito;
  ≤ 1,500 cells per experiment → **`data/processed/scbasecount_human.h5ad`: 243,573 cells × 34,416 genes**, raw
  integer counts, median 7,521 UMIs / 2,705 genes per cell; all 163 experiments retained.
- Cells by tissue: 4,500 each (3 experiments) for abdomen, adipose tissue, blood, bone marrow, brain, breast, central
  nervous system, colon, cortex, embryo, endocrine gland, esophagus, exocrine gland, eye, fallopian tube, heart, immune
  system, intestine, kidney, lamina propria, large intestine, lymph node, milk, mucosa, musculature, nose, omentum,
  ovary, pancreas, pleura, prostate gland, reproductive system, respiratory system, scalp, sensory system, skeletal
  system, small intestine, spinal cord, stomach, testis, tongue, urinary bladder, uterus, vasculature; digestive
  system 4,497; peripheral nervous system 4,497; skin of body 4,448; adrenal gland 4,420; liver 4,281; placenta 4,238;
  lung 4,192; pleural fluid 3,000 and paracolic gutter 3,000 (2 experiments each); axilla, chest wall, head, neck,
  tendon of semitendinosus, spleen 1,500 each (1 experiment). Full table: `data/raw/scbasecount/build_summary.json`,
  `per_experiment.csv`.
- Gene mapping: 36,601 Ensembl IDs; 100 % have a symbol (shipped `gene_symbols`; 99.4 % also in GENCODE v44).
  25,111 IDs (68.6 %) map to a scGPT-vocabulary symbol (24,288 by shipped symbol + 823 rescued by the GENCODE v44
  name) → 25,103 unique in-vocabulary symbols = 41 % of the 60,697-entry vocabulary, carrying 98.6 % of UMIs.
- obs: `srx`, `tissue`, `disease`, `perturbation`, `cell_line`, `tech_10x`, `cell_prep`, QC columns,
  `condition='atlas'`, `split='train'`. Loader: `scsteer.data.load_scbasecount()`; see `data/README.md` §6.

## 2. Methods

| Step | Script | Notes |
|---|---|---|
| Extract | `scripts/09_atlas_extract.py` | same tokenisation / token sampling as `01_extract.py`; all 243,573 cells, 12 random gene tokens per cell, layers 5/7/9 → 2,922,876 tokens; a random 5 % of cells (12,047) held out → `results/acts/atlas_scgpt/` |
| Fit | `scripts/09_atlas_fit.py` | PCA-128, ICA-128 (400k tokens), TopK SAE 2048 / k=32 × 5 seeds, wide SAE 8192 / k=32 seed 0 (`sae_w8192.pt`), 8 epochs, on 2,778,312 train tokens → `results/dicts/atlas_scgpt/L{5,7,9}_token/` (+ `fit_summary.json`) |
| Link | `scripts/09_atlas_link.py` | `results/dicts/tcell_scgpt_atlas/L*_token/`: symlinks to atlas `pca/ica/sae_*.pt` and to the in-distribution `diffmeans/probe/random/random_cov.pt` |
| Select | `scripts/03_select_annotate.py --dict_run tcell_scgpt_atlas` | unchanged scoring on Cano-Gamez TRAIN cells (AUROC of per-cell mean token encodings) |
| Steer / evaluate | `04_steer.py --dict_run tcell_scgpt_atlas --tag _atlas`, `05_evaluate.py --tag _atlas` | tier 1; same cells, alphas, gap norm g and references as the in-distribution run |
| Compare | `scripts/09_atlas_compare.py` | two-fold logic copied from `08_report.py` |

Chain: `scripts/slurm/atlas_run.sh` (+ `atlas_select.sbatch`); logs `logs/atlas_*`. The labels enter only at feature
*selection* (and in the shared diff-of-means / probe references), never at dictionary fitting.

## 3. Results

### 3.1 Reconstruction (FVU; lower is better)

| Layer | Dictionary (fit on atlas) | held-out atlas tokens (n = 144,564) | Cano-Gamez T-cell tokens (n = 500,000) |
|---|---|---|---|
| 5 | PCA-128 / ICA-128 | 0.158 | 0.171 |
| 5 | SAE 2048 (5 seeds) | 0.140 | 0.168 |
| 5 | SAE 8192 | 0.092 | 0.115 |
| 7 | PCA-128 / ICA-128 | 0.146 | 0.171 |
| 7 | SAE 2048 | 0.136 | 0.188 |
| 7 | SAE 8192 | 0.102 | 0.148 |
| 9 | PCA-128 / ICA-128 | 0.135 | 0.162 |
| 9 | SAE 2048 | 0.129 | 0.184 |
| 9 | SAE 8192 | 0.107 | 0.160 |

For context, the in-distribution dictionaries reconstruct T-cell tokens with FVU 0.121 / 0.096 / 0.075 (PCA) and
0.100 / 0.095 / 0.087 (SAE 2048) at layers 5 / 7 / 9 (measured here on the same 500k tokens, which include their
training tokens), and atlas tokens with 0.27–0.29 (PCA) and 0.33–0.40 (SAE). So atlas dictionaries transfer to T
cells with a moderate penalty (SAE 2048: +0.03 to +0.06 FVU relative to their own held-out data; about 2× the
in-distribution SAE's FVU at layer 9), whereas T-cell dictionaries generalise poorly to the atlas. No dead latents
(2048).

### 3.2 Steering (two-fold held-out donors; composite, with E / S / V)

Composite:

| Method | L5 in-dist | L5 atlas | L7 in-dist | L7 atlas | L9 in-dist | L9 atlas |
|---|---|---|---|---|---|---|
| PCA top-1 | 0.42 | 0.30 | 0.45 | 0.25 | 0.14 | 0.08 |
| ICA top-1 | 0.07 | 0.09 | 0.26 | 0.25 | 0.50 | 0.00 |
| SAE top-1 (2048, 5 seeds, mean ± SD) | 0.18 ± 0.11 | 0.11 ± 0.10 | 0.11 ± 0.12 | 0.14 ± 0.14 | 0.26 ± 0.17 | 0.10 ± 0.08 |
| SAE top-1 (8192, 1 seed) | – | 0.05 | – | 0.20 | – | 0.18 |
| PCA top-10 | 0.65 | 0.38 | 0.64 | 0.42 | 0.65 | 0.37 |
| ICA top-10 | 0.55 | 0.39 | 0.64 | 0.42 | 0.63 | 0.42 |
| SAE top-10 (2048, 5 seeds) | 0.41 ± 0.03 | 0.29 ± 0.07 | 0.39 ± 0.08 | 0.38 ± 0.09 | 0.43 ± 0.07 | 0.37 ± 0.08 |
| SAE top-10 (8192, 1 seed) | – | 0.37 | – | 0.37 | – | 0.28 |
| Diff-of-means (shared) | 0.61 | | 0.61 | | 0.68 | |
| Logistic probe (shared) | 0.31 | | 0.14 | | 0.21 | |
| Random (shared, 6 dirs) | 0.02 | | 0.02 | | 0.03 | |

Layer 9, E / S / V (in-distribution → atlas): PCA top-1 0.07/0.92/0.15 → 0.04/0.71/0.14; ICA top-1 0.33/0.93/0.54 →
0.00/0.76/0.00; SAE top-1 0.17/0.72/0.35 → 0.07/0.71/0.12; wide SAE top-1 0.14/0.44/0.20; PCA top-10 0.54/0.93/0.60 →
0.21/0.74/0.47; ICA top-10 0.50/0.92/0.60 → 0.27/0.72/0.49; SAE top-10 0.30/0.76/0.44 → 0.29/0.60/0.37; wide SAE top-10
0.24/0.33/0.31; diff-of-means 0.59/0.95/0.60; random 0.02/0.81/0.04. All layers and metrics:
`results/report/tcell_scgpt_atlas_vs_indist.csv`; figure `results/report/figs/tcell_scgpt_atlas_vs_indist.{png,pdf}`.

- The shared rows (diff-of-means, probe, random) are numerically identical in the two runs, i.e. the comparison is
  on the same cells and references.
- The loss is mostly in E (and S): atlas PCA/ICA top-10 move cells about half as far toward real activated cells
  (E 0.21–0.30 vs 0.47–0.56) and the activation probe is flipped in far fewer cells (layer 9: 2 % / 22 % vs 100 %).
- SAE top-10 is the least affected (differences at layers 7 and 9 are within one seed SD); the SAE–PCA/ICA gap seen
  in-distribution disappears with atlas dictionaries because PCA/ICA fall, not because SAEs improve.
- Single features: differences are mostly inside the SAE seed SD; the two large single-direction changes (PCA top-1
  at L7, ICA top-1 at L9, where the atlas feature has cosine −0.15 to diff-of-means and scores 0) are n = 1 each.
- Wide SAE (8192): no consistent gain over 2048 (top-10 0.37 / 0.37 / 0.28 vs 0.29 / 0.38 / 0.37), one seed.

### 3.3 Other requested numbers

- **Best train AUROC of atlas features for the activation label:** PCA 0.999 / 1.000 / 1.000, ICA 1.000 / 0.999 /
  0.997, SAE 2048 (mean of 5 seeds; min 0.997) 0.999 / 0.999 / 0.999, SAE 8192 0.999 / 1.000 / 1.000 at layers
  5 / 7 / 9 (in-distribution: all 1.000). Association is not what is lost.
- **Cosine of the top-1 direction with diff-of-means** (atlas vs in-distribution): PCA 0.30 / 0.40 / 0.12 vs
  0.51 / 0.75 / 0.50; ICA 0.34 / 0.35 / −0.15 vs 0.47 / 0.48 / 0.47; SAE 2048 mean 0.37 / 0.24 / 0.29 (range
  −0.07 to 0.56) vs 0.47 / 0.43 / 0.45; SAE 8192 0.45 / 0.48 / 0.39. Top-10 combinations: 0.56–0.71 (atlas) vs
  0.78–0.96 (in-distribution).
- **Seed stability of the atlas SAE top feature** (mean pairwise cosine over 5 seeds; min): L5 0.20 (−0.06),
  L7 0.04 (−0.15), L9 0.16 (−0.12); in-distribution 0.24, 0.35, 0.30. Atlas SAEs are less stable.
- **Biology of the top atlas features** (gene loadings on T-cell train cells, oriented toward activation): nearly
  all are the same glycolysis / MYC-target / biosynthesis signature — GAPDH, ENO1, LDHA, TPI1, PGAM1, PKM, CHCHD2,
  RAN, ALDOA, DDIT4, VDAC1; best set MYC_TARGETS_V1 for 20 of 24 dictionaries (others: MTORC1_SIGNALING for SAE s4
  L7 and PCA L9, HYPOXIA for ICA L9, INTERFERON_ALPHA_RESPONSE for the wide SAE at L9, which also loads ISG15, LY6E
  and IL2RA). A second variant (SAE s3 at L5/L7, wide SAE L5) is a proliferation / RNA-processing signature (RAN,
  RANBP1, TUBA1B, SNRPB, NME1, EIF5A, DUT, H2AFZ). 11 of the 15 top SAE-2048 features have sign −1, i.e. they are
  active in resting cells and steering subtracts them, as in-distribution (REPORT §5.3). These are generic
  metabolic-state features, not T-cell-activation-specific ones (no feature is led by CD69 / IL2 / TNFRSF genes).

## 4. Limitations

- (Sections 1–4) One atlas subsample (243,573 cells, 163 experiments; ≤ 3 experiments and ≤ 4,500 cells per tissue; see §5 for the 1M repeat), one
  extraction (12 tokens per cell), one model (scGPT), layers 5/7/9 only, tier 1 only. PCA, ICA and the wide SAE
  are single fits; uncertainty exists only for the 2048 SAE (5 seeds) and the two donor folds (4 donors in total).
- The tissue-balanced design makes T cells a small minority of atlas tokens (cell types are not annotated in
  scBaseCount, so the fraction is unknown). A blood/immune-enriched atlas, more cells, or more tokens might behave
  differently; "atlas" here does not mean "foundation-model scale" (2.8 M tokens, similar to the 1.9 M
  in-distribution train tokens).
- Not strictly activation-naive: the exclusion of stimulated samples is a text match on a free-text, often
  `unsure`, metadata field.
- Counts are `GeneFull_Ex50pAS` (exon + intron), a different quantification from the Cano-Gamez matrix and from
  scGPT's training data; atlas cells are deeper (median 2,705 genes, so most hit the 1,200-token cap). Part of the
  FVU gap may be this technical shift rather than biology.
- Feature selection still uses the T-cell labels (as for in-distribution dictionaries), and AUROC saturates at
  ~1.0, so the "top" feature is chosen among near-ties; with 128 atlas PCs/ICs the best-separating component is a
  low-variance one at layer 9 (PC 126), which is one plausible reason for its weak steering.
- Tiers 2/3 were run for the 244k atlas dictionaries at layers 7 and 9 only (§6), not for the 1M dictionaries.
- Edits to shared files: `scripts/03_select_annotate.py` (optional `--dict_run`, default behaviour unchanged),
  `src/scsteer/data/__init__.py` (`load_scbasecount`), `data/README.md` (§6). In-distribution outputs
  (`results/steer/tcell_scgpt/L{5,7,9}_token/`, `results/eval/tcell_scgpt/L{5,7,9}_token_tier1_*`,
  `results/dicts/tcell_scgpt/`) were checksummed before and after and are unchanged.

## 5. Scale-up to ~1M cells (`atlas-1M`)

**Obtained (full target reached, nothing padded).** Same release, filters and QC; 15 instead of 3 experiments per
tissue → 719 experiments selected and downloaded (29 GB, all downloads succeeded; raw files deleted during the
build), 11 dropped because < 200 cells passed QC → **`data/processed/scbasecount_human_1M.h5ad`: 1,054,736 cells ×
35,492 genes, 708 experiments, 59 tissues** (median 7,324 UMIs / 2,658 genes). 40 tissues contribute 21,000–22,500
cells; the tail is limited by eligible experiments (heart 19,887 … spleen 1,500; table in `data/README.md` §6,
`data/raw/scbasecount/build_summary_1M.json`). Gene mapping identical (68.6 % of IDs → scGPT vocabulary; 98.6 % of
UMIs). Jobs: `scripts/slurm/atlas_run_1M.sh` (build 4041078, extract 4041079, fits 4041080 / 4041084).

**Activations.** `results/acts/atlas1M_scgpt/` (31 GB): layers 7 and 9, 12 tokens per cell → **12,656,832 tokens
per layer** (fp16), 12,026,208 train / 630,624 held-out (52,552 held-out cells; FVU on a 300,000-token subsample).

**Dictionaries** (`results/dicts/atlas1M_scgpt/L{7,9}_token/`): PCA-128, ICA-128 (400k-token subsample), SAE
2048 / k=32 × 5 seeds, SAE 8192 / k=32 × 2 seeds (`sae_w8192_s{0,1}`), SAE 16384 / k=64 × 1 seed (`sae_x16384`); 8
epochs each (so ~4× more gradient steps than at 244k). No dead latents; 96–98 % of the 16384 latents fire on a 50k
train sample.

### 5.1 FVU (held-out atlas tokens / Cano-Gamez T-cell tokens)

| Dictionary | L7 atlas-244k | L7 atlas-1M | L9 atlas-244k | L9 atlas-1M |
|---|---|---|---|---|
| PCA-128 | 0.146 / 0.171 | 0.148 / 0.172 | 0.135 / 0.162 | 0.144 / 0.171 |
| ICA-128 | 0.147 / 0.171 | 0.147 / 0.170 | 0.135 / 0.163 | 0.136 / 0.160 |
| SAE 2048 (5 seeds) | 0.136 / 0.188 | 0.124 / 0.167 | 0.129 / 0.184 | 0.118 / 0.165 |
| SAE 8192 (1 / 2 seeds) | 0.102 / 0.148 | 0.083 / 0.117 | 0.107 / 0.160 | 0.088 / 0.131 |
| SAE 16384, k=64 | – | 0.049 / 0.072 | – | 0.054 / 0.085 |
| in-distribution SAE 2048 (reference) | 0.38 / 0.096 | | 0.40 / 0.087 | |

More data improves SAE reconstruction in and out of distribution; the 16384 SAE trained only on atlas tokens
reconstructs T-cell tokens better (0.072 / 0.085) than the in-distribution 2048 SAE (0.096 / 0.087), though with
twice the active latents per token. (The held-out sets of the 244k and 1M runs differ, so compare across columns
with care; the T-cell token set is the same. PCA-128 at 1M is marginally worse than at 244k at layer 9 on these token sets; the cause was
not investigated.)

### 5.2 Steering: three-way composite (two-fold held-out donors)

| Method | L7 in-dist | L7 atlas-244k | L7 atlas-1M | L9 in-dist | L9 atlas-244k | L9 atlas-1M |
|---|---|---|---|---|---|---|
| PCA top-1 | 0.45 | 0.25 | 0.02 | 0.14 | 0.08 | 0.21 |
| ICA top-1 | 0.26 | 0.25 | 0.26 | 0.50 | 0.00 | 0.21 |
| SAE 2048 top-1 (5 seeds) | 0.11 ± 0.12 | 0.14 ± 0.14 | 0.15 ± 0.09 | 0.26 ± 0.17 | 0.10 ± 0.08 | 0.19 ± 0.03 |
| SAE 8192 top-1 (1 / 2 seeds) | – | 0.20 | 0.23 ± 0.02 | – | 0.18 | 0.08 ± 0.12 |
| SAE 16384 top-1 (1 seed) | – | – | 0.17 | – | – | 0.02 |
| PCA top-10 | 0.64 | 0.42 | 0.39 | 0.65 | 0.37 | 0.42 |
| ICA top-10 | 0.64 | 0.42 | 0.43 | 0.63 | 0.42 | 0.16 |
| SAE 2048 top-10 (5 seeds) | 0.39 ± 0.08 | 0.38 ± 0.09 | 0.34 ± 0.04 | 0.43 ± 0.07 | 0.37 ± 0.08 | 0.38 ± 0.06 |
| SAE 8192 top-10 (1 / 2 seeds) | – | 0.37 | 0.44 ± 0.09 | – | 0.28 | 0.29 ± 0.03 |
| SAE 16384 top-10 (1 seed) | – | – | 0.20 | – | – | 0.13 |
| Diff-of-means / probe / random (shared) | 0.61 / 0.14 / 0.02 | | | 0.68 / 0.21 / 0.03 | | |

- **Scale did not help steering.** PCA/ICA top-10 remain 0.2–0.3 below in-distribution (ICA top-10 at layer 9
  fell further, 0.42 → 0.16: S 0.37, V 0.14); SAE 2048 top-10 is unchanged within seed SD (0.34 / 0.38 vs 0.38 /
  0.37 at 244k, 0.39 / 0.43 in-distribution). The best atlas-1M entry is SAE 8192 top-10 at layer 7 (0.44 ± 0.09,
  2 seeds), still below diff-of-means (0.61) and in-distribution PCA/ICA top-10 (0.64).
- **Bigger dictionaries reconstruct better but steer worse**: the 16384 / k=64 SAE has the lowest FVU and the
  lowest composites (top-10 0.20 / 0.13; top-1 0.17 / 0.02) — E ≤ 0.10. One seed.
- Single features remain noisy and n = 1 (e.g. PCA top-1 0.25 → 0.02 at L7 but 0.08 → 0.21 at L9); no trend.
- Alignment with diff-of-means did not increase: top-10 cosine 0.52–0.68 at 1M (0.35 for the 16384 SAE at L9) vs
  0.56–0.71 at 244k and 0.78–0.96 in-distribution.
- Best train AUROC of atlas-1M top features: 0.998–1.000 for every dictionary. Seed stability of the SAE 2048 top
  feature (mean pairwise cosine): 0.18 (L7), 0.21 (L9) vs 0.04, 0.16 at 244k and 0.35, 0.30 in-distribution; the two
  8192 seeds: 0.16, 0.24.
- Biology unchanged: 17 of 20 top atlas-1M features have MYC_TARGETS_V1 as best set with the GAPDH / ENO1 / LDHA /
  TPI1 / PGAM1 glycolysis signature (others at L9: HYPOXIA ×2 — DDIT4, BNIP3, FAM162A, HILPDA; INTERFERON_ALPHA
  ×1 — PSMB9, LY6E, MX1); 15 of 20 are resting features (sign −1).

Files: `results/report/tcell_scgpt_atlas_vs_indist.csv` (column `dictionary_source` ∈ in-distribution, atlas-244k,
atlas-1M; atlas-1M has layers 7 and 9 only), `tcell_scgpt_atlas_features.csv`, `tcell_scgpt_atlas_numbers.json`,
figure `figs/tcell_scgpt_atlas_vs_indist.{png,pdf}` (layer 9, three markers per method).

## 6. Tier 2 and tier 3 for the atlas-244k dictionaries (layers 7, 9)

Commands as for the in-distribution run (`--tier 2 --alphas 1 2 4 --n_val 700 --n_test 700`; `--tier 3` defaults),
`--dict_run tcell_scgpt_atlas --tag _atlas`; summaries by `scripts/09_atlas_tiers.py`.

**Tier-3 fix (shared file).** `04_steer.py --tier 3` read the tokens used for the SAE clamp targets from
`results/acts/{dict_run or run}`; with `--dict_run tcell_scgpt_atlas` that directory does not exist (it would have
crashed, not silently used atlas tokens). Added an optional `--clamp_acts_run` (default: previous behaviour) and ran
with `--clamp_acts_run tcell_scgpt`, so clamp targets are the mean activations of **Cano-Gamez train activated
tokens** encoded by the atlas SAE.

**Tier 3 — SAE-native interventions** (composite, mean ± SD over 5 seeds; wide = 8192, 1 seed;
`tcell_scgpt_atlas_tier3_by_layer.csv`):

| Variant | L7 in-dist | L7 atlas | L7 atlas 8192 | L9 in-dist | L9 atlas | L9 atlas 8192 |
|---|---|---|---|---|---|---|
| Top-1 firing in activated cells | 0.02 ± 0.03 | 0.09 ± 0.06 | 0.07 | 0.12 ± 0.03 | 0.16 ± 0.04 | 0.18 |
| Clamp 1 | 0.10 ± 0.15 | 0.11 ± 0.13 | 0.22 | 0.24 ± 0.21 | 0.10 ± 0.09 | 0.16 |
| Clamp 10 | 0.47 ± 0.10 | 0.27 ± 0.03 | 0.36 | 0.27 ± 0.23 | 0.27 ± 0.11 | 0.26 |
| Clamp 50 | 0.43 ± 0.08 | 0.30 ± 0.05 | 0.53 | 0.39 ± 0.04 | 0.34 ± 0.15 | 0.44 |

Clamping helps atlas SAEs as it does in-distribution ones (clamp 50 > additive top-10 for the wide SAE: 0.53 / 0.44
vs 0.37 / 0.28), and the 8192 atlas SAE with 50 clamped features is the best atlas intervention found (0.53 at L7,
E 0.37 / S 0.89 / V 0.53; single seed) — still below diff-of-means (0.61 / 0.68). The 2048 atlas SAEs are below
the in-distribution ones at layer 7 (clamp 10: 0.27 vs 0.47) and similar at layer 9.

**Tier 2 — does association predict control?** (20 features per dictionary: 10 top-AUROC + 10 random; Spearman
with steering effectiveness E; `tcell_scgpt_atlas_tier2_association_vs_control.csv`, `..._tier2_features.csv`):

| Predictor | L7 PCA / ICA / SAE (atlas) | L7 (in-dist) | L9 PCA / ICA / SAE (atlas) | L9 (in-dist) |
|---|---|---|---|---|
| AUROC for the state label | 0.64 / 0.45 / 0.80 | 0.50 / 0.70 / 0.78 | 0.37 (n.s.) / 0.12 (n.s.) / 0.77 | 0.60 / 0.56 / 0.54 |
| Enrichment strength (−log10 p) | −0.24 / −0.35 / −0.20 (all n.s.) | 0.28 / −0.33 / −0.23 | 0.42 / 0.18 / −0.25 (all n.s.) | 0.31 / −0.20 / −0.05 |
| Number of enriched sets | 0.28 / 0.22 / 0.30 (all n.s.) | 0.32 / 0.55 / 0.78 | 0.35 (n.s.) / −0.02 (n.s.) / 0.55 | 0.62 / 0.35 / 0.15 |

- Same qualitative picture as in-distribution: AUROC separates top from random features (random features: median
  E 0.000–0.004), gene-set enrichment strength does not predict control for any atlas dictionary.
- Effects are small in absolute terms: top-10 atlas features reach median E 0.03–0.05 at L7 and 0.01–0.05 at L9
  (max 0.12–0.19) with α ∈ {1, 2, 4}; among features with train AUROC > 0.99, E ranges 0.00–0.12 (PCA, n = 10 per
  layer), 0.00–0.12 (ICA, n = 9 at L7; 1 at L9), 0.00–0.19 (SAE, n = 10 per layer). Near-perfect association with
  weak and variable control holds for atlas features too.

## 7. Additional limitations of the follow-up

- atlas-1M: layers 7 and 9, tier 1 only; SAE 16384 is one seed and one k (64 vs 32 elsewhere, so not a pure width
  comparison); SAE epochs were kept at 8, so the 1M SAEs also had ~4× more updates.
- The 244k and 1M subsamples are independent draws with different per-tissue quotas; the 1M set is less
  tissue-balanced in its tail (19 tissues below 21,000 cells).
- 12 tokens per cell at both scales: the 1M run has more cells, not more tokens per cell.
- Selection of "top" features still uses saturated train AUROC (near-ties); several single-direction swings between
  244k and 1M (PCA/ICA top-1, ICA top-10 at L9) are n = 1 and may reflect which near-tied component was picked.
- Shared-file edits in the follow-up: `scripts/04_steer.py` (`--clamp_acts_run`, default unchanged),
  `src/scsteer/data/__init__.py` (`load_scbasecount(size=...)`), `data/README.md` (§6 rewritten for both subsamples —
  the earlier §6 had been lost in a rewrite of that file by another process). In-distribution tier-1/2/3 outputs at
  layers 7 and 9 were checksummed before and after: unchanged.

## 8. Full human release, streamed (`atlas-full`)

**What was streamed (complete pass, nothing subsampled at the cell level).** Manifest
`data/raw/scbasecount/manifest_full.csv` (`scripts/data/scbasecount_select_full.py`): of 16,077 experiments /
118,671,014 cells in release 2025-02-25, all with `tech_10x` ∈ {3_prime_gex, 5_prime_gex, multiome, not_applicable}
(864 experiments / 5.9 M cells of vdj, feature_barcoding, cellplex, flex, atac, `other` excluded), `cell_prep` ∈
{single_cell, single_nucleus} (21 `unsure` / n.a. excluded), any tissue label and any size, minus 421 experiments
(3.4 M cells) whose perturbation text matches the T-cell-stimulation regex → **14,771 experiments, 109,182,540
cells, 73 tissue labels** (13,396 single-cell / 1,375 single-nucleus experiments).

| | |
|---|---|
| experiments attempted / downloaded and read | 14,771 / 14,771 (0 download failures, 0 unreadable files, 0 errors) |
| experiments with ≥ 1 QC-passing cell | 13,952 (819 had no cell with ≥ 500 UMIs, ≥ 200 genes, < 20 % mito) |
| cells read / passing QC (all run through scGPT) | 109,178,994 / **92,244,983** (84.5 %); 83.9 M single-cell, 8.35 M single-nucleus; 69.5 M 3', 18.9 M 5', 3.2 M multiome, 0.76 M n.a. |
| gene tokens kept per layer (7 and 9) | **23,064,717** (fp16; 13,874 experiments contribute; 78 small experiments contributed none) |
| split | 694 experiments (5 %) held out → 1,165,003 val tokens; 21,899,714 train tokens |
| tissue labels with tokens | 72 of 73; largest: blood 22.9 M QC cells (24.8 %), `other` 9.7 M, brain 8.8 M, lung 5.5 M, bone marrow 5.0 M, breast 4.2 M, skin 3.2 M, immune system 3.1 M; full table in `results/acts/atlasFull_scgpt/stream_summary.json` |
| downloaded | 580.4 GB, streamed through node-local `/tmp` and deleted file by file; nothing of the atlas is stored |
| wall time / compute | 1 h 27 min (03:08:55–04:35:22), 16 parallel H100 jobs, 21.3 GPU-hours; ≈ 21,000 cells read/s overall (1,300–1,500 per job), downloads 10–70 MB/s per file |
| on /home | `results/acts/atlasFull_scgpt/` 45 GB (`tok_L{7,9}.npy` 23.6 GB each) |

**Method** (`scripts/09_atlas_stream_extract.py --shard i --n_shards 16`, direct mode: compute nodes have outbound
HTTPS, no login-node buffer was needed). Per experiment: `curl` (retries) to node-local scratch → `anndata.read_h5ad`
→ file deleted → Ensembl→symbol mapping and QC exactly as `scbasecount_build.py` → `tokenize(max_len=1200)` →
`forward(capture_layers=[7, 9], return_expr=False, amp=True)` on every QC-passing cell (no per-experiment cap) →
each cell contributes one token with probability 0.25 (rate fixed in advance = 24 M / expected QC cells), at a
uniformly random gene position (never `<cls>`/pad). Cells are batched by sequence length and tokenised in CPU worker
processes. Shards write chunks incrementally with a `progress.jsonl` per shard (restartable; not needed).
`scripts/09_atlas_stream_merge.py` → `tok_L{7,9}.npy`, `tok_cell.npy` (= row of `meta.parquet`, which here has one
row per EXPERIMENT, since cells are not stored), `tok_gene/tok_val.npy`. Differences from the 244k / 1M arms:
0.25 tokens per cell instead of 12 (so ~92 M distinct cells behind 23 M tokens); all sizes, 5' / multiome /
single-nucleus and `other` tissues included; no tissue balancing (blood is a quarter of the atlas); the held-out
set is by experiment rather than by cell; the symbol matrix is not filtered to genes detected in ≥ 10 cells
(irrelevant to tokenisation except for the per-cell total); median of per-experiment median genes 2,055 (mean 1,091
gene tokens per cell).

**Dictionaries** (`results/dicts/atlasFull_scgpt/L{7,9}_token/`, `scripts/slurm/atlas_run_full.sh`): PCA-128,
ICA-128 (400k-token subsample, `--ica_max_iter 300`; converged in 146 iterations at L7), SAE 2048 / k=32 × 5 seeds,
SAE 8192 / k=32 × 2 seeds, SAE 16384 / k=64 × 1 seed. **Epochs: 8 in every arm** (244k, 1M and full), so the full
arm has ~1.8× the gradient steps of the 1M arm (42.8k steps per SAE). Train vs held-out FVU are within 0.002 of each
other for every SAE (below), i.e. no sign of under- or over-fitting; 0 dead latents (2048, 8192), 1–2 dead and 99 %
alive on a 50k sample for 16384. Layer 9 was fit in one sequential job; at layer 7 the same job ran ~6× slower on
one node (GPU7130; later also GPU70A0), so `pca/ica/sae_s0` come from that job and the remaining dictionaries from
parallel jobs on other nodes (`09_atlas_fit.py --only <regex>`); same code, seeds and hyper-parameters.

### 8.1 FVU (train / held-out atlas tokens (n = 300,000, unseen experiments) / Cano-Gamez T-cell tokens (n = 500,000))

| Dictionary | L7 atlas-full | L7 atlas-1M (val / T) | L9 atlas-full | L9 atlas-1M (val / T) |
|---|---|---|---|---|
| PCA-128 | – / 0.158 / 0.174 | 0.148 / 0.172 | – / 0.159 / 0.181 | 0.144 / 0.171 |
| ICA-128 | – / 0.151 / 0.166 | 0.147 / 0.170 | – / 0.140 / 0.152 | 0.136 / 0.160 |
| SAE 2048 (5 seeds) | 0.123 / 0.124 / 0.156 | 0.124 / 0.167 | 0.116 / 0.118 / 0.153 | 0.118 / 0.165 |
| SAE 8192 (2 seeds) | 0.081 / 0.082 / 0.107 | 0.083 / 0.117 | 0.085 / 0.087 / 0.119 | 0.088 / 0.131 |
| SAE 16384, k=64 | 0.046 / 0.046 / 0.063 | 0.049 / 0.072 | 0.051 / 0.052 / 0.073 | 0.054 / 0.085 |

In-distribution dictionaries on the same token sets (atlas-full val / T-cell): PCA 0.281 / 0.096 (L7), 0.275 / 0.075
(L9); SAE 2048 s0 0.364 / 0.095, 0.377 / 0.087. In-distribution reconstruction of the full-atlas SAEs is unchanged
relative to 1M (the held-out sets differ: a broader atlas, unseen experiments); out-of-distribution reconstruction
of T-cell tokens improves by 0.009–0.012 for every SAE. (ICA "FVU" is the span FVU of the 128 mixing directions fit
on a 400k subsample, hence not identical to PCA.)

### 8.2 Steering: four-way composite (two-fold held-out donors; mean ± SD over SAE seeds)

| Method | L7 in-dist | L7 244k | L7 1M | L7 full | L9 in-dist | L9 244k | L9 1M | L9 full |
|---|---|---|---|---|---|---|---|---|
| PCA top-1 | 0.45 | 0.25 | 0.02 | 0.21 | 0.14 | 0.08 | 0.21 | 0.25 |
| ICA top-1 | 0.26 | 0.25 | 0.26 | 0.00 | 0.50 | 0.00 | 0.21 | 0.00 |
| SAE 2048 top-1 (5 seeds) | 0.11 ± 0.12 | 0.14 ± 0.13 | 0.15 ± 0.09 | 0.07 ± 0.08 | 0.26 ± 0.17 | 0.10 ± 0.08 | 0.19 ± 0.03 | 0.06 ± 0.09 |
| SAE 8192 top-1 (– / 1 / 2 / 2 seeds) | – | 0.20 | 0.23 ± 0.02 | 0.03 ± 0.05 | – | 0.17 | 0.08 ± 0.12 | 0.21 ± 0.03 |
| SAE 16384 top-1 (1 seed) | – | – | 0.17 | 0.00 | – | – | 0.02 | 0.00 |
| PCA top-10 | 0.64 | 0.42 | 0.38 | **0.51** | 0.65 | 0.37 | 0.42 | **0.49** |
| ICA top-10 | 0.64 | 0.41 | 0.43 | 0.38 | 0.63 | 0.42 | 0.16 | 0.21 |
| SAE 2048 top-10 (5 seeds) | 0.39 ± 0.08 | 0.38 ± 0.09 | 0.34 ± 0.04 | 0.34 ± 0.04 | 0.43 ± 0.06 | 0.37 ± 0.08 | 0.38 ± 0.06 | 0.34 ± 0.06 |
| SAE 8192 top-10 | – | 0.36 | 0.43 ± 0.09 | 0.36 ± 0.00 | – | 0.28 | 0.29 ± 0.03 | 0.39 ± 0.01 |
| SAE 16384 top-10 (1 seed) | – | – | 0.20 | 0.17 | – | – | 0.13 | 0.24 |
| Diff-of-means / probe / random (shared) | 0.61 / 0.13 / 0.02 | | | | 0.68 / 0.21 / 0.03 | | | |

- **Going from 1 M to 92 M cells did not close the gap.** No full-atlas dictionary reaches its in-distribution
  counterpart or diff-of-means. SAE 2048 top-10 is flat across all three atlas scales (0.38 / 0.34 / 0.34 at L7,
  0.37 / 0.38 / 0.34 at L9; in-distribution 0.39 / 0.43); single SAE features are at or near zero.
- **The one improvement is PCA top-10**: 0.51 (L7) and 0.49 (L9), the best atlas entries at any scale (E 0.34 / 0.35,
  S 0.97 / 0.82, V 0.52 / 0.50; cosine to diff-of-means 0.78 / 0.75 vs 0.52–0.68 at 1M; probe flipped in 92 % / 71 %
  of cells), still 0.13–0.16 below in-distribution PCA top-10. n = 1 fit per layer, but consistent across the two
  layers. ICA top-10 did not follow (0.38 / 0.21) and ICA top-1 is 0 at both layers (cosine 0.06 / 0.11).
- **Wider SAEs still reconstruct better and do not steer better**: 16384 has the lowest FVU and top-10 0.17 / 0.24
  (top-1 0.00); 8192 top-10 0.36 / 0.39 (2 seeds, SD ≤ 0.01).
- Best train AUROC of the top features: 0.999–1.000 for every full-atlas dictionary. Seed stability of the SAE 2048
  top feature (mean pairwise cosine): 0.20 (L7), 0.36 (L9; range −0.08 to 0.93); the two 8192 seeds: 0.07, 0.87.
- Biology: 13 of 20 top features have MYC_TARGETS_V1 as best set, with the same GAPDH / ENO1 / LDHA / TPI1 / PGAM1
  signature; INTERFERON_ALPHA/GAMMA_RESPONSE ×5 (STAT1, PSMB9, LY6E — mostly SAE 2048 seeds at L9) and
  MTORC1_SIGNALING ×2. Unlike at 1M, at L9 the SAE top features mostly fire in activated cells (sign +1 for 7 of 8).

### 8.3 Tier 3 — SAE clamping with full-atlas SAEs (`--clamp_acts_run tcell_scgpt`; composite)

| Variant | L7 in-dist 2048 | L7 full 2048 | L7 full 8192 | L7 full 16384 | L9 in-dist 2048 | L9 full 2048 | L9 full 8192 | L9 full 16384 |
|---|---|---|---|---|---|---|---|---|
| Top-1 firing in activated cells | 0.02 ± 0.03 | 0.01 ± 0.01 | 0.09 ± 0.12 | 0.14 | 0.12 ± 0.03 | 0.06 ± 0.09 | 0.21 ± 0.04 | 0.20 |
| Clamp 1 | 0.10 ± 0.15 | 0.08 ± 0.06 | 0.03 ± 0.04 | 0.01 | 0.24 ± 0.21 | 0.06 ± 0.09 | 0.18 ± 0.05 | 0.10 |
| Clamp 10 | 0.47 ± 0.10 | 0.32 ± 0.02 | 0.25 ± 0.08 | 0.27 | 0.27 ± 0.23 | 0.40 ± 0.03 | 0.37 ± 0.01 | 0.21 |
| Clamp 50 | 0.43 ± 0.08 | 0.30 ± 0.09 | 0.48 ± 0.04 | 0.36 | 0.39 ± 0.04 | 0.43 ± 0.11 | 0.47 ± 0.07 | 0.35 |

(5 / 2 / 1 seeds; `results/report/tcell_scgpt_atlasFull_tier3_by_layer.csv`.) As at 244k, clamping many features is
the best way to use atlas SAEs: 8192 clamp-50 reaches 0.48 (L7; E 0.37 / S 0.84 / V 0.43) and 0.47 (L9), comparable
to full-atlas PCA top-10 and to in-distribution clamp-50 (0.43 / 0.39), and below diff-of-means (0.61 / 0.68). The
244k values for comparison were 0.53 / 0.44 (8192, 1 seed), so there is no gain from scale here either. Tier 3 was
not run for the 1M arm.

### 8.4 Caveats specific to this section

- Full pass of the *filtered* release (109.2 M of 118.7 M cells in the release; 92.2 M after QC); the stimulation
  filter is still a text match. One streaming pass, one random token draw (0.25 tokens per cell), one model, layers
  7 and 9, tiers 1 and 3 only.
- The three atlas scales differ in more than size: composition (tissue-balanced 3'-only single-cell subsamples vs
  the unbalanced full release incl. 5', multiome, nuclei, `other`), tokens per cell (12 vs 0.25), number of gradient
  steps (8 epochs each), and held-out definition. The PCA top-10 gain may come from composition (24.8 % blood) rather
  than scale; this was not separated.
- PCA, ICA and the 16384 SAE are single fits; 8192 has 2 seeds; selection uses saturated train AUROC.
- Shared-file edits: `scripts/09_atlas_fit.py` (`--ica_max_iter`, `--only`; defaults unchanged),
  `scripts/09_atlas_compare.py` (fourth source / marker), `data/README.md` (§6). New files:
  `scripts/data/scbasecount_select_full.py`, `scripts/09_atlas_stream_{extract,merge,status}.py`,
  `scripts/slurm/atlas_run_full.sh`. `results/{steer,eval,dicts}/tcell_scgpt` in-distribution files (456) were
  checksummed before and after: identical (`logs/af_indist_before.md5`).
