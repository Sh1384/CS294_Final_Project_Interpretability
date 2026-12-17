# Multiome (RNA + ATAC) annotation of scGPT dictionary features

Answers the reviewer question *"How will multiome data be used to annotate features?"* empirically. All numbers are
for scGPT layer 7 (`results/multiome/L7/`); rerun for another layer with `bash scripts/slurm/multiome_run.sh <layer>`.

**One-paragraph answer.** A feature is computed from RNA only (scGPT residual stream → dictionary). In a multiome
dataset every nucleus also has an ATAC profile that the model never sees, so we can ask, nucleus by nucleus, which
chromatin read-outs (TF-motif accessibility, regulon/program gene activity) co-vary with the feature — pooled and
within timepoint × donor strata. This works as an *annotation* device: the top Cano-Gamez "activation" feature of every
dictionary transfers to the unseen Katko time course (AUROC 0 h vs 15 h 0.89–0.98) and, within strata, tracks AP-1
(BATF/FOS/JUN) motif accessibility (ρ = +0.14 to +0.35) and anti-tracks FOXO1/Forkhead::ETS and CTCF motifs. It does
**not** work as a *discriminator between interpretability methods*: with 24,000 nuclei essentially every feature of
every dictionary — including random directions — has a statistically significant chromatin link, and the links are
dominated by a single activation/AP-1 axis.

## 1. Data and methods actually used

| step | script | what was done |
|---|---|---|
| A | `scripts/07_multiome_extract.py` (GPU) | Katko 2026 CD4 T multiome (GSE282266), RNA modality. 24,000 nuclei = 1,500 per timepoint (0, 2.5, 5, 15 h) × donor set (D1–D4), random, seed 0, `putative_resting_spikein` nuclei removed first. Frozen scGPT, `max_len` 1200 (90% of nuclei have > 1,199 expressed genes and are subsampled to 1,199 tokens), layer-7 residual. Per-nucleus feature activity = mean over the nucleus' gene tokens (no `<cls>`) of `dict.encode(token)`, encoded on GPU (checked against `Dictionary.encode`, max abs diff ≤ 1.2e-5). Dictionaries from `results/dicts/tcell_scgpt/L7_token/` (fitted on Cano-Gamez only): PCA-128, ICA-128, TopK SAE 2048/k=32 × 5 seeds, diff-means, probe, random-16, random_cov-16. |
| B1 | `07_multiome_chromatin.py` (CPU) | ATAC gene activity (`atac.obsm['gene_activity']`: peaks over gene body + 2 kb upstream, 17,745 genes) → per-nucleus normalisation to 1e4 → log1p. |
| B2 | same | CollecTRI regulon accessibility: for the 390 of 1,185 TFs with ≥ 15 positive (weight +1) targets among gene-activity genes, mean log gene activity of the targets minus the mean of control genes matched on mean gene activity (25 bins, ≤ 50 controls per bin; `scsteer.metrics.score_genesets`). All 23 focus TFs/complexes qualify (16 targets for BATF … 761 for MYC). |
| B3 | same | The same score for the 29 `D.load_programs()` gene sets. For reference only, identical regulon/program scores were also computed from the paired snRNA expression. |
| B4 (optional, done) | `07_multiome_motifs.py` (GPU) | chromVAR-style motif deviations implemented from scratch (no package installed, nothing added to the conda env): peak sequences from UCSC `hg38.2bit` (own reader), JASPAR 2024 CORE vertebrates non-redundant (879 PFMs) → log-odds PWMs (pseudocount 0.8, background = peak base composition), both strands, exact p < 5e-5 threshold (motifs too short to reach it need a perfect match), 168,064 union peaks; 793 motifs kept (in ≥ 100 and ≤ 50% of peaks). Deviation = (observed − expected)/expected fragments in motif peaks; 50 background peak sets matched on GC and mean accessibility (peaks permuted inside a 25 × 25 quantile grid — a simplification of chromVAR's sampler); z = (dev − mean bg)/sd bg. Computed for the 24,000 extracted nuclei. Reference files are in `results/multiome/ref/`. |
| C | `07_multiome_link.py` (CPU), `07_multiome_checks.py` | For each alive feature (non-zero in > 0.1% of nuclei) × each score: `rho` = Spearman over all 24,000 nuclei; `rho_within` = Spearman with ranks taken inside each of the 16 timepoint × donor strata (1,500 nuclei each) and pooled; `rho_within_adj` additionally partials out within-stratum ranks of RNA depth and ATAC depth. p: t-test of the partial correlation; `q`: BH over all features × scores of one dictionary and score kind. Per-feature max-T permutation test: 200 permutations of the nuclei inside strata (breaks RNA–ATAC pairing), p for max over scores of \|ρ_within\|, BH over features. |
| D | `07_multiome_chromatin.py` | `data/processed/independent/katko_atac_geneactivity_{15h,5h,2.5h}_vs_0h.csv`. |
| E | `07_multiome_report.py` | Figures in `results/multiome/figs/`. |

Sanity of the chromatin scores (all 100,095 non-spike-in nuclei, AUROC 15 h vs 0 h of the per-nucleus ATAC score):
NFKB complex 0.76, NFATC1 0.71, NFATC2 0.70, STAT5A 0.71, AP1 0.69, NFKB1 0.69, IRF4 0.68, MYC 0.55, FOS 0.54; but
KLF2 0.51, FOXO1 0.48 and **TCF7 0.64 / LEF1 0.57 go the "wrong" way** (regulon scores of resting-state TFs do not
fall on activation). Motif z (24,000 nuclei, mean z 0 h → 15 h): FOS::JUN −6.2 → +3.8, RELA −2.0 → +0.9, CTCF +1.1 → −1.6.
Per nucleus, the ATAC version of a score is only weakly related to the RNA version of the same score: within-stratum
Spearman median 0.026 for regulons (n = 390; max 0.19) and 0.087 for programs (n = 29; max 0.26). This is the noise
ceiling for any single-nucleus RNA-feature ↔ regulon-accessibility link.

## 2. Results (layer 7, n = 24,000 nuclei, 16 strata)

### C1. What the top activation features track

Top feature = first entry of `selection.json['top']`, multiplied by its sign so that positive = "activated" on
Cano-Gamez. (PCA f7, ICA f119 and all five SAE top features have sign −1, i.e. they are higher in resting cells on
Cano-Gamez; the Cano-Gamez top loading genes of all of them are glycolytic/biosynthetic genes GAPDH, ENO1, LDHA, PGAM1,
TPI1.) Table: sign-adjusted `rho_within`; all values shown have BH q < 0.05 unless marked ns.

| top feature | AP-1 motif (BATF MA1634.2) | MYC motif | NFKB1 motif | NFATC2 motif | FOXO1::ELK3 motif | TCF7 motif | KLF2 motif | NFATC2 regulon | STAT5A regulon | TCF7 regulon | KLF2 regulon |
|---|---|---|---|---|---|---|---|---|---|---|---|
| PCA f7 | +0.31 | +0.12 | +0.06 | +0.07 | −0.15 | −0.04 | −0.00 ns | +0.08 | +0.09 | +0.11 | +0.01 ns |
| ICA f119 | +0.19 | +0.06 | +0.03 | +0.02 | −0.06 | −0.03 | +0.00 ns | +0.06 | +0.04 | +0.04 | +0.00 ns |
| SAE s0–s4 (range) | +0.14 … +0.31 | +0.05 … +0.19 | +0.04 … +0.11 | +0.03 … +0.13 | −0.10 … −0.17 | −0.05 … +0.01 | −0.03 … +0.05 | +0.04 … +0.10 | +0.06 … +0.10 | +0.05 … +0.10 | 0.00 … +0.02 |
| diff-means | +0.35 | +0.14 | +0.09 | +0.09 | −0.18 | −0.05 | +0.01 | +0.10 | +0.10 | +0.11 | +0.01 |
| probe | +0.28 | +0.12 | +0.05 | +0.07 | −0.12 | −0.04 | +0.01 ns | +0.08 | +0.08 | +0.10 | +0.01 ns |
| random f1 | +0.28 | +0.10 | +0.14 | +0.07 | −0.17 | −0.05 | +0.05 | +0.09 | +0.09 | +0.07 | +0.01 |
| random_cov f1 | +0.21 | +0.09 | +0.07 | +0.06 | −0.10 | −0.02 | +0.01 ns | +0.07 | +0.08 | +0.09 | +0.02 |

* **Motif deviations give the expected biology.** For 9 of 11 top features the strongest positive motif links are the
  AP-1 site family (BATF, BATF::JUN, JUN, FOS, FOSL1/2, BACH1; rank 2–17 of 793; ρ_within +0.14 to +0.35), with MYC/MAX
  E-box (+0.05 to +0.19), NF-κB (+0.03 to +0.14), NFATC2 (+0.02 to +0.13), EGR1 (+0.02 to +0.16) weaker but positive.
  The exception is SAE s4 f1289, whose best motifs are E-box bHLH (NPAS2 +0.23, MYC +0.19). The most negative links are
  FOXO1/Forkhead::ETS composite motifs (−0.06 to −0.18) and CTCF/NRF1/ZNF384. KLF2, TCF7, LEF1 single motifs are ≈ 0
  (|ρ| ≤ 0.05). STAT5 motifs are ≈ 0 or slightly negative. Fraction of the 38 "activation" focus motifs with the
  expected positive sign: 0.68–0.92 per top feature; of the 9 "resting" focus motifs (FOXO1 composites, KLF2, TCF7,
  LEF1) with negative sign: 0.67–1.00.
* **Regulon accessibility is weak and not TF-specific.** |ρ_within| ≤ 0.13 for every regulon. The top regulons are
  RORC, TCF7, STAT5A, POU2F1, NFATC2, IRF8, PAX5, RUNX1 — NFATC2 and STAT5A are plausible (rank 2–23 and 1–53 of 390),
  NFKB complex rank 16–80, AP1 complex rank 38–126, MYC rank 2–386 (inconsistent across SAE seeds), and **TCF7 regulon
  accessibility correlates positively** with the activation-oriented features (rank 2–33), the opposite of the
  expectation. KLF2/FOXO1 regulons ≈ 0. Expected-sign fraction: activation regulons 0.79–0.95, resting regulons 0.00–0.50.
* **Program accessibility**: IL2_STAT5_SIGNALING is the top program for 8 of 11 top features (+0.10 to +0.16), followed
  by TCR_SIGNALING_GO / T_CELL_ACTIVATION_GO / MTORC1; most negative: RIBOSOMAL_PROTEINS, E2F_TARGETS, MYC_TARGETS_V1.
* **Where the within-stratum link comes from** (`check_by_timepoint.csv`; Spearman inside donor, n = 6,000 per
  timepoint): the feature ↔ AP-1-motif link is absent in resting nuclei and present in every stimulated timepoint,
  e.g. diff-means 0 h +0.01, 2.5 h +0.50, 5 h +0.41, 15 h +0.46; PCA −0.05 / +0.46 / +0.38 / +0.44; SAE s0 −0.03 /
  +0.52 / +0.44 / +0.29 (ICA f119 is the exception: +0.21 / +0.22 / +0.14 / +0.18). Partialling out the continuous
  naive-minus-memory score changes these by < 0.06. So `rho_within` is not the global time axis, but it is still the
  activation axis: heterogeneity of the response among nuclei of the same stimulated sample (non-responders and
  resting spike-in nuclei that the inferred flag missed would both produce it).
* The gene-level check is essentially null: the 15 top Cano-Gamez RNA-loading genes of the top features sit at mean
  percentile 0.45–0.66 (0.5 = chance) of the gene-activity correlation ranking — glycolytic genes are not where the
  chromatin changes.

Figures: `L7_heatmap_top_features_motif.png`, `L7_heatmap_top_features_tf.png` (and `_tf_rnaref`: the same regulon
scores from the paired RNA, for scale).

### C2. Per-method summary (alive features: PCA 128, ICA 128, SAE 2,046–2,048 per seed, diff-means 1, probe 1, random 16, random_cov 16)

| | PCA | ICA | SAE (range of 5 seeds) | diff-means | probe | random | random_cov |
|---|---|---|---|---|---|---|---|
| regulon: fraction with ≥ 1 link, BH q < 0.05 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |
| regulon: fraction passing max-T permutation (BH q < 0.05) | 1.00 | 1.00 | 0.97–0.98 | 1.00 | 1.00 | 1.00 | 1.00 |
| regulon: fraction with a link of \|ρ_within\| ≥ 0.1 (depth-adjusted) | 0.50 (0.30) | 0.44 (0.27) | 0.11–0.12 (0.03–0.05) | 1 (1) | 0 (0) | 0.38 (0.25) | 0.63 (0.50) |
| regulon: max \|ρ_within\| median [IQR] | 0.101 [0.077–0.121] | 0.097 [0.076–0.115] | 0.057–0.060 [≈ 0.042–0.082] | 0.119 | 0.099 | 0.091 [0.067–0.118] | 0.118 [0.072–0.130] |
| regulon: # TFs linked per feature, median (of 390) | 246 | 246 | 152–162 | 280 | 260 | 234 | 270 |
| motif: fraction with a link of \|ρ_within\| ≥ 0.1 | 0.91 | 0.94 | 0.48–0.51 | 1 | 1 | 1.00 | 1.00 |
| motif: max \|ρ_within\| median [IQR] | 0.185 [0.138–0.243] | 0.173 [0.130–0.225] | 0.098–0.102 [≈ 0.07–0.15] | 0.345 | 0.277 | 0.158 [0.125–0.272] | 0.209 [0.159–0.284] |
| motif: # motifs linked per feature, median (of 793) | 589 | 569 | 429–444 | 656 | 636 | 573 | 598 |
| share of features whose best motif is an AP-1-site motif | 0.48 | 0.45 | 0.40–0.42 | 1 | 1 | 0.44 | 0.75 |
| distinct best motifs / best regulons over features | 38 / 27 | 42 / 29 | 155–171 / 172–184 | – | – | 11 / 15 | 10 / 10 |

Permutation null: 95th percentile of max |ρ_within| over scores is 0.025 (regulons and motifs) for every dictionary.

* **Significance does not discriminate methods.** At n = 24,000 with strongly inter-correlated scores, every feature of
  every dictionary, including the random-direction controls, has a significant within-stratum chromatin link under both
  BH and the max-T permutation. "Fraction of features with ≥ 1 significant link" is saturated and uninformative.
* **Effect sizes rank methods as supervised > PCA ≈ ICA ≈ random controls > SAE**, i.e. the median SAE feature has a
  *weaker* chromatin link (median max |ρ| 0.06 regulon / 0.10 motif) than the median random direction (0.09–0.12 /
  0.16–0.21). This is expected for dense directions: the per-nucleus mean of any dense linear read-out picks up the
  dominant axes of variation of the residual stream (the top random feature has train AUROC 0.988 on Cano-Gamez),
  whereas most of the 2,048 SAE latents are gene/token-specific and carry little cell-state variance. The random
  controls are therefore not a null for this analysis; the permutation is.
* **Specificity is poor everywhere**: a linked feature is linked to a median of 39–72% of all regulons and 54–83% of
  all motifs. SAE features are linked to fewer scores, but that follows from their smaller effect sizes (same n), not
  from sharper annotations. A more favourable reading for SAEs is diversity: across the dictionary, SAE features have
  155–171 distinct best motifs (vs 38–42 for PCA/ICA), but 40–42% of SAE features still have an AP-1-site motif as
  their best link (PCA 48%, ICA 45%), and the second most common best motif is the bHLH E-box (NPAS2).
* The selected top-10 activation features of each SAE do stand out from the rest of the dictionary: median |ρ_within|
  with the AP-1 motif 0.24–0.28 vs 0.07 for all other SAE features (PCA 0.20 vs 0.14; ICA 0.22 vs 0.12; random 0.12
  vs 0.22).
* Depth adjustment (RNA and ATAC depth) lowers regulon links by ~20% (program/regulon gene-activity scores correlate
  with ATAC depth within strata: median |r| 0.26 / 0.10) and leaves motif links unchanged (median |r| 0.025).

Figures: `L7_method_summary_tf.png`, `L7_method_summary_motif.png`.

### C3. Cross-dataset transfer of the activation association

AUROC of the sign-adjusted top feature, resting (0 h, n = 6,000) vs each later timepoint (n = 6,000 each); in brackets
the range over the 4 donors at 15 h. z = mean activity relative to 0 h nuclei (0 h SD units).

| top feature | AUROC 2.5 h | 5 h | 15 h [donor range] | z 2.5 h / 5 h / 15 h | monotonic 0→15 h |
|---|---|---|---|---|---|
| PCA f7 | 0.94 | 0.96 | 0.95 [0.91–0.98] | 2.88 / 3.28 / 3.26 | no (plateau after 5 h) |
| ICA f119 | 0.78 | 0.85 | 0.89 [0.85–0.97] | 0.94 / 1.34 / 1.59 | yes (pooled; not in every donor) |
| SAE s0 f710 | 0.91 | 0.96 | 0.97 [0.95–0.99] | 1.71 / 1.99 / 2.01 | yes (pooled) |
| SAE s1 f1349 | 0.94 | 0.97 | 0.98 [0.96–0.99] | 1.55 / 1.69 / 1.67 | no (plateau) |
| SAE s2 f875 | 0.92 | 0.95 | 0.97 [0.95–0.99] | 1.81 / 2.09 / 2.56 | yes (all 4 donors) |
| SAE s3 f1161 | 0.96 | 0.97 | 0.94 [0.87–0.98] | 2.68 / 2.81 / 2.56 | no |
| SAE s4 f1289 | 0.92 | 0.96 | 0.97 [0.94–0.99] | 1.93 / 2.50 / 2.50 | yes (pooled, flat 5→15 h) |
| diff-means | 0.96 | 0.98 | 0.96 [0.91–0.99] | 3.39 / 3.76 / 3.53 | no |
| probe | 0.93 | 0.96 | 0.95 [0.91–0.97] | 2.62 / 2.96 / 2.84 | no |
| random f1 | 0.96 | 0.99 | 0.98 [0.96–0.99] | 4.13 / 4.68 / 3.83 | no |
| random_cov f1 | 0.89 | 0.87 | 0.71 [0.59–0.78] | 1.82 / 1.53 / 0.70 | no (declines after 2.5 h) |

The association transfers in the correct direction for every dictionary, to nuclei, another lab and a much earlier
time scale; most of the shift has happened by 2.5 h and the curve then plateaus (strictly monotonic in all four donors
only for SAE s2 f875). Over all selected top-10 features, median AUROC 15 h vs 0 h: SAE 0.90–0.97 (90–100% > 0.5), PCA
0.94 (80%), ICA 0.85 (80%), random 0.61 (70%), random_cov 0.82 (70%). The *best* random direction transfers as well as
the best learned feature (0.98), so C3 by itself does not separate learned from random directions either.
Figure: `L7_timecourse_top_features.png`.

### C4. Agreement of RNA-based (Cano-Gamez) and ATAC-based (Katko) program annotation

Per feature: Spearman over the 29 programs between the feature's program profile from `features.parquet` (ρ with
measured-expression program scores on Cano-Gamez train cells) and its ATAC program-accessibility profile on Katko.
Median over alive features; null = median over mismatched feature pairs of the same dictionary.

| | PCA (128) | ICA (128) | SAE (2,046–2,048, range of seeds) | diff-means (1) | probe (1) | random (16) | random_cov (16) |
|---|---|---|---|---|---|---|---|
| pooled `rho_*` vs pooled ATAC ρ | 0.09 | 0.17 | 0.05–0.06 | −0.22 | 0.02 | −0.03 | 0.41 |
| within-condition `rhoW_*` vs ATAC ρ_within | 0.17 | 0.15 | 0.05–0.07 | −0.20 | −0.10 | 0.03 | 0.38 |
| null (within) | −0.01 | 0.01 | −0.01–0.00 | – | – | −0.08 | −0.05 |
| fraction of features > 0 (within) | 0.66 | 0.66 | 0.54–0.57 | 0/1 | 0/1 | 0.63 | 0.75 |
| Wilcoxon signed-rank p vs 0 (within) | < 0.001 | < 0.001 | < 0.001 | – | – | 0.63 | 0.009 |
| decomposition: Cano-Gamez RNA vs Katko RNA profile (within) | 0.26 | 0.27 | 0.13–0.18 | 0.59 | 0.43 | 0.25 | 0.34 |
| decomposition: Katko RNA vs Katko ATAC profile (within) | 0.26 | 0.33 | 0.34–0.36 | 0.42 | 0.49 | 0.23 | 0.27 |

Agreement is positive on average but weak (median rank correlation 0.05–0.17 for the learned dictionaries; 54–66% of
features positive), and for the single diff-means/probe direction it is negative (n = 1 each, no test). The
decomposition shows that both steps lose information: the dataset shift (same modality, Cano-Gamez → Katko RNA: 0.13–0.27)
and the modality shift (same nuclei, RNA → ATAC program scores: 0.26–0.36).

### D. Independent cross-modal signature

`data/processed/independent/katko_atac_geneactivity_{15h,5h,2.5h}_vs_0h.csv` (17,745 genes; columns gene, logFC, padj,
source, + pval, logFC_sd_across_donors, n_donors, mean_log2cpm_*). Per donor set pseudobulk of ATAC gene-activity counts
over all non-spike-in nuclei (0 h: 5,874–12,654 nuclei per donor; later: 1,574–8,372), CPM, logFC = mean over the 4
donors of log2(CPM+1) differences, one-sample (paired) t-test across the 4 donors, BH. padj < 0.05: 5,123 (2.5 h),
4,236 (5 h), 8,079 (15 h) genes; with 4 donors the smallest attainable padj is ≈ 0.002–0.004, and effect sizes are small
(|logFC| > 0.5 and padj < 0.05: 1,175 / 1,339 / 2,469 genes). Markers at 15 h: IL2RA +0.61, CD69 +0.46, IL2 +0.90,
TNFRSF9 +1.29, KLF2 −1.88, TCF7 −0.46, SELL −0.48; but IL7R +0.33, MYC −0.15, NR4A1 −0.03. Agreement with the snRNA logFC
of the same experiment (`katko2026_timecourse…`, all CD4, spike-ins excluded; Spearman over 16,498 shared genes):
0.35 (2.5 h), 0.33 (5 h), **0.15 (15 h)**; among RNA-significant genes with |RNA logFC| > 1 the sign agrees for 79% /
75% / 57%. Use the 2.5 h and 5 h signatures with more confidence than the 15 h one, and expect a low ceiling when
scoring steering deltas against them.

## 3. Limitations

* **Proxy, not binding.** Regulon/program scores are averages of gene-body + 2 kb gene activity over literature target
  lists (CollecTRI is not T-cell-specific); they measure accessibility near putative targets, not TF occupancy or
  activity, are only weakly related to the RNA version of the same score (median within-stratum ρ 0.03), correlate
  with ATAC depth, and behave counter-intuitively for resting-state TFs (TCF7/LEF1 regulons open on activation).
  Motif deviations are closer to TF activity but cannot separate TFs sharing a motif (all AP-1/BATF/BACH/BNC2 matrices
  give the same number), ignore footprints, and use a simplified background sampler and an own, unvalidated scanner
  (sanity: AP-1 up, CTCF flat/down on activation).
* **Correlation, not regulation.** A feature tracking AP-1 accessibility means the two co-vary across nuclei, mostly
  along the activation axis; nothing here shows that the feature encodes AP-1 activity or that steering it would change
  chromatin. The model never sees ATAC.
* **One dominant axis.** Within-stratum links exist only in stimulated samples and are best explained by response
  heterogeneity; ~45% of all features have AP-1 as best motif. The analysis therefore mostly re-annotates "activation"
  and offers little feature-specific resolution; random directions pass every significance criterion.
* **Statistics.** Nuclei are treated as independent (pseudo-replication; only 4 donor sets), so q-values overstate
  evidence; effect sizes and the permutation null (0.025) are the quantities to read. SAE per-nucleus activity is a
  mean over ≤ 1,199 sampled tokens, whereas dictionaries were selected with 64 tokens per cell on Cano-Gamez.
* **Dataset caveats (data/README.md).** Katko files were rebuilt with our own QC: no doublet removal, no TSS-enrichment
  or nucleosome-signal filter (105k vs the authors' 66k nuclei); `donor` is the sample set, not a genotype; resting
  spike-in nuclei from a fifth donor are removed only by an inferred, expression-based flag, and any that remain inflate
  within-stratum RNA–ATAC correlations in stimulated samples; `cell_type` is low-confidence and was not used (only the
  continuous naive-minus-memory score, as a covariate check). Nuclei (intron-rich snRNA) vs whole cells in Cano-Gamez;
  0–15 h vs day 5 (the Cano-Gamez activation features are glycolysis/biosynthesis-loaded, not early-response genes).
  Union peaks were called per sample by Cell Ranger ARC and merged.
* Only layer 7 was run; one subsample (seed 0).

## 4. Files

`results/multiome/chromatin/` (scores, `score_sanity.csv`, `motif_meta.csv`, `signature_summary.json`),
`results/multiome/L7/` (`act_<dict>.npy`, `obs.parquet`, `links/<dict>.parquet` = tidy feature × score table with
rho, rho_within, rho_within_adj, p_within, q, q_adj; `features/<dict>.parquet`; `method_summary.csv`;
`top_feature_links.csv`; `top_feature_top_tfs.csv`; `top_feature_timecourse.csv`; `check_*.csv`),
`results/multiome/figs/`, `logs/multiome_*`.

## 5. Other models (Geneformer L8, TranscriptFormer L7, UCE L16)

The same analysis was run for the three other frozen models. Tables: `results/multiome/cross_model_summary.csv`
(44 rows = 4 models × 11 dictionaries; scGPT rows are read from the unchanged `results/multiome/L7/` outputs);
figure: `results/multiome/figs/cross_model_summary.{png,pdf}`. Run with
`bash scripts/slurm/multiome_run_model.sh MODEL RUN LAYER MAX_LEN BS`, then `scripts/07_multiome_cross_model.py`.

### 5.1 Methods deviations from the scGPT run

* **Same nuclei.** `07_multiome_extract.py --obs_from results/multiome/L7/obs.parquet` reuses the 24,000 scGPT nuclei
  (same `adata_idx`, same order, asserted against `obs_names`); 16 strata of 1,500. Chromatin stage B (regulon,
  program, motif scores) was **not recomputed**: link reads `results/multiome/chromatin/` for every model. Link: 200
  within-stratum permutations, same seed, same tests as §1.
* **Outputs** go to `results/multiome/<run>_L<layer>/` (figures `figs/<run>_L<layer>_*`). `--out_tag` was added to
  extract / link / checks / report (`--run` added to report); for `--run tcell_scgpt` the default is still `L<layer>`.
  SHA-256 of all 49 files in `results/multiome/L7/`, of `chromatin/` and of the `figs/L7_*` files is unchanged.
* **Tokenisation / gene tokens** (special tokens excluded from the token mean exactly as in `01_extract.py`):

| | scGPT L7 | Geneformer L8 | TranscriptFormer L7 | UCE L16 |
|---|---|---|---|---|
| dictionaries | `tcell_scgpt/L7_token` | `tcell_geneformer/L8_token` | `tcell_transcriptformer/L7_token` | `tcell_uce/L16_token` |
| `max_len`, batch | 1200, 48 | 2048, 32 | 2047, 16 | 1536 (ignored; sentence = 1,024 sampled genes), 48 |
| tokens excluded from the mean | `<cls>`, pad | `<cls>`, `<eos>`, pad | `[START]`, pad | CLS, chromosome open/close markers (`special_mask`), pad |
| gene tokens per nucleus, median (5–95%) | 1,199 (90% of nuclei at the cap, random subsample) | 1,732 (869–2,046); 32% at the cap (top-ranked 2,046 genes) | 1,743 (874–2,046); 32% at the cap (random subsample, seed 0 + `adata_idx`) | 1,024 for all (drawn **with replacement**, p ∝ log1p(count); seed 0 + `adata_idx`) |
| Katko var_names (23,659 symbols) in vocabulary | 21,958 (92.8%) | 17,468 (73.8%) | 17,703 (74.8%) | 17,621 (74.5%) |
| share of counts / detections of the 24,000 nuclei covered | 98.2% / 98.5% | 88.4% / 94.4% | 88.8% / 95.0% | 88.7% / 94.8% |
| alive features on Katko: PCA / ICA / SAE seeds / random / random_cov | 128 / 128 / 2,046–2,048 / 16 / 16 | 128 / 128 / 2,048 / 16 / 16 | 128 / 128 / **1,510–1,617** / 16 / 16 | 128 / 128 / 2,002–2,009 / 16 / 16 |

  (`extract_meta.json['frac_cells_truncated']` uses the scGPT definition `n_tokens ≥ max_len − 1` and is therefore 0 for
  Geneformer and meaningless for UCE; the row above is computed from `obs.parquet['n_tokens']`.)
* **Encoding check.** In-loop check (GPU encoder vs `Dictionary.encode`, first ≤ 4,096 tokens of the first batch): max
  abs diff ≤ 1.5e-5 for the linear dictionaries of all three models. For the SAEs that check reports exactly 0 because
  `Dictionary.encode` runs the same module object that the GPU encoder moved to the GPU (this also applies to the
  original scGPT check). An independent check was therefore added (`scripts/07_multiome_encode_check.py`,
  `results/multiome/encode_check.json`): a freshly loaded CPU `Dictionary` vs the GPU arithmetic on 4,096 stored
  Cano-Gamez token activations, all 4 models × 11 dictionaries: max abs diff ≤ 1e-4, except one latent of one token
  in 2 of 20 SAEs (scGPT s2, Geneformer s1; 2 of 8.4 M entries each) where a top-k tie at the k-th position is resolved
  differently on CPU and GPU.

### 5.2 Results (n = 24,000 nuclei, 16 strata, every model)

**C1 — top activation feature (first of `selection.json['top']`, sign-adjusted) vs motifs.** "AP-1-site" = the motif
family regex of `07_multiome_checks.py` (FOS/JUN/BATF/BACH/NFE2/MAF/BNC2/ATF3); "strict" = the name contains
BATF, FOS or JUN.

| | scGPT L7 | Geneformer L8 | TranscriptFormer L7 | UCE L16 |
|---|---|---|---|---|
| top features (of 11) whose most positive motif is AP-1-site (strict) | 10 (7) | 9 (7) | 9 (6) | 8 (4) |
| … whose strongest link by \|ρ\| is AP-1-site | 10 | 8 | 8 | 8 |
| ρ_within with the BATF MA1634.2 motif, range over the 11 (all BH q < 1e-14) | +0.14 … +0.35 | +0.05 … +0.30 | +0.09 … +0.26 | +0.08 … +0.26 |
| PCA / ICA | +0.31 / +0.19 | +0.07 / +0.06 | +0.24 / +0.17 | +0.26 / +0.09 |
| SAE s0–s4 | +0.14 … +0.31 | +0.12 … +0.30 | +0.16 … +0.26 | +0.08 … +0.24 |
| diff-means / probe | +0.35 / +0.28 | +0.10 / +0.12 | +0.13 / +0.26 | +0.26 / +0.13 |
| random / random_cov | +0.28 / +0.21 | +0.05 / +0.13 | +0.09 / +0.11 | +0.09 / +0.19 |
| exceptions (most positive motif) | SAE s4: NPAS2 | ICA: BCL11B; random: IRF4 | SAE s2: NPAS2; random: IRF9 | ICA: RUNX1; SAE s3: NPAS2; SAE s4: STAT1 |

  The AP-1 site is the most positive motif for the majority of top features in every model, and the most negative motifs
  are again Forkhead::ETS composites (FOXO1::ELK3, ERF::FOXO1, ERF::FOXI1) or GC-rich zinc-finger motifs (VEZF1, ZNF740,
  MAZ). The link is clearly weaker for **Geneformer's dense directions**: PCA, ICA, diff-means, probe and random have
  AP-1 ρ_within of only +0.05 to +0.12, and for PCA and ICA the strongest link by magnitude is a *negative* GC-rich
  motif (VEZF1 −0.08, ZNF740 −0.09), whereas four of the five Geneformer SAE top features reach +0.20 to +0.30. As in scGPT, the AP-1 link is absent or negative in resting nuclei and appears on stimulation
  (within-donor ρ, n = 6,000 per timepoint, 0 h / 2.5 h / 5 h / 15 h: Geneformer SAE s1 −0.15 / +0.30 / +0.31 / +0.42,
  Geneformer PCA −0.21 / +0.01 / +0.13 / +0.37; TranscriptFormer PCA −0.09 / +0.32 / +0.34 / +0.40; UCE PCA −0.16 /
  +0.43 / +0.40 / +0.39; exceptions with a 0 h link: TranscriptFormer ICA +0.31 at 0 h and −0.12 at 15 h, UCE ICA, UCE
  SAE s0). Regulon accessibility is again weak and unspecific (top regulons: RORC, TCF7, MYC, E2F1, SREBF1/2, ESR1,
  STAT5A; all |ρ_within| ≤ 0.15; the AP1 complex regulon is −0.04 to +0.08).

**C2 — per method.** Fractions are of alive features; null 95th percentile of max |ρ_within| is 0.025–0.026 for
every model and dictionary.

| | scGPT L7 | Geneformer L8 | TranscriptFormer L7 | UCE L16 |
|---|---|---|---|---|
| motif, ≥ 1 link BH q < 0.05: PCA / ICA / random / random_cov | 1.00 all | 1.00 all | 1.00 all | 1.00 all |
| … SAE (range of 5 seeds) | 1.00 | 1.00 | 0.98–0.99 | 1.00 |
| motif, max-T permutation BH q < 0.05: PCA / ICA / random / random_cov | 1.00 all | 1.00 all | 1.00 all | 1.00 all |
| … SAE | 1.00 | 1.00 | **0.83–0.85** | 0.96–0.98 |
| regulon, max-T q < 0.05: SAE (others 0.99–1.00) | 0.97–0.98 | 0.97–0.98 | **0.74–0.75** | 0.92–0.94 |
| motif, median max \|ρ_within\|: PCA / ICA | 0.185 / 0.173 | 0.109 / 0.125 | 0.163 / 0.149 | 0.119 / 0.122 |
| … SAE | 0.098–0.102 | 0.068–0.069 | 0.057–0.060 | 0.071–0.072 |
| … diff-means / probe (n = 1 each) | 0.345 / 0.277 | 0.101 / 0.120 | 0.132 / 0.262 | 0.256 / 0.134 |
| … random / random_cov | 0.158 / 0.209 | 0.123 / 0.129 | 0.147 / 0.134 | 0.151 / 0.221 |
| regulon, median max \|ρ_within\|: PCA / ICA | 0.101 / 0.097 | 0.099 / 0.088 | 0.090 / 0.078 | 0.069 / 0.066 |
| … SAE | 0.057–0.060 | 0.057–0.058 | 0.037 | 0.043–0.045 |
| … random / random_cov | 0.091 / 0.118 | 0.091 / 0.081 | 0.078 / 0.093 | 0.078 / 0.103 |
| specificity: share of 793 motifs linked per linked feature, median: PCA / ICA / SAE / random / random_cov | 0.74 / 0.72 / 0.54–0.56 / 0.72 / 0.75 | 0.60 / 0.62 / 0.40–0.41 / 0.67 / 0.64 | 0.70 / 0.67 / 0.31–0.32 / 0.64 / 0.67 | 0.64 / 0.60 / 0.42 / 0.69 / 0.78 |
| … of 390 regulons: PCA / ICA / SAE / random / random_cov | 0.63 / 0.63 / 0.39–0.42 / 0.60 / 0.69 | 0.63 / 0.59 / 0.37–0.38 / 0.59 / 0.54 | 0.61 / 0.56 / 0.17–0.19 / 0.53 / 0.64 | 0.49 / 0.47 / 0.24–0.25 / 0.57 / 0.66 |
| share of features whose best motif is AP-1-site: PCA / ICA / SAE / random / random_cov | 0.48 / 0.45 / 0.40–0.42 / 0.44 / 0.75 | 0.46 / 0.37 / 0.38–0.40 / 0.44 / 0.63 | 0.33 / 0.40 / 0.30–0.33 / 0.44 / 0.13 | 0.36 / 0.34 / 0.40–0.44 / 0.56 / 0.44 |
| selected top-10 vs other features, median \|ρ\| with AP-1: SAE | 0.24–0.28 vs 0.07 | 0.10–0.12 vs 0.04 | 0.13–0.18 vs 0.03 | 0.12–0.19 vs 0.05 |

**C3 — transfer AUROC 0 h vs 15 h (n = 6,000 vs 6,000) of the sign-adjusted top feature.**

| | scGPT L7 | Geneformer L8 | TranscriptFormer L7 | UCE L16 |
|---|---|---|---|---|
| PCA / ICA | 0.95 / 0.89 | 0.64 / 0.64 | 0.93 / 0.82 | 0.98 / 0.60 |
| SAE s0–s4 | 0.94–0.98 | 0.98, 0.98, 0.97, 0.98, **0.74** | 0.99, **0.80**, 0.97, 0.92, 0.97 | 0.96–1.00 |
| diff-means / probe | 0.96 / 0.95 | 0.70 / 0.79 | 0.87 / 0.99 | 0.99 / 0.99 |
| random / random_cov | 0.98 / 0.71 | 0.84 / 0.74 | 0.72 / 0.87 | 0.74 / 0.99 |

  All 44 top features transfer in the Cano-Gamez direction (AUROC > 0.5). Geneformer's supervised and PCA/ICA
  directions transfer poorly (0.64–0.79; donor range of PCA 0.51–0.82) while four of its SAE top features transfer at
  0.97–0.98. A random-family direction reaches 0.84–0.99 in every model.

**C4 — RNA (Cano-Gamez) vs ATAC (Katko) program-profile agreement**, median over alive features of the per-feature
Spearman over 29 programs, within-condition version; in brackets the mismatched-pair null; Wilcoxon signed-rank vs 0.

| | scGPT L7 | Geneformer L8 | TranscriptFormer L7 | UCE L16 |
|---|---|---|---|---|
| PCA (n = 128) | 0.17 [−0.01], p < 0.001 | **0.00 [0.03], p = 0.058** | 0.15 [0.01], p < 0.001 | 0.13 [−0.01], p < 0.001 |
| ICA (n = 128) | 0.15 [0.01], p < 0.001 | 0.11 [0.00], p < 0.001 | 0.10 [0.01], p < 0.001 | 0.10 [0.00], p = 0.004 |
| SAE (range of seeds; n = 1,496–2,048) | 0.05–0.07, p < 0.001 | 0.03–0.04, p < 0.001 | 0.04–0.05, p < 0.001 | 0.06–0.10, p < 0.001 |
| diff-means / probe (n = 1, no test) | −0.20 / −0.10 | −0.03 / +0.06 | −0.03 / +0.52 | −0.12 / +0.32 |
| random (n = 16) | 0.03, p = 0.63 | 0.20, p = 0.02 | −0.02, p = 0.78 | 0.09, p = 1.00 |
| random_cov (n = 16) | 0.38, p = 0.009 | −0.10, p = 0.19 | −0.05, p = 0.21 | 0.07, p = 1.00 |
| fraction of features > 0: PCA / ICA / SAE | 0.66 / 0.66 / 0.54–0.57 | 0.50 / 0.63 / 0.54–0.56 | 0.71 / 0.67 / 0.55–0.56 | 0.70 / 0.60 / 0.57–0.61 |

### 5.3 Does the scGPT conclusion hold?

* **AP-1 as the dominant chromatin link of activation features: yes, with weaker effect sizes.** The most positive
  motif of the top activation feature is an AP-1-site motif for 9/11 (Geneformer), 9/11 (TranscriptFormer) and 8/11
  (UCE) dictionaries (scGPT 10/11), and 30–48% of all PCA / ICA / SAE features have an AP-1-site motif as best link in every model.
  The effect is smaller outside scGPT (max ρ_within +0.26 to +0.30 vs +0.35) and is nearly absent for Geneformer's dense
  directions (+0.05 to +0.12).
* **Random directions pass the same tests: yes, in all four models.** Every random and random_cov direction (16 + 16
  per model) has ≥ 1 BH-significant motif and regulon link and passes the max-T permutation test (fraction 1.00). Their
  median max |ρ_within| (motif 0.12–0.22) equals or exceeds PCA/ICA (0.11–0.19) and is about twice the SAE value
  (0.06–0.10) in every model.
* **No separation of methods: holds.** The effect-size ordering dense ≈ random > SAE is reproduced in all models. Two
  qualifications: (i) "supervised > everything" is *not* reproduced — diff-means is at or below the random controls in
  Geneformer and TranscriptFormer, probe in Geneformer and UCE; (ii) the "≥ 1 significant link" criterion is no longer
  fully saturated for SAE features in TranscriptFormer (max-T: 83–85% motif, 74–75% regulon) and UCE (92–98%), i.e. SAE
  features fail more often than random directions, which is the opposite of a method-discriminating result.
  C3 and C4 do not separate learned from random directions either (a random-family direction transfers at
  0.84–0.99 in every model; C4 for random is not significant in 6 of 8 model × control cases but n = 16).

### 5.4 Limitations specific to the cross-model comparison

* **One layer per model, chosen elsewhere**, at different relative depths (e.g. UCE layer 16 of 33,
  scGPT layer 7 of 12); differences between models may be layer effects.
* **Inputs differ.** Vocabulary covers 93% of Katko genes for scGPT but 74–75% for the other three (88–89% of counts);
  token budgets differ (≤ 1,199 random genes; ≤ 2,046 top-ranked; ≤ 2,046 random; 1,024 sampled with replacement, so
  UCE's per-nucleus mean is expression-weighted and a single stochastic draw, seed 0).
* **Feature selection is noisy for the controls**: the "top" random direction is selected by Cano-Gamez AUROC and its
  sign flips between models (train AUROC 0.99 scGPT/TranscriptFormer, 0.06/0.05 Geneformer/UCE → sign −1).
* TranscriptFormer has 431–538 of 2,048 SAE latents per seed that are dead on Katko (non-zero in ≤ 0.1% of nuclei) and
  are excluded from all fractions.
* Single run per model (one subsample, one tokenisation seed, 200 permutations → smallest attainable p = 0.005); no
  between-model test was done; all caveats of §3 (pseudo-replication over 4 donor sets, proxy scores, one dominant
  activation axis) apply unchanged. diff-means and probe are n = 1 per model.

Files: `results/multiome/{tcell_geneformer_L8,tcell_transcriptformer_L7,tcell_uce_L16}/` (same layout as `L7/`),
`results/multiome/cross_model_summary.csv`, `results/multiome/encode_check.json`,
`results/multiome/figs/{cross_model_summary,<run>_L<layer>_*}.{png,pdf}`, `logs/mo_*`.

## 6. 10x PBMC multiome (second, independent multiome dataset)

The proposal named the 10x Genomics PBMC multiome; it had been prepared (`D.load_multiome()`) but not analysed.
This section runs the same annotation on it for scGPT layer 7. The dataset has cell-type structure (one healthy
donor, unstimulated, 15 marker-based cell types) and no activation, so the questions are about lineage.

### 6.1 Methods actually used

| step | script | what was done |
|---|---|---|
| A | `scripts/07_multiome_pbmc10x.py` (GPU) | frozen scGPT over **all 11,139 cells** (RNA only; 19,315 of 26,309 genes in vocabulary = 97.4 % of counts; max 1,200 tokens, 93 % of cells truncated to that length); per-cell feature activity = mean token encoding, for two dictionary sets: `tcell_scgpt` (fit on Cano-Gamez CD4 T cells) and `pbmc_scgpt` (fit on Kang PBMC, 8 cell types) → `results/multiome/pbmc10x_<run>_L7/` |
| B | `scripts/07_multiome_pbmc10x_link.py` (CPU) | ATAC-only scores from `atac.obsm['gene_activity']` (normalise to 1e4, log1p): **lineage** — gene activity of lineage TFs (SPI1, CEBPA, CEBPB; PAX5, EBF1; TBX21, EOMES; TCF7, LEF1, GATA3) and markers (CD14, LYZ, CSF1R; MS4A1, CD79A, CD19; NKG7, GNLY, KLRD1; CD3E, CD3D, IL7R) plus per-lineage composites (mean z of the genes), 30 scores; **tf** — CollecTRI regulon accessibility, 385 TFs; **chip** — ChIP-seq target accessibility, 19 TFs (`docs/chipseq_annotation.md`); **program** — 29 programs. Scores saved in `results/multiome/pbmc10x_chromatin/` |
| C | same script, `scripts/multiome_linklib.py` | Spearman pooled; within cell type (13 fine cell-type strata; Plasma and Platelet/HSPC, 44 cells, dropped → **11,095 cells**); within + RNA / ATAC depth partialled out; BH over features × scores per kind; max-T permutation (200 shuffles of ATAC rows inside cell types). Same statistics as `07_multiome_link.py` |

No motif deviations (no fragments file / motif scan for this dataset). Random-direction nulls: the fitted `random` /
`random_cov` dictionaries (16 directions each) and, computed from the stored mean residual, 256 isotropic random
directions and 256 drawn from the covariance of this dataset's mean residuals. The isotropic and the fitted `random`
directions are the same for both dictionary sets (same seed, same model activations), so those null columns are
identical in the two rows of the figure.

Sanity of the ATAC side: the lineage-TF composites separate their lineage one-vs-rest with AUROC 0.96 (B), 0.89 (T),
0.79 (monocyte), 0.70 (NK); single genes are weaker (PAX5 0.92, EBF1 0.91, LEF1 0.80, GATA3 0.78, CEBPA 0.72, SPI1
0.66, TBX21 0.66, CEBPB 0.63, EOMES 0.58; CD14 gene activity is uninformative, 0.54).

### 6.2 (i) Do lineage features link to the chromatin of the expected lineage?

For each dictionary and lineage: the feature with the best one-vs-rest RNA AUROC, and its correlation (sign-adjusted)
with the lineage-TF accessibility composite (`lineage_features.csv`).

| | lineage | best RNA AUROC | pooled ρ with own lineage-TF accessibility | own lineage is its best-matching composite | rank of that feature among all features by \|pooled ρ\| | ρ within cell type (q < 0.05?) | ρ within the lineage's own cells (p < 0.05?) |
|---|---|---|---|---|---|---|---|
| PBMC dict., PCA | Monocyte | 0.990 | 0.46 | yes | 1 / 128 | 0.044 (yes) | 0.117 (yes) |
| | B | 0.994 | 0.21 | no | 11 / 128 | 0.031 (yes) | 0.176 (yes) |
| | NK | 0.973 | 0.27 | yes | 29 / 128 | −0.051 (no) | 0.001 (no) |
| | T | 0.968 | 0.62 | yes | 3 / 128 | −0.006 (no) | −0.004 (no) |
| PBMC dict., ICA | Monocyte | 0.989 | 0.46 | yes | 1 / 128 | 0.030 (yes) | 0.041 (yes) |
| | B | 1.000 | 0.19 | no | 7 / 128 | −0.005 (no) | 0.044 (no) |
| | NK | 0.996 | 0.36 | no | 2 / 128 | 0.063 (yes) | 0.044 (no) |
| | T | 0.949 | 0.66 | yes | 2 / 128 | 0.136 (yes) | 0.042 (yes) |
| PBMC dict., SAE (mean of 5 seeds) | Monocyte | 0.996 | 0.44 | 5 / 5 | median 13 / 2,046 | 0.030 (4 / 5) | 0.037 (3 / 5) |
| | B | 1.000 | 0.22 | 1 / 5 | 14 | 0.020 (2 / 5) | 0.111 (5 / 5) |
| | NK | 0.997 | 0.21 | 2 / 5 | 79 | 0.064 (4 / 5) | 0.041 (0 / 5) |
| | T | 0.986 | 0.65 | 5 / 5 | 4 | 0.131 (5 / 5) | 0.033 (3 / 5) |
| T-cell dict., PCA / ICA | Monocyte | 0.990 / 0.990 | 0.44 / 0.47 | yes / yes | 4 / 1 | 0.033 / 0.033 (yes) | 0.042 / 0.084 (yes) |
| | T | 0.952 / 0.963 | 0.64 / 0.67 | yes / yes | 2 / 1 | 0.110 / 0.145 (yes) | 0.044 / 0.093 (yes) |
| T-cell dict., SAE (5 seeds) | Monocyte | 0.997 | 0.42 | 5 / 5 | median 43 / 2,048 | 0.030 (4 / 5) | 0.046 (2 / 5) |
| | T | 0.989 | 0.65 | 5 / 5 | 7 | 0.087 (4 / 5) | 0.021 (2 / 5) |
| **random, fitted (best of 16)** | Monocyte | 0.969 | 0.45 | yes | 1 / 16 | 0.061 (yes) | 0.123 (yes) |
| | B | 0.921 | 0.12 | no | 5 / 16 | −0.026 (no) | −0.060 (no) |
| | NK | 0.824 | 0.33 | no | 2 / 16 | 0.028 (yes) | −0.016 (no) |
| | T | 0.927 | 0.60 | yes | 1 / 16 | 0.124 (yes) | 0.063 (yes) |
| **random ×256, residual covariance** | Monocyte | 0.998 | 0.43 | yes | 122 / 256 | 0.059 (yes) | 0.093 (yes) |
| | B | 0.999 | 0.23 | no | 8 / 256 | 0.050 (yes) | 0.042 (no) |
| | NK | 0.976 | 0.37 | yes | 11 / 256 | 0.078 (yes) | −0.040 (no) |
| | T | 0.995 | 0.71 | yes | 2 / 256 | 0.175 (yes) | 0.122 (yes) |

* **Across cell types: yes.** The feature most associated with monocytes by RNA is also among the features best
  correlated with SPI1 / CEBP accessibility (pooled ρ 0.42–0.47; rank 1 of 128 for PCA and ICA of the PBMC
  dictionaries and for ICA of the T-cell dictionaries), and the T-lineage feature with TCF7 / LEF1 / GATA3
  accessibility (ρ 0.62–0.67, rank 1–3). Across all features of a dictionary, lineage AUROC and pooled ρ with the
  lineage composite correlate at Spearman 0.92–0.99 for monocyte, B and T (0.36–0.43 for NK, whose TBX21 / EOMES
  composite is the weakest ATAC score). The B-lineage feature correlates only 0.19–0.23 with PAX5 / EBF1
  accessibility and its best-matching composite is usually not B (B cells are 8 % of cells; rank-based pooled ρ is
  capped by class size).
* This is expected and weak evidence: cell type determines both RNA-derived features and chromatin, so any
  cell-type-separating direction passes. **Random directions do**: a single random direction among 256 separates
  monocytes with AUROC 0.995–0.998 and has pooled ρ 0.41–0.43 with SPI1 / CEBP accessibility; the best of only 16
  fitted random directions reaches AUROC 0.97 / ρ 0.45.
* **Within cell type: small and not specific to learned features.** Within-cell-type ρ between the lineage feature and
  its lineage-TF accessibility is 0.03–0.04 for monocytes and up to 0.11–0.15 for T (positive and BH-significant in most
  but not all cases; PCA of the PBMC dictionaries fails for T and NK). The random-direction rows have the same or larger
  values (monocyte 0.05–0.06, T 0.08–0.18).
* The T-cell dictionaries (never fit on non-T cells) give the same lineage picture as the PBMC dictionaries.

### 6.3 (ii) Per method, with random directions as the null

`method_summary.csv` in each output directory; figure `results/report/figs/multiome_pbmc10x_summary.{png,pdf}`.
Values: PBMC dictionaries (T-cell dictionaries in brackets); SAE = mean of 5 seeds.

| | PCA | ICA | SAE | random fitted / random_cov (16 each) | random ×256 iso | random ×256 cov |
|---|---|---|---|---|---|---|
| lineage: features with ≥ 1 BH-significant link | 1.00 (1.00) | 1.00 (0.99) | 0.96 (0.97) | 1.00 / 1.00 | 1.00 | 1.00 |
| lineage: max-T permutation p < 0.05 | 0.99 (0.99) | 0.98 (0.98) | 0.86 (0.89) | 1.00 / 1.00 | 1.00 | 1.00 |
| lineage: median max \|ρ within\| (null 95 %: 0.030) | 0.098 (0.088) | 0.094 (0.109) | 0.056 (0.059) | 0.084 / 0.106 (0.148) | 0.086 | 0.117 |
| regulons: ≥ 1 significant link | 1.00 (1.00) | 1.00 (1.00) | 1.00 (1.00) | 1.00 / 1.00 | 1.00 | 1.00 |
| regulons: max-T p < 0.05 | 1.00 (1.00) | 1.00 (0.98) | 0.86 (0.88) | 1.00 / 1.00 | 1.00 | 1.00 |
| regulons: median max \|ρ within\| (null 0.036) | 0.079 (0.076) | 0.074 (0.080) | 0.053 (0.054) | 0.083 / 0.078 (0.091) | 0.076 | 0.095 |
| regulons: median number linked (of 385) | 126 (123) | 114 (146) | 48 (53) | 142 / 122 (152) | 119 | 190 |
| ChIP-seq targets: ≥ 1 significant link | 1.00 (1.00) | 0.99 (0.99) | 0.91 (0.94) | 1.00 / 1.00 | 1.00 | 1.00 |
| ChIP-seq targets: max-T p < 0.05 | 0.98 (1.00) | 0.99 (0.98) | 0.82 (0.84) | 1.00 / 1.00 | 0.98 | 0.99 |
| ChIP-seq targets: median max \|ρ within\| (null 0.028) | 0.069 (0.069) | 0.065 (0.070) | 0.043 (0.044) | 0.059 / 0.068 (0.082) | 0.063 | 0.079 |
| programs: median max \|ρ within\| (null 0.030) | 0.100 (0.099) | 0.089 (0.100) | 0.061 (0.062) | 0.105 / 0.097 (0.109) | 0.090 | 0.116 |
| depth-adjusted, regulons: ≥ 1 significant link | 1.00 | 1.00 | 1.00 | 1.00 / 1.00 | 1.00 | 1.00 |
| depth-adjusted, regulons: median max \|ρ\| | 0.069 (0.065) | 0.063 (0.066) | 0.047 (0.048) | 0.075 / 0.061 (0.072) | 0.067 | 0.087 |

(For `random_cov` the bracket is the T-cell-dictionary version; the fitted isotropic `random` and both ×256 nulls
are identical for the two dictionary sets.)

**The "random directions pass too" conclusion replicates** on this independent dataset, with a different biological
axis (cell type instead of activation) and with dictionaries fit on either dataset: 98–100 % of random directions have
a significant within-cell-type chromatin link in every score family; their effect sizes equal those of PCA / ICA
features and exceed SAE features (median max |ρ| ≈ 0.06–0.12 vs 0.04–0.06); links are unspecific (a typical dense or
random direction is linked to ~120–190 of 385 regulons). SAE features are again the weakest and least often linked
(82–89 % by max-T), consistent with sparse features carrying less cell-level variance. Chromatin links therefore do
not rank the methods and do not distinguish learned features from chance directions here either.

### 6.4 Limitations

* One donor, one sample; cell types are marker-based Leiden labels, not doublet-filtered (see `data/README.md` §3a),
  and they are the strata, so residual within-label heterogeneity (subtypes, doublets) can produce "within-cell-type"
  correlations; depth adjustment changes the picture little.
* Gene activity is peak counts over gene body + 2 kb; single-gene activity is sparse (CD14 is uninformative) and no
  motif-level read-out was computed.
* 93 % of cells exceed the 1,200-token limit, so activity is a mean over a random subset of each cell's genes.
* ChIP-seq target sets carry the caveats of `docs/chipseq_annotation.md` (other cell types, binding ≠ regulation).
* The 16-direction fitted random dictionaries are small; the 256-direction nulls were added for that reason. The
  lineage-best "random" rows in 6.2 are a best-of-K selection, like the learned-feature rows.
* Layer 7 only, scGPT only.

Files: `scripts/07_multiome_pbmc10x.py`, `scripts/07_multiome_pbmc10x_link.py`, `scripts/multiome_linklib.py`;
`results/multiome/pbmc10x_{tcell_scgpt,pbmc_scgpt}_L7/` (`act_*.npy`, `cell_resid.npy`, `obs.parquet`,
`method_summary.csv`, `lineage_features.csv`, `lineage_across_features.csv`, `features/`, `link_meta.json`),
`results/multiome/pbmc10x_chromatin/`. Reproduce:
```
for r in tcell_scgpt pbmc_scgpt; do sbatch --job-name=cs_p10x scripts/slurm/gpu.sbatch scripts/07_multiome_pbmc10x.py --run $r; done
sbatch --job-name=cs_p10x_link scripts/slurm/cpu.sbatch scripts/07_multiome_pbmc10x_link.py
```

### 6.5 Other models (Geneformer L8, TranscriptFormer L7, UCE L16)

The 10x PBMC analysis was repeated with the three other frozen models. **No PBMC-trained dictionaries exist for these
models**, so only the `tcell_<model>` dictionaries (fit on Cano-Gamez CD4 T cells, which contain no monocytes, B or NK
cells) were used; the scGPT reference is therefore the T-cell-dictionary row of 6.2 / 6.3. Table:
`results/multiome/pbmc10x_cross_model_summary.csv` (30 rows = 5 dictionary sets × 6 method groups); figure:
`results/report/figs/multiome_pbmc10x_cross_model.{png,pdf}`; outputs `results/multiome/pbmc10x_<run>_L<layer>/`.

**Methods.** Same 11,139 cells extracted, same 11,095 cells / 13 cell-type strata linked, same ATAC scores (the link
script recomputes them and asserts equality with the stored `pbmc10x_chromatin/scores.npy`: max abs diff 0; nothing in
that directory or in the scGPT output directories was rewritten — SHA-256 of all pre-existing files unchanged), 200
permutations. `07_multiome_pbmc10x.py` now excludes special tokens exactly as `07_multiome_extract.py` (no-op for
scGPT); `07_multiome_pbmc10x_link.py` accepts `--runs <run>:<layer>,…` and `--no_fig`. With the scGPT defaults the
modified link script reproduces the existing scGPT tables, features and figure byte-for-byte.

| | scGPT L7 | Geneformer L8 | TranscriptFormer L7 | UCE L16 |
|---|---|---|---|---|
| settings | `max_len` 1200, bs 48 | 2048, bs 32 | 2047, bs 16 | bs 64 (sentence = 1,024 genes sampled with replacement) |
| genes in vocabulary (of 26,309) / share of counts | 19,315 / 97.4 % | 16,049 / 90.3 % | 16,601 / 91.5 % | 16,409 / 91.1 % |
| gene tokens per cell, median (5–95 %); at the cap | 1,199 (1,126–1,199); 93 % | 1,705 (1,081–2,046); 29 % | 1,730 (1,098–2,046); 31 % | 1,024 for all |
| alive SAE latents per seed (of 2,048) | 2,048 | 2,048 | 1,562–1,663 | 1,987–2,008 |

**(i) Lineage features vs lineage-TF accessibility** (feature with the best one-vs-rest RNA AUROC per dictionary; SAE =
mean of 5 seeds, in brackets the number of seeds; "within" = within cell type, positive and BH q < 0.05; "own" = within
the lineage's own cells, positive and p < 0.05):

| | lineage | | best RNA AUROC | pooled ρ with own lineage-TF accessibility | own lineage is best composite | ρ within cell type (sig.) | ρ within own-lineage cells (sig.) |
|---|---|---|---|---|---|---|---|
| scGPT (T-cell dict.) | Monocyte | PCA / ICA / SAE | 0.990 / 0.990 / 0.997 | 0.44 / 0.47 / 0.42 | yes / yes / 5 of 5 | 0.033 / 0.033 / 0.030 (yes / yes / 4) | 0.042 / 0.084 / 0.046 (yes / yes / 2) |
| | T | | 0.952 / 0.963 / 0.989 | 0.64 / 0.67 / 0.65 | yes / yes / 5 | 0.110 / 0.145 / 0.087 (yes / yes / 4) | 0.044 / 0.093 / 0.021 (yes / yes / 2) |
| Geneformer | Monocyte | PCA / ICA / SAE | 0.985 / 0.983 / 0.949 | 0.45 / 0.41 / 0.43 | yes / yes / 5 | 0.035 / 0.015 / 0.027 (yes / no / 3) | 0.058 / 0.093 / 0.026 (yes / yes / 2) |
| | T | | 0.933 / 0.967 / 0.985 | 0.56 / 0.65 / 0.65 | yes / yes / 5 | **−0.066** / 0.062 / 0.041 (no / yes / 2) | −0.009 / 0.027 / −0.001 (no / yes / 0) |
| | Monocyte / T | random ×256 iso; residual cov. | 0.979, 0.994 / 0.967, 0.988 | 0.42, 0.45 / 0.62, 0.69 | yes | 0.029, 0.064 / 0.046, 0.140 (all yes) | |
| TranscriptFormer | Monocyte | PCA / ICA / SAE | 0.973 / 0.973 / 0.986 | 0.40 / 0.45 / 0.45 | yes / yes / 5 | 0.036 / 0.059 / 0.034 (yes / yes / 3) | 0.030 / 0.109 / 0.047 (no / yes / 3) |
| | T | | 0.962 / 0.996 / 0.987 | 0.56 / 0.60 / 0.63 | yes / yes / 5 | 0.008 / 0.017 / 0.061 (no / no / 5) | 0.043 / 0.042 / 0.051 (yes / yes / 5) |
| | Monocyte / T | random ×256 iso; residual cov. | 0.987, 0.997 / 0.965, 0.998 | 0.44, 0.47 / 0.62, 0.68 | yes | 0.056, 0.044 / 0.044, 0.081 (all yes) | |
| UCE | Monocyte | PCA / ICA / SAE | 0.910 / 0.928 / 0.961 | 0.37 / 0.41 / 0.43 | yes / yes / 5 | 0.029 / 0.036 / 0.048 (yes / yes / 5) | 0.064 / 0.043 / 0.073 (yes / yes / 5) |
| | T | | 0.848 / 0.860 / 0.924 | 0.46 / 0.55 / 0.57 | yes / yes / 5 | 0.027 / 0.117 / 0.022 (yes / yes / 2) | 0.052 / 0.059 / 0.006 (yes / yes / 1) |
| | Monocyte / T | random ×256 iso; residual cov. | 0.911, 0.994 / 0.837, 0.965 | 0.36, 0.42 / 0.47, 0.63 | yes | 0.017, 0.039 / 0.062, 0.085 (no, yes / yes, yes) | |

* **Across cell types: reproduced in all three models.** The monocyte-associated feature correlates 0.37–0.45 with
  SPI1 / CEBP accessibility and the T-lineage feature 0.46–0.65 with TCF7 / LEF1 / GATA3 accessibility (scGPT 0.42–0.47
  and 0.64–0.67); the own-lineage composite is the best-matching one for every PCA, ICA and SAE dictionary; the feature
  ranks 1–8 of 128 (PCA / ICA) and median 1–7 of 1,562–2,048 (SAE) by |pooled ρ|. Across all features of a dictionary, lineage
  AUROC and pooled ρ correlate at Spearman 0.96–1.00 (monocyte) and 0.84–0.99 (T). UCE separates the lineages least well
  with these T-cell dictionaries (AUROC 0.85–0.96) and has the lowest ρ.
* **Random directions do the same.** The best of 256 covariance-matched random directions reaches AUROC 0.97–1.00 and
  pooled ρ 0.42–0.47 (monocyte) / 0.63–0.69 (T) in every model — equal to or above every learned dictionary; the best
  isotropic direction is within 0.03 of, or above, PCA in every model.
* **Within cell type: small, inconsistent, not specific.** ρ is 0.015–0.059 for monocytes and −0.066 to 0.117 for T. It
  is positive and significant for monocytes in 5 of 6 PCA / ICA dictionaries (not Geneformer ICA) and 11 of 15 SAE seeds,
  but for the T lineage it fails for Geneformer PCA (significantly negative, −0.066), TranscriptFormer PCA and ICA (0.008, 0.017, n.s.) and 6 of 15 SAE seeds, and is
  weaker than in scGPT (0.09–0.15) everywhere except UCE ICA (0.117). Covariance-matched random directions give
  0.04–0.06 (monocyte) and 0.08–0.14 (T), i.e. at least as much.

**(ii) Per method** (alive features; SAE = mean of 5 seeds; random fitted = mean of `random` and `random_cov`, 16 each):

| | | PCA | ICA | SAE | random fitted | random ×256 iso | random ×256 cov |
|---|---|---|---|---|---|---|---|
| lineage: max-T permutation p < 0.05 | scGPT | 0.99 | 0.98 | 0.89 | 1.00 | 1.00 | 1.00 |
| | Geneformer | 0.97 | 0.97 | 0.86 | 1.00 | 0.98 | 1.00 |
| | TranscriptFormer | 0.98 | 0.95 | **0.60** | 1.00 | 0.99 | 1.00 |
| | UCE | 0.97 | 0.92 | **0.66** | 0.97 | 0.95 | 1.00 |
| lineage: ≥ 1 BH-significant link | scGPT | 1.00 | 0.99 | 0.97 | 1.00 | 1.00 | 1.00 |
| | Geneformer | 0.99 | 1.00 | 0.96 | 1.00 | 1.00 | 1.00 |
| | TranscriptFormer | 0.99 | 0.98 | 0.71 | 1.00 | 1.00 | 1.00 |
| | UCE | 1.00 | 0.99 | 0.80 | 1.00 | 0.99 | 1.00 |
| lineage: median max \|ρ within\| (null 95 %: 0.030) | scGPT | 0.088 | 0.109 | 0.059 | 0.116 | 0.086 | 0.117 |
| | Geneformer | 0.102 | 0.094 | 0.065 | 0.113 | 0.104 | 0.156 |
| | TranscriptFormer | 0.076 | 0.077 | 0.035 | 0.097 | 0.081 | 0.145 |
| | UCE | 0.063 | 0.066 | 0.037 | 0.066 | 0.066 | 0.123 |
| regulons: max-T p < 0.05 | scGPT | 1.00 | 0.98 | 0.88 | 1.00 | 1.00 | 1.00 |
| | Geneformer | 0.99 | 0.99 | 0.80 | 1.00 | 0.99 | 1.00 |
| | TranscriptFormer | 1.00 | 0.95 | 0.57 | 1.00 | 0.99 | 1.00 |
| | UCE | 0.99 | 0.95 | 0.62 | 1.00 | 0.97 | 1.00 |
| regulons: median max \|ρ within\| (null 0.036) | scGPT | 0.076 | 0.080 | 0.054 | 0.087 | 0.076 | 0.095 |
| | Geneformer | 0.068 | 0.062 | 0.047 | 0.071 | 0.071 | 0.085 |
| | TranscriptFormer | 0.071 | 0.068 | 0.038 | 0.081 | 0.073 | 0.105 |
| | UCE | 0.064 | 0.062 | 0.040 | 0.065 | 0.059 | 0.099 |
| regulons: median number linked (of 385) | scGPT | 123 | 146 | 53 | 147 | 119 | 190 |
| | Geneformer | 111 | 96 | 35 | 123 | 119 | 174 |
| | TranscriptFormer | 95 | 109 | 17 | 135 | 114 | 209 |
| | UCE | 78 | 88 | 13 | 93 | 67 | 189 |
| ChIP-seq targets: max-T p < 0.05 | scGPT | 1.00 | 0.98 | 0.84 | 1.00 | 0.98 | 0.99 |
| | Geneformer | 0.97 | 0.97 | 0.76 | 1.00 | 0.97 | 1.00 |
| | TranscriptFormer | 1.00 | 0.95 | 0.54 | 1.00 | 0.97 | 1.00 |
| | UCE | 0.91 | 0.94 | 0.56 | 0.97 | 0.91 | 0.99 |
| ChIP-seq targets: median max \|ρ within\| (null 0.028) | scGPT | 0.069 | 0.070 | 0.044 | 0.070 | 0.063 | 0.079 |
| | Geneformer | 0.067 | 0.056 | 0.039 | 0.060 | 0.062 | 0.097 |
| | TranscriptFormer | 0.054 | 0.053 | 0.029 | 0.069 | 0.060 | 0.091 |
| | UCE | 0.052 | 0.050 | 0.030 | 0.057 | 0.047 | 0.071 |
| depth-adjusted, regulons: median max \|ρ\| | scGPT | 0.065 | 0.066 | 0.048 | 0.074 | 0.067 | 0.087 |
| | Geneformer | 0.051 | 0.052 | 0.037 | 0.053 | 0.053 | 0.066 |
| | TranscriptFormer | 0.065 | 0.063 | 0.037 | 0.068 | 0.066 | 0.103 |
| | UCE | 0.060 | 0.057 | 0.038 | 0.063 | 0.056 | 0.091 |

**Does the scGPT conclusion hold?** Yes, in all three models. (a) Random directions pass: 91–100 % of random
directions have a within-cell-type chromatin link by the permutation test in every score family (lowest: UCE isotropic,
ChIP targets 0.91, lineage 0.95), and their median effect size equals PCA / ICA (isotropic) or exceeds every learned
dictionary (covariance-matched: 0.12–0.16 vs ≤ 0.10 for lineage scores). (b) The ordering dense ≈ random > SAE is
reproduced. (c) What differs is how far SAE features fall behind: only 60 % (TranscriptFormer) and 66 % (UCE) of alive
SAE latents pass the lineage permutation test (scGPT 89 %, Geneformer 86 %), with a median max |ρ| (0.035–0.037) close to
the permutation null's 95th percentile (0.030). Chromatin links therefore again label lineage structure but neither
rank the methods in favour of learned features nor distinguish them from chance directions.

**Limitations specific to this extension.** Dictionaries were fit on CD4 T cells only (no PBMC-trained dictionaries for
these models), so monocyte / B / NK "features" are out-of-distribution read-outs; one layer per model; vocabulary
coverage is 90–92 % of counts vs 97 % for scGPT; token budgets differ and UCE's activity is a mean over one stochastic
1,024-gene sample; TranscriptFormer has 385–486 dead SAE latents per seed on this dataset (excluded); B and NK rows are
in `lineage_features.csv` but not tabulated here; no between-model test was done; all limitations of 6.4 apply.

Reproduce:
```
sbatch --job-name=cx_p10x scripts/slurm/gpu.sbatch scripts/07_multiome_pbmc10x.py --model geneformer --run tcell_geneformer --layer 8 --max_len 2048 --bs 32
sbatch --job-name=cx_p10x scripts/slurm/gpu.sbatch scripts/07_multiome_pbmc10x.py --model transcriptformer --run tcell_transcriptformer --layer 7 --max_len 2047 --bs 16
sbatch --job-name=cx_p10x scripts/slurm/gpu.sbatch scripts/07_multiome_pbmc10x.py --model uce --run tcell_uce --layer 16 --bs 64
sbatch --job-name=cx_p10x_link scripts/slurm/cpu.sbatch scripts/07_multiome_pbmc10x_link.py --runs tcell_geneformer:8,tcell_transcriptformer:7,tcell_uce:16 --no_fig
PYTHONPATH=src python scripts/14_cross_model_chipseq_multiome.py
```
