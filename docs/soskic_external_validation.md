# External validation with the 106-donor (Soskic 2022) dictionaries and directions

The external-validation analyses of REPORT §5.12 (Schmidt CRISPR), §5.18 (ChIP-seq A2–A4) and §5.6 / §5.18 (Katko and
10x PBMC multiome) had only been run with dictionaries and steering directions learned on the four-donor Cano-Gamez
data (run `tcell_scgpt`). Here they are repeated, unchanged, with the scGPT run `soskic5d_scgpt` (Soskic 2022, resting
vs 5-day anti-CD3/CD28): dictionaries, diff-of-means and probe fit on **63 train donors**, α chosen on **21 validation
donors**, steering read out on **22 test donors** (and the reverse fold where the script is two-fold).

Every number below is in `results/report/soskic5d_external_validation_summary.csv` (1,056 rows: analysis, metric,
four-donor value, 106-donor value, note), written by `scripts/16_soskic_external_summary.py`. "4d" = four-donor
Cano-Gamez run, "106d" = Soskic run.

**Verdicts**

| analysis family | does the four-donor conclusion replicate? |
|---|---|
| CRISPR (Schmidt) | **Partly.** Measured reference, diff-of-means, PCA top-10 and the probe's negative sign replicate at layers 7 / 9. **SAE rows do not** (SAE top-10 ρ ≈ 0 at layers 7 and 9). Single-feature rows are not stable. Layer 5 shows nothing on either dataset. |
| ChIP-seq A2 (annotation) | **Conclusion yes** (ChIP labels do not separate learned from random directions; controls never enriched; ChIP enrichment does not predict steering, 0 of 9 tests significant). **The TF pattern only partly**: fewer features are linked, and the resting-side factor is FOXO1 rather than TCF7. |
| ChIP-seq A3 (steering vs targets) | **Yes for diff-of-means and PCA top-10** (NF-κB / NFATC2 targets up, TCF7 targets down; measured reference flat; random flat). **No for ICA top-10 and SAE top-10**, which do not raise NF-κB / NFAT targets here. |
| ChIP-seq A4 (Katko accessibility) | **Yes**, numerically almost identical. |
| Katko multiome | **Yes.** |
| 10x PBMC multiome | **Yes.** |

## 1. CRISPR: Schmidt 2022 Perturb-seq and screens

`scripts/11_external_validation.py --run soskic5d_scgpt --dataset soskic5d --layer {5,7,9}`. Fold A only, as in the
original (α on validation donors, change measured on test donors: 2,500 resting and 2,000 activated test-donor cells).
10,317 panel genes in common with the Perturb-seq profiles (4d: 11,385); 71 targets. Statistic: Spearman, across the
71 targets, between the similarity of each Perturb-seq signature to the steering-induced change and the target's
CRISPRa screen score; two-sided Spearman p, uncorrected. SAE / random rows: mean over 5 seeds / 6 draws, with the
range in brackets.

Layer 9 (the layer of REPORT §5.12), IL-2 / IFN-γ / TNF-α:

| direction | 4d | 106d |
|---|---|---|
| measured activation signature | 0.36 / 0.48 / 0.40 (p ≤ 0.002) | 0.33 / 0.47 / 0.38 (p ≤ 0.004) |
| diff-of-means | 0.30 / 0.32 / 0.29 (p 0.012 / 0.006 / 0.013) | 0.25 / 0.21 / 0.20 (p 0.038 / 0.077 / 0.10) |
| PCA top-10 | 0.25 / 0.24 / 0.20 (p 0.035 / 0.040 / 0.09) | 0.30 / 0.35 / 0.31 (p 0.010 / 0.003 / 0.009) |
| ICA top-10 | 0.30 / 0.35 / 0.30 (p 0.011 / 0.003 / 0.012) | 0.36 / 0.21 / 0.26 (p 0.002 / 0.073 / 0.030) |
| SAE top-10 (5 seeds) | 0.27 / 0.36 / 0.27 [0.09–0.57] | 0.15 / 0.02 / 0.02 [−0.20–0.28] |
| PCA top-1 | 0.47 / 0.60 / 0.51 (p < 0.001) | 0.25 / 0.24 / 0.21 (p 0.039 / 0.043 / 0.079) |
| ICA top-1 | 0.16 / 0.13 / 0.11 (n.s.) | 0.41 / 0.52 / 0.56 (p < 0.001) |
| SAE top-1 (5 seeds) | 0.21 / 0.32 / 0.23 [−0.05–0.46] | 0.18 / 0.03 / 0.07 [−0.61–0.46] |
| logistic probe | −0.59 / −0.53 / −0.62 (p < 0.001) | −0.50 / −0.61 / −0.66 (p < 0.001) |
| random (6 draws), mean | −0.13 / −0.11 / −0.09 [−0.44–0.67] | 0.00 / −0.06 / −0.02 [−0.52–0.64] |

Layers 5 and 7 (4d values computed here for the comparison; they were not in the report):

| direction | L7 4d | L7 106d | L5 4d | L5 106d |
|---|---|---|---|---|
| diff-of-means | 0.26 / 0.30 / 0.24 | 0.30 / 0.23 / 0.24 | 0.03 / 0.02 / −0.02 | 0.14 / 0.11 / 0.07 |
| PCA top-10 | 0.42 / 0.49 / 0.46 | 0.35 / 0.44 / 0.40 | 0.05 / 0.01 / −0.01 | 0.02 / −0.01 / −0.06 |
| ICA top-10 | 0.32 / 0.45 / 0.39 | 0.19 / −0.05 / 0.00 | 0.05 / 0.02 / 0.00 | 0.27 / 0.10 / 0.14 |
| SAE top-10 | 0.30 / 0.34 / 0.28 | 0.05 / −0.07 / −0.08 | 0.07 / 0.03 / 0.01 | 0.22 / 0.12 / 0.17 |
| SAE top-1 | 0.26 / 0.33 / 0.31 | 0.04 / −0.02 / −0.01 | 0.09 / 0.01 / 0.04 | 0.07 / 0.03 / 0.03 |
| PCA top-1 | 0.26 / 0.32 / 0.28 | 0.29 / 0.31 / 0.27 | −0.05 / −0.05 / −0.08 | −0.13 / −0.18 / −0.22 |
| ICA top-1 | 0.36 / 0.25 / 0.30 | 0.46 / 0.32 / 0.38 | 0.41 / 0.30 / 0.36 | −0.24 / −0.39 / −0.51 |
| probe | −0.57 / −0.45 / −0.59 | −0.39 / −0.53 / −0.54 | −0.13 / −0.20 / −0.26 | 0.07 / −0.09 / −0.09 |
| random, mean | −0.10 / −0.15 / −0.14 | −0.04 / −0.05 / −0.02 | 0.10 / 0.07 / 0.16 | −0.12 / −0.15 / −0.10 |

* **Replicates:** the measured reference (0.33–0.47); diff-of-means at layers 7 and 9 (0.20–0.30, against 0.24–0.32;
  at layer 9 only the IL-2 correlation is below p = 0.05 on Soskic); PCA top-10 at layers 7 and 9 (0.30–0.44); the
  **probe direction is again strongly negative** at layers 7 and 9 (−0.39 to −0.66, p < 0.001); the mean over random
  directions is near zero.
* **Does not replicate:** **SAE top-10 and SAE top-1** — 0.27–0.36 on four donors, −0.08 to 0.15 with the 106-donor
  SAEs at layers 7 and 9; at layer 9, 0 of 5 seeds are significant for IFN-γ or TNF-α. ICA top-10 is absent at layer 7
  (−0.05 to 0.19) and weaker at layer 9. The single-feature rows swap: PCA top-1 falls from 0.47–0.60 to 0.21–0.25 and
  ICA top-1 rises from 0.11–0.16 to 0.41–0.56 at layer 9, so the four-donor remark that PCA top-1 "scores highest" is
  not a stable finding.
* **Layer 5:** diff-of-means and both top-10 combinations show no relation on either dataset (|ρ| ≤ 0.14 for
  diff-of-means); the probe is not clearly negative there (−0.26 to 0.07). The §5.12 conclusion is a layer 7 / 9 result.
* **Screen-hit AUROC** (weak test): diff-of-means 0.53–0.56 (CRISPRa positive regulators) and 0.59–0.63 (CRISPRi) at
  layer 9, against 0.54–0.56 and 0.63–0.67; measured 0.50–0.52 and 0.54 (4d 0.60–0.62); random 0.51 / 0.52.
* **Caveat that applies to both datasets, found here:** individual random directions reach ρ from −0.5 to +0.6 (4d
  layer 9: −0.44 to 0.67; 106d: −0.52 to 0.64), and 1–2 of 6 are "significantly" positive at p < 0.05. The 71
  Perturb-seq signatures are correlated with each other, so the nominal Spearman p-values are too small; only the
  *mean* over random draws is near zero. Against the spread of single random draws, diff-of-means (0.2–0.3) and even
  the measured reference (0.33–0.48) are not outside the range; the probe (−0.5 to −0.66) is at or just beyond its
  lower edge. The test supports "same sign as the measured signature, in both datasets" rather than a calibrated
  significance claim.

## 2. ChIP-seq (A2–A4)

### A2. Feature annotation (layers 5 / 7 / 9)

`13_chipseq_annotate.py --run soskic5d_scgpt --dataset soskic5d --layer L`, then `13_chipseq_annot_summary.py 5,7,9
--run soskic5d_scgpt`. Train-donor cells only; 10,891 genes in the universe (4d 12,898); hypergeometric test, BH over
alive features × 19 TFs.

| fraction of alive features with ≥ 1 ChIP TF (activated side), L5 / L7 / L9 | 4d | 106d |
|---|---|---|
| PCA | 0.80 / 0.71 / 0.79 | 0.59 / 0.56 / 0.60 |
| ICA | 0.75 / 0.70 / 0.69 | 0.55 / 0.54 / 0.53 |
| SAE (range of 5 seeds) | 0.70–0.75 | 0.46–0.51 |
| random / random_cov (16 each) | 0.69–0.94 | 0.31–0.69 |
| random ×256 iso / cov | 0.76–0.89 | 0.45–0.56 |
| any dictionary: linked to a control TF | ≤ 0.016 | ≤ 0.008 |

Top-10 activation features, fraction enriched (q < 0.05), layer 7 (layers 5 and 9 are alike):

| side, TF | 4d PCA / ICA / SAE / random×256 | 106d PCA / ICA / SAE / random×256 |
|---|---|---|
| activated, MYC | 0.6 / 0.8 / 0.50 / 0.7 | 0.3 / 0.1 / 0.12 / 0.2 |
| activated, RELA | 0.3 / 0.3 / 0.58 / 0.4 | 0.1 / 0.1 / 0.00 / 0.0 |
| activated, STAT5B | 0.2 / 0.2 / 0.58 / 0.3 | 0.1 / 0.3 / 0.38 / 0.1 |
| resting, TCF7 | 0.7 / 0.7 / 0.98 / 0.8 | 0.4 / 0.2 / 0.02 / 0.2 |
| resting, BATF | 0.6 / 0.7 / 1.00 / 0.8 | 0.6 / 0.4 / 0.08 / 0.5 |
| resting, FOXO1 | 0.1 / 0.0 / 0.00 / 0.0 | 0.3 / 0.3 / 0.08 / 0.5 |
| either, any control TF | 0 | 0 |

Spearman between best ChIP enrichment and steering effectiveness E (20 tier-2 features per cell,
`results/report/soskic5d_scgpt_tier2_features.csv`; two-sided, uncorrected):

| layer | 4d PCA / ICA / SAE s0 | 106d PCA / ICA / SAE s0 |
|---|---|---|
| 5 | −0.30 / 0.17 / −0.17 | 0.18 (p = 0.45) / 0.32 (0.17) / 0.26 (0.26) |
| 7 | 0.14 / −0.38 / −0.36 | 0.10 (0.66) / −0.13 (0.59) / −0.19 (0.43) |
| 9 | 0.27 / 0.12 / −0.09 | 0.03 (0.91) / −0.31 (0.18) / −0.21 (0.39) |

* **Replicates:** random directions are linked as often as learned features (no method separation); control-factor
  targets are essentially never enriched (0 of the top features, ≤ 0.8 % of all features); AP-1, NFAT and IRF4 targets
  are not enriched on the activated side; **ChIP enrichment does not predict steering: 0 of 9 correlations significant
  (−0.31 to 0.32)**, as on four donors (−0.38 to 0.28). Feature AUROC on the same rows still does for SAE
  (0.58 / 0.61 / 0.58, p ≤ 0.008).
* **Does not replicate:** the annotation is weaker throughout (46–60 % of learned features linked, against 69–80 %).
  RELA enrichment on the activated side is nearly absent (≤ 0.1 of top features), MYC is weaker (0.1–0.3), and **TCF7 /
  BATF targets on the resting side of SAE top features drop from 0.92–1.00 to 0.02–0.10**. FOXO1 targets, never
  enriched on four donors, are enriched on the resting side for 10–40 % of PCA / ICA top features and 40–90 % of the
  top random directions. So "MYC, RELA, STAT5B up; TCF7 down" is not a dataset-independent label; only STAT5B
  (activated side) carries over, and the resting-side factor changes from TCF7 to FOXO1.

### A3. Steering vs ChIP targets (layers 5 / 7 / 9, two-fold)

`13_chipseq_steering.py --run soskic5d_scgpt --dataset soskic5d`. Gene-set z against expression-matched random sets;
10,330 panel genes; 146–275 genes per set after removing activation-program genes.

| | 4d | 106d |
|---|---|---|
| measured: activation sets with z > 2 (of 12) | 0 | 0 |
| measured: largest activation-set z | 1.4 (STAT5B) | 1.9 (NFKB1) |
| measured: TCF7 / FOXO1 targets | −2.4 / −0.9 | −1.1 / −3.2 |
| measured: max \|z\| of 4 control sets | 1.5 | 1.4 |
| L9 diff-of-means: RELA / NFKB1 / NFATC2 / MYC / TCF7 | 2.6 / 2.4 / 3.7 / −1.3 / −3.1 | 2.1 / 3.6 / 2.0 / 0.8 / −2.9 |
| L9 PCA top-10: same | 1.4 / 1.3 / 3.0 / −0.2 / −2.2 | 1.9 / 3.3 / 2.5 / 1.1 / −2.4 |
| L9 ICA top-10: same | 1.1 / 2.2 / 3.3 / −1.6 / −2.4 | −0.6 / 1.3 / −0.1 / 2.7 / −2.6 |
| L9 SAE top-10: same | 1.2 / 1.8 / 2.2 / −1.5 / −1.8 | 0.1 / 1.6 / −0.1 / −0.7 / −3.1 |
| L9 decoder, real cells: same | 3.4 / 0.8 / 3.1 / −2.2 / −3.3 | 2.5 / 1.7 / 1.1 / 1.0 / −2.8 |
| L9 random: activation sets z > 2 | 0 of 12 | 0 of 12 |
| diff-of-means: activation sets z > 2, L5 / L7 / L9 | 1 / 2 / 3 | 1 / 3 / 3 |
| diff-of-means: ρ with measured over 19 sets, L5 / L7 / L9 | 0.27 / 0.42 / 0.46 | 0.41 / 0.38 / 0.41 (p 0.08 / 0.11 / 0.08) |
| SAE top-10: ρ with measured, L5 / L7 / L9 | 0.31 / 0.34 / 0.67 | 0.46 / 0.58 / 0.63 (p 0.05 / 0.01 / 0.004) |
| random: ρ with measured, L5 / L7 / L9 | −0.11 / 0.30 / 0.35 | 0.23 / 0.04 / 0.01 |
| diff-of-means: mean \|z\| of control sets, L5 / L7 / L9 | 1.9 / 1.1 / 0.8 | 1.5 / 1.0 / 1.1 |

* **Replicates:** the measured reference is again nearly flat (no activation set above z = 2), so it still cannot
  confirm steering; under diff-of-means and PCA top-10 steering NF-κB (RELA 1.9–2.1, NFKB1 3.3–3.6) and NFATC2
  (2.0–2.5) targets rise and TCF7 targets fall (−2.4 to −2.9); AP-1, STAT5 and IRF4 targets do not rise; random
  directions raise none; control sets stay at mean |z| ≈ 1; steered profiles follow the decoder's own real-cell
  contrast.
* **Does not replicate:** ICA top-10 and SAE top-10 do not raise RELA or NFATC2 targets on Soskic (z −0.6 to 0.1;
  0–1 activation sets above 2 at layers 7 / 9) although they still lower TCF7 targets. In the measured data the
  resting factor that falls is FOXO1 (−3.2), not TCF7 (−1.1). MYC targets no longer fall under steering (0.8–2.7 for
  diff-of-means / PCA / ICA top-10, against −0.2 to −1.6).

### A4. Katko accessibility of ChIP targets (layer 7)

`13_chipseq_multiome.py --run soskic5d_scgpt --layer 7` on the Katko feature activities of §3. 24,000 nuclei, 16
strata, 200 permutations; permutation null 95 %: 0.019 in both runs.

| | 4d | 106d |
|---|---|---|
| features with ≥ 1 significant link: PCA / ICA / SAE / random ×256 | 1.00 / 1.00 / 0.99–1.00 / 1.00 | 1.00 / 1.00 / 0.99–1.00 / 1.00 |
| max-T p < 0.05: PCA / ICA / SAE / random | 1.00 / 1.00 / 0.98 / 1.00 | 1.00 / 1.00 / 0.97 / 1.00 |
| median max \|ρ within\|: PCA / ICA / SAE / random / random_cov | 0.103 / 0.097 / 0.058–0.061 / 0.095 / 0.121 | 0.100 / 0.096 / 0.055–0.057 / 0.095 / 0.100 |
| median TFs linked (of 19): PCA / ICA / SAE | 16 / 17 / 14 | 16 / 16 / 13–14 |
| diff-of-means: ρ with BATF / NFATC2 / JUNB / TCF7 / CTCF | 0.13 / 0.13 / 0.11 / −0.01 / −0.02 | 0.13 / 0.12 / 0.10 / −0.01 / −0.02 |
| PCA top feature: same | 0.14 / 0.12 / 0.12 / 0.00 / −0.01 | 0.14 / 0.13 / 0.11 / −0.01 / −0.02 |
| top-10 mean ρ, activation / resting / control: diff-of-means | 0.070 / 0.001 / 0.023 | 0.063 / −0.002 / 0.022 |
| … SAE | 0.036 / −0.010 / 0.008 | 0.033 / −0.016 / 0.005 |

Replicates. The one visible difference is the most label-associated fitted random direction, which has negative
links on Soskic (BATF −0.11, JUNB −0.14) where the Cano-Gamez one had positive links (0.09, 0.05).

## 3. Multiome annotation with the Soskic dictionaries (scGPT layer 7)

### Katko (24,000 nuclei, the same nuclei as `results/multiome/L7`)

`07_multiome_extract.py --run soskic5d_scgpt --layer 7 --out_tag soskic5d_scgpt --obs_from results/multiome/L7/obs.parquet`,
then `07_multiome_link.py`, `07_multiome_checks.py`, `07_multiome_report.py` with the same `--run / --out_tag`.
Outputs in `results/multiome/soskic5d_scgpt_L7/`. 16 strata, 793 motifs, 390 regulons, 200 permutations.

| | 4d | 106d |
|---|---|---|
| top activation features whose strongest positive motif is an AP-1-site motif | 10 of 11 (learned: 6 of 7) | 11 of 11 (7 of 7) |
| sign-adjusted ρ with the BATF motif over the 11 top features | 0.14–0.34 | 0.15–0.36 |
| top features: MYC motif / FOXO1::ELK3 motif (diff-of-means) | +0.14 / −0.18 | +0.14 / −0.16 |
| diff-of-means ↔ BATF motif within donor, 0 h / 2.5 h / 5 h / 15 h | +0.01 / +0.50 / +0.41 / +0.46 | +0.02 / +0.49 / +0.42 / +0.46 |
| features with ≥ 1 significant motif link: PCA / ICA / SAE / random / random_cov | 1.00 each | 1.00 each |
| motif max-T (BH q < 0.05): SAE | 1.00 | 0.99–1.00 |
| regulon max-T: SAE | 0.97–0.98 | 0.96–0.97 |
| median max \|ρ\| motifs: PCA / ICA / SAE / random / random_cov | 0.185 / 0.173 / 0.098–0.102 / 0.158 / 0.209 | 0.176 / 0.167 / 0.095–0.100 / 0.158 / 0.157 |
| median max \|ρ\| regulons: PCA / ICA / SAE / random / random_cov | 0.101 / 0.097 / 0.057–0.060 / 0.091 / 0.118 | 0.102 / 0.091 / 0.054–0.057 / 0.091 / 0.093 |
| diff-of-means / probe: max \|ρ\| motifs | 0.345 / 0.277 | 0.346 / 0.192 |
| share of motifs linked per feature: PCA / SAE / random | 0.74 / 0.54–0.56 / 0.72 | 0.73 / 0.53–0.55 / 0.72 |
| features whose best motif is AP-1: PCA / ICA / SAE / random | 0.48 / 0.45 / 0.40–0.42 / 0.44 | 0.46 / 0.48 / 0.42–0.44 / 0.44 |
| transfer AUROC 15 h vs 0 h, top feature: PCA / ICA / diff-of-means / probe | 0.95 / 0.89 / 0.96 / 0.95 | 0.98 / 0.92 / 0.97 / 0.97 |
| … SAE top features (5 seeds) | 0.94–0.98 | 0.75–0.99 (seed 0: 0.75) |
| … top random / random_cov direction | 0.98 / 0.71 | 0.89 / 0.67 |
| top-10 features, median AUROC: PCA / ICA / SAE / random | 0.94 / 0.84 / 0.90–0.97 / 0.61 | 0.80 / 0.58 / 0.95–0.98 / 0.77 |

**Replicates.** AP-1 is the strongest motif link of every top activation feature; the link is absent at 0 h and
present in stimulated nuclei; every feature of every dictionary, random directions included, has a significant
chromatin link; effect sizes order as supervised > PCA ≈ ICA ≈ random > SAE; links are unspecific (53–73 % of all
motifs). Top features separate 0 h from 15 h nuclei (0.92–0.99) except one SAE seed (0.75); the best random direction
transfers slightly less well than on four donors (0.89 against 0.98) but still within the range of learned features,
so transfer still does not separate learned from random directions.

### 10x PBMC multiome (11,095 cells kept, 13 cell-type strata)

`07_multiome_pbmc10x.py --run soskic5d_scgpt --layer 7`, then `07_multiome_pbmc10x_link.py --runs soskic5d_scgpt
--no_fig`. Outputs in `results/multiome/pbmc10x_soskic5d_scgpt_L7/`. The 4d column is the T-cell-dictionary run
`pbmc10x_tcell_scgpt_L7`.

| | 4d | 106d |
|---|---|---|
| monocyte feature ↔ SPI1 / CEBP accessibility, pooled ρ: PCA / ICA / SAE | 0.44 / 0.47 / 0.41–0.43 | 0.46 / 0.47 / 0.41–0.46 |
| T feature ↔ TCF7 / LEF1 / GATA3 accessibility, pooled ρ: PCA / ICA / SAE | 0.64 / 0.67 / 0.61–0.70 | 0.64 / 0.64 / 0.62–0.66 |
| same within cell type, T: PCA / ICA / SAE | 0.110 / 0.145 / −0.01–0.13 (4 of 5 seeds q < 0.05) | 0.059 / 0.107 / 0.05–0.16 (5 of 5) |
| same within cell type, monocyte: PCA / ICA / SAE | 0.033 / 0.033 / −0.01–0.05 (4 of 5) | 0.026 / 0.042 / 0.02–0.06 (4 of 5) |
| random ×256: pooled ρ monocyte / T (iso; cell-cov) | 0.41 / 0.65; 0.43 / 0.71 | identical directions (see caveats) |
| lineage scores, ≥ 1 significant link: PCA / ICA / SAE | 1.00 / 0.99 / 0.97–0.98 | 1.00 / 1.00 / 0.96–0.97 |
| lineage scores, max-T p < 0.05: PCA / ICA / SAE / random | 0.99 / 0.98 / 0.87–0.90 / 1.00 | 0.99 / 0.99 / 0.84–0.87 / 1.00 |
| lineage scores, median max \|ρ within\|: PCA / ICA / SAE / random / random_cov | 0.088 / 0.109 / 0.058–0.061 / 0.084 / 0.148 | 0.089 / 0.100 / 0.053–0.055 / 0.084 / 0.095 |
| regulons, median max \|ρ within\|: PCA / ICA / SAE / random / random_cov | 0.076 / 0.080 / 0.053–0.055 / 0.083 / 0.091 | 0.079 / 0.076 / 0.052–0.053 / 0.083 / 0.077 |
| ChIP targets, median max \|ρ within\|: PCA / ICA / SAE / random / random_cov | 0.069 / 0.070 / 0.043–0.045 / 0.059 / 0.082 | 0.065 / 0.060 / 0.041–0.042 / 0.059 / 0.080 |

**Replicates.** Lineage features of dictionaries fit on 63 Soskic donors track the chromatin state of the expected
lineage across cells (monocyte 0.41–0.47, T 0.62–0.66), within-cell-type correlations are small (0.02–0.16), and
random directions have chromatin links as often and as strongly as PCA / ICA and more strongly than SAE.

## Caveats

* Soskic and Cano-Gamez come from the same laboratory and protocol family; this is replication across donors and a
  from-scratch refit, not across labs. One model (scGPT).
* CRISPR: fold A only (as the original); the Soskic gene panel has 10,330 genes against 11,993, so 10,317 instead of
  11,385 genes enter the Perturb-seq similarity; nominal p-values are not calibrated (see §1); SAE / random means hide
  wide ranges, given in the CSV.
* The isotropic random controls (`random`, 16 fitted directions; the ×256 directions generated in the scripts) use
  the same seeds in both runs, so in the Katko, A4 and 10x analyses they are the **same directions on the same
  nuclei**; their rows are identical by construction and are not an independent replication. Only `random_cov`
  (drawn from the Soskic token covariance) and, in A2 / A3 / CRISPR, the Soskic-cell data differ.
* A2 uses a different expressed-gene universe (10,891 against 12,898 genes), which by itself changes hypergeometric
  power; the drop in linked fractions is therefore not attributable to the dictionaries alone.
* Multiome parts: one layer (7). In Katko tables the column `auroc_train_cg` holds the training-dataset AUROC (Soskic
  train donors for this run); the name is inherited.
* A2 (iii) uses SAE seed 0 only and n = 20 features per cell, as in the original.

## Files

* Summary: `results/report/soskic5d_external_validation_summary.csv`; script `scripts/16_soskic_external_summary.py`.
* CRISPR: `results/report/soskic5d_scgpt_L{5,7,9}_schmidt_{perturbseq,perturbseq_similarity_by_target,screens}.csv`;
  four-donor layers 5 / 7 for comparison in `results/report/fourdonor_crispr_L5_L7/`.
* ChIP-seq: `results/chipseq/soskic5d_scgpt/` (`annot_L{5,7,9}/`, `annot_*.csv`, `steer_z_*.csv`,
  `steer_vs_measured.csv`, `chipseq_steering_targets_L9.{png,pdf}`, `multiome_katko_L7/`).
* Katko: `results/multiome/soskic5d_scgpt_L7/` (2.0 GB); figures `results/multiome/figs/soskic5d_scgpt_L7_*`.
* 10x PBMC: `results/multiome/pbmc10x_soskic5d_scgpt_L7/` (0.7 GB).
* Script edits: `scripts/11_external_validation.py` gained `--dataset` (default `tcell`; the `tcell_scgpt` layer 9 and
  `tcell_uce` layer 22 outputs were regenerated into a scratch root and are byte-identical);
  `scripts/07_multiome_report.py` names the training dataset in figure text (unchanged for non-Soskic runs). The
  `13_chipseq_*` and `07_multiome_*` scripts already took `--run` / `--dataset` / `--out_tag` and were not changed.
