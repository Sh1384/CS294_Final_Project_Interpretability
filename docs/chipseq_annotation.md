# ChIP-seq reference data for feature annotation and steering validation (scGPT, T-cell activation)

The proposal promised "available ChIP-seq reference data to better annotate features and link them to known
regulatory programs". Until now only CollecTRI regulons (literature-curated) and JASPAR motif scans were used. This
note adds target-gene sets derived from actual ChIP-seq experiments and uses them four ways (A1–A4).

**Short answer.** ChIP-seq target sets can be built and are nearly independent of the gene sets used so far
(Jaccard ≤ 0.09), but they are a weak read-out here. (1) As a feature-annotation device they do not separate
dictionaries from random directions: 70–80 % of PCA / ICA / SAE features and 69–94 % of random directions have ≥ 1
significant ChIP enrichment, on the same few TFs (MYC, RELA, STAT5B on the activated side; BATF, TCF7 on the resting
side). (2) ChIP annotation strength does not predict steering effect (Spearman −0.38 to +0.28, all n.s., n = 20).
(3) In the **measured** data the ChIP-seq targets of the activation TFs do not rise as a set (all |z| < 2.5 once
activation-program genes are removed), so the "do they rise as in real data" test has little signal to match; steering
with diff-of-means / top-10 combinations nevertheless raises RELA, NFKB1 and NFATC2 targets (z 1–3.7) and lowers TCF7
targets (z −1.8 to −3.1), random directions and control TFs stay near 0, and steered and measured profiles over the 19
TFs agree moderately (Spearman 0.2–0.7). (4) In the Katko multiome, accessibility of BATF / NFATC2 / JUNB targets
tracks the top activation features (within-stratum ρ ≈ 0.10–0.14) and resting / control TF targets do not, but random
directions again show links of the same size.

## A1. Source and construction

| item | what was used |
|---|---|
| source | **ChIP-Atlas** "Target Genes" tables, `https://chip-atlas.dbcls.jp/data/hg38/target/<TF>.1.tsv` (TSS ± 1 kb; per-experiment MACS2 binding score), reachable — no fallback (ENCODE / Harmonizome) was needed |
| metadata | `experimentList.tab` (hg38, "TFs and others": 39,131 experiments) for the cell-type class of each experiment |
| rule | experiments of class **Blood**; score = mean binding score; top **300** genes among the 20,601 genes of the primary dataset, bound in ≥ 3 experiments |
| script / files | `scripts/13_chipseq_build.py` → `data/genesets/chipseq_targets.json`, `chipseq_targets_meta.json`; loader `scsteer.data.load_chipseq_targets()` |

| group | TF (n blood experiments; main cell types) |
|---|---|
| activation | RELA (103; dendritic cells, lymphoblastoid lines, Jurkat, macrophages), NFKB1 (22; 16 CD4 T), JUN (27; K-562, MV-4-11, CD4 T, CAR-T), FOS (29; CD4 T, Kasumi-1, K-562), JUNB (25; 9 CD4 T, K-562, Hodgkin lines), BATF (26; 16 T cells, B-cell lines), NFATC1 (4; 3 CD4 T, GM12878), NFATC2 (11; 8 CD4 T, THP-1), MYC (83; P493-6, K-562, Burkitt lines), STAT5A (23; MOLM-13, T cells), STAT5B (20; 10 CD8 T), IRF4 (76; lymphoma / myeloma lines, Jurkat) |
| resting | FOXO1 (7; B-lymphoma lines, B cells), TCF7 (11; T-ALL lines DND-41 / RPMI-8402, GM12878, K-562), LEF1 (11; same lines) |
| control | CTCF (676), REST (55; GM12878, Jurkat, K-562), GATA1 (133; erythroid: HUDEP-2, CD34+, K-562), HNF4A (80, **non-blood**: Hep G2, pancreatic, colon — it has no blood experiment) |

Deviations from the request:
* **KLF2 is missing**: ChIP-Atlas has no KLF2 experiment (hg38 and hg19 tables return 404). LEF1 was added as a
  second resting-state factor; no substitute KLF2 set was built.
* **NFATC1** has only 4 blood experiments and fewer than 300 genes bound in ≥ 2 of them; the ≥ 3 requirement was
  relaxed to ≥ 1, so that set is driven largely by single experiments (including GM12878). Treat it as low confidence.
* A secondary variant restricted to primary-T-cell experiments (`chipseq_targets_tcell.json`; 12 TFs with ≥ 3 such
  experiments, no MYC / FOXO1 / TCF7 / LEF1 / REST / GATA1 / HNF4A) is used only as a sensitivity check in A3.

**Independence from existing gene sets** (`results/chipseq/set_overlap.csv`; Jaccard, genes in the universe):

| ChIP set | CollecTRI regulon of the same TF | pre-specified Hallmark set |
|---|---|---|
| RELA | 0.06 (62 of 300 genes) | TNFA_SIGNALING_VIA_NFKB 0.07 (34 genes) |
| NFKB1 | 0.04 | TNFA_SIGNALING_VIA_NFKB 0.05 (22) |
| JUN / FOS / JUNB (regulon ∪ AP1 complex) | 0.02 / 0.01 / 0.02 | TNFA_SIGNALING_VIA_NFKB 0.02 / 0.00 / 0.02 |
| MYC | 0.06 (63) | MYC_TARGETS_V1 0.09 (39) |
| STAT5A / STAT5B | 0.02 / 0.03 | IL2_STAT5_SIGNALING 0.01 / 0.04 |
| BATF, NFATC1, NFATC2, IRF4, FOXO1, TCF7, LEF1 | 0.00–0.02 | — (best Hallmark overlap ≤ 0.04) |
| CTCF, REST, GATA1, HNF4A | 0.02–0.05 | GATA1 / HEME_METABOLISM 0.07 |

The ChIP sets are therefore close to independent of everything used before (at most 21 % of a ChIP set is in the
matching regulon). The flip side: they are a different object from "genes regulated by the TF". Pairwise Jaccard
between ChIP sets: median 0.02, maximum 0.24 (JUN–JUNB 0.23, FOS–STAT5A 0.24, RELA–NFKB1 0.18).

## A2. Feature annotation with ChIP-seq (layers 5, 7, 9)

Method (`scripts/13_chipseq_annotate.py`, `13_chipseq_annot_summary.py`): gene loadings exactly as
`03_select_annotate.py` (Pearson r of per-cell feature activity with log expression over train cells, 12,898 genes
detected in ≥ 1 % of train cells, oriented towards the activated state); top-100 genes (`up`, activated side) and
bottom-100 (`dn`, resting side); hypergeometric test against each of the 19 ChIP sets (186–293 genes in the
universe); BH-FDR over alive features × TFs within a dictionary and side. Nulls: the fitted `random` /
`random_cov` dictionaries (16 directions each) plus 256 isotropic and 256 covariance-matched random directions
generated in the script.

**(i) Top activation features** (10 per dictionary; fraction with q < 0.05; layer 7, layers 5 and 9 are alike —
`results/chipseq/annot_top_by_tf.csv`):

| side | TF | PCA | ICA | SAE (5 seeds) | random (fitted) | random ×256 iso / cov |
|---|---|---|---|---|---|---|
| activated | MYC | 0.6 | 0.8 | 0.50 | 0.5 / 0.3 | 0.7 / 0.5 |
| activated | RELA | 0.3 | 0.3 | 0.58 | 0.4 / 0.5 | 0.4 / 0.3 |
| activated | STAT5B | 0.2 | 0.2 | 0.58 | 0.2 / 0.6 | 0.3 / 0.3 |
| activated | NFKB1, JUN, FOS, JUNB, BATF, NFATC1/2, STAT5A, IRF4 | ≤ 0.1 | ≤ 0.1 | 0.00 | ≤ 0.4 | ≤ 0.2 |
| resting | TCF7 | 0.7 | 0.7 | 0.98 | 0.9 / 0.6 | 0.8 / 0.8 |
| resting | BATF | 0.6 | 0.7 | 1.00 | 0.8 / 0.5 | 0.8 / 0.8 |
| resting | JUNB / MYC | 0.1 / 0.3 | 0.4 / 0.4 | 0.00 / 0.04 | 0.6 / 0.4 ; 0.5 / 0.6 | 0.6 / 0.2 ; 0.6 / 0.3 |
| resting | FOXO1, LEF1 | ≤ 0.1 | 0.0 | 0.00 | 0.0 | 0.0 |
| either | CTCF, REST, GATA1, HNF4A (controls) | 0.0 | 0.0 | 0.00 | 0.0 | 0.0 |

* As hoped: MYC, RELA and STAT5B targets are enriched among activated-side genes, TCF7 targets among resting-side
  genes, and **no control TF is enriched in any top feature at any layer**.
* Not as hoped: AP-1 (JUN / FOS / JUNB), NFAT and IRF4 targets are essentially never enriched on the activated side;
  BATF targets are enriched on the *resting* side; FOXO1 and LEF1 are not enriched.
* **The pattern is not specific to learned features.** The 10 most activation-associated *random* directions give the
  same TFs at similar rates, because any direction correlated with the activation label has the same top genes.

**(ii) All features, per method** (`results/chipseq/annot_method_summary.csv`; activated side):

| layer | | PCA | ICA | SAE (range over 5 seeds) | random / random_cov (16 each) | random ×256 iso / cov |
|---|---|---|---|---|---|---|
| 5 | features with ≥ 1 significant ChIP TF | 0.80 | 0.75 | 0.70–0.72 | 0.69 / 0.75 | 0.78 / 0.82 |
| 7 | | 0.71 | 0.70 | 0.70–0.74 | 0.94 / 0.88 | 0.79 / 0.90 |
| 9 | | 0.79 | 0.69 | 0.72–0.75 | 0.81 / 0.75 | 0.76 / 0.83 |
| 7 | median TFs per linked feature | 2 | 1 | 1 | 1 / 1 | 1 / 2 |
| 7 | features linked to exactly one TF | 0.30 | 0.37 | 0.40–0.44 | 0.63 / 0.56 | 0.48 / 0.39 |
| 7 | linked to ≥ 1 activation / resting / control TF | 0.71 / 0.10 / 0.00 | 0.69 / 0.13 / 0.02 | 0.69–0.73 / 0.06–0.07 / 0.004–0.006 | 0.94 / 0.06 / 0 ; 0.88 / 0 / 0 | 0.79 / 0.05 / 0.004 ; 0.90 / 0.07 / 0.008 |

Random directions pass this test as often as PCA, ICA or SAE features, and are not less specific. The only clean
contrast is between TF groups, not methods: control-TF targets are almost never enriched (≤ 2 % of features) while
activation-TF targets are enriched in ~70 % — for learned and random directions alike. So ChIP enrichment says that
the dominant axis of variation in these cells is activation-related; it does not show that a dictionary's features are
more regulatory-program-like than chance directions.

**(iii) Does ChIP annotation strength predict steering?** Spearman between a feature's best ChIP enrichment (−log10 p,
activated side) and steering effectiveness E, 20 tier-2 features per dictionary (`results/chipseq/annot_vs_steering.csv`):

| layer | PCA | ICA | SAE (seed 0) | for comparison: Hallmark enrichment (same rows) | AUROC (same rows) |
|---|---|---|---|---|---|
| 5 | −0.30 (p = 0.20) | 0.17 (0.47) | −0.17 (0.48) | −0.03 / −0.06 / 0.09 | 0.79 / 0.46 / 0.87 |
| 7 | 0.14 (0.56) | −0.38 (0.10) | −0.36 (0.12) | 0.28 / −0.33 / −0.23 | 0.50 / 0.70 / 0.78 |
| 9 | 0.28 (0.24) | 0.12 (0.63) | −0.09 (0.72) | 0.31 / −0.21 / −0.05 | 0.60 / 0.56 / 0.54 |

None of the nine correlations is significant and the signs are mixed; restricting to activation TFs or using the
number of enriched TFs gives the same picture (−0.38 to +0.25). This repeats the Hallmark result of REPORT §5.2 with an
independent annotation source: how well a feature is annotated does not tell whether it steers. (n = 20 per cell, so
only |ρ| > 0.44 would be significant.)

## A3. Steering validation against ChIP-seq targets (non-circular)

Method (`scripts/13_chipseq_steering.py`): tier-1 directions, layers 5 / 7 / 9, α by the two-fold rule of
`08_report.py`; steering-induced change in decoder-predicted expression over the 11,993 panel genes; for each ChIP set
(activation / TCR-program genes removed, as `05_evaluate.py` does) `geneset_z` against expression-matched random gene
sets (1,000 draws). Reference rows: the measured activated − resting change of the same held-out split, and the
decoder's prediction for real activated − real resting cells. Mean over the two folds, SAE seeds and random draws.
Nothing here was used to choose features, directions or α.

Layer 9 (figure `results/report/figs/chipseq_steering_targets.{png,pdf}`; tables `results/chipseq/steer_z_L{5,7,9}.csv`):

| | RELA | NFKB1 | JUN | FOS | JUNB | BATF | NFATC1 | NFATC2 | MYC | STAT5A | STAT5B | IRF4 | FOXO1 | TCF7 | LEF1 | CTCF | REST | GATA1 | HNF4A |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| **measured** | 0.3 | 1.2 | −0.6 | 0.3 | −1.1 | 0.8 | −1.3 | 0.8 | −0.1 | 0.1 | 1.4 | 1.3 | −0.9 | −2.4 | −0.4 | −1.5 | 0.8 | 0.6 | 0.5 |
| decoder, real cells | 3.4 | 0.8 | 0.5 | −0.3 | 0.5 | 2.6 | −0.7 | 3.1 | −2.2 | −0.9 | 0.6 | 0.6 | 0.6 | −3.3 | −2.2 | −2.6 | −1.0 | 0.5 | 1.1 |
| diff-of-means | 2.6 | 2.4 | 0.3 | −0.3 | 0.7 | 1.6 | −0.1 | 3.7 | −1.3 | −0.2 | 0.4 | 0.1 | 0.9 | −3.1 | −1.7 | −0.9 | −0.8 | 1.2 | 0.2 |
| logistic probe | 0.6 | 1.4 | −1.5 | −2.1 | −0.8 | −0.6 | −1.0 | 1.3 | −4.1 | −1.0 | 2.3 | 0.5 | 0.3 | −1.6 | −1.7 | −2.0 | 0.4 | 2.0 | 2.1 |
| PCA top-1 | 1.6 | 1.9 | 0.1 | 1.7 | −0.2 | 1.4 | 1.9 | 1.2 | 0.4 | 1.7 | −0.1 | −1.0 | 0.2 | −2.1 | 0.6 | 0.9 | −1.4 | 0.4 | −0.7 |
| ICA top-1 | −2.4 | −0.8 | −1.9 | −1.7 | −1.8 | −2.1 | −0.6 | 0.7 | −1.2 | 0.5 | −0.8 | 0.3 | 0.0 | −0.6 | 0.1 | 0.1 | −1.2 | −0.1 | 1.0 |
| SAE top-1 | −0.5 | 0.7 | −1.6 | −0.3 | −0.7 | −0.9 | −0.6 | 0.5 | −1.9 | 0.0 | −0.7 | −0.2 | −0.1 | −1.4 | −1.0 | −0.9 | −0.5 | 0.9 | 0.1 |
| PCA top-10 | 1.4 | 1.3 | −0.2 | −1.0 | −0.2 | 1.1 | 0.4 | 3.0 | −0.3 | −0.8 | 0.1 | 0.1 | 0.4 | −2.2 | −0.8 | −0.2 | −1.5 | −1.0 | −1.3 |
| ICA top-10 | 1.1 | 2.2 | 0.5 | 0.3 | 0.5 | 1.0 | −0.7 | 3.3 | −1.6 | 0.3 | −0.5 | 0.1 | 0.9 | −2.4 | −1.2 | −1.1 | −0.6 | 1.9 | 0.6 |
| SAE top-10 | 1.2 | 1.8 | −1.8 | −0.2 | −1.0 | 0.1 | 0.2 | 2.2 | −1.5 | −0.3 | 0.5 | 0.1 | −1.0 | −1.8 | −1.2 | −1.0 | −0.8 | 1.5 | 0.0 |
| random | 0.0 | 0.5 | 0.5 | −0.2 | 0.5 | 0.1 | −0.7 | 0.6 | −2.1 | 0.5 | 0.3 | 1.1 | 1.4 | −0.1 | 0.1 | −0.8 | −0.1 | 0.6 | 1.0 |

Summary per method (`results/chipseq/steer_vs_measured.csv`; Spearman over the 19 TFs between steered and measured z,
n = 19, so |ρ| > 0.46 is p < 0.05):

| method | ρ vs measured, L5 / L7 / L9 | activation TFs with z > 2 (of 12), L5 / L7 / L9 | mean \|z\| of 4 control TFs, L5 / L7 / L9 |
|---|---|---|---|
| decoder, real cells | 0.59 | 3 | 1.3 |
| diff-of-means | 0.27 / 0.42 / 0.46 | 1 / 2 / 3 | 1.9 / 1.1 / 0.8 |
| logistic probe | 0.48 / 0.52 / 0.69 | 1 / 1 / 1 | 1.3 / 1.1 / 1.6 |
| PCA top-1 | 0.53 / 0.44 / −0.02 | 7 / 2 / 0 | 1.5 / 1.3 / 0.9 |
| ICA top-1 | 0.16 / 0.01 / 0.02 | 2 / 0 / 0 | 2.1 / 1.2 / 0.6 |
| SAE top-1 | 0.16 / 0.39 / 0.49 | 0 / 1 / 0 | 1.3 / 1.1 / 0.6 |
| PCA top-10 | 0.47 / 0.38 / 0.23 | 3 / 3 / 1 | 1.6 / 1.0 / 1.0 |
| ICA top-10 | 0.31 / 0.45 / 0.44 | 1 / 1 / 2 | 1.3 / 1.2 / 1.1 |
| SAE top-10 | 0.31 / 0.34 / 0.67 | 1 / 1 / 1 | 1.5 / 0.9 / 0.8 |
| random | −0.11 / 0.30 / 0.35 | 0 / 0 / 0 | 0.3 / 0.4 / 0.6 |

Reading:
* **The measured reference is itself nearly flat.** In real held-out cells no activation-TF ChIP set rises with
  z > 2 (largest: STAT5B 1.4, IRF4 1.3, NFKB1 1.2; mean over the 12 activation TFs 0.26). The only |z| > 2 is TCF7
  targets going *down* (−2.4), which is the expected direction for a resting-state factor. So "do ChIP targets rise as
  they do in real data" has a mostly negative premise: with these sets, real activation is not visible as a
  coordinated rise of TSS-bound target genes (the Hallmark versions — MYC_TARGETS, etc. — do rise, REPORT §5.4).
* **Steering:** diff-of-means and the top-10 combinations raise NF-κB (RELA, NFKB1; z 1.1–2.6) and NFATC2 (2.2–3.7)
  targets and lower TCF7 targets (−1.8 to −3.1) at layer 9; AP-1 (JUN / FOS / JUNB), MYC, STAT5 and IRF4 targets do not
  rise (MYC targets tend to fall, z −0.3 to −1.6). Single top-1 features of ICA and SAE do not raise any activation set.
  Random directions: 0 of 12 activation sets with z > 2 at any layer.
* **Controls:** CTCF / REST / GATA1 / HNF4A targets have mean |z| ≈ 0.6–1.6 under steering — individual values reach
  |z| ≈ 2 (probe: GATA1 2.0, HNF4A 2.1, CTCF −2.0 at layer 9), i.e. "flat" within noise but not cleanly zero; with 19
  sets a few |z| ≈ 2 are expected by chance.
* **Agreement with measured:** moderate and mostly not significant (ρ 0.2–0.7; p < 0.05 for probe, SAE top-1, SAE top-10
  at layer 9, and diff-of-means borderline 0.46); random directions −0.11 to 0.35. The rank agreement is carried
  largely by TCF7 / LEF1 / CTCF being negative in both.
* The steered profiles resemble the **decoder's own** real-cell contrast (RELA 3.4, BATF 2.6, NFATC2 3.1, TCF7 −3.3)
  more than the measured one: the decoder predicts a rise of NF-κB / NFAT targets that measured expression does not
  show, so part of the "success" above is the model's prior, not data.
* Sensitivity: (a) keeping activation-program genes in the sets (`results/chipseq/steer_main_keepact/`) raises the
  steered z (diff-of-means: RELA 4.5, NFKB1 3.3, NFATC2 5.2; 3–5 of 12 activation sets z > 2 for diff-of-means, PCA
  top-1 and the combinations) but the measured row stays flat (max 1.9); (b) primary-T-cell-only ChIP sets
  (`results/chipseq/steer_tcell/`, 11 activation TFs + CTCF): measured z still ≤ 1.9 (RELA 1.9, JUNB 1.3, NFATC1 1.2),
  steered NFATC2 2.2–3.7 for diff-of-means / combinations and all their other sets |z| < 2.

## A4. Katko multiome: accessibility of ChIP-seq targets vs feature activity (layer 7)

Method (`scripts/13_chipseq_multiome.py`, helpers `scripts/multiome_linklib.py`): each ChIP set is scored on the ATAC
gene activity of the Katko nuclei exactly like the regulon scores of `07_multiome_chromatin.py` (292–299 of 300 genes
present) and linked to feature activity as in `07_multiome_link.py` (24,000 nuclei, 16 timepoint × donor strata,
BH over features × 19 TFs, 200 within-stratum permutations). Outputs: `results/chipseq/multiome_katko_L7/`.

Top-1 activation feature per dictionary, sign-adjusted within-stratum ρ:

| | BATF | NFATC2 | JUNB | NFATC1 | IRF4 | STAT5B | RELA | NFKB1 | MYC | FOXO1 | TCF7 | LEF1 | CTCF | REST | GATA1 | HNF4A |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| diff-of-means | 0.13 | 0.13 | 0.11 | 0.09 | 0.09 | 0.07 | 0.04 | 0.05 | 0.05 | 0.02 | −0.01 | −0.01 | −0.02 | 0.03 | 0.05 | 0.04 |
| PCA | 0.14 | 0.12 | 0.12 | 0.09 | 0.10 | 0.08 | 0.04 | 0.05 | 0.05 | 0.04 | 0.00 | 0.00 | −0.01 | 0.03 | 0.06 | 0.05 |
| ICA | 0.02 | 0.01 | −0.01 | −0.03 | 0.00 | 0.02 | −0.04 | −0.04 | −0.03 | −0.05 | −0.03 | −0.05 | −0.09 | −0.01 | −0.01 | −0.01 |
| SAE (5 seeds, range) | 0.00–0.13 | 0.06–0.14 | 0.01–0.12 | 0.04–0.11 | −0.01–0.09 | −0.03–0.07 | −0.02–0.09 | −0.02–0.09 | 0.04–0.09 | −0.04–0.08 | −0.03–0.03 | −0.05–0.05 | −0.04–0.09 | 0.01–0.04 | −0.02–0.06 | −0.03–0.04 |
| random (most label-associated of 16) | 0.09 | 0.10 | 0.05 | 0.06 | 0.02 | 0.02 | 0.04 | 0.03 | 0.08 | −0.02 | 0.00 | −0.01 | 0.00 | 0.01 | 0.00 | −0.01 |
| random_cov (same) | 0.13 | 0.13 | 0.11 | 0.10 | 0.09 | 0.08 | 0.06 | 0.08 | 0.02 | 0.05 | 0.00 | 0.02 | 0.01 | 0.02 | 0.07 | 0.05 |

* Direction is as expected for the dense top features: AP-1-family (BATF, JUNB) and NFAT targets are the most positive
  (ρ ≈ 0.09–0.14), NF-κB / MYC weakly positive (0.04–0.05), resting factors ≈ 0 (pooled across timepoints FOXO1 and LEF1
  targets are negative, −0.10 to −0.17, for all but one SAE seed), controls ≈ 0–0.06. Mean sign-adjusted ρ over the top-10 features, activation /
  resting / control TFs: diff-of-means 0.070 / 0.001 / 0.023; SAE 0.036 / −0.010 / 0.008; PCA 0.018 / −0.016 / −0.001;
  ICA 0.018 / −0.005 / 0.002.
* The ChIP accessibility scores themselves are weak read-outs of stimulation (`score_sanity.csv`): AUROC 15 h vs 0 h
  of the score is 0.67 for BATF, 0.65 NFATC2, 0.64 STAT5B, 0.52–0.58 for RELA / NFKB1 / JUNB / NFATC1 / MYC / IRF4,
  0.36–0.47 for FOS / JUN / STAT5A, 0.40–0.48 for the resting and 0.39–0.53 for the control sets; their within-stratum
  correlation with the CollecTRI regulon-accessibility score of the same TF is −0.29 to +0.34 (MYC 0.34, STAT5B 0.22).
* **Per method** (all alive features; `method_summary.csv`):

| | PCA | ICA | SAE (5 seeds) | random / random_cov (16) | random ×256 |
|---|---|---|---|---|---|
| features with ≥ 1 significant ChIP link (BH q < 0.05) | 1.00 | 1.00 | 0.99–1.00 | 1.00 / 1.00 | 1.00 |
| max-T permutation p < 0.05 | 1.00 | 1.00 | 0.98 | 1.00 / 1.00 | 1.00 |
| median max \|ρ within\| (permutation null 95 %: 0.019) | 0.103 | 0.097 | 0.058–0.061 | 0.095 / 0.121 | 0.093 |
| median number of TFs linked (of 19) | 16 | 17 | 14 | 15 / 16.5 | 16 |

  Every random direction has a significant link to ChIP-target accessibility, with effect sizes equal to PCA / ICA and
  larger than SAE, and links are unspecific (14–17 of 19 TFs, control TFs included). This is the same outcome as for
  motifs and regulons (REPORT §5.6).

## Limitations

* **Cell type and condition.** The ChIP-seq experiments are mostly cell lines and other blood cell types; few are
  primary CD4 T cells and none is matched to the resting-vs-5-day-activated contrast studied here. HNF4A is non-blood.
* **Binding is not regulation.** A peak within 1 kb of a TSS says nothing about the direction or existence of an
  effect on transcription. The top-300-by-score rule favours strongly bound, highly active promoters; in measured
  data these sets do not move with activation, unlike the curated Hallmark sets for the same pathways.
* **Hypergeometric background.** Top-loading genes and strongly bound promoters are both biased towards highly
  expressed genes; the test background (all genes detected in ≥ 1 % of cells) is not expression-matched. The
  random-direction dictionaries are the practical null, and they pass at the same rate.
* **Overlap.** Small with CollecTRI / Hallmark (≤ 0.09), so results are close to independent of earlier analyses, but
  JUN–JUNB, FOS–STAT5A, RELA–NFKB1 and BATF–IRF4–JUNB ChIP sets share 16–24 %; TF columns are not independent tests.
* KLF2 missing; NFATC1 low confidence; one target window (± 1 kb) and one set size (300) were used, chosen before
  looking at results; the T-cell-only and keep-activation-genes variants are the only alternatives run.
* A2 (iii) has n = 20 features per cell; A3 has 19 TF sets, two donors, one model (scGPT).

## Files

`scripts/13_chipseq_build.py`, `13_chipseq_annotate.py`, `13_chipseq_annot_summary.py`, `13_chipseq_steering.py`,
`13_chipseq_multiome.py`, `multiome_linklib.py`; `data/genesets/chipseq_targets{,_tcell}{,_meta}.json`;
`results/chipseq/` (`set_overlap*.csv`, `set_pairwise_jaccard*.csv`, `annot_L{5,7,9}/`, `annot_*.csv`,
`steer_z_long.csv`, `steer_z_L*.csv`, `steer_vs_measured.csv`, `steer_tcell/`, `steer_main_keepact/`,
`multiome_katko_L7/`); figure `results/report/figs/chipseq_steering_targets.{png,pdf}`.

Reproduce:
```
python -I scripts/13_chipseq_build.py                      # after the curl downloads listed in data/README.md §4b
for l in 5 7 9; do sbatch --job-name=cs_chipA2 scripts/slurm/cpu.sbatch scripts/13_chipseq_annotate.py --layer $l; done
PYTHONPATH=src python scripts/13_chipseq_annot_summary.py
sbatch --job-name=cs_chipA3 scripts/slurm/cpu.sbatch scripts/13_chipseq_steering.py
sbatch --job-name=cs_chipA4 scripts/slurm/cpu.sbatch scripts/13_chipseq_multiome.py
```

## Other models (Geneformer, TranscriptFormer, UCE)

A2–A4 were repeated for the three other frozen models with the same ChIP-seq sets (`data/genesets/chipseq_targets.json`,
not rebuilt), the same scripts and the same statistics. Cross-model table: `results/chipseq/cross_model_summary.csv`
(27 rows = model × layer × method); figure: `results/report/figs/chipseq_cross_model.{png,pdf}`; per-model outputs:
`results/chipseq/<run>/` (same file names as the scGPT outputs in `results/chipseq/`).

| | scGPT | Geneformer | TranscriptFormer | UCE |
|---|---|---|---|---|
| run / layers (A2, A3) | `tcell_scgpt` / 5, 7, 9 | `tcell_geneformer` / 5, 8 | `tcell_transcriptformer` / 3, 7 | `tcell_uce` / 16, 22 |
| steering outputs | untagged | untagged | tag `_native` | untagged |
| read-out whose change is scored in A3 | MVC-decoder expression | MLM-head logits at `<cls>` | count-head log expression shares within the panel | binary-decoder detection logits |
| panel genes (A3) | 11,993 | 10,907 | 11,533 | 11,004 |
| Katko layer (A4) | 7 | 8 | 7 | 16 |

Script changes (defaults unchanged): `13_chipseq_annotate.py`, `13_chipseq_annot_summary.py`, `13_chipseq_multiome.py`
got `--out_tag` (and `--run`, `--tag` where missing), `13_chipseq_steering.py` got `--tag`, `--tier`, `--out_tag`; any
run other than `tcell_scgpt` writes to `results/chipseq/<run>/`. Regression check: the modified scripts were re-run
with the scGPT defaults into a scratch root (A2 layer 7, A2 summary, A3, A4) and every output is byte-identical to the
existing file (the PDF differs only in its `CreationDate`); SHA-256 of all files under `results/chipseq/` that existed
before is unchanged.

### A2 (other models)

Universe 12,898 genes and 20,239 train cells for every model; test and nulls as in A2 above.

**(i) Top-10 activation features** (fraction with q < 0.05; SAE = 50 features over 5 seeds; second layer of each model in
brackets):

| side | TF | | Geneformer L5 (L8) | TranscriptFormer L3 (L7) | UCE L16 (L22) |
|---|---|---|---|---|---|
| activated | MYC | PCA / ICA / SAE | 1.0 / 0.8 / 0.64 (1.0 / 0.9 / 0.68) | 0.9 / 0.6 / 0.56 (0.7 / 0.7 / 0.24) | 0.3 / 0.5 / 0.42 (0.4 / 0.3 / 0.42) |
| | | random ×256 iso / cov | 0.9 / 0.8 (1.0 / 1.0) | 1.0 / 1.0 (0.5 / 0.9) | 0.8 / 0.7 (0.3 / 0.7) |
| activated | RELA | PCA / ICA / SAE | 0.7 / 0.2 / 0.36 (0.7 / 0.5 / 0.44) | 0.5 / 0.4 / 0.58 (0.4 / 0.6 / 0.54) | 0.2 / 0.7 / 0.44 (0.1 / 0.3 / 0.34) |
| | | random ×256 iso / cov | 0.3 / 0.6 (0.1 / 0.6) | 0.8 / 0.9 (0.4 / 0.5) | 0.6 / 0.4 (0.0 / 0.3) |
| activated | STAT5B | PCA / ICA / SAE | 0.1 / 0.1 / 0.46 (0.0 / 0.0 / 0.36) | 0.1 / 0.3 / 0.36 (0.1 / 0.6 / 0.80) | 0.1 / 0.7 / 0.88 (0.1 / 0.6 / 0.84) |
| | | random ×256 iso / cov | 0.2 / 0.3 (0.1 / 0.3) | 0.0 / 0.0 (0.2 / 0.1) | 0.2 / 0.1 (0.5 / 0.2) |
| resting | TCF7 | PCA / ICA / SAE | 0.6 / 0.4 / 1.00 (0.8 / 0.7 / 0.98) | 0.7 / 0.9 / 1.00 (0.5 / 0.8 / 0.94) | 0.3 / 0.8 / 0.98 (0.4 / 0.7 / **0.00**) |
| | | random ×256 iso / cov | 0.4 / 0.5 (0.6 / 0.7) | 0.8 / 1.0 (0.7 / 0.7) | 0.4 / 0.8 (0.3 / 0.7) |
| resting | BATF | PCA / ICA / SAE | 0.3 / 0.2 / 0.70 (0.5 / 0.4 / 0.70) | 0.5 / 0.5 / 0.98 (0.4 / 0.8 / 0.98) | 0.2 / 0.7 / 0.94 (0.3 / 0.6 / 0.80) |

* Same picture as scGPT in all three models: MYC, RELA and STAT5B targets on the activated side, TCF7 and BATF targets
  on the resting side; NFKB1, JUN, FOS, JUNB, NFATC1/2, STAT5A and IRF4 are enriched on the activated side in ≤ 0.2 of
  the top features of any learned dictionary; FOXO1 ≤ 0.1, LEF1 ≤ 0.3 (resting side). No control TF is enriched in any
  top feature of Geneformer or TranscriptFormer (fraction 0.00 for every family, side and layer); UCE has one (0.1 of the
  PCA / ICA top features, activated side).
* The 10 most activation-associated random directions give the same TFs at similar rates in every model.
* One exception: at UCE layer 22 none of the 50 SAE top features has TCF7 targets enriched on the resting side
  (BATF 0.80; median overlap 8 genes vs 9 for BATF).

**(ii) All features** (fraction of alive features with ≥ 1 significant ChIP TF, activated side; `annot_method_summary.csv`):

| model, layer | PCA | ICA | SAE (range of 5 seeds) | random / random_cov (16 each) | random ×256 iso / cov |
|---|---|---|---|---|---|
| scGPT 5 / 7 / 9 | 0.80 / 0.71 / 0.79 | 0.75 / 0.70 / 0.69 | 0.70–0.75 | 0.69–0.94 | 0.76–0.79 / 0.82–0.90 |
| Geneformer 5 | 0.88 | 0.80 | 0.67–0.71 | 0.81 / 0.81 | 0.78 / 0.87 |
| Geneformer 8 | 0.87 | 0.75 | 0.67–0.69 | 0.63 / 0.94 | 0.87 / 0.90 |
| TranscriptFormer 3 | 0.77 | 0.65 | 0.69–0.72 | 0.88 / 0.94 | 0.83 / 0.88 |
| TranscriptFormer 7 | 0.66 | 0.77 | 0.70–0.72 (1,073–1,125 alive of 2,048) | 0.69 / 0.94 | 0.76 / 0.90 |
| UCE 16 | 0.66 | 0.70 | 0.69–0.70 | 0.81 / 0.88 | 0.68 / 0.73 |
| UCE 22 | 0.61 | 0.74 | 0.65–0.68 | 0.75 / 0.63 | 0.75 / 0.68 |

  Median number of TFs per linked feature is 1–2 for every dictionary and null in every model; 29–51 % of learned features are
  linked to exactly one TF (random ×256: 43–52 %); a control TF is enriched in ≤ 2.3 % of the features of any learned
  dictionary and ≤ 0.8 % of the random ×256 directions (6 % = 1 of 16 for one fitted random set). Random directions have
  a ChIP link as often as, or more often than, learned features in all three models (the 256 covariance-matched
  directions exceed the SAE fraction in 5 of 6 model × layer cases and are equal at UCE layer 22).

**(iii) ChIP enrichment vs steering effectiveness E** (Spearman, n = 20 tier-2 features per cell; p in brackets;
tier-2 tables `results/report/<run>[_native]_tier2_features.csv`):

| model, layer | PCA | ICA | SAE (seed 0) | for comparison, AUROC vs E (same rows) |
|---|---|---|---|---|
| Geneformer 5 | 0.28 (0.23) | 0.18 (0.45) | 0.11 (0.64) | 0.57 / 0.39 / 0.57 |
| Geneformer 8 | −0.28 (0.24) | 0.00 (1.00) | −0.21 (0.37) | 0.47 / 0.39 / 0.68 |
| TranscriptFormer 3 | 0.09 (0.70) | 0.11 (0.64) | 0.20 (0.41) | 0.28 / 0.62 / 0.81 |
| TranscriptFormer 7 | 0.24 (0.31) | −0.36 (0.12) | 0.03 (0.91) | 0.53 / 0.77 / 0.51 |
| UCE 16 | 0.02 (0.93) | 0.20 (0.40) | −0.22 (0.34) | 0.68 / 0.79 / 0.73 |
| UCE 22 | 0.05 (0.83) | **0.60 (0.005)** | −0.05 (0.82) | 0.69 / 0.79 / 0.58 |

  17 of the 18 new correlations are not significant (range −0.36 to +0.28, mixed signs). The one exception is UCE layer
  22 ICA (ρ = 0.60, p = 0.005, uncorrected; 27 tests over the four models, Bonferroni threshold 0.0019), where the number
  of enriched TFs also correlates with E (0.64). Hallmark enrichment on the same rows: −0.39 to +0.21, none significant.
  The AUROC of the feature, by contrast, correlates with E in 15 of the 18 cases at p < 0.05. Conclusion unchanged: ChIP annotation
  strength does not predict steering.

### A3 (other models): steering vs ChIP targets

Tier-1 additive steering, α by the two-fold rule, activation / TCR-program genes removed, 1,000 matched draws. **The
read-outs are not the same quantity** (table above): the z-scores compare a set's mean change to matched random sets in
each model's own units, so sign and rank are comparable across models, magnitudes only loosely. The measured row is the
same data restricted to each model's panel and is flat for all (activation sets max z 1.3–1.4, mean 0.15; TCF7 −2.3 to
−2.6, CTCF −1.8 to −1.9).

| | scGPT 5 / 7 / 9 | Geneformer 5 / 8 | TranscriptFormer 3 / 7 | UCE 16 / 22 |
|---|---|---|---|---|
| read-out on real cells ("decoder, real"): ρ vs measured | 0.59 | 0.32 (p = 0.19) | 0.35 (0.15) | 0.26 (0.27) |
| diff-of-means: ρ vs measured (p) | 0.27 / 0.42 / 0.46 | 0.32 (0.18) / 0.17 (0.48) | 0.23 (0.34) / 0.19 (0.42) | 0.44 (0.06) / 0.46 (0.05) |
| SAE top-10 | 0.31 / 0.34 / 0.67 | −0.13 (0.60) / 0.24 (0.33) | 0.35 (0.14) / 0.46 (0.04) | 0.54 (0.02) / 0.61 (0.01) |
| PCA top-10 / ICA top-10 | 0.47, 0.38, 0.23 / 0.31, 0.45, 0.44 | 0.20, 0.41 / 0.08, 0.41 | 0.31, 0.37 / 0.20, 0.31 | 0.44, 0.49 / 0.51, 0.55 |
| random directions | −0.11 / 0.30 / 0.35 | −0.21 / **−0.56 (0.01)** | −0.02 / −0.31 | −0.40 / −0.34 |
| activation sets with z > 2 (of 12): diff-of-means | 1 / 2 / 3 | 1 / 0 | 0 / 0 | 0 / 0 |
| … SAE top-10 | 1 / 1 / 1 | 0 / 0 | 0 / 0 | 2 / 4 |
| … random | 0 / 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| mean \|z\| of the 4 control sets, diff-of-means | 1.9 / 1.1 / 0.8 | 1.2 / 1.3 | 1.1 / 0.9 | 1.1 / 1.1 |
| tier 3, SAE clamp top-10: ρ (p); activation sets z > 2 | not run | 0.31 (0.19) / 0.27 (0.27); 1 / 0 | 0.41 (0.08) / 0.41 (0.08); 0 / 0 | 0.61 (0.01) / 0.59 (0.01); 3 / 3 |

(n = 19 TF sets per correlation; SAE = mean of 5 seeds, random = 6 draws. Tables `steer_z_L*.csv`,
`steer_z_tier3_L*.csv`, `steer_vs_measured{,_tier3}.csv`; per-model heat maps `chipseq_steering_targets{,_tier3}_L*.png`
in `results/chipseq/<run>/`.)

* **Geneformer.** Additive steering barely moves this model (REPORT §5.16), and that shows here: no activation set
  rises under diff-of-means or any top-10 combination at layer 8 (diff-of-means: RELA −2.1, GATA1 +2.5), steered
  profiles do not agree with the measured one (ρ −0.13 to 0.41, none p < 0.05 for the combinations; ICA top-1 0.51,
  p = 0.03), and random directions are negatively correlated with it. The SAE clamp intervention (tier 3, top-10
  latents clamped) gives a more activation-like profile — BATF 2.6 / 1.7, JUNB 1.9 / 1.8, NFATC2 1.8 / 1.4, TCF7 −3.4,
  LEF1 −2.9 / −2.5, CTCF −3.3 / −3.0 at layers 5 / 8 — but also MYC −4.2 at both layers, and its rank agreement with
  measured is not significant (0.31, 0.27). Geneformer's own read-out for real cells has FOXO1 / TCF7 / LEF1 / CTCF at
  −2.6 to −3.9 and BATF +2.9, i.e. the clamp profile resembles the model's prior more than the data.
* **TranscriptFormer.** No activation set reaches z > 2 for diff-of-means or any top-10 combination; the steered
  profiles consist of resting and control sets going down (diff-of-means L3: TCF7 −2.2, LEF1 −2.5, CTCF −2.4; L7: −1.4,
  −1.2, −1.0) plus STAT5A / FOS down. Agreement with measured is 0.19–0.46 and reaches p < 0.05 only for SAE top-10
  (0.46) and ICA top-1 (0.48) at layer 7. The probe direction at layer 3 raises RELA, BATF, NFATC2, STAT5B (z 2.4–3.3).
* **UCE.** The most consistent agreement of the four models: 7 of 8 additive directions at layer 22 (all but the probe,
  p = 0.053) and the clamp have ρ 0.46–0.65 with p < 0.05; SAE top-10 raises STAT5B (3.2 / 4.0), BATF (2.2 / 2.6), NFATC2 (1.9 / 2.1) and,
  at layer 22, RELA (2.4), and lowers TCF7 / LEF1 / CTCF (−1.2 to −2.8). Not as expected: FOXO1 targets fall strongly
  (−3.0 to −4.1; measured −1.1) and STAT5A targets fall (−1.7 to −3.0; measured −0.1) for diff-of-means, the top-10
  combinations and the clamp, as they do in the read-out on real cells (FOXO1 −4.2, STAT5A −1.3), and that read-out agrees with measured less (0.26) than the steered profiles do.
  Random directions: 0 sets with z > 2, ρ −0.40 / −0.34.
* In all three models random directions raise no activation set (0 of 12 at every layer) and the control sets have mean
  |z| 0.26–0.68 for random directions vs 0.35–1.95 for the steering directions, as in scGPT.
* The scGPT finding "diff-of-means / top-10 raise NF-κB and NFATC2 targets and lower TCF7 targets" is therefore
  reproduced in part only: TCF7 / LEF1 down in all models under the combinations or the clamp; NFATC2 / BATF up in UCE
  and under the Geneformer clamp; NF-κB (RELA) up only in UCE layer 22; NFKB1 in none.

### A4 (other models): Katko multiome

Per-model Katko feature activities from `results/multiome/<run>_L<layer>/` (same 24,000 nuclei and 16 strata, same
chromatin scores, 200 permutations) → `results/chipseq/<run>/multiome_katko_L<layer>/`. The ChIP accessibility scores
are model-independent (`score_sanity.csv` identical to scGPT's).

Top-1 activation feature, sign-adjusted within-stratum ρ with ChIP-target accessibility:

| | BATF | NFATC2 | JUNB | IRF4 | RELA | MYC | FOXO1 | TCF7 | CTCF | GATA1 | HNF4A |
|---|---|---|---|---|---|---|---|---|---|---|---|
| scGPT L7 diff-of-means / PCA | 0.13 / 0.14 | 0.13 / 0.12 | 0.11 / 0.12 | 0.09 / 0.10 | 0.04 / 0.04 | 0.05 / 0.05 | 0.02 / 0.04 | −0.01 / 0.00 | −0.02 / −0.01 | 0.05 / 0.06 | 0.04 / 0.05 |
| Geneformer L8 diff-of-means / PCA | 0.14 / 0.13 | 0.11 / 0.09 | 0.15 / 0.14 | 0.15 / 0.14 | 0.08 / 0.08 | 0.03 / 0.03 | **0.13 / 0.13** | 0.04 / 0.04 | 0.06 / 0.06 | **0.12 / 0.12** | 0.09 / 0.09 |
| … SAE (5 seeds, range) | 0.14–0.19 | 0.10–0.11 | 0.12–0.17 | 0.12–0.16 | 0.06–0.09 | 0.04–0.05 | 0.08–0.12 | 0.02–0.04 | 0.03–0.06 | 0.08–0.12 | 0.06–0.09 |
| … random / random_cov | 0.09 / 0.12 | 0.07 / 0.11 | 0.11 / 0.13 | 0.10 / 0.13 | 0.07 / 0.06 | 0.02 / 0.04 | 0.10 / 0.10 | 0.03 / 0.03 | 0.05 / 0.04 | 0.08 / 0.10 | 0.07 / 0.08 |
| TranscriptFormer L7 diff-of-means / PCA | 0.14 / 0.14 | 0.07 / 0.12 | 0.14 / 0.13 | 0.14 / 0.12 | 0.07 / 0.05 | 0.03 / 0.06 | 0.11 / 0.08 | 0.03 / 0.03 | 0.05 / 0.03 | 0.11 / 0.08 | 0.09 / 0.07 |
| … ICA | −0.06 | 0.00 | −0.10 | −0.11 | −0.09 | −0.02 | −0.16 | −0.07 | −0.11 | −0.10 | −0.07 |
| … SAE (5 seeds, range) | 0.03–0.13 | 0.00–0.12 | 0.00–0.14 | −0.01–0.12 | −0.03–0.06 | 0.00–0.08 | −0.07–0.06 | −0.03–0.03 | −0.06–0.05 | −0.05–0.08 | −0.03–0.06 |
| … random / random_cov | 0.15 / 0.12 | 0.08 / 0.06 | 0.15 / 0.13 | 0.16 / 0.13 | 0.08 / 0.07 | 0.02 / 0.02 | 0.12 / 0.10 | 0.04 / 0.03 | 0.06 / 0.05 | 0.12 / 0.09 | 0.10 / 0.07 |
| UCE L16 diff-of-means / PCA | 0.14 / 0.12 | 0.12 / 0.14 | 0.12 / 0.10 | 0.11 / 0.09 | 0.08 / 0.04 | 0.06 / 0.08 | 0.05 / 0.04 | 0.02 / 0.01 | 0.02 / 0.02 | 0.06 / 0.06 | 0.04 / 0.03 |
| … ICA | 0.04 | −0.02 | 0.02 | 0.03 | −0.01 | −0.02 | 0.00 | −0.01 | −0.01 | 0.01 | 0.02 |
| … SAE (5 seeds, range) | 0.06–0.13 | 0.02–0.12 | 0.03–0.11 | 0.03–0.10 | 0.01–0.07 | 0.01–0.06 | −0.02–0.04 | −0.01–0.03 | −0.01–0.02 | −0.02–0.05 | −0.01–0.04 |
| … random / random_cov | 0.00 / 0.06 | 0.01 / 0.08 | −0.02 / 0.05 | −0.02 / 0.04 | −0.05 / 0.04 | 0.02 / 0.06 | −0.05 / 0.00 | 0.00 / 0.01 | −0.04 / 0.01 | −0.02 / 0.01 | −0.02 / −0.01 |

Mean sign-adjusted ρ over the top-10 features, activation / resting / control TF sets:

| | diff-of-means (n = 1) | PCA | ICA | SAE | random / random_cov |
|---|---|---|---|---|---|
| scGPT L7 | 0.070 / 0.001 / 0.023 | 0.018 / −0.016 / −0.001 | 0.018 / −0.005 / 0.002 | 0.036 / −0.010 / 0.008 | — |
| Geneformer L8 | 0.105 / 0.079 / 0.075 | 0.106 / 0.083 / 0.076 | 0.100 / 0.073 / 0.068 | 0.084 / 0.059 / 0.059 | 0.070 / 0.061 / 0.051 ; 0.052 / 0.031 / 0.035 |
| TranscriptFormer L7 | 0.092 / 0.065 / 0.072 | 0.011 / −0.003 / 0.005 | −0.005 / −0.006 / −0.006 | 0.033 / 0.002 / 0.012 | 0.024 / 0.010 / 0.017 ; 0.063 / 0.045 / 0.050 |
| UCE L16 | 0.087 / 0.029 / 0.039 | 0.030 / 0.016 / 0.016 | 0.022 / 0.009 / 0.012 | 0.051 / 0.018 / 0.025 | 0.019 / 0.006 / 0.008 ; 0.030 / 0.006 / 0.010 |

Per method (alive features):

| | PCA | ICA | SAE (5 seeds) | random / random_cov (16) | random ×256 |
|---|---|---|---|---|---|
| ≥ 1 significant ChIP link (BH q < 0.05): Geneformer / TranscriptFormer / UCE | 1.00 all | 1.00 all | 1.00 / 0.85–0.87 / 0.97–0.98 | 1.00 all | 1.00 all |
| max-T permutation p < 0.05 | 0.99 / 1.00 / 0.99 | 1.00 / 1.00 / 0.99 | 0.97–0.98 / **0.77–0.80** / 0.92–0.94 | 1.00 all | 1.00 all |
| median max \|ρ within\| (null 95 %: 0.019) | 0.116 / 0.092 / 0.068 | 0.097 / 0.083 / 0.067 | 0.061–0.062 / 0.035–0.036 / 0.042–0.043 | 0.107, 0.091 / 0.080, 0.104 / 0.065, 0.106 | 0.111 / 0.093 / 0.072 |
| median number of TFs linked (of 19) | 18 / 16 / 15 | 17 / 15 / 14.5 | 17 / 11 / 11 | 16–18 / 16–18 / 14–16 | 18 / 16 / 15 |

* BATF, JUNB, IRF4 and NFATC2 targets are again the most positive for the dense top features in every model
  (ρ ≈ 0.10–0.19). The **group contrast is weaker than in scGPT**: in Geneformer and TranscriptFormer the top features
  correlate almost as much with resting (FOXO1 0.08–0.13) and control sets (GATA1 0.08–0.12, HNF4A 0.06–0.10) as with
  activation sets (ratio of the activation to the control group mean ≈ 1.3–1.4 for diff-of-means vs 3.0 in scGPT and 2.2 in UCE), i.e. these features
  track a general accessibility axis of the ChIP scores rather than activation-factor targets specifically.
* TranscriptFormer's ICA top feature and one SAE seed have the opposite sign; UCE's ICA top feature is ≈ 0.
* Per method the scGPT outcome holds: every random direction has a significant ChIP-accessibility link in every model,
  with effect sizes equal to PCA / ICA and 1.5–3 times those of SAE features; links are unspecific (11–18 of 19 sets).
  SAE features fail the permutation test more often than random directions (TranscriptFormer 20–23 %, UCE 6–8 %).

### Do the scGPT conclusions hold?

| conclusion | Geneformer | TranscriptFormer | UCE |
|---|---|---|---|
| ChIP sets label the activation axis (MYC / RELA / STAT5B vs TCF7 / BATF; controls not enriched) | yes | yes | yes (TCF7 absent for SAE at L22) |
| random directions pass at the same rate (A2 ii, A4) | yes | yes | yes |
| no separation of methods | yes | yes | yes |
| ChIP enrichment does not predict steering (A2 iii) | yes (6 / 6 n.s.) | yes (6 / 6 n.s.) | 5 / 6 n.s.; ICA L22 ρ = 0.60, p = 0.005 uncorrected |
| steering raises NF-κB / NFAT targets, lowers TCF7 (A3) | no for additive steering; BATF / NFATC2 up and TCF7 down only under SAE clamp | TCF7 / LEF1 down only; no activation set z > 2 | partly: STAT5B / BATF / NFATC2 (RELA at L22) up, TCF7 down; ρ vs measured 0.44–0.61 |
| random directions raise no activation set (A3) | yes (0 / 12) | yes (0 / 12) | yes (0 / 12) |

### Limitations specific to the other models

* A3 compares different read-outs (expression bins, logits, log-shares, detection logits) on different gene panels; the
  measured reference is nearly flat, so all ρ rest on 19 sets of which only TCF7 (and CTCF) move in the data. No
  multiple-testing correction was applied to the ρ p-values (10 methods × 2–3 layers × 4 models).
* Two layers per model, chosen by the steering analysis; A4 uses one layer per model (the Katko extraction layer),
  which for UCE (16) is not the layer where steering agrees best with measured (22).
* A2 (iii) uses SAE seed 0 only and n = 20; tier-2 E for TranscriptFormer is from the `_native` read-out.
* TranscriptFormer layer 7 has only 1,073–1,125 alive SAE latents per seed on the train cells (1,510–1,617 on Katko).
* Tier 3 was not run for scGPT here, so the clamp row has no scGPT reference.
* All limitations listed above (cell lines, binding ≠ regulation, non-matched background, set overlap) apply unchanged.

Files: `results/chipseq/{tcell_geneformer,tcell_transcriptformer,tcell_uce}/` (`annot_L*/`, `annot_*.csv`,
`steer_z*`, `steer_vs_measured{,_tier3}.csv`, `chipseq_steering_targets*_L*.{png,pdf}`, `multiome_katko_L*/`),
`results/chipseq/cross_model_summary.csv`, `results/report/figs/chipseq_cross_model.{png,pdf}`,
`scripts/14_cross_model_chipseq_multiome.py`, `logs/cx_*`. Reproduce (Geneformer; others analogous):
```
for l in 5 8; do sbatch --job-name=cx_A2 scripts/slurm/cpu.sbatch scripts/13_chipseq_annotate.py --run tcell_geneformer --layer $l; done
PYTHONPATH=src python scripts/13_chipseq_annot_summary.py 5,8 --run tcell_geneformer          # TranscriptFormer: 3,7 --tag _native
sbatch --job-name=cx_A3 scripts/slurm/cpu.sbatch scripts/13_chipseq_steering.py --run tcell_geneformer --layers 5,8 --fig_layer 8 [--tier 3]   # TranscriptFormer: --tag _native
sbatch --job-name=cx_A4 scripts/slurm/cpu.sbatch scripts/13_chipseq_multiome.py --run tcell_geneformer --layer 8
PYTHONPATH=src python scripts/14_cross_model_chipseq_multiome.py
```
