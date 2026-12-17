# Literature review: steering-based evaluation of interpretability methods in single-cell foundation models

Search date: 2026-12-09.

**Provenance tags.** Every claim carries one of:

- **[R]** read this session from the primary source (paper HTML, the authors' repo/config, or a publisher/preprint API record).
- **[R2]** read this session, but only from a secondary source (search-result excerpt, aggregator summary, abstract listing). Treat as probably right, verify before citing a number.
- **[M]** from memory, not verified this session.

**Access failures (not read in full).** bioRxiv full text, OpenReview, PMC, GEO and nature.com all blocked automated fetches (HTTP 403 / CAPTCHA / login redirect). Consequently the *methods sections* of Pedrocchi et al., Shahsavand et al., Yanovsky and Chernomoretz, and all of the T-cell dataset papers were **not** read directly. What is reported for them comes from abstracts, the authors' code repositories, and aggregator pages, and is tagged accordingly.

---

## (a) What each key paper did

### 1. Pedrocchi, Barkmann, Joudaki, Boeva. "Sparse Autoencoders Reveal Interpretable Features in Single-Cell Foundation Models"

bioRxiv 10.1101/2025.10.22.681631 (v1 2025-10-23, v2 2026-03-02, v3 2026-06-16); ICLR 2026 Gen2 workshop poster. [R: bioRxiv API, ICLR page]

- **Models.** scGPT, scFoundation, Geneformer (V2 per the repo). [R: abstract, repo README]
- **Activations.** Residual stream of a transformer block, read "after that layer's final normalization", at **gene-token** positions (not CLS). Config layers are 0-based; paper layer L = `sae.target_layer = L-1`. [R: repo README]
- **Layer.** Layer 10 of 12 for representation analysis, **layer 5 for steering**; a layer sweep over 1-12 found middle layers (5-8) gave the highest steering efficacy. [R2: aggregator summary of an earlier version] The repo default `target_layer: 10` is consistent. [R: `config/sae/batchtopk.yaml`]
- **SAE.** BatchTopK is the default and "used in the paper"; Matryoshka, standard (L1) and gated are also implemented. Repo defaults: **k = 10, lr = 1e-4, warmup 0, seed 42**, `dictionary_multiplier: 1` (dict size = multiplier x activation_dim, i.e. 512 for scGPT at the default). [R: repo configs] **Caveat:** these are repo defaults; the dictionary size and k used for the paper's figures were not confirmed.
- **Training data.** 250 gene tokens sampled per cell, batches of 8,192; CellXGene Census (>37M healthy cells) for feature analysis; COVID-19 PBMC (422,220 cells, 16 cell types); pancreas/lung/immune integration benchmarks (Luecken 2022). [R2] Total SAE training tokens: not found.
- **Annotation.** Feature-vs-label scoring by **AMI** (and F1) between max-pooled per-cell feature activation and cell-type/batch labels; gene-level selectivity; pathway enrichment against MSigDB H, C2, C5 using `blitzgsea`; GO and PanglaoDB over-representation. [R: repo README; R2 for GO/PanglaoDB] Of 100 randomly inspected scGPT features: 26 cell type, 29 biological process, 7 curated gene set, 2 batch, ~36% uncharacterised. [R2]
- **Steering, two modes.** [R: `config/steer.yaml`, README]
  - `suppress`: clamp selected features to **-2.0** wherever they fire (30 batch features in the default config). Used for batch removal.
  - `induce`: write selected features onto a random **fraction f of each cell's gene tokens** at **v x the feature's maximum activation**; sweep f in 0.1-0.7 and v in 1.0-2.0. Used for drug features.
  - `add_reconstruction_error=true` keeps the SAE residual so only the clamped directions change. Modified tokens continue through the remaining layers.
- **Steering measurement.** Batch suppression: scIB-style integration total score. Pancreas: fine-tuned scGPT 0.50 unsteered, **0.69 steered** (batch 0.72, bio 0.67), 0.65 with a DAR baseline, scVI 0.93. Lung: 0.82 steered vs 0.73. [R2] Drug induction (Tahoe data, DMSO control): f and v are selected to minimise a weighted mean of |1-CMS| and |1-DAS| (weights 0.5 / 0.8) over training cell lines with kNN k=15, then scored on **six held-out cell lines** whose treated cells were excluded from SAE training; dose-response is plotted against `drugconc`. [R: `config/score_perturbation.yaml`] **The definitions of CMS and DAS were not found**; do not guess them.
- **Headline.** Features carry biological and technical signal even in pre-trained models; encoding differs by model; batch suppression improves integration while preserving biology; activating drug features moves control cells toward drug-treated states "in a concentration-dependent manner". [R: abstract]
- **Not found:** any comparison against PCA / ICA / difference-of-means steering.

Code: https://github.com/BoevaLab/sae-for-scFMs

### 2. Kendiukhov. SAE atlas of Geneformer and scGPT

**Title mismatch.** No paper with the title "Sparse autoencoders reveal interpretable cell-type programs in single-cell foundation model representations" was found. The matching Kendiukhov 2026 paper is "Sparse autoencoders reveal organized biological knowledge but minimal regulatory logic in single-cell foundation models: a comparative atlas of Geneformer and scGPT", arXiv 2603.02952. Everything below is that paper. [R: arXiv HTML]

- **Models.** Geneformer V2-316M (18 layers, d=1152) and scGPT whole-human (12 layers, d=512, 8 heads).
- **Activations.** Forward hooks on every layer's output "after the residual connection", at **every gene position**. Geneformer: 4,056,351 positions/layer from 2,000 K562 control cells. scGPT: 3,561,832 positions/layer from 3,000 Tabula Sapiens cells (1,000 each immune / kidney / lung).
- **SAE.** **TopK, 4x expansion, k = 32** (4,608 features/layer Geneformer; 2,048 scGPT). Adam, lr 3e-4, batch 4,096, 5 epochs, MSE. Variance explained 76.8-85.3% (Geneformer), 85.7-93.5% (scGPT). Dead features 0.5% / 0.2%. Totals: 82,525 and 24,527 live features.
- **Annotation.** Top-20 genes per feature by mean activation; one-sided Fisher exact test, BH FDR < 0.05, against GO-BP, KEGG, Reactome, STRING, TRRUST. Annotated: 52.4% (Geneformer), 31.0% (scGPT).
- **Causal test (ablation, not additive steering).** Zero one feature at Geneformer layer 11, propagate through layers 12-17, compare logit change on the feature's target genes vs off-target genes. 50 features x 200 cells: **median specificity ratio 2.36x**, mean 8.98x, 30/50 above 2x; mean target logit change -0.116 vs off-target -0.005. **scGPT layer 7: median 0.98x, 0/50 above 2x**, which the author attributes to feeding uniform proxy expression values (1.0).
- **Independent ground truth.** Replogle K562 CRISPRi, 100 targets x 20 cells; Wilcoxon, BH FDR < 0.05, |effect| > 0.5. 92/100 targets shift some feature, but only **3/48 TFs (6.2%)** show regulon-specific responses (5/48 with a multi-tissue SAE; 0% at layer 0, 8.3% at layer 5, 2.1% at layer 17).
- **Headline.** "Organized biological knowledge but minimal causal regulatory logic."
- Companion: Kendiukhov, arXiv 2603.01752, causal circuit tracing by feature ablation; gene-level CRISPRi directional accuracy 56.4%, read as co-expression rather than causal encoding. [R: abstract]

### 3. Shahsavand et al. "Ground-truth evaluation of sparse autoencoder features on spatial, single-cell and language-model embeddings"

bioRxiv 10.64898/2026.10.27.762296. Abstract only. [R2: aggregator abstract; R: repo README for data and commands]

- **Setup.** Embeddings with known concepts: five spatial-transcriptomics embeddings of two colorectal cancer sections, Geneformer single-cell embeddings (cell lineages as concepts; Pelka 2021, GSE178341), synthetic data with planted cell states, and a small LM residual stream (repo filenames suggest Pythia-70m layer 3, 1M tokens).
- **Findings.** Varimax rotations are almost perfectly reproducible but PCA/varimax/ICA cover at most 3 of 7 lineages and 3 of 8 token classes. Single SAE fits cover more concepts with purer gene programs but **only 27-46% of features reproduce across seeds**. A **consensus over five SAE fits** is 78-98% reproducible; 11-40% of its features carry another lineage's marker genes vs 44-70% for varimax. SAEs miss weak planted states that rotations recover.
- **Recommendation.** Report (i) number of known concepts covered and (ii) purity of gene programs, against **a rotation of the same embedding sparsified to the SAE's sparsity** as the baseline.
- SAE dictionary size, k, Geneformer layer and exact metric formulae: not found (README does not state them). Code: https://github.com/AH-Shah/sae-groundtruth

### 4. Foundation models: what matters for hooking

- **scGPT** (Cui et al., Nat Methods 2024). whole-human checkpoint: 12 layers, d=512, 8 heads [R via Kendiukhov]. Cell embedding is the `<cls>` token; Claye et al. take the 512-d CLS embedding with 1,200 input genes [R via Claye]. Inputs are (gene id, binned expression value) pairs [M]. Practical warning from Kendiukhov: with constant proxy expression values the scGPT feature ablations had no target specificity, so **real binned expression must be fed** [R].
- **UCE** (Rosen et al.). 33-layer transformer, 1280-d cell embedding from a CLS token, genes represented by ESM-2 protein embeddings and sampled by expression, so there is no per-gene expression decoder in the scGPT sense. [M]
- **TranscriptFormer** (Pearce et al., CZI 2025). Generative cross-species model with an autoregressive expression head. [M] Not read this session.
- **Geneformer.** Rank-value encoding, no expression values; V2-316M is 18 layers, d=1152 [R via Kendiukhov].

### 5. Other SAE-on-biology and steering-evaluation work

- **Claye et al.**, arXiv 2510.25807. TopK SAE (Gao et al.) on the **scGPT CLS embedding** (512-d) and scVI latent (50-d). Grid: dict size 1,000-10,000, k 16-160; chosen **dict 5,000, k 80** for scGPT (~10x). Trained on Tabula Sapiens Immune (592,317 cells) and the Cross-tissue Immune Cell Atlas (329,762 cells). R^2 0.995. Annotation by metadata enrichment, counterfactual occlusion gene attribution, blinded expert review and prerank GSEA on GO-BP. About half the concepts were uninterpretable. **No steering.** [R]
- **Yanovsky and Chernomoretz**, ICLR 2026 Gen2 workshop. TopK SAE on layer 12 residual of AIDO.Cell, PBMC3K. ~64% of SAE features get significant GO annotations vs ~34% of raw dimensions. Single-feature amplify/suppress gives symmetric expression shifts; a **contrastive objective finds sparse feature combinations that move CD4+ T cells toward CD8+**. Project log reports latent-space and expression-space objectives find nearly orthogonal solutions, and a negative result on TF->target directionality (TBX21). [R: ICLR abstract and blog index] Hyperparameters and metrics not found.
- **Schuster**, arXiv 2410.11468 (PMLR 311). Vanilla L1 SAE, hidden 10,000 on a 20-d multiDGD latent (L1 1e-3, lr 1e-4, batch 128, 500 epochs), also Geneformer gf-20L-95M (896-d). In simulation, SAEs **did not significantly beat PCA/ICA/SVD** at recovering superposed variables (best correlation 0.74 +/- 0.02 vs 0.72 for PCA); TopK was least robust. scFeatureLens: top-1% vs zero-activation cells, DGE, GO terms of 20-500 genes, p < 0.01; 82.25% of live features annotated. [R]
- **InterPLM** (Simon and Zou), arXiv 2412.12101. ESM-2-8M (6 layers, d=320), 32x expansion (10,240 features), L1 SAE, 5M UniRef50 sequences. Feature-concept linking by **F1 with a held-out split**: pick the best feature per concept on validation, report F1 on test, threshold F1 > 0.5; randomised-weight model yields zero concept features. Steering: clamp in SAE space, **add back the error term**, clamp value in multiples of the feature's max activation (0, 0.5, ... 2x). [R]
- **interpreTFM** (Hu et al.), bioRxiv 10.64898/2026.11.16.767062. SAEs trained on **re-initialised** scGPT and Geneformer marked concepts at levels similar to trained models; recommends checking concept labels against held-out genes and re-initialised models. [R: bioRxiv API abstract]
- **Adams et al.**, "From Mechanistic Interpretability to Mechanistic Biology" (bioRxiv 2025): SAEs on the ESM-2 residual stream. [R2] No Adams et al. paper on *single-cell* FM SAEs was found. Evo 2 SAE work: not located this session.
- **AxBench** (Wu et al.), arXiv 2501.17148. Gemma-2-2B/9B. Steering by addition h + alpha*w; alpha = steering factor x the concept's max activation; **14 factors searched, best chosen per concept on one half of the prompts and evaluated on the other half**. Three judge scores (concept, instruct, fluency; 0-2) combined by **harmonic mean**. Steering: prompting 0.894, ReFT-r1 0.543, **DiffMean 0.239, SAE 0.165**. Detection AUROC: DiffMean 0.942, SAE 0.695. DiffMean = mean(positive) - mean(negative), unit-normalised. [R]
- **CAA** (Panickssery et al.), arXiv 2312.06681. Mean of paired activation differences, added at token positions with a signed coefficient. [R: abstract]
- **SAEBench** (Karvonen et al.), arXiv 2503.09532. Eight metrics; "gains on proxy metrics do not reliably translate to better practical performance"; Matryoshka SAEs do best on disentanglement. [R: abstract]
- TopK SAEs (Gao et al., arXiv 2406.04093), JumpReLU (Rajamanoharan et al., arXiv 2407.14435), BatchTopK (Bussmann et al., arXiv 2412.06410), ActAdd (Turner et al., arXiv 2308.10248). [M]

---

## (b) Steering-evaluation metrics in the literature, and what to adopt

| Metric family | Used by | Adopt as |
|---|---|---|
| Target vs off-target effect ratio | Kendiukhov (logit change on target genes / off-target genes) | **Specificity ratio**: change in target program score / mean absolute change in control programs |
| Harmonic mean of effect, preservation, validity | AxBench (concept / instruct / fluency) | **Composite score** = harmonic mean of effectiveness, specificity, and on-manifold-ness, so no method wins by brute force |
| Coefficient chosen on a split, evaluated on another | AxBench (14 factors), Pedrocchi (f, v on training cell lines, six held-out lines) | Select coefficient per method on held-out **donors**, report on the rest; same search budget for every method |
| Dose-response | Pedrocchi (drug concentration), InterPLM (0-2x max activation) | Monotonicity (Spearman) of program score vs coefficient |
| Distributional match to real perturbed cells | Pedrocchi (kNN-based scores, held-out lines) | kNN/classifier fraction of steered naive cells labelled "activated"; distance to the real activated centroid |
| Preservation of unrelated properties | Pedrocchi (scIB bio-conservation), CAA (capability retention) | Cell-type / donor / cell-cycle probe accuracy before vs after steering |
| Feature-concept F1 on held-out data | InterPLM, Pedrocchi (AMI/F1) | Link features to programs on a validation split, test on another |
| Seed reproducibility, concept coverage, purity | Shahsavand | Report all three for every dictionary; run >= 5 SAE seeds |
| Baselines | Shahsavand (sparsified rotation), InterPLM and interpreTFM (randomised model), AxBench (DiffMean) | Sparsity-matched PCA/ICA, random direction of equal norm, re-initialised model |

**Norm matching** is our own requirement rather than something read from these papers: compare methods at equal perturbation L2 norm (or equal fraction of residual norm), otherwise coefficient scales are incomparable across dictionaries.

**Non-circular design.** Split the gene sets by role. *Selection set*: genes used to pick/label the feature (e.g. immediate-early TCR targets). *Expected-downstream sets*, disjoint from the selection set: MSigDB Hallmark glycolysis, MYC targets V1/V2, mTORC1 signalling, oxidative phosphorylation, E2F targets. *Negative-control sets*: programs that should not move. A steer counts as biologically valid only if downstream sets rise and controls stay flat. Gene overlaps between sets must be removed before scoring. [Design proposal; Hallmark set names from memory.]

---

## (c) Gaps this project fills

1. **No head-to-head steering comparison in scFMs.** Pedrocchi and Yanovsky steer with SAE features only; no source read here compares SAE vs ICA vs PCA vs difference-of-means on the same task. AxBench shows DiffMean beating SAEs in LLMs, and Schuster and Shahsavand show rotations are competitive on recovery, so the outcome is genuinely open.
2. **Specificity is rarely quantified for additive steering.** Kendiukhov's target/off-target ratio is for ablation and failed in scGPT under proxy inputs.
3. **Evaluation is mostly circular.** Features are annotated by gene-set enrichment and then judged by the same genes. Held-out downstream programs and independent perturbation data (Schmidt CRISPRa) are not used in the steering papers read.
4. **Skeptical priors need testing.** Kendiukhov (6.2% TF specificity), Yanovsky (TBX21 negative) and interpreTFM (re-initialised models yield concept features) all suggest co-expression rather than regulation; a re-initialised-scGPT control belongs in our design.
5. **No chromatin-level annotation.** None of the sources read uses paired ATAC to annotate features.
6. **Signal-dependent programs across cell types** (metabolic, NF-kB, interferon) are untested; existing work centres on cell type, batch and drug labels.

---

## (d) Dataset options

| Dataset | Content | Access | Status |
|---|---|---|---|
| Soskic et al. 2022, Nat Genet | 655,349 CD4+ T cells, 119 donors, unstimulated + three activation time points, 38 clusters | DOI 10.1038/s41588-022-01066-3; PMC9197762; lab portal https://trynkalab.sanger.ac.uk/ | Numbers [R: Europe PMC record]; accession not retrieved, may be controlled access [M] |
| Cano-Gamez et al. 2020, Nat Commun | >40,000 naive and memory CD4+ T cells, anti-CD3/CD28 +/- polarising cytokines | DOI 10.1038/s41467-020-15543-y; PMC7156481 | [R2]; accession and time points not retrieved |
| Schmidt et al. 2022, Science | CRISPRa Perturb-seq in primary human T cells, ~70 screen hits and controls; genome-wide CRISPRa/i screens for IL-2 and IFN-g | GEO GSE190604 (sibling GSE190846); processed data on Zenodo; DOI 10.1126/science.abj4008; PMC9307090 | [R2]; cell and donor counts not retrieved |
| Szabo et al. 2019, Nat Commun | >50,000 resting and activated T cells from lung, lymph node, bone marrow, blood | GEO GSE126030; DOI 10.1038/s41467-019-12464-3 | [R2] |
| Katko et al., Cell Reports 2026 (bioRxiv 2025.04.06.646912) | **10x Multiome** time course: naive and memory CD4+, anti-CD3/CD28 at 0, 2.5, 5, 15 h, 4 donors, 16 libraries, 65,862 nuclei | GEO GSE282266; BioProject PRJNA1188017 | [R2: search excerpt and third-party repo]; **verify accession on GEO** |
| E-MTAB-13711 | Multiome (ATAC+RNA) of CD4 T cells, anti-CD3/28, Th1/Th2/Th17/Treg, day 5 only | https://www.omicsdi.org/dataset/biostudies-arrayexpress/E-MTAB-13711 | [R]; no linked publication, cell count not stated |
| GSE230346 | RNA, accessibility and promoter contacts across naive CD4+ activation; likely bulk | GEO GSE230346 | [R2], unverified |
| Replogle K562 CRISPRi | Used by Kendiukhov as perturbation ground truth | via arXiv 2603.02952 | [R] |
| CollecTRI | Signed TF-target regulons from 12 resources (NFKB1, RELA, NFATC1/2, JUN, FOS) | `decoupler.op.collectri(organism='human')`; https://github.com/saezlab/CollecTRI; DOI 10.1093/nar/gkad841 | [R2]; check licence |
| ChIP-Atlas, ENCODE | TF ChIP-seq target genes and peaks | https://chip-atlas.org , https://www.encodeproject.org | [M], not searched successfully |
| MSigDB Hallmark | Glycolysis, MYC targets, mTORC1, OXPHOS, TNFa via NF-kB, IFN response | https://www.gsea-msigdb.org | [M] for set names; used by Pedrocchi (H, C2, C5) [R] |

**How multiome annotates a feature (proposal).** With paired RNA+ATAC nuclei, encode the RNA through the frozen model, get per-cell feature activations, then (i) correlate activation with chromVAR-style motif deviation scores for NF-kB, NFAT, AP-1 across the same nuclei, and (ii) test whether peaks whose accessibility correlates with the feature are enriched for those motifs or ChIP-Atlas peaks. This gives a label derived from a modality the model never saw. The 0 / 2.5 / 5 / 15 h design of the Katko dataset is suited to early-TF programs. [Design proposal; chromVAR from memory.]

---

## (e) References

1. Pedrocchi F, Barkmann F, Joudaki A, Boeva V. Sparse Autoencoders Reveal Interpretable Features in Single-Cell Foundation Models. bioRxiv 2025/2026. https://doi.org/10.1101/2025.10.22.681631 ; https://iclr.cc/virtual/2026/10013722 ; https://github.com/BoevaLab/sae-for-scFMs
2. Kendiukhov I. Sparse autoencoders reveal organized biological knowledge but minimal regulatory logic in single-cell foundation models. arXiv 2603.02952. https://arxiv.org/abs/2603.02952
3. Kendiukhov I. Causal Circuit Tracing Reveals Distinct Computational Architectures in Single-Cell Foundation Models. arXiv 2603.01752. https://arxiv.org/abs/2603.01752
4. Shahsavand A, Forghani S, Akbarzadeh S, Mahdavi Sabet F, et al. Ground-truth evaluation of sparse autoencoder features on spatial, single-cell and language-model embeddings. bioRxiv 2026. https://www.biorxiv.org/content/10.64898/2026.10.27.762296v1 ; https://github.com/AH-Shah/sae-groundtruth
5. Claye C, Marschall P, Ouerdane W, Hudelot C, Duquesne J. Discovering Interpretable Biological Concepts in Single-Cell RNA-seq Foundation Models. arXiv 2510.25807. https://arxiv.org/abs/2510.25807
6. Yanovsky N, Chernomoretz A. Dissecting and Steering Cell Identity in a Single-Cell Foundation Model Using Sparse Autoencoders. ICLR 2026 Gen2 workshop. https://iclr.cc/virtual/2026/10013713 ; https://openreview.net/forum?id=RwERjsvcRy ; https://aido-blog.pages.dev/
7. Schuster V. Can sparse autoencoders make sense of gene expression latent variable models? arXiv 2410.11468; PMLR 311. https://arxiv.org/abs/2410.11468
8. Simon E, Zou J. InterPLM: Discovering Interpretable Features in Protein Language Models via Sparse Autoencoders. arXiv 2412.12101. https://arxiv.org/abs/2412.12101
9. Hu Y, et al. An interpretable framework for decoding transcriptomic foundation models (interpreTFM). bioRxiv 2026. https://doi.org/10.64898/2026.11.16.767062
10. Adams E, et al. From Mechanistic Interpretability to Mechanistic Biology. bioRxiv 2025. (not read; URL not retrieved)
11. Transcoder-based Circuit Analysis for Interpretable Single-Cell Foundation Models. arXiv 2509.14723. https://arxiv.org/abs/2509.14723 (surfaced in search; not read)
12. Wu Z, Arora A, Geiger A, et al. AxBench: Steering LLMs? Even Simple Baselines Outperform Sparse Autoencoders. arXiv 2501.17148. https://arxiv.org/abs/2501.17148
13. Karvonen A, et al. SAEBench. arXiv 2503.09532. https://arxiv.org/abs/2503.09532
14. Panickssery N, et al. Steering Llama 2 via Contrastive Activation Addition. arXiv 2312.06681. https://arxiv.org/abs/2312.06681
15. Gao L, et al. Scaling and evaluating sparse autoencoders. arXiv 2406.04093. [M]
16. Rajamanoharan S, et al. Jumping Ahead: JumpReLU sparse autoencoders. arXiv 2407.14435. [M]
17. Bussmann B, et al. BatchTopK sparse autoencoders. arXiv 2412.06410. [M]
18. Turner A, et al. Activation Addition. arXiv 2308.10248. [M]
19. Cui H, et al. scGPT. Nat Methods 2024. [M]
20. Rosen Y, et al. Universal Cell Embeddings. bioRxiv 2023. [M]
21. Pearce J, et al. TranscriptFormer. bioRxiv 2025. [M]
22. Soskic B, et al. Immune disease risk variants regulate gene expression dynamics during CD4+ T cell activation. Nat Genet 2022. https://doi.org/10.1038/s41588-022-01066-3
23. Cano-Gamez E, Soskic B, et al. Single-cell transcriptomics identifies an effectorness gradient shaping the response of CD4+ T cells to cytokines. Nat Commun 2020. https://doi.org/10.1038/s41467-020-15543-y
24. Schmidt R, et al. CRISPR activation and interference screens decode stimulation responses in primary human T cells. Science 2022. https://doi.org/10.1126/science.abj4008
25. Szabo PA, et al. Single-cell transcriptomics of human T cells reveals tissue and activation signatures in health and disease. Nat Commun 2019. https://doi.org/10.1038/s41467-019-12464-3
26. Katko et al. Gene regulatory network determinants of rapid recall in human memory CD4+ T cells. Cell Reports 2026. https://www.biorxiv.org/content/10.1101/2025.04.06.646912v2
27. Muller-Dott S, et al. Expanding the coverage of regulons from high-confidence prior knowledge (CollecTRI). Nucleic Acids Res 2023. https://doi.org/10.1093/nar/gkad841
