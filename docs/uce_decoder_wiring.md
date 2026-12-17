# Provenance of the UCE binary-decoder input wiring

`UCEWrapper.predict_from_cell_emb` (`src/scsteer/models/uce_wrapper.py`) computes

    logit = binary_decoder([ gene_embedding_layer(pe_embedding[g]) ; cell_emb ])

i.e. GENE half first, gene token embedding raw (not L2-normalised), cell half = unit-norm `X_uce`. Upstream's
`TransformerModel.predict` stacks `(cell, gene)`. This note records what the public record says about the
training-time wiring and how strongly the data discriminate between wirings. Numbers:
`results/report/uce_decoder_wiring_provenance.json` (script `scripts/uce_decoder_wiring_provenance.py`).
Sources accessed 2026-12-11.

## 1. Public record

**Upstream repository (snap-stanford/UCE) — inference only, no call site.** All six branches (`main`,
`add_license`, `fix-requirements`, `lit_eval`, `new_species_token_fix`, `packaging`) and the full history (51
commits, `git log --all -S`) were searched for `binary_decoder`, `gene_embedding_layer`, `.predict(`, `hstack`,
BCE. The decoder appears only in its definition; nothing in the repository ever calls it (`evaluate.py`,
`eval_data.py`, the notebooks and `lit_eval`'s `trainer.predict` only produce embeddings). `model.py` L110-113:

    def predict(self, cell_embedding, gene_embeddings):
        gene_embeddings = self.gene_embedding_layer(gene_embeddings)
        dec = self.binary_decoder \
            (torch.hstack((cell_embedding, gene_embeddings)))

So the cell-first order is documented only by an inference helper that upstream itself never exercises.
Training code is confirmed unreleased: issue [#3](https://github.com/snap-stanford/UCE/issues/3) ("We're not
planning on releasing a training script as of now"), issue [#25](https://github.com/snap-stanford/UCE/issues/25)
("we do not plan on releasing code to train the entire model"). No issue discusses the decoder input (search hits
for "decoder"/"binary_decoder": #58, #26, both about loading/`output_dim`). `snap-stanford/UCE_decoder` is a
separate ZINB decoder on `X_uce`; `yhr91/uce_reproduce` is analysis notebooks; helical's reimplementation copies
`predict` verbatim and has no training code.

**Paper — training-time description, notation only.** bioRxiv 10.1101/2023.11.28.568918 (v. 2024-10-06), Methods
"Model training", l. 494-503 (the Nature version, 656:183-191, 2026, https://www.nature.com/articles/s41586-026-10689-z,
carries the same eq. 6; it was read through a summarising fetch, not verbatim):

> the cell embedding vector h^i_emb is individually concatenated with every gene g within both G^{L+}_i and
> G^{L-}_i. These concatenated vectors then serve as input to a feedforward multilayer perceptron (MLP) [...]
> p'_g = MLP(p_g) (5)   z^i_g = [h^i_cell || p'_g] (6)   where || denotes the concatenation operation and p'_g
> is the compressed protein embedding.

This establishes that at training time the gene enters AFTER an MLP compression (`gene_embedding_layer`; the raw
5120-d embedding cannot enter the 2560-wide first Linear anyway). It writes the cell first, like `predict`; it is
mathematical notation and says nothing about normalisation of p_g.

**Code lineage — the only public training-time call site.** `ArcInstitute/state` (the State embedding model,
UCE's successor by the same authors; not UCE's training script). Its first commit
([264065c, 2024-07-28, `model.py`](https://github.com/ArcInstitute/state/blob/264065c660d6fe1cd22927c90751e94516283b17/model.py))
contains, in one class, UCE's `predict` verbatim (L185-189, cell first, never called) and the training step
(L192-219):

    cell_outputs_X_pe = self.pe_embedding(cell_outputs_X_pe.long())
    batch_sentences = nn.functional.normalize(batch_sentences, dim=2) # Normalize token outputs now ...
    _, embedding = self.forward(batch_sentences, mask=mask)
    X = cell_outputs_X_pe
    X = self.gene_embedding_layer(X)
    embs = embedding.unsqueeze(1).repeat(1, X.shape[1], 1)
    combine = torch.cat((X, embs, dataset_num_emb), dim=2)
    decs = self.binary_decoder(combine)
    loss = criterion(input=decs.squeeze(), target=Y)

Current HEAD (9bbfe78, `src/state/emb/nn/model.py` L225/245/394/402) is the same: `combine = torch.cat((X, z), dim=2)`.
So where the authors' training code is visible, the decoder is fed **[gene_embedding_layer(raw pe) ; unit-norm
cell embedding]** — gene first, after the gene MLP, loss-gene tokens not L2-normalised (only sentence tokens
are) — while the cell-first `predict` sits next to it as dead code. These are exactly the three properties of the
wrapper's wiring. Caveat: State is a later model with a different decoder; that UCE's 2023 training step had the
same line is an inference from lineage, not a documented fact.

**Not accessible:** UCE's own training script (never released).

## 2. Tests (both checkpoints; 200 permutations)

Statistics: (i) pbmc3k mean AUROC of the logit of 15 marker genes vs cell type; (ii) T-cell ceiling Spearman of
(activated − resting mean logit) vs measured logFC over 11,004 genes, test donor (val in JSON); (iii) pbmc3k
per-cell AUROC expressed vs non-expressed over 8,008 genes, against cell-independent priors. Null: permute which
gene each decoder column belongs to (empirical p floor 1/201 = 0.005). "Before `gene_embedding_layer`" is not
scorable (5120-d ≠ 1280-d); the alternative gene map scored is the transformer's input `encoder`.

| ckpt | wiring | marker AUROC (null max / p99; p) | T-cell rho test (null max; p) | per-cell AUROC | frac cells > LOO freq prior (0.838) | cell-specific residual AUROC |
|---|---|---|---|---|---|---|
| 33l | **[gene;cell], gene_embedding_layer, raw** (wrapper) | **0.976** (0.642 / 0.626; 0.005) | **0.602** (0.029; 0.005) | **0.859** | **0.998** | 0.604 |
| 33l | [gene;cell], gene_embedding_layer, l2 | 0.901 (0.662; 0.005) | 0.442 (0.022; 0.005) | 0.751 | 0.003 | 0.570 |
| 33l | [gene;cell], encoder, raw / l2 | 0.542 / 0.516 (p 0.09 / 0.18) | −0.046 / −0.017 | 0.496 / 0.500 | 0 | 0.50 |
| 33l | [cell;gene], gene_embedding_layer, raw | 0.479 (0.535; 0.69) | 0.068 (0.028; 0.005*) | 0.529 | 0 | 0.498 |
| 33l | [cell;gene], gene_embedding_layer, l2 (literal `predict`) | 0.462 (0.535; 0.72) | 0.045 (0.027; 0.005*) | 0.457 | 0 | 0.499 |
| 33l | [cell;gene], encoder, raw / l2 | 0.471 / 0.451 | 0.071 / 0.024 | 0.516 / 0.496 | 0 | 0.50 |
| 4l | **[gene;cell], gene_embedding_layer, raw** (wrapper) | **0.979** (0.653 / 0.640; 0.005) | **0.575** (0.027; 0.005) | **0.853** | **0.996** | 0.598 |
| 4l | [gene;cell], gene_embedding_layer, l2 | 0.929 (0.660; 0.005) | 0.456 (0.032; 0.005) | 0.723 | 0.000 | 0.554 |
| 4l | [gene;cell], encoder, raw / l2 | 0.490 / 0.498 | −0.078 / −0.082 | 0.487 / 0.479 | 0 | 0.50 |
| 4l | [cell;gene], gene_embedding_layer, raw | 0.470 (0.537; 0.56) | −0.047 | 0.624 | 0 | 0.499 |
| 4l | [cell;gene], gene_embedding_layer, l2 (literal `predict`) | 0.524 (0.628; 0.19) | −0.083 | 0.630 | 0 | 0.497 |
| 4l | [cell;gene], encoder, raw / l2 | 0.484 / 0.512 | −0.036 / −0.063 | 0.513 / 0.556 | 0 | 0.50 |

- The wrapper wiring is far outside the null on both statistics and both checkpoints: marker AUROC 0.976 / 0.979
  vs null maxima 0.642 / 0.653 (z ≈ 8), rho 0.60 / 0.58 vs null maxima 0.03 (z > 60); it also survives a stricter null
  that only exchanges genes within a detection-rate decile (marker null max 0.67 / 0.71; rho null max 0.19 / 0.17;
  all p = 0.005, the floor for 200 draws).
- Every cell-first wiring is inside the marker null on both checkpoints, and its cell-specific residual AUROC is
  0.50: it carries no information about which cell it is looking at. (*) The small positive rho of cell-first on
  33l (0.05-0.09) exceeds the unstratified null but not the detection-stratified one (p 0.11-0.37), and has the
  opposite sign on 4l — an abundance artefact, not signal.
- Check independent of the project's data choices: the wrapper wiring beats the leave-one-cell-out pbmc3k
  detection-frequency prior (mean 0.859 vs 0.838 on 33l, 0.853 vs 0.838 on 4l) in 99.8% / 99.6% of cells, beats
  an external-dataset frequency prior (0.787) and its own cell-independent mean logit (0.828) in 100% of cells.
  The margin over the in-distribution frequency prior is small (+0.02): most of per-cell AUROC is gene
  frequency, as expected for a detection head. No other wiring beats the prior (best: gene-first with L2 tokens,
  0.75 / 0.72, < prior in > 99% of cells).
- L2-normalising the gene token under gene-first keeps the marker signal (0.90 / 0.93) but is uniformly worse
  than raw, consistent with the State training step, where loss-gene tokens are not normalised.

## 3. Conclusion

- **Established by documents:** gene enters after `gene_embedding_layer` (paper eq. 5; dimensions). UCE's own
  training call site is not public. The paper's notation and the never-called `predict` write the cell first; the
  only public training code in the lineage writes the gene first with raw tokens.
- **Established by test:** of the 8 dimensionally possible wirings only gene-first through `gene_embedding_layer`
  is informative, identically on two independently trained checkpoints, at p ≤ 0.005 (permutation floor) on every
  statistic; cell-first is indistinguishable from a permuted gene assignment.
- **Confidence:** high that [gene ; cell] with raw tokens is the layout the published weights were trained with
  and that upstream `predict` is a stale helper; this is convergent (lineage code + two checkpoints), not a
  first-hand citation of UCE's training script, so the wrapper is left unchanged and the residual uncertainty is
  only whether some further untested input detail (beyond order / gene map / token norm) would do better still.
