# Evaluating Interpretability Methods Through Activation Steering in Single-Cell Foundation Models

CS294 final project by Shervin Goudarzi, Arshia Nayebnazar, Rishi Athavale and Parshawn Gerafian (UC Berkeley).

We ask whether features that look interpretable in a single-cell foundation model also give effective and
selective control over it. We steer resting CD4 T cells toward the activated state in four frozen models
(scGPT, Geneformer, TranscriptFormer, UCE) with directions from PCA, ICA, sparse autoencoders (SAEs), a
logistic probe and a difference-of-means baseline, and we score every intervention on held-out donors.

## Main findings

- A difference-of-means direction is the best or close to the best method wherever additive steering works.
  Single SAE features are the weakest learned handles. A rerun on 106 donors reproduces this ordering.
- A feature's association with the cell state predicts its steering effect only moderately. Gene-set
  enrichment, ChIP-seq and multiome annotations do not predict it, and random directions pass the same
  annotation tests.
- The best directions pass independent checks: they raise co-regulated programs, transfer to unseen donors
  without re-tuning and agree in sign with CRISPR activation data.
- In Geneformer no additive direction works, and clamping a small set of SAE features is the only
  intervention that steers T-cell activation.
- Dictionaries trained on a 92-million-cell atlas reconstruct better but do not steer better.

## Where to read

| What | Where |
|---|---|
| Paper (NeurIPS format, Overleaf-ready) | [`paper/`](paper), or upload [`paper/neurips_paper.zip`](paper/neurips_paper.zip) to Overleaf |
| Full project report with every analysis | [`REPORT.md`](REPORT.md) |
| Literature review | [`docs/literature.md`](docs/literature.md) |
| Topic write-ups (multiome, ChIP-seq, atlas, UCE decoder, per-model extras) | [`docs/`](docs) |
| Original proposal | `CS294 - Project Proposals.pdf` |

## Repository layout

```
src/scsteer/          model wrappers with steering hooks (scGPT, Geneformer, TranscriptFormer, UCE),
                      dictionaries (PCA, ICA, SAEs), SAE variants, metrics, data loaders
scripts/01..19_*.py   pipeline stages: extract activations, fit dictionaries, select and annotate features,
                      steer, evaluate, aggregate, multiome, atlas, bootstrap, external validation, tables
scripts/data/         dataset download and preparation
scripts/slurm/        gpu.sbatch and cpu.sbatch wrappers and job chains
scripts/run_pipeline.sh   chains stages 2 to 5 with Slurm job dependencies
tests/                model-wrapper and SAE tests
paper/                main.tex, appendix.tex, checklist.tex, references.bib, figures/, scripts/
docs/                 literature review and analysis write-ups
```

## What is not in the repository

`data/`, `models/`, `logs/` and `results/` are gitignored because of their size (about 350 GB in total).
This means the tables that `REPORT.md` and the figure scripts read from `results/report/` are not tracked.
To regenerate them, prepare the data with `scripts/data/`, download the public model checkpoints and run the
pipeline below. All datasets and checkpoints are public, and the paper's appendix lists their sources.

## Running the pipeline

The code expects Python with PyTorch, scanpy and scikit-learn, and a Slurm cluster with GPUs.

```bash
export PYTHONPATH=$PWD/src

# 1. extract activations (GPU)
sbatch --job-name=ex_tcell scripts/slurm/gpu.sbatch scripts/01_extract.py \
    --dataset tcell --tok_per_cell 96 --n_val 8000 --n_test 8000

# 2-5. fit dictionaries, select features, steer, evaluate (run name, dataset, layers, level, tiers)
scripts/run_pipeline.sh tcell_scgpt tcell "1 3 5 7 9 11" token "1" \
    "--indep szabo2019_blood_CD4_act_vs_rest.csv"

# tables and report figures -> results/report/
python scripts/08_report.py

# paper figures and the layer-selected main table
python paper/scripts/make_main_figures.py
python paper/scripts/make_appendix_figures.py
python paper/scripts/layer_selected_table.py
```

Tiers select the set of interventions: 1 for headline directions, 2 for individual features, 3 for SAE
clamping and 4 for the projection clamp. `REPORT.md` section 3 describes the methods and metrics.

## Building the paper

Upload `paper/neurips_paper.zip` to Overleaf and compile `main.tex` with pdfLaTeX and BibTeX, or run
`pdflatex main && bibtex main && pdflatex main && pdflatex main` inside `paper/`. The style option is
`[preprint]` so that author names show.
