"""Main-text figures (vector PDF). Run from the repository root:
    PYTHONPATH=src python paper/scripts/make_main_figures.py [fig numbers]
Every number plotted is read from the result tables under results/.
"""
import glob
import json
import re
import sys

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Patch

sys.path.insert(0, "paper/scripts")
from figstyle import *  # noqa: F401,F403

R = "results/report"
OUT = "paper/figures"
WHICH = set(sys.argv[1:]) or {"1", "2", "3", "4", "5"}


def label(n):
    if ":" not in n:
        return n
    a, k = n.split(":", 1)
    return "random" if a.startswith("random") else f"{a.split('_s')[0]}:{k}"


def two_fold(f, keep_cols=("composite", "E", "S", "V")):
    """Per-direction two-fold rows (alpha chosen on one held-out donor, metrics on the other, both ways)."""
    d = pd.read_parquet(f).reset_index(drop=True)
    d["method"] = d["name"].map(label)
    out = []
    for sel, rep in (("val", "test"), ("test", "val")):
        s = d[d["split"] == sel]
        b = s.loc[s.groupby("name")["composite"].idxmax(), ["name", "alpha"]]
        out.append(d[d["split"] == rep].merge(b, on=["name", "alpha"]).assign(fold=rep))
    return pd.concat(out)


def box(ax, x, y, w, h, text, fc="#f4f4f4", ec=MUTED, fs=6.5, bold=False, tc=INK):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.01,rounding_size=0.025", fc=fc, ec=ec, lw=0.7))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fs, fontweight="bold" if bold else None, color=tc,
            linespacing=1.25)


def arrow(ax, p0, p1, color=MUTED, lw=0.9, style="-|>", ls="-"):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle=style, mutation_scale=7, color=color, lw=lw, linestyle=ls,
                                 shrinkA=0, shrinkB=0))


# ============================================================================================ Figure 1
if "1" in WHICH:
    summ = pd.read_csv(f"{R}/tcell_scgpt_tier1_by_layer.csv")
    fig = plt.figure(figsize=(TEXTWIDTH, 3.45))
    gs = fig.add_gridspec(2, 3, height_ratios=[0.6, 1.0], hspace=0.3, wspace=0.42, left=0.075, right=0.995, top=0.97, bottom=0.2,
                          width_ratios=[1.0, 1.0, 1.15])

    # ---- A schematic (full width)
    ax = fig.add_subplot(gs[0, :])
    ax.set_xlim(-0.015, 1.015)
    ax.set_ylim(0, 1)
    ax.axis("off")
    panel(ax, "A", dx=-0.035, dy=0.9)
    yb, hb = 0.56, 0.36
    box(ax, 0.00, yb, 0.105, hb, "Resting cell\n(counts)", fc="white")
    box(ax, 0.145, yb, 0.135, hb, "Frozen model\nblocks 1…$\\ell$", fc="#eef0fb", ec="#6a4ce2")
    box(ax, 0.32, yb, 0.175, hb, "Steer at block $\\ell$\n$h \\leftarrow h + \\alpha\\, g\\, u$", fc="#fff4dc", ec="#d99400", bold=True)
    box(ax, 0.535, yb, 0.115, hb, "Blocks\n$\\ell{+}1$…$L$", fc="#eef0fb", ec="#6a4ce2")
    box(ax, 0.69, yb, 0.105, hb, "Cell\nembedding", fc="white")
    box(ax, 0.835, yb, 0.165, hb, "Expression\ndecoder", fc="white")
    for x0, x1 in ((0.105, 0.145), (0.28, 0.32), (0.495, 0.535), (0.65, 0.69), (0.795, 0.835)):
        arrow(ax, (x0, yb + hb / 2), (x1, yb + hb / 2))
    ax.text(0.0, 0.25, "Direction $u$:", fontsize=6, fontweight="bold", va="center")
    srcs = [("SAE feature", COL["sae"]), ("ICA comp.", COL["ica"]), ("PCA comp.", COL["pca"]),
            ("Diff-of-means", COL["diffmeans"]), ("Probe", COL["probe"]), ("Random", COL["random"])]
    x = 0.118
    for txt, c in srcs:
        w = 0.02 + 0.0066 * len(txt)
        ax.add_patch(FancyBboxPatch((x, 0.16), w, 0.18, boxstyle="round,pad=0.004,rounding_size=0.02", fc="white", ec=c, lw=1.0))
        ax.text(x + w / 2, 0.25, txt, ha="center", va="center", fontsize=5.4)
        x += w + 0.013
    arrow(ax, (0.4075, 0.35), (0.4075, yb - 0.01), color="#d99400")
    arrow(ax, (0.7425, yb - 0.01), (0.7425, 0.4), ls="--")
    arrow(ax, (0.9175, yb - 0.01), (0.9175, 0.4), ls="--")
    ax.text(0.7425, 0.36, "E: reaches real\nactivated cells\nS: cell type kept", ha="center", va="top", fontsize=5.3, linespacing=1.3)
    ax.text(0.9175, 0.36, "V: decoded change\nmatches measured\nlogFC", ha="center", va="top", fontsize=5.3, linespacing=1.3)

    # ---- B composite by layer
    ax = fig.add_subplot(gs[1, 0])
    panel(ax, "B", dx=-0.2)
    lines = [("diffmeans", "-", "o"), ("pca:combo10", "-", "s"), ("ica:combo10", "-", "s"), ("sae:combo10", "-", "s"),
             ("pca:top1", ":", "^"), ("ica:top1", ":", "^"), ("sae:top1", ":", "^"), ("probe", "-", "v"), ("random", "--", None)]
    for mth, ls, mk in lines:
        s = summ[summ["method"] == mth].sort_values("layer")
        c = COL[fam(mth)]
        ax.plot(s["layer"], s["composite"], color=c, ls=ls, marker=mk, ms=2.6, label=NICE[mth], mfc="white" if ls == ":" else c, mew=0.7)
        if mth == "sae:combo10":
            ax.fill_between(s["layer"], s["composite"] - s["composite_sd"], s["composite"] + s["composite_sd"], color=c, alpha=0.18, lw=0)
    ax.set_xticks(sorted(summ["layer"].unique()))
    ax.set_xlabel("Steered layer")
    ax.set_ylabel("Composite score")
    ax.set_ylim(0, 0.75)
    ax.legend(ncol=3, loc="upper left", bbox_to_anchor=(-0.22, -0.26), fontsize=5.2, handlelength=2.2, columnspacing=1.2)

    # ---- C dose response at layer 9
    L = 9
    d = pd.read_parquet(f"results/eval/tcell_scgpt/L{L}_token_tier1_all.parquet")
    d["method"] = d["name"].map(label)
    d = d[d["split"] == "test"]
    ax = fig.add_subplot(gs[1, 1])
    panel(ax, "C", dx=-0.2)
    for mth, ls, mk in lines:
        s = d[d["method"] == mth].groupby("alpha")["ed_reduction"].mean().clip(lower=-0.6)
        ax.plot(s.index, s.values, color=COL[fam(mth)], ls=ls, marker=mk, ms=2.4, mfc="white" if ls == ":" else COL[fam(mth)], mew=0.7)
    ax.axhline(0, color=MUTED, lw=0.6)
    ax.set_xscale("log", base=2)
    ax.set_xticks([0.5, 1, 2, 4, 8, 16])
    ax.set_xticklabels(["0.5", "1", "2", "4", "8", "16"])
    ax.minorticks_off()
    ax.set_xlabel("Steering strength $\\alpha$ (layer 9)")
    ax.set_ylabel("Energy-distance reduction")
    ax.set_ylim(-0.65, 0.7)

    # ---- D E / S / V at layer 9
    order = ["diffmeans", "pca:combo10", "ica:combo10", "sae:combo10", "ica:top1", "sae:top1", "pca:top1", "probe", "random"]
    s9 = summ[summ["layer"] == L].set_index("method").reindex(order)
    ax = fig.add_subplot(gs[1, 2])
    panel(ax, "D", dx=-0.42)
    y = np.arange(len(order))[::-1]
    for key, mk, off in (("E", "o", 0.22), ("S", "s", 0.0), ("V", "^", -0.22)):
        for yi, m in zip(y, order):
            ax.scatter(s9.loc[m, key], yi + off, marker=mk, s=11, facecolor=COL[fam(m)], edgecolor="white", lw=0.3, zorder=3)
    for yi in y[:-1]:
        ax.axhline(yi - 0.5, color=GRID, lw=0.45)
    ax.set_yticks(y)
    ax.set_yticklabels([NICE[m] for m in order])
    ax.set_xlim(-0.03, 1.03)
    ax.set_ylim(-0.6, len(order) - 0.4)
    ax.set_xlabel("Score at layer 9")
    ax.grid(axis="y", visible=False)
    ax.tick_params(axis="y", length=0)
    h = [Line2D([], [], marker=mk, ls="", mfc=MUTED, mec=MUTED, ms=3.2, label=lb) for mk, lb in (("o", "E effectiveness"), ("s", "S specificity"), ("^", "V validity"))]
    ax.legend(handles=h, ncol=3, loc="upper left", bbox_to_anchor=(-0.42, -0.26), fontsize=5.2, handletextpad=0.1, columnspacing=0.9)
    save(fig, f"{OUT}/fig1_overview.pdf")
    print("fig1 done")

# ============================================================================================ Figure 2
if "2" in WHICH:
    fig, axs = plt.subplots(1, 4, figsize=(TEXTWIDTH, 2.0), gridspec_kw=dict(width_ratios=[1.1, 1.15, 1.0, 1.3], wspace=0.72))
    plt.subplots_adjust(left=0.07, right=0.995, top=0.9, bottom=0.3)
    # ---- A association vs control, scGPT layer 9
    ax = axs[0]
    panel(ax, "A", dx=-0.22)
    per = pd.read_csv(f"{R}/tcell_scgpt_tier2_features.csv")
    g = per[per["layer"] == 9]
    for mth in ("pca", "ica", "sae"):
        for kind, fc in (("top", COL[mth]), ("random", "white")):
            q = g[(g["method"] == mth) & (g["kind"] == kind)]
            ax.scatter(q["auroc_eff"], q["E"], s=11, facecolor=fc, edgecolor=COL[mth], lw=0.7, zorder=3)
    dm = pd.read_csv(f"{R}/tcell_scgpt_tier1_by_layer.csv").query("layer == 9 and method == 'diffmeans'")["E"].iloc[0]
    ax.axhline(dm, color=COL["diffmeans"], lw=1.0, ls="--")
    ax.text(0.5, dm + 0.012, "diff-of-means", color=COL["diffmeans"], fontsize=5.0, va="bottom")
    ax.set_xlabel("Association with state\n(AUROC, train donors)")
    ax.set_ylabel("Effectiveness E when steered")
    ax.set_xlim(0.48, 1.03)
    ax.set_ylim(-0.03, 0.72)
    h = [Line2D([], [], marker="o", ls="", mfc=COL[m], mec=COL[m], ms=3.5, label=m.upper()) for m in ("pca", "ica", "sae")] + \
        [Line2D([], [], marker="o", ls="", mfc="white", mec=MUTED, ms=3.5, label="random feature")]
    ax.legend(handles=h, loc="upper left", bbox_to_anchor=(0.0, 0.8), fontsize=4.8, handletextpad=0.1, borderaxespad=0.1, labelspacing=0.2)

    # ---- B effectiveness of near-perfectly associated features, per model
    ax = axs[1]
    panel(ax, "B", dx=-0.2)
    files = {"scGPT": "tcell_scgpt_tier2_features.csv", "Geneformer": "tcell_geneformer_tier2_features.csv",
             "TranscriptFormer": "tcell_transcriptformer_native_tier2_features.csv", "UCE": "tcell_uce_tier2_features.csv"}
    t1 = {"scGPT": "tcell_scgpt_tier1_by_layer.csv", "Geneformer": "tcell_geneformer_tier1_by_layer.csv",
          "TranscriptFormer": "tcell_transcriptformer_native_tier1_by_layer.csv", "UCE": "tcell_uce_tier1_by_layer.csv"}
    rng = np.random.default_rng(0)
    for i, (mdl, f) in enumerate(files.items()):
        p = pd.read_csv(f"{R}/{f}")
        p = p[(p["auroc_eff"] > 0.99) & p["kind"].isin(["top", "random"])]
        for j, mth in enumerate(("pca", "ica", "sae")):
            q = p[p["method"] == mth]
            ax.scatter(i + (j - 1) * 0.22 + rng.uniform(-0.06, 0.06, len(q)), q["E"], s=5, color=COL[mth], alpha=0.75, lw=0, zorder=3)
        s = pd.read_csv(f"{R}/{t1[mdl]}")
        s = s[(s["method"] == "diffmeans") & s["layer"].isin(p["layer"].unique())]
        ax.hlines(s["E"].mean(), i - 0.38, i + 0.38, color=COL["diffmeans"], lw=1.3, zorder=4)
    ax.set_xticks(range(4))
    ax.set_xticklabels(["scGPT", "GF", "TF", "UCE"])
    ax.set_ylabel("E of features with AUROC > 0.99")
    ax.set_ylim(-0.03, 1.0)
    ax.text(0.03, 0.97, "— diff-of-means", transform=ax.transAxes, fontsize=5.0, color=COL["diffmeans"], va="top")

    # ---- C what predicts steering effect
    ax = axs[2]
    panel(ax, "C", dx=-0.36)
    c = pd.read_csv("results/chipseq/cross_model_summary.csv")
    preds = [("spearman_auroc_vs_E", "AUROC"), ("spearman_hallmark_vs_E", "Enr."), ("spearman_chip_vs_E", "ChIP")]
    for i, (col, _) in enumerate(preds):
        for mdl in MODEL_COL:
            q = c[c["model"] == mdl]
            ax.scatter(i + rng.uniform(-0.2, 0.2, len(q)), q[col], s=9, marker=MODEL_MK[mdl], facecolor="white",
                       edgecolor=MODEL_COL[mdl], lw=0.7, zorder=3)
        ax.hlines(c[col].median(), i - 0.3, i + 0.3, color=INK, lw=1.2, zorder=4)
    ax.axhline(0, color=MUTED, lw=0.6)
    ax.set_xticks(range(3))
    ax.set_xticklabels([p[1] for p in preds], fontsize=5.0)
    ax.set_xlabel("Feature annotation")
    ax.set_ylabel("Spearman with effectiveness E")
    ax.set_ylim(-0.6, 1.0)
    ax.set_xlim(-0.5, 2.5)
    h = [Line2D([], [], marker=MODEL_MK[m], ls="", mfc="white", mec=MODEL_COL[m], ms=3.2, label=m) for m in MODEL_COL]
    ax.legend(handles=h, loc="upper center", bbox_to_anchor=(0.45, -0.26), fontsize=4.6, handletextpad=0.05, labelspacing=0.2,
              borderaxespad=0.1, ncol=2, columnspacing=0.6)

    # ---- D random directions pass annotation tests
    ax = axs[3]
    panel(ax, "D", dx=-0.24)
    mo = pd.read_csv("results/multiome/cross_model_summary.csv")
    learned_m = mo[mo["method"].isin(["PCA", "ICA", "SAE"])].groupby("model")["c2_motif_frac_maxT_q05"].mean()
    random_m = mo[mo["method"].isin(["random", "random_cov"])].groupby("model")["c2_motif_frac_maxT_q05"].mean()
    learned_c = c.groupby("model")["frac_chip_link"].mean()
    random_c = c.groupby("model")["random_frac_chip_link_iso256"].mean()
    models = list(MODEL_COL)
    for k, (lr, rd, ttl) in enumerate(((learned_m, random_m, "ATAC motifs"), (learned_c, random_c, "ChIP targets"))):
        x0 = k * 5.2
        ax.bar(x0 + np.arange(4) - 0.2, [lr[m] for m in models], width=0.38, color="#3a3a3a", label="learned features" if k == 0 else None)
        ax.bar(x0 + np.arange(4) + 0.2, [rd[m] for m in models], width=0.38, color=COL["random"], hatch="////", edgecolor="white",
               lw=0, label="random directions" if k == 0 else None)
        ax.text(x0 + 1.5, 1.05, ttl, ha="center", fontsize=5.2)
    ax.set_xticks(list(np.arange(4)) + list(5.2 + np.arange(4)))
    ax.set_xticklabels(["sc", "GF", "TF", "U"] * 2, fontsize=4.8)
    ax.set_ylim(0, 1.18)
    ax.set_yticks([0, 0.5, 1])
    ax.set_ylabel("Fraction with significant\nannotation link")
    ax.legend(loc="upper center", bbox_to_anchor=(0.45, -0.2), ncol=1, fontsize=4.8, labelspacing=0.2)
    ax.grid(axis="x", visible=False)
    save(fig, f"{OUT}/fig2_association.pdf")
    print("fig2 done")

# ============================================================================================ Figure 3
if "3" in WHICH:
    fig = plt.figure(figsize=(TEXTWIDTH, 3.9))
    gs = fig.add_gridspec(2, 3, height_ratios=[0.9, 1.0], hspace=1.0, wspace=0.62, left=0.2, right=0.99, top=0.93, bottom=0.2)
    # ---- A program heat map
    ax = fig.add_subplot(gs[0, :])
    L = 9
    tf = two_fold(f"results/eval/tcell_scgpt/L{L}_token_tier1_all.parquet")
    pj = json.load(open(f"results/eval/tcell_scgpt/L{L}_token_tier1_programs.json"))
    show = ["GLYCOLYSIS", "MTORC1_SIGNALING", "E2F_TARGETS", "G2M_CHECKPOINT", "MYC_TARGETS_V1", "HYPOXIA",
            "INTERFERON_GAMMA_RESPONSE", "INTERFERON_ALPHA_RESPONSE", "T_CELL_ACTIVATION_CORE_MARKERS", "IL2_STAT5_SIGNALING",
            "OXIDATIVE_PHOSPHORYLATION", "TNFA_SIGNALING_VIA_NFKB", "UNFOLDED_PROTEIN_RESPONSE", "APOPTOSIS",
            "MEMORY_T_MARKERS", "B_CELL_IDENTITY", "MONOCYTE_IDENTITY", "NAIVE_T_MARKERS", "RIBOSOMAL_PROTEINS"]
    show = [k for k in show if k in pj["prog_real_train"] and np.isfinite(pj["prog_real_train"][k])]
    rows = ["diffmeans", "pca:combo10", "sae:combo10", "sae:top1", "probe", "random"]
    M = tf.groupby("method")[[f"pz_{k}" for k in show]].mean().reindex(rows)
    mat = np.vstack([[pj["prog_real_train"][k] for k in show], M.values])
    im = ax.imshow(np.clip(mat, -10, 10), cmap=DIV, vmin=-10, vmax=10, aspect="auto")
    ax.set_yticks(range(len(mat)))
    ax.set_yticklabels(["Measured (train donors)"] + [NICE[r] for r in rows])
    nice = lambda k: k.replace("_SIGNALING_VIA_NFKB", "/NF-kB").replace("_SIGNALING", "").replace("_TARGETS", " targets").replace(
        "_RESPONSE", "").replace("_CHECKPOINT", "").replace("_CORE_MARKERS", " markers").replace("_MARKERS", " markers").replace(
        "_IDENTITY", " identity").replace("_PROTEINS", " proteins").replace("OXIDATIVE_PHOSPHORYLATION", "OXPHOS").replace(
        "UNFOLDED_PROTEIN", "UPR").replace("_", " ").title().replace("Mtorc1", "mTORC1").replace("Myc", "MYC").replace(
        "E2F", "E2F").replace("G2M", "G2M").replace("Il2 Stat5", "IL2-STAT5").replace("Tnfa/Nf-Kb", "TNFA/NF-kB").replace(
        "Oxphos", "OXPHOS").replace("Upr", "UPR").replace("T Cell", "T-cell").replace("B Cell", "B-cell")
    ax.set_xticks(range(len(show)))
    ax.set_xticklabels([("* " if k in pj["co_up"] else "") + nice(k) for k in show], rotation=38, ha="right", fontsize=5.6)
    ax.axhline(0.5, color=INK, lw=0.8)
    ax.grid(False)
    ax.tick_params(length=0)
    cb = fig.colorbar(im, ax=ax, pad=0.012, fraction=0.025, aspect=12)
    cb.set_label("gene-set z", fontsize=6)
    cb.ax.tick_params(labelsize=5.5)
    panel(ax, "A", dx=-0.225, dy=1.0)

    # ---- B transfer to unseen donors (Soskic), zero-shot
    ax = fig.add_subplot(gs[1, 0])
    panel(ax, "B", dx=-0.28, dy=1.06)
    tps = ["16h", "40h", "5d"]
    series = []
    sc = {}
    for tp in tps:
        z = pd.read_parquet(f"results/eval/tcell_soskic_scgpt/L9_token_{tp}_tier1_selected.parquet")
        z["method"] = z["name"].map(label)
        sc[tp] = z.groupby("method")["E"].mean()
    series.append(("scGPT", "diff-of-means", [sc[t]["diffmeans"] for t in tps], "-"))
    series.append(("scGPT", "SAE top-10", [sc[t]["sae:combo10"] for t in tps], ":"))
    ex = pd.read_csv(f"{R}/all_models_extra_transfer.csv")
    ex = ex[ex["dataset"] == "tcell_soskic"]
    for mdl, key, mth, nm in (("TranscriptFormer", "transcriptformer", "diffmeans", "diff-of-means"), ("UCE", "uce", "diffmeans", "diff-of-means"),
                              ("Geneformer", "geneformer", "sae:clamp10", "SAE clamp-10"), ("Geneformer", "geneformer", "diffmeans", "diff-of-means")):
        q = ex[(ex["model"] == key) & (ex["method"] == mth)].set_index("subset")["E_zero"]
        series.append((mdl, nm, [q[t] for t in tps], "-" if (mth != "diffmeans" or mdl != "Geneformer") else "--"))
    rnd = np.mean([[sc[t]["random"] for t in tps]], 0)
    for mdl, nm, ys, ls in series:
        ax.plot(range(3), ys, color=MODEL_COL[mdl], marker=MODEL_MK[mdl], ls=ls, ms=3, mfc="white" if ls != "-" else MODEL_COL[mdl])
    ax.plot(range(3), rnd, color=COL["random"], ls="--", lw=1)
    ax.set_xticks(range(3))
    ax.set_xticklabels(["16 h", "40 h", "5 d"])
    ax.set_xlabel("Stimulation time of target cells\n(106 unseen donors)")
    ax.set_ylabel("Zero-shot effectiveness E")
    ax.set_ylim(-0.03, 1.0)
    ax.set_xlim(-0.2, 2.2)
    h = [Line2D([], [], color=MODEL_COL[m], marker=MODEL_MK[m], ms=3, label=m) for m in MODEL_COL] + \
        [Line2D([], [], color=MUTED, ls=":", marker="o", mfc="white", ms=3, label="SAE top-10 (scGPT)"),
         Line2D([], [], color=MODEL_COL["Geneformer"], ls="--", marker="s", mfc="white", ms=3, label="GF diff-of-means"),
         Line2D([], [], color=COL["random"], ls="--", label="random")]
    ax.legend(handles=h, loc="upper center", bbox_to_anchor=(0.3, -0.42), ncol=2, fontsize=4.9, labelspacing=0.25, columnspacing=0.8, handlelength=2.2)

    # ---- C CRISPR sign pattern
    ax = fig.add_subplot(gs[1, 1])
    panel(ax, "C", dx=-0.62, dy=1.06)
    runs = [("scGPT\n(4 donors)", "tcell_scgpt_L9"), ("scGPT\n(106 donors)", "soskic5d_scgpt_L9"), ("Transcript-\nFormer", "tcell_transcriptformer_native_L7"),
            ("UCE", "tcell_uce_L22"), ("Geneformer", "tcell_geneformer_L5")]
    dirs = [("MEASURED (test donor)", "measured", "D"), ("diffmeans", "diffmeans", "o"), ("sae:combo10", "sae", "s"), ("probe", "probe", "v"),
            ("random", "random", "x")]
    for i, (nm, stem) in enumerate(runs):
        p = pd.read_csv(f"{R}/{stem}_schmidt_perturbseq.csv").set_index("method")
        for key, ck, mk in dirs:
            if key not in p.index:
                continue
            v = p.loc[key, ["rho_il2_crispra", "rho_ifng_crispra", "rho_tnfa_crispra"]].astype(float).mean()
            y = len(runs) - 1 - i
            if mk == "x":
                ax.scatter(v, y, marker="x", s=14, color=COL[ck], lw=1.0, zorder=3)
            else:
                ax.scatter(v, y, marker=mk, s=16, facecolor=COL[ck], edgecolor="white", lw=0.4, zorder=3)
    ax.axvline(0, color=MUTED, lw=0.6)
    ax.set_yticks(range(len(runs)))
    ax.set_yticklabels([r[0] for r in runs][::-1], fontsize=5.6)
    ax.set_xlim(-0.75, 0.75)
    ax.set_xlabel("Similarity to CRISPRa of positive\nvs negative regulators (Spearman)")
    h = [Line2D([], [], marker=mk, ls="", mfc=COL[ck], mec=COL[ck] if mk == "x" else "white", ms=3.8, label=lb)
         for (_, ck, mk), lb in zip(dirs, ["measured", "diff-of-means", "SAE top-10", "probe", "random"])]
    ax.legend(handles=h, loc="upper center", bbox_to_anchor=(0.4, -0.42), ncol=3, fontsize=5.0, handletextpad=0.1, columnspacing=0.6)

    # ---- D replication with 106 donors
    ax = fig.add_subplot(gs[1, 2])
    panel(ax, "D", dx=-0.62, dy=1.06)
    order = ["diffmeans", "pca:combo10", "pca:top1", "sae:combo10", "ica:combo10", "sae:top1", "ica:top1", "probe", "random"]
    a = pd.read_csv(f"{R}/tcell_scgpt_tier1_by_layer.csv").query("layer == 9").set_index("method")
    b = pd.read_csv(f"{R}/soskic5d_scgpt_tier1_bootstrap_bydonor.csv").query("layer == 9").set_index("method")
    y = np.arange(len(order))[::-1]
    for yi, m in zip(y, order):
        c_ = COL[fam(m)]
        ax.plot([a.loc[m, "composite"], b.loc[m, "composite"]], [yi, yi], color=c_, lw=0.8, alpha=0.6)
        ax.scatter(a.loc[m, "composite"], yi, s=16, facecolor="white", edgecolor=c_, lw=0.9, zorder=3)
        ax.errorbar(b.loc[m, "composite"], yi, xerr=[[b.loc[m, "composite"] - b.loc[m, "composite_lo"]], [b.loc[m, "composite_hi"] - b.loc[m, "composite"]]],
                    fmt="o", ms=3.6, color=c_, ecolor=INK, elinewidth=0.6, capsize=1.3, zorder=4)
    ax.set_yticks(y)
    ax.set_yticklabels([NICE[m] for m in order], fontsize=5.8)
    ax.set_xlim(0, 0.8)
    ax.set_xlabel("Composite score (layer 9)")
    h = [Line2D([], [], marker="o", ls="", mfc="white", mec=INK, ms=3.6, label="4 donors"),
         Line2D([], [], marker="o", ls="", mfc=INK, mec=INK, ms=3.6, label="106 donors")]
    ax.legend(handles=h, loc="upper center", bbox_to_anchor=(0.4, -0.42), ncol=2, fontsize=5.2, handletextpad=0.1, columnspacing=0.8)
    save(fig, f"{OUT}/fig3_validation.pdf")
    print("fig3 done")

# ============================================================================================ Figure 4
if "4" in WHICH:
    fig = plt.figure(figsize=(TEXTWIDTH, 3.55))
    gs = fig.add_gridspec(2, 12, hspace=0.75, wspace=2.4, left=0.075, right=0.995, top=0.94, bottom=0.14)
    # ---- A key interventions per model (three-metric composite; four-donor data)
    ax = fig.add_subplot(gs[0, 0:7])
    panel(ax, "A", dx=-0.09)
    # layer and strength selected per method on one held-out donor, scored on the other (paper/scripts/layer_selected_table.py)
    ls_ = pd.read_csv(f"{R}/layer_selected_composite.csv")
    spec = ["scGPT", "TranscriptFormer", "UCE", "Geneformer"]
    bars = ["diffmeans", "pca:combo10", "sae:combo10", "sae:clamp10", "sae:top1", "random"]
    hat = {"sae:clamp10": "////", "sae:top1": "...."}
    w = 0.13
    for i, mdl in enumerate(spec):
        q = ls_[ls_["model"] == mdl].set_index("method")["composite"]
        for j, b_ in enumerate(bars):
            ax.bar(i + (j - 2.5) * w, q[b_], width=w * 0.9, color=COL[fam(b_)], hatch=hat.get(b_), edgecolor="white", lw=0)
    ax.set_xticks(range(4))
    ax.set_xticklabels(spec, fontsize=5.8)
    ax.tick_params(axis="x", length=0)
    ax.set_ylabel("Composite score (E, S, V)")
    ax.set_ylim(0, 1.0)
    ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8])
    ax.grid(axis="x", visible=False)
    h = [Patch(fc=COL["diffmeans"], label="Diff-of-means"), Patch(fc=COL["pca"], label="PCA top-10"), Patch(fc=COL["sae"], label="SAE top-10"),
         Patch(fc=COL["sae"], hatch="////", ec="white", label="SAE clamp-10"), Patch(fc=COL["sae"], hatch="....", ec="white", label="SAE top-1"),
         Patch(fc=COL["random"], label="Random")]
    ax.legend(handles=h, ncol=3, loc="upper left", fontsize=5.4, handlelength=1.3, columnspacing=0.9, borderaxespad=0.1)

    # ---- B Geneformer by layer
    ax = fig.add_subplot(gs[0, 7:12])
    panel(ax, "B", dx=-0.17)
    t1 = pd.read_csv(f"{R}/tcell_geneformer_tier1_by_layer.csv")
    t3 = pd.read_csv(f"{R}/tcell_geneformer_tier3_3way_by_layer.csv").rename(columns={"m": "method"})
    t4 = pd.read_csv(f"{R}/tier4_projection_clamp_all_models.csv") if False else None
    for src, mth, ls, mk, lb in ((t3, "sae:clamp10", "-", "s", "SAE clamp-10"), (t3, "sae:clamp50", "-", "D", "SAE clamp-50"),
                                 (t1, "sae:combo10", ":", "^", "SAE top-10 (additive)"), (t1, "diffmeans", "-", "o", "Diff-of-means"),
                                 (t1, "pca:combo10", "-", "s", "PCA top-10"), (t1, "random", "--", None, "Random")):
        s = src[src["method"] == mth].sort_values("layer")
        ax.plot(range(len(s)), s["composite"], color=COL[fam(mth)], ls=ls, marker=mk, ms=3, label=lb,
                mfc="white" if mth == "sae:clamp50" or ls == ":" else COL[fam(mth)])
    ax.set_xticks(range(4))
    ax.set_xticklabels([5, 8, 11, 14])
    ax.set_xlabel("Steered layer (Geneformer)")
    ax.set_ylabel("Composite score (E, S, V)")
    ax.set_ylim(0, 0.95)
    ax.set_yticks([0, 0.2, 0.4, 0.6])
    ax.legend(loc="upper center", ncol=2, fontsize=5.0, labelspacing=0.25, columnspacing=0.8, borderaxespad=0.1)

    # ---- C SAE architectures
    ax = fig.add_subplot(gs[1, 0:6])
    panel(ax, "C", dx=-0.105)
    sa = pd.read_csv(f"{R}/sae_architectures_all_models.csv")
    archs = ["TopK", "BatchTopK", "L1", "JumpReLU", "Gated"]
    amk = dict(zip(archs, ["o", "s", "^", "D", "v"]))
    lay = {"scGPT": 9, "TranscriptFormer": 7, "UCE": 22, "Geneformer": 5}
    for i, (mdl, L) in enumerate(lay.items()):
        q = sa[(sa["model"] == mdl) & (sa["layer"] == L)]
        for j, a_ in enumerate(archs):
            v = q[(q["architecture"] == a_) & q["intervention"].isin(["clamp-10", "clamp-50", "top-10 (additive)"])]["composite"].max()
            ax.scatter(i + (j - 2) * 0.13, v, marker=amk[a_], s=17, facecolor=COL["sae"], edgecolor=INK, lw=0.4, zorder=3)
        dmv = q[(q["architecture"] == "reference") & (q["intervention"] == "diff-of-means")]["composite"].mean()
        ax.hlines(dmv, i - 0.38, i + 0.38, color=COL["diffmeans"], lw=1.4, zorder=2)
    ax.set_xticks(range(4))
    ax.set_xticklabels([f"{m}\n(layer {v})" for m, v in lay.items()], fontsize=5.8)
    ax.tick_params(axis="x", length=0)
    ax.set_ylabel("Best SAE intervention\n(composite)")
    ax.set_ylim(0, 1.0)
    ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8])
    ax.grid(axis="x", visible=False)
    h = [Line2D([], [], marker=amk[a_], ls="", mfc=COL["sae"], mec=INK, mew=0.4, ms=3.8, label=a_) for a_ in archs] + \
        [Line2D([], [], color=COL["diffmeans"], lw=1.4, label="diff-of-means")]
    ax.legend(handles=h, ncol=3, loc="upper left", fontsize=5.3, handletextpad=0.4, columnspacing=1.8, borderaxespad=0.1)

    # ---- D program-linked features
    ax = fig.add_subplot(gs[1, 6:12])
    panel(ax, "D", dx=-0.15)
    pf = {"scGPT": "tcell_scgpt_program_features_summary.csv", "TranscriptFormer": "tcell_transcriptformer_native_program_features_summary.csv",
          "UCE": "tcell_uce_program_features_summary.csv", "Geneformer": "tcell_geneformer_program_features_summary.csv"}
    for i, (mdl, f) in enumerate(pf.items()):
        p = pd.read_csv(f"{R}/{f}")
        for j, mth in enumerate(("pca", "ica", "sae")):
            q = p[p["method"] == mth]["median_rank"]
            ax.bar(i + (j - 1) * 0.25, q.mean(), width=0.22, color=COL[mth], yerr=[[q.mean() - q.min()], [q.max() - q.mean()]],
                   error_kw=dict(ecolor=INK, lw=0.6, capsize=1.2), label=mth.upper() if i == 0 else None)
    ax.axhline(14.5, color=MUTED, lw=0.7, ls="--")
    ax.text(-0.45, 14.9, "chance", fontsize=5.4, color=MUTED, ha="left", va="bottom")
    ax.set_xticks(range(4))
    ax.set_xticklabels(list(pf), fontsize=5.8)
    ax.set_ylabel("Rank of targeted program")
    ax.set_ylim(0, 26)
    ax.grid(axis="x", visible=False)
    ax.legend(ncol=3, loc="upper left", fontsize=5.4, handlelength=1.2, columnspacing=0.9, borderaxespad=0.1)
    save(fig, f"{OUT}/fig4_models.pdf")
    print("fig4 done")

# ============================================================================================ Figure 5
if "5" in WHICH:
    fig, axs = plt.subplots(1, 3, figsize=(TEXTWIDTH, 1.85), gridspec_kw=dict(width_ratios=[1.3, 1.0, 1.0], wspace=0.6))
    plt.subplots_adjust(left=0.075, right=0.995, top=0.88, bottom=0.3)
    a = pd.read_csv(f"{R}/tcell_scgpt_atlas_vs_indist.csv")
    a = a[a["layer"].isin([7, 9])]
    scales = ["in-distribution", "atlas-244k", "atlas-1M", "atlas-full"]
    # ---- A steering vs atlas scale
    ax = axs[0]
    panel(ax, "A", dx=-0.17)
    for mth, c_, ls, mk, lb in (("pca:combo10", COL["pca"], "-", "s", "PCA top-10"), ("ica:combo10", COL["ica"], "-", "s", "ICA top-10"),
                                ("sae:combo10", COL["sae"], "-", "s", "SAE-2k top-10"), ("sae_x16384:combo10", COL["sae"], ":", "D", "SAE-16k top-10"),
                                ("sae:top1", COL["sae"], "--", "^", "SAE-2k top-1")):
        v = a[a["method"] == mth].groupby("dictionary_source")["composite"].mean().reindex(scales)
        ax.plot(range(4), v.values, color=c_, ls=ls, marker=mk, ms=3, label=lb, mfc="white" if ls != "-" else c_)
    dmv = a[(a["method"] == "diffmeans")]["composite"].mean()
    ax.axhline(dmv, color=COL["diffmeans"], lw=1.0, ls="--")
    ax.text(3.05, dmv - 0.02, "diff-of-means", color=COL["diffmeans"], fontsize=5.4, ha="right", va="top")
    ax.set_xticks(range(4))
    ax.set_xticklabels(["T cells\n(in-dist.)", "atlas\n244k", "atlas\n1M", "atlas\n92M"], fontsize=5.6)
    ax.set_xlabel("Cells used to learn the dictionary")
    ax.set_ylabel("Composite score")
    ax.set_ylim(0, 1.0)
    ax.set_yticks([0, 0.2, 0.4, 0.6])
    ax.legend(loc="upper left", fontsize=4.9, labelspacing=0.18, borderaxespad=0.1, ncol=2, columnspacing=0.6,
              handlelength=1.8)

    # ---- B reconstruction vs steering
    ax = axs[1]
    panel(ax, "B", dx=-0.27)
    pts = []
    for src, dname in (("atlas-244k", "atlas_scgpt"), ("atlas-1M", "atlas1M_scgpt"), ("atlas-full", "atlasFull_scgpt")):
        for L in (7, 9):
            fs = json.load(open(f"results/dicts/{dname}/L{L}_token/fit_summary.json"))
            for key, mth in (("sae_s", "sae:combo10"), ("sae_w8192", "sae_w8192:combo10"), ("sae_x16384", "sae_x16384:combo10")):
                fv = [v["fvu_tcell"] for k, v in fs.items() if k.startswith(key) and isinstance(v, dict) and "fvu_tcell" in v]
                q = a[(a["dictionary_source"] == src) & (a["layer"] == L) & (a["method"] == mth)]
                if fv and len(q):
                    pts.append(dict(src=src, L=L, width={"sae_s": 2048, "sae_w8192": 8192, "sae_x16384": 16384}[key], fvu=np.mean(fv),
                                    comp=q["composite"].iloc[0]))
    pts = pd.DataFrame(pts)
    wm = {2048: "o", 8192: "s", 16384: "D"}
    for w_, g in pts.groupby("width"):
        ax.scatter(g["fvu"], g["comp"], marker=wm[w_], s=15, facecolor=COL["sae"], edgecolor=INK, lw=0.4, label=f"{w_ // 1024}k latents", zorder=3)
    from scipy import stats
    rho = stats.spearmanr(pts["fvu"], pts["comp"])[0]
    ax.text(0.97, 0.05, f"Spearman {rho:+.2f}\n(n = {len(pts)})", transform=ax.transAxes, ha="right", fontsize=5.4, color=MUTED)
    ax.set_xlabel("Unexplained variance on\nT-cell activations (lower = better)")
    ax.set_ylabel("Composite, SAE top-10")
    ax.set_ylim(0, 0.6)
    ax.legend(loc="upper left", fontsize=5.2, handletextpad=0.1, borderaxespad=0.1, labelspacing=0.2)

    # ---- C one interferon direction, every cell type
    ax = axs[2]
    panel(ax, "C", dx=-0.3)
    pc = pd.read_csv(f"{R}/pbmc_scgpt_per_celltype.csv")
    piv = pc[pc["method"] == "diffmeans"].groupby("cell_type")["E"].mean()
    rows = [("scGPT", piv)]
    for key, mdl, L in (("transcriptformer", "TranscriptFormer", 7), ("uce", "UCE", 22)):
        p = pd.read_csv(f"{R}/{key}_extra_pbmc_per_celltype.csv")
        rows.append((mdl, p[(p["layer"] == L) & (p["method"] == "diffmeans")].groupby("cell_type")["E"].mean()))
    g = pd.read_csv(f"{R}/geneformer_extra_pbmc_per_celltype_tier1.csv")
    rows.append(("Geneformer", g[(g["layer"] == 8) & (g["method"] == "diffmeans")].groupby("cell_type")["E"].mean()))
    cts = ["B cells", "CD4 T cells", "CD8 T cells", "NK cells", "CD14+ Monocytes", "FCGR3A+ Monocytes"]
    mat = np.array([[r[1].get(c_, np.nan) for c_ in cts] for r in rows])
    im = ax.imshow(mat, cmap=SEQ, vmin=0, vmax=1, aspect="auto")
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            if np.isfinite(mat[i, j]):
                ax.text(j, i, f"{mat[i, j]:.2f}".lstrip("0") if mat[i, j] < 1 else "1.0", ha="center", va="center", fontsize=5.2,
                        color="white" if mat[i, j] > 0.55 else INK)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([r[0].replace("TranscriptFormer", "Transcript-\nFormer") for r in rows], fontsize=5.6)
    ax.set_xticks(range(len(cts)))
    ax.set_xticklabels(["B", "CD4 T", "CD8 T", "NK", "CD14 mono", "FCGR3A mono"], fontsize=5.3, rotation=35, ha="right", rotation_mode="anchor")
    ax.grid(False)
    ax.tick_params(length=0)
    ax.set_xlabel("Cell type")
    save(fig, f"{OUT}/fig5_atlas.pdf")
    print("fig5 done")
