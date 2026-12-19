#!/usr/bin/env python3
"""
Publication-grade figures for the MOA evidence lines.

Covers the lines that produced only tables: the interference triage, the MOA
classifier, the similarity inference, the STRING modules and the evidence
matrix. The reverse-docking figures are already made by the docking pipeline's
own 07_make_figures.py, and this script deliberately matches its conventions so
a thesis using both looks like one piece of work.

Self-contained: plain matplotlib, no project styling, every input read from a
CSV written earlier. A figure whose input is missing is skipped with a note, so
this is safe to run at any stage.

Style: one size ladder (base / annotation / tick), open frames, outward ticks,
frameless legends, 400 dpi, tight bounding box, Type 42 fonts so text stays
editable in a PDF. Widths are the real printed widths, 3.5 in for one column and
7.2 in for a full page, so nothing is rescaled after saving.

  python 60_figures.py --results results --classifier $MOA --docking work/revdock_spn
  python 60_figures.py --results results --width column --format svg
"""
from __future__ import annotations

import argparse
import math
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

WIDTHS = {"column": 3.5, "page": 7.2}
GREY = "#6B6B6B"
FOCAL = "#1F4E79"
MUTED = "#9DB4C8"
ALERT = "#B3472F"
OK = "#4C8C62"

CLASS_SHORT = {
    "cell_wall_synthesis_inhibitor": "cell wall",
    "protein_synthesis_inhibitor": "protein",
    "DNA_synthesis_inhibitor": "DNA",
    "RNA_synthesis_inhibitor": "RNA",
    "folate_pathway_inhibitor": "folate",
}


def style(base=9):
    plt.rcParams.update({
        "font.size": base, "axes.titlesize": base, "axes.labelsize": base,
        "legend.fontsize": base - 1, "xtick.labelsize": base - 2,
        "ytick.labelsize": base - 2, "figure.dpi": 110, "savefig.dpi": 400,
        "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
        "pdf.fonttype": 42, "ps.fonttype": 42,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.linewidth": 0.8, "xtick.direction": "out", "ytick.direction": "out",
        "xtick.major.width": 0.8, "ytick.major.width": 0.8,
        "legend.frameon": False, "axes.titlelocation": "left",
        "axes.titleweight": "normal", "figure.facecolor": "white",
        "savefig.facecolor": "white", "axes.grid": False,
        "hatch.linewidth": 0.5,
    })


def save(fig, path: Path, dpi):
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=dpi)
    plt.close(fig)
    print(f"  wrote {path}")


def read(path):
    p = Path(path)
    return pd.read_csv(p) if p.exists() else None


def wilson(k, n, z=1.959963985):
    if n == 0:
        return float("nan"), float("nan")
    p = k / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    lo, hi = (c - h) / d, (c + h) / d
    # float error can push a bound a hair past the point estimate when p is 0 or 1
    return min(max(lo, 0.0), p), max(min(hi, 1.0), p)


# ---------------------------------------------------------------- line 1
def fig_moa_profile(args, figdir):
    d = read(Path(args.results) / "line1_moa_classifier" / "moa_classifier_predictions.csv")
    if d is None:
        print("  skip moa_profile: no predictions"); return
    pcols = [c for c in d.columns if c.startswith("P_")]
    if not pcols:
        print("  skip moa_profile: no probability columns"); return
    d = d.sort_values("margin", ascending=False).reset_index(drop=True)
    labels = [CLASS_SHORT.get(c[2:], c[2:]) for c in pcols]
    M = d[pcols].to_numpy(dtype=float)

    w = WIDTHS[args.width]
    fig, (ax, axb) = plt.subplots(
        1, 2, figsize=(w, 0.46 * len(d) + 1.5),
        gridspec_kw={"width_ratios": [2.6, 1.0], "wspace": 0.30})

    im = ax.imshow(M, cmap="Blues", vmin=0, vmax=max(0.5, M.max()), aspect="auto")
    ax.set_xticks(range(len(labels)), labels, rotation=35, ha="right")
    ax.set_yticks(range(len(d)), d["id"])
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            v = M[i, j]
            ax.text(j, i, f"{v:.2f}", ha="center", va="center",
                    fontsize=plt.rcParams["xtick.labelsize"],
                    color="white" if v > 0.30 else "black")
    # ring the class the model actually chose
    for i, cls in enumerate(d["predicted_moa"]):
        j = pcols.index("P_" + cls) if ("P_" + cls) in pcols else None
        if j is not None:
            ax.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, fill=False,
                                       edgecolor=ALERT, lw=1.6))
    ax.set_title("a  class probability", loc="left")
    cb = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.02)
    cb.ax.tick_params(labelsize=plt.rcParams["ytick.labelsize"])
    cb.outline.set_visible(False)

    y = np.arange(len(d))
    inside = d["in_training_domain"].astype(str).str.lower() == "true"
    # colour plus hatch, so the two groups stay apart in greyscale too
    axb.barh(y, d["margin"], height=0.62,
             color=[FOCAL if t else MUTED for t in inside],
             hatch=["" if t else "//" for t in inside],
             edgecolor=["none" if t else "white" for t in inside])
    axb.axvline(0.05, color=GREY, lw=0.8, ls=":")
    axb.set_yticks(y, [""] * len(d))
    # imshow already puts row 0 at the top; barh puts y=0 at the bottom, so only
    # the bar axis is inverted. Inverting both would pair each label with the
    # wrong compound's bar.
    axb.invert_yaxis()
    axb.set_xlabel("margin over runner-up\n(dotted line at 0.05: a tie, not a preference)")
    axb.set_title("b  separation\n     (hatched: outside the training domain)", loc="left")
    axb.margins(y=0.04)
    save(fig, figdir / f"fig_moa_profile.{args.format}", args.dpi)


# ---------------------------------------------------------------- classifier
def fig_classifier(args, figdir):
    base = Path(args.classifier) / "results" if args.classifier else None
    cm = read(base / "confusion_matrix.csv") if base else None
    if cm is None:
        print("  skip classifier: no confusion_matrix.csv"); return
    cm = cm.set_index(cm.columns[0])
    classes = list(cm.columns)
    short = [CLASS_SHORT.get(c, c) for c in classes]
    A = cm.to_numpy(dtype=float)
    rows = A.sum(axis=1, keepdims=True)
    frac = np.divide(A, rows, out=np.zeros_like(A), where=rows > 0)

    w = WIDTHS["page"] if args.width == "page" else WIDTHS["column"]
    fig, (ax, axp) = plt.subplots(1, 2, figsize=(w, w * 0.46),
                                  gridspec_kw={"width_ratios": [1.15, 1], "wspace": 0.45})
    im = ax.imshow(frac, cmap="Blues", vmin=0, vmax=1)
    ax.set_xticks(range(len(classes)), short, rotation=35, ha="right")
    ax.set_yticks(range(len(classes)), short)
    for i in range(len(classes)):
        for j in range(len(classes)):
            if A[i, j]:
                ax.text(j, i, f"{int(A[i, j])}", ha="center", va="center",
                        fontsize=plt.rcParams["xtick.labelsize"],
                        color="white" if frac[i, j] > 0.5 else "black")
    ax.set_xlabel("predicted"); ax.set_ylabel("true")
    ax.set_title("a  held-out confusion matrix", loc="left")

    pts, los, his, ns = [], [], [], []
    for c in classes:
        n = int(A[:, classes.index(c)].sum()); k = int(cm.loc[c, c])
        lo, hi = wilson(k, n)
        pts.append(k / n if n else np.nan); los.append(lo); his.append(hi); ns.append(n)
    order = np.argsort(ns)[::-1]
    y = np.arange(len(classes))
    axp.errorbar([pts[i] for i in order], y,
                 xerr=[[pts[i] - los[i] for i in order], [his[i] - pts[i] for i in order]],
                 fmt="o", ms=4, color=FOCAL, ecolor=GREY, elinewidth=1, capsize=2)
    axp.set_yticks(y, [f"{short[i]}  (n={ns[i]})" for i in order])
    axp.invert_yaxis()
    axp.set_xlim(0.5, 1.02)
    axp.set_xlabel("precision of the predicted class")
    axp.set_title("b  what each label is worth (Wilson 95 % interval)", loc="left")
    save(fig, figdir / f"fig_classifier_performance.{args.format}", args.dpi)


# ---------------------------------------------------------------- line 0
def fig_triage(args, figdir):
    d = read(Path(args.results) / "line0_triage" / "promiscuity_triage.csv")
    if d is None:
        print("  skip triage: no triage table"); return
    d = d.copy()
    d["le"] = pd.to_numeric(d["implied_ligand_efficiency"], errors="coerce")
    d = d.sort_values("le", ascending=False).reset_index(drop=True)
    y = np.arange(len(d))
    flagged = (d["chelator_flag"].astype(str).str.lower() == "true") | \
              (d["covalent_flag"].astype(str).str.lower() == "true")

    w = WIDTHS[args.width]
    fig, ax = plt.subplots(figsize=(w, 0.42 * len(d) + 1.5))
    ax.hlines(y, 0, d["le"], color=GREY, lw=0.9)
    ax.scatter(d["le"], y, s=42, zorder=3,
               color=[ALERT if f else OK for f in flagged])
    ax.axvline(0.20, color=GREY, ls=":", lw=0.9)
    ax.text(0.202, -0.75, "0.2: below this a specific 1:1\ninteraction is hard to sustain",
            color=GREY, fontsize=plt.rcParams["legend.fontsize"], va="top")
    for i, r in d.iterrows():
        ax.text(r["le"] + 0.012, i, f"MIC {r['mic_uM']:g} µM", va="center",
                fontsize=plt.rcParams["legend.fontsize"], color=GREY)
    ax.set_yticks(y, d["id"])
    ax.invert_yaxis()
    ax.set_xlabel("implied ligand efficiency (kcal mol$^{-1}$ per heavy atom)")
    ax.set_xlim(0, max(0.38, float(d["le"].max()) * 1.35))
    ax.margins(y=0.10)
    ax.legend(handles=[Line2D([], [], marker="o", ls="", color=ALERT,
                              label="chelator or covalent alert"),
                       Line2D([], [], marker="o", ls="", color=OK, label="no such alert")],
              loc="lower right", fontsize=plt.rcParams["legend.fontsize"])
    save(fig, figdir / f"fig_triage_efficiency.{args.format}", args.dpi)


# ---------------------------------------------------------------- line 3
def fig_similarity(args, figdir):
    d = read(Path(args.results) / "line3_similarity" / "similarity_targets.csv")
    if d is None:
        print("  skip similarity: not run yet"); return
    d = d.copy()
    d["sim"] = pd.to_numeric(d["max_neighbour_similarity"], errors="coerce")
    d["score"] = pd.to_numeric(d["similarity_inference_score"], errors="coerce")
    d = d.dropna(subset=["sim", "score"])
    if d.empty:
        print("  skip similarity: no usable rows"); return

    w = WIDTHS[args.width]
    fig, ax = plt.subplots(figsize=(w, w * 0.68))
    comps = list(dict.fromkeys(d["compound"]))
    cmap = plt.get_cmap("tab10")
    for i, c in enumerate(comps):
        s = d[d.compound == c]
        ax.scatter(s["sim"], s["score"], s=26, alpha=0.85, label=c,
                   color=cmap(i % 10), edgecolor="none")
    ax.axvspan(0, 0.40, color="#EEEEEE", zorder=0)
    ax.axvline(0.40, color=GREY, ls=":", lw=0.9)
    ax.set_xlabel("nearest annotated neighbour (Tanimoto)\n"
                  "shaded: below 0.40, where the similarity-property assumption fails")
    ax.set_ylabel("similarity inference score")
    ax.set_xlim(0, max(0.85, float(d["sim"].max()) * 1.1))
    ax.margins(y=0.06)
    ax.legend(fontsize=plt.rcParams["legend.fontsize"], loc="upper left")
    save(fig, figdir / f"fig_similarity_nominations.{args.format}", args.dpi)


# ---------------------------------------------------------------- line 4
def fig_modules(args, figdir):
    d = read(Path(args.results) / "line4_string" / "string_modules.csv")
    if d is None:
        print("  skip modules: STRING not run yet"); return
    g = (d.groupby("module")
          .agg(size=("preferred_name", "count"),
               partners=("nominated_partners", lambda s: pd.to_numeric(s, errors="coerce").mean()))
          .reset_index().sort_values("size", ascending=False))
    w = WIDTHS[args.width]
    fig, ax = plt.subplots(figsize=(w, 0.34 * len(g) + 1.5))
    y = np.arange(len(g))
    ax.barh(y, g["size"], color=FOCAL, height=0.6)
    for i, r in g.reset_index(drop=True).iterrows():
        members = ", ".join(d[d.module == r["module"]]["preferred_name"].head(6))
        ax.text(r["size"] + 0.12, i, members, va="center", color=GREY,
                fontsize=plt.rcParams["legend.fontsize"])
    ax.set_yticks(y, g["module"])
    ax.invert_yaxis()
    ax.set_xlabel("nominated targets in the module")
    ax.set_xlim(0, float(g["size"].max()) * 2.6)
    ax.margins(y=0.08)
    save(fig, figdir / f"fig_string_modules.{args.format}", args.dpi)


# ---------------------------------------------------------------- line 5
def fig_evidence(args, figdir):
    d = read(Path(args.results) / "evidence" / "evidence_matrix.csv")
    if d is None:
        print("  skip evidence: matrix not built yet"); return
    d = d.copy()
    d["n"] = pd.to_numeric(d["n_converging_lines"], errors="coerce").fillna(0)
    keep = d[d["n"] >= 1]
    if keep.empty:
        print("  skip evidence: no cell reached one converging line"); return
    piv = keep.pivot_table(index="target_gene", columns="compound", values="n",
                           aggfunc="max").fillna(0)
    piv = piv.loc[piv.max(axis=1).sort_values(ascending=False).index]
    cav = keep.assign(c=keep["blocking_caveats"].fillna("").str.len() > 0) \
              .pivot_table(index="target_gene", columns="compound", values="c",
                           aggfunc="max").reindex_like(piv).fillna(False)

    w = WIDTHS["page"] if args.width == "page" else WIDTHS["column"]
    fig, ax = plt.subplots(figsize=(w, 0.30 * len(piv) + 1.8))
    im = ax.imshow(piv.to_numpy(), cmap="Blues", vmin=0, vmax=4, aspect="auto")
    ax.set_xticks(range(piv.shape[1]), piv.columns, rotation=35, ha="right")
    ax.set_yticks(range(piv.shape[0]), piv.index)
    for i in range(piv.shape[0]):
        for j in range(piv.shape[1]):
            v = int(piv.iat[i, j])
            if v:
                ax.text(j, i, str(v), ha="center", va="center",
                        fontsize=plt.rcParams["xtick.labelsize"],
                        color="white" if v >= 3 else "black")
            if bool(cav.iat[i, j]):
                ax.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, fill=False,
                                           edgecolor=ALERT, lw=0.7, hatch="\\\\"))
    ax.set_title("converging lines of evidence per compound and target", loc="left")
    cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02, ticks=[0, 1, 2, 3, 4])
    cb.set_label("independent lines at moderate support or better")
    cb.outline.set_visible(False)
    ax.set_xlabel("red hatching: a blocking caveat from the interference triage;\n"
                  "such a cell is not promoted whatever the count", color=ALERT,
                  fontsize=plt.rcParams["legend.fontsize"])
    save(fig, figdir / f"fig_evidence_matrix.{args.format}", args.dpi)


FIGS = {"moa_profile": fig_moa_profile, "classifier": fig_classifier,
        "triage": fig_triage, "similarity": fig_similarity,
        "modules": fig_modules, "evidence": fig_evidence}


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", default="results")
    ap.add_argument("--classifier", default="", help="Direct_MOA_Classifier directory")
    ap.add_argument("--docking", default="", help="reverse_docking work directory")
    ap.add_argument("--outdir", default="")
    ap.add_argument("--figures", nargs="*", default=["all"],
                    help=f"any of: {' '.join(FIGS)} (or all)")
    ap.add_argument("--width", choices=list(WIDTHS), default="page")
    ap.add_argument("--format", default="png", choices=["png", "svg", "pdf"])
    ap.add_argument("--dpi", type=int, default=400)
    ap.add_argument("--base-size", type=float, default=9)
    args = ap.parse_args()

    figdir = Path(args.outdir) if args.outdir else Path(args.results) / "figures"
    figdir.mkdir(parents=True, exist_ok=True)
    style(args.base_size)

    want = list(FIGS) if "all" in args.figures else args.figures
    print(f"figures -> {figdir}  ({args.width} width, {args.dpi} dpi, .{args.format})")
    for name in want:
        if name not in FIGS:
            print(f"  ! unknown figure '{name}'"); continue
        FIGS[name](args, figdir)

    made = sorted(p.name for p in figdir.glob(f"*.{args.format}"))
    print(f"\n{len(made)} figure(s) in {figdir}: {', '.join(made) if made else '(none)'}")
    if args.docking:
        dk = Path(args.docking) / "figures"
        n = len(list(dk.glob("*"))) if dk.exists() else 0
        print(f"docking figures from 07_make_figures.py: {n} in {dk}")


if __name__ == "__main__":
    main()
