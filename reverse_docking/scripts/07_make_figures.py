#!/usr/bin/env python3
"""
07_make_figures.py -- publication-grade figures for the reverse-docking result.

Self-contained: plain matplotlib, no project-specific styling, every input read
from the CSVs written by 04, 05 and 06. Figures are only drawn if their input
exists, so this is safe to run at any stage.

  python 07_make_figures.py --outdir work --width column
  python 07_make_figures.py --outdir work --width page --top 12 \
      --figures ranking heatmap nulls
  python 07_make_figures.py --outdir work --format svg

Figures
  validation   control drugs: rank at which the known target was recovered
  agreement    how similarly the actives rank the panel, and the groups
               that follow from it
  ranking      consensus target ranking (rank product) with per-active ranks
  heatmap      ligand x target consensus z, diverging about the background mean
  nulls        per-target background score distribution with the actives marked
  potency      measured MIC against predicted score for the top-ranked target
  fingerprint  ligand x residue interaction occupancy for the profiled complexes
  contacts     interaction-type tally per complex

Style follows one size ladder (base / annotation / tick), open frames, outward
ticks, frameless legends, 400 dpi and a tight bounding box; the diverging colour
map is centred on z = 0, the semantic zero, not on the data midpoint.
"""
from __future__ import annotations

import argparse
import math
import statistics as st
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import read_csv, as_float, log

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.ticker as mticker
    import numpy as np
    from matplotlib.colors import TwoSlopeNorm
except ImportError:
    sys.exit("[fatal] matplotlib and numpy are required: pip install matplotlib")

WIDTHS = {"column": 3.5, "page": 7.2, "slide": 13.33}
SIZES = {"column": (9, 8, 7), "page": (9, 8, 7), "slide": (24, 20, 18)}
FOCAL = "#1f4e79"
ACCENT = "#b2182b"
MUTED = "#9aa5b1"
GREY = "#4d4d4d"
ALL_FIGS = ["validation", "agreement", "ranking", "heatmap", "nulls",
            "potency", "fingerprint", "contacts"]


def ACTIVE(args):
    return {r.strip().lower() for r in args.active_role}


def parse_args():
    p = argparse.ArgumentParser(
        description="Draw the reverse-docking figures.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("--outdir", default="work")
    p.add_argument("--figdir", default=None, help="default <outdir>/figures")
    p.add_argument("--figures", nargs="*", default=["all"],
                   help=f"any of: {' '.join(ALL_FIGS)} (or all)")
    p.add_argument("--width", choices=list(WIDTHS), default="page",
                   help="final width where the figure will be shown")
    p.add_argument("--format", default="png", choices=["png", "svg", "pdf"])
    p.add_argument("--dpi", type=int, default=400)
    p.add_argument("--top", type=int, default=12, help="targets shown per figure")
    p.add_argument("--active-role", nargs="+", default=["active"],
                   help="role label(s) counted as actives (match 05)")
    p.add_argument("--background-role", default="background")
    p.add_argument("--score-col", default="consensus_z",
                   help="column from zscores.csv used as the predicted score")
    return p.parse_args()


def style(width_key):
    base, ann, tick = SIZES[width_key]
    plt.rcParams.update({
        "figure.dpi": 110, "savefig.dpi": 400, "savefig.bbox": "tight",
        "savefig.pad_inches": 0.02, "pdf.fonttype": 42, "ps.fonttype": 42,
        "font.size": base, "axes.titlesize": base, "axes.labelsize": base,
        "legend.fontsize": ann, "xtick.labelsize": tick, "ytick.labelsize": tick,
        "axes.titleweight": "regular", "axes.titlelocation": "left",
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.linewidth": 0.8, "xtick.direction": "out", "ytick.direction": "out",
        "xtick.major.width": 0.8, "ytick.major.width": 0.8,
        "legend.frameon": False, "axes.grid": False,
        "figure.facecolor": "white", "savefig.facecolor": "white",
    })
    return base, ann, tick


def save(fig, path: Path, dpi):
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=dpi)
    plt.close(fig)
    log(f"  wrote {path}")


def short(s, n=34):
    s = str(s)
    return s if len(s) <= n else s[: n - 1] + "…"


# --------------------------------------------------------------------------- #

def fig_validation(args, D, figdir):
    """Control recovery: the honest accuracy statement, so it comes first."""
    val = D.get("validation")
    if not val:
        return
    rows = [v for v in val if as_float(v.get("best_rank")) is not None]
    missing = [v for v in val if as_float(v.get("best_rank")) is None]
    if not rows:
        log("  [skip] validation: no control recovered a target in the panel")
        return
    rows.sort(key=lambda v: as_float(v["best_rank"]))
    names = [v["lig_id"] for v in rows]
    ranks = [as_float(v["best_rank"]) for v in rows]
    ntot = [as_float(v["n_targets"]) or 1 for v in rows]
    pct = [100.0 * r / n for r, n in zip(ranks, ntot)]

    h = max(2.2, 0.32 * len(rows) + 1.25)
    fig, ax = plt.subplots(figsize=(WIDTHS[args.width], h))
    y = np.arange(len(rows))[::-1]
    cols = [FOCAL if p <= 10 else (MUTED if p <= 50 else ACCENT) for p in pct]
    ax.hlines(y, 0, pct, color=MUTED, lw=0.9, zorder=1)
    ax.scatter(pct, y, s=34, color=cols, zorder=3, clip_on=False)
    ax.axvline(50, color=GREY, lw=0.8, ls=":", zorder=0)
    ax.text(50, len(rows) - 0.35, " chance", color=GREY, fontsize=plt.rcParams["legend.fontsize"],
            va="bottom", ha="left")
    for yy, p, r, n in zip(y, pct, ranks, ntot):
        ax.annotate(f"{int(r)}/{int(n)}", (p, yy), textcoords="offset points",
                    xytext=(6, 0), va="center", fontsize=plt.rcParams["legend.fontsize"],
                    color=GREY)
    ax.set_yticks(y); ax.set_yticklabels([short(n, 22) for n in names])
    ax.set_xlabel("rank of the known target (% of panel; lower = better)")
    ax.set_xlim(0, 105); ax.margins(y=0.08)
    hit = sum(1 for p in pct if p <= 10)
    ax.set_title(f"Known targets recovered for {hit}/{len(val)} control drugs "
                 f"in the top 10% of the panel")
    if missing:
        fig.text(0.0, -0.02, "not in panel: " + ", ".join(v["lig_id"] for v in missing),
                 fontsize=plt.rcParams["legend.fontsize"], color=GREY, ha="left")
    save(fig, figdir / f"fig_validation.{args.format}", args.dpi)


def fig_agreement(args, D, figdir):
    """Pairwise rank agreement between the actives: do they share a mechanism?"""
    ag = D.get("agreement")
    if not ag:
        return
    ligs = []
    for r in ag:
        for k in ("lig_a", "lig_b"):
            if r[k] not in ligs:
                ligs.append(r[k])
    grp = {}
    for r in (D.get("groups") or []):
        grp[r["lig_id"]] = r.get("group", "")
    if grp:   # keep compounds of one group together
        ligs.sort(key=lambda l: (grp.get(l, "~"), l))
    else:
        ligs.sort()
    idx = {l: i for i, l in enumerate(ligs)}
    n = len(ligs)
    M = np.full((n, n), np.nan)
    for i in range(n):
        M[i, i] = 1.0
    for r in ag:
        v = as_float(r.get("spearman_rho"))
        if v is None:
            continue
        i, j = idx[r["lig_a"]], idx[r["lig_b"]]
        M[i, j] = M[j, i] = v
    if np.all(np.isnan(M)):
        return

    side = min(WIDTHS[args.width], 2.1 + 0.46 * n)
    fig, ax = plt.subplots(figsize=(side, side * 0.92))
    im = ax.imshow(M, cmap="RdBu_r", vmin=-1, vmax=1, aspect="equal")
    ax.set_xticks(range(n))
    ax.set_xticklabels([short(l, 14) for l in ligs], rotation=45, ha="right",
                       rotation_mode="anchor")
    ax.set_yticks(range(n))
    ax.set_yticklabels([short(l, 14) for l in ligs])
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    for i in range(n):
        for j in range(n):
            if not np.isnan(M[i, j]):
                r_, g_, b_, _ = plt.get_cmap("RdBu_r")((M[i, j] + 1) / 2)
                lum = 0.2126 * r_ + 0.7152 * g_ + 0.0722 * b_
                ax.text(j, i, f"{M[i, j]:.2f}", ha="center", va="center",
                        fontsize=plt.rcParams["xtick.labelsize"] - 1,
                        color="white" if lum < 0.55 else "#1a1a1a")
    # white rules between declared or discovered groups
    if grp:
        bounds = [i for i in range(1, n)
                  if grp.get(ligs[i], "") != grp.get(ligs[i - 1], "")]
        for b in bounds:
            ax.axhline(b - 0.5, color="white", lw=2.4)
            ax.axvline(b - 0.5, color="white", lw=2.4)
    cb = fig.colorbar(im, ax=ax, fraction=0.045, pad=0.02,
                      ticks=[-1, -0.5, 0, 0.5, 1])
    cb.set_label("Spearman rho between target rankings")
    offdiag = [M[i, j] for i in range(n) for j in range(i + 1, n)
               if not np.isnan(M[i, j])]
    mean_rho = sum(offdiag) / len(offdiag) if offdiag else float("nan")
    verdict = ("rankings disagree: treat as separate mechanisms" if mean_rho < 0.3
               else "mixed: pool only within groups" if mean_rho < 0.6
               else "rankings agree: a shared mechanism is supportable")
    ax.set_title(f"Mean rho = {mean_rho:.2f} \u2014 {verdict}")
    save(fig, figdir / f"fig_agreement.{args.format}", args.dpi)


def fig_ranking(args, D, figdir):
    rank = D.get("ranking")
    per = D.get("per_ligand")
    if not rank:
        return
    rows = rank[: args.top]
    labels = [short(r.get("target_label") or r["target"], 28) for r in rows]
    rp = [as_float(r["rank_product"]) for r in rows]
    y = np.arange(len(rows))[::-1]

    h = max(1.9, 0.34 * len(rows) + 1.2)
    fig, ax = plt.subplots(figsize=(WIDTHS[args.width], h))
    ax.barh(y, rp, color=MUTED, height=0.55, zorder=2)
    for i, r in enumerate(rows):
        if i == 0:
            ax.barh(y[i], rp[i], color=FOCAL, height=0.55, zorder=3)
    if per:
        acts = sorted({p["lig_id"] for p in per
                       if p.get("role", "").lower() in ACTIVE(args)})
        by = defaultdict(dict)
        for p in per:
            by[p["target"]][p["lig_id"]] = as_float(p["rank"])
        rng = np.random.default_rng(0)
        for yy, r in zip(y, rows):
            vals = [by[r["target"]].get(a) for a in acts]
            vals = [v for v in vals if v is not None]
            if vals:
                ax.scatter(vals, yy + rng.uniform(-0.14, 0.14, len(vals)),
                           s=13, facecolor="white", edgecolor="#1a1a1a",
                           linewidths=0.7, zorder=5, clip_on=False)
        ax.scatter([], [], s=13, facecolor="white", edgecolor="#1a1a1a",
                   linewidths=0.7, label=f"rank for each active (n={len(acts)})")
        # outside the axes: a legend box over the bars would sit on the data
        ax.legend(loc="lower right", bbox_to_anchor=(1.0, 1.005),
                  borderaxespad=0.0)
    ax.set_yticks(y); ax.set_yticklabels(labels)
    ax.set_xlabel("rank product across the actives (lower = better)")
    ax.margins(x=0.06, y=0.06)
    ax.set_title("Candidate targets ranked by agreement across the active series")
    save(fig, figdir / f"fig_ranking.{args.format}", args.dpi)


def fig_heatmap(args, D, figdir):
    z = D.get("zscores")
    rank = D.get("ranking")
    if not z:
        return
    col = args.score_col
    order_t = ([r["target"] for r in rank][: args.top] if rank
               else sorted({r["target"] for r in z})[: args.top])
    roles = {r["lig_id"]: (r.get("role") or "").lower() for r in z}
    order_l = ([l for l in sorted(roles) if roles[l] in ACTIVE(args)]
               + [l for l in sorted(roles) if roles[l] == "control"])
    order_l = [l for l in order_l if l]
    if not order_l:
        order_l = sorted(roles)[:12]
    M = np.full((len(order_l), len(order_t)), np.nan)
    idx = {(r["target"], r["lig_id"]): as_float(r.get(col)) for r in z}
    for i, l in enumerate(order_l):
        for j, t in enumerate(order_t):
            v = idx.get((t, l))
            if v is not None:
                M[i, j] = v
    if np.all(np.isnan(M)):
        log(f"  [skip] heatmap: column {col} is empty"); return

    lo, hi = np.nanmin(M), np.nanmax(M)
    lo, hi = min(lo, -0.1), max(hi, 0.1)
    norm = TwoSlopeNorm(vmin=lo, vcenter=0.0, vmax=hi)
    w = WIDTHS[args.width]
    fig, ax = plt.subplots(figsize=(w, max(2.3, 0.32 * len(order_l) + 1.9)))
    im = ax.imshow(M, cmap="RdBu_r", norm=norm, aspect="auto")
    ax.set_xticks(np.arange(len(order_t)))
    ax.set_xticklabels([short(t, 18) for t in order_t], rotation=45,
                       ha="right", rotation_mode="anchor")
    ax.set_yticks(np.arange(len(order_l)))
    ax.set_yticklabels([f"{l}  [{roles.get(l,'') or '?'}]" for l in order_l])
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(length=0)
    if M.size <= 200:   # small enough to read: print the values
        for i in range(M.shape[0]):
            for j in range(M.shape[1]):
                if not np.isnan(M[i, j]):
                    v = M[i, j]
                    # pick the text colour from the cell's own luminance, so it
                    # keeps contrast wherever the value falls on the diverging map
                    r, g, b, _ = plt.get_cmap("RdBu_r")(norm(v))
                    lum = 0.2126 * r + 0.7152 * g + 0.0722 * b
                    ax.text(j, i, f"{v:.1f}", ha="center", va="center",
                            fontsize=plt.rcParams["xtick.labelsize"] - 1,
                            color="white" if lum < 0.55 else "#1a1a1a")
    cb = fig.colorbar(im, ax=ax, pad=0.015, fraction=0.035)
    cb.set_label(f"{col}  (0 = background mean; negative = better)")
    cb.ax.axhline(norm(0.0), color=GREY, lw=0.8)
    ax.set_title("Binding score normalised within each target")
    save(fig, figdir / f"fig_heatmap.{args.format}", args.dpi)


def fig_nulls(args, D, figdir):
    """Each target's background score distribution, with the actives marked."""
    z = D.get("zscores")
    rank = D.get("ranking")
    if not z:
        return
    tg = ([r["target"] for r in rank][:6] if rank
          else sorted({r["target"] for r in z})[:6])
    n = len(tg)
    if not n:
        return
    ncol = min(3, n)
    nrow = math.ceil(n / ncol)
    fig, axes = plt.subplots(nrow, ncol,
                             figsize=(WIDTHS[args.width], (2.1 + 0.22 * max(3, len(tg) and 5)) * nrow),
                             squeeze=False)
    ann = plt.rcParams["legend.fontsize"]
    drew = False
    for k, t_ in enumerate(tg):
        ax = axes[k // ncol][k % ncol]
        grp = [r for r in z if r["target"] == t_]
        bg = [as_float(r["affinity_kcal_mol"]) for r in grp
              if (r.get("role") or "").lower() == args.background_role]
        bg = [v for v in bg if v is not None]
        ac = [(r["lig_id"], as_float(r["affinity_kcal_mol"])) for r in grp
              if (r.get("role") or "").lower() in ACTIVE(args)]
        ac = sorted([(l, v) for l, v in ac if v is not None], key=lambda p: p[1])
        if not bg:
            ax.set_axis_off()
            continue
        drew = True
        lo = min(bg + [v for _, v in ac]) - 0.6
        hi = max(bg + [v for _, v in ac]) + 0.6
        bins = np.linspace(lo, hi, max(7, min(14, len(bg) + 4)))
        counts, _, _ = ax.hist(bg, bins=bins, color=MUTED, edgecolor="white",
                               linewidth=0.6, zorder=2)
        top = max(counts) if len(counts) else 1
        ax.axvline(st.median(bg), color=GREY, lw=1.2, zorder=3)
        # actives as stems; each gets a height of its own, so two compounds with
        # near-identical scores can never have overlapping labels
        step = 0.40
        for i, (lid, v) in enumerate(ac):
            lvl = top * (1.2 + step * i)
            ax.vlines(v, 0, lvl, color=FOCAL, lw=1.3, zorder=4)
            ax.plot([v], [lvl], marker="o", ms=4, color=FOCAL, zorder=5)
            ax.annotate(short(lid, 13), (v, lvl), textcoords="offset points",
                        xytext=(4, 0), va="center", ha="left",
                        fontsize=ann, color=FOCAL, zorder=6)
        ax.set_ylim(0, top * (1.2 + step * max(0, len(ac) - 1)) + top * 0.45)
        ax.set_xlim(lo, hi + (hi - lo) * 0.3)
        ax.set_ylabel("background compounds" if k % ncol == 0 else "")
        ax.set_yticks(range(0, int(top) + 1, max(1, int(top) // 3 or 1)))
        ax.set_xlabel("affinity (kcal/mol)")
        ax.set_title(f"{short(t_, 20)}  (n={len(bg)} background)")
    if not drew:
        plt.close(fig)
        log("  [skip] nulls: no background ligand was docked")
        return
    for k in range(n, nrow * ncol):
        axes[k // ncol][k % ncol].set_axis_off()
    fig.text(0.0, 1.0, "Actives against each target's own background distribution",
             ha="left", va="bottom", fontsize=plt.rcParams["axes.titlesize"])
    fig.tight_layout()
    save(fig, figdir / f"fig_nulls.{args.format}", args.dpi)


def spearman(x, y):
    n = len(x)
    if n < 3:
        return None
    def rk(v):
        order = sorted(range(n), key=lambda i: v[i])
        r = [0.0] * n; i = 0
        while i < n:
            j = i
            while j + 1 < n and v[order[j + 1]] == v[order[i]]:
                j += 1
            avg = (i + j) / 2.0 + 1
            for k in range(i, j + 1):
                r[order[k]] = avg
            i = j + 1
        return r
    rx, ry = rk(x), rk(y)
    mx, my = sum(rx) / n, sum(ry) / n
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    den = math.sqrt(sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry))
    return num / den if den else None


def fig_potency(args, D, figdir):
    z = D.get("zscores")
    rank = D.get("ranking")
    if not z or not rank:
        return
    t = rank[0]["target"]
    pts = [(r["lig_id"], as_float(r.get("mic_uM")), as_float(r.get(args.score_col)))
           for r in z if r["target"] == t
           and (r.get("role") or "").lower() in ACTIVE(args)]
    pts = [(a, b, c) for a, b, c in pts if b and c is not None]
    if len(pts) < 3:
        log("  [skip] potency: fewer than 3 actives carry a MIC"); return
    names = [p[0] for p in pts]
    mic = [p[1] for p in pts]
    sc = [p[2] for p in pts]
    rho = spearman(sc, [math.log10(m) for m in mic])

    fig, ax = plt.subplots(figsize=(WIDTHS[args.width] * 0.62, 2.7))
    ax.scatter(sc, mic, s=38, color=FOCAL, zorder=3)
    for nm, x, y in zip(names, sc, mic):
        ax.annotate(short(nm, 12), (x, y), textcoords="offset points",
                    xytext=(5, 4), fontsize=plt.rcParams["legend.fontsize"],
                    color=GREY)
    ax.set_yscale("log")
    ax.set_yticks([v for v in (3.9, 15.6, 62.5, 250, 1000) if min(mic) / 2 <= v <= max(mic) * 2])
    ax.get_yaxis().set_major_formatter(mticker.ScalarFormatter())
    ax.set_xlabel(f"predicted {args.score_col} at {short(t, 16)}")
    ax.set_ylabel("measured MIC (µM)")
    ax.margins(0.12)
    ax.set_title(f"n={len(pts)}; Spearman ρ = "
                 f"{rho:.2f}" if rho is not None else f"n={len(pts)}")
    ax.annotate("↓ lower = more potent", xy=(0.02, 0.04),
                xycoords="axes fraction", fontsize=plt.rcParams["legend.fontsize"],
                color=GREY)
    save(fig, figdir / f"fig_potency.{args.format}", args.dpi)


def fig_fingerprint(args, D, figdir):
    fp = D.get("fingerprint")
    if not fp:
        return
    keys = [k for k in fp[0] if k not in ("target", "lig_id")]
    keys = [k for k in keys if any(as_float(r.get(k)) for r in fp)]
    if not keys:
        return
    keys = sorted(keys, key=lambda k: (-sum(int(as_float(r.get(k)) or 0) for r in fp), k))
    keys = keys[:40]
    rows = [f"{r['lig_id']} @ {r['target']}" for r in fp]
    M = np.array([[int(as_float(r.get(k)) or 0) for k in keys] for r in fp], float)

    fig, ax = plt.subplots(figsize=(WIDTHS[args.width],
                                    max(2.0, 0.30 * len(rows) + 1.9)))
    ax.imshow(M, cmap="Blues", vmin=0, vmax=1, aspect="auto")
    ax.set_xticks(np.arange(len(keys)))
    ax.set_xticklabels([k.replace("|", " ") for k in keys], rotation=90,
                       fontsize=plt.rcParams["xtick.labelsize"] - 1)
    ax.set_yticks(np.arange(len(rows)))
    ax.set_yticklabels([short(r, 26) for r in rows])
    ax.set_xticks(np.arange(-0.5, len(keys), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(rows), 1), minor=True)
    ax.grid(which="minor", color="white", lw=0.7)
    ax.tick_params(which="both", length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_title("Residue contacts of the docked poses (filled = detected)")
    save(fig, figdir / f"fig_fingerprint.{args.format}", args.dpi)


def fig_contacts(args, D, figdir):
    cnt = D.get("counts")
    if not cnt:
        return
    types = [t for t in ("hbond", "hydrophobic", "pistacking", "pication",
                         "saltbridge", "halogen", "waterbridge", "metal")
             if any(as_float(r.get(t)) for r in cnt)]
    if not types:
        return
    cmap = plt.get_cmap("cividis")
    cols = [cmap(i / max(1, len(types) - 1) * 0.88) for i in range(len(types))]
    rows = sorted(cnt, key=lambda r: -(as_float(r.get("n_total")) or 0))
    labels = [f"{r['lig_id']} @ {r['target']}" for r in rows]
    y = np.arange(len(rows))[::-1]

    fig, ax = plt.subplots(figsize=(WIDTHS[args.width],
                                    max(2.2, 0.32 * len(rows) + 1.4)))
    left = np.zeros(len(rows))
    for t, c in zip(types, cols):
        v = np.array([as_float(r.get(t)) or 0 for r in rows], float)
        ax.barh(y, v, left=left, height=0.6, color=c, label=t, zorder=2)
        left += v
    for yy, tot in zip(y, left):
        ax.annotate(f"{int(tot)}", (tot, yy), textcoords="offset points",
                    xytext=(4, 0), va="center", color=GREY,
                    fontsize=plt.rcParams["legend.fontsize"])
    ax.set_yticks(y); ax.set_yticklabels([short(l, 26) for l in labels])
    ax.set_xlabel("interactions detected by PLIP")
    ax.margins(x=0.08, y=0.05)
    ax.legend(ncol=min(4, len(types)), loc="lower right")
    ax.set_title("Interaction profile of each docked complex")
    save(fig, figdir / f"fig_contacts.{args.format}", args.dpi)


# --------------------------------------------------------------------------- #

def main():
    args = parse_args()
    out = Path(args.outdir)
    figdir = Path(args.figdir) if args.figdir else out / "figures"
    style(args.width)

    def maybe(name):
        p = out / name
        return read_csv(p) if p.exists() else None

    D = dict(zscores=maybe("zscores.csv"), ranking=maybe("target_ranking.csv"),
             per_ligand=maybe("per_ligand_ranking.csv"),
             validation=maybe("validation_controls.csv"),
             fingerprint=maybe("interaction_fingerprint.csv"),
             counts=maybe("interaction_counts.csv"),
             agreement=maybe("mechanism_agreement.csv"),
             groups=maybe("mechanism_groups.csv"),
             best=maybe("docking_best.csv"))
    have = [k for k, v in D.items() if v]
    log(f"inputs found: {have or 'none'}")
    if not have:
        sys.exit("[fatal] nothing to plot; run 04 and 05 first")

    want = ALL_FIGS if "all" in args.figures else [f for f in args.figures
                                                   if f in ALL_FIGS]
    fns = dict(validation=fig_validation, agreement=fig_agreement,
               ranking=fig_ranking, heatmap=fig_heatmap,
               nulls=fig_nulls, potency=fig_potency,
               fingerprint=fig_fingerprint, contacts=fig_contacts)
    for name in want:
        try:
            fns[name](args, D, figdir)
        except Exception as e:
            log(f"  [warn] {name} failed: {type(e).__name__}: {e}")
    log(f"\nfigures -> {figdir}")


if __name__ == "__main__":
    main()
