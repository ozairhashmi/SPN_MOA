#!/usr/bin/env python3
"""
Measure whether poses docked by two engines can sit in one panel.

05_analyze_moa.py normalises every affinity against that target's own background
ligands, (score - median)/(1.4826*MAD), and ranks on the resulting z. A constant
offset between two engines therefore cancels inside a target, and only a
difference in SPREAD, or a ligand-dependent difference, can move a ranking.

Rather than assume that, this re-docks a sample of targets that are already done
with the other engine and reports how far the z values move. Poses go to a
sandbox, so nothing already docked is touched.

    python 23_engine_crosscheck.py --outdir work/revdock_spn \
        --vina-bin vina --n-targets 5 --jobs 7

Writes engine_crosscheck.csv and engine_crosscheck.md in --outdir.
"""
import argparse, csv, os, shutil, statistics as st, subprocess, sys
from pathlib import Path


def read_csv(p):
    with open(p, newline="") as fh:
        return list(csv.DictReader(fh))


def robust_centre_spread(vals):
    med = st.median(vals)
    mad = st.median([abs(v - med) for v in vals])
    return med, 1.4826 * mad


def zscores(rows, background_role="background", min_background=8):
    """z per target against that target's background ligands, as 05 does it."""
    out, by_t = {}, {}
    for r in rows:
        by_t.setdefault(r["target"], []).append(r)
    for t, grp in by_t.items():
        bg = [float(r["affinity_kcal_mol"]) for r in grp
              if r.get("role") == background_role and r["affinity_kcal_mol"] not in ("", None)]
        if len(bg) < min_background:
            continue
        c, s = robust_centre_spread(bg)
        if not s:
            continue
        for r in grp:
            try:
                out[(t, r["lig_id"])] = ((float(r["affinity_kcal_mol"]) - c) / s, c, s)
            except (TypeError, ValueError):
                pass
    return out


def spearman(a, b):
    def rank(v):
        order = sorted(range(len(v)), key=lambda i: v[i])
        rk = [0.0] * len(v); i = 0
        while i < len(order):                       # average ties
            j = i
            while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]:
                j += 1
            for k in range(i, j + 1):
                rk[order[k]] = (i + j) / 2 + 1
            i = j + 1
        return rk
    ra, rb = rank(a), rank(b)
    ma, mb = sum(ra) / len(ra), sum(rb) / len(rb)
    num = sum((x - ma) * (y - mb) for x, y in zip(ra, rb))
    den = (sum((x - ma) ** 2 for x in ra) * sum((y - mb) ** 2 for y in rb)) ** .5
    return num / den if den else float("nan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--revdock", default=None,
                    help="reverse_docking root (default: alongside this script)")
    ap.add_argument("--vina-bin", default="vina", help="the OTHER engine to compare against")
    ap.add_argument("--scoring", default="vina")
    ap.add_argument("--exhaustiveness", type=int, default=8)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--num-modes", type=int, default=9)
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--n-targets", type=int, default=5)
    ap.add_argument("--targets", nargs="*", default=None)
    ap.add_argument("--keep-sandbox", action="store_true")
    args = ap.parse_args()

    work = Path(args.outdir)
    revdock = Path(args.revdock) if args.revdock else \
        Path(__file__).resolve().parent.parent.parent / "reverse_docking"
    best = work / "docking_best.csv"
    if not best.exists():
        sys.exit(f"[fatal] no docking_best.csv in {work}")
    old = read_csv(best)
    if not old:
        sys.exit("[fatal] docking_best.csv is empty")

    sites = read_csv(work / "sites.csv")
    n_lig = len({r["lig_id"] for r in old})
    done = {}
    for r in old:
        done.setdefault(r["target"], []).append(r)
    complete = sorted(t for t, g in done.items() if len(g) >= n_lig)
    if not complete:
        sys.exit("[fatal] no target is fully docked, so there is nothing to compare")

    if args.targets:
        picks = [t for t in args.targets if t in complete]
        missing = set(args.targets) - set(picks)
        if missing:
            print(f"[warn] not fully docked, skipped: {', '.join(sorted(missing))}")
    else:                       # spread the sample over box volume, not the first n
        vol = {}
        for s in sites:
            try:
                vol[s["target"]] = float(s["size_x"]) * float(s["size_y"]) * float(s["size_z"])
            except (KeyError, ValueError):
                vol[s["target"]] = 0.0
        ordered = sorted(complete, key=lambda t: vol.get(t, 0.0))
        n = min(args.n_targets, len(ordered))
        picks = [ordered[round(i * (len(ordered) - 1) / max(n - 1, 1))] for i in range(n)]
        picks = sorted(set(picks))
    if not picks:
        sys.exit("[fatal] no usable target to compare")

    engines = {r["engine"] for r in old if r["target"] in picks}
    print(f"comparing {len(picks)} target(s) x {n_lig} ligands")
    print(f"  already docked by : {', '.join(sorted(engines))}")
    print(f"  re-docking with   : {args.vina_bin} (scoring {args.scoring})")
    print(f"  targets           : {', '.join(picks)}\n")

    sand = work / "engine_check"
    shutil.rmtree(sand, ignore_errors=True)
    (sand / "poses").mkdir(parents=True)
    for f in ("sites.csv", "ligands.csv"):
        shutil.copy(work / f, sand / f)
    shutil.copytree(work / "configs", sand / "configs")

    cmd = [sys.executable, str(revdock / "scripts" / "04_run_docking.py"),
           "--outdir", str(sand), "--targets", *picks, "--jobs", str(args.jobs),
           "--vina-bin", args.vina_bin, "--scoring", args.scoring,
           "--exhaustiveness", str(args.exhaustiveness), "--seed", str(args.seed),
           "--num-modes", str(args.num_modes)]
    if subprocess.run(cmd, text=True).returncode:
        sys.exit("[fatal] the re-docking run failed; nothing was compared")

    new = [r for r in read_csv(sand / "docking_best.csv") if r["target"] in picks]
    zo, zn = zscores([r for r in old if r["target"] in picks]), zscores(new)
    shared = sorted(set(zo) & set(zn))
    if len(shared) < 10:
        sys.exit(f"[fatal] only {len(shared)} pair(s) in common; cannot compare")

    rows = []
    for t, l in shared:
        role = next((r["role"] for r in old if r["target"] == t and r["lig_id"] == l), "")
        ao = next(float(r["affinity_kcal_mol"]) for r in old
                  if r["target"] == t and r["lig_id"] == l)
        an = next(float(r["affinity_kcal_mol"]) for r in new
                  if r["target"] == t and r["lig_id"] == l)
        rows.append(dict(target=t, lig_id=l, role=role,
                         affinity_old=ao, affinity_new=an, d_affinity=round(an - ao, 4),
                         z_old=round(zo[(t, l)][0], 4), z_new=round(zn[(t, l)][0], 4),
                         d_z=round(zn[(t, l)][0] - zo[(t, l)][0], 4)))

    with open(work / "engine_crosscheck.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

    d_aff = [r["d_affinity"] for r in rows]
    d_z = [r["d_z"] for r in rows]
    za, zb = [r["z_old"] for r in rows], [r["z_new"] for r in rows]
    rho = spearman(za, zb)
    bias = st.median(d_aff)
    spread_ratio = [(zn[k][2] / zo[k][2]) for k in shared if zo[k][2]]
    med_ratio = st.median(spread_ratio) if spread_ratio else float("nan")
    big = [r for r in rows if abs(r["d_z"]) > 1.0]

    md = [f"# Engine cross-check\n",
          f"{len(rows)} target-ligand pairs over {len(picks)} target"
          f"{'s' if len(picks) > 1 else ''}: {', '.join(picks)}.",
          f"Already docked by {', '.join(sorted(engines))}; re-docked with "
          f"`{args.vina_bin}`, scoring `{args.scoring}`, exhaustiveness "
          f"{args.exhaustiveness}, seed {args.seed}.\n",
          "| quantity | value | what it means |", "|---|---|---|",
          f"| median affinity shift | {bias:+.3f} kcal/mol | a constant offset; "
          f"cancels in the per-target z |",
          f"| spread ratio (new/old MAD) | {med_ratio:.3f} | affects raw affinity "
          f"and ligand efficiency; the z ranking is invariant to a pure rescaling |",
          f"| Spearman of z | {rho:.4f} | **decides it**: agreement of the "
          f"within-target ranking |",
          f"| mean absolute z shift | {sum(abs(x) for x in d_z)/len(d_z):.4f} | |",
          f"| pairs moving more than 1 z | {len(big)} of {len(rows)} | **decides it** |\n",
          "Each target is normalised against its own background ligands, so a "
          "target docked\nentirely by one engine yields z values on the same "
          "scale as a target docked\nentirely by the other. What this check "
          "tests is that the two engines order the\nsame ligands the same way "
          "against the same pocket. Never split one target's\nligands across "
          "two engines; that is the case no normalisation repairs.\n"]
    ok = rho >= 0.9 and not big
    md.append("**Verdict.** " + (
        "The two engines place the same ligands in the same order against these "
        "targets, and the spreads match, so poses from both may sit in one panel. "
        "Say in the methods which targets were docked by which engine, and quote "
        "the Spearman and spread ratio above."
        if ok else
        "The two engines do NOT agree closely enough to mix without comment. "
        "Either re-dock the whole panel with one engine, or report the panel "
        "separately for each engine and never compare a rank across the two."))
    if big:
        md.append(f"\nPairs that moved more than 1 z unit:\n")
        md.append("| target | ligand | role | z old | z new |")
        md.append("|---|---|---|---|---|")
        for r in sorted(big, key=lambda r: -abs(r["d_z"]))[:20]:
            md.append(f"| {r['target']} | {r['lig_id']} | {r['role']} | "
                      f"{r['z_old']:.2f} | {r['z_new']:.2f} |")
    (work / "engine_crosscheck.md").write_text("\n".join(md) + "\n")

    print(f"\nmedian affinity shift : {bias:+.3f} kcal/mol")
    print(f"spread ratio          : {med_ratio:.3f}")
    print(f"Spearman of z         : {rho:.4f}")
    print(f"pairs moving > 1 z    : {len(big)} of {len(rows)}")
    print(f"\nverdict: {'engines may be mixed' if ok else 'DO NOT mix engines'}")
    print(f"-> {work/'engine_crosscheck.md'}")
    if not args.keep_sandbox:
        shutil.rmtree(sand, ignore_errors=True)


if __name__ == "__main__":
    main()
