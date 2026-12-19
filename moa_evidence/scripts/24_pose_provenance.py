#!/usr/bin/env python3
"""
Recover, record and enforce the true provenance of every pose on disk.

04_run_docking.py rebuilds docking_raw.csv by reading every pose back from disk
and stamping each row with `engine`, `scoring`, `exhaustiveness` and `seed`
taken from ITS OWN command line, not from whatever produced that pose. So one
CPU timing probe, run with the script's defaults, relabelled 1,755 Uni-Dock
poses as `engine=vina, exhaustiveness=16`. The poses were untouched; only the
columns lied, and those columns are what section 8 and the methods read.

The per-pose log files do carry the truth: 22_unidock_gpu.py writes an
`engine:` line, AutoDock Vina writes its own banner. This reads them back into
`pose_provenance.csv`, then stamps the tables from that file instead of argv.

    # look, change nothing
    python 24_pose_provenance.py --outdir work/revdock_spn

    # delete poses that do not belong, then re-stamp the tables
    python 24_pose_provenance.py --outdir work/revdock_spn \
        --expect-engine unidock --expect-exhaustiveness 8 \
        --prune-partial --prune-mismatched --apply
    python 24_pose_provenance.py --outdir work/revdock_spn --stamp
"""
import argparse, csv, os, re, sys, time
from collections import Counter, defaultdict
from pathlib import Path

ENGINE_LINE = re.compile(r"^engine:\s*(\S+)", re.M)
SCORING_LINE = re.compile(r"^scoring:\s*(\S+)", re.M)
EXH_FLAG = re.compile(r"--exhaustiveness[\s=]+(\d+)")
SEED_FLAG = re.compile(r"--seed[\s=]+(-?\d+)")
VINA_BANNER = re.compile(r"AutoDock Vina|Vina-GPU|smina", re.I)
# Uni-Dock driven through 04_run_docking.py leaves its own stdout in the log
# rather than the "engine:" header 22_unidock_gpu.py writes, so it is matched
# first: its banner also mentions AutoDock Vina, whose function it implements.
UNIDOCK_BANNER = re.compile(r"uni-?dock", re.I)


def read_csv(p):
    with open(p, newline="") as fh:
        return list(csv.DictReader(fh))


def provenance_of(log_text):
    """(engine, scoring, exhaustiveness, seed) as the log records them."""
    if not log_text:
        return ("unknown", "unknown", "", "")
    m = ENGINE_LINE.search(log_text)
    if m:                                    # written by 22_unidock_gpu.py
        eng = Path(m.group(1)).name
        sco = (SCORING_LINE.search(log_text) or [None, "unknown"])[1] \
            if SCORING_LINE.search(log_text) else "unknown"
        exh = (EXH_FLAG.search(log_text) or [None, ""])[1] if EXH_FLAG.search(log_text) else ""
        sd = (SEED_FLAG.search(log_text) or [None, ""])[1] if SEED_FLAG.search(log_text) else ""
        return (eng, sco, exh, sd)
    if UNIDOCK_BANNER.search(log_text):      # Uni-Dock run through 04
        exh = (EXH_FLAG.search(log_text) or [None, ""])[1] if EXH_FLAG.search(log_text) else ""
        sd = (SEED_FLAG.search(log_text) or [None, ""])[1] if SEED_FLAG.search(log_text) else ""
        return ("unidock", "vina", exh, sd)
    if VINA_BANNER.search(log_text):         # AutoDock Vina's own stdout
        exh = (EXH_FLAG.search(log_text) or [None, ""])[1] if EXH_FLAG.search(log_text) else ""
        return ("vina", "vina", exh, "")
    return ("unknown", "unknown", "", "")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--expect-engine", default=None)
    ap.add_argument("--expect-scoring", default=None)
    ap.add_argument("--expect-exhaustiveness", type=int, default=None)
    ap.add_argument("--prune-partial", action="store_true",
                    help="delete poses of any target that is not fully docked")
    ap.add_argument("--prune-mismatched", action="store_true",
                    help="delete poses whose recovered engine/scoring/exhaustiveness "
                         "differs from what is expected")
    ap.add_argument("--apply", action="store_true", help="actually delete; default is a dry run")
    ap.add_argument("--stamp", action="store_true",
                    help="rewrite the provenance columns of docking_raw.csv and "
                         "docking_best.csv from pose_provenance.csv")
    args = ap.parse_args()

    work = Path(args.outdir)
    posedir, logdir = work / "poses", work / "logs"
    if not posedir.is_dir():
        sys.exit(f"[fatal] no poses directory in {work}")
    ligs = read_csv(work / "ligands.csv")
    n_lig = len(ligs)

    rows, by_target = [], defaultdict(list)
    files = sorted(p for p in posedir.iterdir() if p.suffix.lower() in (".pdbqt", ".sdf"))
    print(f"reading {len(files)} pose file(s) and their logs ...", flush=True)
    print("   (one small-file read each, so on Google Drive this is minutes, "
          "not seconds)", flush=True)
    _t0 = time.time()
    for i, pf in enumerate(files, 1):
        if "__" not in pf.stem:
            continue
        target, lig = pf.stem.split("__", 1)
        lf = logdir / f"{pf.stem}.log"
        eng, sco, exh, sd = provenance_of(
            lf.read_text(errors="replace") if lf.exists() else "")
        r = dict(target=target, lig_id=lig, pose_file=pf.name, engine=eng,
                 scoring=sco, exhaustiveness=exh, seed=sd,
                 mtime=int(pf.stat().st_mtime))
        rows.append(r); by_target[target].append(r)
        if i % 100 == 0 or i == len(files):
            el = time.time() - _t0
            eta = el / i * (len(files) - i)
            print(f"   {i}/{len(files)}   {el/60:.1f} min elapsed, "
                  f"about {eta/60:.1f} min left", flush=True)

    if not rows:
        sys.exit("[fatal] no pose files found")
    with open(work / "pose_provenance.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    print(f"-> {work/'pose_provenance.csv'}  ({len(rows)} pose(s))\n")

    print("engine, as the logs record it:")
    for k, v in Counter(r["engine"] for r in rows).most_common():
        print(f"   {k:<12} {v:>6}")
    print("exhaustiveness:")
    for k, v in Counter(r["exhaustiveness"] or "unrecorded" for r in rows).most_common():
        print(f"   {k:<12} {v:>6}")

    partial = {t: g for t, g in by_target.items() if 0 < len(g) < n_lig}
    missing_pairs = sum(n_lig - len(g) for g in by_target.values() if len(g) < n_lig)
    mixed = {t: g for t, g in by_target.items()
             if len({r["engine"] for r in g}) > 1}
    print(f"\ntargets fully docked ({n_lig} ligands): "
          f"{sum(1 for g in by_target.values() if len(g) >= n_lig)}")
    print(f"targets partly docked               : {len(partial)}")
    if partial:
        for t, g in sorted(partial.items())[:10]:
            print(f"   {t:<22} {len(g):>3}/{n_lig}  "
                  f"{','.join(sorted({r['engine'] for r in g}))}")
    if mixed:
        print(f"\n! {len(mixed)} target(s) have poses from more than one engine: "
              f"{', '.join(sorted(mixed))}")
    else:
        print("every target's poses come from a single engine")
    if missing_pairs:
        print(f"{missing_pairs} pair(s) on these targets are still to dock")

    doomed = {}
    if args.prune_partial:
        # A target that is merely unfinished is not a problem: the docking cell
        # skips poses that exist and finishes the rest. Deleting its poses would
        # throw away good work and re-dock it for nothing. Only a target whose
        # own poses disagree with each other has to be redone as a whole, because
        # the per-target normalisation cannot span two engines.
        for t, g in partial.items():
            if len({r["engine"] for r in g}) > 1 or len({r["scoring"] for r in g}) > 1:
                for r in g:
                    doomed[r["pose_file"]] = (f"target {len(g)}/{n_lig} docked AND "
                                              f"internally mixed; redo it whole")
            else:
                print(f"   {t}: {len(g)}/{n_lig}, all {sorted({r['engine'] for r in g})[0]}"
                      f" - left alone, the docking cell will finish it")
    if args.prune_mismatched:
        for r in rows:
            why = []
            if args.expect_engine and r["engine"] != args.expect_engine:
                why.append(f"engine {r['engine']}")
            if args.expect_scoring and r["scoring"] not in (args.expect_scoring, "unknown"):
                why.append(f"scoring {r['scoring']}")
            if args.expect_exhaustiveness and r["exhaustiveness"] \
                    and int(r["exhaustiveness"]) != args.expect_exhaustiveness:
                why.append(f"exhaustiveness {r['exhaustiveness']}")
            if why:
                doomed[r["pose_file"]] = ", ".join(why)

    if doomed:
        print(f"\n{len(doomed)} pose file(s) would be deleted:")
        for f, why in sorted(doomed.items())[:15]:
            print(f"   {f:<46} {why}")
        if len(doomed) > 15:
            print(f"   ... and {len(doomed)-15} more")
        if args.apply:
            for f in doomed:
                (posedir / f).unlink(missing_ok=True)
                (logdir / f"{Path(f).stem}.log").unlink(missing_ok=True)
            print(f"\ndeleted {len(doomed)}. Re-dock those targets with one engine.")
        else:
            print("\ndry run; add --apply to delete them")
    elif args.prune_partial or args.prune_mismatched:
        print("\nnothing to delete")

    if args.stamp:
        prov = {(r["target"], r["lig_id"]): r for r in rows}
        for name in ("docking_raw.csv", "docking_best.csv"):
            p = work / name
            if not p.exists():
                continue
            tab = read_csv(p)
            n = 0
            for r in tab:
                src = prov.get((r["target"], r["lig_id"]))
                if not src or src["engine"] == "unknown":
                    continue
                r["engine"] = src["engine"]
                r["scoring"] = src["scoring"]
                if src["exhaustiveness"]:
                    r["exhaustiveness"] = src["exhaustiveness"]
                if src["seed"]:
                    r["seed"] = src["seed"]
                n += 1
            with open(p, "w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(tab[0])); w.writeheader(); w.writerows(tab)
            print(f"stamped {n}/{len(tab)} row(s) of {name} from the pose logs")
        print("Run this again with --stamp after every 7a.3 rebuild.")


if __name__ == "__main__":
    main()
