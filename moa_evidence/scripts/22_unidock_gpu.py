#!/usr/bin/env python3
"""
Evidence line 2, step C (GPU) - batched reverse docking with Uni-Dock.

A GPU-accelerated stand-in for 04_run_docking.py. It does not replace it: it
writes pose files under exactly the names 04 expects, so one final call to
04_run_docking.py rebuilds docking_raw.csv and docking_best.csv from disk
without docking anything again, and steps 05 to 07 run unchanged.

Why a wrapper rather than --vina-bin unidock. Uni-Dock accepts the same
--config/--receptor/--ligand flags as Vina, so it will run pair by pair, but
that leaves the GPU almost idle: the throughput comes from --ligand_index, which
sends a whole ligand set against one receptor in a single call. Reverse docking
is many receptors against few ligands, which is the inverse of what these tools
are built for, so the natural batch here is one receptor with every ligand, and
that is what this script does.

Scoring function: Uni-Dock's "vina" is the same function AutoDock Vina uses, so
scores stay comparable with runs made by 04_run_docking.py and with earlier work
on the same compounds. "ad4" is a different function and is not comparable; use
it only if you intend to re-establish what a rank means, controls included.

Resumable: a pair whose pose file already exists is skipped, so re-running after
a disconnect continues where it stopped.

Usage
-----
python 22_unidock_gpu.py --outdir work/revdock_spn --exhaustiveness 8
python 22_unidock_gpu.py --outdir work/revdock_spn --targets 7XYZ 6ABC --check-only
"""
import argparse
import csv
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

AFF = re.compile(r"REMARK\s+VINA\s+RESULT:\s*([-\d.]+)")


def read_csv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def find_output(tmp: Path, stem: str):
    """Uni-Dock names batch output after the ligand; the suffix has varied
    between releases, so match on the stem instead of assuming one."""
    cands = []
    for pat in (f"{stem}_out.pdbqt", f"{stem}.pdbqt", f"{stem}_out.sdf", f"{stem}.sdf"):
        cands += sorted(tmp.glob(pat))
    if not cands:
        cands = [p for p in tmp.iterdir()
                 if p.is_file() and p.stem.startswith(stem)
                 and p.suffix.lower() in (".pdbqt", ".sdf")]
    return cands[0] if cands else None


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outdir", required=True,
                    help="the reverse_docking work directory holding sites.csv and ligands.csv")
    ap.add_argument("--unidock-bin", default="unidock")
    ap.add_argument("--exhaustiveness", type=int, default=8)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--num-modes", type=int, default=9)
    ap.add_argument("--scoring", default="vina", choices=["vina", "vinardo", "ad4"])
    ap.add_argument("--search-mode", default="",
                    help="Uni-Dock preset (fast | balance | detail); overrides "
                         "--exhaustiveness when set")
    ap.add_argument("--targets", nargs="*", default=None, help="subset of target names")
    ap.add_argument("--ligands", nargs="*", default=None, help="subset of ligand ids")
    ap.add_argument("--max-batch", type=int, default=0,
                    help="split a receptor's ligands into batches of this size "
                         "(0 = all at once); lower it if the GPU runs out of memory")
    ap.add_argument("--timeout", type=int, default=7200)
    ap.add_argument("--overwrite", action="store_true")
    ap.add_argument("--check-only", action="store_true",
                    help="report what would run and exit")
    args = ap.parse_args()

    out = Path(args.outdir)
    sites = read_csv(out / "sites.csv")
    ligs = read_csv(out / "ligands.csv")
    if args.targets:
        keep = set(args.targets)
        sites = [s for s in sites if s["target"] in keep]
    if args.ligands:
        keep = set(args.ligands)
        ligs = [l for l in ligs if l["lig_id"] in keep]
    if not sites or not ligs:
        sys.exit("[fatal] nothing to dock after filtering")

    posedir = out / "poses"
    logdir = out / "logs"
    tmproot = out / ".unidock_tmp"
    for d in (posedir, logdir, tmproot):
        d.mkdir(parents=True, exist_ok=True)

    todo = {}
    for s in sites:
        missing = [l for l in ligs
                   if args.overwrite
                   or not (posedir / f"{s['target']}__{l['lig_id']}.pdbqt").exists()]
        if missing:
            todo[s["target"]] = (s, missing)

    n_pairs = sum(len(v[1]) for v in todo.values())
    print(f"receptors: {len(sites)}   ligands: {len(ligs)}")
    print(f"pairs still to dock: {n_pairs} across {len(todo)} receptor(s)")
    if not todo:
        print("nothing to do; every pose is already on disk")
        return
    if args.check_only:
        for t, (_, miss) in sorted(todo.items()):
            print(f"  {t:<22} {len(miss)} ligand(s)")
        return

    exe = shutil.which(args.unidock_bin)
    if not exe:
        sys.exit(f"[fatal] '{args.unidock_bin}' not on PATH. Install it, or run "
                 f"04_run_docking.py on the CPU instead.")
    print(f"engine: {exe}   scoring: {args.scoring}")

    t0 = time.time()
    done_pairs = failed_pairs = 0
    unparsed = []

    for n, (target, (site, missing)) in enumerate(sorted(todo.items()), 1):
        batches = ([missing] if args.max_batch <= 0
                   else [missing[i:i + args.max_batch]
                         for i in range(0, len(missing), args.max_batch)])
        print(f"\n[{n}/{len(todo)}] {target}: {len(missing)} ligand(s) "
              f"in {len(batches)} batch(es)")

        for bi, batch in enumerate(batches, 1):
            tmp = tmproot / f"{target}_b{bi}"
            if tmp.exists():
                shutil.rmtree(tmp)
            tmp.mkdir(parents=True)
            index = tmp / "ligands.txt"
            index.write_text("\n".join(l["ligand_pdbqt"] for l in batch) + "\n")

            cmd = [exe,
                   "--receptor", site["receptor_pdbqt"],
                   "--ligand_index", str(index),
                   "--dir", str(tmp),
                   "--center_x", site["center_x"], "--center_y", site["center_y"],
                   "--center_z", site["center_z"],
                   "--size_x", site["size_x"], "--size_y", site["size_y"],
                   "--size_z", site["size_z"],
                   "--num_modes", str(args.num_modes),
                   "--seed", str(args.seed),
                   "--scoring", args.scoring]
            if args.search_mode:
                cmd += ["--search_mode", args.search_mode]
            else:
                cmd += ["--exhaustiveness", str(args.exhaustiveness)]

            try:
                r = subprocess.run([str(c) for c in cmd], capture_output=True,
                                   text=True, timeout=args.timeout)
                stdout, stderr, rc = r.stdout or "", r.stderr or "", r.returncode
            except Exception as exc:                       # noqa: BLE001
                stdout, stderr, rc = "", f"{type(exc).__name__}: {exc}", 1

            moved = 0
            for l in batch:
                stem = Path(l["ligand_pdbqt"]).stem
                src = find_output(tmp, stem)
                dst = posedir / f"{target}__{l['lig_id']}.pdbqt"
                log = logdir / f"{target}__{l['lig_id']}.log"
                if src is None:
                    failed_pairs += 1
                    log.write_text(f"no Uni-Dock output for {stem}\n"
                                   f"--- stdout ---\n{stdout}\n--- stderr ---\n{stderr}\n")
                    continue
                if src.suffix.lower() == ".sdf":
                    dst = dst.with_suffix(".sdf")
                shutil.move(str(src), str(dst))
                log.write_text(f"engine: {exe}\nscoring: {args.scoring}\n"
                               f"command: {' '.join(str(c) for c in cmd)}\n"
                               f"--- stdout ---\n{stdout}\n--- stderr ---\n{stderr}\n")
                if dst.suffix == ".pdbqt" and not AFF.search(dst.read_text(errors="replace")):
                    unparsed.append(dst.name)
                moved += 1
                done_pairs += 1

            print(f"   batch {bi}: rc={rc}  poses written {moved}/{len(batch)}"
                  f"  ({(time.time()-t0)/60:.1f} min elapsed)")
            if moved == 0 and stderr:
                print("   " + stderr.strip().splitlines()[-1][:160])
            shutil.rmtree(tmp, ignore_errors=True)

    wall = time.time() - t0
    print(f"\nposes written: {done_pairs}   pairs with no output: {failed_pairs}")
    print(f"wall clock: {wall/60:.1f} min")

    # the run time belongs in the methods, and a printed line is lost when the
    # Colab session ends, so it is recorded beside the poses
    try:
        import csv as _csv, platform, datetime
        gpu = ""
        try:
            gpu = subprocess.run(["nvidia-smi", "--query-gpu=name",
                                  "--format=csv,noheader"], text=True,
                                 capture_output=True, timeout=30).stdout.strip()
        except (OSError, subprocess.SubprocessError):
            pass
        rec = os.path.join(args.outdir, "docking_timing.csv")
        new_file = not os.path.exists(rec)
        with open(rec, "a", newline="") as fh:
            w = _csv.writer(fh)
            if new_file:
                w.writerow(["finished", "engine", "scoring", "exhaustiveness",
                            "pairs_docked", "pairs_failed", "wall_clock_min",
                            "sec_per_pair", "device", "host"])
            w.writerow([datetime.datetime.now().isoformat(timespec="seconds"),
                        os.path.basename(str(exe)), args.scoring,
                        args.exhaustiveness, done_pairs, failed_pairs,
                        f"{wall/60:.1f}",
                        f"{wall/done_pairs:.1f}" if done_pairs else "",
                        gpu or "unknown", platform.node()])
        print(f"timing appended to {rec}")
    except OSError as e:
        print(f"(could not record the timing: {e})")

    if unparsed:
        print(f"\n! {len(unparsed)} pose file(s) carry no 'REMARK VINA RESULT' line, "
              f"e.g. {unparsed[0]}.")
        print("  05_analyze_moa.py reads affinities from that line or from the saved")
        print("  stdout. Check one of these files before trusting the ranking.")

    print("\nNext, rebuild the tables without re-docking:")
    print(f"  python <reverse_docking>/scripts/04_run_docking.py --outdir {out} "
          f"--jobs 1 --vina-bin {args.unidock_bin} \\")
    print(f"      --exhaustiveness {args.exhaustiveness} --seed {args.seed} "
          f"--num-modes {args.num_modes}")
    print("Every pair with a pose on disk is read back as cached, so this only")
    print("regenerates docking_raw.csv and docking_best.csv. Pass the same")
    print("exhaustiveness, seed and num-modes used here: those columns are written")
    print("from 04's own arguments, so its defaults would otherwise be recorded as")
    print("the settings of this run.")


if __name__ == "__main__":
    main()
