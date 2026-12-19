#!/usr/bin/env python3
"""
04_run_docking.py -- dock every ligand into every receptor and collect the scores.

This is the cross-docking step of reverse docking: one ligand set against a
whole target panel. Both sets come from the command line.

  # everything prepared by 01 and 02, 4 jobs in parallel
  python 04_run_docking.py --outdir work --jobs 4

  # a subset, a different engine, and smina's Vinardo function
  python 04_run_docking.py --outdir work \
      --targets 8XF8 1T2W --ligands FAS-I-53a BA-II-19 \
      --vina-bin smina --scoring vinardo --exhaustiveness 32

  # add consensus rescoring of the best pose (smina only)
  python 04_run_docking.py --outdir work --rescore vina,vinardo,ad4_scoring

Outputs, under <outdir>:
  poses/<TARGET>__<LIGAND>.pdbqt   (or .sdf with smina)
  logs/<TARGET>__<LIGAND>.log
  docking_raw.csv                  every pose of every pair
  docking_best.csv                 best pose per pair, plus any rescores
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import re
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import need, run, read_csv, write_csv, as_float, log

VINA_REMARK = re.compile(r"^REMARK\s+VINA\s+RESULT:\s*([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)")
STDOUT_ROW = re.compile(r"^\s*(\d+)\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s*$")
AFFINITY_ONLY = re.compile(r"Affinity:\s*([-\d.]+)")
SDF_TAG = re.compile(r"^>\s*<([^>]+)>[^\n]*\n[ \t]*([^\n]*)",
                     re.MULTILINE)


def parse_args():
    p = argparse.ArgumentParser(
        description="Cross-dock a ligand set against a target panel.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("--outdir", default="work")
    p.add_argument("--sites", default=None, help="default <outdir>/sites.csv")
    p.add_argument("--ligand-table", default=None, help="default <outdir>/ligands.csv")
    p.add_argument("--targets", nargs="*", default=None,
                   help="restrict to these target names (default: all in sites.csv)")
    p.add_argument("--ligands", nargs="*", default=None,
                   help="restrict to these ligand ids (default: all in ligands.csv)")
    p.add_argument("--vina-bin", default="vina",
                   help="docking executable: vina, smina, qvina2, vina_1.2.5 ...")
    p.add_argument("--config-dir", default=None,
                   help="use the config files from 03 instead of passing the box "
                        "on the command line (default <outdir>/configs if present)")
    p.add_argument("--exhaustiveness", type=int, default=16)
    p.add_argument("--num-modes", type=int, default=9)
    p.add_argument("--energy-range", type=float, default=4.0)
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--cpu", type=int, default=1, help="threads per docking job")
    p.add_argument("--jobs", type=int, default=2, help="docking jobs run in parallel")
    p.add_argument("--scoring", default=None,
                   help="scoring function (smina / vina 1.2: vinardo, ad4_scoring ...)")
    p.add_argument("--rescore", default="",
                   help="comma-separated scoring functions to re-score the best pose "
                        "with (requires smina); e.g. vina,vinardo,ad4_scoring")
    p.add_argument("--rescore-bin", default="smina")
    p.add_argument("--timeout", type=int, default=3600, help="seconds per docking job")
    p.add_argument("--out-format", choices=["pdbqt", "sdf"], default=None,
                   help="pose format; default pdbqt for vina, sdf for smina")
    p.add_argument("--overwrite", action="store_true")
    p.add_argument("--only-this-run", action="store_true",
                   help="write tables for the pairs docked in this invocation only; "
                        "by default every pose already on disk is included, so "
                        "running 04 in batches builds one complete table")
    p.add_argument("--dry-run", action="store_true", help="print the commands only")
    return p.parse_args()


def parse_poses(out_path: Path, stdout: str):
    """-> [(mode, affinity, rmsd_lb, rmsd_ub)] from the pose file, else stdout."""
    poses = []
    if out_path.exists() and out_path.stat().st_size > 0:
        text = out_path.read_text(errors="replace")
        if out_path.suffix == ".pdbqt":
            for line in text.splitlines():
                m = VINA_REMARK.match(line)
                if m:
                    poses.append((len(poses) + 1, float(m.group(1)),
                                  float(m.group(2)), float(m.group(3))))
        else:  # sdf from smina / gnina
            for b in text.split("$$$$"):
                tags = {k.strip().lower(): v.strip() for k, v in SDF_TAG.findall(b)}
                aff = next((as_float(v) for k, v in tags.items()
                            if k in ("minimizedaffinity", "affinity", "cnn_affinity",
                                     "cnnaffinity")), None)
                rmsd = next((as_float(v) for k, v in tags.items()
                             if "rmsd" in k), None)
                if aff is not None:
                    poses.append((len(poses) + 1, aff,
                                  rmsd if rmsd is not None else 0.0,
                                  rmsd if rmsd is not None else 0.0))
    if not poses:
        for line in stdout.splitlines():
            m = STDOUT_ROW.match(line)
            if m:
                poses.append((int(m.group(1)), float(m.group(2)),
                              float(m.group(3)), float(m.group(4))))
    return poses


def build_cmd(args, site, lig, out_path, log_path, cfg: Path | None):
    cmd = [args.vina_bin]
    if cfg is not None:
        cmd += ["--config", str(cfg), "--ligand", lig["ligand_pdbqt"]]
    else:
        cmd += ["--receptor", site["receptor_pdbqt"], "--ligand", lig["ligand_pdbqt"],
                "--center_x", site["center_x"], "--center_y", site["center_y"],
                "--center_z", site["center_z"],
                "--size_x", site["size_x"], "--size_y", site["size_y"],
                "--size_z", site["size_z"],
                "--exhaustiveness", args.exhaustiveness, "--num_modes", args.num_modes,
                "--energy_range", args.energy_range, "--seed", args.seed,
                "--cpu", args.cpu]
    if args.scoring:
        cmd += ["--scoring", args.scoring]
    cmd += ["--out", str(out_path)]
    return cmd


def dock_one(args, site, lig, posedir, logdir, cfg):
    tag = f"{site['target']}__{lig['lig_id']}"
    ext = args.out_format or ("sdf" if "smina" in Path(args.vina_bin).name else "pdbqt")
    out_path = posedir / f"{tag}.{ext}"
    log_path = logdir / f"{tag}.log"

    if not args.overwrite and out_path.exists():
        poses = parse_poses(out_path, log_path.read_text(errors="replace")
                            if log_path.exists() else "")
        if poses:
            return tag, poses, "cached", ""

    cmd = build_cmd(args, site, lig, out_path, log_path, cfg)
    if args.dry_run:
        log("  " + " ".join(str(c) for c in cmd))
        return tag, [], "dry-run", ""
    t0 = time.time()
    try:
        r = run(cmd, timeout=args.timeout)
    except Exception as e:
        return tag, [], "error", f"{type(e).__name__}: {e}"
    log_path.write_text((r.stdout or "") + "\n--- stderr ---\n" + (r.stderr or ""))
    poses = parse_poses(out_path, r.stdout or "")
    if not poses:
        return tag, [], "failed", (r.stderr or r.stdout or "")[-300:]
    return tag, poses, f"{time.time()-t0:.1f}s", ""


def rescore(args, site, lig, pose_file: Path, func: str):
    cmd = [args.rescore_bin, "--receptor", site["receptor_pdbqt"],
           "--ligand", str(pose_file), "--score_only", "--scoring", func, "--cpu", "1"]
    try:
        r = run(cmd, timeout=600)
    except Exception:
        return None
    vals = [float(m) for m in AFFINITY_ONLY.findall(r.stdout or "")]
    return vals[0] if vals else None


def main():
    args = parse_args()
    out = Path(args.outdir)
    sites = read_csv(args.sites or out / "sites.csv")
    ligs = read_csv(args.ligand_table or out / "ligands.csv")
    if not sites:
        sys.exit("[fatal] no sites.csv -- run 01_prepare_receptors.py first")
    if not ligs:
        sys.exit("[fatal] no ligands.csv -- run 02_prepare_ligands.py first")

    all_sites, all_ligs = list(sites), list(ligs)
    if args.targets:
        want = {t.upper() for t in args.targets}
        sites = [s for s in sites if s["target"].upper() in want]
    if args.ligands:
        want = set(args.ligands)
        ligs = [l for l in ligs if l["lig_id"] in want]
    if not sites or not ligs:
        sys.exit("[fatal] --targets / --ligands filtered everything out")

    if not args.dry_run:
        need(args.vina_bin, "Install AutoDock Vina (https://vina.scripps.edu) or smina")
    cfgdir = Path(args.config_dir) if args.config_dir else out / "configs"
    use_cfg = cfgdir.is_dir() and any(cfgdir.glob("*.txt"))
    if use_cfg:
        log(f"using config files from {cfgdir}")

    posedir, logdir = out / "poses", out / "logs"
    posedir.mkdir(parents=True, exist_ok=True)
    logdir.mkdir(parents=True, exist_ok=True)

    pairs = [(s, l) for s in sites for l in ligs]
    log(f"{len(sites)} target(s) x {len(ligs)} ligand(s) = {len(pairs)} docking runs, "
        f"{args.jobs} in parallel")

    raw, done, failed = [], 0, []
    with cf.ThreadPoolExecutor(max_workers=max(1, args.jobs)) as pool:
        futs = {}
        for s, l in pairs:
            cfg = (cfgdir / f"{s['target']}.txt") if use_cfg else None
            if cfg is not None and not cfg.exists():
                cfg = None
            futs[pool.submit(dock_one, args, s, l, posedir, logdir, cfg)] = (s, l)
        for fut in cf.as_completed(futs):
            s, l = futs[fut]
            tag, poses, status, err = fut.result()
            done += 1
            if not poses and status not in ("dry-run",):
                failed.append((tag, status, err))
                log(f"  [{done}/{len(pairs)}] {tag}: {status} {err[:120]}")
            else:
                best = min((p[1] for p in poses), default=float("nan"))
                log(f"  [{done}/{len(pairs)}] {tag}: {status} best {best:.2f} kcal/mol")
            for mode, aff, lb, ub in poses:
                raw.append(dict(target=s["target"], lig_id=l["lig_id"], mode=mode,
                                affinity_kcal_mol=aff, rmsd_lb=lb, rmsd_ub=ub,
                                engine=Path(args.vina_bin).name,
                                scoring=args.scoring or "default",
                                exhaustiveness=args.exhaustiveness, seed=args.seed))

    if args.dry_run:
        return

    # ---- rebuild the tables ------------------------------------------------- #
    # Unless --only-this-run, every pose file on disk is read back, so docking a
    # panel in batches (or resuming an interrupted run) still yields one complete
    # docking_raw.csv / docking_best.csv instead of just the last batch.
    ext = args.out_format or ("sdf" if "smina" in Path(args.vina_bin).name else "pdbqt")
    scope_sites = sites if args.only_this_run else all_sites
    scope_ligs = ligs if args.only_this_run else all_ligs
    site_by = {s["target"]: s for s in scope_sites}
    lig_by = {l["lig_id"]: l for l in scope_ligs}

    raw = []
    for s in scope_sites:
        for l in scope_ligs:
            pf = posedir / f"{s['target']}__{l['lig_id']}.{ext}"
            if not pf.exists():
                continue
            lf = logdir / f"{s['target']}__{l['lig_id']}.log"
            poses = parse_poses(pf, lf.read_text(errors="replace") if lf.exists() else "")
            for mode, aff, lb, ub in poses:
                raw.append(dict(target=s["target"], lig_id=l["lig_id"], mode=mode,
                                affinity_kcal_mol=aff, rmsd_lb=lb, rmsd_ub=ub,
                                engine=Path(args.vina_bin).name,
                                scoring=args.scoring or "default",
                                exhaustiveness=args.exhaustiveness, seed=args.seed))
    if not raw:
        sys.exit("[fatal] no pose could be read; see the logs")
    write_csv(raw, out / "docking_raw.csv")

    # best pose per pair, with optional consensus rescoring
    funcs = [f.strip() for f in args.rescore.split(",") if f.strip()]
    if funcs:
        need(args.rescore_bin, "Consensus rescoring needs smina on PATH")
    # reuse rescores already in the table: score_only is cheap but not free
    prev = {}
    best_csv = out / "docking_best.csv"
    if best_csv.exists() and not args.overwrite:
        for r in read_csv(best_csv):
            prev[(r.get("target"), r.get("lig_id"))] = r

    by_pair = {}
    for r in raw:
        k = (r["target"], r["lig_id"])
        if k not in by_pair or r["affinity_kcal_mol"] < by_pair[k]["affinity_kcal_mol"]:
            by_pair[k] = r

    best_rows, n_rescored = [], 0
    for (tgt, lid), r in sorted(by_pair.items()):
        row = dict(r)
        lig = lig_by[lid]
        heavy = as_float(lig.get("heavy_atoms"))
        row["role"] = lig.get("role", "")
        row["mic_uM"] = lig.get("mic_uM", "")
        row["known_target"] = lig.get("known_target", "")
        row["heavy_atoms"] = heavy
        row["ligand_efficiency"] = (round(-r["affinity_kcal_mol"] / heavy, 4)
                                    if heavy else None)
        row["pose_file"] = str(posedir / f"{tgt}__{lid}.{ext}")
        old_row = prev.get((tgt, lid), {})
        for f in funcs:
            cached = as_float(old_row.get(f"score_{f}"))
            if cached is not None:
                row[f"score_{f}"] = cached
            else:
                row[f"score_{f}"] = rescore(args, site_by[tgt], lig,
                                            Path(row["pose_file"]), f)
                n_rescored += 1
        best_rows.append(row)
    write_csv(best_rows, out / "docking_best.csv")
    if funcs:
        log(f"rescored {n_rescored} pose-function pair(s); the rest were reused")

    log(f"\n{len(raw)} poses from {len(by_pair)} pair(s) over "
        f"{len({k[0] for k in by_pair})} target(s) -> {out/'docking_raw.csv'}")
    log(f"best pose per pair -> {out/'docking_best.csv'}")
    if failed:
        log(f"[warn] {len(failed)} pair(s) produced no pose; see {logdir}")


if __name__ == "__main__":
    main()
