#!/usr/bin/env python3
"""
03_make_configs.py -- write one AutoDock Vina config file per receptor.

Reads sites.csv from 01 and emits configs/<TARGET>.txt holding the receptor and
the search box. The ligand and output file stay on the command line, so one
config serves every ligand:

    vina --config configs/8XF8.txt --ligand work/ligands/FAS.pdbqt \
         --out poses/8XF8__FAS.pdbqt

  python 03_make_configs.py --sites work/sites.csv --outdir work \
      --exhaustiveness 16 --num-modes 9 --seed 42
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import read_csv, as_float, log


def parse_args():
    p = argparse.ArgumentParser(
        description="Emit Vina config files from sites.csv.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("--sites", default="work/sites.csv", help="sites.csv written by 01")
    p.add_argument("--outdir", default="work")
    p.add_argument("--exhaustiveness", type=int, default=16)
    p.add_argument("--num-modes", type=int, default=9)
    p.add_argument("--energy-range", type=float, default=4.0)
    p.add_argument("--seed", type=int, default=42,
                   help="fixed seed so a run can be reproduced")
    p.add_argument("--cpu", type=int, default=1,
                   help="threads per docking job; keep at 1 and parallelise in 04")
    p.add_argument("--scoring", default=None,
                   help="scoring function name, for engines that take one "
                        "(e.g. vinardo with smina or vina 1.2)")
    p.add_argument("--box-size", type=float, default=None,
                   help="override every box edge from sites.csv")
    p.add_argument("--relative-to", default=None,
                   help="write receptor paths relative to this directory")
    return p.parse_args()


def main():
    args = parse_args()
    sites = read_csv(args.sites)
    if not sites:
        sys.exit(f"[fatal] no rows in {args.sites}")
    cfgdir = Path(args.outdir) / "configs"
    cfgdir.mkdir(parents=True, exist_ok=True)
    base = Path(args.relative_to).resolve() if args.relative_to else None

    for s in sites:
        rec = Path(s["receptor_pdbqt"]).resolve()
        if base:
            try:
                rec = Path(rec).relative_to(base)
            except ValueError:
                pass
        sx, sy, sz = (args.box_size or as_float(s["size_x"]),
                      args.box_size or as_float(s["size_y"]),
                      args.box_size or as_float(s["size_z"]))
        lines = [
            f"# AutoDock Vina config for {s['target']}",
            f"# site: {s.get('site_provenance','')}",
            f"receptor = {rec}",
            "",
            f"center_x = {as_float(s['center_x']):.3f}",
            f"center_y = {as_float(s['center_y']):.3f}",
            f"center_z = {as_float(s['center_z']):.3f}",
            "",
            f"size_x = {sx:.1f}",
            f"size_y = {sy:.1f}",
            f"size_z = {sz:.1f}",
            "",
            f"exhaustiveness = {args.exhaustiveness}",
            f"num_modes = {args.num_modes}",
            f"energy_range = {args.energy_range}",
            f"seed = {args.seed}",
            f"cpu = {args.cpu}",
        ]
        if args.scoring:
            lines.append(f"scoring = {args.scoring}")
        (cfgdir / f"{s['target']}.txt").write_text("\n".join(lines) + "\n")
        log(f"  configs/{s['target']}.txt")
    log(f"\nwrote {len(sites)} config(s) -> {cfgdir}")


if __name__ == "__main__":
    main()
