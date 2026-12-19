#!/usr/bin/env python3
"""
06_profile_interactions.py -- per-residue interaction profile of the docked poses.

Builds a receptor+pose complex for each pair you ask for and runs PLIP over it,
giving the hydrogen bonds, hydrophobic contacts, pi-stacking, pi-cation, salt
bridges, halogen bonds, water bridges and metal coordination that a figure or a
Results paragraph needs.

  # the top 5 targets from 05, all actives
  python 06_profile_interactions.py --outdir work --top-targets 5 --roles active

  # named pairs only
  python 06_profile_interactions.py --outdir work \
      --targets 8XF8 --ligands FAS-I-53a BA-II-19

  # also leave a PyMOL session per complex
  python 06_profile_interactions.py --outdir work --top-targets 3 --pymol

Outputs, under <outdir>:
  complexes/<TARGET>__<LIGAND>.pdb   receptor + best pose, PLIP-ready
  interactions.csv                   one row per detected interaction
  interaction_fingerprint.csv        ligand x "RESIDUE|type" occupancy matrix
  interaction_counts.csv             interaction-type tally per pair
"""
from __future__ import annotations

import argparse
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import need, run, read_csv, write_csv, as_float, log, resolve_path

TYPES = ("hydrophobic", "hbond", "waterbridge", "saltbridge",
         "pistacking", "pication", "halogen", "metal")


def parse_args():
    p = argparse.ArgumentParser(
        description="Profile protein-ligand interactions of docked poses with PLIP.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("--outdir", default="work")
    p.add_argument("--scores", default=None, help="default <outdir>/docking_best.csv")
    p.add_argument("--ranking", default=None, help="default <outdir>/target_ranking.csv")
    p.add_argument("--targets", nargs="*", default=None, help="explicit target list")
    p.add_argument("--ligands", nargs="*", default=None, help="explicit ligand list")
    p.add_argument("--top-targets", type=int, default=5,
                   help="use the N best-ranked targets from 05 when --targets is absent")
    p.add_argument("--roles", nargs="*", default=["active"],
                   help="ligand roles to profile (use 'all' for every ligand)")
    p.add_argument("--lig-resname", default="LIG",
                   help="residue name given to the ligand in the complex")
    p.add_argument("--pymol", action="store_true",
                   help="also write a PyMOL session per complex (needs the plip CLI)")
    p.add_argument("--overwrite", action="store_true")
    return p.parse_args()


def pose_to_pdb(pose: Path, out_pdb: Path, resname: str) -> bool:
    """First (best) pose -> PDB HETATM records under a single residue name."""
    need("obabel", "Install Open Babel: conda install -c conda-forge openbabel")
    tmp = out_pdb.with_suffix(".tmp.pdb")
    r = run(["obabel", str(pose), "-O", str(tmp), "-f", "1", "-l", "1", "-h"])
    if not tmp.exists() or tmp.stat().st_size == 0:
        log(f"    [warn] obabel could not read {pose.name}: {r.stderr[:200]}")
        return False
    lines = []
    for line in tmp.read_text(errors="replace").splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            line = "HETATM" + line[6:17] + f"{resname:>3s}" + " Z" + line[21 + 1:]
            lines.append(line)
    tmp.unlink(missing_ok=True)
    if not lines:
        return False
    out_pdb.write_text("\n".join(lines) + "\nEND\n")
    return True


def build_complex(rec_pdb: Path, pose: Path, dest: Path, resname: str) -> bool:
    lig_pdb = dest.with_suffix(".lig.pdb")
    if not pose_to_pdb(pose, lig_pdb, resname):
        return False
    rec_lines = [l for l in rec_pdb.read_text(errors="replace").splitlines()
                 if l.startswith(("ATOM  ", "HETATM"))]
    lig_lines = [l for l in lig_pdb.read_text().splitlines() if l.startswith("HETATM")]
    lig_pdb.unlink(missing_ok=True)
    with open(dest, "w") as out:
        n = 0
        for l in rec_lines:
            n += 1
            out.write(l[:6] + f"{n:5d}" + l[11:] + "\n")
        out.write("TER\n")
        for l in lig_lines:
            n += 1
            out.write(l[:6] + f"{n:5d}" + l[11:] + "\n")
        out.write("TER\nEND\n")
    return True


def plip_interactions(complex_pdb: Path, lig_resname: str = "LIG"):
    """
    -> list of dicts, one per interaction with the docked ligand.

    PLIP builds an interaction site for every HETATM group it takes for a
    ligand, which can include retained cofactors and metals. Only the site
    belonging to the docked pose is profiled; summing all of them would report
    contacts from elsewhere in the protein.
    """
    from plip.structure.preparation import PDBComplex
    mol = PDBComplex()
    mol.load_pdb(str(complex_pdb))
    mol.analyze()
    want = lig_resname.strip().upper()
    sites = {k: v for k, v in mol.interaction_sets.items()
             if k.split(":")[0].strip().upper() == want}
    if not sites:
        raise RuntimeError(
            f"PLIP found no site for ligand {want}; it saw "
            f"{sorted(mol.interaction_sets)[:6]}")
    rows = []
    for key, site in sites.items():
        def res(o):
            return (f"{getattr(o, 'restype', '?')}{getattr(o, 'resnr', '?')}"
                    f"{getattr(o, 'reschain', '')}")
        for i in site.hydrophobic_contacts:
            rows.append(dict(itype="hydrophobic", residue=res(i),
                             distance=round(i.distance, 2), detail=""))
        for i in site.hbonds_pdon + site.hbonds_ldon:
            rows.append(dict(itype="hbond", residue=res(i),
                             distance=round(i.distance_ad, 2),
                             detail=f"angle {i.angle:.0f} deg; "
                                    f"{'protein' if i.protisdon else 'ligand'} donor; "
                                    f"{'sidechain' if i.sidechain else 'backbone'}"))
        for i in site.water_bridges:
            rows.append(dict(itype="waterbridge", residue=res(i),
                             distance=round(i.distance_aw, 2), detail=""))
        for i in site.saltbridge_lneg + site.saltbridge_pneg:
            rows.append(dict(itype="saltbridge", residue=res(i),
                             distance=round(i.distance, 2), detail=""))
        for i in site.pistacking:
            rows.append(dict(itype="pistacking", residue=res(i),
                             distance=round(i.distance, 2),
                             detail=f"{i.type}; offset {i.offset:.2f} A"))
        for i in site.pication_laro + site.pication_paro:
            rows.append(dict(itype="pication", residue=res(i),
                             distance=round(i.distance, 2), detail=""))
        for i in site.halogen_bonds:
            rows.append(dict(itype="halogen", residue=res(i),
                             distance=round(i.distance, 2), detail=""))
        for i in site.metal_complexes:
            rows.append(dict(itype="metal", residue=res(i),
                             distance=round(i.distance, 2),
                             detail=f"{i.metal.type}; {i.geometry}"))
    return rows


def main():
    args = parse_args()
    out = Path(args.outdir)
    best = read_csv(args.scores or out / "docking_best.csv")
    if not best:
        sys.exit("[fatal] no docking_best.csv -- run 04_run_docking.py first")
    sites = {s["target"]: s for s in read_csv(out / "sites.csv")}

    if args.targets:
        tgts = [t.upper() for t in args.targets]
    else:
        rank_file = Path(args.ranking or out / "target_ranking.csv")
        if rank_file.exists():
            tgts = [r["target"] for r in read_csv(rank_file)][:args.top_targets]
        else:
            seen, tgts = set(), []
            for r in best:
                if r["target"] not in seen:
                    seen.add(r["target"]); tgts.append(r["target"])
            tgts = tgts[:args.top_targets]
            log("[warn] no target_ranking.csv; using the first targets in score order")
    roles = {r.lower() for r in args.roles}
    pairs = [r for r in best
             if r["target"].upper() in [t.upper() for t in tgts]
             and (args.ligands is None or r["lig_id"] in args.ligands)
             and ("all" in roles or (r.get("role", "").lower() in roles))]
    if not pairs:
        sys.exit("[fatal] no target/ligand pair selected")
    log(f"profiling {len(pairs)} complex(es) over {len(set(p['target'] for p in pairs))} target(s)")

    cdir = out / "complexes"; cdir.mkdir(parents=True, exist_ok=True)
    rows, counts, fp = [], [], defaultdict(dict)
    for p in pairs:
        tag = f"{p['target']}__{p['lig_id']}"
        pose = resolve_path(p.get("pose_file") or "", out, out / "poses", Path.cwd())
        rec = resolve_path(sites.get(p["target"], {}).get("receptor_pdb", ""),
                           out, out / "receptors", Path.cwd())
        if not pose or not rec:
            log(f"  [skip] {tag}: missing pose or receptor"); continue
        cx = cdir / f"{tag}.pdb"
        if args.overwrite or not cx.exists():
            if not build_complex(rec, pose, cx, args.lig_resname):
                log(f"  [skip] {tag}: could not build complex"); continue
        try:
            inter = plip_interactions(cx, args.lig_resname)
        except ImportError:
            sys.exit("[fatal] PLIP is required: pip install plip")
        except Exception as e:
            log(f"  [skip] {tag}: PLIP failed ({type(e).__name__}: {e})"); continue

        tally = {t: 0 for t in TYPES}
        for i in inter:
            tally[i["itype"]] = tally.get(i["itype"], 0) + 1
            rows.append(dict(target=p["target"], lig_id=p["lig_id"],
                             role=p.get("role", ""),
                             affinity_kcal_mol=as_float(p.get("affinity_kcal_mol")),
                             complex_pdb=str(cx), **i))
            fp[(p["target"], p["lig_id"])][f"{i['residue']}|{i['itype']}"] = 1
        counts.append(dict(target=p["target"], lig_id=p["lig_id"],
                           role=p.get("role", ""),
                           affinity_kcal_mol=as_float(p.get("affinity_kcal_mol")),
                           n_total=len(inter), **tally))
        log(f"  {tag}: {len(inter)} interactions "
            f"({', '.join(f'{k} {v}' for k, v in tally.items() if v)})")

        if args.pymol:
            r = run(["plip", "-f", str(cx), "-y", "-o", str(cdir / tag)])
            if r.returncode:
                log(f"    [warn] plip CLI could not write a PyMOL session: "
                    f"{(r.stderr or '')[:160]}")

    if not rows:
        sys.exit("[fatal] no interaction was detected in any complex")
    write_csv(rows, out / "interactions.csv")
    write_csv(counts, out / "interaction_counts.csv")

    keys = sorted({k for v in fp.values() for k in v})
    matrix = []
    for (t, l), v in sorted(fp.items()):
        matrix.append(dict(target=t, lig_id=l, **{k: v.get(k, 0) for k in keys}))
    write_csv(matrix, out / "interaction_fingerprint.csv",
              fields=["target", "lig_id"] + keys)

    log(f"\n{len(rows)} interactions over {len(counts)} complex(es)")
    log(f"-> {out/'interactions.csv'}, {out/'interaction_counts.csv'}, "
        f"{out/'interaction_fingerprint.csv'}")


if __name__ == "__main__":
    main()
