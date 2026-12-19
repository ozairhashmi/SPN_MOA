#!/usr/bin/env python3
"""
01_prepare_receptors.py -- build docking-ready receptors and define search boxes.

The receptor set is given entirely on the command line, so the same script
serves any target panel.

  # three PDB entries, site taken from whatever is co-crystallised
  python 01_prepare_receptors.py --receptors 8XF8 1T2W 4M5T --outdir work

  # a folder of local structures, site from fpocket, 26 A box
  python 01_prepare_receptors.py --receptors ./my_pdbs --site fpocket \
      --box-size 26 --outdir work

  # one target, site pinned to named residues
  python 01_prepare_receptors.py --receptors 8XF8 \
      --site residues:A:63,A:137,A:204 --outdir work

Outputs, under <outdir>:
  receptors/<name>.pdb     cleaned, protonated receptor (for PLIP / viewing)
  receptors/<name>.pdbqt   rigid receptor for AutoDock Vina
  sites.csv                one row per receptor: box centre, size, provenance
  receptor_hetatms.csv     every HETATM kept or dropped, and why
"""
from __future__ import annotations

import argparse
import os
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (Atom, classify_het, read_pdb_atoms, write_pdb, centroid,
                    extent, need, run, resolve_receptor_inputs, cif_to_pdb,
                    write_csv, log)

AA3 = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU",
    "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL", "SEC", "PYL",
    "MSE", "HYP", "CSO", "SEP", "TPO", "PTR", "KCX", "LLP", "MLY", "CME", "CSD",
}


def parse_args():
    p = argparse.ArgumentParser(
        description="Prepare receptors and search boxes for reverse docking.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("--receptors", nargs="+", required=True,
                   help="PDB IDs, .pdb/.cif files, directories, or list files (any mix)")
    p.add_argument("--outdir", default="work", help="output root")
    p.add_argument("--site", default="auto",
                   help="auto | ligand:<RESNAME> | fpocket | center:x,y,z | "
                        "residues:<CHAIN>:<RESSEQ>[,<CHAIN>:<RESSEQ>...]")
    p.add_argument("--chains", default=None,
                   help="comma-separated chain IDs to keep (default: the first "
                        "protein chain, or all with --chain-mode all)")
    p.add_argument("--chain-mode", choices=["first", "all"], default="first",
                   help="which protein chains to keep when --chains is not given")
    p.add_argument("--box-size", type=float, default=None,
                   help="cubic box edge in A; default is ligand extent + 2*--box-pad, "
                        "or 24 A when the site has no reference ligand")
    p.add_argument("--box-pad", type=float, default=5.0,
                   help="padding added to the reference-ligand extent")
    p.add_argument("--box-min", type=float, default=18.0, help="smallest auto box edge")
    p.add_argument("--box-max", type=float, default=30.0, help="largest auto box edge")
    p.add_argument("--keep-metals", dest="keep_metals", action="store_true", default=True)
    p.add_argument("--no-keep-metals", dest="keep_metals", action="store_false")
    p.add_argument("--keep-cofactors", dest="keep_cof", action="store_true", default=True)
    p.add_argument("--no-keep-cofactors", dest="keep_cof", action="store_false")
    p.add_argument("--keep-ligand", action="store_true",
                   help="keep the co-crystallised ligand in the receptor "
                        "(off by default: it would block the site)")
    p.add_argument("--keep-het", default="",
                   help="comma-separated extra HETATM residue names to keep")
    p.add_argument("--drop-het", default="",
                   help="comma-separated HETATM residue names to drop regardless")
    p.add_argument("--ph", type=float, default=7.4, help="protonation pH for Open Babel")
    p.add_argument("--min-ligand-atoms", type=int, default=6,
                   help="smallest HETATM group treated as a real ligand for 'auto'")
    p.add_argument("--fpocket-rank", type=int, default=1,
                   help="which fpocket pocket to use, ranked by druggability score")
    p.add_argument("--overwrite", action="store_true")
    return p.parse_args()


# --------------------------------------------------------------------------- #

def group_het(atoms):
    """HETATM atoms grouped by residue, excluding modified amino acids."""
    groups = {}
    for a in atoms:
        if a.record != "HETATM" or a.resname in AA3:
            continue
        groups.setdefault(a.res_key, []).append(a)
    return groups


def pick_chains(atoms, args):
    prot_chains = []
    for a in atoms:
        if a.resname in AA3 and a.chain not in prot_chains:
            prot_chains.append(a.chain)
    if args.chains:
        want = [c.strip() for c in args.chains.split(",") if c.strip()]
        missing = [c for c in want if c not in prot_chains]
        if missing:
            log(f"    [warn] chains not found as protein: {missing}")
        return want
    if args.chain_mode == "all" or not prot_chains:
        return prot_chains
    return prot_chains[:1]


def fpocket_site(rec_pdb: Path, rank: int):
    """Return (centre, pocket_atom_xyzs, info) for the rank-th most druggable pocket."""
    need("fpocket", "Install fpocket: conda install -c conda-forge fpocket")
    work = rec_pdb.parent / f"_fpocket_{rec_pdb.stem}"
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)
    tmp = work / rec_pdb.name
    shutil.copy(rec_pdb, tmp)
    r = run(["fpocket", "-f", str(tmp)])
    out = work / f"{tmp.stem}_out"
    info = out / f"{tmp.stem}_info.txt"
    if not info.exists():
        raise RuntimeError(f"fpocket produced no info file: {r.stderr[:300]}")

    pockets, cur = [], None
    for line in info.read_text().splitlines():
        line = line.strip()
        if line.lower().startswith("pocket"):
            cur = {"id": int(line.split()[1])}
            pockets.append(cur)
        elif cur is not None and ":" in line:
            k, v = [t.strip() for t in line.split(":", 1)]
            try:
                cur[k] = float(v)
            except ValueError:
                cur[k] = v
    key = "Druggability Score"
    pockets = [p for p in pockets if (out / "pockets" / f"pocket{p['id']}_atm.pdb").exists()]
    if not pockets:
        raise RuntimeError("fpocket found no pockets")
    pockets.sort(key=lambda p: (-p.get(key, -1), -p.get("Score", -1)))
    chosen = pockets[min(rank, len(pockets)) - 1]
    patoms = read_pdb_atoms(out / "pockets" / f"pocket{chosen['id']}_atm.pdb")
    xyzs = [a.xyz for a in patoms]
    note = (f"fpocket pocket {chosen['id']} rank {rank} "
            f"drugscore={chosen.get(key, float('nan')):.3f} "
            f"score={chosen.get('Score', float('nan')):.3f}")
    return centroid(xyzs), xyzs, note


def resolve_site(args, all_atoms, kept_atoms, het_groups, rec_pdb: Path):
    """Return (centre, ref_xyzs_or_None, provenance_string)."""
    spec = args.site.strip()

    if spec.startswith("center:"):
        c = [float(v) for v in spec.split(":", 1)[1].split(",")]
        if len(c) != 3:
            sys.exit("[fatal] --site center: needs x,y,z")
        return tuple(c), None, "user-supplied centre"

    if spec.startswith("residues:"):
        want = set()
        for tok in spec.split(":", 1)[1].split(","):
            tok = tok.strip()
            if not tok:
                continue
            parts = tok.split(":")
            want.add((parts[0], parts[1]) if len(parts) == 2 else (None, parts[0]))
        xyzs = [a.xyz for a in kept_atoms
                if (a.chain, a.resseq) in want or (None, a.resseq) in want]
        if not xyzs:
            sys.exit(f"[fatal] no atoms matched --site {spec}")
        return centroid(xyzs), xyzs, f"centroid of residues {sorted(want)}"

    if spec == "fpocket":
        c, xyzs, note = fpocket_site(rec_pdb, args.fpocket_rank)
        return c, xyzs, note

    if spec.startswith("ligand:"):
        want = spec.split(":", 1)[1].strip().upper()
        cands = [(k, v) for k, v in het_groups.items() if k[3].upper() == want]
        if not cands:
            sys.exit(f"[fatal] ligand {want} not present")
        key, atoms = max(cands, key=lambda kv: len(kv[1]))
        xyzs = [a.xyz for a in atoms]
        return centroid(xyzs), xyzs, f"co-crystal ligand {key[3]} {key[0]}{key[1]}"

    if spec == "auto":
        cands = [(k, v) for k, v in het_groups.items()
                 if classify_het(k[3]) in ("ligand", "cofactor")
                 and len(v) >= args.min_ligand_atoms]
        if cands:
            key, atoms = max(cands, key=lambda kv: len(kv[1]))
            xyzs = [a.xyz for a in atoms]
            return (centroid(xyzs), xyzs,
                    f"co-crystal ligand {key[3]} {key[0]}{key[1]} ({len(atoms)} atoms)")
        log("    no co-crystal ligand: falling back to fpocket")
        c, xyzs, note = fpocket_site(rec_pdb, args.fpocket_rank)
        return c, xyzs, note + " (apo fallback)"

    sys.exit(f"[fatal] unrecognised --site {spec!r}")


def box_edges(args, ref_xyzs):
    if args.box_size:
        return [args.box_size] * 3
    if not ref_xyzs:
        return [24.0, 24.0, 24.0]
    e = extent(ref_xyzs)
    return [min(args.box_max, max(args.box_min, v + 2 * args.box_pad)) for v in e]


# --------------------------------------------------------------------------- #

def main():
    args = parse_args()
    out = Path(args.outdir)
    recdir = out / "receptors"
    recdir.mkdir(parents=True, exist_ok=True)
    need("obabel", "Install Open Babel: conda install -c conda-forge openbabel")

    files = resolve_receptor_inputs(args.receptors, out)
    keep_extra = {h.strip().upper() for h in args.keep_het.split(",") if h.strip()}
    drop_extra = {h.strip().upper() for h in args.drop_het.split(",") if h.strip()}

    sites, het_log = [], []
    for src in files:
        name = src.stem.upper()
        log(f"[{name}] {src}")

        if src.suffix.lower() == ".cif":
            conv = out / "downloads" / f"{name}_fromcif.pdb"
            conv.parent.mkdir(parents=True, exist_ok=True)
            src = cif_to_pdb(src, conv)

        atoms = read_pdb_atoms(src)
        if not atoms:
            log("    [skip] no ATOM/HETATM records"); continue

        # highest-occupancy altloc only
        best = {}
        for a in atoms:
            k = (a.chain, a.resseq, a.icode, a.name)
            if a.altloc in ("", "A") or k not in best or a.occ > best[k].occ:
                best[k] = a
        atoms = [a for a in atoms if best.get((a.chain, a.resseq, a.icode, a.name)) is a]

        chains = pick_chains(atoms, args)
        log(f"    chains kept: {chains or '(none)'}")
        het_groups = group_het([a for a in atoms if not chains or a.chain in chains])

        prot = [a for a in atoms
                if a.resname in AA3 and (not chains or a.chain in chains)]
        if not prot:
            log("    [skip] no protein atoms after chain selection"); continue

        kept_het = []
        for key, grp in sorted(het_groups.items()):
            cls = classify_het(key[3])
            rn = key[3].upper()
            if rn in drop_extra:
                decision, why = False, "dropped by --drop-het"
            elif rn in keep_extra:
                decision, why = True, "kept by --keep-het"
            elif cls == "additive":
                decision, why = False, "solvent/additive"
            elif cls == "metal":
                decision, why = args.keep_metals, "metal"
            elif cls == "cofactor":
                decision, why = args.keep_cof, "cofactor"
            else:
                decision, why = args.keep_ligand, "co-crystal ligand"
            if decision:
                kept_het.extend(grp)
            het_log.append(dict(receptor=name, resname=key[3], chain=key[0],
                                resseq=key[1], n_atoms=len(grp), klass=cls,
                                kept=int(bool(decision)), reason=why))

        kept = prot + kept_het
        # Normalise the record name: amino acids (modified ones such as MSE, SEP
        # and TPO included) must be ATOM, or downstream tools -- PLIP above all --
        # treat each of them as a separate bound ligand and report interactions
        # from all over the protein. Everything else stays HETATM.
        for a in kept:
            want = "ATOM  " if a.resname in AA3 else "HETATM"
            if a.line[:6] != want:
                a.line = want + a.line[6:]
        raw_pdb = recdir / f"{name}_raw.pdb"
        write_pdb(kept, raw_pdb)

        centre, ref_xyzs, prov = resolve_site(args, atoms, kept, het_groups, raw_pdb)
        sx, sy, sz = box_edges(args, ref_xyzs)

        rec_pdb = recdir / f"{name}.pdb"
        rec_qt = recdir / f"{name}.pdbqt"
        if args.overwrite or not rec_pdb.exists():
            r = run(["obabel", str(raw_pdb), "-O", str(rec_pdb), "-h", "-p", str(args.ph)])
            if not rec_pdb.exists():
                log(f"    [warn] protonation failed, using raw: {r.stderr[:200]}")
                shutil.copy(raw_pdb, rec_pdb)
        if args.overwrite or not rec_qt.exists():
            r = run(["obabel", str(rec_pdb), "-O", str(rec_qt), "-xr", "-p", str(args.ph)])
            if not rec_qt.exists() or rec_qt.stat().st_size < 200:
                log(f"    [error] PDBQT conversion failed: {r.stderr[:300]}"); continue
        raw_pdb.unlink(missing_ok=True)

        log(f"    site: {prov}")
        log(f"    centre ({centre[0]:.2f}, {centre[1]:.2f}, {centre[2]:.2f})  "
            f"box {sx:.1f} x {sy:.1f} x {sz:.1f}")
        sites.append(dict(
            target=name, source=str(src), receptor_pdb=str(rec_pdb),
            receptor_pdbqt=str(rec_qt), chains=";".join(chains),
            n_protein_atoms=len(prot), n_het_atoms_kept=len(kept_het),
            center_x=round(centre[0], 3), center_y=round(centre[1], 3),
            center_z=round(centre[2], 3),
            size_x=round(sx, 1), size_y=round(sy, 1), size_z=round(sz, 1),
            site_provenance=prov))

    if not sites:
        sys.exit("[fatal] no receptor was prepared")
    write_csv(sites, out / "sites.csv")
    write_csv(het_log, out / "receptor_hetatms.csv")
    log(f"\nprepared {len(sites)} receptor(s) -> {out/'sites.csv'}")


if __name__ == "__main__":
    main()
