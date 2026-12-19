#!/usr/bin/env python3
"""
02_prepare_ligands.py -- build 3D, protonated, Vina-ready ligands.

The ligand set is given entirely on the command line.

  # SMILES straight on the command line
  python 02_prepare_ligands.py --ligands "CCO" "c1ccccc1C(=O)O" --outdir work

  # a CSV with at least id,smiles (role / mic_uM / note are carried through)
  python 02_prepare_ligands.py --ligands compounds.csv --outdir work

  # existing 3D files, or a folder of them
  python 02_prepare_ligands.py --ligands ./sdfs actives.sdf --outdir work

CSV columns that are understood (case-insensitive, any order):
  id | name | lig_id | compound   -> ligand identifier
  smiles | canonical_smiles       -> structure
  role                            -> active | background | control (see 05)
  mic_uM | mic | activity          -> measured potency, carried into the analysis
  known_target                    -> for control compounds, used by 05 to validate
  note

Outputs, under <outdir>:
  ligands/<id>.sdf     3D conformer, MMFF94-minimised
  ligands/<id>.pdbqt   AutoDock Vina input
  ligands.csv          identifiers, roles, descriptors, file paths
"""
from __future__ import annotations

import argparse
import csv
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import need, run, write_csv, read_csv, as_float, log

try:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem, Crippen, Descriptors, rdMolDescriptors
    RDLogger.DisableLog("rdApp.*")
except ImportError:
    sys.exit("[fatal] RDKit is required: conda install -c conda-forge rdkit")

ID_KEYS = ("id", "lig_id", "name", "compound", "compound_code", "code")
SMI_KEYS = ("smiles", "canonical_smiles", "smi", "structure")
MIC_KEYS = ("mic_um", "mic", "activity", "potency_um", "ic50_um")
SAFE = re.compile(r"[^A-Za-z0-9._-]+")


def parse_args():
    p = argparse.ArgumentParser(
        description="Prepare ligands for reverse docking.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("--ligands", nargs="+", required=True,
                   help="SMILES strings, .csv/.smi files, .sdf/.mol/.mol2 files, "
                        "or directories (any mix)")
    p.add_argument("--outdir", default="work")
    p.add_argument("--confs", type=int, default=8,
                   help="conformers embedded per ligand; the lowest-energy one is kept")
    p.add_argument("--seed", type=int, default=42, help="ETKDG random seed")
    p.add_argument("--ph", type=float, default=7.4,
                   help="protonation pH for Open Babel (use --no-protonate to skip)")
    p.add_argument("--no-protonate", action="store_true",
                   help="keep the RDKit protonation state as built")
    p.add_argument("--max-heavy", type=int, default=0,
                   help="skip ligands with more heavy atoms than this (0 = no limit)")
    p.add_argument("--default-role", default="active",
                   help="role for ligands whose input gives none")
    p.add_argument("--overwrite", action="store_true")
    return p.parse_args()


def safe_id(s, used):
    base = SAFE.sub("_", str(s).strip()) or "lig"
    out, n = base, 2
    while out in used:
        out = f"{base}_{n}"; n += 1
    used.add(out)
    return out


def first_key(row, keys):
    low = {k.lower().strip(): v for k, v in row.items() if k}
    for k in keys:
        if k in low and str(low[k]).strip():
            return low[k]
    return None


def collect(items, default_role):
    """-> list of dicts with lig_id / smiles / mol3d / role / mic_uM / known_target."""
    recs, queue, used = [], list(items), set()

    def add_mol(mol, suggested, role=default_role, **extra):
        if mol is None:
            return
        name = mol.GetProp("_Name") if mol.HasProp("_Name") else ""
        lid = safe_id(name or suggested, used)
        recs.append(dict(lig_id=lid, smiles=Chem.MolToSmiles(mol), mol3d=mol,
                         role=role, **extra))

    while queue:
        it = str(queue.pop(0)).strip()
        if not it:
            continue
        p = Path(it)
        if p.is_dir():
            queue.extend(sorted(str(f) for f in p.iterdir() if f.suffix.lower()
                                in (".sdf", ".mol", ".mol2", ".smi", ".csv", ".pdb")))
            continue
        suf = p.suffix.lower() if p.is_file() else ""
        if suf == ".csv":
            for row in read_csv(p):
                smi = first_key(row, SMI_KEYS)
                if not smi:
                    continue
                m = Chem.MolFromSmiles(str(smi).strip())
                if m is None:
                    log(f"    [warn] unparsable SMILES in {p.name}: {smi!r}"); continue
                lid = safe_id(first_key(row, ID_KEYS) or Chem.MolToSmiles(m)[:12], used)
                low = {k.lower().strip(): v for k, v in row.items() if k}
                recs.append(dict(lig_id=lid, smiles=Chem.MolToSmiles(m), mol3d=None,
                                 role=(low.get("role") or default_role).strip().lower(),
                                 mic_uM=as_float(first_key(row, MIC_KEYS)),
                                 known_target=(low.get("known_target") or "").strip(),
                                 note=(low.get("note") or "").strip()))
        elif suf == ".smi":
            for line in p.read_text().splitlines():
                line = line.split("#")[0].strip()
                if not line:
                    continue
                parts = line.split()
                m = Chem.MolFromSmiles(parts[0])
                if m is None:
                    continue
                lid = safe_id(parts[1] if len(parts) > 1 else parts[0][:12], used)
                recs.append(dict(lig_id=lid, smiles=Chem.MolToSmiles(m), mol3d=None,
                                 role=default_role, mic_uM=None, known_target="", note=""))
        elif suf == ".sdf":
            for i, m in enumerate(Chem.SDMolSupplier(str(p), removeHs=False)):
                add_mol(m, f"{p.stem}_{i+1}", mic_uM=None, known_target="", note="")
        elif suf in (".mol", ".mol2", ".pdb"):
            reader = {".mol": Chem.MolFromMolFile, ".mol2": Chem.MolFromMol2File,
                      ".pdb": Chem.MolFromPDBFile}[suf]
            add_mol(reader(str(p), removeHs=False), p.stem,
                    mic_uM=None, known_target="", note="")
        else:
            m = Chem.MolFromSmiles(it)
            if m is None:
                sys.exit(f"[fatal] cannot interpret --ligands entry: {it!r}")
            recs.append(dict(lig_id=safe_id(Chem.MolToSmiles(m)[:16], used),
                             smiles=Chem.MolToSmiles(m), mol3d=None,
                             role=default_role, mic_uM=None, known_target="", note=""))
    return recs


def embed(mol, confs, seed):
    mh = Chem.AddHs(mol)
    ps = AllChem.ETKDGv3()
    ps.randomSeed = seed
    ids = AllChem.EmbedMultipleConfs(mh, numConfs=max(1, confs), params=ps)
    if not ids:
        ps.useRandomCoords = True
        ids = AllChem.EmbedMultipleConfs(mh, numConfs=1, params=ps)
        if not ids:
            return None
    try:
        res = AllChem.MMFFOptimizeMoleculeConfs(mh, maxIters=2000)
        energies = [e for _, e in res]
    except Exception:
        res = AllChem.UFFOptimizeMoleculeConfs(mh, maxIters=2000)
        energies = [e for _, e in res]
    best = min(range(len(energies)), key=lambda i: energies[i])
    keep = Chem.Mol(mh)
    keep.RemoveAllConformers()
    keep.AddConformer(mh.GetConformer(ids[best]), assignId=True)
    return keep


def main():
    args = parse_args()
    out = Path(args.outdir)
    ldir = out / "ligands"
    ldir.mkdir(parents=True, exist_ok=True)
    if not args.no_protonate:
        need("obabel", "Install Open Babel: conda install -c conda-forge openbabel")
    else:
        need("obabel", "Open Babel is still needed for SDF -> PDBQT")

    recs = collect(args.ligands, args.default_role)
    if not recs:
        sys.exit("[fatal] --ligands resolved to nothing")
    log(f"{len(recs)} ligand(s) to prepare")

    rows = []
    for r in recs:
        lid = r["lig_id"]
        sdf = ldir / f"{lid}.sdf"
        qt = ldir / f"{lid}.pdbqt"

        m2d = Chem.MolFromSmiles(r["smiles"])
        if m2d is None:
            log(f"  [skip] {lid}: unparsable"); continue
        heavy = m2d.GetNumHeavyAtoms()
        if args.max_heavy and heavy > args.max_heavy:
            log(f"  [skip] {lid}: {heavy} heavy atoms > --max-heavy"); continue

        if args.overwrite or not qt.exists():
            mol = r["mol3d"]
            if mol is None or mol.GetNumConformers() == 0:
                mol = embed(m2d, args.confs, args.seed)
            if mol is None:
                log(f"  [skip] {lid}: 3D embedding failed"); continue
            mol.SetProp("_Name", lid)
            w = Chem.SDWriter(str(sdf)); w.write(mol); w.close()
            cmd = ["obabel", str(sdf), "-O", str(qt)]
            if not args.no_protonate:
                cmd += ["-p", str(args.ph)]
            res = run(cmd)
            if not qt.exists() or qt.stat().st_size < 150:
                log(f"  [skip] {lid}: PDBQT conversion failed: {res.stderr[:200]}")
                continue

        rows.append(dict(
            lig_id=lid, role=r.get("role") or args.default_role,
            smiles=r["smiles"], mic_uM=r.get("mic_uM"),
            known_target=r.get("known_target", ""), note=r.get("note", ""),
            mw=round(Descriptors.MolWt(m2d), 2),
            clogp=round(Crippen.MolLogP(m2d), 2),
            tpsa=round(rdMolDescriptors.CalcTPSA(m2d), 1),
            hbd=rdMolDescriptors.CalcNumHBD(m2d),
            hba=rdMolDescriptors.CalcNumHBA(m2d),
            rtb=rdMolDescriptors.CalcNumRotatableBonds(m2d),
            heavy_atoms=heavy,
            ligand_sdf=str(sdf), ligand_pdbqt=str(qt)))
        log(f"  {lid:24s} MW {rows[-1]['mw']:7.2f}  clogP {rows[-1]['clogp']:6.2f}  "
            f"heavy {heavy:3d}  role {rows[-1]['role']}")

    if not rows:
        sys.exit("[fatal] no ligand was prepared")
    write_csv(rows, out / "ligands.csv")
    by_role = {}
    for r in rows:
        by_role[r["role"]] = by_role.get(r["role"], 0) + 1
    log(f"\nprepared {len(rows)} ligand(s) {by_role} -> {out/'ligands.csv'}")


if __name__ == "__main__":
    main()
