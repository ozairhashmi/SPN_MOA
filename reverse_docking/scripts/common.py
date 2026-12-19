"""
Shared helpers for the reverse-docking (target-fishing) pipeline.

Nothing in here is specific to any organism, target or compound: every script
takes its receptors and ligands as command-line arguments.
"""
from __future__ import annotations

import csv
import json
import os
import re
import shutil
import subprocess
import sys
import urllib.request
from pathlib import Path

# --------------------------------------------------------------------------- #
# HETATM triage
# --------------------------------------------------------------------------- #

# Solvent, cryoprotectants, buffers and crystallisation additives. These are
# stripped from a receptor unless the user asks to keep a specific residue.
ADDITIVES = {
    "HOH", "DOD", "EDO", "GOL", "PEG", "PGE", "PG4", "P6G", "1PE", "2PE", "7PE",
    "MPD", "SO4", "PO4", "EPE", "MES", "TRS", "TRIS", "ACT", "ACY", "FMT", "CIT",
    "FLC", "TLA", "MLA", "MLI", "SCN", "AZI", "NO3", "NH4", "DMS", "DMF", "IMD",
    "BME", "MRD", "BU3", "IPA", "ETA", "ACN", "CCN", "URE", "GAI", "TBU", "OXL",
    "SIN", "SRT", "POP", "PPV", "VO4", "WO4", "MOO", "BCT", "CO3", "HCO",
    "CL", "BR", "IOD", "F", "NA", "K", "CS", "RB", "LI", "SR", "BA", "AU", "AG",
    "HG", "PB", "CD", "PT", "IR", "OS", "TA", "W", "XE", "KR", "AR", "NH2",
}

# Catalytic / structural metals worth keeping in a docking receptor.
METALS = {"ZN", "MG", "MN", "FE", "FE2", "FES", "CA", "CU", "CU1", "NI", "CO",
          "MO", "V", "SE", "3CO", "4MO", "6MO"}

# Cofactors that line a binding site and should usually stay.
COFACTORS = {
    "NAD", "NAI", "NAP", "NDP", "NAX", "FAD", "FDA", "FMN", "FMNH", "SAM", "SAH",
    "ATP", "ADP", "AMP", "ANP", "ACP", "AGS", "GTP", "GDP", "GNP", "GSP",
    "HEM", "HEC", "HEB", "SRM", "PLP", "PMP", "TPP", "TDP", "THD", "COA", "ACO",
    "B12", "CBL", "BTN", "MTE", "MGD", "F43", "PQQ", "LLP", "UDP", "UPG", "UD1",
}


def classify_het(resname: str) -> str:
    """additive | metal | cofactor | ligand"""
    r = resname.strip().upper()
    if r in ADDITIVES:
        return "additive"
    if r in METALS:
        return "metal"
    if r in COFACTORS:
        return "cofactor"
    return "ligand"


# --------------------------------------------------------------------------- #
# PDB parsing (plain text: no heavyweight dependency, no silent re-numbering)
# --------------------------------------------------------------------------- #

class Atom:
    __slots__ = ("record", "serial", "name", "altloc", "resname", "chain",
                 "resseq", "icode", "x", "y", "z", "occ", "bfac", "element", "line")

    def __init__(self, line: str):
        self.record = line[0:6].strip()
        self.serial = line[6:11].strip()
        self.name = line[12:16].strip()
        self.altloc = line[16].strip()
        self.resname = line[17:20].strip()
        self.chain = line[21].strip()
        self.resseq = line[22:26].strip()
        self.icode = line[26].strip()
        self.x = float(line[30:38])
        self.y = float(line[38:46])
        self.z = float(line[46:54])
        self.occ = float(line[54:60] or 1.0)
        self.bfac = float(line[60:66] or 0.0)
        self.element = (line[76:78].strip() or self.name[:1]).upper()
        self.line = line.rstrip("\n")

    @property
    def res_key(self):
        return (self.chain, self.resseq, self.icode, self.resname)

    @property
    def xyz(self):
        return (self.x, self.y, self.z)


def read_pdb_atoms(path) -> list[Atom]:
    """ATOM/HETATM records of the first MODEL only."""
    atoms, seen_model = [], False
    with open(path, "r", errors="replace") as fh:
        for line in fh:
            if line.startswith("MODEL"):
                if seen_model:
                    break
                seen_model = True
            elif line.startswith("ENDMDL"):
                break
            elif line.startswith(("ATOM  ", "HETATM")):
                try:
                    atoms.append(Atom(line))
                except (ValueError, IndexError):
                    continue
    return atoms


def write_pdb(atoms, path, renumber=True):
    with open(path, "w") as out:
        n = 0
        last_chain = None
        for a in atoms:
            n += 1
            if last_chain is not None and a.chain != last_chain:
                out.write("TER\n")
            last_chain = a.chain
            serial = f"{n:5d}" if renumber else f"{a.serial:>5s}"
            out.write(a.line[:6] + serial + a.line[11:] + "\n")
        out.write("TER\nEND\n")


def centroid(xyzs):
    n = len(xyzs)
    if n == 0:
        raise ValueError("centroid of an empty atom set")
    return tuple(sum(c[i] for c in xyzs) / n for i in range(3))


def extent(xyzs):
    lo = [min(c[i] for c in xyzs) for i in range(3)]
    hi = [max(c[i] for c in xyzs) for i in range(3)]
    return [hi[i] - lo[i] for i in range(3)]


# --------------------------------------------------------------------------- #
# External tools
# --------------------------------------------------------------------------- #

def need(exe: str, hint: str = "") -> str:
    p = shutil.which(exe)
    if not p:
        sys.exit(f"[fatal] '{exe}' not found on PATH. {hint}")
    return p


def run(cmd, **kw):
    kw.setdefault("capture_output", True)
    kw.setdefault("text", True)
    return subprocess.run([str(c) for c in cmd], **kw)


RCSB_FILE = "https://files.rcsb.org/download/{pid}.pdb"
RCSB_CIF = "https://files.rcsb.org/download/{pid}.cif"


def fetch_pdb(pdb_id: str, dest_dir: Path) -> Path:
    """Download an RCSB entry; prefer .pdb, fall back to .cif."""
    pdb_id = pdb_id.upper()
    dest_dir.mkdir(parents=True, exist_ok=True)
    for tmpl, ext in ((RCSB_FILE, "pdb"), (RCSB_CIF, "cif")):
        dest = dest_dir / f"{pdb_id}.{ext}"
        if dest.exists() and dest.stat().st_size > 0:
            return dest
        try:
            urllib.request.urlretrieve(tmpl.format(pid=pdb_id), dest)
            if dest.stat().st_size > 0:
                return dest
        except Exception:
            if dest.exists():
                dest.unlink()
    raise RuntimeError(f"could not download {pdb_id} from RCSB")


def cif_to_pdb(cif: Path, out: Path) -> Path:
    """Only needed for entries RCSB has no .pdb for."""
    need("obabel", "Install Open Babel: conda install -c conda-forge openbabel")
    r = run(["obabel", str(cif), "-O", str(out)])
    if not out.exists() or out.stat().st_size == 0:
        raise RuntimeError(f"obabel failed to convert {cif.name}: {r.stderr[:300]}")
    return out


PDB_ID_RE = re.compile(r"^[0-9][A-Za-z0-9]{3}$")


def resolve_receptor_inputs(items, workdir: Path) -> list[Path]:
    """
    Turn --receptors arguments into local coordinate files.

    Accepts, in any mix: 4-character PDB IDs, .pdb/.ent/.cif paths,
    directories (scanned for coordinate files), and .txt/.csv list files
    holding one ID or path per line (first column if comma-separated).
    """
    out, queue = [], list(items)
    while queue:
        it = str(queue.pop(0)).strip()
        if not it:
            continue
        p = Path(it)
        if p.is_dir():
            queue.extend(sorted(str(f) for f in p.iterdir()
                                if f.suffix.lower() in (".pdb", ".ent", ".cif")))
        elif p.is_file() and p.suffix.lower() in (".txt", ".csv", ".lst", ".list"):
            for line in p.read_text().splitlines():
                line = line.split("#")[0].strip()
                if line and not line.lower().startswith(("pdb_id", "receptor", "target")):
                    queue.append(line.split(",")[0].strip())
        elif p.is_file():
            out.append(p)
        elif PDB_ID_RE.match(it):
            got = fetch_pdb(it, workdir / "downloads")
            out.append(got)
        else:
            sys.exit(f"[fatal] cannot interpret --receptors entry: {it!r}")
    if not out:
        sys.exit("[fatal] --receptors resolved to nothing")
    return out


# --------------------------------------------------------------------------- #
# CSV helpers
# --------------------------------------------------------------------------- #

def resolve_path(value, *bases):
    """
    Find a file a CSV refers to.

    01 writes paths relative to wherever it ran, so a later script started from
    another directory cannot open them. Try the literal path, then the same path
    under each base, then the bare file name under each base.
    """
    if not value:
        return None
    p = Path(value)
    if p.exists():
        return p
    name = p.name
    for b in bases:
        if not b:
            continue
        b = Path(b)
        for cand in (b / value, b / name, b.parent / value):
            if cand.exists():
                return cand
    return None


def write_csv(rows, path, fields=None):
    rows = list(rows)
    if not rows:
        Path(path).write_text("")
        return
    fields = fields or list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def read_csv(path) -> list[dict]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def as_float(v, default=None):
    try:
        return float(v)
    except (TypeError, ValueError):
        return default


def log(msg):
    print(msg, flush=True)
