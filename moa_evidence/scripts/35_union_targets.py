#!/usr/bin/env python3
"""
Bridge between evidence lines 2-3 and line 4 - assemble the union of
docking-nominated and similarity-nominated targets for STRING.

Reads the per-ligand docking ranking written by 05_analyze_moa.py and the
orthologue-mapped similarity nominations, keeps the targets that clear the
cut-offs, and writes one identifier list for 40_string_network.py together with
a provenance table recording which line nominated each target and for which
compound.

Usage
-----
python 35_union_targets.py \
    --docking ../work/revdock_spn/per_ligand_ranking.csv \
    --annotations ../work/panel/target_annotations.csv \
    --similarity ../results/line3_similarity/similarity_targets_mapped.csv \
    --outdir ../results/evidence
"""
import argparse
import csv
import os
from collections import defaultdict


def read(path):
    if not path or not os.path.exists(path):
        return []
    with open(path) as fh:
        return list(csv.DictReader(fh))


def num(x, default=None):
    try:
        return float(x)
    except (TypeError, ValueError):
        return default


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--docking", help="per_ligand_ranking.csv from 05_analyze_moa.py")
    ap.add_argument("--annotations", help="target_annotations.csv from 20_build_spn_panel.py")
    ap.add_argument("--similarity", help="similarity_targets_mapped.csv from 31_orthologue_map.py")
    ap.add_argument("--dock-top-n", type=int, default=10)
    ap.add_argument("--dock-max-z", type=float, default=-1.0)
    ap.add_argument("--sim-min-similarity", type=float, default=0.40)
    ap.add_argument("--outdir", default="results/evidence")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    ann = {r["target"]: r for r in read(args.annotations)}
    prov = defaultdict(lambda: {"lines": set(), "compounds": set(),
                                "gene": "", "uniprot": "", "name": ""})

    dock = read(args.docking)
    if dock:
        cols = dock[0].keys()
        lig_col = next((c for c in ("lig_id", "ligand", "ligand_id", "compound", "id") if c in cols), None)
        tgt_col = next((c for c in ("target", "target_id", "receptor") if c in cols), None)
        z_col = next((c for c in ("consensus_z", "zscore", "z") if c in cols), None)
        rk_col = next((c for c in ("rank", "target_rank") if c in cols), None)
        if not (lig_col and tgt_col):
            raise SystemExit(f"could not find ligand/target columns in {args.docking}: {list(cols)}")
        per = defaultdict(list)
        for r in dock:
            per[r[lig_col]].append(r)
        for lig, rows in per.items():
            if rk_col:
                rows.sort(key=lambda r: num(r.get(rk_col), 1e9))
            elif z_col:
                rows.sort(key=lambda r: num(r.get(z_col), 1e9))
            for i, r in enumerate(rows, 1):
                rank = int(num(r.get(rk_col), i) or i)
                z = num(r.get(z_col)) if z_col else None
                if rank > args.dock_top_n:
                    continue
                if z is not None and z > args.dock_max_z:
                    continue
                t = r[tgt_col]
                a = ann.get(t, {})
                e = prov[a.get("gene") or t]
                e["lines"].add("docking")
                e["compounds"].add(lig)
                e["gene"] = a.get("gene", "") or e["gene"]
                e["uniprot"] = a.get("uniprot", "") or e["uniprot"]
                e["name"] = a.get("description", "") or e["name"] or t

    sim = read(args.similarity)
    for r in sim:
        if num(r.get("max_neighbour_similarity"), 0) < args.sim_min_similarity:
            continue
        acc = r.get("orthologue_accession") or ""
        gene = r.get("orthologue_gene") or ""
        key = gene or acc or r.get("target_name", "")
        if not key:
            continue
        e = prov[key]
        e["lines"].add("similarity")
        e["compounds"].add(r.get("compound", ""))
        e["gene"] = gene or e["gene"]
        e["uniprot"] = acc or e["uniprot"]
        e["name"] = e["name"] or r.get("orthologue_protein") or r.get("target_name", "")

    rows = []
    for key, e in sorted(prov.items()):
        rows.append({
            "identifier": e["gene"] or key,
            "uniprot": e["uniprot"],
            "protein_name": e["name"],
            "nominated_by": ";".join(sorted(e["lines"])),
            "n_lines": len(e["lines"]),
            "compounds": ";".join(sorted(c for c in e["compounds"] if c)),
            "n_compounds": len([c for c in e["compounds"] if c]),
        })

    path = os.path.join(args.outdir, "nominated_targets.csv")
    if not rows:
        raise SystemExit("no targets cleared the cut-offs; nothing to send to STRING")
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    both = sum(1 for r in rows if r["n_lines"] > 1)
    print(f"wrote {path}: {len(rows)} targets "
          f"({both} nominated by both docking and similarity)")
    print("feed this to 40_string_network.py --targets", path)


if __name__ == "__main__":
    main()
