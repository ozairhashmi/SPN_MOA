#!/usr/bin/env python3
"""
00_build_target_panel.py -- assemble a reverse-docking target panel.

Two independent modes; use either or both.

  # every experimental structure for an organism, deduplicated to one
  # representative per UniProt protein
  python 00_build_target_panel.py --organism "Streptococcus pyogenes" \
      --max-resolution 2.8 --out panel.csv

  # AlphaFold models for proteins with no experimental structure
  python 00_build_target_panel.py --alphafold P0A0Q2 Q99ZN4 \
      --model-dir models --out af_panel.csv

  # both, merged
  python 00_build_target_panel.py --organism "Streptococcus pyogenes" \
      --alphafold-from missing_targets.txt --model-dir models --out panel.csv

Why AlphaFold matters here. The experimental structure set of a single pathogen
is usually skewed towards whatever was crystallographically convenient --
virulence factors, surface antigens, a few metabolic enzymes -- and often has
none of the classic antibacterial targets (FolA, MurA, GyrB, ParE, FabK, Alr,
the PBPs). A PDB-only panel therefore cannot rank those targets at all, and
control drugs that act on them cannot be recovered, so the panel has no
measurable accuracy. Adding AlphaFold models of the essential proteins closes
that gap; those targets are apo, so give 01 --site fpocket for them.

Outputs
  <out>                a panel CSV: target, uniprot, description, source, path
  <model-dir>/*.pdb    downloaded AlphaFold models (with --alphafold)
  <out>.ids.txt        the bare identifier list, which 01 --receptors reads

Networked: queries RCSB PDB (search + data API) and the AlphaFold DB API.
"""
from __future__ import annotations

import argparse
import json
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import write_csv, log

RCSB_SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
RCSB_ENTRY = "https://data.rcsb.org/rest/v1/core/entry/{pid}"
RCSB_ENTITY = "https://data.rcsb.org/rest/v1/core/polymer_entity/{pid}/{eid}"
AF_API = "https://alphafold.ebi.ac.uk/api/prediction/{acc}"
UA = {"User-Agent": "reverse-docking-pipeline/1.0"}

ENZYME = re.compile(
    r"dehydrogenase|reductase|racemase|aldolase|synthase|synthetase|kinase|transferase|"
    r"ligase|isomerase|hydrolase|peptidase|protease|nuclease|oxidase|phosphatase|"
    r"glycosidase|glucosidase|mannosidase|hyaluronidase|sortase|lyase|epimerase|mutase|"
    r"deaminase|amidase|carboxylase|decarboxylase|topoisomerase|gyrase|polymerase|"
    r"enolase|aminotransferase|dehydratase|esterase|phosphorylase|catalase|cyclase|"
    r"hydroxylase|nucleotidase|pyrophosphatase|diphosphorylase|reductoisomerase", re.I)
NOT_A_TARGET = re.compile(
    r"cas9|csn1|crispr|cas2|superantigen|pyrogenic exotoxin|exotoxin type|"
    r"\bpilin|pilus|t-antigen|m-like protein|immunoglobulin|collagen-like|"
    r"fibronectin binding|adhesin|repressor|ribosomal protein|phage", re.I)


def parse_args():
    p = argparse.ArgumentParser(
        description="Build a reverse-docking target panel from RCSB and AlphaFold.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("--organism", default=None,
                   help='source organism exactly as RCSB spells it, e.g. "Escherichia coli"')
    p.add_argument("--text", default=None, help="RCSB full-text query instead of an organism")
    p.add_argument("--max-resolution", type=float, default=3.0)
    p.add_argument("--method", default="X-RAY DIFFRACTION",
                   help="PDB experimental method, or 'any'")
    p.add_argument("--max-entries", type=int, default=1000)
    p.add_argument("--alphafold", nargs="*", default=None,
                   help="UniProt accessions to fetch AlphaFold models for")
    p.add_argument("--alphafold-from", default=None,
                   help="file with one UniProt accession per line")
    p.add_argument("--model-dir", default="models")
    p.add_argument("--out", default="panel.csv")
    p.add_argument("--keep-all", action="store_true",
                   help="keep every protein, not just the enzyme-like ones")
    p.add_argument("--prefer-holo", dest="prefer_holo", action="store_true", default=True,
                   help="prefer a representative that has a bound ligand")
    p.add_argument("--sleep", type=float, default=0.2, help="pause between requests")
    return p.parse_args()


def get_json(url, payload=None, tries=3):
    for k in range(tries):
        try:
            if payload is None:
                req = urllib.request.Request(url, headers=UA)
            else:
                req = urllib.request.Request(
                    url, data=json.dumps(payload).encode(),
                    headers={**UA, "Content-Type": "application/json"})
            with urllib.request.urlopen(req, timeout=60) as fh:
                return json.loads(fh.read().decode())
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
            if e.code in (429, 500, 502, 503, 504) and k < tries - 1:
                time.sleep(2 ** k); continue
            raise
        except Exception:
            if k < tries - 1:
                time.sleep(2 ** k); continue
            raise
    return None


def rcsb_search(args):
    nodes = []
    if args.organism:
        nodes.append({"type": "terminal", "service": "text", "parameters": {
            "attribute": "rcsb_entity_source_organism.taxonomy_lineage.name",
            "operator": "exact_match", "value": args.organism}})
    if args.text:
        nodes.append({"type": "terminal", "service": "full_text",
                      "parameters": {"value": args.text}})
    if args.method and args.method.lower() != "any":
        nodes.append({"type": "terminal", "service": "text", "parameters": {
            "attribute": "exptl.method", "operator": "exact_match",
            "value": args.method.upper()}})
    if args.max_resolution:
        nodes.append({"type": "terminal", "service": "text", "parameters": {
            "attribute": "rcsb_entry_info.resolution_combined",
            "operator": "less_or_equal", "value": args.max_resolution}})
    if not nodes:
        sys.exit("[fatal] give --organism or --text")
    query = (nodes[0] if len(nodes) == 1
             else {"type": "group", "logical_operator": "and", "nodes": nodes})
    payload = {"query": query, "return_type": "entry",
               "request_options": {"paginate": {"start": 0, "rows": args.max_entries},
                                   "results_verbosity": "compact"}}
    res = get_json(RCSB_SEARCH, payload)
    if not res:
        return []
    ids = res.get("result_set") or []
    ids = [i if isinstance(i, str) else i.get("identifier") for i in ids]
    log(f"RCSB: {res.get('total_count', len(ids))} entries matched, {len(ids)} retrieved")
    return [i for i in ids if i]


def harvest(ids, args):
    rows = []
    for n, pid in enumerate(ids, 1):
        e = get_json(RCSB_ENTRY.format(pid=pid))
        time.sleep(args.sleep)
        if not e:
            continue
        info = e.get("rcsb_entry_info", {})
        res = (info.get("resolution_combined") or [None])[0]
        for eid in (e.get("rcsb_entry_container_identifiers", {})
                     .get("polymer_entity_ids") or []):
            pe = get_json(RCSB_ENTITY.format(pid=pid, eid=eid))
            time.sleep(args.sleep)
            if not pe:
                continue
            ent = pe.get("rcsb_polymer_entity", {})
            poly = pe.get("entity_poly", {})
            if "protein" not in str(poly.get("rcsb_entity_polymer_type", "")).lower():
                continue
            ids_ = pe.get("rcsb_polymer_entity_container_identifiers", {})
            ups = ids_.get("uniprot_ids") or []
            orgs = [s.get("ncbi_scientific_name") or ""
                    for s in (pe.get("rcsb_entity_source_organism") or [])]
            if args.organism and not any(
                    args.organism.lower() in o.lower() for o in orgs):
                continue
            rows.append(dict(
                target=pid, entity_id=eid, uniprot=(ups[0] if ups else ""),
                description=(ent.get("pdbx_description") or "").strip(),
                organism=orgs[0] if orgs else "", resolution_A=res,
                seq_len=poly.get("rcsb_sample_sequence_length"),
                n_nonpolymer=info.get("nonpolymer_entity_count") or 0,
                source="RCSB", path=""))
        if n % 25 == 0:
            log(f"  harvested {n}/{len(ids)} entries")
    return rows


def dedupe(rows, args):
    groups = {}
    for r in rows:
        key = r["uniprot"] or "desc:" + re.sub(r"[^a-z0-9]+", " ",
                                               r["description"].lower()).strip()
        groups.setdefault(key, []).append(r)
    out = []
    for key, grp in groups.items():
        grp.sort(key=lambda r: (-(1 if (args.prefer_holo and r["n_nonpolymer"]) else 0),
                                r["resolution_A"] if r["resolution_A"] else 99))
        best = dict(grp[0])
        best["n_structures_for_protein"] = len(grp)
        best["all_pdb_ids"] = ";".join(sorted({g["target"] for g in grp}))
        d = best["description"]
        best["category"] = ("excluded" if NOT_A_TARGET.search(d)
                            else "enzyme" if ENZYME.search(d) else "other")
        best["include"] = int(args.keep_all or best["category"] == "enzyme")
        out.append(best)
    out.sort(key=lambda r: (-r["include"], r["resolution_A"] or 99))
    return out


def fetch_alphafold(accs, model_dir: Path, sleep):
    model_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    for acc in accs:
        acc = acc.strip().upper()
        if not acc:
            continue
        meta = get_json(AF_API.format(acc=acc))
        time.sleep(sleep)
        if not meta:
            log(f"  [warn] AlphaFold has no model for {acc}")
            continue
        m = meta[0] if isinstance(meta, list) else meta
        url = m.get("pdbUrl") or m.get("cifUrl")
        if not url:
            log(f"  [warn] no coordinate URL for {acc}"); continue
        dest = model_dir / f"AF-{acc}.{'pdb' if url.endswith('.pdb') else 'cif'}"
        if not dest.exists():
            try:
                req = urllib.request.Request(url, headers=UA)
                with urllib.request.urlopen(req, timeout=120) as fh, open(dest, "wb") as o:
                    o.write(fh.read())
            except Exception as e:
                log(f"  [warn] download failed for {acc}: {e}"); continue
        rows.append(dict(
            target=f"AF-{acc}", entity_id="1", uniprot=acc,
            description=(m.get("uniprotDescription") or m.get("gene") or "").strip(),
            organism=m.get("organismScientificName") or "",
            resolution_A=None, seq_len=m.get("uniprotEnd"),
            n_nonpolymer=0, source="AlphaFold DB",
            path=str(dest), plddt_mean=m.get("globalMetricValue"),
            gene=m.get("gene") or "", category="alphafold", include=1,
            n_structures_for_protein=1, all_pdb_ids="")
        )
        log(f"  {acc}: {dest.name} (mean pLDDT {m.get('globalMetricValue')})")
    return rows


def main():
    args = parse_args()
    rows = []
    if args.organism or args.text:
        ids = rcsb_search(args)
        if ids:
            rows += dedupe(harvest(ids, args), args)
            log(f"RCSB panel: {len(rows)} unique protein(s), "
                f"{sum(r['include'] for r in rows)} marked include=1")
    accs = list(args.alphafold or [])
    if args.alphafold_from:
        accs += [l.split("#")[0].strip() for l in
                 Path(args.alphafold_from).read_text().splitlines()]
    accs = [a for a in accs if a]
    if accs:
        log(f"AlphaFold: {len(accs)} accession(s)")
        rows += fetch_alphafold(accs, Path(args.model_dir), args.sleep)
    if not rows:
        sys.exit("[fatal] the panel is empty")

    out = Path(args.out)
    write_csv(rows, out, fields=[
        "target", "uniprot", "gene", "description", "category", "include",
        "organism", "resolution_A", "plddt_mean", "seq_len", "n_nonpolymer",
        "n_structures_for_protein", "all_pdb_ids", "source", "path"])
    ids_file = out.with_suffix(out.suffix + ".ids.txt")
    ids_file.write_text(
        "# feed this straight to 01_prepare_receptors.py --receptors\n"
        + "\n".join(r["path"] or r["target"] for r in rows if r["include"]) + "\n")
    log(f"\npanel -> {out}\nidentifiers -> {ids_file}")
    log("\nNext: experimental holo structures can use --site auto; AlphaFold models "
        "are apo, so prepare those with --site fpocket.")


if __name__ == "__main__":
    main()
