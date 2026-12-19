#!/usr/bin/env python3
"""
Evidence line 2, step A - build the S. pneumoniae reverse-docking target panel.

Gene symbols are resolved against UniProt at run time rather than hard-coded as
accessions, so every identifier in the panel comes from the database and is
dated by the run. For each gene the script records the reviewed UniProt entry
for the chosen strain, any experimental PDB structures, and otherwise downloads
the AlphaFold model.

Outputs, all written to --outdir:
  spn_panel.csv              one row per resolved target, with provenance
  spn_panel_unresolved.csv   genes with no reviewed entry, for manual follow-up
  target_annotations.csv     the annotation table 05_analyze_moa.py needs
  receptors.txt              the receptor list for 01_prepare_receptors.py
  models/AF-<acc>-F1.pdb     AlphaFold models for targets with no PDB entry

Usage
-----
python 20_build_spn_panel.py --genes ../config/spn_target_genes.csv \
    --taxon 171101 --outdir ../work/panel
    # 171101 = S. pneumoniae R6, 170187 = TIGR4, 488221 = ATCC 700669
"""
import argparse
import csv
import json
import os
import sys
import time
import urllib.parse
import urllib.request

UNIPROT = "https://rest.uniprot.org/uniprotkb/search"
AFDB_API = "https://alphafold.ebi.ac.uk/api/prediction/{acc}"
UA = {"User-Agent": "spn-moa-panel/1.0 (academic use)"}


def get(url, tries=4, pause=1.0):
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=60) as fh:
                return fh.read()
        except Exception as exc:                      # noqa: BLE001
            if k == tries - 1:
                print(f"  ! {url}\n    {exc}", file=sys.stderr)
                return None
            time.sleep(pause * (2 ** k))
    return None


def alphafold_url(acc):
    """AlphaFold DB bumps its model version (v4 -> v6 ...), so the filename is
    read from the API rather than assumed. Returns a URL or None."""
    raw = get(AFDB_API.format(acc=acc))
    if raw is None:
        return None
    try:
        entries = json.loads(raw)
    except json.JSONDecodeError:
        return None
    if not entries:
        return None
    e = entries[0]
    return e.get("pdbUrl") or e.get("cifUrl")


FIELDS = ("accession,id,protein_name,gene_names,organism_name,length,"
          "xref_pdb,cc_function,ec,reviewed")


def uniprot_search(query, size=10):
    """organism_id matches one taxon node exactly; taxonomy_id matches the node
    and every strain under it. Pneumococcal entries sit on strain nodes, so the
    species query has to be taxonomy_id or it returns almost nothing."""
    url = (UNIPROT + "?query=" + urllib.parse.quote(query) +
           f"&fields={FIELDS}&format=json&size={size}")
    raw = get(url)
    if raw is None:
        return []
    try:
        return json.loads(raw).get("results", [])
    except json.JSONDecodeError:
        return []


def entry_score(e, strain_taxon):
    """Rank candidates: reviewed first, then the chosen strain, then a solved
    structure, then length. Guards against picking a fragment or a
    resistance-variant entry over the canonical protein."""
    s = 0.0
    if str(e.get("entryType", "")).startswith("UniProtKB reviewed"):
        s += 100
    if str(e.get("organism", {}).get("taxonId", "")) == str(strain_taxon):
        s += 40
    desc = json.dumps(e.get("proteinDescription", {}))[:600]
    if "Fragment" in desc:
        s -= 60
    if any(x.get("database") == "PDB" for x in e.get("uniProtKBCrossReferences", [])):
        s += 25
    s += min(e.get("sequence", {}).get("length", 0), 1200) / 200.0
    return s


def resolve_gene(gene, synonyms, protein_name, strain_taxon, species_taxon):
    """Try the strain, then the species lineage, then each synonym, then the
    protein name. Returns (entry, route) so the panel records how it was found."""
    ladder = [
        (f"gene:{gene} AND taxonomy_id:{strain_taxon}", f"gene in taxon {strain_taxon}"),
        (f"gene:{gene} AND taxonomy_id:{species_taxon} AND reviewed:true",
         "gene in species, reviewed"),
        (f"gene:{gene} AND taxonomy_id:{species_taxon}", "gene in species"),
    ]
    for syn in synonyms:
        ladder.append((f"gene:{syn} AND taxonomy_id:{species_taxon}", f"synonym {syn}"))
    if protein_name:
        ladder.append((f'protein_name:"{protein_name}" AND taxonomy_id:{species_taxon}',
                       "protein name"))
    for query, route in ladder:
        hits = uniprot_search(query)
        time.sleep(0.2)
        if hits:
            return max(hits, key=lambda e: entry_score(e, strain_taxon)), route
    return None, "unresolved"


def pdb_ids(entry):
    out = []
    for xref in entry.get("uniProtKBCrossReferences", []):
        if xref.get("database") == "PDB":
            out.append(xref["id"])
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genes", required=True)
    ap.add_argument("--taxon", default="171101",
                    help="preferred strain taxon (default 171101, R6; 170187 = TIGR4; "
                         "561276 = ATCC 700669). Entries from this strain are preferred, "
                         "but the search falls back to the species, so a poorly annotated "
                         "strain no longer costs you the target")
    ap.add_argument("--outdir", default="work/panel")
    ap.add_argument("--fallback-species-taxon", default="1313",
                    help="species taxon searched when the strain has no entry "
                         "(1313 = S. pneumoniae; searched with taxonomy_id, so every "
                         "strain below it is included)")
    ap.add_argument("--max-pdb", type=int, default=2,
                    help="experimental structures kept per gene")
    ap.add_argument("--no-alphafold", action="store_true")
    ap.add_argument("--pause", type=float, default=0.34, help="seconds between requests")
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    models_dir = os.path.join(args.outdir, "models")
    os.makedirs(models_dir, exist_ok=True)

    with open(args.genes) as fh:
        genes = list(csv.DictReader(fh))
    print(f"{len(genes)} genes requested; resolving against UniProt taxon {args.taxon}")

    rows, unresolved = [], []
    for i, g in enumerate(genes, 1):
        sym = g["gene"].strip()
        syns = [x.strip() for x in (g.get("synonyms") or "").split(";") if x.strip()]
        pname = (g.get("protein_name") or "").strip()
        e, route = resolve_gene(sym, syns, pname, args.taxon, args.fallback_species_taxon)
        used_taxon = str(e.get("organism", {}).get("taxonId", "")) if e else ""
        time.sleep(args.pause)

        if e is None:
            unresolved.append({**g, "reason": "no UniProt entry by gene, synonym or protein name"})
            print(f"[{i:>3}/{len(genes)}] {sym:<8} - not found")
            continue
        acc = e["primaryAccession"]
        name = (e.get("proteinDescription", {}).get("recommendedName", {})
                 .get("fullName", {}).get("value", ""))
        pdbs = pdb_ids(e)[: args.max_pdb]

        receptors = list(pdbs)
        af_path = ""
        if not pdbs and not args.no_alphafold:
            url = alphafold_url(acc)
            time.sleep(args.pause)
            if url:
                raw = get(url)
                if raw:
                    ext = ".cif" if url.endswith(".cif") else ".pdb"
                    af_path = os.path.join(models_dir, f"AF-{acc}-F1{ext}")
                    with open(af_path, "wb") as fh:
                        fh.write(raw)
                    receptors.append(af_path)
                time.sleep(args.pause)

        rows.append({
            "gene": sym,
            "uniprot": acc,
            "entry_name": e.get("uniProtkbId", ""),
            "protein_name": name,
            "organism": e.get("organism", {}).get("scientificName", ""),
            "taxon_used": used_taxon,
            "resolution_route": route,
            "length": e.get("sequence", {}).get("length", ""),
            "pdb_ids": ";".join(pdbs),
            "alphafold_model": af_path,
            "structure_source": "PDB" if pdbs else ("AlphaFold" if af_path else "none"),
            "receptors": ";".join(receptors),
            "pathway": g.get("pathway", ""),
            "moa_class": g.get("moa_class", ""),
            "essential_literature": g.get("essential_literature", ""),
            "rationale": g.get("rationale", ""),
        })
        print(f"[{i:>3}/{len(genes)}] {sym:<8} {acc:<10} "
              f"{'PDB:' + ','.join(pdbs) if pdbs else ('AlphaFold' if af_path else 'NO STRUCTURE')}"
              f"   [{route}]")

    def write(path, data, fields):
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fields)
            w.writeheader()
            w.writerows(data)

    if rows:
        write(os.path.join(args.outdir, "spn_panel.csv"), rows, list(rows[0].keys()))
    if unresolved:
        write(os.path.join(args.outdir, "spn_panel_unresolved.csv"),
              unresolved, list(unresolved[0].keys()))

    # annotation table for 05_analyze_moa.py: target id must match the receptor name
    ann = []
    for r in rows:
        for rec in r["receptors"].split(";"):
            if not rec:
                continue
            tid = os.path.splitext(os.path.basename(rec))[0]
            ann.append({
                "target": tid,
                "uniprot": r["uniprot"],
                "gene": r["gene"],
                "description": r["protein_name"],
                "known_target": f"{r['protein_name']}, {r['gene']}",
                "pathway": r["pathway"],
                "moa_class": r["moa_class"],
                "essential_literature": r["essential_literature"],
            })
    if ann:
        write(os.path.join(args.outdir, "target_annotations.csv"), ann, list(ann[0].keys()))
        with open(os.path.join(args.outdir, "receptors.txt"), "w") as fh:
            for r in rows:
                for rec in r["receptors"].split(";"):
                    if rec:
                        fh.write(rec + "\n")

    n_pdb = sum(1 for r in rows if r["structure_source"] == "PDB")
    n_af = sum(1 for r in rows if r["structure_source"] == "AlphaFold")
    n_none = sum(1 for r in rows if r["structure_source"] == "none")
    print(f"\nresolved {len(rows)} of {len(genes)} genes: "
          f"{n_pdb} with PDB structures, {n_af} AlphaFold models, {n_none} with neither")
    print(f"unresolved: {len(unresolved)} (see spn_panel_unresolved.csv)")
    print(f"\npanel written to {args.outdir}")
    print("AlphaFold models are apo: prepare them with --site fpocket, not --site auto.")


if __name__ == "__main__":
    main()
