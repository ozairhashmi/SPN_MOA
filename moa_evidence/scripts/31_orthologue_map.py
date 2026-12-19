#!/usr/bin/env python3
"""
Evidence line 3, step B - map targets nominated in other organisms onto their
S. pneumoniae orthologues.

A similarity neighbour annotated against, say, E. coli DNA gyrase nominates a
pneumococcal target only if the pneumococcus has that protein. This script
resolves each non-pneumococcal nomination by two independent routes and records
which of them succeeded:

  * gene-symbol match against the pneumococcal proteome in UniProt;
  * co-membership of a UniRef50 cluster with a pneumococcal entry, which is a
    sequence-level statement rather than a nomenclature one.

A nomination supported by both routes is the only one described as a confident
orthologue. One supported by the gene symbol alone can be a naming coincidence
between distant families, and is marked accordingly.

Usage
-----
python 31_orthologue_map.py --targets ../results/line3_similarity/similarity_targets.csv \
    --taxon 171101 --outdir ../results/line3_similarity --cache ../cache
"""
import argparse
import csv
import hashlib
import json
import os
import sys
import time
import urllib.parse
import urllib.request

UA = {"User-Agent": "spn-moa-orthologue/1.0 (academic use)"}
UNIPROT = "https://rest.uniprot.org"


class Cache:
    def __init__(self, root):
        self.root = root
        os.makedirs(root, exist_ok=True)

    def get(self, key):
        p = os.path.join(self.root, hashlib.sha256(key.encode()).hexdigest()[:24] + ".cache")
        return open(p, "rb").read() if os.path.exists(p) else None

    def put(self, key, val):
        p = os.path.join(self.root, hashlib.sha256(key.encode()).hexdigest()[:24] + ".cache")
        with open(p, "wb") as fh:
            fh.write(val)


def fetch(url, cache, pause=0.34, tries=3):
    hit = cache.get(url)
    if hit is not None:
        return hit
    for k in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=60) as fh:
                raw = fh.read()
            cache.put(url, raw)
            time.sleep(pause)
            return raw
        except Exception as exc:                        # noqa: BLE001
            if k == tries - 1:
                print(f"    ! {url}: {exc}", file=sys.stderr)
                return None
            time.sleep(pause * (3 ** k))
    return None


def jget(url, cache):
    raw = fetch(url, cache)
    if raw is None:
        return None
    try:
        return json.loads(raw)
    except json.JSONDecodeError:
        return None


def entry_genes(acc, cache):
    d = jget(f"{UNIPROT}/uniprotkb/{acc}.json?fields=gene_names,protein_name,organism_name", cache)
    if not d:
        return [], "", ""
    genes = []
    for g in d.get("genes", []):
        if g.get("geneName", {}).get("value"):
            genes.append(g["geneName"]["value"])
        for syn in g.get("synonyms", []):
            if syn.get("value"):
                genes.append(syn["value"])
    name = (d.get("proteinDescription", {}).get("recommendedName", {})
             .get("fullName", {}).get("value", ""))
    org = d.get("organism", {}).get("scientificName", "")
    return genes, name, org


def spn_by_gene(gene, taxon, cache):
    q = urllib.parse.quote(f"gene:{gene} AND organism_id:{taxon}")
    d = jget(f"{UNIPROT}/uniprotkb/search?query={q}&fields=accession,gene_names,protein_name"
             f"&format=json&size=3", cache)
    if not d or not d.get("results"):
        return None
    r = d["results"][0]
    return {"accession": r["primaryAccession"],
            "protein_name": (r.get("proteinDescription", {}).get("recommendedName", {})
                             .get("fullName", {}).get("value", ""))}


def spn_by_uniref(acc, taxon, cache, identity="0.5"):
    q = urllib.parse.quote(f"uniprot_id:{acc} AND identity:{identity}")
    d = jget(f"{UNIPROT}/uniref/search?query={q}&fields=id,name&format=json&size=1", cache)
    if not d or not d.get("results"):
        return None
    cluster = d["results"][0]["id"]
    full = jget(f"{UNIPROT}/uniref/{cluster}.json", cache)
    if not full:
        return None
    members = full.get("members", []) + ([full["representativeMember"]]
                                         if full.get("representativeMember") else [])
    for m in members:
        tax = str(m.get("organismTaxId", ""))
        org = (m.get("organismName", "") or "")
        if tax == str(taxon) or "streptococcus pneumoniae" in org.lower():
            return {"accession": m.get("accessions", [""])[0] if m.get("accessions")
                    else m.get("memberId", ""),
                    "cluster": cluster, "organism": org}
    return {"accession": "", "cluster": cluster, "organism": ""}


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--targets", required=True)
    ap.add_argument("--taxon", default="171101")
    ap.add_argument("--outdir", default="results/line3_similarity")
    ap.add_argument("--cache", default="cache")
    ap.add_argument("--min-similarity", type=float, default=0.0,
                    help="skip nominations whose best neighbour is below this Tanimoto")
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    cache = Cache(args.cache)

    with open(args.targets) as fh:
        rows = list(csv.DictReader(fh))

    seen, out = {}, []
    for r in rows:
        try:
            if float(r.get("max_neighbour_similarity") or 0) < args.min_similarity:
                continue
        except ValueError:
            pass

        accs = [a for a in (r.get("uniprot_accessions") or "").split(";") if a]
        pneumo = str(r.get("is_pneumococcal", "")).lower() == "true"
        rec = dict(r)

        if pneumo:
            rec.update({"orthologue_accession": accs[0] if accs else "",
                        "orthologue_protein": r.get("target_name", ""),
                        "orthologue_gene": "", "mapping_route": "already pneumococcal",
                        "mapping_confidence": "direct"})
            out.append(rec)
            continue

        key = accs[0] if accs else r.get("target_name", "")
        if key in seen:
            rec.update(seen[key])
            out.append(rec)
            continue

        res = {"orthologue_accession": "", "orthologue_protein": "",
               "orthologue_gene": "", "mapping_route": "unmapped",
               "mapping_confidence": "none"}

        if accs:
            genes, _, _ = entry_genes(accs[0], cache)
            by_gene = None
            for g in genes[:3]:
                by_gene = spn_by_gene(g, args.taxon, cache)
                if by_gene:
                    res["orthologue_gene"] = g
                    break
            by_ref = spn_by_uniref(accs[0], args.taxon, cache)
            has_ref = bool(by_ref and by_ref.get("accession"))

            if by_gene and has_ref:
                res.update({"orthologue_accession": by_gene["accession"],
                            "orthologue_protein": by_gene["protein_name"],
                            "mapping_route": "gene symbol + UniRef50",
                            "mapping_confidence": "confident"})
            elif has_ref:
                res.update({"orthologue_accession": by_ref["accession"],
                            "orthologue_protein": "",
                            "mapping_route": f"UniRef50 ({by_ref.get('cluster','')})",
                            "mapping_confidence": "sequence only"})
            elif by_gene:
                res.update({"orthologue_accession": by_gene["accession"],
                            "orthologue_protein": by_gene["protein_name"],
                            "mapping_route": "gene symbol only",
                            "mapping_confidence": "nomenclature only"})
        seen[key] = res
        rec.update(res)
        out.append(rec)
        print(f"  {r.get('target_name','')[:45]:<45} -> "
              f"{res['orthologue_accession'] or '-':<10} {res['mapping_confidence']}")

    path = os.path.join(args.outdir, "similarity_targets_mapped.csv")
    if out:
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
            w.writeheader()
            w.writerows(out)
        print(f"\nwrote {path} ({len(out)} rows)")
        n = {}
        for r in out:
            n[r["mapping_confidence"]] = n.get(r["mapping_confidence"], 0) + 1
        for k, v in sorted(n.items(), key=lambda kv: -kv[1]):
            print(f"  {k}: {v}")
    else:
        print("no rows to map")


if __name__ == "__main__":
    main()
