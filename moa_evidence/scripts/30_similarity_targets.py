#!/usr/bin/env python3
"""
Evidence line 3 - chemical-similarity target inference from ChEMBL, PubChem and
BindingDB nearest neighbours.

For each query compound the script retrieves structurally similar molecules from
each source, collects the protein targets those neighbours are annotated against,
and scores every target by how similar and how potent the supporting neighbours
are. Targets annotated in organisms other than S. pneumoniae are kept and marked
for orthologue mapping by 31_orthologue_map.py.

The inference rests on the similarity-property principle applied to targets, so
it is strongest where a query has close annotated neighbours and says nothing at
all where it has none. The nearest-neighbour similarity is reported for every
nomination so that this can be judged rather than assumed.

Every request is cached under --cache, so re-running costs nothing and a failed
source can be retried alone.

Usage
-----
python 30_similarity_targets.py --compounds ../config/compounds_active_spn.csv \
    --outdir ../results/line3_similarity --cache ../cache \
    --sources chembl,pubchem,bindingdb --threshold 70
"""
import argparse
import csv
import hashlib
import io
import json
import os
import sys
import time
import urllib.parse
import urllib.request
from collections import Counter, defaultdict

UA = {"User-Agent": "spn-moa-similarity/1.0 (academic use)"}
CHEMBL = "https://www.ebi.ac.uk/chembl/api/data"
PUBCHEM = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
BINDINGDB = "https://bindingdb.org/axis2/services/BDBService"


class Cache:
    def __init__(self, root):
        self.root = root
        os.makedirs(root, exist_ok=True)

    def path(self, key):
        return os.path.join(self.root, hashlib.sha256(key.encode()).hexdigest()[:24] + ".cache")

    def get(self, key):
        p = self.path(key)
        if os.path.exists(p):
            with open(p, "rb") as fh:
                return fh.read()
        return None

    def put(self, key, value):
        with open(self.path(key), "wb") as fh:
            fh.write(value)


def fetch(url, cache, data=None, pause=0.25, tries=3, label=""):
    key = url + ("|" + data.decode() if data else "")
    hit = cache.get(key)
    if hit is not None:
        return hit
    for k in range(tries):
        try:
            req = urllib.request.Request(url, data=data, headers=UA)
            with urllib.request.urlopen(req, timeout=90) as fh:
                raw = fh.read()
            cache.put(key, raw)
            time.sleep(pause)
            return raw
        except Exception as exc:                       # noqa: BLE001
            if k == tries - 1:
                print(f"    ! {label or url}: {exc}", file=sys.stderr)
                return None
            time.sleep(pause * (3 ** k))
    return None


# --------------------------------------------------------------------------- ChEMBL
def chembl_neighbours(smiles, threshold, cache, limit=100):
    url = (f"{CHEMBL}/similarity/{urllib.parse.quote(smiles, safe='')}/"
           f"{int(threshold)}?format=json&limit={limit}")
    raw = fetch(url, cache, label="chembl similarity")
    if raw is None:
        return []
    try:
        mols = json.loads(raw).get("molecules", [])
    except json.JSONDecodeError:
        return []
    return [(m["molecule_chembl_id"], float(m.get("similarity", 0)) / 100.0) for m in mols]


def chembl_activities(mol_id, cache, limit=1000):
    url = (f"{CHEMBL}/activity?molecule_chembl_id={mol_id}&format=json&limit={limit}"
           "&only=target_chembl_id,pchembl_value,standard_type,assay_type")
    raw = fetch(url, cache, label=f"chembl activities {mol_id}")
    if raw is None:
        return []
    try:
        return json.loads(raw).get("activities", [])
    except json.JSONDecodeError:
        return []


def chembl_target(target_id, cache):
    raw = fetch(f"{CHEMBL}/target/{target_id}?format=json", cache,
                label=f"chembl target {target_id}")
    if raw is None:
        return {}
    try:
        t = json.loads(raw)
    except json.JSONDecodeError:
        return {}
    accs = [c.get("accession", "") for c in t.get("target_components", [])]
    return {"name": t.get("pref_name", ""), "organism": t.get("organism", ""),
            "type": t.get("target_type", ""), "accessions": [a for a in accs if a]}


# --------------------------------------------------------------------------- PubChem
def pubchem_neighbours(smiles, threshold, cache, limit=100):
    url = (f"{PUBCHEM}/compound/fastsimilarity_2d/smiles/cids/JSON"
           f"?Threshold={int(threshold)}&MaxRecords={limit}")
    raw = fetch(url, cache, data=urllib.parse.urlencode({"smiles": smiles}).encode(),
                pause=0.25, label="pubchem similarity")
    if raw is None:
        return []
    try:
        return json.loads(raw).get("IdentifierList", {}).get("CID", [])
    except json.JSONDecodeError:
        return []


def pubchem_targets(cid, cache):
    raw = fetch(f"{PUBCHEM}/compound/cid/{cid}/assaysummary/CSV", cache,
                pause=0.25, label=f"pubchem assays {cid}")
    if raw is None:
        return []
    try:
        rows = list(csv.DictReader(io.StringIO(raw.decode("utf-8", "replace"))))
    except Exception:                                   # noqa: BLE001
        return []
    out = []
    for r in rows:
        if (r.get("Activity Outcome") or "").strip().lower() != "active":
            continue
        name = (r.get("Target Name") or r.get("Target GeneID") or "").strip()
        acc = (r.get("Target Accession") or "").strip()
        if not name and not acc:
            continue
        val, unit = r.get("Activity Value [uM]"), "uM"
        out.append({"name": name, "accession": acc, "value_uM": val, "unit": unit,
                    "aid": r.get("AID", "")})
    return out


# --------------------------------------------------------------------------- BindingDB
def bindingdb_neighbours(smiles, threshold, cache):
    url = (f"{BINDINGDB}/getLigandsByFPS?smiles={urllib.parse.quote(smiles, safe='')}"
           f"&cutoff={threshold / 100.0:.2f}&response=application/json")
    raw = fetch(url, cache, pause=1.0, label="bindingdb similarity")
    if raw is None:
        return []
    text = raw.decode("utf-8", "replace")
    try:
        data = json.loads(text)
    except json.JSONDecodeError:
        return _bindingdb_xml(text)
    hits = data.get("getLigandsByFPSResponse", {}).get("affinities", [])
    if isinstance(hits, dict):
        hits = [hits]
    out = []
    for h in hits:
        out.append({"target": h.get("target", ""), "smiles": h.get("smile", ""),
                    "affinity_type": h.get("affinity_type", ""),
                    "affinity": h.get("affinity", ""),
                    "similarity": float(h.get("query_ligand_tanimoto", 0) or 0)})
    return out


def _bindingdb_xml(text):
    import xml.etree.ElementTree as ET
    try:
        root = ET.fromstring(text)
    except ET.ParseError:
        return []
    out = []
    for node in root.iter():
        tag = node.tag.rsplit("}", 1)[-1]
        if tag != "affinities":
            continue
        rec = {c.tag.rsplit("}", 1)[-1]: (c.text or "") for c in node}
        out.append({"target": rec.get("target", ""), "smiles": rec.get("smile", ""),
                    "affinity_type": rec.get("affinity_type", ""),
                    "affinity": rec.get("affinity", ""),
                    "similarity": float(rec.get("query_ligand_tanimoto", 0) or 0)})
    return out


# --------------------------------------------------------------------------- scoring
TARGET_COLS = ["compound", "target_name", "target_id", "uniprot_accessions",
                "organisms", "is_pneumococcal", "n_supporting_neighbours",
                "max_neighbour_similarity", "best_pchembl", "raw_score",
                "similarity_inference_score", "sources", "evidence"]


def pubchem_smiles(cids, cache, chunk=100):
    """CID -> SMILES. PUG's fastsimilarity_2d returns bare CIDs with no Tanimoto,
    so the similarity has to be recomputed locally; this fetches what to compute
    it from, in batches, since one request per CID is hundreds of round trips."""
    out = {}
    for i in range(0, len(cids), chunk):
        part = [str(c) for c in cids[i:i + chunk]]
        for prop in ("SMILES", "CanonicalSMILES"):   # PUG renamed this property
            raw = fetch(f"{PUBCHEM}/compound/cid/{','.join(part)}/property/{prop}/JSON",
                        cache, pause=0.25, label=f"pubchem {prop}")
            if raw is None:
                continue
            try:
                rows = json.loads(raw)["PropertyTable"]["Properties"]
            except (json.JSONDecodeError, KeyError):
                continue
            for r in rows:
                smi = r.get("SMILES") or r.get("CanonicalSMILES")
                if smi:
                    out[int(r["CID"])] = smi
            if out:
                break
    return out


def tanimoto_to(query_smiles, smiles_by_id):
    """Morgan r=2, 2048 bits, the usual pairing for a 2D similarity cut-off."""
    try:
        from rdkit import Chem, DataStructs, RDLogger
        from rdkit.Chem import rdFingerprintGenerator
        RDLogger.DisableLog("rdApp.*")
    except ImportError:
        return {}
    q = Chem.MolFromSmiles(query_smiles)
    if q is None:
        return {}
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    qfp = gen.GetFingerprint(q)
    out = {}
    for k, smi in smiles_by_id.items():
        m = Chem.MolFromSmiles(smi)
        if m is not None:
            out[k] = float(DataStructs.TanimotoSimilarity(qfp, gen.GetFingerprint(m)))
    return out


def potency_weight(pchembl):
    if pchembl is None:
        return 0.25
    try:
        p = float(pchembl)
    except (TypeError, ValueError):
        return 0.25
    if p >= 7:
        return 1.0
    if p >= 6:
        return 0.75
    if p >= 5:
        return 0.5
    return 0.25


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--compounds", required=True)
    ap.add_argument("--outdir", default="results/line3_similarity")
    ap.add_argument("--cache", default="cache")
    ap.add_argument("--sources", default="chembl,pubchem,bindingdb")
    ap.add_argument("--threshold", type=int, default=70,
                    help="similarity threshold as a percentage (default 70)")
    ap.add_argument("--max-neighbours", type=int, default=100)
    ap.add_argument("--id-col", default="id")
    ap.add_argument("--smiles-col", default="smiles")
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    cache = Cache(args.cache)
    sources = [s.strip() for s in args.sources.split(",") if s.strip()]

    with open(args.compounds) as fh:
        compounds = list(csv.DictReader(fh))

    neighbour_rows, target_rows = [], []
    tcache = {}

    for c in compounds:
        cid, smi = c[args.id_col], c[args.smiles_col]
        print(f"\n=== {cid}")
        agg = defaultdict(lambda: {"n": 0, "max_sim": 0.0, "score": 0.0,
                                   "best_pchembl": None, "organisms": set(),
                                   "accessions": set(), "sources": set(),
                                   "evidence": []})

        if "chembl" in sources:
            nb = chembl_neighbours(smi, args.threshold, cache, args.max_neighbours)
            print(f"  ChEMBL neighbours >= {args.threshold}%: {len(nb)}")
            for mol_id, sim in nb:
                neighbour_rows.append({"compound": cid, "source": "ChEMBL",
                                       "neighbour": mol_id, "similarity": round(sim, 4)})
                for a in chembl_activities(mol_id, cache):
                    tid = a.get("target_chembl_id")
                    if not tid:
                        continue
                    if tid not in tcache:
                        tcache[tid] = chembl_target(tid, cache)
                    t = tcache[tid]
                    if t.get("type") not in ("SINGLE PROTEIN", "PROTEIN COMPLEX",
                                             "PROTEIN FAMILY", None, ""):
                        continue
                    key = (t.get("name") or tid, tid)
                    e = agg[key]
                    p = a.get("pchembl_value")
                    e["n"] += 1
                    e["max_sim"] = max(e["max_sim"], sim)
                    e["score"] += sim * potency_weight(p)
                    if p is not None:
                        try:
                            e["best_pchembl"] = max(e["best_pchembl"] or 0, float(p))
                        except (TypeError, ValueError):
                            pass
                    e["organisms"].add(t.get("organism") or "")
                    e["accessions"].update(t.get("accessions", []))
                    e["sources"].add("ChEMBL")
                    e["evidence"].append(f"{mol_id}@{sim:.2f}")

        if "pubchem" in sources:
            cids = pubchem_neighbours(smi, max(args.threshold, 80), cache, args.max_neighbours)
            cids = cids[: args.max_neighbours]
            sims = tanimoto_to(smi, pubchem_smiles(cids, cache))
            if cids and not sims:
                print("  ! PubChem similarities could not be computed (no RDKit, or no "
                      "SMILES returned); its nominations are dropped rather than scored "
                      "at a flat weight")
                cids = []
            print(f"  PubChem neighbours: {len(cids)}"
                  + (f" (Tanimoto {min(sims.values()):.2f}-{max(sims.values()):.2f})"
                     if sims else ""))
            for pcid in cids:
                sim = sims.get(int(pcid))
                if sim is None or sim < args.threshold / 100.0:
                    continue       # PUG's own cut-off is its 2D screen, not Morgan2
                neighbour_rows.append({"compound": cid, "source": "PubChem",
                                       "neighbour": f"CID{pcid}", "similarity": round(sim, 4)})
                for t in pubchem_targets(pcid, cache):
                    key = (t["name"] or t["accession"], t["accession"] or t["name"])
                    e = agg[key]
                    e["n"] += 1
                    e["max_sim"] = max(e["max_sim"], sim)
                    e["score"] += sim * potency_weight(None)
                    e["sources"].add("PubChem")
                    if t["accession"]:
                        e["accessions"].add(t["accession"])
                    e["evidence"].append(f"CID{pcid}/AID{t['aid']}")

        if "bindingdb" in sources:
            hits = bindingdb_neighbours(smi, args.threshold, cache)
            print(f"  BindingDB neighbours: {len(hits)}")
            for h in hits:
                neighbour_rows.append({"compound": cid, "source": "BindingDB",
                                       "neighbour": h.get("smiles", "")[:60],
                                       "similarity": round(h.get("similarity", 0), 4)})
                tname = h.get("target", "")
                if not tname:
                    continue
                key = (tname, tname)
                e = agg[key]
                sim = h.get("similarity", 0) or 0
                e["n"] += 1
                e["max_sim"] = max(e["max_sim"], sim)
                e["score"] += sim * 0.75
                e["sources"].add("BindingDB")
                e["evidence"].append(f"{h.get('affinity_type','')}={h.get('affinity','')}")

        if not agg:
            print("  no target nominations")
            continue
        top = max(e["score"] for e in agg.values()) or 1.0
        for (name, ident), e in sorted(agg.items(), key=lambda kv: -kv[1]["score"]):
            target_rows.append({
                "compound": cid,
                "target_name": name,
                "target_id": ident,
                "uniprot_accessions": ";".join(sorted(e["accessions"])),
                "organisms": ";".join(sorted(x for x in e["organisms"] if x)),
                "is_pneumococcal": any("pneumoniae" in o.lower()
                                       for o in e["organisms"] if o),
                "n_supporting_neighbours": e["n"],
                "max_neighbour_similarity": round(e["max_sim"], 4),
                "best_pchembl": e["best_pchembl"] if e["best_pchembl"] else "",
                "raw_score": round(e["score"], 4),
                "similarity_inference_score": round(e["score"] / top, 4),
                "sources": ";".join(sorted(e["sources"])),
                "evidence": "; ".join(e["evidence"][:8]),
            })
        print(f"  targets nominated: {sum(1 for r in target_rows if r['compound'] == cid)}")

    def write(path, rows, header=None):
        """Always write the file. An empty one says the run found nothing; a
        missing one leaves the previous run's file looking like this run's."""
        cols = list(rows[0].keys()) if rows else header
        if not cols:
            print(f"  (nothing to write for {path}, and no header given)")
            return
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols)
            w.writeheader()
            w.writerows(rows)
        print(f"wrote {path} ({len(rows)} rows)")

    canon = {"chembl": "ChEMBL", "pubchem": "PubChem", "bindingdb": "BindingDB"}

    by_source = Counter(r["source"] for r in neighbour_rows)

    print("\nneighbours kept per source: "

          + (", ".join(f"{k} {v}" for k, v in sorted(by_source.items())) or "none"))

    for src in sources:

        if not by_source.get(canon.get(src, src)):

            print(f"  ! {src} contributed nothing: either it holds no neighbour above the "

                  f"{args.threshold} % cut-off for these compounds, which is the expected "

                  f"result for a novel chemotype, or its requests failed. The per-compound "

                  f"lines above say which.")

    write(os.path.join(args.outdir, "similarity_neighbours.csv"), neighbour_rows)
    # write it even when empty: leaving the previous run's file in place makes a
    # run that found nothing look like a run that was never done
    if not target_rows:
        print("! no neighbour carried a target annotation, so no target was "
              "nominated.\n  similarity_targets.csv is written empty rather than "
              "left as the previous run's.")
        target_rows = []
    write(os.path.join(args.outdir, "similarity_targets.csv"), target_rows,
          header=TARGET_COLS)

    with open(os.path.join(args.outdir, "similarity_notes.md"), "w") as fh:
        fh.write("# Chemical-similarity target inference\n\n")
        fh.write(f"Sources queried: {', '.join(sources)}. "
                 f"Similarity threshold: {args.threshold} %.\n\n")
        fh.write("`similarity_inference_score` is the per-compound maximum-normalised sum of "
                 "(neighbour similarity x potency weight) over the neighbours annotated "
                 "against that target, where the potency weight is 1.0 at pChEMBL >= 7, "
                 "0.75 at >= 6, 0.5 at >= 5 and 0.25 otherwise or when no pChEMBL value "
                 "is recorded. It ranks targets within a compound and is not comparable "
                 "between compounds.\n\n")
        fh.write("Read `max_neighbour_similarity` before any nomination: below about 0.4 "
                 "the similarity-property assumption that licenses this inference does not "
                 "hold, and the nomination should be treated as absent rather than weak.\n\n")
        fh.write("Targets with `is_pneumococcal` false need orthologue mapping before they "
                 "can enter the evidence matrix. Run 31_orthologue_map.py next.\n")

    print("\ndone")


if __name__ == "__main__":
    main()
