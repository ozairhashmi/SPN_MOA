#!/usr/bin/env python3
"""
Evidence line 4 - STRING network analysis of the union of docking- and
similarity-nominated targets.

The question this answers is not whether a protein is nominated, but whether the
nominated set hangs together: a mechanism implies a functional module, so a set
of targets drawn from one pathway or complex is a different kind of evidence
from the same number of unrelated proteins. The script therefore reports

  * the STRING PPI enrichment p-value for the whole nominated set, which is the
    direct test of whether the set has more interactions than a random set of
    the same size and degree distribution would;
  * the modules the set decomposes into, by greedy modularity on the STRING
    edges above --score;
  * functional enrichment per module and for the set as a whole;
  * for each nominated target, which module it fell in and how many of its
    STRING partners are also nominated.

A set that is no more connected than chance does not support a shared-mechanism
reading, whatever its individual docking scores.

Usage
-----
python 40_string_network.py --targets ../results/evidence/nominated_targets.csv \
    --species 171101 --outdir ../results/line4_string
"""
import argparse
import csv
import io
import json
import os
import sys
import time
import urllib.parse
import urllib.request
from collections import defaultdict

STRING = "https://string-db.org/api"
UA = {"User-Agent": "spn-moa-string/1.0 (academic use)"}


def post(endpoint, params, fmt="tsv", pause=1.0, tries=3):
    url = f"{STRING}/{fmt}/{endpoint}"
    data = urllib.parse.urlencode(params).encode()
    for k in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, data=data, headers=UA),
                                        timeout=120) as fh:
                raw = fh.read().decode("utf-8", "replace")
            time.sleep(pause)
            return raw
        except Exception as exc:                        # noqa: BLE001
            if k == tries - 1:
                print(f"  ! {endpoint}: {exc}", file=sys.stderr)
                return ""
            time.sleep(pause * (3 ** k))
    return ""


def tsv(text):
    if not text.strip():
        return []
    return list(csv.DictReader(io.StringIO(text), delimiter="\t"))


def modules(edges, nodes):
    """Greedy modularity if networkx is available, else connected components."""
    try:
        import networkx as nx
        g = nx.Graph()
        g.add_nodes_from(nodes)
        for a, b, w in edges:
            g.add_edge(a, b, weight=w)
        try:
            from networkx.algorithms.community import greedy_modularity_communities
            comms = list(greedy_modularity_communities(g, weight="weight"))
        except Exception:                               # noqa: BLE001
            comms = list(nx.connected_components(g))
        return [sorted(c) for c in comms], g.number_of_edges()
    except ImportError:
        print("  (networkx not installed: falling back to connected components)")
        parent = {n: n for n in nodes}

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        n_edges = 0
        for a, b, _ in edges:
            if a in parent and b in parent:
                n_edges += 1
                ra, rb = find(a), find(b)
                if ra != rb:
                    parent[ra] = rb
        groups = defaultdict(list)
        for n in nodes:
            groups[find(n)].append(n)
        return [sorted(v) for v in groups.values()], n_edges


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--targets", required=True,
                    help="CSV with a column of identifiers (gene symbol or UniProt)")
    ap.add_argument("--id-col", default="identifier")
    ap.add_argument("--species", default="171101",
                    help="STRING species id (171101 = S. pneumoniae R6, the strain used by "
                         "the existing PPI work; 170187 = TIGR4)")
    ap.add_argument("--score", type=int, default=400,
                    help="minimum STRING combined score, 0-1000 (default 400, medium)")
    ap.add_argument("--outdir", default="results/line4_string")
    ap.add_argument("--caller", default="spn_moa_pipeline")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    with open(args.targets) as fh:
        rows = list(csv.DictReader(fh))
    if args.id_col not in (rows[0].keys() if rows else []):
        raise SystemExit(f"--targets has no column '{args.id_col}'; "
                         f"columns are {list(rows[0].keys()) if rows else []}")
    ids = sorted({r[args.id_col].strip() for r in rows if r[args.id_col].strip()})
    print(f"{len(ids)} identifiers submitted to STRING (species {args.species})")

    common = {"species": args.species, "caller_identity": args.caller}

    mapped = tsv(post("get_string_ids",
                      {**common, "identifiers": "\r".join(ids), "echo_query": 1}))
    if not mapped:
        raise SystemExit("STRING returned no identifier mapping; check --species")
    with open(os.path.join(args.outdir, "string_mapping.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(mapped[0].keys()))
        w.writeheader()
        w.writerows(mapped)
    string_ids = sorted({m["stringId"] for m in mapped if m.get("stringId")})
    pref = {m["stringId"]: m.get("preferredName", m["stringId"]) for m in mapped}
    unmapped = sorted(set(ids) - {m.get("queryItem", "") for m in mapped})
    print(f"  mapped {len(string_ids)}; unmapped {len(unmapped)}"
          + (f": {', '.join(unmapped[:10])}" if unmapped else ""))

    net = tsv(post("network", {**common, "identifiers": "\r".join(string_ids),
                               "required_score": args.score}))
    edges = []
    for e in net:
        try:
            edges.append((e["stringId_A"], e["stringId_B"], float(e.get("score", 0))))
        except KeyError:
            continue
    if net:
        with open(os.path.join(args.outdir, "string_network.csv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(net[0].keys()))
            w.writeheader()
            w.writerows(net)
    print(f"  edges at score >= {args.score}: {len(edges)}")

    enr = tsv(post("ppi_enrichment", {**common, "identifiers": "\r".join(string_ids),
                                      "required_score": args.score}))
    ppi_p, expected, observed = "", "", ""
    if enr:
        ppi_p = enr[0].get("p_value", "")
        expected = enr[0].get("expected_number_of_edges", "")
        observed = enr[0].get("number_of_edges", "")
        with open(os.path.join(args.outdir, "string_ppi_enrichment.csv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(enr[0].keys()))
            w.writeheader()
            w.writerows(enr)
    print(f"  PPI enrichment: observed {observed}, expected {expected}, p = {ppi_p}")

    comms, n_edges = modules(edges, string_ids)
    comms = sorted(comms, key=len, reverse=True)
    mod_rows = []
    partner_count = defaultdict(int)
    for a, b, _ in edges:
        partner_count[a] += 1
        partner_count[b] += 1
    for i, c in enumerate(comms, 1):
        for sid in c:
            mod_rows.append({"string_id": sid, "preferred_name": pref.get(sid, sid),
                             "module": f"M{i}", "module_size": len(c),
                             "nominated_partners": partner_count.get(sid, 0)})
    with open(os.path.join(args.outdir, "string_modules.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["string_id", "preferred_name", "module",
                                           "module_size", "nominated_partners"])
        w.writeheader()
        w.writerows(mod_rows)
    print(f"  modules: {len(comms)} "
          f"(sizes {', '.join(str(len(c)) for c in comms[:8])}"
          f"{' ...' if len(comms) > 8 else ''})")

    func = tsv(post("enrichment", {**common, "identifiers": "\r".join(string_ids)}))
    if func:
        with open(os.path.join(args.outdir, "string_enrichment.csv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(func[0].keys()))
            w.writeheader()
            w.writerows(func)
    print(f"  enriched terms: {len(func)}")

    for i, c in enumerate(comms, 1):
        if len(c) < 3:
            continue
        fe = tsv(post("enrichment", {**common, "identifiers": "\r".join(c)}))
        if fe:
            with open(os.path.join(args.outdir, f"string_enrichment_M{i}.csv"),
                      "w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(fe[0].keys()))
                w.writeheader()
                w.writerows(fe)

    with open(os.path.join(args.outdir, "string_summary.md"), "w") as fh:
        fh.write("# STRING network coherence of the nominated target set\n\n")
        fh.write(f"- identifiers submitted: {len(ids)}\n")
        fh.write(f"- mapped to STRING: {len(string_ids)}\n")
        if unmapped:
            fh.write(f"- unmapped: {len(unmapped)} ({', '.join(unmapped[:15])})\n")
        fh.write(f"- edges at combined score >= {args.score}: {len(edges)}\n")
        fh.write(f"- PPI enrichment: {observed} edges observed against "
                 f"{expected} expected, p = {ppi_p}\n\n")
        try:
            coherent = float(ppi_p) < 0.05
        except (TypeError, ValueError):
            coherent = None
        if coherent is True:
            fh.write("The nominated set is more densely connected than a random set of the "
                     "same size, which is consistent with the nominations converging on a "
                     "functional module rather than being scattered. This is a property of "
                     "the set, not evidence that any individual target is correct.\n\n")
        elif coherent is False:
            fh.write("The nominated set is no more connected than chance. The nominations do "
                     "not converge on a functional module, and a shared-mechanism reading is "
                     "not supported by the network.\n\n")
        else:
            fh.write("PPI enrichment could not be evaluated.\n\n")
        fh.write("## Modules\n\n| module | size | members |\n|---|---|---|\n")
        for i, c in enumerate(comms, 1):
            fh.write(f"| M{i} | {len(c)} | "
                     f"{', '.join(pref.get(s, s) for s in c[:12])}"
                     f"{' ...' if len(c) > 12 else ''} |\n")
        if func:
            fh.write("\n## Top enriched terms (whole set)\n\n")
            fh.write("| category | term | description | FDR |\n|---|---|---|---|\n")
            for t in func[:15]:
                fh.write(f"| {t.get('category','')} | {t.get('term','')} | "
                         f"{t.get('description','')} | {t.get('fdr','')} |\n")

    print(f"\nwrote {args.outdir}")


if __name__ == "__main__":
    main()
