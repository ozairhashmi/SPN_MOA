#!/usr/bin/env python3
"""
Re-score the control validation with exact gene matching.

05_analyze_moa.py decides whether a target "answers to" a control's
known_target by substring-searching every annotation field, pathway and
moa_class included. A short gene symbol is then a substring of a pathway name:
`folA` matches `folate`, so trimethoprim was credited to folE (GTP cyclohydrolase
1) at rank 8 and methotrexate to thyA (thymidylate synthase) at rank 26, while
the enzyme both actually inhibit, folA, sat at ranks 44 and 43 of 65.

Here a target matches only when the annotation's own gene symbol equals a gene
token of the pattern, or the annotation's description contains a multi-word
phrase from it. pathway and moa_class are never searched.

    python 25_revalidate_controls.py --outdir work/revdock_spn --panel work/panel

Writes validation_controls_strict.csv and validation_strict.md in --outdir, and
leaves 05's own output untouched.
"""
import argparse, csv, re, statistics as st, sys
from pathlib import Path

SKIP = {"pathway", "moa_class", "essential_literature", "uniprot", "target"}


def read(p):
    with open(p, newline="") as fh:
        return list(csv.DictReader(fh))


def tokens(pattern):
    return [x.strip().lower() for x in re.split(r"[,/;]| or ", pattern) if x.strip()]


def matches(ann, pattern):
    """Gene symbol equality, or a whole phrase inside the enzyme's own name."""
    gene = str(ann.get("gene", "")).strip().lower()
    desc = str(ann.get("description", "")).strip().lower()
    known = str(ann.get("known_target", "")).strip().lower()
    for x in tokens(pattern):
        if " " in x:
            if re.search(r"\b" + re.escape(x), desc) or re.search(r"\b" + re.escape(x), known):
                return True
        elif gene and x == gene:
            return True
    return False


def wilcoxon_less(vals, mu):
    """One-sided signed-rank p that the median is below mu, exact for small n."""
    d = [v - mu for v in vals if v != mu]
    n = len(d)
    if n == 0:
        return float("nan")
    order = sorted(range(n), key=lambda i: abs(d[i]))
    rank, i = [0.0]*n, 0
    while i < n:
        j = i
        while j + 1 < n and abs(d[order[j+1]]) == abs(d[order[i]]):
            j += 1
        for k in range(i, j+1):
            rank[order[k]] = (i + j)/2 + 1
        i = j + 1
    w = sum(rank[i] for i in range(n) if d[i] < 0)
    from itertools import product
    cnt = sum(1 for signs in product([0, 1], repeat=n)
              if sum(rank[i] for i in range(n) if signs[i]) >= w) if n <= 20 else None
    return cnt / 2**n if cnt is not None else float("nan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--panel", default=None, help="default <outdir>/../panel")
    ap.add_argument("--min-drugscore", type=float, default=0.3)
    args = ap.parse_args()

    work = Path(args.outdir)
    panel = Path(args.panel) if args.panel else work.parent / "panel"
    rank = read(work / "per_ligand_ranking.csv")
    ann = {r["target"].upper(): r for r in read(panel / "target_annotations.csv")}
    sites = {r["target"]: r for r in read(work / "sites.csv")}
    old = read(work / "validation_controls.csv")
    if not old:
        sys.exit("[fatal] no validation_controls.csv to re-score")

    def well_defined(t):
        r = sites.get(t, {})
        if r.get("site_kind") == "co-crystal ligand":
            return True
        d = r.get("fpocket_drugscore", "")
        try:
            return float(d) >= args.min_drugscore
        except (TypeError, ValueError):
            return False

    by = {}
    for r in rank:
        by.setdefault(r["lig_id"], []).append(r)

    rows, all_p, good_p = [], [], []
    for v in old:
        rs = sorted(by.get(v["lig_id"], []), key=lambda x: int(x["rank"]))
        if not rs:
            continue
        kt = v["known_target"]

        def best(lst):
            hits = [i for i, r in enumerate(lst, 1)
                    if matches(ann.get(r["target"].upper(), {}), kt)]
            return (hits[0], len(lst), 100*hits[0]/len(lst)) if hits else (None, len(lst), None)

        r_all = best(rs)
        r_good = best([r for r in rs if well_defined(r["target"])])
        hit_label = next((r["target_label"] for r in rs
                          if matches(ann.get(r["target"].upper(), {}), kt)), "")
        rows.append(dict(
            lig_id=v["lig_id"], known_target=kt,
            n_targets=r_all[1], n_matching_targets=sum(
                1 for r in rs if matches(ann.get(r["target"].upper(), {}), kt)),
            best_rank=r_all[0] or "", best_match=hit_label,
            percentile=round(r_all[2], 1) if r_all[2] is not None else "",
            in_top1=int(r_all[0] == 1) if r_all[0] else 0,
            in_top3=int(r_all[0] <= 3) if r_all[0] else 0,
            rank_good_sites=r_good[0] or "", n_good_sites=r_good[1],
            percentile_good=round(r_good[2], 1) if r_good[2] is not None else "",
            reported_rank=v.get("best_rank", ""), reported_match=v.get("best_match", "")))
        if r_all[2] is not None:
            all_p.append(r_all[2])
        if r_good[2] is not None:
            good_p.append(r_good[2])

    with open(work / "validation_controls_strict.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

    changed = [r for r in rows if str(r["best_rank"]) != str(r["reported_rank"])]
    md = ["# Control validation, exact gene matching\n",
          f"{len(rows)} control(s); {len(all_p)} have their target in the panel.\n",
          "| quantity | all sites | sites with a defined pocket |", "|---|---|---|",
          f"| controls scored | {len(all_p)} | {len(good_p)} |",
          f"| median percentile | {st.median(all_p):.1f} | "
          f"{st.median(good_p):.1f} |" if good_p else "",
          f"| rank 1 | {sum(r['in_top1'] for r in rows)}/{len(rows)} | |",
          f"| top 3 | {sum(r['in_top3'] for r in rows)}/{len(rows)} | |",
          f"| Wilcoxon vs the 50th percentile, one-sided | "
          f"p = {wilcoxon_less(all_p, 50):.4f} | p = {wilcoxon_less(good_p, 50):.4f} |\n"]
    if changed:
        md += [f"## {len(changed)} control(s) were credited to the wrong target\n",
               "| control | 05 reported | that target is | exact match | its rank |",
               "|---|---|---|---|---|"]
        for r in changed:
            md.append(f"| {r['lig_id']} | rank {r['reported_rank']} | "
                      f"{r['reported_match']} | {r['best_match']} | {r['best_rank']} |")
    md.append("\nA median percentile near 50 and no control at rank 1 mean the ranking "
              "does not\nrecover known targets, so a docking rank is not evidence that a "
              "compound binds\na target. Report it as a negative control result.")
    (work / "validation_strict.md").write_text("\n".join(x for x in md if x) + "\n")

    print(f"controls scored: {len(all_p)} of {len(rows)}")
    print(f"median percentile: {st.median(all_p):.1f}  (50 = chance)")
    print(f"rank 1: {sum(r['in_top1'] for r in rows)}/{len(rows)}   "
          f"top 3: {sum(r['in_top3'] for r in rows)}/{len(rows)}")
    print(f"Wilcoxon vs 50, one-sided: p = {wilcoxon_less(all_p, 50):.4f}")
    if good_p:
        print(f"restricted to defined pockets: median {st.median(good_p):.1f}, "
              f"p = {wilcoxon_less(good_p, 50):.4f}")
    if changed:
        print(f"\n! {len(changed)} control(s) had been credited to the wrong target:")
        for r in changed:
            print(f"   {r['lig_id']:<18} reported rank {r['reported_rank']} "
                  f"({r['reported_match'][:40]})")
            print(f"   {'':<18} actual   rank {r['best_rank']} ({r['best_match'][:40]})")
    print(f"\n-> {work/'validation_controls_strict.csv'}\n-> {work/'validation_strict.md'}")


if __name__ == "__main__":
    main()
