#!/usr/bin/env python3
"""
How often does a target reach the top of a ranking it has no business being in?

Reverse docking has a target-side bias: a large or hydrophobic pocket, or one
whose background drugs all score alike, floats to the top of nearly every
ligand's ranking. On the 2026-12-18 panel pbp2b was in the top 5 of 13 of 39
ligands and glmM of 11, against 3 expected, and the background spread of a
target predicted that promiscuity (Spearman rho = -0.47, p = 8e-5). Neither the
z-score nor a rank-based normalisation removes it.

So rather than normalise it away, measure it: a target that also tops the
ranking of caffeine and atenolol is not a hypothesis about your compound. This
counts, for every target, the share of the background drugs that put it in
their own top K, and gives a one-sided binomial p against the K/N a target with
no bias would show.

    python 26_target_promiscuity.py --outdir work/revdock_spn --top-k 10

Writes target_promiscuity.csv in --outdir.
"""
import argparse, csv, sys
from collections import Counter
from math import comb
from pathlib import Path


def read(p):
    with open(p, newline="") as fh:
        return list(csv.DictReader(fh))


def binom_sf(k, n, p):
    """P(X >= k) for X ~ Binomial(n, p), exact."""
    return sum(comb(n, i) * p**i * (1-p)**(n-i) for i in range(k, n+1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--top-k", type=int, default=10)
    ap.add_argument("--background-role", default="background")
    args = ap.parse_args()

    work = Path(args.outdir)
    rank = read(work / "per_ligand_ranking.csv")
    role = {r["lig_id"]: r["role"] for r in read(work / "ligands.csv")}
    if not rank:
        sys.exit("[fatal] per_ligand_ranking.csv is empty")

    by = {}
    for r in rank:
        by.setdefault(r["lig_id"], []).append(r)
    n_targets = max(len(v) for v in by.values())
    bg = [l for l in by if role.get(l) == args.background_role]
    if len(bg) < 8:
        sys.exit(f"[fatal] only {len(bg)} background ligand(s); too few to measure bias")

    K = min(args.top_k, n_targets)
    expected = K / n_targets
    hits, label = Counter(), {}
    for l in bg:
        for r in sorted(by[l], key=lambda x: int(x["rank"]))[:K]:
            hits[r["target"]] += 1
    for r in rank:
        label.setdefault(r["target"], r["target_label"])

    rows = []
    for t in sorted({r["target"] for r in rank}):
        k = hits[t]
        p = binom_sf(k, len(bg), expected)
        lab = label.get(t, t)
        gene = lab.split("(", 1)[1].split(";")[0].strip() if "(" in lab else ""
        rows.append(dict(
            target=t, gene=gene, target_label=lab,
            background_top_k=k, n_background=len(bg),
            background_hit_rate=round(k/len(bg), 4),
            expected_rate=round(expected, 4),
            enrichment=round((k/len(bg))/expected, 2) if expected else "",
            p_value=round(p, 5),
            verdict=("frequent hitter" if p < 0.05 else
                     "borderline" if k/len(bg) > expected else "clean")))
    rows.sort(key=lambda r: -r["background_hit_rate"])
    with open(work / "target_promiscuity.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

    v = Counter(r["verdict"] for r in rows)
    print(f"{len(rows)} target(s); top {K} of {n_targets} per ligand; "
          f"{len(bg)} background drugs; expected hit rate {expected:.2f}")
    for k_ in ("frequent hitter", "borderline", "clean"):
        print(f"   {k_:<16} {v.get(k_, 0)}")
    print("\nthe most promiscuous targets:")
    for r in rows[:6]:
        print(f"   {r['background_hit_rate']:.2f}  x{r['enrichment']:<5} "
              f"p={r['p_value']:.3f}  {r['target_label'][:52]}")
    print(f"\n-> {work/'target_promiscuity.csv'}")
    print("A nomination for one of these says more about the pocket than the compound.")


if __name__ == "__main__":
    main()
