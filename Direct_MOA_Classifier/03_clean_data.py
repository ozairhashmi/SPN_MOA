"""
Clean the MOA-labeled dataset:

  1. Remove rows tested against Homo sapiens targets. Bacterial MOA
     prediction has no use for e.g. human DHFR data -- it got pulled in
     because the target-name match in 01_get_moa_data.py wasn't
     organism-restricted (many of these target names, like "Dihydrofolate
     reductase", are heavily studied human drug targets too).
  2. Remove compounds with conflicting MOA labels (same chembl_id matched
     to more than one MOA category -- ambiguous, drop rather than guess).
  3. Collapse exact-duplicate and near-duplicate compounds (Tanimoto >=
     0.8) down to one representative per structural cluster, reusing the
     pairs already computed by 02_tanimoto_flag_conflicts.py rather than
     recomputing similarity from scratch.

A commented-out option is included below to also collapse the "similar"
tier (Tanimoto 0.7-0.8) if you want a more aggressively deduplicated
dataset later.

Requires that 02_tanimoto_flag_conflicts.py has already been run.

Usage:
    python 03_clean_data.py
"""

import os
import pandas as pd

RAW_PATH = "data/raw/chembl_moa_labeled.csv"
PAIRS_PATH = "data/processed/tanimoto_flagged_pairs.csv"
OUT_PATH = "data/processed/chembl_moa_cleaned.csv"

EXCLUDE_ORGANISMS = {"Homo sapiens"}

# Which similarity tiers get collapsed into a single representative.
# exact_duplicate = Tanimoto 1.0, near_duplicate = Tanimoto 0.8-1.0.
TIERS_TO_COLLAPSE = {"exact_duplicate", "near_duplicate"}

# To also collapse "similar" (Tanimoto 0.7-0.8) compounds later, uncomment
# the line below and re-run. This is far more aggressive -- 12,718 pairs
# were flagged at this tier alone in the initial run, so expect to lose a
# lot more data, especially from the already-small MOA classes
# (cell_wall_synthesis_inhibitor, RNA_synthesis_inhibitor).
#TIERS_TO_COLLAPSE.add("similar")


class UnionFind:
    """Simple union-find so duplicate chains (A~B, B~C) collapse to one
    cluster even if A~C was never directly compared/flagged."""

    def __init__(self, items):
        self.parent = {x: x for x in items}

    def find(self, x):
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]  # path compression
            x = self.parent[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.parent[rb] = ra


def main():
    # --- Step 1: load + remove Homo sapiens rows -------------------------
    df = pd.read_csv(RAW_PATH)
    n_raw = len(df)
    df["pchembl_value"] = pd.to_numeric(df["pchembl_value"], errors="coerce")

    n_human = df["target_organism"].isin(EXCLUDE_ORGANISMS).sum()
    df = df[~df["target_organism"].isin(EXCLUDE_ORGANISMS)].copy()
    print(f"Raw rows: {n_raw}")
    print(f"Removed {n_human} rows with target_organism in "
          f"{EXCLUDE_ORGANISMS} -> {len(df)} rows remain")

    # --- Step 2: remove compounds with conflicting MOA labels ------------
    id_label_counts = df.groupby("chembl_id")["moa_label"].nunique()
    conflicted_ids = set(id_label_counts[id_label_counts > 1].index)
    n_conflict_rows = df["chembl_id"].isin(conflicted_ids).sum()
    df = df[~df["chembl_id"].isin(conflicted_ids)].copy()
    print(f"Removed {n_conflict_rows} rows belonging to "
          f"{len(conflicted_ids)} compounds with conflicting MOA labels "
          f"-> {len(df)} rows remain")

    # --- Step 3: collapse to one row per compound (most potent) ---------
    df_sorted = df.sort_values("pchembl_value", ascending=False)
    per_id = df_sorted.drop_duplicates(subset="chembl_id", keep="first").copy()
    per_id = per_id.set_index("chembl_id", drop=False)
    print(f"\n{len(per_id)} unique compounds after Homo sapiens + "
          f"conflicting-label removal")

    # --- Step 4: collapse exact/near duplicates using precomputed pairs -
    surviving_ids = set(per_id.index)

    pairs = pd.read_csv(PAIRS_PATH)
    pairs = pairs[pairs["tier"].isin(TIERS_TO_COLLAPSE)]
    pairs = pairs[
        pairs["chembl_id_1"].isin(surviving_ids)
        & pairs["chembl_id_2"].isin(surviving_ids)
    ]
    print(f"\nUsing {len(pairs)} duplicate-tier pairs among surviving "
          f"compounds (tiers: {sorted(TIERS_TO_COLLAPSE)})")
    print("  edges by tier:")
    for tier, count in pairs["tier"].value_counts().items():
        print(f"    {tier}: {count}")

    uf = UnionFind(surviving_ids)
    for _, row in pairs.iterrows():
        uf.union(row["chembl_id_1"], row["chembl_id_2"])

    clusters = {}
    for cid in surviving_ids:
        root = uf.find(cid)
        clusters.setdefault(root, []).append(cid)

    n_clusters = len(clusters)
    n_multi = sum(1 for members in clusters.values() if len(members) > 1)
    print(f"\n{len(surviving_ids)} compounds collapsed into {n_clusters} "
          f"structural clusters ({n_multi} clusters had duplicates removed)")

    # Pick one representative per cluster: highest pchembl_value, tie-break
    # on chembl_id so the choice is deterministic and reproducible.
    representative_ids = []
    for members in clusters.values():
        best = max(
            members,
            key=lambda cid: (
                per_id.loc[cid, "pchembl_value"]
                if pd.notna(per_id.loc[cid, "pchembl_value"])
                else float("-inf"),
                cid,
            ),
        )
        representative_ids.append(best)

    cleaned = per_id.loc[representative_ids].reset_index(drop=True)

    # --- Step 5: save + report -------------------------------------------
    os.makedirs(os.path.dirname(OUT_PATH), exist_ok=True)
    cleaned.to_csv(OUT_PATH, index=False)

    print(f"\nWrote {len(cleaned)} cleaned compounds to {OUT_PATH}")
    print("\nFinal class distribution:")
    print(cleaned["moa_label"].value_counts())
    print(f"\nOverall: {n_raw} raw rows -> {len(cleaned)} cleaned, "
          f"deduplicated, bacteria-only compounds")


if __name__ == "__main__":
    main()
