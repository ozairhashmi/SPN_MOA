"""
Cluster-aware train/test split for the cleaned MOA dataset.

Compounds are grouped into clusters using ALL Tanimoto pairs >= 0.7
(exact_duplicate + near_duplicate + similar tiers) from
tanimoto_flagged_pairs.csv -- more conservative than the 0.8 cutoff used
for deduplication, because for splitting purposes we want moderately
similar compounds to land on the same side even if they weren't similar
enough to be collapsed into one representative.

The split is performed at the CLUSTER level (a cluster never gets split
across train/test) and stratified per class as closely as possible so
train/test class proportions stay close to the full dataset's.

Usage:
    python 06_cluster_split.py
"""

import random
import pandas as pd

CLEANED_PATH = "data/processed/chembl_moa_cleaned.csv"
PAIRS_PATH = "data/processed/tanimoto_flagged_pairs.csv"
TRAIN_OUT = "data/processed/moa_train.csv"
TEST_OUT = "data/processed/moa_test.csv"

TRAIN_FRACTION = 0.8
SEED = 42


class UnionFind:
    def __init__(self, items):
        self.parent = {x: x for x in items}

    def find(self, x):
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.parent[rb] = ra


def main():
    random.seed(SEED)

    df = pd.read_csv(CLEANED_PATH)
    ids = set(df["chembl_id"])
    label_by_id = dict(zip(df["chembl_id"], df["moa_label"]))

    pairs = pd.read_csv(PAIRS_PATH)
    pairs = pairs[
        pairs["chembl_id_1"].isin(ids) & pairs["chembl_id_2"].isin(ids)
    ]
    print(f"{len(pairs)} similarity pairs (Tanimoto >= 0.7) connect "
          f"compounds within the cleaned dataset")

    uf = UnionFind(ids)
    for _, row in pairs.iterrows():
        uf.union(row["chembl_id_1"], row["chembl_id_2"])

    clusters = {}
    for cid in ids:
        root = uf.find(cid)
        clusters.setdefault(root, []).append(cid)

    n_multi = sum(1 for m in clusters.values() if len(m) > 1)
    print(f"{len(ids)} compounds grouped into {len(clusters)} clusters "
          f"({n_multi} clusters have more than one compound)")

    # Flag clusters that mix MOA labels -- structurally similar compounds
    # with different mechanisms are uncommon but worth a manual look.
    cluster_dominant_label = {}
    mixed = []
    for root, members in clusters.items():
        counts = pd.Series([label_by_id[m] for m in members]).value_counts()
        cluster_dominant_label[root] = counts.idxmax()
        if len(counts) > 1:
            mixed.append((root, dict(counts)))

    if mixed:
        print(f"\n{len(mixed)} clusters contain more than one MOA label "
              f"(assigned to majority label for splitting purposes):")
        for root, counts in mixed[:10]:
            print(f"  {counts}")
        if len(mixed) > 10:
            print(f"  ... and {len(mixed) - 10} more")

    # --- Stratified split at the cluster level ---------------------------
    train_ids, test_ids = set(), set()

    clusters_by_label = {}
    for root, members in clusters.items():
        clusters_by_label.setdefault(cluster_dominant_label[root], []).append(members)

    for label, cluster_list in clusters_by_label.items():
        random.shuffle(cluster_list)
        total = sum(len(m) for m in cluster_list)
        target_train = int(round(total * TRAIN_FRACTION))

        running = 0
        for members in cluster_list:
            if running < target_train:
                train_ids.update(members)
                running += len(members)
            else:
                test_ids.update(members)

    train_df = df[df["chembl_id"].isin(train_ids)]
    test_df = df[df["chembl_id"].isin(test_ids)]

    train_df.to_csv(TRAIN_OUT, index=False)
    test_df.to_csv(TEST_OUT, index=False)

    print(f"\nWrote {len(train_df)} compounds to {TRAIN_OUT}")
    print(f"Wrote {len(test_df)} compounds to {TEST_OUT}")

    print("\nClass proportions -- full / train / test:")
    full_pct = df["moa_label"].value_counts(normalize=True).rename("full")
    train_pct = train_df["moa_label"].value_counts(normalize=True).rename("train")
    test_pct = test_df["moa_label"].value_counts(normalize=True).rename("test")
    comparison = pd.concat([full_pct, train_pct, test_pct], axis=1).round(3)
    print(comparison.to_string())


if __name__ == "__main__":
    main()
