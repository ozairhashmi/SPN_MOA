"""
Verify there's no near-duplicate leakage between the train/test splits
from 06_cluster_split.py -- i.e. confirm no compound in test has a
Tanimoto >= 0.7 match sitting in train. This is the most direct way to
check whether unexpectedly strong test performance is real generalization
or a split artifact.

Usage:
    python 10_verify_split_leakage.py
"""

import pandas as pd

TRAIN_PATH = "data/processed/moa_train.csv"
TEST_PATH = "data/processed/moa_test.csv"
PAIRS_PATH = "data/processed/tanimoto_flagged_pairs.csv"


def main():
    train_ids = set(pd.read_csv(TRAIN_PATH)["chembl_id"])
    test_ids = set(pd.read_csv(TEST_PATH)["chembl_id"])

    overlap = train_ids & test_ids
    print(f"Compound IDs present in both train and test: {len(overlap)} "
          f"(should be 0)")

    pairs = pd.read_csv(PAIRS_PATH)
    cross_pairs = pairs[
        (pairs["chembl_id_1"].isin(train_ids) & pairs["chembl_id_2"].isin(test_ids))
        | (pairs["chembl_id_1"].isin(test_ids) & pairs["chembl_id_2"].isin(train_ids))
    ]

    print(f"\nSimilarity pairs (Tanimoto >= 0.7) spanning train <-> test: "
          f"{len(cross_pairs)} (should be 0 if the cluster split worked)")

    if len(cross_pairs):
        print("\nBreakdown by tier:")
        print(cross_pairs["tier"].value_counts().to_string())
        print("\nSample of leaking pairs:")
        print(cross_pairs.head(10).to_string(index=False))
        print(
            "\nIf this is non-empty, the cluster split has a bug -- these "
            "pairs should have been grouped into the same cluster and kept "
            "on the same side of the split. Re-check 06_cluster_split.py "
            "before trusting the test metrics."
        )
    else:
        print(
            "\nNo leakage found -- train and test are cleanly separated at "
            "Tanimoto >= 0.7. The strong test performance is not explained "
            "by near-duplicate leakage between the splits."
        )


if __name__ == "__main__":
    main()
