"""
Per-class breakdown of where compounds are lost during cleaning:
  bacteria-only raw rows -> unique compounds (post organism + conflicting-
  label filter, pre-Tanimoto) -> final compound count (post-Tanimoto
  dedup, from chembl_moa_cleaned.csv).

A much higher collapse rate in one class than others is a signal, not
necessarily a problem -- but it's worth knowing which of two very
different explanations applies before trusting the final numbers:

  (a) That class's raw rows are dominated by the same small compound set
      tested repeatedly across many closely related targets (e.g. one
      compound library screened against a dozen different individual
      ribosomal-subunit targets) -- real redundancy, nothing to fix.
  (b) That class is chemically homogeneous as a drug family (e.g.
      aminoglycosides all share a similar scaffold), so a single global
      Tanimoto threshold disproportionately merges real, distinct
      compounds within it -- worth a lower/class-specific threshold or a
      manual look at what got collapsed.

Usage:
    python 05_per_class_dedup_stats.py
"""

import pandas as pd

RAW_PATH = "data/raw/chembl_moa_labeled.csv"
CLEANED_PATH = "data/processed/chembl_moa_cleaned.csv"

EXCLUDE_ORGANISMS = {"Homo sapiens"}


def main():
    df = pd.read_csv(RAW_PATH)
    df = df[~df["target_organism"].isin(EXCLUDE_ORGANISMS)].copy()

    id_label_counts = df.groupby("chembl_id")["moa_label"].nunique()
    conflicted_ids = set(id_label_counts[id_label_counts > 1].index)
    df = df[~df["chembl_id"].isin(conflicted_ids)].copy()

    raw_rows = df.groupby("moa_label").size().rename("bacteria_only_raw_rows")
    pre_dedup = (
        df.groupby("moa_label")["chembl_id"]
        .nunique()
        .rename("unique_compounds_pre_tanimoto_dedup")
    )

    cleaned = pd.read_csv(CLEANED_PATH)
    post_dedup = (
        cleaned.groupby("moa_label")["chembl_id"]
        .nunique()
        .rename("unique_compounds_post_tanimoto_dedup")
    )

    summary = pd.concat([raw_rows, pre_dedup, post_dedup], axis=1)
    summary["pct_collapsed_by_tanimoto_dedup"] = (
        (
            summary["unique_compounds_pre_tanimoto_dedup"]
            - summary["unique_compounds_post_tanimoto_dedup"]
        )
        / summary["unique_compounds_pre_tanimoto_dedup"]
        * 100
    ).round(1)
    summary = summary.sort_values(
        "unique_compounds_pre_tanimoto_dedup", ascending=False
    )

    print(summary.to_string())
    print(
        "\nIf pct_collapsed_by_tanimoto_dedup is way out of line for one "
        "class vs the others, pull a few of its collapsed clusters "
        "(filter tanimoto_flagged_pairs.csv to that class's chembl_ids) "
        "and eyeball whether they're truly redundant or distinct analogs "
        "being over-merged. If it's the latter, consider a lower/class-"
        "specific Tanimoto threshold for that class rather than the "
        "global 0.8 cutoff."
    )


if __name__ == "__main__":
    main()
