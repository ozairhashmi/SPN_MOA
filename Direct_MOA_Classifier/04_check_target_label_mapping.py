"""
Diagnostic: check what matched_target_name values are driving each
moa_label bucket, specifically to check for a likely mix-up between
ribosomal RNA targets (translation -> protein_synthesis_inhibitor) and
RNA polymerase targets (transcription -> RNA_synthesis_inhibitor).

Ribosomal RNA (16S/23S rRNA) is part of the ribosome. Compounds that bind
it -- aminoglycosides, macrolides, tetracyclines, chloramphenicol,
oxazolidinones -- block translation and belong under
protein_synthesis_inhibitor, NOT RNA_synthesis_inhibitor.
RNA_synthesis_inhibitor should be reserved for transcription machinery
(DNA-directed RNA polymerase / rifamycin-class targets).

Usage:
    python 04_check_target_label_mapping.py
"""

import pandas as pd

RAW_PATH = "data/raw/chembl_moa_labeled.csv"

pd.set_option("display.max_rows", None)
pd.set_option("display.width", 120)


def main():
    df = pd.read_csv(RAW_PATH)

    print("Breakdown of matched_target_name within each moa_label:\n")
    breakdown = (
        df.groupby(["moa_label", "matched_target_name"])
        .size()
        .reset_index(name="n_rows")
        .sort_values(["moa_label", "n_rows"], ascending=[True, False])
    )
    print(breakdown.to_string(index=False))

    print("\n" + "=" * 70)
    print("Specifically checking RNA_synthesis_inhibitor and "
          "protein_synthesis_inhibitor for rRNA vs RNA-polymerase mix-up:")
    print("=" * 70)

    for label in ["RNA_synthesis_inhibitor", "protein_synthesis_inhibitor"]:
        sub = df[df["moa_label"] == label]
        print(f"\n{label} ({len(sub)} rows):")
        print(sub["matched_target_name"].value_counts().to_string())

    # Flag anything with "ribosomal" or "rRNA" in the matched target name
    # that is NOT currently labeled protein_synthesis_inhibitor.
    rrna_like = df[
        df["matched_target_name"].str.contains(
            "ribosomal|rRNA", case=False, na=False, regex=True
        )
    ]
    misfiled = rrna_like[rrna_like["moa_label"] != "protein_synthesis_inhibitor"]
    print("\n" + "=" * 70)
    if len(misfiled):
        print(
            f"POTENTIAL BUG: {len(misfiled)} rows matched a ribosomal/rRNA "
            f"target name but are labeled something other than "
            f"protein_synthesis_inhibitor:"
        )
        print(
            misfiled.groupby(["matched_target_name", "moa_label"])
            .size()
            .reset_index(name="n_rows")
            .to_string(index=False)
        )
        print(
            "\nFix: in 01_get_moa_data.py's MOA_MAP, point ribosomal RNA "
            "target-name entries to 'protein_synthesis_inhibitor', and "
            "keep 'RNA_synthesis_inhibitor' mapped only to RNA polymerase "
            "/ transcription-machinery target names."
        )
    else:
        print("No ribosomal/rRNA target names found outside "
              "protein_synthesis_inhibitor -- mapping looks correct.")


if __name__ == "__main__":
    main()
