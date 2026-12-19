"""
Pull antibacterial bioactivity data from ChEMBL and label compounds by
mechanism-of-action (MOA) category, based on which target class they hit.

This is a starting labeled dataset for MOA classification. It's noisy —
see DATA_SOURCES.md for caveats — but it's real data you can start
iterating on immediately.

Requires network access. Run this locally / wherever you have internet,
not inside a sandboxed environment without egress.

Usage:
    python 01_get_moa_data.py
"""

import os
import pandas as pd
from chembl_webresource_client.new_client import new_client

# --- Config -----------------------------------------------------------

OUT_PATH = "data/raw/chembl_moa_labeled.csv"

# Target name substrings -> MOA category.
# Extend this as you go — it's the single highest-leverage place to spend
# curation time, since every entry here expands your labeled dataset.
'''
MOA_MAP = {
    "DNA gyrase": "DNA_synthesis_inhibitor",
    "DNA topoisomerase": "DNA_synthesis_inhibitor",
    "Penicillin-binding protein": "cell_wall_synthesis_inhibitor",
    "UDP-N-acetylglucosamine 1-carboxyvinyltransferase": "cell_wall_synthesis_inhibitor",  # MurA
    "D-alanine--D-alanine ligase": "cell_wall_synthesis_inhibitor",
    "30S ribosomal protein": "protein_synthesis_inhibitor",
    "50S ribosomal protein": "protein_synthesis_inhibitor",
    "Elongation factor": "protein_synthesis_inhibitor",
    "DNA-directed RNA polymerase": "RNA_synthesis_inhibitor",
    "Dihydrofolate reductase": "folate_pathway_inhibitor",
    "Dihydropteroate synthase": "folate_pathway_inhibitor",
}
'''
MOA_MAP = {
    # DNA synthesis / replication
    "DNA gyrase": "DNA_synthesis_inhibitor",
    "DNA topoisomerase": "DNA_synthesis_inhibitor",
    "DNA polymerase": "DNA_synthesis_inhibitor",
    "DNA-dependent DNA polymerase": "DNA_synthesis_inhibitor",
    "DNA helicase": "DNA_synthesis_inhibitor",
    "DNA primase": "DNA_synthesis_inhibitor",

    # Cell wall synthesis
    "Penicillin-binding protein": "cell_wall_synthesis_inhibitor",
    "UDP-N-acetylglucosamine 1-carboxyvinyltransferase": "cell_wall_synthesis_inhibitor",  # MurA
    "D-alanine--D-alanine ligase": "cell_wall_synthesis_inhibitor",
    "D-alanine--D-alanine dipeptidase": "cell_wall_synthesis_inhibitor",
    "UDP-N-acetylmuramoyl-L-alanine--D-glutamate ligase": "cell_wall_synthesis_inhibitor",
    "UDP-N-acetylmuramoyl-tripeptide--D-alanyl-D-alanine ligase": "cell_wall_synthesis_inhibitor",
    "UDP-N-acetylmuramate-L-alanine ligase": "cell_wall_synthesis_inhibitor",
    "UDP-N-acetylmuramoyl-L-alanine synthetase": "cell_wall_synthesis_inhibitor",
    "D-alanine--D-alanine ligase": "cell_wall_synthesis_inhibitor",

    # Protein synthesis / translation
    "30S ribosomal protein": "protein_synthesis_inhibitor",
    "50S ribosomal protein": "protein_synthesis_inhibitor",
    "Ribosome": "protein_synthesis_inhibitor",
    "Ribosomal protein": "protein_synthesis_inhibitor",
    "Elongation factor": "protein_synthesis_inhibitor",
    "Translation initiation factor": "protein_synthesis_inhibitor",
    "Peptide chain release factor": "protein_synthesis_inhibitor",
    "Aminoacyl-tRNA synthetase": "protein_synthesis_inhibitor",
    "tRNA synthetase": "protein_synthesis_inhibitor",
    "Phenylalanyl-tRNA synthetase": "protein_synthesis_inhibitor",
    "Leucyl-tRNA synthetase": "protein_synthesis_inhibitor",
    "Isoleucyl-tRNA synthetase": "protein_synthesis_inhibitor",
    "Valyl-tRNA synthetase": "protein_synthesis_inhibitor",
    "Alanyl-tRNA synthetase": "protein_synthesis_inhibitor",
    "Tyrosyl-tRNA synthetase": "protein_synthesis_inhibitor",
    "Tryptophanyl-tRNA synthetase": "protein_synthesis_inhibitor",
    "Methionyl-tRNA synthetase": "protein_synthesis_inhibitor",
    "Peptidyl transferase": "protein_synthesis_inhibitor",

    # RNA synthesis / transcription
    "DNA-directed RNA polymerase": "RNA_synthesis_inhibitor",
    "RNA polymerase": "RNA_synthesis_inhibitor",
    "RNA polymerase subunit": "RNA_synthesis_inhibitor",
    "DNA-dependent RNA polymerase": "RNA_synthesis_inhibitor",
    "RNA polymerase sigma factor": "RNA_synthesis_inhibitor",
    "Transcription factor": "RNA_synthesis_inhibitor",
    "Transcription initiation factor": "RNA_synthesis_inhibitor",
    "Transcription elongation factor": "RNA_synthesis_inhibitor",

    # Viral RNA synthesis / replication
    "RNA-dependent RNA polymerase": "RNA_synthesis_inhibitor",
    "RNA replicase": "RNA_synthesis_inhibitor",
    "Viral RNA polymerase": "RNA_synthesis_inhibitor",

    # Folate pathway
    "Dihydrofolate reductase": "folate_pathway_inhibitor",
    "Dihydropteroate synthase": "folate_pathway_inhibitor",
}

ACTIVITY_TYPES = ["IC50", "MIC", "Ki", "EC50"]

# --- Pull ---------------------------------------------------------------

def fetch_records():
    target_client = new_client.target
    activity_client = new_client.activity

    records = []
    for name_substring, moa_label in MOA_MAP.items():
        print(f"Querying targets matching '{name_substring}' -> {moa_label}")
        targets = target_client.filter(
            pref_name__icontains=name_substring,
            target_type="SINGLE PROTEIN",
        )

        target_ids = [t["target_chembl_id"] for t in targets]
        print(f"  found {len(target_ids)} matching targets")

        for tid in target_ids:
            acts = activity_client.filter(
                target_chembl_id=tid,
                standard_type__in=ACTIVITY_TYPES,
                pchembl_value__isnull=False,
            )
            for a in acts:
                smiles = a.get("canonical_smiles")
                if not smiles:
                    continue
                records.append({
                    "chembl_id": a.get("molecule_chembl_id"),
                    "smiles": smiles,
                    "target_chembl_id": tid,
                    "matched_target_name": name_substring,
                    "moa_label": moa_label,
                    "target_organism": a.get("target_organism"),
                    "standard_type": a.get("standard_type"),
                    "standard_value": a.get("standard_value"),
                    "standard_units": a.get("standard_units"),
                    "pchembl_value": a.get("pchembl_value"),
                })

    return pd.DataFrame(records)


def main():
    os.makedirs(os.path.dirname(OUT_PATH), exist_ok=True)

    df = fetch_records()
    if df.empty:
        print("No records pulled — check network access and API field names "
              "(ChEMBL API schema can shift between client versions).")
        return

    before = len(df)
    df = df.dropna(subset=["smiles"])
    df = df.drop_duplicates(subset=["chembl_id", "target_chembl_id"])
    print(f"Dropped {before - len(df)} rows missing SMILES or duplicated")

    df.to_csv(OUT_PATH, index=False)
    print(f"\nWrote {len(df)} labeled activity records to {OUT_PATH}")
    print("\nClass balance:")
    print(df["moa_label"].value_counts())
    print(
        "\nNote: many compounds will appear under more than one MOA label "
        "if they were tested against multiple target classes — resolve "
        "these conflicts (e.g. keep the most potent hit, or drop "
        "ambiguous compounds) before training."
    )


if __name__ == "__main__":
    main()
