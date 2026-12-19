"""
Flag duplicate / near-duplicate compounds in the MOA-labeled dataset using
Tanimoto similarity on Morgan fingerprints, at three thresholds:

  - 1.0        exact structural duplicates (same molecule, possibly under
               different ChEMBL IDs due to salt forms / re-registration)
  - 0.8 - 1.0  near-duplicates / close analogs
  - 0.7 - 0.8  structurally related compounds

Why this matters for MOA cleaning specifically:
  - Duplicates or near-duplicates that carry DIFFERENT moa_labels are label
    conflicts -- almost always because the same/similar compound showed up
    as a hit against more than one target class (promiscuity, assay noise,
    or a genuinely multi-target compound). These need manual resolution
    before training.
  - Duplicates/near-duplicates that carry the SAME moa_label are redundant
    but not wrong -- important context for later, when you do scaffold-
    based train/test splitting: near-duplicates must land on the same side
    of the split, or you'll leak information and overestimate accuracy.

Usage:
    python 02_tanimoto_flag_conflicts.py
"""

import os
import csv
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem, DataStructs
from rdkit.Chem.SaltRemover import SaltRemover
from rdkit import RDLogger

RDLogger.DisableLog("rdApp.*")  # silence RDKit's sanitize warnings

IN_PATH = "data/raw/chembl_moa_labeled.csv"
OUT_DIR = "data/processed"
FLAGGED_PAIRS_PATH = os.path.join(OUT_DIR, "tanimoto_flagged_pairs.csv")
ID_LEVEL_CONFLICTS_PATH = os.path.join(OUT_DIR, "id_level_label_conflicts.csv")

LOWEST_THRESHOLD = 0.7  # anything below this is never written out
FP_RADIUS = 2
FP_BITS = 2048

_salt_remover = SaltRemover()


def tier_for_similarity(sim):
    if sim >= 1.0:
        return "exact_duplicate"
    elif sim >= 0.85:
        return "near_duplicate"
    elif sim >= 0.7:
        return "similar"
    return None


def canonicalize(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    try:
        mol = _salt_remover.StripMol(mol, dontRemoveEverything=True)
    except Exception:
        pass
    return Chem.MolToSmiles(mol)


def main():
    os.makedirs(OUT_DIR, exist_ok=True)

    df = pd.read_csv(IN_PATH)
    print(f"Loaded {len(df)} rows from {IN_PATH}")
    df["pchembl_value"] = pd.to_numeric(df["pchembl_value"], errors="coerce")

    # --- Step 1: ID-level conflicts -------------------------------------
    # Same ChEMBL ID appearing with more than one moa_label -- a direct
    # conflict, no similarity computation needed.
    id_labels = df.groupby("chembl_id")["moa_label"].nunique()
    conflicted_ids = id_labels[id_labels > 1].index.tolist()
    print(f"\n{len(conflicted_ids)} compound IDs already have conflicting "
          f"MOA labels across their activity records (same molecule, hit "
          f"multiple target classes).")

    if conflicted_ids:
        id_conflicts = df[df["chembl_id"].isin(conflicted_ids)][
            ["chembl_id", "smiles", "moa_label", "matched_target_name",
             "target_organism", "pchembl_value"]
        ].sort_values("chembl_id")
        id_conflicts.to_csv(ID_LEVEL_CONFLICTS_PATH, index=False)
        print(f"Wrote ID-level conflicts to {ID_LEVEL_CONFLICTS_PATH}")

    # --- Step 2: collapse to one row per unique compound ID -------------
    # Keep the most potent record per chembl_id as representative.
    df_sorted = df.sort_values("pchembl_value", ascending=False)
    per_id = df_sorted.drop_duplicates(subset="chembl_id", keep="first").copy()

    print(f"\nCanonicalizing {len(per_id)} unique compound IDs...")
    per_id["canonical_smiles"] = per_id["smiles"].apply(canonicalize)
    n_invalid = per_id["canonical_smiles"].isna().sum()
    if n_invalid:
        print(f"  dropping {n_invalid} rows with unparseable SMILES")
    per_id = per_id.dropna(subset=["canonical_smiles"]).reset_index(drop=True)

    # --- Step 3: fingerprints --------------------------------------------
    print(f"\nComputing Morgan fingerprints (radius={FP_RADIUS}, "
          f"bits={FP_BITS})...")
    mols = [Chem.MolFromSmiles(s) for s in per_id["canonical_smiles"]]
    fps = [AllChem.GetMorganFingerprintAsBitVect(m, FP_RADIUS, nBits=FP_BITS)
           for m in mols]

    ids = per_id["chembl_id"].tolist()
    smiles_list = per_id["canonical_smiles"].tolist()
    labels = per_id["moa_label"].tolist()

    n = len(fps)
    total_pairs = n * (n - 1) // 2
    print(f"\nComputing pairwise Tanimoto similarity for {n} compounds "
          f"({total_pairs:,} pairs)... this may take a few minutes.")

    # --- Step 4: pairwise similarity, filtered and streamed to disk -----
    n_flagged = {"exact_duplicate": 0, "near_duplicate": 0, "similar": 0}
    n_conflicts = {"exact_duplicate": 0, "near_duplicate": 0, "similar": 0}

    with open(FLAGGED_PAIRS_PATH, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow([
            "chembl_id_1", "chembl_id_2", "tanimoto", "tier",
            "moa_label_1", "moa_label_2", "label_conflict",
            "smiles_1", "smiles_2",
        ])

        for i in range(n):
            if i % 500 == 0:
                print(f"  {i}/{n}")
            sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps[i + 1:])
            for j_offset, sim in enumerate(sims):
                if sim < LOWEST_THRESHOLD:
                    continue
                j = i + 1 + j_offset
                tier = tier_for_similarity(sim)
                conflict = labels[i] != labels[j]
                n_flagged[tier] += 1
                if conflict:
                    n_conflicts[tier] += 1
                writer.writerow([
                    ids[i], ids[j], round(sim, 4), tier,
                    labels[i], labels[j], conflict,
                    smiles_list[i], smiles_list[j],
                ])

    print(f"\nWrote flagged pairs to {FLAGGED_PAIRS_PATH}")
    print("\nSummary:")
    for tier in ["exact_duplicate", "near_duplicate", "similar"]:
        total = n_flagged[tier]
        conf = n_conflicts[tier]
        if total:
            pct = conf / total * 100
            print(f"  {tier:16s}: {total:6d} pairs, {conf:5d} with "
                  f"conflicting MOA labels ({pct:.1f}%)")
        else:
            print(f"  {tier:16s}: 0 pairs")

    print(
        "\nSuggested next steps:\n"
        "  1. Review id_level_label_conflicts.csv first -- same molecule, "
        "contradictory labels, highest priority.\n"
        "  2. Review exact_duplicate pairs with label_conflict=True in "
        "tanimoto_flagged_pairs.csv -- same molecule under different IDs, "
        "same fix needed.\n"
        "  3. For near_duplicate / similar pairs with label_conflict=True, "
        "spot-check a sample -- these may be genuinely multi-target "
        "compounds worth a separate 'multi_target' label rather than "
        "forcing them into one class.\n"
        "  4. Keep the full flagged-pairs file for later: when you build "
        "scaffold/cluster splits for train/test, make sure near-duplicate "
        "pairs always land in the same split, or you'll leak signal "
        "between train and test."
    )


if __name__ == "__main__":
    main()
