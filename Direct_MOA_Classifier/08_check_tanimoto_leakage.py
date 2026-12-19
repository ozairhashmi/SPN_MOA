import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
from rdkit.DataStructs import BulkTanimotoSimilarity

RDLogger.DisableLog("rdApp.*")

TRAIN_PATH = "data/processed/moa_train.csv"
TEST_PATH = "data/processed/moa_test.csv"
OUTPUT_PATH = "data/cascade_results/tanimoto_leakage_distribution.png"


def load_bitvect_fps(smiles_list):
    fps = []
    for smi in smiles_list:
        mol = Chem.MolFromSmiles(smi)
        if mol is not None:
            # Keep as ExplicitBitVect for BulkTanimotoSimilarity
            fp = AllChem.GetMorganFingerprintAsBitVect(mol, radius=2, nBits=1024)
            fps.append(fp)
    return fps


def main():
    if not os.path.exists(TRAIN_PATH) or not os.path.exists(TEST_PATH):
        raise FileNotFoundError(f"Ensure {TRAIN_PATH} and {TEST_PATH} exist.")

    train_df = pd.read_csv(TRAIN_PATH)
    test_df = pd.read_csv(TEST_PATH)

    print(f"Loading compounds... (Train: {len(train_df)}, Test: {len(test_df)})")
    train_fps = load_bitvect_fps(train_df["smiles"].tolist())
    test_fps = load_bitvect_fps(test_df["smiles"].tolist())

    print("Calculating maximum Tanimoto similarity for each test compound against training pool...")
    max_sims = []
    for test_fp in test_fps:
        sims = BulkTanimotoSimilarity(test_fp, train_fps)
        max_sims.append(max(sims))

    max_sims = np.array(max_sims)

    # Calculate summary metrics
    mean_sim = np.mean(max_sims)
    median_sim = np.median(max_sims)
    pct_near_identical = np.mean(max_sims >= 0.85) * 100
    pct_highly_similar = np.mean(max_sims >= 0.70) * 100

    print("\n" + "="*45)
    print("      TANIMOTO LEAKAGE DIAGNOSTIC RESULTS     ")
    print("="*45)
    print(f"Mean Max Tanimoto Similarity:   {mean_sim:.3f}")
    print(f"Median Max Tanimoto Similarity: {median_sim:.3f}")
    print(f"Test compounds with >= 0.85 similarity to Train: {pct_near_identical:.1f}%")
    print(f"Test compounds with >= 0.70 similarity to Train: {pct_highly_similar:.1f}%")
    print("="*45)

    if mean_sim > 0.70 or pct_near_identical > 15:
        print("\n[!] HIGH LEAKAGE DETECTED: The test set contains close structural analogs of training compounds. Models are memorizing subgraphs rather than learning generalizable MOA features.")
    else:
        print("\n[✓] LOW LEAKAGE: Test set contains distinct chemical space.")

    # Plot distribution
    os.makedirs(os.path.dirname(OUTPUT_PATH), exist_ok=True)
    plt.figure(figsize=(8, 5))
    sns.histplot(max_sims, bins=30, kde=True, color="teal", edgecolor="black")
    plt.axvline(mean_sim, color="red", linestyle="--", linewidth=2, label=f"Mean ({mean_sim:.2f})")
    plt.axvline(0.85, color="orange", linestyle=":", linewidth=2, label="High Similarity Threshold (0.85)")
    plt.title("Distribution of Max Tanimoto Similarity (Test vs Train)", fontsize=12, weight="bold")
    plt.xlabel("Max Tanimoto Similarity", fontsize=10, weight="bold")
    plt.ylabel("Test Compound Count", fontsize=10, weight="bold")
    plt.legend()
    plt.tight_layout()
    plt.savefig(OUTPUT_PATH, dpi=300)
    print(f"\nDistribution plot saved to {OUTPUT_PATH}")


if __name__ == "__main__":
    main()
