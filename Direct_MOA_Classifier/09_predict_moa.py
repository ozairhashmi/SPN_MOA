"""
Run the saved MOA baseline model on new compounds, from either:
  - a .smi file  (one compound per line: "SMILES [optional name]")
  - an .sdf file (structures, optionally with a title/_Name per record)

Adds a sixth output option, "misc", for compounds the model shouldn't be
trusted to classify into any of the five trained MOA classes. There's no
way to *train* a class for "doesn't look like anything I've seen" -- there
are no labeled examples of that by definition -- so this is implemented as
a rejection layer on top of the 5-class classifier instead, using two
signals:

  1. Applicability domain: max Tanimoto similarity to the single nearest
     compound in the training set. Low similarity means the model has
     nothing structurally close to base a prediction on.
  2. Classifier confidence: the top class's predicted probability. Low
     confidence means the model itself isn't sure, even if the compound
     is structurally within known territory (e.g. it sits ambiguously
     between two classes).

A compound is called "misc" if EITHER signal is weak. Both raw signals are
included in the output so you can see exactly why something got flagged,
rather than trusting an opaque yes/no.

Usage:
    python 09_predict_moa.py --input candidates.smi
    python 09_predict_moa.py --input candidates.sdf --output results/my_run.csv
    python 09_predict_moa.py --input examples/sample_compounds.smi
    python 09_predict_moa.py --input candidates.smi --similarity-threshold 0.25 --confidence-threshold 0.5
"""

import argparse
import os
import numpy as np
import pandas as pd
import joblib
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import AllChem, Descriptors

RDLogger.DisableLog("rdApp.*")

MODEL_PATH = "models/moa_baseline_rf.joblib"
DEFAULT_OUTPUT = "results/new_compound_predictions.csv"

# Defaults -- see the applicability-domain diagnostic printed by
# 07_train_baseline_model.py for a data-driven reference range before
# trusting these blindly. Override with --similarity-threshold /
# --confidence-threshold.
DEFAULT_SIMILARITY_THRESHOLD = 0.3
DEFAULT_CONFIDENCE_THRESHOLD = 0.5

MISC_LABEL = "misc"


def load_smi(path):
    """Read a .smi file: one compound per line, whitespace-separated
    'SMILES [name]'. The name column is optional."""
    records = []
    with open(path) as f:
        for i, line in enumerate(f):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            smiles = parts[0]
            name = parts[1] if len(parts) > 1 else f"compound_{i + 1}"
            records.append((name, smiles))
    return records


def load_sdf(path):
    """Read an .sdf file, one compound per record. Uses each molecule's
    title (_Name property) if present and non-empty, else a generated ID."""
    records = []
    suppl = Chem.SDMolSupplier(path)
    for i, mol in enumerate(suppl):
        if mol is None:
            print(f"  skipping unreadable record {i + 1} in {path}")
            continue
        name = (
            mol.GetProp("_Name")
            if mol.HasProp("_Name") and mol.GetProp("_Name")
            else f"compound_{i + 1}"
        )
        smiles = Chem.MolToSmiles(mol)
        records.append((name, smiles))
    return records


def load_compounds(path):
    ext = os.path.splitext(path)[1].lower()
    if ext == ".smi":
        return load_smi(path)
    elif ext == ".sdf":
        return load_sdf(path)
    else:
        raise ValueError(f"Unsupported input format '{ext}' -- expected .smi or .sdf")


def featurize(smiles_list, fp_radius, fp_bits, descriptor_names):
    """Returns (X, valid_idx, fps) -- fps are the raw RDKit fingerprints,
    needed separately for the applicability-domain similarity check."""
    descriptor_funcs = {name: getattr(Descriptors, name) for name in descriptor_names}
    raw_fps, fp_arrs, descs, valid_idx = [], [], [], []
    for i, smi in enumerate(smiles_list):
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            print(f"  skipping unparseable SMILES: {smi}")
            continue
        fp = AllChem.GetMorganFingerprintAsBitVect(mol, fp_radius, nBits=fp_bits)
        fp_arr = np.zeros((fp_bits,), dtype=int)
        DataStructs.ConvertToNumpyArray(fp, fp_arr)
        desc_vals = [descriptor_funcs[name](mol) for name in descriptor_names]
        raw_fps.append(fp)
        fp_arrs.append(fp_arr)
        descs.append(desc_vals)
        valid_idx.append(i)
    X = np.hstack([np.array(fp_arrs), np.array(descs)])
    return X, valid_idx, raw_fps


def nearest_train_neighbor(fp, train_fps, train_ids, train_smiles, train_labels):
    """Max Tanimoto similarity to the training set, plus which training
    compound it is -- useful context for interpreting a 'misc' call."""
    sims = DataStructs.BulkTanimotoSimilarity(fp, train_fps)
    best_i = int(np.argmax(sims))
    return sims[best_i], train_ids[best_i], train_smiles[best_i], train_labels[best_i]


def main():
    parser = argparse.ArgumentParser(
        description="Predict MOA class for new compounds from a .smi or .sdf "
                     "file, with a 'misc' catch-all for compounds outside the "
                     "model's applicability domain or low classifier confidence."
    )
    parser.add_argument("--input", required=True, help="Path to a .smi or .sdf file")
    parser.add_argument("--model", default=MODEL_PATH, help="Path to the saved model bundle")
    parser.add_argument("--output", default=DEFAULT_OUTPUT, help="Where to write predictions CSV")
    parser.add_argument(
        "--similarity-threshold", type=float, default=DEFAULT_SIMILARITY_THRESHOLD,
        help=f"Below this max-Tanimoto-to-training-set, call it 'misc' "
             f"(default {DEFAULT_SIMILARITY_THRESHOLD})"
    )
    parser.add_argument(
        "--confidence-threshold", type=float, default=DEFAULT_CONFIDENCE_THRESHOLD,
        help=f"Below this top-class probability, call it 'misc' "
             f"(default {DEFAULT_CONFIDENCE_THRESHOLD})"
    )
    args = parser.parse_args()

    print(f"Loading model from {args.model}...")
    bundle = joblib.load(args.model)
    clf = bundle["model"]
    le = bundle["label_encoder"]
    train_fps = bundle["train_fingerprints"]
    train_ids = bundle["train_chembl_ids"]
    train_smiles_ref = bundle["train_smiles"]
    train_labels = bundle["train_labels"]

    ad_ref = bundle.get("applicability_domain_reference")
    if ad_ref:
        print(
            f"Applicability-domain reference from training (nearest-neighbor "
            f"similarity range where held-out test compounds were still "
            f"classified correctly): p25={ad_ref['p25']:.2f}  "
            f"median={ad_ref['median']:.2f}  p75={ad_ref['p75']:.2f}"
        )
    print(
        f"Using similarity-threshold={args.similarity_threshold}, "
        f"confidence-threshold={args.confidence_threshold} -- a compound is "
        f"called '{MISC_LABEL}' if EITHER falls below its threshold."
    )

    print(f"\nReading compounds from {args.input}...")
    records = load_compounds(args.input)
    names = [r[0] for r in records]
    smiles_list = [r[1] for r in records]
    print(f"  loaded {len(records)} compounds")

    X, valid_idx, query_fps = featurize(
        smiles_list, bundle["fp_radius"], bundle["fp_bits"], bundle["descriptor_names"]
    )
    if len(valid_idx) < len(records):
        print(f"  dropped {len(records) - len(valid_idx)} compounds with "
              f"unparseable structures")

    probs = clf.predict_proba(X)
    preds = clf.predict(X)
    pred_labels = le.inverse_transform(preds)
    max_proba = probs.max(axis=1)

    max_sim, nn_id, nn_smiles, nn_label = [], [], [], []
    for fp in query_fps:
        sim, cid, smi, lbl = nearest_train_neighbor(
            fp, train_fps, train_ids, train_smiles_ref, train_labels
        )
        max_sim.append(sim)
        nn_id.append(cid)
        nn_smiles.append(smi)
        nn_label.append(lbl)
    max_sim = np.array(max_sim)

    is_misc = (max_sim < args.similarity_threshold) | (max_proba < args.confidence_threshold)
    final_call = np.where(is_misc, MISC_LABEL, pred_labels)

    results = pd.DataFrame(probs, columns=le.classes_)
    results.insert(0, "name", [names[i] for i in valid_idx])
    results.insert(1, "smiles", [smiles_list[i] for i in valid_idx])
    results.insert(2, "final_call", final_call)
    results.insert(3, "top_predicted_class", pred_labels)  # raw classifier pick, pre-misc-filter
    results.insert(4, "max_proba", np.round(max_proba, 3))
    results.insert(5, "max_train_similarity", np.round(max_sim, 3))
    results.insert(6, "nearest_train_neighbor_id", nn_id)
    results.insert(7, "nearest_train_neighbor_label", nn_label)

    out_dir = os.path.dirname(args.output)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    results.to_csv(args.output, index=False)

    pd.set_option("display.width", 200)
    print(f"\nPredictions:\n"
          f"{results[['name', 'final_call', 'top_predicted_class', 'max_proba', 'max_train_similarity']].to_string(index=False)}")

    print("\nfinal_call distribution:")
    print(results["final_call"].value_counts().to_string())

    print(f"\nSaved full predictions (incl. per-class probabilities and "
          f"nearest-neighbor detail) to {args.output}")


if __name__ == "__main__":
    main()
