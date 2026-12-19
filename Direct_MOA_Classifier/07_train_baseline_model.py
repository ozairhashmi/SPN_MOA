"""
Baseline MOA classifier: Morgan fingerprint + RDKit descriptor features,
random forest with class weighting.

Adds on top of the original baseline:
  - extra metrics: Matthews correlation coefficient, balanced accuracy,
    macro ROC-AUC (one-vs-rest)
  - saved model + label encoder + featurization config (models/), so it
    can be reloaded for inference on new compounds later
  - per-class and overall metrics saved as CSV (results/)
  - figures (figures/): confusion matrix heatmap, comparative per-class
    metrics bar chart, precision-recall curves (one-vs-rest)

Never trust plain accuracy on data this imbalanced -- a model that always
predicts folate_pathway_inhibitor would still look deceptively good on
accuracy alone. Macro F1 / balanced accuracy / MCC are all far less
fooled by class imbalance than plain accuracy is.

Usage:
    python 07_train_baseline_model.py
"""

import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import joblib
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import AllChem, Descriptors
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import (
    classification_report,
    confusion_matrix,
    f1_score,
    matthews_corrcoef,
    balanced_accuracy_score,
    roc_auc_score,
    precision_recall_curve,
    average_precision_score,
)
from sklearn.preprocessing import LabelEncoder, label_binarize

RDLogger.DisableLog("rdApp.*")

TRAIN_PATH = "data/processed/moa_train.csv"
TEST_PATH = "data/processed/moa_test.csv"

MODEL_DIR = "models"
RESULTS_DIR = "results"
FIGURES_DIR = "figures"

FP_RADIUS = 2
FP_BITS = 1024

DESCRIPTOR_NAMES = [
    "MolWt", "MolLogP", "TPSA", "NumHDonors", "NumHAcceptors",
    "NumRotatableBonds", "NumAromaticRings", "FractionCSP3", "RingCount",
]
DESCRIPTOR_FUNCS = {name: getattr(Descriptors, name) for name in DESCRIPTOR_NAMES}


def featurize(smiles_list):
    """Returns (X, valid_idx, fps) -- valid_idx maps rows of X back to
    positions in the original smiles_list (unparseable SMILES dropped);
    fps is the list of raw RDKit Morgan fingerprints, kept separately so
    they can be reused for nearest-neighbor similarity (applicability
    domain) checks without recomputing them later."""
    raw_fps, fp_arrs, descs, valid_idx = [], [], [], []
    for i, smi in enumerate(smiles_list):
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        fp = AllChem.GetMorganFingerprintAsBitVect(mol, FP_RADIUS, nBits=FP_BITS)
        fp_arr = np.zeros((FP_BITS,), dtype=int)
        DataStructs.ConvertToNumpyArray(fp, fp_arr)
        desc_vals = [DESCRIPTOR_FUNCS[name](mol) for name in DESCRIPTOR_NAMES]
        raw_fps.append(fp)
        fp_arrs.append(fp_arr)
        descs.append(desc_vals)
        valid_idx.append(i)
    X = np.hstack([np.array(fp_arrs), np.array(descs)])
    return X, valid_idx, raw_fps


def plot_confusion_matrix(cm, class_names, out_path):
    """Row-normalized (recall-style) confusion matrix: each row sums to 1,
    so a small class's diagonal cell is still visibly dark even though its
    raw counts are tiny next to a class like folate_pathway_inhibitor.
    Cell color is split by diagonal/off-diagonal -- correct predictions
    shade green (darker = more correct), errors shade red (darker = more
    confusion) -- while the annotated numbers stay raw counts, so you get
    both "how much" (color, proportion-based) and "how many" (text, actual
    counts) at once.
    """
    n = len(class_names)
    row_sums = cm.sum(axis=1, keepdims=True)
    cm_norm = np.divide(
        cm, row_sums, out=np.zeros_like(cm, dtype=float), where=row_sums != 0
    )

    diag_mask = ~np.eye(n, dtype=bool)   # hides off-diagonal -> diagonal-only heatmap
    offdiag_mask = np.eye(n, dtype=bool)  # hides diagonal -> off-diagonal-only heatmap

    fig, ax = plt.subplots(figsize=(9, 7))

    sns.heatmap(
        cm_norm, mask=diag_mask, annot=cm, fmt="d", cmap="Greens",
        vmin=0, vmax=1, cbar=False, linewidths=0.6, linecolor="white",
        xticklabels=class_names, yticklabels=class_names, ax=ax,
        annot_kws={"fontsize": 10},
    )
    sns.heatmap(
        cm_norm, mask=offdiag_mask, annot=cm, fmt="d", cmap="Reds",
        vmin=0, vmax=1, cbar=False, linewidths=0.6, linecolor="white",
        xticklabels=class_names, yticklabels=class_names, ax=ax,
        annot_kws={"fontsize": 10},
    )

    ax.set_xlabel("Predicted")
    ax.set_ylabel("True")
    ax.set_title(
        "Confusion Matrix\n"
        "(color = % of true class; numbers = raw counts; "
        "green = correct, red = confused)"
    )
    plt.xticks(rotation=45, ha="right")
    plt.yticks(rotation=0)
    plt.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def plot_comparative_metrics(per_class_df, overall_metrics, out_path):
    """Two-panel figure: per-class precision/recall/f1 on the left, and the
    overall imbalance-aware metrics (accuracy, macro F1, MCC, balanced
    accuracy, macro AUC) as a single bar group on the right, so both views
    live in one file."""
    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(15, 6), gridspec_kw={"width_ratios": [2.2, 1]}
    )

    # --- left panel: per-class metrics ---
    metrics = ["precision", "recall", "f1-score"]
    x = np.arange(len(per_class_df))
    width = 0.25
    for i, metric in enumerate(metrics):
        ax1.bar(x + i * width, per_class_df[metric], width, label=metric)
    ax1.set_xticks(x + width)
    ax1.set_xticklabels(per_class_df.index, rotation=30, ha="right")
    ax1.set_ylim(0, 1.05)
    ax1.set_ylabel("Score")
    ax1.set_title("Per-class Precision / Recall / F1")
    ax1.legend()

    # --- right panel: overall metrics ---
    overall_labels = ["Accuracy", "Macro F1", "MCC", "Balanced\nAccuracy", "Macro AUC\n(OvR)"]
    overall_values = [
        overall_metrics["accuracy"],
        overall_metrics["macro_f1"],
        overall_metrics["mcc"],
        overall_metrics["balanced_accuracy"],
        overall_metrics["macro_roc_auc_ovr"],
    ]
    bar_colors = ["#4C72B0" if v >= 0 else "#C44E52" for v in overall_values]
    bars = ax2.bar(overall_labels, overall_values, color=bar_colors)
    ax2.axhline(0, color="black", linewidth=0.8)
    lowest = min([0] + [v for v in overall_values if not np.isnan(v)])
    ax2.set_ylim(min(-0.05, lowest - 0.1), 1.05)
    ax2.set_ylabel("Score")
    ax2.set_title("Overall Metrics")
    for bar, v in zip(bars, overall_values):
        label_y = v + 0.02 if v >= 0 else v - 0.06
        ax2.text(bar.get_x() + bar.get_width() / 2, label_y, f"{v:.2f}",
                  ha="center", fontsize=9)
    plt.setp(ax2.get_xticklabels(), rotation=30, ha="right")

    plt.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def plot_pr_curves(y_test_bin, y_proba, class_names, out_path):
    fig, ax = plt.subplots(figsize=(8, 6))
    for i, cls in enumerate(class_names):
        if y_test_bin[:, i].sum() == 0:
            continue  # no positive examples for this class in the test set
        precision, recall, _ = precision_recall_curve(y_test_bin[:, i], y_proba[:, i])
        ap = average_precision_score(y_test_bin[:, i], y_proba[:, i])
        ax.plot(recall, precision, label=f"{cls} (AP={ap:.2f})")
    ax.set_xlabel("Recall")
    ax.set_ylabel("Precision")
    ax.set_title("Precision-Recall Curves (One-vs-Rest)")
    ax.legend(loc="best", fontsize=8)
    plt.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def main():
    for d in [MODEL_DIR, RESULTS_DIR, FIGURES_DIR]:
        os.makedirs(d, exist_ok=True)

    train_df = pd.read_csv(TRAIN_PATH)
    test_df = pd.read_csv(TEST_PATH)
    print(f"Train: {len(train_df)} compounds, Test: {len(test_df)} compounds")

    print("\nFeaturizing (Morgan fingerprints + RDKit descriptors)...")
    X_train, train_valid_idx, train_fps = featurize(train_df["smiles"].tolist())
    y_train_raw = train_df["moa_label"].values[train_valid_idx]

    X_test, test_valid_idx, test_fps = featurize(test_df["smiles"].tolist())
    y_test_raw = test_df["moa_label"].values[test_valid_idx]

    print(f"After featurization: {len(y_train_raw)} train, "
          f"{len(y_test_raw)} test (dropped unparseable SMILES, if any)")

    # --- Applicability-domain calibration reference -----------------------
    # For every (correctly cluster-separated) test compound, find its max
    # Tanimoto similarity to any training compound. This is the natural
    # reference range for picking a "misc" / novelty threshold at inference
    # time: it's the similarity level at which the model is still known to
    # generalize correctly on held-out data.
    print("\nComputing applicability-domain diagnostic (nearest-neighbor "
          "similarity of each test compound to the training set)...")
    test_max_sims = np.array([
        max(DataStructs.BulkTanimotoSimilarity(fp, train_fps)) if train_fps else 0.0
        for fp in test_fps
    ])
    ad_percentiles = {
        "min": float(test_max_sims.min()),
        "p25": float(np.percentile(test_max_sims, 25)),
        "median": float(np.median(test_max_sims)),
        "p75": float(np.percentile(test_max_sims, 75)),
        "max": float(test_max_sims.max()),
    }
    print(
        f"  min={ad_percentiles['min']:.2f}  p25={ad_percentiles['p25']:.2f}  "
        f"median={ad_percentiles['median']:.2f}  p75={ad_percentiles['p75']:.2f}  "
        f"max={ad_percentiles['max']:.2f}"
    )
    print(
        "  This is the range of nearest-neighbor similarity across compounds "
        "the model still handles correctly on held-out data -- use it as a "
        "reference point (not a hard rule) when setting the 'misc' similarity "
        "threshold in 09_predict_moa.py."
    )

    le = LabelEncoder()
    le.fit(np.concatenate([y_train_raw, y_test_raw]))
    y_train = le.transform(y_train_raw)
    y_test = le.transform(y_test_raw)
    class_names = le.classes_

    print("\nTraining random forest (class_weight='balanced')...")
    clf = RandomForestClassifier(
        n_estimators=500,
        class_weight="balanced",
        random_state=42,
        n_jobs=-1,
        oob_score=True,
    )
    clf.fit(X_train, y_train)

    print(
        f"Out-of-bag score: {clf.oob_score_:.3f}  "
        f"(estimated from training data alone, via samples each tree didn't "
        f"see -- a free generalization check. If this is close to test "
        f"accuracy, that's another point against overfitting/leakage; a "
        f"big gap between OOB and test score would be a red flag.)"
    )

    y_pred = clf.predict(X_test)
    y_proba = clf.predict_proba(X_test)

    # --- Metrics -----------------------------------------------------
    report_dict = classification_report(
        y_test, y_pred, target_names=class_names, zero_division=0, output_dict=True
    )
    accuracy = report_dict.pop("accuracy")  # scalar; pull out before building the DataFrame

    print("\nPer-class report:\n")
    print(classification_report(y_test, y_pred, target_names=class_names, zero_division=0))

    macro_f1 = f1_score(y_test, y_pred, average="macro")
    mcc = matthews_corrcoef(y_test, y_pred)
    bal_acc = balanced_accuracy_score(y_test, y_pred)

    # Multi-class AUC (one-vs-rest, macro-averaged). Guard against a class
    # having zero test examples, which would make its AUC undefined.
    y_test_bin = label_binarize(y_test, classes=range(len(class_names)))
    present_classes = np.where(y_test_bin.sum(axis=0) > 0)[0]
    if len(present_classes) >= 2:
        auc_macro = roc_auc_score(
            y_test_bin[:, present_classes], y_proba[:, present_classes],
            average="macro", multi_class="ovr",
        )
    else:
        auc_macro = float("nan")

    print(f"\nAccuracy (reference only, misleading on imbalanced data): {accuracy:.3f}")
    print(f"Macro F1:            {macro_f1:.3f}")
    print(f"Matthews corr coef:  {mcc:.3f}")
    print(f"Balanced accuracy:   {bal_acc:.3f}")
    print(f"Macro ROC-AUC (OvR): {auc_macro:.3f}")

    cm = confusion_matrix(y_test, y_pred)
    cm_df = pd.DataFrame(cm, index=class_names, columns=class_names)
    print("\nConfusion matrix (rows = true, cols = predicted):")
    print(cm_df.to_string())

    # --- Save results as CSV ---------------------------------------------
    per_class_df = pd.DataFrame(report_dict).T

    overall_metrics = {
        "accuracy": accuracy,
        "macro_f1": macro_f1,
        "mcc": mcc,
        "balanced_accuracy": bal_acc,
        "macro_roc_auc_ovr": auc_macro,
    }

    per_class_df.to_csv(os.path.join(RESULTS_DIR, "per_class_metrics.csv"))

    overall_df = pd.DataFrame([{**overall_metrics, "n_train": len(y_train), "n_test": len(y_test)}])
    overall_df.to_csv(os.path.join(RESULTS_DIR, "overall_metrics.csv"), index=False)
    cm_df.to_csv(os.path.join(RESULTS_DIR, "confusion_matrix.csv"))

    print(f"\nSaved metrics to {RESULTS_DIR}/ "
          f"(per_class_metrics.csv, overall_metrics.csv, confusion_matrix.csv)")

    # --- Figures -----------------------------------------------------------
    plot_confusion_matrix(cm, class_names, os.path.join(FIGURES_DIR, "confusion_matrix.png"))

    per_class_only = per_class_df.loc[list(class_names)]  # drop macro/weighted avg rows
    plot_comparative_metrics(
        per_class_only, overall_metrics, os.path.join(FIGURES_DIR, "comparative_metrics.png")
    )

    plot_pr_curves(y_test_bin, y_proba, class_names, os.path.join(FIGURES_DIR, "pr_curves.png"))

    print(f"Saved figures to {FIGURES_DIR}/ "
          f"(confusion_matrix.png, comparative_metrics.png, pr_curves.png)")

    # --- Feature importance --------------------------------------------
    feature_names = [f"fp_bit_{i}" for i in range(FP_BITS)] + DESCRIPTOR_NAMES
    importances = pd.Series(clf.feature_importances_, index=feature_names)
    top_features = importances.sort_values(ascending=False).head(15)
    print("\nTop 15 most important features:")
    print(top_features.to_string())
    top_features.to_csv(os.path.join(RESULTS_DIR, "top_feature_importances.csv"))

    # --- Save model ---------------------------------------------------------
    # Bundle the model with everything needed to featurize new compounds
    # the same way at inference time -- the label encoder, fingerprint
    # settings, and descriptor list all have to match exactly or
    # predictions will be silently wrong.
    model_bundle = {
        "model": clf,
        "label_encoder": le,
        "fp_radius": FP_RADIUS,
        "fp_bits": FP_BITS,
        "descriptor_names": DESCRIPTOR_NAMES,
        # Everything below supports the applicability-domain / "misc" check
        # in 09_predict_moa.py -- nearest-neighbor similarity to the
        # training set, plus enough metadata to report which known
        # compound a new one is closest to.
        "train_fingerprints": train_fps,
        "train_chembl_ids": list(train_df["chembl_id"].values[train_valid_idx]),
        "train_smiles": list(train_df["smiles"].values[train_valid_idx]),
        "train_labels": list(y_train_raw),
        "applicability_domain_reference": ad_percentiles,
    }
    model_path = os.path.join(MODEL_DIR, "moa_baseline_rf.joblib")
    joblib.dump(model_bundle, model_path)
    print(f"\nSaved model (+ label encoder + featurization config) to {model_path}")
    print("Reload with: joblib.load('models/moa_baseline_rf.joblib')")
    print("See 09_predict_moa.py for a full load-and-predict example, "
          "including the 'misc' applicability-domain check.")


if __name__ == "__main__":
    main()
