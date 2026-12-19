#!/usr/bin/env python3
"""
Evidence line 1 - direct five-class MOA prediction, no abstention.

Uses the single multiclass model from Direct_MOA_Classifier rather than the
sequential cascade, and always returns the most likely of the five classes.
There is no Misc call and no rejection layer: the purpose is hypothesis
generation, so every compound gets a ranked mechanism hypothesis and the
confidence in it is reported rather than used to suppress it.

What replaces the rejection layer is measurement. For every compound the script
reports:

  * the full probability vector over the five classes, ranked, so a flat
    profile is visible as a flat profile;
  * the margin between the first and second class, which is what distinguishes
    a preference from a tie;
  * the normalised entropy of the distribution, 0 for a confident call and 1 for
    a uniform one;
  * the runner-up class, which is the second hypothesis worth carrying forward;
  * the applicability domain: maximum Tanimoto to the training set, the nearest
    training compound and its label, and the training set's own fifth-percentile
    nearest-neighbour similarity as the reference;
  * three reproducibility checks, because a call with a margin of 0.1 over five
    classes is close enough to be moved by things that are not chemistry. The
    script compares the scikit-learn version the forest was fitted under with the
    one running now and refuses to be quiet about a mismatch; it re-featurises
    each compound from randomised atom orderings; and it nudges every descriptor
    by one part in a million million to see whether the compound is sitting on a
    split threshold. A call that does not survive these is not a property of the
    molecule;
  * the precision of the predicted class on the held-out test set, with a Wilson
    95 % interval, so the label carries its own track record. A class predicted
    only ten times in testing has a wide interval however high its point
    estimate, and that belongs next to the prediction.

Nothing is filtered out. `hypothesis_rank` orders the compounds by how much the
evidence behind their call is worth, which is the ordering in which to spend
docking and assay effort.

Usage
-----
python 10_moa_predict.py \
    --model     $MOA/models/moa_baseline_rf.joblib \
    --confusion $MOA/results/confusion_matrix.csv \
    --compounds config/compounds_active_spn.csv \
    --outdir    results/line1_moa_classifier
"""
import argparse
import csv
import math
import os
import sys

import joblib
import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import AllChem, Descriptors

RDLogger.DisableLog("rdApp.*")


def wilson(k, n, z=1.959963985):
    if n == 0:
        return float("nan"), float("nan")
    p = k / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (c - h) / d, (c + h) / d


def class_precision(path):
    """Precision per predicted class, with a Wilson interval, from a confusion
    matrix written with true classes as rows and predicted as columns."""
    if not path or not os.path.exists(path):
        return {}
    rows = list(csv.reader(open(path)))
    classes = rows[0][1:]
    cm = {r[0]: {c: float(v) for c, v in zip(classes, r[1:])} for r in rows[1:]}
    out = {}
    for c in classes:
        n = sum(cm[t][c] for t in classes)
        k = cm[c][c] if c in cm else 0
        lo, hi = wilson(k, n)
        out[c] = {"n_calls": int(n), "precision": (k / n) if n else float("nan"),
                  "lo": lo, "hi": hi}
    return out


def descriptors(mol, descriptor_names, nd):
    funcs = {n: getattr(Descriptors, n) for n in descriptor_names}
    vals = [funcs[n](mol) for n in descriptor_names]
    return [round(v, nd) if nd is not None else v for v in vals]


def featurize(smiles_list, fp_radius, fp_bits, descriptor_names, nd=6):
    arrs, descs, raw, keep = [], [], [], []
    for i, smi in enumerate(smiles_list):
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            print(f"  ! unparseable SMILES at row {i}: {smi}", file=sys.stderr)
            continue
        fp = AllChem.GetMorganFingerprintAsBitVect(mol, fp_radius, nBits=fp_bits)
        a = np.zeros((fp_bits,), dtype=int)
        DataStructs.ConvertToNumpyArray(fp, a)
        arrs.append(a)
        descs.append(descriptors(mol, descriptor_names, nd))
        raw.append(fp)
        keep.append(i)
    if not keep:
        raise SystemExit("no parseable structures")
    return np.hstack([np.array(arrs), np.array(descs)]), keep, raw


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--model", required=True, help="moa_baseline_rf.joblib bundle")
    ap.add_argument("--confusion", help="results/confusion_matrix.csv of the same model")
    ap.add_argument("--compounds", required=True)
    ap.add_argument("--outdir", default="results/line1_moa_classifier")
    ap.add_argument("--id-col", default="id")
    ap.add_argument("--smiles-col", default="smiles")
    ap.add_argument("--round-descriptors", type=int, default=6,
                    help="decimal places the descriptor block is rounded to before "
                         "prediction, so the call does not depend on how the SMILES was "
                         "written (default 6; pass -1 to disable)")
    ap.add_argument("--stability-reps", type=int, default=20,
                    help="randomised SMILES per compound for the reproducibility check "
                         "(default 20; 0 to skip)")
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()
    nd = None if args.round_descriptors < 0 else args.round_descriptors
    os.makedirs(args.outdir, exist_ok=True)

    # The forest is a pickle. Unpickling it under a different scikit-learn version
    # can change predicted probabilities; this is not hypothetical here, so the
    # check is loud and its result travels with the predictions. sklearn reports
    # the mismatch only as a warning at load time, so it is captured there: after
    # loading, the fitted version is no longer readable from the estimator.
    import re
    import warnings as _w

    import sklearn
    with _w.catch_warnings(record=True) as caught:
        _w.simplefilter("always")
        bundle = joblib.load(args.model)
    clf = bundle["model"]

    run_version = sklearn.__version__
    fit_version = bundle.get("sklearn_version")
    if not fit_version:
        for rec in caught:
            m = re.search(r"from version (\S+) when using version", str(rec.message))
            if m:
                fit_version = m.group(1)
                break
    fit_version = fit_version or run_version
    version_ok = (fit_version == run_version)
    if not version_ok:
        print("=" * 72, file=sys.stderr)
        print(f"WARNING: the model was fitted under scikit-learn {fit_version} and you are "
              f"running {run_version}.", file=sys.stderr)
        print("Predicted probabilities can differ between versions, and a call with a small "
              "margin can flip.", file=sys.stderr)
        print(f"Re-run in an environment with scikit-learn=={fit_version} before quoting "
              "anything from this file.", file=sys.stderr)
        print("=" * 72, file=sys.stderr)
    le = bundle["label_encoder"]
    train_fps = bundle["train_fingerprints"]
    train_ids = bundle["train_chembl_ids"]
    train_labels = bundle["train_labels"]
    classes = list(le.classes_)

    prec = class_precision(args.confusion)

    df = pd.read_csv(args.compounds)
    for col in (args.id_col, args.smiles_col):
        if col not in df.columns:
            raise SystemExit(f"--compounds is missing column '{col}'")

    X, keep, q_fps = featurize(df[args.smiles_col].tolist(),
                               bundle["fp_radius"], bundle["fp_bits"],
                               bundle["descriptor_names"], nd)
    df = df.iloc[keep].reset_index(drop=True)

    probs = clf.predict_proba(X)
    order = np.argsort(-probs, axis=1)
    top1 = probs[np.arange(len(probs)), order[:, 0]]
    top2 = probs[np.arange(len(probs)), order[:, 1]]
    pred = [classes[i] for i in order[:, 0]]
    runner = [classes[i] for i in order[:, 1]]

    k = probs.shape[1]
    with np.errstate(divide="ignore", invalid="ignore"):
        ent = -np.nansum(np.where(probs > 0, probs * np.log(probs), 0.0), axis=1) / math.log(k)

    # the training set's own fifth-percentile nearest-neighbour similarity
    nn_self = []
    for i, fp in enumerate(train_fps):
        sims = np.array(DataStructs.BulkTanimotoSimilarity(fp, train_fps))
        sims[i] = -1.0
        nn_self.append(sims.max())
    ref = float(np.percentile(nn_self, 5))

    max_sim, nn_id, nn_lab = [], [], []
    for fp in q_fps:
        sims = np.array(DataStructs.BulkTanimotoSimilarity(fp, train_fps))
        j = int(sims.argmax())
        max_sim.append(float(sims[j]))
        nn_id.append(train_ids[j])
        nn_lab.append(train_labels[j])
    max_sim = np.array(max_sim)

    out = pd.DataFrame({
        "id": df[args.id_col],
        "smiles": df[args.smiles_col],
        "predicted_moa": pred,
        "top_probability": np.round(top1, 4),
        "runner_up_moa": runner,
        "runner_up_probability": np.round(top2, 4),
        "margin": np.round(top1 - top2, 4),
        "normalised_entropy": np.round(ent, 4),
    })
    if "mic_uM" in df.columns:
        out.insert(2, "mic_uM", df["mic_uM"].values)
    for i, c in enumerate(classes):
        out[f"P_{c}"] = np.round(probs[:, i], 4)

    out["ad_max_tanimoto_to_train"] = np.round(max_sim, 4)
    out["ad_reference_5th_pct"] = round(ref, 4)
    out["in_training_domain"] = out["ad_max_tanimoto_to_train"] >= ref
    out["nearest_train_id"] = nn_id
    out["nearest_train_label"] = nn_lab
    out["nearest_neighbour_agrees"] = [a == b for a, b in zip(pred, nn_lab)]

    # ---- reproducibility across SMILES spellings ---------------------------
    stab_frac, stab_n, stab_modal = [], [], []
    if args.stability_reps > 0:
        rng = np.random.RandomState(args.seed)
        for smi in df[args.smiles_col]:
            mol = Chem.MolFromSmiles(smi)
            tops = []
            for _ in range(args.stability_reps):
                order = list(rng.permutation(mol.GetNumAtoms()))
                alt = Chem.MolToSmiles(Chem.RenumberAtoms(mol, [int(i) for i in order]),
                                       canonical=False)
                m2 = Chem.MolFromSmiles(alt)
                if m2 is None:
                    continue
                fp = AllChem.GetMorganFingerprintAsBitVect(m2, bundle["fp_radius"],
                                                           nBits=bundle["fp_bits"])
                a = np.zeros((bundle["fp_bits"],), dtype=int)
                DataStructs.ConvertToNumpyArray(fp, a)
                # deliberately unrounded: this measures the raw sensitivity
                xv = np.hstack([a, descriptors(m2, bundle["descriptor_names"], None)])
                p = clf.predict_proba(xv.reshape(1, -1))[0]
                tops.append(classes[int(np.argmax(p))])
            if tops:
                modal = max(set(tops), key=tops.count)
                stab_frac.append(round(tops.count(modal) / len(tops), 3))
                stab_n.append(len(set(tops)))
                stab_modal.append(modal)
            else:
                stab_frac.append(float("nan"))
                stab_n.append(0)
                stab_modal.append("")
        # a sharper, deterministic version of the same question: does the call sit on
        # a split threshold? Perturb each descriptor by one part in 1e12, up and down.
        knife, knife_cols = [], []
        nfp = bundle["fp_bits"]
        for row, called in zip(X, out["predicted_moa"] if "predicted_moa" in out else pred):
            flips = []
            for j, dname in enumerate(bundle["descriptor_names"]):
                for sign in (+1.0, -1.0):
                    v = row.copy()
                    base = v[nfp + j]
                    v[nfp + j] = base * (1.0 + sign * 1e-12) if base != 0 else sign * 1e-12
                    p2 = clf.predict_proba(v.reshape(1, -1))[0]
                    if classes[int(np.argmax(p2))] != called:
                        flips.append(dname)
                        break
            knife.append(len(flips) > 0)
            knife_cols.append(";".join(sorted(set(flips))))
        out["on_split_threshold"] = knife
        out["knife_edge_descriptors"] = knife_cols

        out["stability_modal_class"] = stab_modal
        out["stability_modal_fraction"] = stab_frac
        out["stability_n_distinct_top_classes"] = stab_n
        out["call_is_reproducible"] = [
            (f == 1.0) and (m == p) and (not k)
            for f, m, p, k in zip(stab_frac, stab_modal, out["predicted_moa"], knife)]

    out["sklearn_version_at_fit"] = fit_version
    out["sklearn_version_at_run"] = run_version
    out["sklearn_version_match"] = version_ok
    out["class_test_calls"] = [prec.get(c, {}).get("n_calls", "") for c in pred]
    out["class_test_precision"] = [round(prec[c]["precision"], 4) if c in prec else ""
                                   for c in pred]
    out["class_precision_ci95"] = [f"[{prec[c]['lo']:.3f}, {prec[c]['hi']:.3f}]"
                                   if c in prec else "" for c in pred]

    # ordering, not gating: nothing is suppressed, the list is simply sorted
    score = (out["margin"].to_numpy()
             + (out["ad_max_tanimoto_to_train"].to_numpy() - ref)
             + np.where(out["nearest_neighbour_agrees"].to_numpy(), 0.10, 0.0))
    out["hypothesis_rank"] = (-score).argsort().argsort() + 1
    out = out.sort_values("hypothesis_rank").reset_index(drop=True)

    path = os.path.join(args.outdir, "moa_classifier_predictions.csv")
    out.to_csv(path, index=False)

    with open(os.path.join(args.outdir, "moa_classifier_notes.md"), "w") as fh:
        fh.write("# Direct MOA prediction\n\n")
        if not version_ok:
            fh.write(f"> **Version mismatch.** The forest was fitted under scikit-learn "
                     f"{fit_version} and these predictions were produced under "
                     f"{run_version}. Unpickling across versions can change predicted "
                     f"probabilities, and a call with a small margin can flip. Re-run "
                     f"under scikit-learn=={fit_version} before quoting any of this.\n\n")
        fh.write("Every compound is assigned the most likely of the five classes. "
                 "No compound is rejected and no Misc class is emitted: the purpose is "
                 "hypothesis generation, so the confidence in each call is reported "
                 "beside it rather than used to suppress it.\n\n")
        fh.write(f"Training set: {len(train_fps)} compounds. Fifth-percentile "
                 f"nearest-neighbour similarity within the training set: {ref:.4f}. "
                 f"A compound below that is outside the region the model was fitted on, "
                 f"and its call is an extrapolation. It is still reported.\n\n")
        fh.write("| rank | id | predicted MOA | P | margin | runner-up | norm. entropy "
                 "| max Tanimoto | in domain | NN agrees | class precision |\n")
        fh.write("|---|---|---|---|---|---|---|---|---|---|---|\n")
        for _, r in out.iterrows():
            fh.write(f"| {r['hypothesis_rank']} | {r['id']} | {r['predicted_moa']} | "
                     f"{r['top_probability']:.3f} | {r['margin']:.3f} | "
                     f"{r['runner_up_moa']} ({r['runner_up_probability']:.3f}) | "
                     f"{r['normalised_entropy']:.3f} | "
                     f"{r['ad_max_tanimoto_to_train']:.3f} | "
                     f"{'yes' if r['in_training_domain'] else 'no'} | "
                     f"{'yes' if r['nearest_neighbour_agrees'] else 'no'} | "
                     f"{r['class_test_precision']} {r['class_precision_ci95']} |\n")
        if prec:
            fh.write("\n## What each label is worth\n\n")
            fh.write("Precision of each class on the held-out test set, with a Wilson "
                     "95 % interval. A class called only a handful of times in testing "
                     "has a wide interval whatever its point estimate.\n\n")
            fh.write("| predicted class | test calls | precision | 95 % CI |\n|---|---|---|---|\n")
            for c, d in sorted(prec.items(), key=lambda kv: -kv[1]["n_calls"]):
                fh.write(f"| {c} | {d['n_calls']} | {d['precision']:.3f} | "
                         f"[{d['lo']:.3f}, {d['hi']:.3f}] |\n")
        fh.write("\n## Reading the numbers\n\n")
        fh.write("- **margin** separates a preference from a tie. With five classes the "
                 "uniform probability is 0.20, so a top probability near 0.2 to 0.3 with a "
                 "margin below about 0.05 is a tie dressed as a prediction.\n")
        fh.write("- **normalised entropy** is 0 for a one-class distribution and 1 for a "
                 "uniform one.\n")
        fh.write("- **nearest_neighbour_agrees** is an independent check: it asks whether "
                 "the single closest training compound carries the predicted label. "
                 "Agreement does not make the call right, but disagreement at high "
                 "similarity is a reason to prefer the runner-up.\n")
        if "stability_modal_fraction" in out.columns:
            fh.write("- **stability_modal_fraction** is the share of randomised SMILES "
                     "spellings of the same molecule that give the same top class, with the "
                     "descriptor rounding switched off. Anything below 1.0 means the call "
                     "changes with how the structure was written, which is a property of "
                     "the model's split thresholds and not of the compound. "
                     "**on_split_threshold** asks the same question directly: each "
                     "descriptor is nudged by one part in a million million, up and down, "
                     "and the column is true if any nudge changes the top class. "
                     "**knife_edge_descriptors** names the descriptors on which that "
                     "happens. "
                     "**call_is_reproducible** is true only when every spelling agrees "
                     "*and* agrees with the reported call; a compound whose spellings "
                     "agree with each other but not with the reported call sits on a split "
                     "threshold and has no stable class. Predictions "
                     "reported above use rounded descriptors, so they are at least "
                     "deterministic; rounding fixes reproducibility, not confidence.\n")
        fh.write("- **hypothesis_rank** orders compounds by margin, by how far inside the "
                 "domain they sit, and by nearest-neighbour agreement. It orders effort; "
                 "it does not gate anything.\n")

    pd.set_option("display.width", 220)
    print(f"wrote {path}\n")
    print(out[["hypothesis_rank", "id", "predicted_moa", "top_probability", "margin",
               "runner_up_moa", "ad_max_tanimoto_to_train", "in_training_domain",
               "nearest_neighbour_agrees"]].to_string(index=False))


if __name__ == "__main__":
    main()
