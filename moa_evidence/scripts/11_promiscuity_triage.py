#!/usr/bin/env python3
"""
Evidence line 0 - interference and promiscuity triage, run before any target is
nominated.

A target hypothesis is only worth generating for a compound whose activity is
plausibly target-mediated. Three of the five actives here carry chemotypes with
documented non-specific mechanisms, so this step records, per compound:

  * PAINS (families A, B and C), Brenk and NIH structural alerts, via RDKit's
    FilterCatalog;
  * explicit SMARTS for mechanisms that matter at the concentrations measured:
    bidentate metal chelation, Michael acceptors, nitroaromatics, quinones,
    hydrazone and thiosemicarbazone metal binders, catechols;
  * a colloidal-aggregation risk flag from cLogP and the absence of ionisable
    groups, the regime in which aggregation is most often seen;
  * ligand efficiency implied by the measured MIC, which for a weak MIC and a
    large molecule is the quantity that most often falsifies a target claim.

Nothing here proves a compound is an interference compound. It records which
alternative explanations have to be excluded experimentally before a docking or
similarity nomination can be promoted to a mechanism.

Usage
-----
python 11_promiscuity_triage.py --compounds ../config/compounds_active_spn.csv \
    --outdir ../results/line0_triage
"""
import argparse
import os

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams

RDLogger.DisableLog("rdApp.*")

# Mechanistic alerts, written out rather than taken from a catalogue so that the
# rationale for each is visible and can be argued with.
MECHANISM_SMARTS = {
    "michael_acceptor_enone": ("[CX3]=[CX3][CX3]=[OX1]",
                               "alpha,beta-unsaturated ketone; covalent thiol adduct formation"),
    "michael_acceptor_nitroalkene": ("[CX3]=[CX3][NX3+](=O)[O-]",
                                     "nitroalkene; covalent thiol adduct formation"),
    "nitroaromatic": ("[c][NX3+](=O)[O-]",
                      "nitroaromatic; nitroreductase activation and redox cycling"),
    "quinone": ("O=C1C=CC(=O)C=C1",
                "quinone; redox cycling and thiol arylation"),
    "catechol": ("c1cc(O)c(O)cc1",
                 "catechol; metal chelation and redox cycling"),
    "thiosemicarbazide": ("[NX3][NX3]C(=[SX1])[NX3]",
                          "thiosemicarbazide; N,S-bidentate transition-metal chelator"),
    "thiosemicarbazone": ("[CX3]=[NX2][NX3]C(=[SX1])[NX3]",
                          "thiosemicarbazone; N,S-bidentate transition-metal chelator"),
    "acylhydrazone": ("[CX3](=[OX1])[NX3][NX2]=[CX3]",
                      "acylhydrazone; O,N-bidentate chelator"),
    "beta_diketone_enol": ("[OX2H1][CX3]=[CX3][CX3]=[OX1]",
                           "beta-diketone enol; O,O-bidentate chelator"),
    "hydroxypyrazole": ("[OX2H1]c1[nX2][nX3]cc1",
                        "5-hydroxypyrazole; O,N chelation and tautomeric metal binding"),
    "bis_pyrazolone_methine": ("c1c(O)n(nc1C)-c1ccccc1",
                               "pyrazol-5-ol; the bis-pyrazolone chelating scaffold"),
    "rhodanine_like": ("O=C1CSC(=[SX1,NX2])N1",
                       "rhodanine-type; a documented frequent hitter"),
    "sulfonate_ester": ("[#6]S(=O)(=O)O[#6]",
                        "sulfonate ester; alkylating liability"),
}


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--compounds", required=True)
    ap.add_argument("--outdir", default="results/line0_triage")
    ap.add_argument("--id-col", default="id")
    ap.add_argument("--smiles-col", default="smiles")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    params = FilterCatalogParams()
    for cat in (FilterCatalogParams.FilterCatalogs.PAINS_A,
                FilterCatalogParams.FilterCatalogs.PAINS_B,
                FilterCatalogParams.FilterCatalogs.PAINS_C,
                FilterCatalogParams.FilterCatalogs.BRENK,
                FilterCatalogParams.FilterCatalogs.NIH):
        params.AddCatalog(cat)
    catalog = FilterCatalog(params)

    patterns = {k: (Chem.MolFromSmarts(s), d) for k, (s, d) in MECHANISM_SMARTS.items()}
    bad = [k for k, (p, _) in patterns.items() if p is None]
    if bad:
        raise SystemExit(f"unparseable SMARTS: {bad}")

    df = pd.read_csv(args.compounds)
    rows = []
    for _, r in df.iterrows():
        smi = r[args.smiles_col]
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        entries = catalog.GetMatches(mol)
        alerts = sorted({e.GetDescription() for e in entries})
        mech = [k for k, (p, _) in patterns.items() if mol.HasSubstructMatch(p)]

        logp = Crippen.MolLogP(mol)
        mw = Descriptors.MolWt(mol)
        heavy = mol.GetNumHeavyAtoms()
        acid = mol.HasSubstructMatch(Chem.MolFromSmarts("[CX3](=O)[OX2H1]")) or \
            mol.HasSubstructMatch(Chem.MolFromSmarts("[SX4](=O)(=O)[OX2H1]"))
        base = mol.HasSubstructMatch(Chem.MolFromSmarts("[NX3;H2,H1;!$(NC=[O,S]);!$(Nc)]"))
        aggregation_risk = "high" if (logp > 3.5 and not (acid or base)) else \
                           ("moderate" if logp > 3.0 else "low")

        mic = r.get("mic_uM", None)
        le_implied = ""
        if pd.notna(mic) and str(mic) not in ("", "nan"):
            try:
                import math
                # ligand efficiency implied if the MIC reflected a 1:1 target engagement
                dg = -1.98720425e-3 * 298.15 * math.log(float(mic) * 1e-6)
                le_implied = round(dg / heavy, 3)
            except (TypeError, ValueError):
                le_implied = ""

        rows.append({
            "id": r[args.id_col],
            "smiles": smi,
            "mic_uM": mic,
            "MW": round(mw, 1),
            "cLogP": round(logp, 2),
            "heavy_atoms": heavy,
            "implied_ligand_efficiency": le_implied,
            "n_structural_alerts": len(alerts),
            "structural_alerts": "; ".join(alerts),
            "n_mechanism_flags": len(mech),
            "mechanism_flags": "; ".join(mech),
            "mechanism_notes": " | ".join(patterns[k][1] for k in mech),
            "chelator_flag": any(k in mech for k in (
                "thiosemicarbazide", "thiosemicarbazone", "acylhydrazone",
                "beta_diketone_enol", "hydroxypyrazole", "bis_pyrazolone_methine",
                "catechol")),
            "covalent_flag": any(k in mech for k in (
                "michael_acceptor_enone", "michael_acceptor_nitroalkene",
                "quinone", "sulfonate_ester")),
            "redox_flag": any(k in mech for k in ("nitroaromatic", "quinone", "catechol")),
            "aggregation_risk": aggregation_risk,
        })

    out = pd.DataFrame(rows)
    out["triage_tier"] = [
        "interference mechanisms must be excluded first"
        if (r.chelator_flag or r.covalent_flag or r.n_structural_alerts > 0)
        else "no alert; target hypothesis may be pursued directly"
        for r in out.itertuples()
    ]
    path = os.path.join(args.outdir, "promiscuity_triage.csv")
    out.to_csv(path, index=False)

    with open(os.path.join(args.outdir, "triage_notes.md"), "w") as fh:
        fh.write("# Interference and promiscuity triage\n\n")
        fh.write("Counter-screens that settle each flag, in the order they are worth doing:\n\n")
        fh.write("| flag | counter-screen |\n|---|---|\n")
        fh.write("| chelator | re-run the MIC in metal-depleted medium and with Fe/Zn/Mn/Cu "
                 "supplementation; a chelation mechanism shifts with metal availability |\n")
        fh.write("| covalent / Michael acceptor | pre-incubate with 1-5 mM glutathione or "
                 "dithiothreitol and re-run; measure time-dependent inhibition |\n")
        fh.write("| redox | assay with and without catalase, and check for H2O2 production |\n")
        fh.write("| aggregation | re-run the MIC with 0.01 % Triton X-100 or 0.1 mg/mL BSA; "
                 "measure particle formation by DLS |\n")
        fh.write("| none | proceed to the target hypotheses |\n\n")
        fh.write("The implied ligand efficiency column assumes the MIC reflects 1:1 "
                 "engagement of a single protein target, which is the assumption a target "
                 "claim makes. Values below about 0.2 kcal/mol per heavy atom are hard to "
                 "reconcile with a specific, saturable interaction.\n\n")
        cols = ["id", "mic_uM", "heavy_atoms", "implied_ligand_efficiency",
                "n_structural_alerts", "mechanism_flags", "aggregation_risk"]
        try:
            fh.write(out[cols].to_markdown(index=False))
        except ImportError:          # tabulate not installed
            fh.write("| " + " | ".join(cols) + " |\n")
            fh.write("|" + "---|" * len(cols) + "\n")
            for _, r in out.iterrows():
                fh.write("| " + " | ".join(str(r[c]) for c in cols) + " |\n")
        fh.write("\n")

    print(f"wrote {path}")
    print(out[["id", "n_structural_alerts", "mechanism_flags", "aggregation_risk"]]
          .to_string(index=False))


if __name__ == "__main__":
    main()
