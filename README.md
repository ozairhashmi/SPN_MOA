# SPN_MOA

Mechanism-of-action hypothesis generation for confirmed antipneumococcal actives.

Five independent lines of computational evidence are run over the same compound set and consolidated into a matrix in which each line keeps its own columns and units. No composite score is formed, because a single number reads as a target assignment and nothing here supports one.

This is the second of two repositories supporting the study. The QSAR pipeline that selects the compounds is in [SPN_QSAR_Pipeline](https://github.com/ozairhashmi/SPN_QSAR_Pipeline).

---

## The five lines

| Line | Question it answers |
|---|---|
| **Interference triage** | Is the compound plausible as a target-directed inhibitor at all, or does its potency have a non-specific explanation? |
| **Mechanism-class prediction** | Which of five mechanism classes does the compound resemble, and is it inside the classifier's applicability domain? |
| **Reverse docking** | Which pneumococcal targets rank highly for this compound, normalised per target against a background drug set? |
| **Chemical-similarity inference** | Does the compound have an annotated public neighbour whose targets can be transferred? |
| **Network analysis** | Do the nominated targets cluster into functional modules? |

The triage runs **first**, before any target analysis, so that it cannot be influenced by what the later lines return.

---

## Pipeline stages

| Script | Stage |
|---|---|
| `10_moa_predict.py` | Mechanism-class prediction with applicability-domain treatment and call-reproducibility checks |
| `11_promiscuity_triage.py` | Structural alerts, physicochemical properties, implied ligand efficiency, chelation / covalent / aggregation flags |
| `20_build_spn_panel.py` | Resolve target genes to sequences and structures; define binding sites from co-crystal ligands or fpocket |
| `21_run_reverse_docking.sh` | CPU docking driver |
| `22_unidock_gpu.py` | GPU docking driver (Uni-Dock), with wall-clock timing recorded |
| `23_engine_crosscheck.py` | Cross-check scores between docking engines |
| `24_pose_provenance.py` | Recover the true engine, scoring function, exhaustiveness and seed for every pose from its own log |
| `25_revalidate_controls.py` | Gene-exact control recovery and the Wilcoxon calibration test |
| `26_target_promiscuity.py` | Background hit rate per target (optional, off by default) |
| `30_similarity_targets.py` | Query ChEMBL, PubChem and BindingDB; recompute similarity locally against returned structures |
| `31_orthologue_map.py` | Map nominated non-pneumococcal targets to pneumococcal orthologues |
| `35_union_targets.py` | Union the targets nominated by each line |
| `40_string_network.py` | STRING interaction network, enrichment and greedy-modularity modules |
| `50_evidence_matrix.py` | Assemble the per-compound, per-target evidence matrix |
| `60_figures.py` | Figures |
| `run_local.sh` | End-to-end driver |

---

## Configuration

`config/` holds everything that defines a run:

| File | Contents |
|---|---|
| `spn_target_genes.csv` | 78 target genes with synonyms, protein names, pathway, mechanism class, essentiality, and the UniProt or PDB route used to resolve each |
| `compounds_spn.csv` | The full docked ligand set |
| `compounds_active_spn.csv` | Confirmed actives |
| `compounds_inactive_spn.csv` | Assayed compounds showing no inhibition |
| `compounds_control.csv` | Drugs of established mechanism, docked to calibrate the ranking |
| `compounds_background.csv` | Pharmacologically unrelated drugs, used for per-target score normalisation |

Scores are reported as a robust z against the background set at the same site, `(score − median) / (1.4826 × MAD)`, so that targets are comparable within one compound.

---

## Requirements

Python 3.9 or later with `rdkit`, `numpy`, `pandas`, `scipy`, `scikit-learn`, `requests`, `networkx`, `matplotlib`, plus:

- **AutoDock Vina** (CPU) or **Uni-Dock** (GPU) for docking
- **Open Babel** for PDBQT conversion
- **fpocket** for pocket detection where no co-crystal ligand defines the site

Network access is needed for UniProt, the AlphaFold database, the RCSB PDB, ChEMBL, PubChem, BindingDB and STRING. Everything after panel construction runs offline.

A Colab notebook (`SPN_MOA_pipeline_colab.ipynb`) runs the whole pipeline on a GPU runtime; `RUNNING_LOCALLY.md` covers the local route.

---

## Reported run

- **78** target genes requested, **72** resolved; 45 from AlphaFold, 26 from the PDB
- **68** binding sites on 71 receptors: 61 from fpocket, 7 from co-crystal ligands
- **2,652** docking pairs = 68 sites × 39 ligands, all on one engine at exhaustiveness 8
- **65** targets ranked after withdrawing two failed receptors
- STRING: 49 of 54 nominated targets mapped, **242** edges against 116 expected, enrichment p = 1.1 × 10⁻²⁴, four modules
- Evidence matrix: **2,535** cells; 951 with no support, 1,433 single-line, 149 two-line, **2** three-line
- Both three-line cells belong to **BA-II-19**: *glmM* at docking rank 1 and *pbp2b* at rank 5, both in the peptidoglycan module

---

## Reading the output honestly

Three things in this pipeline's own results bound what its conclusions can claim, and the code reports all three rather than hiding them.

**The docking ranking is not a validated predictor of binding.** Over nine scoreable control drugs it recovered their known targets at a median percentile of **43.1**, against the 50 expected of an uninformative ranking, with a one-sided Wilcoxon **p = 0.367**. No control reached rank 1. The most likely explanation is panel incompleteness — one control's target is absent from the panel entirely. Reverse docking is therefore used here to *generate* hypotheses, and convergence across lines, not a docking rank alone, is the criterion the matrix applies.

**The mechanism classifier does not perform on these compounds as it does on its hold-out.** Held-out accuracy is 0.9450, but stratifying by nearest-neighbour similarity to the training set gives 0.998 above Tanimoto 0.60 falling to 0.596 below 0.30. Only one of the five compounds lies inside the classifier's domain.

**Two of the lines are not fully independent.** The classifier assigns a mechanism class and the STRING modules group proteins by class, so a class call and a module membership agreeing about a target are related observations. What separates targets within a class is the docking rank.

`50_evidence_matrix.py` writes a `blocking_caveats` column and an `interpretation` column for every cell. Read those before reading the counts.

---

## Limitations

- The panel covers 68 sites, a fraction of the pneumococcal proteome; six genes, including five of the seven MEP pathway enzymes, did not resolve.
- Twenty-four background drugs give a coarse per-target score distribution.
- Nine scoreable controls give little power to detect a weak recovery effect, so what is reported is the absence of a demonstration rather than a demonstration of absence.
- Chemical-similarity inference nominated no target in the reported run: six neighbours cleared the 0.70 threshold, none carried a target annotation.

---

## Citation

If you use this pipeline, please cite the accompanying paper. Repository issues and pull requests are welcome.
