# What this pipeline saves, and what is missing

An audit of every figure and table the five evidence lines produce, where each
lands, and which thesis section it belongs to. Run `scripts/60_figures.py` after
the lines you have completed; it skips any figure whose input does not exist.

## Figures

All at 400 dpi, tight bounding box, Type 42 fonts so text stays editable in a
PDF, and sized to the real printed width (3.5 in for one column, 7.2 in for a
page) so nothing is rescaled after saving. `--format svg` or `pdf` gives vector
output for a press-ready thesis.

| figure | file | from | thesis section |
|---|---|---|---|
| Interference triage | `results/figures/fig_triage_efficiency.png` | 60 | MOA, first results subsection |
| Classifier performance | `results/figures/fig_classifier_performance.png` | 60 | MOA methods validation |
| MOA class profile | `results/figures/fig_moa_profile.png` | 60 | MOA, line 1 |
| Control recovery | `work/revdock_spn/figures/fig_validation.*` | docking 07 | docking validation |
| Ranking agreement | `work/revdock_spn/figures/fig_agreement.*` | docking 07 | docking, line 2 |
| Consensus target ranking | `work/revdock_spn/figures/fig_ranking.*` | docking 07 | docking, line 2 |
| Ligand x target z heatmap | `work/revdock_spn/figures/fig_heatmap.*` | docking 07 | docking, line 2 |
| Background null distributions | `work/revdock_spn/figures/fig_nulls.*` | docking 07 | docking, supplementary |
| MIC against predicted score | `work/revdock_spn/figures/fig_potency.*` | docking 07 | docking, line 2 |
| Interaction fingerprints | `work/revdock_spn/figures/fig_fingerprint.*` | docking 07 | docking, supplementary |
| Contact tallies | `work/revdock_spn/figures/fig_contacts.*` | docking 07 | docking, supplementary |
| Similarity nominations | `results/figures/fig_similarity_nominations.png` | 60 | line 3 |
| STRING modules | `results/figures/fig_string_modules.png` | 60 | line 4 |
| Evidence matrix | `results/figures/fig_evidence_matrix.png` | 60 | line 5, chapter summary |

The docking figures come from the pipeline's own `07_make_figures.py`, which
already draws at publication grade. `60_figures.py` follows the same
conventions deliberately, so a chapter using both reads as one piece of work.

## Tables

Every number in the thesis should be traceable to one of these.

| table | file | thesis use |
|---|---|---|
| Triage, per compound | `results/line0_triage/promiscuity_triage.csv` | alerts, cLogP, implied ligand efficiency |
| Counter-screen plan | `results/line0_triage/triage_notes.md` | methods and future work |
| MOA predictions | `results/line1_moa_classifier/moa_classifier_predictions.csv` | full probability vector, margin, domain, class precision |
| Classifier metrics | `<classifier>/results/overall_metrics.csv`, `per_class_metrics.csv`, `confusion_matrix.csv` | model validation |
| Target panel | `work/panel/spn_panel.csv` | methods: the 78 genes, accessions, structure source |
| Genes not resolved | `work/panel/spn_panel_unresolved.csv` | methods limitation |
| Every pose | `work/revdock_spn/docking_raw.csv` | supplementary |
| Best pose per pair | `work/revdock_spn/docking_best.csv` | supplementary |
| Per-ligand ranking | `work/revdock_spn/per_ligand_ranking.csv` | line 2 main table |
| Consensus ranking | `work/revdock_spn/target_ranking.csv` | line 2 main table |
| Control recovery | `work/revdock_spn/validation_controls.csv` | **the table that licenses the docking** |
| Docking narrative | `work/revdock_spn/moa_summary.md` | drafting line 2 |
| Similarity neighbours | `results/line3_similarity/similarity_neighbours.csv` | supplementary |
| Similarity targets | `results/line3_similarity/similarity_targets.csv` | line 3 main table |
| Orthologue mapping | `results/line3_similarity/similarity_targets_mapped.csv` | line 3, with the mapping route per row |
| STRING mapping, network, enrichment, modules | `results/line4_string/string_*.csv` | line 4 |
| STRING narrative | `results/line4_string/string_summary.md` | drafting line 4 |
| Nominated union | `results/evidence/nominated_targets.csv` | methods |
| Evidence matrix | `results/evidence/evidence_matrix.csv` | **line 5 main table** |
| How to read it | `results/evidence/evidence_matrix_README.md` | methods: the support thresholds |
| Per-compound summary | `results/evidence/evidence_summary.md` | drafting the discussion |

## What is deliberately not produced

- **A STRING network picture.** The modules figure shows composition, not
  topology. For the network itself, export the image from the STRING website
  using the identifiers in `string_mapping.csv`; a hand-drawn graph would not
  match what a reader gets by querying STRING themselves.
- **Docked pose pictures.** Rendering a binding mode needs PyMOL or ChimeraX
  and a judgement about orientation that is yours. The pose files are in
  `work/revdock_spn/poses/` and `06_profile_interactions.py` gives the contacts
  to annotate.
- **Chemical structure drawings** of the five actives. Draw them from the SMILES
  in `config/compounds_active_spn.csv` with whatever your department expects.

## Known gaps to close before submission

1. `60_figures.py` draws nothing for a line that has not run. Check the printed
   list at the end: six figures means everything ran.
2. The triage figure plots `implied_ligand_efficiency`, which is only defined
   where a MIC is recorded. Compounds without one are dropped silently.
3. The evidence-matrix figure shows only cells with at least one converging
   line. The full matrix, including the empty cells, is the CSV.
4. Figure captions are not written for you. Each figure needs n, what the
   error bars or shading mean, and what was held fixed; the numbers are in the
   matching CSV.
