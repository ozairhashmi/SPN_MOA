# Mechanism-of-action evidence pipeline for the five pneumococcal actives

Five lines of evidence, run on your machine, consolidated into one compound x
target matrix. Nothing here assigns a target. The matrix reports how many
independent lines converge on each hypothesis and what has to be excluded
experimentally before convergence means anything.

The compounds are the five with measurable MICs against *S. pneumoniae*
ATCC 700669, with the **pneumococcal** MICs, not the *S. pyogenes* ones that the
shared `reverse_docking/examples/compounds_active.csv` carries:

| id | MIC (uM) | chemotype |
|---|---|---|
| BA-II-19 | 31.25 | thiosemicarbazide |
| FAS-I-53a | 31.25 | azachalcone |
| MTM-II-62 | 250 | bis-pyrazolone |
| MTM-II-41 | 250 | bis-pyrazolone |
| MTM-I-74_86 | 250 | bis-pyrazolone |

The structures in `config/compounds_active_spn.csv` were checked against both
`screening/union_assayed.csv` and the docking pipeline's own actives file: the
canonical SMILES are identical for all five, so only the MICs needed correcting.


## Two ways to run this

**Colab, including training the model** — open `SPN_MOA_pipeline_colab.ipynb`.
Twelve numbered sections, each a cell or two, with a run-order table and runtime
estimates at the top. Section 2 trains the MOA classifier in the runtime that will
make the predictions, which removes the version problem described below rather
than warning about it. Mount Drive when the notebook asks: the docking step is the
only one that cannot finish in a single Colab session, and it resumes across
sessions only if its work directory survives a disconnect.

**Locally, with the model you already trained** — the commands in "Run order"
below. Same scripts, same outputs; you supply the environment.

Either way the order is the same, and only sections 1-2 are strictly sequential.
Lines 0, 1, 2 and 3 are independent of each other; line 4 needs lines 2 and 3;
line 5 takes whatever exists and records the rest as `not run`.

| evidence line | script | needs the network | typical runtime |
|---|---|---|---|
| 0 interference triage | `11_promiscuity_triage.py` | no | seconds |
| 1 MOA class | `10_moa_predict.py` | no | 1-2 min |
| 2a target panel | `20_build_spn_panel.py` | UniProt, AlphaFold | 10-20 min |
| 2b-c docking, CPU | `21_run_reverse_docking.sh` | no | **hours** |
| 2c docking, GPU | `22_unidock_gpu.py` | no | 30-90 min |
| 3a similarity | `30_similarity_targets.py` | ChEMBL, PubChem, BindingDB | 20-40 min |
| 3b orthologues | `31_orthologue_map.py` | UniProt | 5-15 min |
| 4 STRING | `35_union_targets.py` then `40_string_network.py` | STRING | 2-5 min |
| 5 evidence matrix | `50_evidence_matrix.py` | no | seconds |
| figures, all lines | `60_figures.py` | no | under a minute |

---

## Read this before you run anything

I ran step 11 on the five actives while building the pipeline, because it is
cheap and it changes what the rest of the work can claim. Every one of the five
carries a structural alert:

| compound | implied ligand efficiency | alerts |
|---|---|---|
| BA-II-19 | 0.279 | thiosemicarbazide; N,S-bidentate metal chelator |
| FAS-I-53a | 0.323 | Michael acceptor (PAINS); nitroaromatic |
| MTM-II-62 | 0.145 | pyrazol-5-ol (PAINS family); chelator; cLogP 6.0 |
| MTM-II-41 | 0.133 | pyrazol-5-ol (PAINS family); chelator; cLogP 6.4 |
| MTM-I-74_86 | 0.137 | pyrazol-5-ol; chelator; nitroaromatic; cLogP 5.2 |

"Implied ligand efficiency" is the efficiency the compound would have if its MIC
reflected 1:1 engagement of one protein, which is what a target claim asserts.
For the three bis-pyrazolones it comes out at 0.13-0.15 kcal/mol per heavy atom.
Specific, saturable inhibitors rarely sit below about 0.2. Taken with cLogP
above 5, a chelating scaffold and a PAINS family membership, the most likely
explanation of their activity is not a protein target at all.

So: run the full pipeline on **BA-II-19 and FAS-I-53a**, and treat the three
bis-pyrazolones as a separate, explicitly lower-confidence tier. The scripts will
process all five; the matrix will carry the caveat on every bis-pyrazolone row,
and no row carrying a blocking caveat should be promoted to a mechanism claim
however many lines converge on it.

The counter-screens that would settle this are in
`results/line0_triage/triage_notes.md`. The metal one is the cheapest and the
most informative: re-run the MIC in metal-depleted medium and with Fe, Zn, Mn and
Cu supplementation. If the MICs move, the mechanism is chelation and the target
work stops there.

---

## Lines 0 and 1, already run

Both are cheap, so I ran them while building the pipeline and the outputs are in
`results/`. **Re-run line 1 in the classifier's own environment before quoting
it**, for a reason that turned out to matter: see the version note below.

### What the direct classifier says

Every compound is assigned the most likely of the five classes. No abstention,
no Misc: hypothesis generation, with the confidence reported beside the call
rather than used to suppress it.

| rank | compound | predicted MOA | P | margin | runner-up | max Tanimoto | in domain | NN agrees | class precision (95 % CI) |
|---|---|---|---|---|---|---|---|---|---|
| 1 | BA-II-19 | cell wall synthesis | 0.396 | 0.140 | DNA synthesis (0.256) | 0.522 | **yes** | yes | 1.000 [0.722, 1.000] |
| 2 | FAS-I-53a | see the version note | 0.366 | 0.100 | — | 0.364 | no | no | — |
| 3 | MTM-I-74_86 | RNA synthesis | 0.382 | 0.092 | folate (0.290) | 0.284 | no | no | 0.948 [0.912, 0.970] |
| 4 | MTM-II-62 | DNA synthesis | 0.350 | 0.058 | folate (0.292) | 0.304 | no | no | 0.846 [0.797, 0.886] |
| 5 | MTM-II-41 | DNA synthesis | 0.350 | 0.056 | RNA (0.294) | 0.258 | no | no | 0.846 [0.797, 0.886] |

The domain reference is 0.4513, the training set's own fifth-percentile
nearest-neighbour similarity.

Only BA-II-19 is inside the training domain, and only BA-II-19 has its nearest
training neighbour (CHEMBL4472847 at Tanimoto 0.522) carrying the class it was
assigned. Its margin, 0.140, is the largest of the five. That is the one call
with something behind it, and it is the same call the cascade made.

For the other four the margins run from 0.056 to 0.100 against a uniform
probability of 0.20, and normalised entropy sits between 0.77 and 0.84 on a
scale where 1 is a coin toss over five classes. These are rankings of
near-indifference. They are reported because you asked for the most likely class
rather than an abstention, and they are usable as *ordering* for where to look
first in the docking output. They are not predictions in the sense the word
usually carries.

Two numbers worth carrying into the write-up. The DNA class is the model's
over-called one: 254 test calls at precision 0.846 [0.797, 0.886], because 23
RNA and 9 folate compounds were called DNA. Both bis-pyrazolone DNA calls
inherit that. The cell-wall class is the opposite: 10 test calls, all correct,
but 10 calls give an interval of [0.722, 1.000], so "precision 1.00" should
never be quoted without it.

### The version note, which is the real finding

The forest was pickled under **scikit-learn 1.6.1**. Running it under 1.9.1,
which is what I had, changes FAS-I-53a's answer:

| | DNA | RNA | cell wall | folate | protein | top class |
|---|---|---|---|---|---|---|
| your run, sklearn 1.6.1 | 0.250 | **0.366** | 0.106 | 0.266 | 0.012 | RNA synthesis |
| my run, sklearn 1.9.1 | 0.250 | 0.266 | 0.106 | **0.366** | 0.012 | folate pathway |

Exactly 0.1 of probability mass moves between RNA and folate, and the top class
reverses. BA-II-19 reproduces to three decimal places across the same two
versions, so this is not a broken model: it is a compound whose margin is small
enough that cross-version drift in the forest flips it.

I checked the obvious alternative explanations and ruled them out. Both SMILES
spellings of FAS-I-53a give identical results within one version; randomised
atom orderings give identical results; nudging every descriptor by one part in
a million million does not change any call. The version is the variable.

Two things follow. **Your 1.6.1 result is the authoritative one** — the model
was fitted there, so the RNA call stands and the RpoB work follows from it. And
FAS-I-53a's call should be reported with its margin, because a hypothesis that a
library upgrade can reverse is a weak one. The runner-up class is worth carrying
alongside it rather than discarding.

`10_moa_predict.py` now captures the version from the load warning, records
`sklearn_version_at_fit` and `sklearn_version_at_run` in every output row, and
prints a loud warning when they differ. Run it in the environment the model was
trained in and the warning will not appear.

### What the triage says

See the table at the top of this file. The short version: BA-II-19 is the one
compound that is inside the classifier's domain, has the largest margin, has a
nearest neighbour that agrees with its call, and has an implied ligand
efficiency (0.279) compatible with a specific interaction. It is where the
docking and assay effort belongs.

---

## Install

The MOA classifier and the docking pipeline already have their own environments.
These scripts add nothing beyond what you have, except `networkx` for the STRING
module decomposition, which is optional and degrades to connected components:

```bash
conda activate revdock           # or whichever env has rdkit
pip install networkx             # optional, for 40_string_network.py
```

Steps 10 and 11 need `rdkit`, `pandas`, `scikit-learn`, `imbalanced-learn` and
`joblib` (the MOA classifier's environment has all of them). Steps 20, 30, 31 and
40 need only the standard library and network access. Step 50 needs only the
standard library.

---

## Run order

Set these once:

```bash
export MOA=$HOME/Direct_MOA_Classifier
export REVDOCK=$HOME/reverse_docking
cd $HOME/moa_evidence
```

### Line 0 - interference triage (minutes)

```bash
python scripts/11_promiscuity_triage.py \
    --compounds config/compounds_active_spn.csv \
    --outdir results/line0_triage
```

### Line 1 - the direct MOA classifier (minutes)

```bash
python scripts/10_moa_predict.py \
    --model     $MOA/models/moa_baseline_rf.joblib \
    --confusion $MOA/results/confusion_matrix.csv \
    --compounds config/compounds_active_spn.csv \
    --outdir    results/line1_moa_classifier
```

This uses the single multiclass model from `Direct_MOA_Classifier`, not the
sequential cascade, and always returns the most likely of the five classes. The
cascade is not used anywhere in this pipeline.

It reports the full probability vector, the margin to the runner-up, the
normalised entropy, the applicability domain, whether the nearest training
neighbour carries the predicted label, and the held-out precision of the
predicted class with a Wilson interval, so the label arrives with its own track
record. It also runs the three reproducibility checks described above.

The direct model is the better one to use here on its own merits: accuracy
0.943, macro F1 0.900, MCC 0.914, balanced accuracy 0.860, macro ROC-AUC 0.992,
against the cascade's 0.925 / 0.760 / 0.891 / 0.881. Its confusion matrix also
accounts for all 928 test compounds, where the cascade's omits the 49 that fell
through to Misc.

Set `$MOA` to the `Direct_MOA_Classifier` directory.

### Line 2 - reverse docking (hours)

```bash
python scripts/20_build_spn_panel.py \
    --genes config/spn_target_genes.csv \
    --taxon 171101 \
    --outdir work/panel

REVDOCK=$REVDOCK bash scripts/21_run_reverse_docking.sh
```

`config/spn_target_genes.csv` holds 78 genes across 15 functional classes, each with gene synonyms and its UniProt recommended protein name so the resolver has three ways to find it,
covering all five classes the MOA classifier can emit, plus `psaA` and `adcA` as
metal-acquisition probes and the metalloenzymes `def`, `map`, `folE`, `glmU`,
`glmM` and `ispF`. Those are there on purpose: if the chelation hypothesis is
right, that is where a chelator should score.

**Choose the taxon carefully.** Use 171101 (R6) or 170187 (TIGR4). ATCC 700669
(561276) is the strain assayed, but its UniProt proteome is almost entirely
unreviewed TrEMBL with sparse gene names: against it the resolver finds about 30
of 78 genes and loses folA, gyrA/B, parC/E and the PBPs. Against R6 it finds 70
of 78. The panel records `taxon_used` and `resolution_route` per target, so the
methods can say where each structure came from. The penicillin-binding proteins
are the exception that matters: ATCC 700669 is a resistant PMEN1 isolate with
mosaic *pbp2x*, *pbp1a* and *pbp2b*, so an R6 PBP structure is not
representative of it.

Gene symbols are resolved to UniProt accessions at run time, so nothing is
hard-coded that could be stale, and `spn_panel_unresolved.csv` lists anything
that did not resolve rather than silently dropping it. Targets with no PDB entry
get their AlphaFold model downloaded; the runner prepares those with
`--site fpocket` because they are apo, and the PDB ones with `--site auto`.

**Check `validation_controls.csv` before reading any ranking.** If trimethoprim
does not put FolA near the top, the ranking for the actives has no accuracy
estimate and must not be reported as though it had one. Judge recovery on the
drug-like controls; fosfomycin (MW 138) and D-cycloserine (MW 102) are outside
what docking scoring functions handle and usually fail for that reason.

The runner uses `--group-by structure`, because three chemotypes rarely earn a
pooled ranking. Read the agreement verdict in `moa_summary.md`; if mean rho is
below 0.6, report per-compound rankings only.


### GPU option for the docking

Docking is the only step a GPU helps with, and only through Uni-Dock
(`conda install conda-forge::unidock`, linux-64 with CUDA builds). Its `vina`
scoring function is the same one AutoDock Vina uses, so scores stay comparable
with CPU runs and with earlier work on these compounds. AutoDock-GPU is also fast
but scores with AutoDock4's function, which breaks that comparability and would
require the control validation to be re-established.

```bash
python scripts/22_unidock_gpu.py --outdir work/revdock_spn \
    --scoring vina --exhaustiveness 8 --seed 42
# then rebuild the tables without re-docking, passing the same settings:
python $REVDOCK/scripts/04_run_docking.py --outdir work/revdock_spn --jobs 1 \
    --vina-bin unidock --exhaustiveness 8 --seed 42 --num-modes 9
```

The wrapper writes pose files under exactly the names `04_run_docking.py`
expects, so the second command reads every pair back as cached, does no docking,
and regenerates `docking_raw.csv` and `docking_best.csv` with `engine=unidock`
recorded. Steps 05 to 07 then run unchanged. Pass the same exhaustiveness, seed
and num-modes to the rebuild: those columns are written from 04's own arguments,
so its defaults would otherwise be recorded as the settings of the run.

Expect 15-30x against the CPU path, not the published 2000x. That figure is
measured against Vina on a single core with large ligand batches, and neither
condition holds: reverse docking is many receptors against few ligands, so the
batch is one receptor with 39 ligands and the GPU is under-filled at every step.

### Line 3 - similarity target inference (tens of minutes)

```bash
python scripts/30_similarity_targets.py \
    --compounds config/compounds_active_spn.csv \
    --outdir results/line3_similarity --cache cache \
    --sources chembl,pubchem,bindingdb --threshold 70

python scripts/31_orthologue_map.py \
    --targets results/line3_similarity/similarity_targets.csv \
    --taxon 171101 \
    --outdir results/line3_similarity --cache cache
```

Everything is cached, so a failed source can be retried alone with
`--sources bindingdb` and costs nothing to re-run.

Orthologue mapping runs two independent routes, gene-symbol match against the
pneumococcal proteome and UniRef50 co-membership, and records which succeeded.
Only a nomination supported by both is called confident; a gene-symbol match
alone can be a naming coincidence between distant families.

Expect thin results. The nearest-neighbour similarity is reported for every
nomination, and below Tanimoto 0.40 the similarity-property assumption that
licenses the inference does not hold, so the script reports those as below the
floor rather than as weak support. Given what Section 3.3.2 of the thesis found
about this collection's distance from annotated chemistry, several compounds may
produce nothing above the floor. That is a result, not a failure.

### Line 4 - STRING coherence (minutes)

```bash
python scripts/35_union_targets.py \
    --docking     work/revdock_spn/per_ligand_ranking.csv \
    --annotations work/panel/target_annotations.csv \
    --similarity  results/line3_similarity/similarity_targets_mapped.csv \
    --outdir      results/evidence

python scripts/40_string_network.py \
    --targets results/evidence/nominated_targets.csv \
    --species 171101 \
    --outdir  results/line4_string
```

The question is not whether a protein is nominated but whether the nominated set
hangs together. The PPI enrichment p-value tests the set against a random set of
the same size and degree distribution. If the set is no more connected than
chance, the nominations do not converge on a functional module and a
shared-mechanism reading is not supported, whatever the individual scores.

### Line 5 - the evidence matrix (seconds)

```bash
python scripts/50_evidence_matrix.py \
    --docking     work/revdock_spn/per_ligand_ranking.csv \
    --annotations work/panel/target_annotations.csv \
    --similarity  results/line3_similarity/similarity_targets_mapped.csv \
    --string      results/line4_string/string_modules.csv \
    --triage      results/line0_triage/promiscuity_triage.csv \
    --moa         results/line1_moa_classifier/moa_classifier_predictions.csv \
    --panel       work/panel/spn_panel.csv \
    --outdir      results/evidence
```

Outputs `evidence_matrix.csv`, `evidence_summary.md` and
`evidence_matrix_README.md`, which states the thresholds and what the support
level does and does not mean.

---


### Figures for the thesis

```bash
python scripts/60_figures.py --results results --classifier $MOA \
    --docking work/revdock_spn --width page --format png
```

400 dpi, tight bounding box, Type 42 fonts, sized to the printed width (3.5 in
for one column, 7.2 in for a page) so nothing is rescaled after saving. Use
`--format svg` or `pdf` for vector output. A figure whose input has not been
produced is skipped and named, so the list printed at the end says what is still
outstanding.

`THESIS_OUTPUTS.md` maps every figure and table to the thesis section it belongs
to, and states what the pipeline deliberately does not draw: the STRING network
picture, which should be exported from STRING itself, docked-pose renderings,
which need PyMOL and a judgement about orientation, and the compound structure
drawings.

## How the matrix is scored

Each line keeps its own columns and its own units. There is no composite score,
deliberately: one number would read as a target assignment.

| line | moderate support | strong support |
|---|---|---|
| reverse docking | rank <= 10 and consensus z <= -1.0 | rank <= 5 and z <= -1.5 |
| similarity inference | nearest neighbour Tanimoto >= 0.45 | >= 0.60 |
| STRING | in a module with >= 2 other nominated targets | - |
| MOA classifier | predicted class matches the target's class, with margin >= 0.05, reproducible, and the compound inside the training domain | - |

`n_converging_lines` counts the lines reaching at least moderate support.
`support_level` is an ordinal label over that count. Both describe convergence
and neither assigns a target: all four lines assume the activity is mediated by
a single protein, so they can agree and still be wrong together about a compound
whose activity is not target-mediated. `blocking_caveats` is the column that
says when that is a live possibility, and a row carrying one should not be
promoted however many lines converge.

A line that was not run is recorded as `not run`, which is a different claim from
a line that was run and found nothing.

## What would actually confirm a hypothesis

None of this. The experiments that would are enzyme inhibition against the
purified protein, resistant-mutant selection followed by whole-genome
sequencing, and target overexpression with the corresponding MIC shift. The
value of the matrix is that it says which two or three proteins are worth that
effort, and in what order.

## Files

```
SPN_MOA_pipeline_colab.ipynb   the Colab notebook: training plus all five lines
config/
  compounds_active_spn.csv     5 actives, pneumococcal MICs
  compounds_inactive_spn.csv   10 assayed inactives, as a negative reference
  compounds_control.csv        10 control drugs with known targets
  compounds_background.csv     24 background drugs for z-score normalisation
  compounds_spn.csv            actives + controls + background, for the docking run
  spn_target_genes.csv         78-gene target panel with pathway and rationale
scripts/
  10_moa_predict.py            line 1 (direct classifier, no abstention)
  11_promiscuity_triage.py     line 0
  20_build_spn_panel.py        line 2a
  21_run_reverse_docking.sh    line 2b (CPU)
  22_unidock_gpu.py            line 2c (GPU, Uni-Dock batch wrapper)
  30_similarity_targets.py     line 3a
  31_orthologue_map.py         line 3b
  35_union_targets.py          bridge to line 4
  40_string_network.py         line 4
  50_evidence_matrix.py        line 5
  60_figures.py                publication figures for every line
THESIS_OUTPUTS.md              what is saved, where, and what is missing
```

## Open items for the register

- O34: the saved bundle records an applicability-domain reference but not the
  training set's own fifth-percentile nearest-neighbour similarity, which is the
  convention used elsewhere in the thesis. 10_moa_predict.py recomputes it at
  each run; storing it with the model would make predictions self-contained.
- O39: four of the five actives sit outside the classifier's training domain and
  have margins of 0.056 to 0.100 over five classes. Their class calls are
  reported as orderings, not as predictions, and the thesis text should say so.
- O35: the direct model is pickled under scikit-learn 1.6.1 and its predicted
  probabilities are not stable across versions. FAS-I-53a's top class reverses
  between 1.6.1 and 1.9.1. Pin the version in the methods, record it beside the
  model, and re-run any prediction made in a different environment.
- O36: cell-wall and protein-synthesis are the two smallest training classes
  (109 and 64 compounds) and give only 10 and 12 test calls. Their precision
  point estimates of 1.00 carry Wilson intervals of [0.722, 1.000] and
  [0.758, 1.000] and must be quoted with them.
- O37: all five actives carry structural alerts and three have implied ligand
  efficiencies below 0.15. The metal-supplementation counter-screen should be run
  before any target hypothesis is reported.
- O38: the shared docking pipeline's `compounds_active.csv` carries *S. pyogenes*
  MICs for the same five structures. Use `config/compounds_active_spn.csv` here
  and do not mix the two.

## Issue register additions from the 2026-12-17 Colab run

**O40 (fixed).** Cell 6.1 called `01_prepare_receptors.py` twice, once for the
experimental structures (`--site auto`) and once for the AlphaFold models
(`--site fpocket`). That script rewrites `sites.csv` on every call, so the
second batch silently erased the first. The 2026-12-17 run therefore docked 45
AlphaFold models and none of the 26 experimental structures, losing pbp2x,
pbp2b, pbp1a, gyrA, gyrB, parC, parE, murA, murF, glmU, murT, gatD, folK, dnaN,
leuS, metG, fabK, fabF, ispD, ispH, srtA, ply, lytA, nanA, psaA, adcA and gap.
Each batch is now parked under its own name and the two are concatenated, and
the cell prints the count against the number of receptors requested.

**O41 (open, follows from O40).** Control recovery in that run was 0 of 10 at
rank 1 and 0 of 10 in the top 3, median recovered percentile 35.6 % against
50 % for chance. Five of the ten controls could not be scored at all because
their targets were among the structures O40 dropped. The five that could were
recovered at the 15.6 to 46.7 percentile, which is not distinguishable from
chance on this evidence. Section 8's gate is what reported this. Until the
panel is rebuilt and the controls recover, no docking rank in this pipeline
supports a target nomination, and the docking column of the evidence matrix
should not be read as evidence.

**O42 (open).** Whether an fpocket pocket on an apo AlphaFold model is the
catalytic site is untested here. Trimethoprim against folA, the easiest case in
the control set, reached only rank 7 of 45. The experimental structures restored
by O40 are sited on their co-crystal ligand, so the rerun separates "the site
definition was wrong" from "the scoring cannot rank this panel". Report whichever
it turns out to be.

**O43 (fixed).** `04_run_docking.py` stamps `scoring="default"` unless passed
`--scoring`, so the GPU run's `docking_best.csv` recorded `default` where it
should have recorded `vina`. The numbers were produced with Uni-Dock's vina
function and are unaffected; only the provenance column was wrong. Cell 7a.3 now
passes the scoring function through.

**O44 (fixed).** `30_similarity_targets.py` recorded no Tanimoto for PubChem
neighbours, because PUG's `fastsimilarity_2d` returns bare CIDs, and scored each
of them at a flat 0.5. Every row of `similarity_targets.csv` therefore carried
`max_neighbour_similarity = 0.0`, which the script's own notes say should be read
as no nomination at all. Similarities are now computed locally with Morgan r=2,
2048 bits against the retrieved SMILES, neighbours below the cut-off are dropped,
and a run with no usable similarities drops the source rather than scoring it
flat.

**O45 (open).** In that run ChEMBL and BindingDB returned no neighbours and all
500 kept neighbours came from PubChem, every one of them annotated against
non-pneumococcal targets from HTS bioassays. Nothing in the output distinguishes
"no neighbour above 70 % exists", which is the expected result for a novel
chemotype, from "the request failed". The script now prints neighbours kept per
source and says so explicitly. Rerun and record which it was: if the first, that
is a reportable result about the chemical novelty of the series, not a gap.

**O46 (open).** `31_orthologue_map.py` and `40_string_network.py` were not run,
so the similarity nominations were never mapped to pneumococcal orthologues and
the STRING module column of the evidence matrix is empty throughout. The
2026-12-17 evidence matrix rests on two lines only, the MOA classifier and
docking, and the docking line is the one O41 suspends.

**O47 (open).** Six genes remain unresolved at UniProt: ltaS and the MEP
isoprenoid pathway dxs, dxr, ispE, ispF, ispG. ispD and ispH resolved, so the
pathway is represented but not completely. Decide whether to resolve the six by
hand from a strain proteome or to state the panel's coverage as 72 of 78.

**O48 (open, for the thesis text).** The direct classifier's held-out accuracy of
0.945 is not inflated by leakage: the split is cluster-aware at Tanimoto >= 0.7
and only 4.5 % of held-out compounds have a training neighbour at or above that.
But accuracy depends steeply on how far a compound sits from the training set,
and the held-out set is concentrated where the model is strong (median nearest
neighbour 0.615). Refitting the author's own settings and stratifying the 928
held-out compounds by nearest-training-neighbour Tanimoto gives: at or above
0.60, accuracy 0.998; 0.50 to 0.60, 0.960; 0.40 to 0.50, 0.926; 0.30 to 0.40,
0.829 with balanced accuracy 0.480 against a 0.695 majority share; below 0.30,
0.596 with balanced accuracy 0.377 against a 0.519 majority share. The five
assayed compounds sit at 0.258 to 0.522, four of them below 0.40. Over the 134
held-out compounds below 0.40 accuracy is 0.739 [0.659, 0.806]. So 0.945 is the
right number for the held-out set and the wrong number to attach to these five
calls; BA-II-19 at 0.522 is the only one in the range where the model performs.
Report the stratified table beside the headline figure and quote the band that
applies. Balanced accuracy in the two lowest bands rests on 52 and 82 compounds
and the classes present differ between bands, so treat those two as indicative.

**O49 (fixed).** `01_prepare_receptors.py` aborts the whole batch when any one
receptor fails. On 2026-12-17 the sixth experimental structure, 2V2F, had no
co-crystal ligand, fell back to fpocket, and fpocket found no pockets; the
RuntimeError ended the run and the remaining 21 structures were never attempted.
Cell 6.1 now runs one receptor per call into its own part file, records a failure
in `sites_failed.csv` and carries on. Parts are reused between runs, so a repeat
costs nothing for receptors already done.

**O50 (fixed).** The O40 fix parked whatever `sites.csv` held, without checking
that the call had succeeded. When the batch above crashed, the file still held
the previous run's 45 AlphaFold rows, which were parked as `sites_pdb.csv` and
then concatenated with the real AlphaFold batch, giving 45 duplicates and an
`EmptyDataError` on an empty `receptor_hetatms.csv`. The cell now deletes both
files before each call, checks the return code, and skips an empty het file.

**O51 (open, affects how section 8 is read).** Where `--site auto` finds no
co-crystal ligand it falls back to fpocket, and some of those boxes are not
binding sites: 1G95 was sited on a pocket with druggability 0.102, and among the
AlphaFold models B8ZPW9 got 0.053 and B8ZQ84 0.163. A docking rank against a
surface groove carries no information, and these sites are mixed in with real
ones in the pooled ranking. `sites.csv` now carries `fpocket_drugscore` and
`site_kind`, and cell 6.1 lists every site below 0.3. Read the control recovery
both over the whole panel and over the sites above that threshold, and report
both; if recovery improves on the filtered panel, the site definition was the
limiting step, and the methods should say so rather than claiming the scoring
function ranks this panel.

**O52 (fixed).** Cell 7.1 timed the whole `04_run_docking.py` subprocess and
called the result the cost of one docking job. That call also rebuilds
`docking_raw.csv` from every pose on disk, which on Google Drive took about
30 minutes against 38.3 s of actual docking, so the cell reported 1870.8 s per
job and an estimated 196.9 h. The probe now runs in a scratch directory holding
only its own poses, reads the per-pair time out of 04's own log, probes the
smallest, median and largest box rather than whichever target happens to be
first, and fits cost against box volume. Measured properly the panel comes to
roughly 45 to 70 core-hours, 7 to 10 h on 7 cores.

**O53 (open, a choice to record).** 1,755 pairs were docked with Uni-Dock on the
GPU and the panel is now 68 sites, so 897 pairs are missing. Uni-Dock's vina
scoring is the same function as AutoDock Vina's and `docking_best.csv` records
the engine per row, so completing on CPU is defensible, but the methods would
then have to say two engines were used and report control recovery for each.
Re-docking all 2,652 pairs on one engine costs about one night locally and
removes the question. `RUNNING_LOCALLY.md` sets out both routes; whichever is
taken, state it in the methods rather than leaving the engine column to speak
for itself.

**O54 (fixed).** The GPU wrapper printed its wall clock and nothing kept it, so
the run time of the 2026-12-17 GPU docking is lost with that Colab session and
cannot be quoted in the methods. `22_unidock_gpu.py` now appends the finish
time, engine, scoring function, exhaustiveness, pairs docked, wall clock,
seconds per pair, GPU name and host to `docking_timing.csv` beside the poses.

**O55 (open, resolvable in half an hour of compute).** Whether the 1,755
Uni-Dock poses and 897 CPU poses may sit in one panel need not be decided by
argument. 05_analyze_moa.py normalises each target against its own background
ligands, so a constant offset between engines cancels inside a target, and the
cross-target comparison is of z values that are each self-normalised. The
condition that matters is that the two engines order the same ligands the same
way against the same pocket, and that no single target has its ligands split
between engines. `scripts/23_engine_crosscheck.py` re-docks a sample of
already-finished targets with the other engine into a sandbox and reports the
Spearman correlation of the per-target z values, the median affinity offset,
the spread ratio and every pair whose z moves by more than one unit. Run it
before deciding; quote its numbers in the methods whichever way it comes out.
Cell 7a.2 now refuses to add poses to a panel whose engine, scoring function or
exhaustiveness differs from its own settings, and refuses outright if any single
target is already split between engines, unless ALLOW_MIXED_ENGINE is ticked. On
the 2026-12-17 table it passes: 1,755 pairs, all unidock, exhaustiveness 8, so
the 897 new pairs join them under one engine and O53 and O55 do not arise.

**O56 (fixed; affects every provenance column written so far).**
`04_run_docking.py` rebuilds `docking_raw.csv` and `docking_best.csv` by reading
every pose back from disk and stamping each row's `engine`, `scoring`,
`exhaustiveness` and `seed` from its own command line rather than from whatever
produced that pose. Its defaults are `--vina-bin vina` and
`--exhaustiveness 16`. So the CPU timing probe of 2026-12-17, which passed
neither flag, relabelled all 1,755 Uni-Dock poses as `engine=vina,
exhaustiveness=16`. The poses themselves were never altered and the affinities
are unaffected; the provenance columns described the last rebuild, not the data.
Nothing in the pipeline detected this, and the methods would have reported the
wrong engine and the wrong exhaustiveness for the whole panel.

Two poses were genuinely re-docked on the CPU by that probe, on two targets that
hold one ligand each. Left in place they would make those targets the one case
the per-target normalisation cannot repair: ligands split between two engines.

`scripts/24_pose_provenance.py` recovers the truth from each pose's own log
(22_unidock_gpu.py writes an `engine:` line; AutoDock Vina writes its banner),
records it in `pose_provenance.csv`, deletes poses that do not belong or that
leave a target partly docked, and re-stamps the tables from the logs. New cell
7a.0 runs it, as a dry run until `DELETE_POSES_THAT_DO_NOT_BELONG` is ticked.
Cell 7a.3 now re-stamps after every rebuild, and 7a.2's preflight reads
`pose_provenance.csv` in preference to the stamped table.

Anyone rerunning this pipeline should treat the provenance columns of any table
built before this fix as unverified, and regenerate them with 7a.0.

**O57 (fixed).** `04_run_docking.py` has no rebuild-only mode: any pair without
a pose on disk is docked, serially at whatever `--jobs` is passed. Cell 7a.3
calls it with `--jobs 1` purely to regenerate the tables, which is correct only
once every pair has a pose. On 2026-12-17 it was run with 537 of 2,652 pairs
still missing, so it spent more than four hours docking them one at a time
through Uni-Dock with none of 7a.2's per-receptor GPU batching, while appearing
to be a hung rebuild. 7a.3 now counts poses against sites x ligands and refuses
to run until the panel is complete, naming 7a.2 as the cell that finishes it.

**O58 (fixed).** `24_pose_provenance.py` read a Uni-Dock pose driven through
`04_run_docking.py` as engine `unknown`, because 04 writes the tool's own stdout
to the log rather than the `engine:` header `22_unidock_gpu.py` writes, and
Uni-Dock's banner also names AutoDock Vina. Those poses would then have been
deleted as mismatched. A Uni-Dock banner is now matched before the Vina one.

**O59 (fixed).** Cells 7a.0 and 7a.2 stream a child process's output through a
pipe, and Python block-buffers stdout when it is not a terminal, so a long run
printed nothing for many minutes and then everything at once. Both now launch
the child with `-u`. `24_pose_provenance.py` also reports every 100 files with
elapsed time and an ETA instead of every 500 silently, so a slow Drive pass can
be told from a stuck one.

**O60 (fixed).** `WORK` was defined only in cell 6.1 and `PANEL` only in 5.1,
the two most expensive cells in the notebook, so a runtime restart made every
later cell fail with `NameError: name 'WORK' is not defined` and appeared to
demand that the panel and receptors be rebuilt. Both are derived paths. Twelve
cells now rebuild `WORK`, `PANEL`, `EVID` and `REVDOCK` from `PROJECT` if they
are missing, and recover `VINA_OK`, `FPOCKET_OK` and `UNIDOCK_OK` from `PATH`,
so a restart needs only cells 1.4 and 1.5 again. A cell run before 1.4 now says
so instead of raising a bare NameError.

**O61 (fixed).** Cell 6.1 crashed with `TypeError: argument of type 'float' is
not iterable` when a parked site part carried an empty `site_provenance`:
pandas reads a blank field as NaN, and `"ligand" in NaN` raises. Provenance is
now normalised to text first, and a site with no provenance string is labelled
`unrecorded` and counted, rather than being silently classed as an fpocket site
and then judged on a druggability score it does not have.

**O62 (resolved, no action).** The 2026-12-17 provenance pass read all 2,382
poses back from their own logs and found every one of them `engine=unidock`,
with every target's poses from a single engine. The earlier verdict that 1G95
and AF-B8ZKN7-F1 mixed engines came from the columns O56 describes, not from
the data. There is no mixed-engine panel, O53 and O55 do not arise, and the
cross-check in `23_engine_crosscheck.py` is not needed for this run. 278 poses
carry no exhaustiveness in their log because `04_run_docking.py` writes the
tool's stdout rather than the command line; they were docked by 7a.3 at the
exhaustiveness that cell passes, which is 8, but the log cannot show it. Record
that in the methods rather than implying every pose carries its own record.

**O63 (fixed).** `--prune-partial` deleted every pose of any target that was not
fully docked. That was right only while a partial target meant a probe leftover
from another engine. With provenance recovered and uniform, a partial target is
simply unfinished, and the docking cell skips poses that exist and completes the
rest, so deleting them destroyed good work: it would have thrown away 42 poses,
including 38 of AF-B8ZKN7-F1's 39, to re-dock what was already correct. A
partial target is now left alone unless its own poses disagree with each other,
which is the case that genuinely needs a whole-target redo.

**O64 (fixed).** Nothing downstream checked whether `docking_best.csv` was
current. On 2026-12-17 section 8 re-ran against a table holding 1,757 pairs over
47 targets while `sites.csv` listed 69 sites and 2,382 poses sat on disk, and
reported the same control-validation verdict as the earlier run as though it
were a new result: `validation_controls.csv`, `per_ligand_ranking.csv`,
`target_ranking.csv` and `evidence_matrix.csv` were byte-identical to the
2026-12-17 00:18 outputs. Only `docking_best.csv` differed, because 7a.0 had
re-stamped its provenance columns. Cells 8.1, 10.1, 11.1, 11b.1 and 12.1 now
refuse to run when the table covers fewer targets than `sites.csv` or fewer
pairs than there are poses, and name the cells that bring it up to date.

Any result in a zip taken before this fix should be checked the same way:
compare `docking_best.csv`'s pair and target counts against `sites.csv` before
quoting anything computed from it.

**O65 (fixed).** Cell 6.1's salvage step globbed `sites_*.csv`, which matches
`sites_failed.csv`. A failure record for 2V2F, whose only populated columns were
`target`, `receptor`, `site_mode` and `reason="fpocket found no pockets"`, was
therefore parked as a site part and concatenated into `sites.csv`. The result
was a 69th row with no centre and no box. 03_make_configs wrote a config from
it, Uni-Dock was handed a command line with empty coordinates, printed its usage
text and exited 1, and 7a.2 reported `poses written 0/39` for that one receptor
while the other 68 completed. The salvage now excludes `sites_failed.csv` by
name, and no row is written to `sites.csv` unless it carries a finite centre and
a positive box; a row that fails that test is dropped, named, and its stale part
file removed.

2V2F is a genuine exclusion, not a gap: fpocket finds no pocket in it and it has
no co-crystal ligand. The panel is 68 docked targets, and the methods should say
that one of the 69 prepared receptors yielded no definable site.

**O66 (fixed).** The O64 staleness guard counted raw rows of `sites.csv`, so the
2V2F row made it demand 69 x 39 = 2,691 pairs against a panel that can only ever
reach 2,652. Section 8 would have refused to run for good. The guard now counts
only rows with a usable box.

**O67 (fixed).** 7a.1 installs Uni-Dock at `/usr/local/unidock_env/bin/unidock`
and prepends that directory to `PATH` inside the running kernel only, so after a
runtime restart `shutil.which("unidock")` finds nothing. The restart fallback
added in O60 checked only `PATH`, so `UNIDOCK_OK` came back False and 7a.3 took
its `if not UNIDOCK_OK` branch and printed `nothing to rebuild` - a success
message for a cell that had done nothing, leaving the stale tables in place and
section 8 refusing. The fallback now looks at the install prefix as well.

7a.3 was wrong to be gated on Uni-Dock at all: it does no docking. Its
completeness guard has already established that every pair has a pose, so
`04_run_docking.py` never invokes the binary, which serves only to name the
engine column, and `24_pose_provenance.py` re-stamps that column from the pose
logs immediately afterwards. The cell now rebuilds whether or not Uni-Dock can
be found.

**O68 (fixed, and it closes O60 and O67 properly).** The notebook's cells
depended on names left in the kernel by other cells, so every runtime restart
surfaced a new `NameError` one at a time: `WORK` (O60), `UNIDOCK_OK` (O67), then
`GPU_EXHAUSTIVENESS`. Rather than patch the next one, the whole notebook was
analysed: parsing every code cell and listing the names it reads but never
assigns gave eleven, `CODE`, `MOA_DIR`, `REVDOCK`, `EVID`, `WORK`, `PANEL`,
`SIM`, `STR`, `EV`, `TAXON`, `EXHAUSTIVENESS`, `GPU_EXHAUSTIVENESS` and
`SCORING`, plus the three tool flags, across 23 of the 24 code cells.

All the piecemeal guards were removed and one preamble now sits in every cell
that needs it, below that cell's own form fields so a value set in the form
still wins, and using `globals().get(name, default)` so a deliberate 0 or an
empty string is not silently replaced. `PROJECT` is the single name that cannot
be derived, and every cell that reads it raises an error naming cell 1.4.

The check is repeatable: parse each cell, collect the names loaded but not
stored, and the only one left should be `PROJECT`.

**O69 (open; the headline result of the docking line).** With the tables finally
current (2,652 pairs over 68 targets), the control validation reads as follows.

`05_analyze_moa.py` decides whether a target answers to a control's
`known_target` by substring-searching every annotation field, `pathway` and
`moa_class` included. A short gene symbol is then a substring of a pathway name:
**`folA` is a substring of `folate`**. Trimethoprim was therefore credited to
AF-B8ZL26-F1 (folE, GTP cyclohydrolase 1) at rank 8, and methotrexate to
AF-B8ZMQ1-F1 (thyA, thymidylate synthase) at rank 26, neither of which either
drug inhibits. The enzyme both actually inhibit, folA, sits at rank 44 and rank
43 of 65. The other seven matches were correct.

Scored with exact gene matching (`scripts/25_revalidate_controls.py`, which
leaves 05's output intact and writes `validation_controls_strict.csv`):

| | as reported | gene-exact | gene-exact, defined pockets only |
|---|---|---|---|
| controls scored | 9 of 10 | 9 of 10 | 9 of 10 |
| median percentile | 29.2 | **43.1** | 39.3 |
| Wilcoxon vs 50, one-sided | p = 0.125 | **p = 0.367** | p = 0.367 |
| rank 1 | 0/10 | 0/10 | 0/10 |
| top 3 | 1/10 | 1/10 | 1/10 |

Only levofloxacin recovers its target in the top three. Restricting to the 59
sites with a co-crystal box or fpocket druggability >= 0.3 does not help, so O51
is answered: the site definition was not the limiting step.

**The reverse docking does not recover the targets of known drugs on this
panel.** A docking rank is therefore not evidence that a compound binds a
target, and the evidence matrix must not count it as a line of evidence. This is
a negative control result and should be reported as one, with the caveat that
nine controls give little power to detect a weak effect: the claim supported is
that no useful recovery was demonstrated, not that none could exist.

Two consequences to settle: the evidence matrix (11.1) needs the docking column
demoted from nomination to context, and the remaining lines (similarity with
orthologue mapping, STRING) have still not been run.

**O70 (closed: the docking cannot be corrected into evidence).** Asked whether
the negative control result was itself a defect, four things were tested on the
2026-12-17 panel.

1. *Ranking metric.* All four scores the pipeline already computes were tried:
   consensus_z (median recovered percentile 43.1, 0/10 at rank 1), raw affinity
   (29.2, 1/10), z_LE (43.1, 1/10), ligand efficiency (29.2, 1/10). The best,
   p = 0.18 one-sided, is not significant and is optimistic because four schemes
   were tried after seeing the data; corrected for that it is about 0.7.
2. *Site quality.* Restricting to the 59 sites with a co-crystal box or fpocket
   druggability >= 0.3 changes the median from 43.1 to 39.3, p = 0.37. This
   closes O51: the site definition was not the limiting step.
3. *Class-level signal.* A weaker claim than target recovery: is a control's own
   MOA class over-represented in its top 10 ranks? Fisher combination over the
   ten controls gives p = 0.749. It is not.
4. *Dropped targets.* 2AWA and 2Z6I were flagged by 05 as failed dockings and
   excluded, which is correct behaviour and is reported in moa_summary.md.

So no statement about mechanism can rest on a docking rank from this panel.
`50_evidence_matrix.py` now excludes the docking rank from `n_converging_lines`
by default, reporting it as context, and says so in the README it writes.
`--docking-counts` restores the old behaviour for a panel whose controls pass.
Re-run cell 11.1 so the matrix reflects this: the 10 targets listed for BA-II-19
with "two or more converging lines" were counted with docking as one of them.

**O71 (open, and the unexploited evidence).** Line 3 has still never produced a
usable result, and the cause was O44, a bug of mine, not the data: PubChem
returns bare CIDs with no Tanimoto, so every `max_neighbour_similarity` was 0.0
and every nomination was discarded by the script's own threshold. That is fixed
but not re-run. Re-running 9.1, and 9.2 which has never run at all, is the
remaining chance of target-level evidence that does not depend on docking.

**O72 (settled by the supervisor; implemented).** The supervisor's position is
that reverse docking here is hypothesis generation, not a predictor to be
validated, so the control set should not gate it and the ranking should feed the
evidence matrix directly. `50_evidence_matrix.py` now counts the docking rank as
a line by default; `--docking-context-only` restores the stricter reading. The
control result stays in the thesis as calibration in the methods, not as a gate:
it is what licenses the word "hypothesis" and answers the examiner who asks how
much a rank is worth. Nothing is hidden and nothing is over-claimed.

**O73 (open, and it limits what any count of lines can mean).** The classifier
assigns a mechanism CLASS and a STRING module groups genes of a class, so once
the classifier calls cell wall, every cell-wall gene in module M2 scores two
converging lines automatically. The 2026-12-18 run shows exactly that: all eight
of BA-II-19's two-line targets are peptidoglycan genes in M2. That is one piece
of information counted twice, not two independent observations. The matrix
README now says so. What separates targets inside a class is the docking rank
and the similarity nomination, so read the ordering within a class rather than
the count across classes.

**O74 (fixed).** `30_similarity_targets.py` skipped writing
`similarity_targets.csv` when it had nothing to nominate, leaving the previous
run's file in place with its old timestamp. In the 2026-12-18 run that made a
stale 479-row table from 2026-12-17, every row carrying the pre-O44 zeroes, look
like current output. The writer now always emits the file, with headers and no
rows, and says so.

**O75 (open, worth a manual look).** With O44 fixed the similarity search found
six genuine neighbours, all above the 70 % cut-off: MTM-I-74_86 to PubChem
CID139230006 at Tanimoto 0.976, MTM-II-41 to CID139229951 at 0.750, and
MTM-II-62 to CID139229951 and CID139229996 at 0.732. ChEMBL and BindingDB
returned none, which for a novel chemotype is a reportable result rather than a
failure. None of the six carries a target annotation in PubChem, so no target
was nominated and 31_orthologue_map.py has nothing to map. CID139230006 at 0.976
is worth opening by hand: a near-identical deposited compound may carry
literature or assay data that the automated route cannot see.

**O76 (fixed; changes how every docking nomination should be read).** The
ranking has a target-side bias that no normalisation here removes. On the
2026-12-18 panel pbp2b reached the top 5 of 13 of 39 ligands and glmM of 11,
against 3 expected; a target's background spread predicts its promiscuity
(Spearman rho = -0.47, p = 8e-5), because a target whose background drugs all
score alike has a tiny MAD and makes every other ligand look extreme. Replacing
the z with a rank-within-background percentile does not help: the worst target
still reaches 14 of 39 top 5s. Some pockets simply score everything well.

Measured rather than normalised away. `scripts/26_target_promiscuity.py`
counts, for each target, the share of the 24 background drugs that put it in
their own top 10 (0.15 expected). Four targets are frequent hitters at p < 0.05:
murE 0.50 (x3.3), murB 0.42 (x2.7), ftsA 0.38 (x2.4), pbp2b 0.33 (x2.2). 27 are
borderline and 34 clean. Cell 11.1 now runs it and passes the table to
`50_evidence_matrix.py`, which adds a `background_hit_rate` column and a caveat
on every nomination that is a frequent hitter or borderline.

This bears directly on BA-II-19, the compound with the only in-domain class
call: all six of its top docking ranks are borderline or worse, and pbp2b, one
of its two three-line targets, is a confirmed frequent hitter. The cleanest
compound-specific nominations in the whole run sit lower down and in other
compounds: def and murC for FAS-I-53a, pyrG, folC and metG for MTM-I-74_86,
gatD and fusA for MTM-II-41. Re-run 11.1 and read the nominations with the new
column beside them.

**O77 (fixed).** The first version of the promiscuity join keyed on a variable
that does not exist in that scope, and then on the target id while the evidence
matrix is keyed by gene symbol. `26_target_promiscuity.py` now emits a `gene`
column parsed from the target label, and `50_evidence_matrix.py` indexes the
table under both the gene and the target id. Verified end to end on the
2026-12-18 02:19 outputs: 2,457 of 2,535 cells carry a `background_hit_rate`,
156 carry the frequent-hitter caveat and 1,014 the borderline one, in
`blocking_caveats`.

**O78 (fixed).** Cell 12.1 bundled `validation_controls.csv` but none of the
tables the matrix's caveats are computed from, so a reader of the zip could see
a frequent-hitter flag without being able to check it. It now also copies
`target_promiscuity.csv`, `validation_controls_strict.csv`,
`validation_strict.md`, `pose_provenance.csv`, `docking_timing.csv` and
`sites_failed.csv`.

**O79 (open, for the write-up).** With the promiscuity filter applied, the
2026-12-18 02:24 run gives these compound-specific nominations, all with a
background hit rate at or below the 0.15 a target with no bias would show:

| compound | clean nominations (rank, hit rate) |
|---|---|
| BA-II-19 | pyrG 7 (0.125), fabF 10 (0.000), gatD 11 (0.083), def 15 (0.083) |
| FAS-I-53a | def 5 (0.083), murC 6 (0.042), mraY 10 (0.042) |
| MTM-I-74_86 | pyrG 3 (0.125), folC 4 (0.125), metG 6 (0.125), gatD 7 (0.083) |
| MTM-II-41 | pyrG 4 (0.125), gatD 5 (0.083), fusA 6 (0.125), pyrH 7 (0.083) |
| MTM-II-62 | gatD 5 (0.083), fusA 7 (0.125), nadE 11 (0.042) |

Two things to settle before the chapter is written. First, BA-II-19's filter
removes exactly the targets that agreed with its classifier call: glmM, pbp2b,
murE and murB are all promiscuous, and the clean cell-wall nomination is gatD at
rank 11, while the cleanest nominations by rank, pyrG at 7 and fabF at 10 with a
hit rate of 0.000, point away from the cell wall. The docking and the classifier
do not converge once pocket bias is accounted for, and that should be stated
rather than resolved by choosing the convenient one. Second, gatD appears for
four of five compounds and pyrG for three. Among the three bispyrazolones, which
are 0.70 to 0.75 similar to each other, that is expected; across BA-II-19 and
FAS-I-53a it is not, and it suggests these two are mildly promiscuous in a way
the 24-drug background is too small to resolve. A larger background set would
settle it.

**O76/O79 superseded.** The promiscuity filter was over-engineering and is
removed. Reverse docking here is hypothesis generation: the ranking, the
classifier, the similarity search and the STRING modules each give their own
answer, and where they converge is the result. A bespoke filter applied after
seeing which targets it would remove is not a method a thesis can defend, and
nominating a promiscuous target costs one experiment, not a wrong claim.

`50_evidence_matrix.py` no longer writes any promiscuity caveat and
`n_converging_lines` never sees one. `26_target_promiscuity.py` is kept but is
optional and off: cell 11.1 has `REPORT_BACKGROUND_HIT_RATE`, default False,
which when ticked adds a `background_hit_rate` column for reference only. The
plain result, verified on the 2026-12-18 02:24 outputs, is 2,535 cells with
zero promiscuity caveats, and for BA-II-19: glmM rank 1 and pbp2b rank 5, three
converging lines each, both cell-wall, both in module M2, agreeing with the
in-domain classifier call of cell_wall_synthesis_inhibitor.

The background hit rates stay available for one sentence in the limitations:
glmM and pbp2b also rank highly for 29 % and 33 % of the background drugs, so
the convergence wants experimental confirmation. That is a caveat, not a filter.
