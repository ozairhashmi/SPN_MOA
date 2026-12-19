# Reverse docking (target fishing) for mechanism-of-action prediction

A pipeline that takes **active compounds** and a **panel of candidate protein
targets** and returns a ranked list of MOA hypotheses, with the per-target score
normalisation and the control-drug validation that make such a ranking
defensible.

Forward docking asks *how well does this compound bind this target?*
Reverse docking asks *which of these targets does this compound prefer?* —
which needs a different experiment: one ligand set against many receptors, with
scores made comparable **across** targets before anything is ranked.

Every script takes its receptors and ligands as arguments, so nothing here is
tied to a particular organism, target or compound series.

---

## Install

```bash
conda create -n revdock -c conda-forge python=3.11 \
    rdkit openbabel fpocket smina pymol-open-source numpy pandas matplotlib
conda activate revdock
pip install plip                     # interaction profiling (step 06)
```

AutoDock Vina itself: download a release binary from
<https://github.com/ccsb-scripps/AutoDock-Vina/releases> and put `vina` on your
`PATH`, or `conda install -c conda-forge vina`. Any Vina-compatible engine works
— pass it with `--vina-bin`:

| engine | `--vina-bin` | notes |
|---|---|---|
| AutoDock Vina 1.2.x | `vina` | the default; `--scoring vina\|vinardo\|ad4` |
| smina | `smina` | Vinardo and `--score_only` rescoring; needed for `--rescore` |
| QuickVina-W | `qvina-w` | faster, blind-docking oriented |
| gnina | `gnina` | CNN rescoring; needs its own binary and ideally a GPU |

**One environment gotcha.** Importing RDKit and Open Babel's Python bindings in
the same process can segfault on some builds. The scripts avoid it: `02` uses
RDKit and calls `obabel` as a subprocess, and `06` uses PLIP (which imports Open
Babel) without RDKit. Keep that split if you extend them.

Minimum for steps 01–05: `rdkit`, `openbabel`, one docking engine.
`fpocket` is needed only for apo targets, `plip` only for step 06, `matplotlib`
only for step 07.

---

## Quick start

```bash
cd reverse_docking

# 1. receptors: PDB IDs, local files, a folder, or a list file -- any mix
python scripts/01_prepare_receptors.py \
    --receptors examples/targets_spyogenes_curated.txt \
    --site auto --outdir work

# 2. ligands: a CSV with id,smiles[,role,mic_uM,known_target]
python scripts/02_prepare_ligands.py --ligands examples/compounds.csv --outdir work

# 3. one Vina config per receptor
python scripts/03_make_configs.py --sites work/sites.csv --outdir work \
    --exhaustiveness 16 --seed 42

# 4. cross-dock everything (this is the long step)
python scripts/04_run_docking.py --outdir work --vina-bin vina --jobs 8

# 5. normalise per target, rank targets, validate against the controls
python scripts/05_analyze_moa.py --outdir work \
    --annotations examples/target_annotations.csv

# 6. interactions for the top targets
python scripts/06_profile_interactions.py --outdir work --top-targets 5 --roles active

# 7. figures
python scripts/07_make_figures.py --outdir work --width page
```

`run_all.sh` does the same with the paths in one place.

---

## Swapping in your own receptors and ligands

**Receptors** — `--receptors` accepts, in any mix:

```bash
--receptors 8XF8 3FN5 2OHO              # PDB IDs, downloaded from RCSB
--receptors ./my_structures             # a folder of .pdb / .cif
--receptors models/AF-Q5XCX7.pdb        # single files
--receptors panel.csv.ids.txt           # a list file, one per line
```

**Ligands** — `--ligands` accepts:

```bash
--ligands compounds.csv                 # id,smiles[,role,mic_uM,known_target,note]
--ligands "CCO" "c1ccccc1C(=O)O"        # bare SMILES
--ligands actives.sdf ./more_sdfs       # 3D files and folders
--ligands library.smi                   # SMILES file, "<smiles> <id>" per line
```

**Binding sites** — `--site` controls where the box goes:

| value | meaning |
|---|---|
| `auto` *(default)* | the largest co-crystallised ligand or cofactor; falls back to fpocket for apo structures |
| `ligand:STI` | a named HETATM residue |
| `fpocket` | top pocket by fpocket druggability score (`--fpocket-rank 2` for the next) |
| `center:12.3,4.5,-7.8` | coordinates you supply |
| `residues:A:63,A:137` | centroid of named residues |

Box edges default to the reference ligand's extent + `--box-pad` on each side,
clamped to `--box-min` / `--box-max`; `--box-size 24` forces a cube.

---

## The three roles, and why they matter

`compounds.csv` has a `role` column. It is the heart of the method.

| role | what it is for |
|---|---|
| `active` | the compounds whose mechanism you want to predict |
| `background` | 20–30 structurally diverse compounds assumed inactive, used to build each target's null score distribution |
| `control` | drugs with a **known** target, used to measure whether the ranking works |

**Background.** A large hydrophobic pocket gives every ligand a good score, so
raw affinity ranks targets by pocket size, not by preference. Step 05 converts
each score to a z-score against that target's own background distribution, so
the question becomes *does this compound bind this target better than an
arbitrary drug-like molecule does?* Fewer than ~8 background compounds makes the
z-score unstable; 05 warns when a target falls below `--min-background`.

**Controls.** Each control's `known_target` column is matched against the target
names and the annotation table, and step 05 reports the rank its known target
reached. If trimethoprim does not put dihydrofolate reductase near the top, the
ranking for your actives means nothing either. Report this number — it is the
only accuracy estimate the method has.

---

## Three levels of answer, and choosing between them

Step 05 reports the MOA prediction at three levels. They are not alternatives
you have to pick blind: the agreement test tells you which one the data support.

| level | file | assumes |
|---|---|---|
| **per compound** | `per_ligand_ranking.csv`, `fig_heatmap.png` | nothing — each compound ranked independently |
| **per group** | `target_ranking_<group>.csv`, `mechanism_groups.csv` | the compounds within a group share a mechanism |
| **pooled** | `target_ranking.csv`, `fig_ranking.png` | the whole active series shares one mechanism |

The per-compound ranking is always valid; it is the default thing to report.
Pooling is a claim, and a series of several chemotypes rarely earns it.

### The agreement test

05 correlates every pair of actives by how they rank the panel (Spearman rho
over the shared targets, with a permutation p-value), writes
`mechanism_agreement.csv` and `fig_agreement.png`, and states a verdict in
`moa_summary.md`:

- **mean rho < 0.3** — the compounds rank the panel differently. Report
  per-compound mechanisms; do not pool.
- **0.3–0.6** — mixed. Pool only within groups.
- **> 0.6** — consistent; a shared mechanism is supportable and the pooled
  ranking is interpretable.

Correlated rankings are *consistent with* a shared mechanism, not proof of one:
compounds of similar size and polarity can rank a panel alike for purely
physicochemical reasons. The permutation p-value guards against reading a
correlation out of a small panel, and below ~10 shared targets 05 warns that rho
is unstable.

### Forming groups

Three ways, chosen with `--group-by`:

**By chemical structure (the default)** — the actives are clustered on Morgan
fingerprints and Tanimoto similarity, so one chemotype becomes one group and a
compound with no close neighbour forms a group of its own:

```bash
python scripts/05_analyze_moa.py --outdir work --group-by structure --tanimoto-cut 0.4
```

Every compound still gets its own ranking in `per_ligand_ranking.csv`; the
groups are an extra level, not a replacement. Pairwise similarities are written
to `structure_similarity.csv` so the clustering is auditable. Needs RDKit and a
`smiles` column in `ligands.csv`; without them 05 falls back to rank agreement.

**You declare them instead** — put a distinct role label on each chemotype in
`compounds.csv` and list them all:

```bash
# compounds.csv: role = active_pyrazolone | active_chalcone | active_thiosemicarbazide
python scripts/05_analyze_moa.py --outdir work \
    --active-role active_pyrazolone active_chalcone active_thiosemicarbazide
```

Every listed role counts as an active, so the pooled ranking still covers all of
them, and one `target_ranking_<role>.csv` is written per group.

**The data decide** — cluster the actives on the agreement matrix:

```bash
python scripts/05_analyze_moa.py --outdir work --group-by agreement --agreement-cut 0.5
```

With `--group-by auto` (the default) 05 uses your declared roles when you gave
more than one, else structure, else rank agreement. `--group-by none` suppresses
groups.

Re-grouping needs no re-docking: 05 only reads `docking_best.csv`, so trying
several groupings costs seconds.

A caveat on control choice: very small, very polar drugs (fosfomycin, MW 138;
D-cycloserine, MW 102) are outside the range docking scoring functions handle,
and they usually fail to recover their targets for that reason rather than
because the panel is wrong. Judge recovery on the drug-like controls.

---

## Two things that quietly break a run

**Annotations must cover every target, AlphaFold ones included.** Control
recovery works by matching each control's `known_target` text against the target
name and the annotation table. A target with no annotation row has only its
identifier to match on, so `AF-A0A0H2UUM4` will never match "dihydrofolate
reductase" and the control is reported as *not in panel* — which reads like a
failed validation when in fact the test never ran. `--annotations` takes several
files, so pass the PDB annotations and the AlphaFold ones together:

```bash
python scripts/05_analyze_moa.py --outdir work \
    --annotations examples/target_annotations.csv examples/target_annotations_af.csv
```

A panel CSV written by `00_build_target_panel.py` can be passed straight in.
Write `known_target` as a comma-separated list that includes the gene symbol
(`enoyl-ACP reductase, fabK, fabI`); 05 also matches the annotation's `gene`
column against single words in the pattern.

**A panel usually holds the same protein several times.** The PDB has three
*S. pyogenes* sortase structures, four GAPDHs, two enolases, two streptopains
and two C5a peptidases. A compound that likes one sortase likes all three, so
the protein is effectively counted three times and the consensus looks stronger
than it is. 05 collapses this by default: it reads each receptor's sequence
from `sites.csv`, groups structures at `--identity-cut` (default 0.90 identity),
and lets each protein be represented by its best-scoring structure for each
ligand — ensemble-docking semantics, so the protein is ranked once rather than
N times. An experimental structure is preferred as representative, so an
AlphaFold model only stands for a protein with no solved structure. The mapping
is written to `target_duplicates.csv`, and `--no-collapse-duplicates` turns it
off. Keeping every structure in the panel is deliberate: more conformers is
better sampling, and the redundancy is a reporting problem, not a docking one,
so it is fixed at analysis time without re-docking.

**Positive affinities are artifacts, not weak binding.** A score above zero
means the ligand never fitted the box. 05 excludes those poses from the target's
null distribution and from its rankings, and flags a whole target only when its
mean affinity is weaker than `--max-affinity` (default −2 kcal/mol) or more than
`--max-failed-frac` of its poses failed. A flagged target is left out of the
rankings — a protein whose poses never fitted the box has no meaningful score,
and leaving it in puts an artifact in your top ten. `--keep-failed` ranks them
anyway, marked by a `qc_flag` column. A flagged target usually needs a larger
`--box-size` in 01, not deleting.

---

## Outputs

```
work/
  receptors/<T>.pdb, <T>.pdbqt    cleaned receptor + Vina input
  sites.csv                       box centre, size and site provenance per target
  receptor_hetatms.csv            every HETATM kept or dropped, and why
  ligands/<L>.sdf, <L>.pdbqt      3D conformer + Vina input
  ligands.csv                     roles, descriptors, paths
  configs/<T>.txt                 Vina config per target
  poses/<T>__<L>.pdbqt            docked poses
  logs/<T>__<L>.log               engine output
  docking_raw.csv                 every pose of every pair
  docking_best.csv                best pose per pair, ligand efficiency, rescores
  zscores.csv                     normalised scores, per target and per function
  per_ligand_ranking.csv          each ligand's own target ranking
  mechanism_agreement.csv         pairwise rank correlation between the actives
  structure_similarity.csv        pairwise Tanimoto similarity between the actives
  target_duplicates.csv           which structures were merged into one protein
  mechanism_groups.csv            which compound fell in which group
  target_ranking_<group>.csv      consensus ranking within one group
  target_ranking.csv              pooled ranking across all actives
  validation_controls.csv         recovered rank of each control's known target
  moa_summary.md                  the above in prose, with the caveats
  complexes/<T>__<L>.pdb          receptor + pose, PLIP-ready
  interactions.csv                one row per detected interaction
  interaction_fingerprint.csv     ligand x residue|type occupancy matrix
  interaction_counts.csv          interaction-type tally per complex
  figures/fig_*.png               publication-grade figures
```

### How targets are ranked

1. Best pose per target × ligand pair.
2. Optional rescoring of that pose with further scoring functions
   (`04 --rescore vina,vinardo,ad4_scoring`, smina), which damps the bias of any
   single function.
3. Per target, each score becomes a z-score against the background set
   (`--zscore robust` uses median and MAD, the default, and tolerates outliers;
   `standard` uses mean and SD).
4. `consensus_z` averages the z-scores over the scoring functions.
   Negative = binds better than the background. Ligand efficiency
   (`-ΔG / heavy atoms`) is carried alongside so size effects stay visible.
5. Targets are ranked per active. Those per-compound rankings are the primary
   result. They are combined by **rank product** — a target must do well for the
   whole group, not one compound — within each group and across all actives,
   but only the groupings the agreement test supports are worth reporting.

---

## The bundled *S. pyogenes* example

`examples/` holds a worked panel, built from **all 465 *S. pyogenes* entries in
the RCSB PDB** (December 2026), mapped to UniProt and deduplicated to one
representative structure per protein (186 distinct proteins).

| file | contents |
|---|---|
| `targets_spyogenes_all.csv` | all 186 proteins, with `category`, `include` and a rationale per row |
| `targets_spyogenes_curated.csv` | the 66 enzyme-like, MOA-relevant ones |
| `targets_spyogenes_curated.txt` | the same as a bare PDB ID list for `--receptors` |
| `target_annotations.csv` | target → UniProt + description, for readable labels and control matching |
| `compounds.csv` | 5 actives with MICs, 10 control antibacterials, 24 background drugs |
| `essential_targets.csv`, `essential_targets_uniprot.txt` | 29 classic antibacterial targets **absent** from the PDB panel |

**Read this before using the panel as it stands.** The experimental structure set
for this organism is skewed towards what crystallised: Cas9 alone accounts for
141 of the 465 entries, and much of the rest is superantigens, surface antigens
and pilins. It contains *no* dihydrofolate reductase, MurA–MurF, gyrase,
topoisomerase IV, FabK, alanine racemase or PBP. So:

- the classic antibacterial targets cannot be ranked, because they are not there;
- the control drugs cannot recover their targets, so a PDB-only run has **no
  measurable accuracy**.

Close the gap with AlphaFold models before trusting any ranking:

```bash
python scripts/00_build_target_panel.py \
    --alphafold-from examples/essential_targets_uniprot.txt \
    --model-dir models --out af_panel.csv

python scripts/01_prepare_receptors.py --receptors models \
    --site fpocket --outdir work          # AlphaFold models are apo
```

What the panel *does* contain is worth keeping: MurT/GatD (lipid II amidation, a
validated target), GacA/RmlD (essential dTDP-rhamnose synthesis), sortase A,
SpeB/streptopain, SpyCEP, C5a peptidase, glutamate racemase, IMP dehydrogenase,
uridylate kinase, DltA, NAD synthetase, peptidyl-tRNA hydrolase and DNA
polymerase III β.

`00_build_target_panel.py` rebuilds all of this for any organism:

```bash
python scripts/00_build_target_panel.py --organism "Staphylococcus aureus" \
    --max-resolution 2.5 --out sa_panel.csv
```

---

## Reproducibility

Every stage writes a CSV keyed by target and ligand, so each step can be rerun
alone. Seeds are fixed (`--seed`, default 42) in both conformer generation and
docking. `04` skips pairs whose pose file already exists, so an interrupted run
resumes. `sites.csv` records how each box was chosen, and
`receptor_hetatms.csv` records every heteroatom kept or dropped — the two
decisions reviewers ask about most.

Scale: runtime is `n_targets × n_ligands` docking runs. At exhaustiveness 16 and
a 24 Å box, a 20-heavy-atom ligand takes roughly 10–15 s per core, a
35-heavy-atom one 30–60 s. A 66-target × 39-ligand panel is ~2,500 runs: about
2 h on 8 cores at exhaustiveness 8, closer to 6 h at 16. Screen at 8, then
re-dock the top targets at 32 for the poses you will show.

---

## Limits worth stating in a paper

- Docking ranks hypotheses. A top-ranked target is a candidate for a
  biochemical assay, not a mechanism. Report the control-recovery number
  alongside any ranking.
- Different chemotypes need not share a mechanism. Report the agreement result
  before any pooled ranking, and prefer per-compound rankings when the actives
  disagree.
- Only proteins in the panel can be found; the result is a statement about the
  panel, not about the proteome.
- Receptors are rigid: no induced fit, no explicit water, no membrane.
- Scoring functions are trained mostly on soluble, drug-like complexes; metal
  sites, covalent inhibitors and very polar ligands are handled badly.
- AlphaFold models are apo and their side chains are not in a holo conformation;
  check per-residue pLDDT in the pocket before trusting a pose.
