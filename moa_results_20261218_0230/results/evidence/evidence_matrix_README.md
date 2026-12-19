# Evidence matrix: how to read it

Every row is one compound against one target. Each line of evidence keeps its own columns and its own units. There is no composite score, because a single number would read as a target assignment and nothing in this table can support one.

## Lines run in this build

| line | status |
|---|---|
| docking | run |
| similarity | NOT RUN |
| string | run |
| moa_classifier | run |
| triage | run |

A line that was not run is recorded as `not run`, which is different from a line that was run and found nothing.

## Support thresholds

| line | moderate | strong |
|---|---|---|
| docking | rank <= 10 and consensus z <= -1.0 | rank <= 5 and z <= -1.5 |
| similarity | nearest neighbour Tanimoto >= 0.45 | >= 0.60 |
| STRING | in a module with >= 2 other nominated targets | - |
| MOA classifier | predicted class matches the target's class, with margin >= 0.05, reproducible across SMILES spellings, and the compound inside the training domain | - |

Below Tanimoto 0.40 the similarity-property assumption that licenses similarity inference does not hold, and the nomination is reported as being below the floor rather than as weak support.

## What `support_level` means, and does not

**On independence.** The classifier assigns a mechanism CLASS and the STRING module groups genes of a class, so once the classifier calls a class, every target of that class inside the matching module scores two lines automatically. That is one piece of information counted twice, not two independent observations. What distinguishes targets within a class is the docking rank and the similarity nomination; read the ordering within a class, not the count.

`n_converging_lines` counts how many independent lines reached at least moderate support. Convergence raises the priority of a hypothesis for experimental test. It does not assign a target: all four lines share the assumption that activity is mediated by a single protein, so they can agree and still all be wrong about a compound whose activity is not target-mediated. That is what `blocking_caveats` is for, and a row with a blocking caveat should not be promoted however many lines converge.

Confirming a hypothesis needs an experiment this pipeline does not do: enzyme inhibition against the purified protein, resistant-mutant selection with whole-genome sequencing, or target overexpression and the corresponding shift in MIC.
