# Direct MOA prediction

> **Version mismatch.** The forest was fitted under scikit-learn 1.6.1 and these predictions were produced under 1.9.1. Unpickling across versions can change predicted probabilities, and a call with a small margin can flip. Re-run under scikit-learn==1.6.1 before quoting any of this.

Every compound is assigned the most likely of the five classes. No compound is rejected and no Misc class is emitted: the purpose is hypothesis generation, so the confidence in each call is reported beside it rather than used to suppress it.

Training set: 3784 compounds. Fifth-percentile nearest-neighbour similarity within the training set: 0.4513. A compound below that is outside the region the model was fitted on, and its call is an extrapolation. It is still reported.

| rank | id | predicted MOA | P | margin | runner-up | norm. entropy | max Tanimoto | in domain | NN agrees | class precision |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | BA-II-19 | cell_wall_synthesis_inhibitor | 0.396 | 0.140 | DNA_synthesis_inhibitor (0.256) | 0.836 | 0.522 | yes | yes | 1.0 [0.722, 1.000] |
| 2 | FAS-I-53a | folate_pathway_inhibitor | 0.366 | 0.100 | RNA_synthesis_inhibitor (0.266) | 0.844 | 0.364 | no | no | 0.9952 [0.983, 0.999] |
| 3 | MTM-I-74_86 | RNA_synthesis_inhibitor | 0.382 | 0.092 | folate_pathway_inhibitor (0.290) | 0.772 | 0.284 | no | no | 0.9485 [0.912, 0.970] |
| 4 | MTM-II-62 | DNA_synthesis_inhibitor | 0.350 | 0.058 | folate_pathway_inhibitor (0.292) | 0.833 | 0.304 | no | no | 0.8465 [0.797, 0.886] |
| 5 | MTM-II-41 | DNA_synthesis_inhibitor | 0.350 | 0.056 | RNA_synthesis_inhibitor (0.294) | 0.811 | 0.258 | no | no | 0.8465 [0.797, 0.886] |

## What each label is worth

Precision of each class on the held-out test set, with a Wilson 95 % interval. A class called only a handful of times in testing has a wide interval whatever its point estimate.

| predicted class | test calls | precision | 95 % CI |
|---|---|---|---|
| folate_pathway_inhibitor | 419 | 0.995 | [0.983, 0.999] |
| DNA_synthesis_inhibitor | 254 | 0.846 | [0.797, 0.886] |
| RNA_synthesis_inhibitor | 233 | 0.948 | [0.912, 0.970] |
| protein_synthesis_inhibitor | 12 | 1.000 | [0.758, 1.000] |
| cell_wall_synthesis_inhibitor | 10 | 1.000 | [0.722, 1.000] |

## Reading the numbers

- **margin** separates a preference from a tie. With five classes the uniform probability is 0.20, so a top probability near 0.2 to 0.3 with a margin below about 0.05 is a tie dressed as a prediction.
- **normalised entropy** is 0 for a one-class distribution and 1 for a uniform one.
- **nearest_neighbour_agrees** is an independent check: it asks whether the single closest training compound carries the predicted label. Agreement does not make the call right, but disagreement at high similarity is a reason to prefer the runner-up.
- **stability_modal_fraction** is the share of randomised SMILES spellings of the same molecule that give the same top class, with the descriptor rounding switched off. Anything below 1.0 means the call changes with how the structure was written, which is a property of the model's split thresholds and not of the compound. **on_split_threshold** asks the same question directly: each descriptor is nudged by one part in a million million, up and down, and the column is true if any nudge changes the top class. **knife_edge_descriptors** names the descriptors on which that happens. **call_is_reproducible** is true only when every spelling agrees *and* agrees with the reported call; a compound whose spellings agree with each other but not with the reported call sits on a split threshold and has no stable class. Predictions reported above use rounded descriptors, so they are at least deterministic; rounding fixes reproducibility, not confidence.
- **hypothesis_rank** orders compounds by margin, by how far inside the domain they sit, and by nearest-neighbour agreement. It orders effort; it does not gate anything.
