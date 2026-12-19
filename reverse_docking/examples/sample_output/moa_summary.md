# Reverse-docking MOA prediction

- targets screened: **2**
- actives: **5** (BA-II-19, FAS-I-53a, MTM-I-74, MTM-II-41, MTM-II-62)
- background ligands for normalisation: **4**
- z-score: **robust**, ranked on **consensus_z**

## Does the ranking work? (control recovery)

1 control(s); known target recovered at rank 1 for **0**, within the top 3 for **0**.

| control | known target | best rank | of | percentile |
|---|---|---|---|---|
| trimethoprim | dihydrofolate reductase, folA, dyr, dfr | not in panel | 2 | - |

## Top 2 candidate targets for the actives

| # | target | rank product | mean z | best z | mean affinity |
|---|---|---|---|---|---|
| 1 | 1ZFJ (INOSINE MONOPHOSPHATE DEHYDROGENASE) | 1.149 | -2.3677 | -3.2409 | -7.08 |
| 2 | 3FN5 (Sortase A) | 1.741 | -1.745 | -2.7618 | -7.718 |

## Caveats

- Docking ranks hypotheses; it does not establish a mechanism. A top-ranked
  target is a candidate for biochemical testing, not a result.
- Only proteins in the panel can be found. A target absent from the panel
  cannot be ranked, so the list is a statement about the panel, not the proteome.
- Scores are normalised per target against the background set, which removes
  most of the pocket-size bias but not all of it; ligand efficiency (`z_LE`)
  is reported alongside so size effects stay visible.
- Rigid receptors: no induced fit, and no explicit water or membrane.
