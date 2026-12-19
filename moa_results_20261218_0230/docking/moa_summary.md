# Reverse-docking MOA prediction

- targets screened: **65** distinct protein(s), after merging 1 redundant structure(s) merged into 1 protein(s)
- actives: **5** (BA-II-19, FAS-I-53a, MTM-I-74_86, MTM-II-41, MTM-II-62)
- background ligands for normalisation: **24**
- z-score: **robust**, ranked on **consensus_z**
- **2 target(s) flagged as failed dockings** (2AWA, 2Z6I); their rows carry `qc_flag`. They are left out of the rankings; `--keep-failed` ranks them anyway. Re-run those targets with a larger `--box-size` in 01.

## Does the ranking work? (control recovery)

10 control(s); known target recovered at rank 1 for **0**, within the top 3 for **1**.

| control | known target | best rank | of | percentile |
|---|---|---|---|---|
| D-cycloserine | alanine racemase, D-alanine--D-alanine ligase, alr, ddl | 18 | 65 | 27.7 |
| benzylpenicillin | penicillin binding protein, pbpX, pbp2X | 48 | 65 | 73.8 |
| ciprofloxacin | DNA gyrase, topoisomerase 4, gyrA, parC | 10 | 65 | 15.4 |
| fosfomycin | carboxyvinyltransferase, murA | 19 | 65 | 29.2 |
| levofloxacin | DNA gyrase, topoisomerase 4, gyrA, parC | 3 | 65 | 4.6 |
| methotrexate | dihydrofolate reductase, folA, dyr, dfr | 26 | 65 | 40.0 |
| novobiocin | DNA gyrase subunit B, gyrB | 56 | 65 | 86.2 |
| sulfamethoxazole | dihydropteroate synthase, folP | 28 | 65 | 43.1 |
| triclosan | enoyl-[acyl-carrier-protein] reductase, fabK, fabI | not in panel | 65 | - |
| trimethoprim | dihydrofolate reductase, folA, dyr, dfr | 8 | 65 | 12.3 |

Median recovered percentile: **29.2%** (50% would be chance).

## Do the actives share a mechanism?

Pairwise Spearman correlation between the actives' target rankings over 65 shared targets; mean rho = **0.2169**, 1/10 pair(s) at rho >= 0.5.

| compound A | compound B | rho | p (perm) |
|---|---|---|---|
| MTM-I-74_86 | MTM-II-62 | 0.5092 | 0.000 |
| MTM-I-74_86 | MTM-II-41 | 0.3949 | 0.003 |
| MTM-II-41 | MTM-II-62 | 0.366 | 0.002 |
| BA-II-19 | FAS-I-53a | 0.3604 | 0.004 |
| BA-II-19 | MTM-II-62 | 0.2326 | 0.075 |
| BA-II-19 | MTM-I-74_86 | 0.1649 | 0.185 |
| FAS-I-53a | MTM-II-41 | 0.0965 | 0.439 |
| BA-II-19 | MTM-II-41 | 0.0909 | 0.470 |
| FAS-I-53a | MTM-I-74_86 | -0.0056 | 0.966 |
| FAS-I-53a | MTM-II-62 | -0.0409 | 0.735 |

**The actives do not rank the panel alike.** Treat them as separate mechanisms: use the per-compound rankings, and do not report the pooled rank product as a single mechanism for the series.

Correlated rankings are consistent with a shared mechanism; they do not establish one, since compounds of similar size and polarity can rank a panel alike for purely physicochemical reasons.

## Group-wise ranking (structure)

**chemotype1** (MTM-I-74_86, MTM-II-41, MTM-II-62) -> top target: 1PSZ (psaA; Manganese ABC transporter substrate-binding lipoprotein PsaA) (rank product 1.0, mean z -3.7018)  [`target_ranking_chemotype1.csv`]
**chemotype2** (BA-II-19) -> top target: AF-B8ZLM2-F1 (glmM; Phosphoglucosamine mutase) (rank product 1.0, mean z -2.4591)  [`target_ranking_chemotype2.csv`]
**chemotype3** (FAS-I-53a) -> top target: 2WAD (pbp2b; Penicillin-binding protein 2B) (rank product 1.0, mean z -3.0386)  [`target_ranking_chemotype3.csv`]

## Pooled ranking across all 5 actives (top 10)

_Read this with the agreement result above: pooling assumes one mechanism for the whole series._

| # | target | rank product | mean z | best z | mean affinity |
|---|---|---|---|---|---|
| 1 | AF-B8ZLM2-F1 (glmM; Phosphoglucosamine mutase) | 3.728 | -2.6508 | -3.4082 | -7.659 |
| 2 | 1PSZ (psaA; Manganese ABC transporter substrate-binding lipoprotein PsaA) | 4.196 | -2.4381 | -4.215 | -6.751 |
| 3 | 2WAD (pbp2b; Penicillin-binding protein 2B) | 4.743 | -2.6383 | -3.2749 | -8.555 |
| 4 | 4ZGH (ply; Pneumolysin) | 7.036 | -2.2019 | -4.0331 | -6.827 |
| 5 | 6FQB (gatD; Lipid II isoglutaminyl synthase (glutamine-hydrolyzing) subunit GatD) | 7.58 | -2.1691 | -3.6498 | -6.872 |
| 6 | AF-Q8DQY0-F1 (pyrG; CTP synthase) | 8.254 | -2.0948 | -3.7519 | -7.408 |
| 7 | AF-B8ZNX4-F1 (coaD; Phosphopantetheine adenylyltransferase) | 9.692 | -2.0727 | -3.9481 | -8.034 |
| 8 | 2VVZ (nanA; Sialidase A) | 11.459 | -1.9309 | -3.4594 | -7.657 |
| 9 | AF-B8ZNW7-F1 (rpoB; DNA-directed RNA polymerase subunit beta) | 14.844 | -0.653 | -3.3267 | -6.367 |
| 10 | AF-B8ZL54-F1 (mraY; Phospho-N-acetylmuramoyl-pentapeptide-transferase) | 15.794 | -1.7338 | -3.2502 | -7.072 |

Per-compound rankings, which assume nothing about a shared mechanism, are in `per_ligand_ranking.csv`.

## Caveats

- Docking ranks hypotheses; it does not establish a mechanism. A top-ranked
  target is a candidate for biochemical testing, not a result.
- Only proteins in the panel can be found. A target absent from the panel
  cannot be ranked, so the list is a statement about the panel, not the proteome.
- Scores are normalised per target against the background set, which removes
  most of the pocket-size bias but not all of it; ligand efficiency (`z_LE`)
  is reported alongside so size effects stay visible.
- Rigid receptors: no induced fit, and no explicit water or membrane.
