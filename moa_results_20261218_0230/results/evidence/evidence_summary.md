# Evidence summary per compound

## BA-II-19

- MIC 31.25 uM; implied ligand efficiency 0.279; alerts: thiosemicarbazide
- MOA class: cell_wall_synthesis_inhibitor (P 0.376, margin 0.106, runner-up DNA_synthesis_inhibitor; nearest training neighbour Tanimoto 0.5217, in domain: True)

10 target(s) with two or more converging lines:

| target | lines | docking rank | nearest neighbour | module | caveats |
|---|---|---|---|---|---|
| glmM | 3 | 1 |  | M2 | chelator alert: exclude a metal-dependent mechanism first; high aggregation risk: re-test with detergent |
| pbp2b | 3 | 5 |  | M2 | chelator alert: exclude a metal-dependent mechanism first; high aggregation risk: re-test with detergent |
| ligA | 2 | 2 |  | M1 | chelator alert: exclude a metal-dependent mechanism first; high aggregation risk: re-test with detergent |
| rpoB | 2 | 4 |  | M1 | chelator alert: exclude a metal-dependent mechanism first; high aggregation risk: re-test with detergent |
| glmU | 2 | 6 |  |  | chelator alert: exclude a metal-dependent mechanism first; high aggregation risk: re-test with detergent |
| pyrG | 2 | 7 |  | M1 | chelator alert: exclude a metal-dependent mechanism first; high aggregation risk: re-test with detergent |
| parC | 2 | 8 |  | M1 | chelator alert: exclude a metal-dependent mechanism first; high aggregation risk: re-test with detergent |
| fabF | 2 | 10 |  | M3 | chelator alert: exclude a metal-dependent mechanism first; high aggregation risk: re-test with detergent |
| murB | 2 | 14 |  | M2 | chelator alert: exclude a metal-dependent mechanism first; high aggregation risk: re-test with detergent |
| murE | 2 | 17 |  | M2 | chelator alert: exclude a metal-dependent mechanism first; high aggregation risk: re-test with detergent |

## D-cycloserine


No target reached two converging lines. The evidence supports no mechanism hypothesis for this compound beyond the single-line nominations listed in evidence_matrix.csv.

## FAS-I-53a

- MIC 31.25 uM; implied ligand efficiency 0.323; alerts: michael_acceptor_enone; nitroaromatic
- MOA class: folate_pathway_inhibitor (P 0.35, margin 0.078, runner-up RNA_synthesis_inhibitor; nearest training neighbour Tanimoto 0.3636, in domain: False)

6 target(s) with two or more converging lines:

| target | lines | docking rank | nearest neighbour | module | caveats |
|---|---|---|---|---|---|
| pbp2b | 2 | 1 |  | M2 | covalent/Michael alert: exclude thiol reactivity first; redox alert: exclude peroxide generation first |
| glmM | 2 | 2 |  | M2 | covalent/Michael alert: exclude thiol reactivity first; redox alert: exclude peroxide generation first |
| nanA | 2 | 3 |  | M4 | covalent/Michael alert: exclude thiol reactivity first; redox alert: exclude peroxide generation first |
| rpoB | 2 | 4 |  | M1 | covalent/Michael alert: exclude thiol reactivity first; redox alert: exclude peroxide generation first |
| def | 2 | 5 |  | M3 | covalent/Michael alert: exclude thiol reactivity first; redox alert: exclude peroxide generation first |
| murC | 2 | 6 |  | M2 | covalent/Michael alert: exclude thiol reactivity first; redox alert: exclude peroxide generation first |

## MTM-I-74_86

- MIC 250.0 uM; implied ligand efficiency 0.137; alerts: nitroaromatic; bis_pyrazolone_methine
- MOA class: RNA_synthesis_inhibitor (P 0.388, margin 0.116, runner-up DNA_synthesis_inhibitor; nearest training neighbour Tanimoto 0.2838, in domain: False)

7 target(s) with two or more converging lines:

| target | lines | docking rank | nearest neighbour | module | caveats |
|---|---|---|---|---|---|
| psaA | 2 | 1 |  | M4 | chelator alert: exclude a metal-dependent mechanism first; redox alert: exclude peroxide generation first; high aggregation risk: re-test with detergent; implied ligand efficiency 0.137 is too low for a specific 1:1 interaction |
| pyrG | 2 | 3 |  | M1 | chelator alert: exclude a metal-dependent mechanism first; redox alert: exclude peroxide generation first; high aggregation risk: re-test with detergent; implied ligand efficiency 0.137 is too low for a specific 1:1 interaction |
| folC | 2 | 4 |  | M3 | chelator alert: exclude a metal-dependent mechanism first; redox alert: exclude peroxide generation first; high aggregation risk: re-test with detergent; implied ligand efficiency 0.137 is too low for a specific 1:1 interaction |
| pbp2b | 2 | 5 |  | M2 | chelator alert: exclude a metal-dependent mechanism first; redox alert: exclude peroxide generation first; high aggregation risk: re-test with detergent; implied ligand efficiency 0.137 is too low for a specific 1:1 interaction |
| fabZ | 2 | 8 |  | M3 | chelator alert: exclude a metal-dependent mechanism first; redox alert: exclude peroxide generation first; high aggregation risk: re-test with detergent; implied ligand efficiency 0.137 is too low for a specific 1:1 interaction |
| map | 2 | 9 |  | M1 | chelator alert: exclude a metal-dependent mechanism first; redox alert: exclude peroxide generation first; high aggregation risk: re-test with detergent; implied ligand efficiency 0.137 is too low for a specific 1:1 interaction |
| murG | 2 | 10 |  | M2 | chelator alert: exclude a metal-dependent mechanism first; redox alert: exclude peroxide generation first; high aggregation risk: re-test with detergent; implied ligand efficiency 0.137 is too low for a specific 1:1 interaction |

## MTM-II-41

- MIC 250.0 uM; implied ligand efficiency 0.133; alerts: bis_pyrazolone_methine
- MOA class: DNA_synthesis_inhibitor (P 0.364, margin 0.074, runner-up RNA_synthesis_inhibitor; nearest training neighbour Tanimoto 0.2581, in domain: False)

8 target(s) with two or more converging lines:

| target | lines | docking rank | nearest neighbour | module | caveats |
|---|---|---|---|---|---|
| psaA | 2 | 1 |  | M4 | chelator alert: exclude a metal-dependent mechanism first; high aggregation risk: re-test with detergent; implied ligand efficiency 0.133 is too low for a specific 1:1 interaction |
| ply | 2 | 2 |  | M4 | chelator alert: exclude a metal-dependent mechanism first; high aggregation risk: re-test with detergent; implied ligand efficiency 0.133 is too low for a specific 1:1 interaction |
| pyrG | 2 | 4 |  | M1 | chelator alert: exclude a metal-dependent mechanism first; high aggregation risk: re-test with detergent; implied ligand efficiency 0.133 is too low for a specific 1:1 interaction |
| fusA | 2 | 6 |  | M1 | chelator alert: exclude a metal-dependent mechanism first; high aggregation risk: re-test with detergent; implied ligand efficiency 0.133 is too low for a specific 1:1 interaction |
| pyrH | 2 | 7 |  | M1 | chelator alert: exclude a metal-dependent mechanism first; high aggregation risk: re-test with detergent; implied ligand efficiency 0.133 is too low for a specific 1:1 interaction |
| nanA | 2 | 8 |  | M4 | chelator alert: exclude a metal-dependent mechanism first; high aggregation risk: re-test with detergent; implied ligand efficiency 0.133 is too low for a specific 1:1 interaction |
| murG | 2 | 9 |  | M2 | chelator alert: exclude a metal-dependent mechanism first; high aggregation risk: re-test with detergent; implied ligand efficiency 0.133 is too low for a specific 1:1 interaction |
| pheS | 2 | 10 |  | M1 | chelator alert: exclude a metal-dependent mechanism first; high aggregation risk: re-test with detergent; implied ligand efficiency 0.133 is too low for a specific 1:1 interaction |

## MTM-II-62

- MIC 250.0 uM; implied ligand efficiency 0.145; alerts: bis_pyrazolone_methine
- MOA class: DNA_synthesis_inhibitor (P 0.352, margin 0.074, runner-up folate_pathway_inhibitor; nearest training neighbour Tanimoto 0.3036, in domain: False)

6 target(s) with two or more converging lines:

| target | lines | docking rank | nearest neighbour | module | caveats |
|---|---|---|---|---|---|
| psaA | 2 | 1 |  | M4 | chelator alert: exclude a metal-dependent mechanism first; high aggregation risk: re-test with detergent; implied ligand efficiency 0.145 is too low for a specific 1:1 interaction |
| glmM | 2 | 2 |  | M2 | chelator alert: exclude a metal-dependent mechanism first; high aggregation risk: re-test with detergent; implied ligand efficiency 0.145 is too low for a specific 1:1 interaction |
| ply | 2 | 3 |  | M4 | chelator alert: exclude a metal-dependent mechanism first; high aggregation risk: re-test with detergent; implied ligand efficiency 0.145 is too low for a specific 1:1 interaction |
| nanA | 2 | 6 |  | M4 | chelator alert: exclude a metal-dependent mechanism first; high aggregation risk: re-test with detergent; implied ligand efficiency 0.145 is too low for a specific 1:1 interaction |
| fusA | 2 | 7 |  | M1 | chelator alert: exclude a metal-dependent mechanism first; high aggregation risk: re-test with detergent; implied ligand efficiency 0.145 is too low for a specific 1:1 interaction |
| pbp2b | 2 | 8 |  | M2 | chelator alert: exclude a metal-dependent mechanism first; high aggregation risk: re-test with detergent; implied ligand efficiency 0.145 is too low for a specific 1:1 interaction |

## amitriptyline


5 target(s) with two or more converging lines:

| target | lines | docking rank | nearest neighbour | module | caveats |
|---|---|---|---|---|---|
| lytA | 2 | 1 |  | M4 | - |
| ddl | 2 | 6 |  | M2 | - |
| gyrB | 2 | 8 |  | M1 | - |
| rpoB | 2 | 9 |  | M1 | - |
| pyrG | 2 | 10 |  | M1 | - |

## atenolol


No target reached two converging lines. The evidence supports no mechanism hypothesis for this compound beyond the single-line nominations listed in evidence_matrix.csv.

## benzylpenicillin


7 target(s) with two or more converging lines:

| target | lines | docking rank | nearest neighbour | module | caveats |
|---|---|---|---|---|---|
| ligA | 2 | 1 |  | M1 | - |
| nanA | 2 | 4 |  | M4 | - |
| fmt | 2 | 5 |  | M3 | - |
| murG | 2 | 7 |  | M2 | - |
| glmM | 2 | 8 |  | M2 | - |
| psaA | 2 | 9 |  | M4 | - |
| rpoB | 2 | 10 |  | M1 | - |

## caffeine


No target reached two converging lines. The evidence supports no mechanism hypothesis for this compound beyond the single-line nominations listed in evidence_matrix.csv.

## celecoxib


6 target(s) with two or more converging lines:

| target | lines | docking rank | nearest neighbour | module | caveats |
|---|---|---|---|---|---|
| ddl | 2 | 2 |  | M2 | - |
| rpoB | 2 | 3 |  | M1 | - |
| ply | 2 | 4 |  | M4 | - |
| murC | 2 | 7 |  | M2 | - |
| murB | 2 | 9 |  | M2 | - |
| pyrH | 2 | 10 |  | M1 | - |

## cetirizine


8 target(s) with two or more converging lines:

| target | lines | docking rank | nearest neighbour | module | caveats |
|---|---|---|---|---|---|
| glmM | 2 | 1 |  | M2 | - |
| lytA | 2 | 2 |  | M4 | - |
| ftsA | 2 | 3 |  | M2 | - |
| ply | 2 | 4 |  | M4 | - |
| murB | 2 | 6 |  | M2 | - |
| coaE | 2 | 8 |  | M3 | - |
| fusA | 2 | 9 |  | M1 | - |
| folC | 2 | 10 |  | M3 | - |

## chlorpromazine


No target reached two converging lines. The evidence supports no mechanism hypothesis for this compound beyond the single-line nominations listed in evidence_matrix.csv.

## ciprofloxacin


4 target(s) with two or more converging lines:

| target | lines | docking rank | nearest neighbour | module | caveats |
|---|---|---|---|---|---|
| murB | 2 | 1 |  | M2 | - |
| pbp2b | 2 | 3 |  | M2 | - |
| murE | 2 | 4 |  | M2 | - |
| dnaE | 2 | 6 |  | M1 | - |

## dexamethasone


7 target(s) with two or more converging lines:

| target | lines | docking rank | nearest neighbour | module | caveats |
|---|---|---|---|---|---|
| leuS | 2 | 2 |  | M1 | - |
| rpoC | 2 | 3 |  | M1 | - |
| nanA | 2 | 5 |  | M4 | - |
| fabZ | 2 | 6 |  | M3 | - |
| pyrG | 2 | 7 |  | M1 | - |
| nadD | 2 | 9 |  | M3 | - |
| ldh | 2 | 10 |  | M3 | - |

## diazepam


7 target(s) with two or more converging lines:

| target | lines | docking rank | nearest neighbour | module | caveats |
|---|---|---|---|---|---|
| secA | 2 | 2 |  | M1 | - |
| rpoC | 2 | 3 |  | M1 | - |
| lytA | 2 | 4 |  | M4 | - |
| pyrH | 2 | 5 |  | M1 | - |
| fabZ | 2 | 6 |  | M3 | - |
| murE | 2 | 8 |  | M2 | - |
| murF | 2 | 9 |  | M2 | - |

## fosfomycin


No target reached two converging lines. The evidence supports no mechanism hypothesis for this compound beyond the single-line nominations listed in evidence_matrix.csv.

## furosemide


3 target(s) with two or more converging lines:

| target | lines | docking rank | nearest neighbour | module | caveats |
|---|---|---|---|---|---|
| murE | 2 | 1 |  | M2 | - |
| rpoB | 2 | 2 |  | M1 | - |
| pbp2b | 2 | 3 |  | M2 | - |

## hydrochlorothiazide


2 target(s) with two or more converging lines:

| target | lines | docking rank | nearest neighbour | module | caveats |
|---|---|---|---|---|---|
| nanA | 2 | 1 |  | M4 | - |
| ftsA | 2 | 2 |  | M2 | - |

## ibuprofen


No target reached two converging lines. The evidence supports no mechanism hypothesis for this compound beyond the single-line nominations listed in evidence_matrix.csv.

## ketoconazole


7 target(s) with two or more converging lines:

| target | lines | docking rank | nearest neighbour | module | caveats |
|---|---|---|---|---|---|
| acpP | 2 | 4 |  | M3 | - |
| pyrG | 2 | 5 |  | M1 | - |
| ddl | 2 | 6 |  | M2 | - |
| murF | 2 | 7 |  | M2 | - |
| murE | 2 | 8 |  | M2 | - |
| ftsA | 2 | 9 |  | M2 | - |
| ldh | 2 | 10 |  | M3 | - |

## levofloxacin


7 target(s) with two or more converging lines:

| target | lines | docking rank | nearest neighbour | module | caveats |
|---|---|---|---|---|---|
| dnaE | 2 | 2 |  | M1 | - |
| parC | 2 | 3 |  | M1 | - |
| murB | 2 | 5 |  | M2 | - |
| murG | 2 | 6 |  | M2 | - |
| nadD | 2 | 7 |  | M3 | - |
| nanA | 2 | 9 |  | M4 | - |
| ftsZ | 2 | 10 |  | M2 | - |

## loratadine


7 target(s) with two or more converging lines:

| target | lines | docking rank | nearest neighbour | module | caveats |
|---|---|---|---|---|---|
| murG | 2 | 2 |  | M2 | - |
| fusA | 2 | 3 |  | M1 | - |
| ldh | 2 | 4 |  | M3 | - |
| fmt | 2 | 5 |  | M3 | - |
| rpoC | 2 | 8 |  | M1 | - |
| leuS | 2 | 9 |  | M1 | - |
| nadD | 2 | 10 |  | M3 | - |

## metformin


No target reached two converging lines. The evidence supports no mechanism hypothesis for this compound beyond the single-line nominations listed in evidence_matrix.csv.

## methotrexate


7 target(s) with two or more converging lines:

| target | lines | docking rank | nearest neighbour | module | caveats |
|---|---|---|---|---|---|
| ftsA | 2 | 2 |  | M2 | - |
| pbp2b | 2 | 3 |  | M2 | - |
| murE | 2 | 4 |  | M2 | - |
| nadD | 2 | 7 |  | M3 | - |
| rpoB | 2 | 8 |  | M1 | - |
| murF | 2 | 9 |  | M2 | - |
| secA | 2 | 10 |  | M1 | - |

## naproxen


No target reached two converging lines. The evidence supports no mechanism hypothesis for this compound beyond the single-line nominations listed in evidence_matrix.csv.

## nifedipine


No target reached two converging lines. The evidence supports no mechanism hypothesis for this compound beyond the single-line nominations listed in evidence_matrix.csv.

## novobiocin


7 target(s) with two or more converging lines:

| target | lines | docking rank | nearest neighbour | module | caveats |
|---|---|---|---|---|---|
| pbp2b | 2 | 2 |  | M2 | - |
| pyrG | 2 | 4 |  | M1 | - |
| murE | 2 | 5 |  | M2 | - |
| thrS | 2 | 7 |  | M1 | - |
| ddl | 2 | 8 |  | M2 | - |
| purA | 2 | 9 |  | M1 | - |
| ldh | 2 | 10 |  | M3 | - |

## omeprazole


9 target(s) with two or more converging lines:

| target | lines | docking rank | nearest neighbour | module | caveats |
|---|---|---|---|---|---|
| purA | 2 | 1 |  | M1 | - |
| glmM | 2 | 2 |  | M2 | - |
| pbp2b | 2 | 3 |  | M2 | - |
| ftsA | 2 | 4 |  | M2 | - |
| murE | 2 | 5 |  | M2 | - |
| psaA | 2 | 6 |  | M4 | - |
| fmt | 2 | 7 |  | M3 | - |
| ligA | 2 | 9 |  | M1 | - |
| rpoB | 2 | 10 |  | M1 | - |

## paracetamol


No target reached two converging lines. The evidence supports no mechanism hypothesis for this compound beyond the single-line nominations listed in evidence_matrix.csv.

## propranolol


No target reached two converging lines. The evidence supports no mechanism hypothesis for this compound beyond the single-line nominations listed in evidence_matrix.csv.

## salbutamol


No target reached two converging lines. The evidence supports no mechanism hypothesis for this compound beyond the single-line nominations listed in evidence_matrix.csv.

## sulfamethoxazole


3 target(s) with two or more converging lines:

| target | lines | docking rank | nearest neighbour | module | caveats |
|---|---|---|---|---|---|
| glmM | 2 | 1 |  | M2 | - |
| pbp2b | 2 | 2 |  | M2 | - |
| murE | 2 | 3 |  | M2 | - |

## tamoxifen


3 target(s) with two or more converging lines:

| target | lines | docking rank | nearest neighbour | module | caveats |
|---|---|---|---|---|---|
| lytA | 2 | 1 |  | M4 | - |
| thyA | 2 | 2 |  | M3 | - |
| parC | 2 | 4 |  | M1 | - |

## theophylline


No target reached two converging lines. The evidence supports no mechanism hypothesis for this compound beyond the single-line nominations listed in evidence_matrix.csv.

## triclosan


1 target(s) with two or more converging lines:

| target | lines | docking rank | nearest neighbour | module | caveats |
|---|---|---|---|---|---|
| glmM | 2 | 1 |  | M2 | - |

## trimethoprim


No target reached two converging lines. The evidence supports no mechanism hypothesis for this compound beyond the single-line nominations listed in evidence_matrix.csv.

## verapamil


3 target(s) with two or more converging lines:

| target | lines | docking rank | nearest neighbour | module | caveats |
|---|---|---|---|---|---|
| murF | 2 | 1 |  | M2 | - |
| murB | 2 | 2 |  | M2 | - |
| murE | 2 | 3 |  | M2 | - |

## warfarin


7 target(s) with two or more converging lines:

| target | lines | docking rank | nearest neighbour | module | caveats |
|---|---|---|---|---|---|
| rpoB | 2 | 1 |  | M1 | - |
| secA | 2 | 3 |  | M1 | - |
| glmM | 2 | 4 |  | M2 | - |
| ddl | 2 | 5 |  | M2 | - |
| murE | 2 | 6 |  | M2 | - |
| leuS | 2 | 7 |  | M1 | - |
| ply | 2 | 10 |  | M4 | - |

