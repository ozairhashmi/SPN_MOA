# Interference and promiscuity triage

Counter-screens that settle each flag, in the order they are worth doing:

| flag | counter-screen |
|---|---|
| chelator | re-run the MIC in metal-depleted medium and with Fe/Zn/Mn/Cu supplementation; a chelation mechanism shifts with metal availability |
| covalent / Michael acceptor | pre-incubate with 1-5 mM glutathione or dithiothreitol and re-run; measure time-dependent inhibition |
| redox | assay with and without catalase, and check for H2O2 production |
| aggregation | re-run the MIC with 0.01 % Triton X-100 or 0.1 mg/mL BSA; measure particle formation by DLS |
| none | proceed to the target hypotheses |

The implied ligand efficiency column assumes the MIC reflects 1:1 engagement of a single protein target, which is the assumption a target claim makes. Values below about 0.2 kcal/mol per heavy atom are hard to reconcile with a specific, saturable interaction.

| id          |   mic_uM |   heavy_atoms |   implied_ligand_efficiency |   n_structural_alerts | mechanism_flags                       | aggregation_risk   |
|:------------|---------:|--------------:|----------------------------:|----------------------:|:--------------------------------------|:-------------------|
| BA-II-19    |    31.25 |            22 |                       0.279 |                     2 | thiosemicarbazide                     | high               |
| FAS-I-53a   |    31.25 |            19 |                       0.323 |                     4 | michael_acceptor_enone; nitroaromatic | low                |
| MTM-II-62   |   250    |            34 |                       0.145 |                     1 | bis_pyrazolone_methine                | high               |
| MTM-II-41   |   250    |            37 |                       0.133 |                     1 | bis_pyrazolone_methine                | high               |
| MTM-I-74_86 |   250    |            36 |                       0.137 |                     3 | nitroaromatic; bis_pyrazolone_methine | high               |
