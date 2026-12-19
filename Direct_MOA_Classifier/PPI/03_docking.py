"""
Step 3 (final, confirmatory) of the mechanism pipeline: dock the two
top actives against the targets the MOA/PPI/selectivity chain converged on.

FAS-I-53a  -> RpoB   (predicted RNA_synthesis_inhibitor)
BA-II-19   -> PBP2x  (predicted cell_wall_synthesis_inhibitor)

Ligand prep runs locally with RDKit (already available). Receptor
prep and the actual docking need AutoDock Vina + a receptor structure -
install locally: pip install vina meeko rdkit

*** RECEPTOR STRUCTURES - fetch these yourself (no PDB access from this sandbox) ***
PBP2x: has real S. pneumoniae-specific crystal structures - good options:
  - 1QMF (acyl-enzyme complex with a beta-lactam - use this one for redocking
    validation, since it has a bound ligand to redock against and check RMSD)
  - 1QME, 1K25, 1RP5, 1PMD (apo / other complexes)
RpoB: no S. pneumoniae-specific crystal structure exists. Options, in order
  of preference:
  - AlphaFold DB model for your exact strain's UniProt accession
  - SWISS-MODEL homology model (template 8x6g, ~70% seq identity, or 3IYD
    from E. coli at 59% identity)
  Either way: you cannot redocking-validate RpoB the same way as PBP2x (no
  co-crystallised ligand in a matching structure) - say so explicitly in the
  thesis rather than skipping the validation step silently. Consider
  cross-validating instead against a homologous RpoB-rifampicin complex
  (e.g. from M. tuberculosis or E. coli) redocked into the homology model.
"""

from rdkit import Chem
from rdkit.Chem import AllChem

LIGANDS = {
    "FAS-I-53a": "[N+](=O)([O-])C1=CC=C(C=C1)/C=C/C(=O)C1=NC=CC=C1",
    "BA-II-19": "ClC1=C(C=CC=C1Cl)NC(NNC(=O)C1=CC=C(C=C1)Cl)=S",
}

DOCKING_JOBS = [
    # (ligand_name, receptor_label, receptor_pdb_file, redocking_validation_possible)
    ("FAS-I-53a", "RpoB", "RpoB_receptor.pdbqt", False),
    ("BA-II-19", "PBP2x", "PBP2x_1QMF_receptor.pdbqt", True),
]


def prep_ligand_3d(name: str, smiles: str, out_path: str):
    """Generate a 3D conformer and protonation state for docking."""
    mol = Chem.MolFromSmiles(smiles)
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    AllChem.EmbedMolecule(mol, params)
    AllChem.MMFFOptimizeMolecule(mol)
    Chem.MolToMolFile(mol, out_path)
    print(f"  {name}: 3D structure written -> {out_path}")
    print(f"    (convert to PDBQT with meeko: `mk_prepare_ligand.py -i {out_path} -o {out_path.replace('.mol', '.pdbqt')}`)")


def print_vina_command(ligand_pdbqt: str, receptor_pdbqt: str, out_name: str,
                        center: tuple = None, box_size: tuple = (20, 20, 20)):
    """
    Print (not run - you need the receptor + a defined binding-site centre
    first) the Vina command for one docking job.
    `center` = (x, y, z) of the binding-site centroid, from the PDB SITE
    record / known active-site residues for PBP2x, or from the homology
    model's mapped active site for RpoB. Leave as None until you've got it.
    """
    if center is None:
        print(f"  [{out_name}] center not set yet - determine binding-site "
              f"centroid before running Vina.")
        return
    cx, cy, cz = center
    sx, sy, sz = box_size
    cmd = (
        f"vina --receptor {receptor_pdbqt} --ligand {ligand_pdbqt} "
        f"--center_x {cx} --center_y {cy} --center_z {cz} "
        f"--size_x {sx} --size_y {sy} --size_z {sz} "
        f"--exhaustiveness 32 --out {out_name}_docked.pdbqt "
        f"--log {out_name}_log.txt"
    )
    print(f"  [{out_name}] {cmd}")


def main():
    print("=== Ligand prep ===")
    for name, smi in LIGANDS.items():
        prep_ligand_3d(name, smi, f"{name}.mol")

    print("\n=== Docking jobs ===")
    for ligand_name, receptor_label, receptor_pdbqt, redock_ok in DOCKING_JOBS:
        print(f"\n{ligand_name} -> {receptor_label}")
        if not redock_ok:
            print("  NOTE: no co-crystallised ligand available for redocking "
                  "validation on this receptor - flag this explicitly in the "
                  "thesis rather than presenting this docking run as validated "
                  "to the same standard as the PBP2x run.")
        print_vina_command(
            ligand_pdbqt=f"{ligand_name}.pdbqt",
            receptor_pdbqt=receptor_pdbqt,
            out_name=f"{ligand_name}_{receptor_label}",
            center=None,  # fill in once binding site is defined
        )


if __name__ == "__main__":
    main()
