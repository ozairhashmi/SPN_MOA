#!/usr/bin/env bash
# End-to-end reverse docking. Edit the five variables, then run.
set -euo pipefail
cd "$(dirname "$0")"

RECEPTORS="examples/targets_spyogenes_curated.txt"   # PDB IDs, files, folders or a list
LIGANDS="examples/compounds.csv"                     # id,smiles[,role,mic_uM,known_target]
OUT="work"
ENGINE="vina"                                        # vina | smina | qvina-w | gnina
JOBS="${JOBS:-4}"                                     # parallel docking jobs
EXH="${EXH:-16}"                                      # exhaustiveness

python scripts/01_prepare_receptors.py --receptors $RECEPTORS --site auto --outdir "$OUT"
python scripts/02_prepare_ligands.py   --ligands  $LIGANDS              --outdir "$OUT"
python scripts/03_make_configs.py      --sites "$OUT/sites.csv" --outdir "$OUT" \
                                       --exhaustiveness "$EXH" --seed 42
python scripts/04_run_docking.py       --outdir "$OUT" --vina-bin "$ENGINE" --jobs "$JOBS"
python scripts/05_analyze_moa.py       --outdir "$OUT" \
                                       --annotations examples/target_annotations.csv
python scripts/06_profile_interactions.py --outdir "$OUT" --top-targets 5 --roles active
python scripts/07_make_figures.py      --outdir "$OUT" --width page

echo
echo "Done. Read $OUT/moa_summary.md first -- it leads with the control-recovery"
echo "number, which is the only accuracy estimate this method has."
