#!/usr/bin/env bash
# Evidence line 2, step B - run the reverse-docking pipeline against the
# S. pneumoniae panel built by 20_build_spn_panel.py.
#
# This calls the scripts in your existing reverse_docking/ tree unchanged.
# Edit the four paths below, then run it.
set -euo pipefail

REVDOCK=${REVDOCK:-$HOME/reverse_docking}      # the pipeline you already have
PANEL=${PANEL:-$PWD/work/panel}                # output of 20_build_spn_panel.py
WORK=${WORK:-$PWD/work/revdock_spn}            # where this run writes
COMPOUNDS=${COMPOUNDS:-$PWD/config/compounds_spn.csv}
JOBS=${JOBS:-8}
EXH_SCREEN=${EXH_SCREEN:-8}                    # screening exhaustiveness
VINA=${VINA:-vina}

mkdir -p "$WORK"
echo "pipeline : $REVDOCK"
echo "panel    : $PANEL"
echo "compounds: $COMPOUNDS"
echo "work     : $WORK"
echo

# PDB-derived receptors keep their co-crystallised ligand as the site definition;
# AlphaFold models are apo and need fpocket. Prepare them in two passes so each
# gets the right --site, then let the rest of the pipeline treat them alike.
grep -v '^$' "$PANEL/receptors.txt" | grep -v '\.pdb$'  > "$WORK/receptors_pdb.txt" || true
grep -v '^$' "$PANEL/receptors.txt" | grep    '\.pdb$'  > "$WORK/receptors_af.txt"  || true
echo "experimental receptors: $(wc -l < "$WORK/receptors_pdb.txt")"
echo "AlphaFold receptors   : $(wc -l < "$WORK/receptors_af.txt")"

if [ -s "$WORK/receptors_pdb.txt" ]; then
  python "$REVDOCK/scripts/01_prepare_receptors.py" \
      --receptors "$WORK/receptors_pdb.txt" --site auto --outdir "$WORK"
fi
if [ -s "$WORK/receptors_af.txt" ]; then
  python "$REVDOCK/scripts/01_prepare_receptors.py" \
      --receptors "$WORK/receptors_af.txt" --site fpocket --outdir "$WORK"
fi

python "$REVDOCK/scripts/02_prepare_ligands.py" --ligands "$COMPOUNDS" --outdir "$WORK"

python "$REVDOCK/scripts/03_make_configs.py" --sites "$WORK/sites.csv" \
    --outdir "$WORK" --exhaustiveness "$EXH_SCREEN" --seed 42

python "$REVDOCK/scripts/04_run_docking.py" --outdir "$WORK" \
    --vina-bin "$VINA" --jobs "$JOBS"

# --group-by structure: the five actives are three chemotypes, so a pooled
# ranking is not earned until the agreement test says so.
python "$REVDOCK/scripts/05_analyze_moa.py" --outdir "$WORK" \
    --annotations "$PANEL/target_annotations.csv" \
    --group-by structure --tanimoto-cut 0.4

python "$REVDOCK/scripts/06_profile_interactions.py" --outdir "$WORK" \
    --top-targets 5 --roles active

python "$REVDOCK/scripts/07_make_figures.py" --outdir "$WORK" --width page

echo
echo "Read $WORK/moa_summary.md first, and specifically:"
echo "  1. validation_controls.csv - the rank each control drug gave its own known"
echo "     target. If trimethoprim does not put FolA near the top, the ranking for"
echo "     the actives carries no accuracy estimate and must not be reported as one."
echo "  2. the agreement verdict - per-compound rankings unless mean rho > 0.6."
echo "  3. per_ligand_ranking.csv - the primary result for the evidence matrix."
