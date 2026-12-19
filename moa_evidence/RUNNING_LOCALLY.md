# Running the docking on your own machine

Colab is the wrong place for this step, for a reason that has nothing to do with
compute hours: the working directory sits on Google Drive, and every pose is a
small file written and read back over a network filesystem. In the 2026-12-17
session a single call to `04_run_docking.py` spent **38 seconds docking and about
30 minutes** rebuilding its tables from 5,033 pose files on Drive. That overhead
is paid on every call. On a local disk it is seconds.

The docking itself is not the problem. Measured: 38.3 s for the smallest box in
the panel. Extrapolated over all 68 sites and 39 ligands, 2,652 runs come to
roughly **45 to 70 core-hours**: about 7 to 10 hours on 7 cores, 3 to 5 on 15.
One night, not several days. On a GPU it is closer to one or two hours
(see **With an NVIDIA card** below).

## 1. Install

With micromamba or conda, which carries the binaries as well as the Python:

    micromamba create -n spnmoa -c conda-forge python=3.11 \
        vina openbabel fpocket numpy pandas scipy scikit-learn rdkit matplotlib
    micromamba activate spnmoa

Check all three are on PATH before going further:

    vina --version && obabel -V && fpocket -h >/dev/null && echo "all present"

## 2. Copy the work directory to a local disk

Not a symlink into the Drive mount, and not a network share. Copy it.

    cp -r "/path/to/MyDrive/spn_moa" ~/spn_moa
    cd ~/spn_moa

Keep the Drive copy untouched as the original.

## 3. Decide about the 1,755 poses you already have

They were docked with Uni-Dock on the GPU; the remaining 897 pairs would be
docked with CPU AutoDock Vina. Uni-Dock's `vina` scoring is the same function,
so the scores are comparable in principle and `docking_best.csv` records the
engine per row. Two defensible choices:

- **Re-dock everything on CPU.** One engine, one provenance line in the methods,
  no question to answer in the viva. At the figures above this costs one night.
  Move the existing poses aside first, keeping them:
  `mv work/revdock_spn/poses work/revdock_spn/poses_unidock_20261217`
- **Keep them and dock only what is missing.** Finishes in about 2 to 4 hours,
  and the methods must then state that two engines were used with the same
  scoring function, and report the control recovery separately for each.

**You do not have to choose blind.** `04_run_docking.py` skips any pose already
on disk, so docking only the 897 missing pairs is the default; nothing special
is needed for it. Whether that is defensible is a question you can answer with
about half an hour of compute:

    python code/moa_evidence/scripts/23_engine_crosscheck.py \
        --outdir ~/spn_moa/work/revdock_spn --vina-bin vina --n-targets 5 --jobs 7

That re-docks five already-finished targets with the other engine, into a
sandbox that leaves your existing poses untouched, and compares the per-target
z values the ranking is actually built on. It writes `engine_crosscheck.md`
with a Spearman correlation, the affinity offset, and any pair whose z moved by
more than 1 unit. If the engines agree, finish the 897 and quote those numbers
in the methods. If they do not, re-dock the panel on one engine and you have
found that out for the price of five targets rather than after writing it up.

One rule holds either way: a target's 39 ligands must all come from the same
engine. The normalisation is per target, so it absorbs an offset between
engines but nothing repairs a target split down the middle.

## 4. Run

    bash code/moa_evidence/scripts/run_local.sh ~/spn_moa/work/revdock_spn 7

The second argument is the number of parallel jobs; leave at least one core free.
Poses already on disk are skipped, so stopping the run with Ctrl-C and starting
it again loses only the pair in flight. It prints progress and writes a log.

### With an NVIDIA card

`22_unidock_gpu.py` runs locally too, and for this panel it is the better route:
scaling your own 45-site GPU run to 68 sites puts the whole panel at well under
two hours, against 7 to 10 on 7 CPU cores. It also makes re-docking all 2,652
pairs on one engine cheap enough that there is no reason not to.

Install it beside the rest:

    micromamba install -n spnmoa -c conda-forge unidock

Then, with the work directory on a local disk:

    python code/moa_evidence/scripts/22_unidock_gpu.py \
        --outdir ~/spn_moa/work/revdock_spn --scoring vina \
        --exhaustiveness 8 --seed 42
    python code/reverse_docking/scripts/04_run_docking.py \
        --outdir ~/spn_moa/work/revdock_spn --jobs 1 \
        --vina-bin unidock --exhaustiveness 8 --seed 42 \
        --num-modes 9 --scoring vina

The second call does no docking; it reads the poses back and rebuilds the
tables. The wall clock, the device name and the seconds per pair are appended to
`docking_timing.csv` so the methods can quote the real figure.

Do not mix engines within one panel. Pick CPU Vina or Uni-Dock and keep it.

## 5. Copy the results back and carry on

    cp -r ~/spn_moa/work/revdock_spn "/path/to/MyDrive/spn_moa/work/"

Then run section 8 onward in the notebook. Nothing after the docking is slow.

## What to check before you leave it running

Let it do five or ten pairs, stop it, and confirm `docking_best.csv` has rows
with sensible affinities (roughly -4 to -11 kcal/mol) and that the `engine` and
`scoring` columns say what you expect. A run that is going to fail will fail in
the first minute.
