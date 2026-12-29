#!/bin/bash
# 12 hits at random spots in a 20 nm strand, to see if hits near the surface leave big vacancy clumps.
# About 40 minutes each on 8 cores, so roughly 8 hours for all 12.
# Run from the repo root:
#     source .venv/bin/activate
#     caffeinate -i bash lammps/run_near_surface.sh
# Finished hits are skipped, so you can stop with Ctrl+C and run it again later.
set -u
cd "$(dirname "$0")"                                   # -> lammps/
POT=$(pwd)/02_cascade/W_zhou.eam.alloy

# Use Homebrew's mpirun (the one lmp_mpi was built with) and stop if it isn't there.
# One core would take days, which is what slowed down 07_thick_struts.
MPIRUN="$(brew --prefix open-mpi 2>/dev/null)/bin/mpirun"
if [ ! -x "$MPIRUN" ] || ! command -v lmp_mpi >/dev/null; then
  echo "ERROR: could not find Homebrew's mpirun or lmp_mpi. Stopping."; exit 1
fi
LMP="$MPIRUN -np ${NP:-8} lmp_mpi"
echo "Using: $LMP"
(cd 01_perfect && $LMP -in in.perfect > mpi_check.log 2>&1)
if ! grep -q "MPI processor grid" 01_perfect/mpi_check.log || grep -q "1 by 1 by 1 MPI" 01_perfect/mpi_check.log; then
  echo "ERROR: LAMMPS is not running in parallel. Stopping."; exit 1
fi
python -c "import numpy, ovito" || { echo "ERROR: run  source .venv/bin/activate  first."; exit 1; }

for k in 01 02 03 04 05 06 07 08 09 10 11 12; do
  d=09_near_surface/hit$k
  [ -f "$d/final.dump" ] && { echo "skip $d (done)"; continue; }
  python ../scripts/build_strand.py --hit $((10#$k)) --out "$d" || exit 1
  cp 09_near_surface/in.strand "$POT" "$d"/
  echo "$(date '+%H:%M')  start $d"
  (cd "$d" && $LMP -in in.strand -var Epka 10000 -var tend 20.0 -var seed $((100 + 10#$k)) > run.log) \
    || { echo "ERROR in $d, see $d/run.log"; exit 1; }
  grep -h "RESULT  finished" "$d/run.log"
done

echo "$(date '+%H:%M')  ALL DONE"
cd ..
python scripts/analyze_multi.py > data/analyze_near_surface.log && grep "09_near_surface" data/analyze_near_surface.log
