#!/bin/bash
# Overnight batch 2: thicker-strut lattice, random nanoporous "sponge", and a no-kick control.
# Run from the repo root (with the venv active):
#     source .venv/bin/activate
#     caffeinate -i bash lammps/run_multi.sh
# Finished runs are skipped, so you can rerun it after an interruption.
set -u
cd "$(dirname "$0")"                                   # -> lammps/
ROOT=$(pwd)
POT=$ROOT/02_cascade/W_zhou.eam.alloy
# Use Homebrew's mpirun (the one lmp_mpi was built with). A different mpirun,
# e.g. from conda, starts 8 separate 1-core copies instead of one 8-core run.
MPIRUN="$(brew --prefix open-mpi 2>/dev/null)/bin/mpirun"
if [ -x "$MPIRUN" ] && command -v lmp_mpi >/dev/null; then
  LMP="$MPIRUN -np ${NP:-8} lmp_mpi"
else
  LMP="lmp_serial"
fi
echo "Using: $LMP"
# sanity check: the run must report a multi-core processor grid
(cd 01_perfect && $LMP -in in.perfect > mpi_check.log 2>&1)
grep -m1 "MPI processor grid" 01_perfect/mpi_check.log
if grep -q "1 by 1 by 1 MPI" 01_perfect/mpi_check.log && [ "$LMP" != "lmp_serial" ]; then
  echo "ERROR: LAMMPS is not running in parallel. Stopping."; exit 1
fi

run_multi () {   # folder  build-args...
  d=$1; shift
  [ -f "$d/final.dump" ] && { echo "skip $d (done)"; return; }
  mkdir -p "$d"
  python ../scripts/build_structure.py "$@" --out "$d" || return
  cp 05_lattice/in.multi "$POT" "$d"/
  echo "$(date '+%H:%M')  start $d"
  (cd "$d" && $LMP -in in.multi -var Epka 10000 -var tend 20.0 -var seed ${SEED} > run.log)
}

SEED=1; run_multi 07_thick_struts/10keV_seed1 struts --L 40 --Rs 10
SEED=1; run_multi 08_sponge/10keV_seed1      sponge --L 50 --lam 16 --seed 3
SEED=2; run_multi 07_thick_struts/10keV_seed2 struts --L 40 --Rs 10

# control: the 10 nm lattice with no kick (Epka = 0) to measure thermal surface noise
d=05_lattice/0keV_A_seed1
if [ ! -f "$d/final.dump" ]; then
  mkdir -p "$d"; cp 05_lattice/in.lattice "$POT" "$d"/
  echo "$(date '+%H:%M')  start $d"
  (cd "$d" && $LMP -in in.lattice -var site A -var Epka 0 -var seed 1 > run.log)
fi

echo "$(date '+%H:%M')  ALL DONE"
grep -h finished 07_thick_struts/*/run.log 08_sponge/*/run.log 05_lattice/0keV_A_seed1/run.log
