#!/bin/bash
# Overnight batch 4: a random nanoporous W sponge (MD, 8 cores) and, at the same
# time on one spare core, KMC build-up at higher temperatures with vacancy binding.
# Run from the repo root with the venv active:
#     source .venv/bin/activate
#     caffeinate -i bash lammps/run_overnight3.sh
set -u
cd "$(dirname "$0")"                                   # -> lammps/
POT=$(pwd)/02_cascade/W_zhou.eam.alloy
MPIRUN="$(brew --prefix open-mpi 2>/dev/null)/bin/mpirun"
if [ -x "$MPIRUN" ] && command -v lmp_mpi >/dev/null; then
  LMP="$MPIRUN -np ${NP:-8} lmp_mpi"
else
  LMP="lmp_serial"
fi
echo "Using: $LMP"
(cd 01_perfect && $LMP -in in.perfect > mpi_check.log 2>&1)
if grep -q "1 by 1 by 1 MPI" 01_perfect/mpi_check.log && [ "$LMP" != "lmp_serial" ]; then
  echo "ERROR: LAMMPS is not running in parallel (wrong mpirun?). Stopping."; exit 1
fi

# KMC in the background (1 core): with vacancy binding, how hot does it have to be
# for nanoporous W to beat bulk?
(cd .. && python scripts/kmc_accumulate.py --temps 900 1000 --eb 0.3 --seeds 1 \
   --tag _eb03_hot > data/kmc_accumulate_eb03_hot.log 2>&1) &
KMC_PID=$!
echo "$(date '+%H:%M')  KMC started in background (pid $KMC_PID)"

# MD: random sponge, 40 nm box, 16 nm wavelength (ligaments ~10 nm), ~2.0 M atoms,
# four 10 keV cascades started at random atoms (~5 h on 8 cores)
d=08_sponge/L40_lam16_seed1
if [ ! -f "$d/final.dump" ]; then
  mkdir -p "$d"
  python ../scripts/build_structure.py sponge --L 40 --lam 16 --seed 3 \
     --ncascades 4 --pick random --out "$d" || exit 1
  cp 05_lattice/in.multi "$POT" "$d"/
  echo "$(date '+%H:%M')  start $d"
  (cd "$d" && $LMP -in in.multi -var Epka 10000 -var tend 20.0 -var seed 1 > run.log)
fi

echo "$(date '+%H:%M')  MD done; waiting for KMC"
wait $KMC_PID
cd ..
python scripts/analyze_multi.py > data/analyze_multi.log
echo "$(date '+%H:%M')  ALL DONE"
tail -8 data/analyze_multi.log
grep "T=" data/kmc_accumulate_eb03_hot.log
