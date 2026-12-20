#!/bin/bash
# Overnight batch 3: more 10 keV bulk seeds, then both KMC studies.
# Run from the repo root with the venv active:
#     source .venv/bin/activate
#     caffeinate -i bash lammps/run_overnight2.sh
# Finished MD runs are skipped, so it is safe to rerun after an interruption.
set -u
cd "$(dirname "$0")"                                   # -> lammps/
POT=02_cascade/W_zhou.eam.alloy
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

# 1) 10 keV bulk seeds 3-6 (~10-15 min each on 8 cores)
for S in 3 4 5 6; do
  d=06_bulk10keV/seed$S
  [ -f "$d/final.dump" ] && { echo "skip $d (done)"; continue; }
  mkdir -p "$d"; cp 02_cascade/in.cascade "$POT" "$d"/
  echo "$(date '+%H:%M')  start $d"
  (cd "$d" && $LMP -in in.cascade -var N 48 -var Epka 10000 -var tend 20.0 -var seed $S > run.log)
done

cd ..                                                  # -> repo root
# 2) single-cascade KMC on every MD run, now with 6 bulk 10 keV seeds (~10 min)
echo "$(date '+%H:%M')  KMC single cascades"
python scripts/count_defects.py > data/count_defects.log
python scripts/kmc.py > data/kmc.log
# 3) KMC v2: damage build-up under irradiation, with and without vacancy binding (~2 h)
echo "$(date '+%H:%M')  KMC build-up"
python scripts/kmc_accumulate.py --eb 0 0.3 > data/kmc_accumulate.log
echo "$(date '+%H:%M')  ALL DONE"
tail -4 data/kmc.log
grep "T=" data/kmc_accumulate.log
