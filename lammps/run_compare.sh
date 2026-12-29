#!/bin/bash
# Solid vs nanocrystalline vs nanoporous tungsten, 12 hits each at 300 K and again at 900 K,
# all with the Mason 2017 force model.
# Run from the repo root:
#     source .venv/bin/activate
#     caffeinate -i bash lammps/run_compare.sh
# Finished runs are skipped, so you can stop with Ctrl+C and run it again later.
# The order goes back and forth between the three, so stopping early still gives a fair comparison.
set -u
cd "$(dirname "$0")"                                   # -> lammps/
B=../scripts/build_three.py

# Use Homebrew's mpirun (the one lmp_mpi was built with) and stop if it isn't there.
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
python -c "import numpy" || { echo "ERROR: run  source .venv/bin/activate  first."; exit 1; }
python -c "import scipy" 2>/dev/null || pip install scipy || { echo "ERROR: could not install scipy. Try  pip install scipy"; exit 1; }   # needed to build the grains
[ -f 10_compare/W_MNB_JPCM17.eam.fs ] || { echo "ERROR: the Mason file is missing from lammps/10_compare."; exit 1; }

hit () {   # name  temperature  seed  side(p or f)  build options...
  d=10_compare/$1_$2K; temp=$2; seed=$3; side=$4; shift 4
  [ -f "$d/final.dump" ] && { echo "skip $d (done)"; return; }
  python $B "$@" --temp "$temp" --out "$d" || exit 1
  cp 10_compare/in.hit "$d"/
  echo "$(date '+%H:%M')  start $d"
  (cd "$d" && $LMP -in in.hit -var Epka 10000 -var tend 20.0 -var T0 "$temp" -var seed "$seed" -var side "$side" > run.log) \
    || { echo "ERROR in $d, see $d/run.log"; exit 1; }
  grep -h "RESULT  finished" "$d/run.log"
}

anneal () {   # relax the grains once, every nanocrystalline box starts from it
  d=10_compare/grains_start
  [ -f "$d/annealed_300K.data" ] && { echo "skip $d (done)"; return; }
  python $B make-grains --out "$d" || exit 1
  cp 10_compare/in.anneal "$d"/
  echo "$(date '+%H:%M')  start $d (relaxing the grain edges)"
  (cd "$d" && $LMP -in in.anneal > run.log) || { echo "ERROR in $d, see $d/run.log"; exit 1; }
  grep -h "RESULT  annealed" "$d/run.log"
}

anneal
for temp in 300 900; do                                # room temperature first, then hot
  for g in 1 2 3; do                                   # 3 rounds, each one is 4 solid, 4 pore and 4 grain hits
    for j in 1 2 3 4; do
      n=$(( (g - 1) * 4 + j )); k=$(printf '%02d' $n)
      hit solid$k $temp $((200 + n)) p solid --hit $n
      hit pore$k  $temp $((100 + n)) f pore  --hit $n
    done
    hit grains0$g $temp $((300 + g)) p grains --box $g --start 10_compare/grains_start/annealed_${temp}K.data
    echo "$(date '+%H:%M')  $temp K, round $g of 3 done"
  done
done
echo "$(date '+%H:%M')  ALL DONE"
