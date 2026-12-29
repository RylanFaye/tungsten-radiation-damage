#!/bin/bash
# Reruns the 10 nm strands and the random sponge with the Mason 2017 force model, at 300 K and 900 K.
# The old runs used the Zhou model, which left a lot more damage near surfaces.
# Run from the repo root:
#     source .venv/bin/activate
#     caffeinate -i bash lammps/run_mason_rerun.sh
# Finished runs are skipped, so you can stop with Ctrl+C and run it again later.
set -u                                                 # stop on typos in variable names
cd "$(dirname "$0")"                                   # -> lammps/
B=../scripts/build_rerun.py                            # the builder for this batch
OUT=12_mason_rerun                                     # results go here

MPIRUN="$(brew --prefix open-mpi 2>/dev/null)/bin/mpirun"   # Homebrew's mpirun, the one lmp_mpi was built with
if [ ! -x "$MPIRUN" ] || ! command -v lmp_mpi >/dev/null; then
  echo "ERROR: could not find Homebrew's mpirun or lmp_mpi. Stopping."; exit 1
fi
LMP="$MPIRUN -np ${NP:-8} lmp_mpi"                     # run on 8 cores
python -c "import numpy" || { echo "ERROR: run  source .venv/bin/activate  first."; exit 1; }
for f in 10_compare/W_MNB_JPCM17.eam.fs 10_compare/in.hit 08_sponge/L40_lam16_seed1/data.W 08_sponge/L40_lam16_seed1/points.txt; do   # files this batch needs
  [ -f "$f" ] || { echo "ERROR: lammps/$f is missing."; exit 1; }
done
mkdir -p $OUT                                          # make the results folder
cp 10_compare/W_MNB_JPCM17.eam.fs 10_compare/in.hit $OUT/   # same force model and same LAMMPS steps as the comparison

hit () {   # name  temperature  seed  build options...
  d=$OUT/$1_$2K; temp=$2; seed=$3; shift 3             # folder and settings for this run
  [ -f "$d/final.dump" ] && { echo "skip $d (done)"; return; }   # already finished
  python $B "$@" --temp "$temp" --out "$d" || exit 1   # build the atoms
  cp $OUT/in.hit "$d"/                                 # LAMMPS steps
  echo "$(date '+%H:%M')  start $d"
  (cd "$d" && $LMP -in in.hit -var Epka 10000 -var tend 20.0 -var T0 "$temp" -var seed "$seed" -var side p > run.log) \
    || { echo "ERROR in $d, see $d/run.log"; exit 1; }
  grep -h "RESULT  finished" "$d/run.log"              # show the result line
}

for n in 1 2 3 4; do                                   # 4 rounds with different random motion
  for temp in 300 900; do                              # cold and hot
    hit latticeA$n $temp $((800 + n)) lattice --site A   # middle of a strand
    hit latticeB$n $temp $((900 + n)) lattice --site B   # where strands cross
  done
  echo "$(date '+%H:%M')  10 nm strands, round $n of 4 done"
done
hit sponge1 300 1001 sponge                            # the big sponge, 4 hits at once
hit sponge1 900 1001 sponge                            # and again hot
echo "$(date '+%H:%M')  ALL DONE with the Mason reruns"
