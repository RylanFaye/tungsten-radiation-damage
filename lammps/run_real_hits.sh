#!/bin/bash
# Reactor-size hits (40 keV) in solid, nanocrystalline and nanoporous tungsten, 6 each at 900 K, then 6 each at 300 K.
# Run from the repo root:
#     source .venv/bin/activate
#     caffeinate -i bash lammps/run_real_hits.sh
# If run_compare.sh is still going, this waits for it to finish first.
# Finished runs are skipped, so you can stop with Ctrl+C and run it again later.
set -u                                                 # stop on typos in variable names
cd "$(dirname "$0")"                                   # -> lammps/
B=../scripts/build_big.py                              # the builder for this batch
OUT=11_real_hits                                       # results go here

while pgrep -f "run_compare.sh" >/dev/null; do         # is last night's comparison still running?
  echo "$(date '+%H:%M')  waiting for run_compare.sh to finish"
  sleep 300                                            # look again in 5 minutes
done

MPIRUN="$(brew --prefix open-mpi 2>/dev/null)/bin/mpirun"   # Homebrew's mpirun, the one lmp_mpi was built with
if [ ! -x "$MPIRUN" ] || ! command -v lmp_mpi >/dev/null; then
  echo "ERROR: could not find Homebrew's mpirun or lmp_mpi. Stopping."; exit 1
fi
LMP="$MPIRUN -np ${NP:-8} lmp_mpi"                     # run on 8 cores
python -c "import numpy" || { echo "ERROR: run  source .venv/bin/activate  first."; exit 1; }
for f in W_MNB_JPCM17.eam.fs in.hit grains_start/annealed_300K.data grains_start/annealed_900K.data; do   # files this batch needs
  [ -f "10_compare/$f" ] || { echo "ERROR: 10_compare/$f is missing. Run run_compare.sh first."; exit 1; }
done
mkdir -p $OUT                                          # make the results folder
cp 10_compare/W_MNB_JPCM17.eam.fs 10_compare/in.hit $OUT/   # same force model and same LAMMPS steps as before

hit () {   # name  temperature  seed  side(p or f)  build options...
  d=$OUT/$1_$2K; temp=$2; seed=$3; side=$4; shift 4    # folder and settings for this run
  [ -f "$d/final.dump" ] && { echo "skip $d (done)"; return; }   # already finished
  python $B "$@" --temp "$temp" --out "$d" || exit 1   # build the atoms
  cp $OUT/in.hit "$d"/                                 # LAMMPS steps
  echo "$(date '+%H:%M')  start $d"
  (cd "$d" && $LMP -in in.hit -var Epka 40000 -var tend 25.0 -var T0 "$temp" -var seed "$seed" -var side "$side" > run.log) \
    || { echo "ERROR in $d, see $d/run.log"; exit 1; }
  grep -h "RESULT  finished" "$d/run.log"              # show the result line
}

for temp in 900 300; do                                # hot first, since a reactor wall is hot
  for n in 1 2 3 4 5 6; do                             # one of each kind per round, so stopping early is still fair
    hit solid0$n  $temp $((500 + n)) p solid  --hit $n
    hit pore0$n   $temp $((600 + n)) f pore   --hit $n
    hit grains0$n $temp $((700 + n)) p grains --hit $n --start 10_compare/grains_start/annealed_${temp}K.data
    echo "$(date '+%H:%M')  $temp K, round $n of 6 done"
  done
done
echo "$(date '+%H:%M')  ALL DONE"
