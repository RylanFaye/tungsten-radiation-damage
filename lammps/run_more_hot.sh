#!/bin/bash
# More hot 40 keV hits: 24 more in 20 nm strands at 900 K.
# 6 of the 30 cold strand hits left a big clump of gaps, but none of the 6 hot ones did. The long simulation depends a lot on
# which of these is right for a hot wall, and 6 hot hits are too few to tell.
# Takes about 6 to 7 hours on 8 cores. Run from the repo root:
#     source .venv/bin/activate
#     caffeinate -i bash lammps/run_more_hot.sh
# Finished runs are skipped, so you can stop with Ctrl+C and run it again later.
set -u                                                 # stop on typos in variable names
cd "$(dirname "$0")"                                   # -> lammps/
B=../scripts/build_big.py                              # the builder for the 40 keV boxes
OUT=11_real_hits                                       # results go next to the other 40 keV hits

MPIRUN="$(brew --prefix open-mpi 2>/dev/null)/bin/mpirun"   # Homebrew's mpirun, the one lmp_mpi was built with
if [ ! -x "$MPIRUN" ] || ! command -v lmp_mpi >/dev/null; then
  echo "ERROR: could not find Homebrew's mpirun or lmp_mpi. Stopping."; exit 1
fi
LMP="$MPIRUN -np ${NP:-8} lmp_mpi"                     # run on 8 cores
python -c "import numpy, scipy" || { echo "ERROR: run  source .venv/bin/activate  first."; exit 1; }
for f in W_MNB_JPCM17.eam.fs in.hit; do                # files the runs need
  [ -f "$OUT/$f" ] || { echo "ERROR: $OUT/$f is missing."; exit 1; }
done

hit () {   # kind  hit number  seed  side(p or f)
  d=$OUT/$1$(printf %02d "$2")_900K                    # folder for this run, like pore07_900K
  [ -f "$d/final.dump" ] && { echo "skip $d (done)"; return; }   # already finished
  python $B "$1" --hit "$2" --temp 900 --out "$d" || exit 1   # build the atoms
  cp $OUT/in.hit "$d"/                                 # LAMMPS steps, same as the other hits
  echo "$(date '+%H:%M')  start $d"
  (cd "$d" && $LMP -in in.hit -var Epka 40000 -var tend 25.0 -var T0 900 -var seed "$3" -var side "$4" > run.log) \
    || { echo "ERROR in $d, see $d/run.log"; exit 1; }
  grep -h "RESULT  finished" "$d/run.log"              # show the result line
}

for round in 1 2 3 4 5 6 7 8; do                       # every round is fair on its own, so you can stop early
  for k in 1 2 3; do                                   # one strand hit in the outer, middle and inner ring
    n=$((3 + 3 * round + k)); hit pore $n $((600 + n)) f       # hits 7 to 30, starting at the same spots as the cold ones
  done
  echo "$(date '+%H:%M')  round $round of 8 done"
done

cd ..                                                  # back to the repo root
echo "$(date '+%H:%M')  counting the damage"
python scripts/count_real_hits.py                      # updates data/real_hits.csv
python scripts/extract_real_hits.py                    # updates data/real_hits.json for the long simulation
echo "$(date '+%H:%M')  ALL DONE"
