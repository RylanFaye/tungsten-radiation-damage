#!/bin/bash
# Overnight batch: nanoporous W strut lattice (2 and 10 keV) + 10 keV bulk baseline.
# Run from the repo root:   caffeinate -i bash lammps/run_overnight.sh
# Most important runs go first, so partial results are still useful if you stop early.
set -u
cd "$(dirname "$0")"                       # -> lammps/
POT=02_cascade/W_zhou.eam.alloy

run_lattice () {   # energy_eV site seed
  d=05_lattice/$(( $1 / 1000 ))keV_$2_seed$3
  [ -f "$d/final.dump" ] && { echo "skip $d (done)"; return; }
  mkdir -p "$d"; cp 05_lattice/in.lattice "$POT" "$d"/
  tend=15.0; [ "$1" -ge 10000 ] && tend=20.0
  echo "$(date '+%H:%M')  start $d"
  (cd "$d" && lmp_serial -in in.lattice -var site $2 -var Epka $1 -var seed $3 -var tend $tend > run.log)
}
run_bulk10 () {    # seed
  d=06_bulk10keV/seed$1
  [ -f "$d/final.dump" ] && { echo "skip $d (done)"; return; }
  mkdir -p "$d"; cp 02_cascade/in.cascade "$POT" "$d"/
  echo "$(date '+%H:%M')  start $d"
  (cd "$d" && lmp_serial -in in.cascade -var N 48 -var Epka 10000 -var tend 20.0 -var seed $1 > run.log)
}

# 1) 2 keV, strut vs node, 3 seeds each
for S in 1 2 3; do run_lattice 2000 A $S; run_lattice 2000 B $S; done
# 2) 10 keV: bulk baseline, strut, node, 2 seeds each
for S in 1 2; do run_bulk10 $S; run_lattice 10000 A $S; run_lattice 10000 B $S; done

echo "$(date '+%H:%M')  ALL DONE"
grep -h finished 05_lattice/*/run.log 06_bulk10keV/*/run.log
