#!/bin/bash
# KMC temperature scan to find the crossover, with and without vacancy binding,
# plus the single-cascade KMC with the sponge added. Runs jobs in parallel.
# Run from the repo root with the venv active:
#     source .venv/bin/activate
#     caffeinate -i bash lammps/run_kmc_scan.sh
# NJ = number of parallel jobs (default 8; the Mac has 10 cores).
set -u
cd "$(dirname "$0")/.."                                # -> repo root
NJ=${NJ:-8}

# 1) single-cascade KMC on every MD run, now including the random sponge (~15 min)
echo "$(date '+%H:%M')  single-cascade KMC (with sponge)"
python scripts/kmc.py > data/kmc.log 2>&1 &
SINGLE=$!

# 2) build-up scan: 2 systems x 2 binding energies x 9 temperatures x 2 seeds,
#    up to 0.015 dpa. Slowest jobs (hot, with binding) go first.
jobs=()
for T in 1050 1000 950 900 850 800 750 700 600; do
  for EB in 0.3 0; do
    for S in bulk network; do
      for SEED in 1 2; do
        jobs+=("$S $T $EB $SEED")
      done
    done
  done
done
echo "$(date '+%H:%M')  ${#jobs[@]} build-up jobs, $NJ at a time"
printf '%s\n' "${jobs[@]}" | xargs -P "$NJ" -L 1 bash -c '
  tag="_scan_$0_$1K_eb$2_s$3"
  python scripts/kmc_accumulate.py --systems $0 --temps $1 --eb $2 --seeds $3 \
     --dose 0.015 --max-steps 2e9 --no-plot --tag "$tag" > "data/kmc_accumulate${tag}.log" 2>&1
  echo "$(date "+%H:%M")  done $0 $1 K eb=$2 seed $3: $(grep "T=" "data/kmc_accumulate${tag}.log" | sed "s/.*vacancies left= *//")"
'
wait $SINGLE
python scripts/plot_crossover.py
echo "$(date '+%H:%M')  ALL DONE"
tail -9 data/kmc.log
