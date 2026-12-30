#!/bin/bash
# full.sh PART: the full runs, part by part. Each part can be stopped and started again; finished lines are kept.
#   full.sh base1     base program 1: first run, finer run, blossoms      (about 2 days on 4 cores)
#   full.sh base2     base program 2: first run, finer run, blossoms      (about 1 day on 4 cores)
#   full.sh k1        program 1 for K: width 0.045 (near and far boxes), then width 0.03, then width 0.02 (as far as wanted)
#   full.sh k2        program 2 for K: width 0.045 (grid and far region), then width 0.03
#   full.sh sums      all sums from the lines that are there (if there are no lines for K, the kept ones are unpacked)
# The kept lines for K are packed (lines_K1.tar.xz, lines_K2.tar.xz). For runs of your own do not unpack them first:
# a run goes on with the lines that are there.
# The times of the runs for K are in README.md. Build first with quick.sh.
set -eo pipefail; cd "$(dirname "$0")"
for v in $(env | grep -o '^\(CORD\|ORD\)_[A-Z0-9_]*' || true); do unset "$v"; done      # no test switches
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
case "$1" in
base1) cd cert1
  ./run.sh medium 20 40 8 320
  ./run_full.sh ./c113a run/full 36 80 32 1280
  ./c113a j 1000 16 8 > run/J.txt ;;
base2) cd cert2
  ./run113.sh ./m113 run_coarse/out.txt 128 "0.005 3 1024 4 8" "0.0125 3 512 4 2" "0.035 3 192 4 1 2"
  ./m113 J 0.005 1 8 0.001 6 4 160 > run_coarse/J.txt
  ./m113 J 0.0025 1 12 0.0005 6 6 320 > run_full/J.txt
  ./run113.sh ./m113 run_full/out.txt 128 "0.0025 3 2048 4 16" "0.00625 3 1024 4 4" "0.02 3 320 4 1 2" down ;;
k1) cd ord1/run
  ../cord run STEPS_045.txt ord_lines.txt 6
  ../cord run STEPS_FAR_045.txt ord_lines.txt 6
  ../cord run STEPS_03.txt ord_lines_03.txt 6
  if [ -f STEPS_02.txt ]; then ../cord run STEPS_02.txt ord_lines_02.txt 6; fi ;;
k2) cd ord2
  ./run_grid.sh ./ord2 out045 0.045 0 3
  ./run_far.sh ./ord2 out045 0.045 0 3
  ./run_list.sh ./ord2 out030 0.03 0 3 order030.txt all ;;
sums)
  if ! ls ord1/run/ord_lines*.txt > /dev/null 2>&1 && ! ls ord2/out*/r_*.txt > /dev/null 2>&1; then ./unpack.sh; fi    # no lines made here: the kept ones
  (cd cert1 && python3 sum.py run/medium.txt run/full.txt run/J.txt | tail -3)
  (cd cert2 && python3 sum113.py run_coarse/out.txt run_coarse/J.txt run_full/out.txt run_full/J.txt | tail -3)
  (cd ord1 && python3 sumord.py run/ord_lines*.txt | tail -5)
  (cd ord2 && python3 ordsum.py --best out*/r_*.txt | tail -2)
  python3 readd.py | tail -4
  python3 final.py ord1/run/ord_lines*.txt ord2/out*/r_*.txt ;;        # the stated bound of this folder is in STATED.txt
*) sed -n 2,10p "$0" ;;
esac
