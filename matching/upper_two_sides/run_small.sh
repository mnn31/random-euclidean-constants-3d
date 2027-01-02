#!/bin/bash
# run_small.sh : compile program 1 and repeat the small results (weight limits 13 and 17; about 20 minutes on 4 cores).
# The lines "sweep ... rise in [least, largest]" and "BOUND" must be the same as in logs/ (the times differ).
set -e
cd "$(dirname "$0")"
gcc -O3 -march=native -fopenmp -std=gnu11 -DNPFIX=64 -o space1 space1.c -lm
python3 geometry_check.py space_v2.txt
. ./prices.sh; export MY MX NCH=80
mkdir -p out
f(){ grep -E "sweep|BOUND" | sed 's/ [0-9]*s$//'; }
./space1 space_v2.txt 13 14 0 | tee out/test13_look.txt | tail -1
./space1 space_v2.txt 13 12 8 | tee out/test13_all.txt | tail -1
./space1 space_v2.txt 17 12 7 | tee out/stage17.txt | tail -1
XUPRINT=1 ./space1 space_v2.txt 13 0 0 > out/xu_values.txt; python3 xu_check.py out/xu_values.txt | tail -1
for t in test13_look test13_all stage17; do
  if cmp -s <(f < out/$t.txt) <(f < logs/$t.txt); then echo "$t: same integers as logs/$t.txt"; else echo "$t: DIFFERENT from logs/$t.txt"; fi
done
