#!/bin/bash
# quick.sh: builds the four programs, runs their short tests and adds the lines of this folder again.
# A few minutes on 4 cores. It must end with the line "QUICK CHECK: all steps ran". Needs gcc with OpenMP and python3.
set -eo pipefail; cd "$(dirname "$0")"
for v in $(env | grep -o '^\(CORD\|ORD\)_[A-Z0-9_]*' || true); do unset "$v"; done      # no test switches
F="-O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math"
echo "== base program 1 (cert1): build, the test points of SPEC.md"
(cd cert1 && gcc $F -o c113a c113a.c -lm && ./c113a pt > pt.new && diff pt.new run/pt.txt > /dev/null && echo "test points: the same as run/pt.txt"; rm -f pt.new)
echo "== base program 2 (cert2): build, the test points, loops against plain loops"
(cd cert2 && gcc $F m113.c -o m113 -lm && ./m113 points > points.new && diff points.new points.txt > /dev/null && echo "test points: the same as points.txt"; rm -f points.new
 ./m113 count 22/72 23/72 0.1 3 32 4 | tail -3)
echo "== program 1 for K (ord1): sources, build, four tests (every count must be 0)"
(cd ord1 && sha256sum -c run/ORD_SOURCES.sha256 && gcc $F -I../cert1 -o cord cord.c -lm
 ./cord arctest 20000 7 0.01; ./cord check 300 31 0.045; ./cord lv 300 1 | cut -c1-90; ./cord shtest 400 1 | cut -c1-140)
echo "== program 2 for K (ord2): build, three tests (every count of misses must be 0)"
(cd ord2 && gcc $F ord2.c -o ord2 -lm && ./ord2 spec && ./ord2 lemv 100 && ./ord2 mom 3000)
echo "== the base value again from the part lines (exact fractions)"
python3 readd.py | tail -4
echo "== K_lo again from the lines of both programs (exact fractions), and the sum with the base value"
./unpack.sh
L1=$(ls ord1/run/ord_lines*.txt 2> /dev/null || true); L2=$(ls ord2/out*/r_*.txt 2> /dev/null || true)
if [ -n "$L1" ] && [ -n "$L2" ]; then python3 final.py $(cat STATED.txt 2> /dev/null || true) $L1 $L2; else echo "the lines of the runs for K are not in this folder"; fi
echo "QUICK CHECK: all steps ran"
