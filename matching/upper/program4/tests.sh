#!/bin/bash
# Tests of mcertr against mcert (restrictions off: same digits) and against the slow reference ref_restrict.py.
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4} OMP_WAIT_POLICY=passive
OLD=../program1/mcert
line(){ grep "CERTIFIED" | sed 's/   (.*//'; }
echo "## 1. restrictions off: old program, new program"
for args in "9 5 1 2 3 5 1296 32 1600 80 64" "9 5 1 3 5 5 1296 32 1600 80 32 96" "19 10 2 3 4 5 1444 32 1600 80 56 144" "19 10 2 4 5 5 1444 64 1600 80 56 144"; do
  echo "args: $args"; echo "  old: $($OLD $args 2>/dev/null | line)"; echo "  new: $(./mcertr $args 2>/dev/null | line)"; done
echo "## 2. restrictions on: new program (with PATHCHECK and a direct simulation) and the slow reference"
TABLEONLY=1 TABLELEN=4 ./mcertr 9 5 1 3 4 5 1296 32 1600 0 64 2>/dev/null | grep "^F" > tab7_2bins.txt
TABLEONLY=1 TABLELEN=5 ./mcertr 9 5 1 4 5 5 1296 32 1600 0 40 120 2>/dev/null | grep "^F" > tab7_3bins.txt
t2(){ K=$1; W=$2; shift 2; echo "KMAX=$K WCAP=$W args: $*"
  KMAX=$K WCAP=$([ "$W" = none ] || echo $W) PATHCHECK=1 EVAL=4000000 ./mcertr $* 2>&1 | grep "final sweep\|CERTIFIED\|PATHCHECK\|simulation" | sed 's/   (interval.*//; s/^/  /'; }
for cfg in "3,3,3,3 none" "1,2,3,2 none" "1,2,2,2 none" "3,3,3,3 3:2:0" "1,2,3,2 3:1:0"; do set -- $cfg
  t2 $1 $2 9 5 1 3 4 5 1296 32 1600 200 64; echo "  reference: $(python3 ref_restrict.py tab7_2bins.txt 1.8 1 $1 $2 0.8)"; done
t2 1,2,3,4,2 4:3:1 9 5 1 4 5 5 1296 32 1600 200 40 120; echo "  reference: $(python3 ref_restrict.py tab7_3bins.txt 1.8 1 1,2,3,4,2 4:3:1 0.5 1.5)"
echo "## 3. table from a file"
KMAX=1,2,3,4,2 WCAP=4:3:1 HOUT=t.h4 ./mcertr 9 5 1 4 5 5 1296 32 1600 200 40 120 2>/dev/null | line
echo "  read back, no float sweeps: $(KMAX=1,2,3,4,2 WCAP=4:3:1 HFILE=t.h4 ./mcertr 9 5 1 4 5 5 1296 32 1600 0 40 120 2>/dev/null | line)"
head -c 1000 t.h4 > bad.h4; KMAX=1,2,3,4,2 WCAP=4:3:1 HFILE=bad.h4 ./mcertr 9 5 1 4 5 5 1296 32 1600 0 40 120 >/dev/null 2>e.txt; echo "  short file: exit code $?, $(tail -n1 e.txt)"
head -c $(stat -c %s t.h4) /dev/zero > zero.h4; echo "  file of zeros (a valid table, a poor value): $(KMAX=1,2,3,4,2 WCAP=4:3:1 HFILE=zero.h4 ./mcertr 9 5 1 4 5 5 1296 32 1600 0 40 120 2>/dev/null | line)"
echo "## 4. guards"
SELFTEST_INF=1 KMAX=1,2,3,4,2 WCAP=4:3:1 HFILE=t.h4 ./mcertr 9 5 1 4 5 5 1296 32 1600 0 40 120 >o.txt 2>/dev/null; echo "  SELFTEST_INF: exit code $?, $(tail -n1 o.txt)"
KMAX=1,1,1,3 ./mcertr 9 5 1 3 4 5 1296 32 1600 5 64 >/dev/null 2>e.txt; echo "  KMAX=1,1,1,3: exit code $?, $(tail -n1 e.txt)"
echo "  reference for KMAX=1,1,1,3: $(python3 ref_restrict.py tab7_2bins.txt 1.8 1 1,1,1,3 none 0.8 2>&1 | tail -n1)"
rm -f t.h4 bad.h4 zero.h4 e.txt o.txt
