#!/bin/bash
# Programs 4 and 5 on the same small settings: program 5 writes its table h (HOUT), program 4 reads it (HFILE,
# sweeps = 0) and runs its own final sweep over all allowed states, with every table index computed twice
# (PATHCHECK). The state counts must agree, and the value of program 4 must be a little above that of program 5.
# needs ./mnext and ../program4/mcertr2 (build lines in README.md; P4=../program4/mcertr uses the first version).
# BIG=1 adds a 19-cell setting (0.4 GB, minutes).
P4=${P4:-../program4/mcertr2}
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
pair(){ K=$1; W=$2; A5=$3; A4=$4; echo "KMAX=$K WCAP=$W   program 5: mnext $A5   program 4: $(basename $P4) $A4"
  [ "$K" = none ] && K=; [ "$W" = none ] && W=
  KMAX=$K WCAP=$W TOL=1.5e-6 FULL=1 HOUT=pair.h4 ./mnext $A5 2>&1 | grep "^lag sets\|^ALL\|^g\* <=" | sed 's/^/  5: /; s/   [0-9]*s$//'
  KMAX=$K WCAP=$W HFILE=pair.h4 PATHCHECK=1 $P4 $A4 2>&1 | grep "^allowed states [0-9]\|^table read\|^final sweep\|^PATHCHECK\|^CERTIFIED\|^FAILED" | sed 's/^/  4: /; s/  ([0-9]* s)$//'
  rm -f pair.h4; }
pair none none          "9 5 1 3 4 128 80 0.8"         "9 5 1 3 4 5 1296 32 1600 0 64"
pair 1,2,3,2 none       "9 5 1 3 4 128 80 0.8"         "9 5 1 3 4 5 1296 32 1600 0 64"
pair 1,2,3,4,2 4:3:1    "9 5 1 4 5 128 80 0.5 1.5"     "9 5 1 4 5 5 1296 32 1600 0 40 120"
pair 1,2,3,3,2 3:3:1    "9 5 1 3 5 128 80 0.5 1.5"     "9 5 1 3 5 5 1296 32 1600 0 40 120"
pair 1,2,3,4,5,3,2 5:4:2 "2 1 1 5 7 128 80 0.5 1.2 2.2" "2 1 1 5 7 1 320 64 1600 0 40 96 176"
pair 1,2,3,4,5,4,2 5:4:2,4:5:2 "2 1 1 5 7 128 80 0.5 1.2 2.2" "2 1 1 5 7 1 320 64 1600 0 40 96 176"
[ -n "$BIG" ] && pair 1,2,3,4,5,3,2 5:4:2 "2 1 2 5 7 128 80 0.5 1.2 2.2" "2 1 2 5 7 1 320 64 1600 0 40 96 176"
exit 0
