#!/bin/bash
# run_full.sh BIN OUT [HDEN3=32] [HDEN2=80] [N1=32] [HDEN1=1280]: the full run.
# Slices [j/128, (j+1)/128], j = 63..0: C_hi on the slice, B_lo on its two halves, A_hi and W_lo on the slice.
# One line per term and slice in OUT.txt, a line per finished command in OUT.progress; can be restarted (finished lines are kept).
BIN=$1; OUT=$2; H3=${3:-32}; H2=${4:-80}; N1=${5:-32}; H1=${6:-1280}; F=$OUT.txt; touch $F
one(){ key="$1"; shift; grep -q "^$key" $F && return; t0=$SECONDS
  if "$@" > $OUT.tmp 2> $OUT.err; then cat $OUT.tmp >> $F; else echo "FAILED: $*" >> $OUT.progress; cat $OUT.err >> $OUT.progress; fi
  echo "$(date -u +%Y-%m-%dT%H:%M:%SZ) $((SECONDS-t0)) s: $* ($(grep -c slice $F) of 320 lines)" >> $OUT.progress; }
for ((j=63;j>=0;j--)); do
  one "C_hi slice $j $((j+1)) 128 " $BIN up3 $j $((j+1)) 128 $H3 3 2 4
  one "B_lo slice $((2*j)) $((2*j+1)) 256 " $BIN lo2 $((2*j)) $((2*j+1)) 256 $H2 3 1 4
  one "B_lo slice $((2*j+1)) $((2*j+2)) 256 " $BIN lo2 $((2*j+1)) $((2*j+2)) 256 $H2 3 1 4
  one "A_hi slice $j $((j+1)) 128 " $BIN up1 $j $((j+1)) 128 $N1 $H1 3
  one "W_lo slice $j $((j+1)) 128 " $BIN w $j $((j+1)) 128 1024
done
echo "$(date -u +%Y-%m-%dT%H:%M:%SZ) all slices done" >> $OUT.progress
