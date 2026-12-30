#!/bin/bash
# run_full.sh BIN OUT [HDEN3=36] [HDEN2=80] [N1=32] [HDEN1=1280]: the full run (the defaults are the values of the kept run; before 30 Dec 12:55Z the default of HDEN3 was 32 and 36 was given by hand).
# Slices [j/128, (j+1)/128], j = 63..0: C_hi on the slice, B_lo on its two halves, A_hi and W_lo on the slice.
# One line per term and slice in OUT.txt, a line per finished command in OUT.progress; can be restarted (finished lines are kept).
BIN=$1; OUT=$2; H3=${3:-36}; H2=${4:-80}; N1=${5:-32}; H1=${6:-1280}; F=$OUT.txt; touch $F
# A term counts as done only on a WHOLE line (value= and time= present, line end). A file that ends inside a line gets a line
# end first, so a cut line is never joined with the next one; sum.py refuses the cut line until it is taken out.
one(){ key="$1"; shift; grep -Eq "^${key}.* value=[-0-9.e+]+ time=[0-9.]+( \(.*\))?\$" $F && return; t0=$SECONDS
  [ -s $F ] && [ -n "$(tail -c1 $F)" ] && echo >> $F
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
