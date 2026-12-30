#!/bin/bash
# run_fineC.sh BIN OUT [HDEN3=48]: the term C alone on a finer grid, slices [j/128, (j+1)/128], j = 63..0.
# Same program and same line format as run_full.sh; sum.py takes the best line of each slice from all files given to it.
# One line per slice in OUT.txt, a line per finished command in OUT.progress; can be restarted (finished lines are kept).
BIN=$1; OUT=$2; H3=${3:-48}; F=$OUT.txt; touch $F
# A term counts as done only on a WHOLE line (value= and time= present, line end). A file that ends inside a line gets a line
# end first, so a cut line is never joined with the next one; sum.py refuses the cut line until it is taken out.
one(){ key="$1"; shift; grep -Eq "^${key}.* value=[-0-9.e+]+ time=[0-9.]+( \(.*\))?\$" $F && return; t0=$SECONDS
  [ -s $F ] && [ -n "$(tail -c1 $F)" ] && echo >> $F
  if "$@" > $OUT.tmp 2> $OUT.err; then cat $OUT.tmp >> $F; else echo "FAILED: $*" >> $OUT.progress; cat $OUT.err >> $OUT.progress; fi
  echo "$(date -u +%Y-%m-%dT%H:%M:%SZ) $((SECONDS-t0)) s: $* ($(grep -c slice $F) of 64 lines)" >> $OUT.progress; }
for ((j=63;j>=0;j--)); do
  one "C_hi slice $j $((j+1)) 128 " $BIN up3 $j $((j+1)) 128 $H3 3 2 4
done
echo "$(date -u +%Y-%m-%dT%H:%M:%SZ) all slices done" >> $OUT.progress
