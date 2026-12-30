#!/bin/bash
# run_grid.sh BIN OUTDIR ETA QD DOLD [FIRST LAST]: the rectangles of the coarse grid of (sigma, tau), one output file each.
# A rectangle that is finished is skipped by the program itself (it reads the file and does only the missing boxes).
BIN=$1; OUT=$2; ETA=$3; QD=$4; DOLD=$5; FIRST=${6:-0}; LAST=${7:-999}
S=(1 1.05 1.1 1.2 1.3 1.45 1.6 1.8 2 2.4 3 4); T=(0 0.02 0.05 0.1 0.16 0.25 0.38 0.55 0.75 1 1.4 2)
mkdir -p "$OUT"; n=0
for ((i=0;i<11;i++)); do for ((j=0;j<11;j++)); do
  if ((n>=FIRST && n<=LAST)); then "$BIN" run "$OUT/r_${i}_${j}.txt" ${S[i]} ${S[i+1]} ${T[j]} ${T[j+1]} $ETA $QD $DOLD 2>>"$OUT/progress.txt" || echo "FAILED $i $j" >>"$OUT/progress.txt"; fi
  n=$((n+1))
done; done
echo "grid done $FIRST $LAST" >>"$OUT/progress.txt"
