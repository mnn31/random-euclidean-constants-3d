#!/bin/bash
# run_far.sh BIN OUTDIR ETA QD DOLD: the rectangles of the far region (sigma 4 to 12 or tau 2 to 6), named r_i_j.txt
# with the indices of the longer lists of ends below (the coarse grid is i, j <= 10).
BIN=$1; OUT=$2; ETA=$3; QD=$4; DOLD=$5
S=(1 1.05 1.1 1.2 1.3 1.45 1.6 1.8 2 2.4 3 4 5 6.5 9 12); T=(0 0.02 0.05 0.1 0.16 0.25 0.38 0.55 0.75 1 1.4 2 2.8 4 6)
mkdir -p "$OUT"
for ((i=0;i<15;i++)); do for ((j=0;j<14;j++)); do
  if ((i>=11 || j>=11)); then "$BIN" run "$OUT/r_${i}_${j}.txt" ${S[i]} ${S[i+1]} ${T[j]} ${T[j+1]} $ETA $QD $DOLD 2>>"$OUT/progress_far.txt" || echo "FAILED $i $j" >>"$OUT/progress_far.txt"; fi
done; done
echo "far done" >>"$OUT/progress_far.txt"
