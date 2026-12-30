#!/bin/bash
# run_list.sh BIN OUTDIR ETA QD DOLD LIST WHICH: the rectangles of the coarse grid named in LIST (lines "i j"), in that
# order; WHICH = all, odd or even (the lines 1, 3, 5, ... or 2, 4, 6, ... of LIST). One output file per rectangle; a
# rectangle that is finished is skipped by the program itself (it does only the boxes that are missing).
BIN=$1; OUT=$2; ETA=$3; QD=$4; DOLD=$5; LIST=$6; WHICH=${7:-all}
S=(1 1.05 1.1 1.2 1.3 1.45 1.6 1.8 2 2.4 3 4); T=(0 0.02 0.05 0.1 0.16 0.25 0.38 0.55 0.75 1 1.4 2)
mkdir -p "$OUT"; n=0
while read -r i j; do n=$((n+1))
  if [ "$WHICH" = odd ] && ((n%2==0)); then continue; fi
  if [ "$WHICH" = even ] && ((n%2==1)); then continue; fi
  "$BIN" run "$OUT/r_${i}_${j}.txt" ${S[i]} ${S[i+1]} ${T[j]} ${T[j+1]} $ETA $QD $DOLD 2>>"$OUT/progress_$WHICH.txt" || echo "FAILED $i $j" >>"$OUT/progress_$WHICH.txt"
done < "$LIST"
echo "list done $WHICH" >>"$OUT/progress_$WHICH.txt"
