#!/bin/sh
# Runs m113 over the slices (j/n, (j+1)/n], j = 0 .. n/2 - 1, of the level x in (0, 1/2] and appends one line per
# slice and quantity to <out>. Lines that are already there are not computed again (safe to start again).
# usage: run113.sh <m113> <out> <n> "<A: h g N nsub nx>" "<B: h g N nsub nx>" "<C: h g N nsub nx nl>" [order]
#   order: up (default) or down (slices from x = 1/2 downwards)
M=$1; OUT=$2; N=$3; PA=$4; PB=$5; PC=$6; ORD=${7:-up}
touch "$OUT"
j=0; while [ $j -lt $((N/2)) ]; do
  if [ "$ORD" = down ]; then i=$((N/2-1-j)); else i=$j; fi
  x0="$i/$N"; x1="$((i+1))/$N"
  for q in W A B C; do
    if grep -q "^SLICE $x0 $x1 $q " "$OUT"; then continue; fi
    case $q in
      W) $M slice $x0 $x1 W 0 0 0 0 4096 >> "$OUT" ;;
      A) $M slice $x0 $x1 A $PA >> "$OUT" ;;
      B) $M slice $x0 $x1 B $PB >> "$OUT" ;;
      C) $M slice $x0 $x1 C $PC >> "$OUT" ;;
    esac
  done
  j=$((j+1))
done
echo "DONE $(date -u '+%H:%M:%SZ')" >> "$OUT"
