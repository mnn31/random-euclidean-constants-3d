#!/bin/bash
# run_all.sh: makes the table of weight limit 24 from nothing and applies the one-layer map to it.
#
# Stages (each table is the start of the next):
#   limit 20: from the zero table, 12 sweeps with the one look only, then 6 with all moves;
#   limit 22: the table of limit 20 lifted, 3 sweeps with the look, 2 with all moves;
#   limit 24: the table of limit 22 lifted, 4 sweeps with the look, 5 with all moves.
# The bound of a sweep belongs to the table that sweep STARTED from. The last sweep starts from s24_8.phi
# and writes s24_9.phi. Every sweep is one call of the program; a finished sweep leaves its table, so the
# script can be started again and goes on. STOP=20 or STOP=22 ends after that stage.
# About 14 hours on 4 cores, 7 GB of memory, 20 GB of disk.
cd "$(dirname "$0")" || exit 1
[ -x ./second_space ] || rustc -O -C target-cpu=native -C overflow-checks=on second_space.rs || exit 1
export TABFILE=tab24.bin NCH=24 THREADS=${THREADS:-4} PROGRESS=1
B=./second_space; G=space_v2.txt; LOG=log.txt; STOP=${STOP:-24}
sweep(){ # W in out [look]
  [ -f "$3" ] && return 0
  echo "# $(date -u +%FT%TZ) $B $G $1 sweep $2 $3 $4" >> $LOG
  SAVE=save.bin $B $G $1 sweep $2 $3 $4 >> $LOG 2>&1 || { echo "FAILED" >> $LOG; exit 1; }
}
lift(){ # W in W0 out
  [ -f "$4" ] && return 0
  echo "# $(date -u +%FT%TZ) $B $G $1 lift $2 $3 $4" >> $LOG
  $B $G $1 lift $2 $3 $4.tmp >> $LOG 2>&1 || { echo "FAILED" >> $LOG; exit 1; }
  mv $4.tmp $4
}
if [ ! -f own20.phi ]; then
  echo "# $(date -u +%FT%TZ) $B $G 20 iter 12 6 own20.phi" >> $LOG
  $B $G 20 iter 12 6 own20.phi >> $LOG 2>&1 || { echo "FAILED" >> $LOG; exit 1; }
fi
[ "$STOP" = 20 ] && { sha256sum own20.phi >> $LOG; exit 0; }
lift 22 own20.phi 20 s22_0.phi
sweep 22 s22_0.phi s22_1.phi look
sweep 22 s22_1.phi s22_2.phi look
sweep 22 s22_2.phi s22_3.phi look
sweep 22 s22_3.phi s22_4.phi
sweep 22 s22_4.phi s22_5.phi
[ "$STOP" = 22 ] && { sha256sum s22_5.phi >> $LOG; exit 0; }
lift 24 s22_5.phi 22 s24_0.phi
i=0
while [ $i -lt 9 ]; do
  j=$((i+1)); M=""; [ $i -lt 4 ] && M=look
  sweep 24 s24_$i.phi s24_$j.phi $M
  # keep the last two tables only
  k=$((i-1)); [ $k -ge 0 ] && [ -f s24_$j.phi ] && rm -f "./s24_${k:?}.phi"
  i=$j
done
echo "# $(date -u +%FT%TZ) END" >> $LOG
sha256sum s24_8.phi s24_9.phi >> $LOG
