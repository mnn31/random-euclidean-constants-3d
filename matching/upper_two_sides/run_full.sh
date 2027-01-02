#!/bin/bash
# run_full.sh : the whole run of program 1 up to weight limit 24 (about 11 hours on 4 cores with this build; 10.4 GB
# of memory; 5 GB of disk for the tables). Stages at limits 17, 20 and 22 only make the starting table, each lifted
# from the one before. At limit 24 a checkpoint is written after every sweep; started again, the script goes on from
# the last checkpoint. The bound of the last sweep belongs to the table that sweep STARTED from: tables/t24.ckpt.prev.
# Compile first:  gcc -O3 -march=native -fopenmp -std=gnu11 -DNPFIX=64 -o space1 space1.c -lm
cd "$(dirname "$0")" || exit 1
R=${R:-tables}; mkdir -p "$R" out
G=space_v2.txt; . ./prices.sh; export MY MX NCH=80 PROGRESS=1
LOOK24=${LOOK24:-4}; ALL24=${ALL24:-5}
stage(){ # W look all table_in W_in table_out
  local W=$1 L=$2 A=$3 IN=$4 WI=$5 OUT=$6
  [ -f "$OUT" ] && return 0
  echo "# $(date -u +%FT%TZ) MY=$MY MX=$MX NCH=$NCH ${IN:+WIN=$WI PHIIN=$(basename $IN)} ./space1 $G $W $L $A" >> out/stage$W.txt
  if [ -n "$IN" ]; then WIN=$WI PHIIN=$IN PHINEXT=$OUT.tmp ./space1 $G $W $L $A >> out/stage$W.txt 2> "$R/progress$W.txt" || exit 1
  else PHINEXT=$OUT.tmp ./space1 $G $W $L $A >> out/stage$W.txt 2> "$R/progress$W.txt" || exit 1; fi
  mv "$OUT.tmp" "$OUT"
}
stage 17 12 7 "" "" "$R/t17.phi"
stage 20 3 3 "$R/t17.phi" 17 "$R/t20.phi"
stage 22 3 2 "$R/t20.phi" 20 "$R/t22.phi"
CK="$R/t24.ckpt"; LOG=out/stage24.txt
DONE=$(grep -c "^checkpoint after sweep" $LOG 2>/dev/null); DONE=${DONE:-0}
TOTAL=$((LOOK24+ALL24)); [ "$DONE" -ge "$TOTAL" ] && { echo "all $TOTAL sweeps at limit 24 are done"; sha256sum "$CK.prev"; exit 0; }
if [ "$DONE" -lt "$LOOK24" ]; then L=$((LOOK24-DONE)); A=$ALL24; else L=0; A=$((TOTAL-DONE)); fi
if [ "$DONE" -eq 0 ]; then
  echo "# $(date -u +%FT%TZ) MY=$MY MX=$MX NCH=$NCH WIN=22 PHIIN=t22.phi CKPT=t24.ckpt ./space1 $G 24 $L $A" >> $LOG
  WIN=22 PHIIN="$R/t22.phi" CKPT="$CK" ./space1 $G 24 $L $A >> $LOG 2> "$R/progress24.txt"
else
  echo "# $(date -u +%FT%TZ) started again after sweep $DONE: MY=$MY MX=$MX NCH=$NCH PHIIN=t24.ckpt CKPT=t24.ckpt SWEEP0=$DONE ./space1 $G 24 $L $A" >> $LOG
  PHIIN="$CK" CKPT="$CK" SWEEP0=$DONE ./space1 $G 24 $L $A >> $LOG 2>> "$R/progress24.txt"
fi
sha256sum "$CK.prev"
