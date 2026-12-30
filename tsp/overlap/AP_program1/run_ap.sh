#!/bin/bash
# certified run of ap.c; safe to start again (the progress file keeps the finished cells).
# usage: run_ap.sh [TABLE]
cd "$(dirname "$0")" || exit 1
TAB=${1:-table_K20_ov.txt}; TAG=$(basename "$TAB" .txt); mkdir -p run
SUM=$(cat ap.c iv.h ivexp.h | sha256sum | cut -c1-16)
gcc -w -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -DSRCSUM="\"$SUM\"" -o ap_$SUM ap.c -lm || exit 1
sha256sum ap.c iv.h ivexp.h "$TAB" >> run/hashes_$TAG.txt
echo "start $(date -u +%FT%TZ) source $SUM" >> run/log_$TAG.txt
THREADS=${THREADS:-4} ./ap_$SUM "$TAB" run run/prog_$TAG.txt >> run/log_$TAG.txt 2>&1
echo "exit $? $(date -u +%FT%TZ)" >> run/log_$TAG.txt
