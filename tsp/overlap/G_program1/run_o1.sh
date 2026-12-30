#!/bin/bash
# certified run of O1: run_o1.sh TABLE m [KMAX NCMAX]      (environment FAM=E for the other family)
# checkpoints and logs in logs/; a stopped run goes on from the checkpoint
cd "$(dirname "$0")"
TAB=${1:?table}; m=${2:?m}; KM=${3:-20}; NC=${4:-1771}; TAG=$(basename "$TAB" .txt)_${FAM:-M}_m$m
SUM=$(cat O1.c ivl.h tab.h | sha256sum | cut -c1-16)
gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -DKMAX=$KM -DNCMAX=$NC -DSRCSUM="\"$SUM\"" -o O1_${SUM}_$KM O1.c -lm || exit 1
mkdir -p logs
if grep -q "^O1: G >=" logs/O1_$TAG.log 2>/dev/null; then exit 0; fi
( date -u; sha256sum O1.c ivl.h tab.h "$TAB"; echo "source sum $SUM, KMAX $KM, NCMAX $NC"; time ./O1_${SUM}_$KM "$TAB" $m logs/O1_$TAG.ckpt; date -u ) >> logs/O1_$TAG.log 2>&1
