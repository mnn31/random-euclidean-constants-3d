#!/bin/bash
# Builds the two programs and runs them. usage: go.sh BUILD_DIR STEP   (run from the folder that holds progA1, progB1, the tables and logs/)
# STEP: build | A10 | B10 | A6 | B6 | small
set -e
B=$1; FL="-O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp"
st() { date -u +'%Y-%m-%d %H:%M:%S UTC'; }
case $2 in
build) gcc $FL progA1/paira.c -o $B/paira -lm; gcc $FL progB1/trib.c -o $B/trib -lm
  { echo "BUILD of $(st)"; gcc --version | head -1; echo "flags: $FL"; echo "threads: $(nproc)"; sha256sum progA1/paira.c progA1/iv.h progA1/ivx.h progB1/trib.c progB1/iv.h progB1/ivx.h table_K10.txt table_K6.txt table_K2.txt; } > logs/RUN_A1_B1.txt ;;
A10) { echo "start $(st)"; $B/paira table_K10.txt 200000; echo "end $(st)"; } > logs/paira_K10_M200000.log 2>&1 ;;
B10) { echo "start $(st)"; $B/trib table_K10.txt 3 7 2e-11 logs/trib_K10_3_7_2e-11.ckpt; echo "end $(st)"; } >> logs/trib_K10_3_7_2e-11.log 2>&1 ;;
A6) { echo "start $(st)"; $B/paira table_K6.txt 200000; echo "end $(st)"; } > logs/paira_K6_M200000.log 2>&1 ;;
B6) { echo "start $(st)"; $B/trib table_K6.txt 3 6 3e-11 logs/trib_K6_3_6_3e-11.ckpt; echo "end $(st)"; } >> logs/trib_K6_3_6_3e-11.log 2>&1 ;;
small) { for M in 200 800 3200 12800; do $B/paira table_K2.txt $M | tail -1; done; } > logs/paira_K2.log 2>&1
  { for L in "2 2 0" "3 3 0" "4 4 0"; do $B/trib table_K2.txt $L | tail -2; NOPART2=1 $B/trib table_K2.txt $L | tail -1; done; } > logs/trib_K2.log 2>&1 ;;
esac
