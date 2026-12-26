#!/bin/bash
# The iteration that makes the table for the run of final.sh (stopped after sweep 25; checkpoint of sweep 23 used):
# 27 cells, a = 17/10, B = 4, lag 7, five bins (20, 48, 88, 144), list allow_L7b5_200.txt.
# One table of 10.28 GB in memory, the second table of the iteration in the file e2_main.tmp (10.28 GB of disk),
# checkpoint T_main.ck (10.28 GB of disk) after every sweep. A stopped run goes on from the checkpoint.
export OMP_NUM_THREADS=4 OMP_WAIT_POLICY=passive
gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o hexlist hexlist.c -lm || exit 1
{ echo "build: gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o hexlist hexlist.c -lm"; sha256sum hexlist.c allow_L7b5_200.txt; date -u; } >> main_27_B4_lag7_5bins_list200.info
S=$SECONDS
ALLOW=allow_L7b5_200.txt TOL=${TOL:-2e-6} DISK=e2_main.tmp CKPT=T_main.ck CKEVERY=2 EVAL=20000000 ./hexlist 17 10 3 4 7 5 1156 64 1600 ${SWEEPS:-40} 20 48 88 144 >> main_27_B4_lag7_5bins_list200.log 2>> main_27_B4_lag7_5bins_list200.err
echo "exit code $?, $((SECONDS-S)) s" >> main_27_B4_lag7_5bins_list200.log
