#!/bin/bash
# Final sweep of the planned run, in parts (FINALLOG), on the table of the iteration (T_final.h4 = the checkpoint
# after sweep 23 of run2 without its header of 256 bytes). A cut-off run goes on from final_main.txt: start again.
export OMP_NUM_THREADS=4 OMP_WAIT_POLICY=passive
gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o hexlist hexlist.c -lm || exit 1
{ echo "build: gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o hexlist hexlist.c -lm"; sha256sum hexlist.c allow_L7b5_200.txt; date -u; } >> final_27_B4_lag7_5bins_list200.info
S=$SECONDS
ALLOW=allow_L7b5_200.txt HFILE=T_final.h4 FINALLOG=final_main.txt EVAL=20000000 ./hexlist 17 10 3 4 7 5 1156 64 1600 0 20 48 88 144 >> final_27_B4_lag7_5bins_list200.log 2>> final_27_B4_lag7_5bins_list200.err
echo "exit code $?, $((SECONDS-S)) s" >> final_27_B4_lag7_5bins_list200.log
