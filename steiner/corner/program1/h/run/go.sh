#!/bin/sh
# full run of the rejection bound; restart with the same line: finished blocks are read back from the checkpoint
cd "$(dirname "$0")"
REJ_SKIP=skip.txt REJ_CKPT=rej_h.ckpt OMP_NUM_THREADS=4 ./rej3h m2048_128.txt 4096 1e-9 0.01 0.015 0.001 0.05 2 rej_h.txt >> rej_h.log 2>&1
