#!/bin/bash
# The check at every allowed state at 27 cells: buffer 4, lag 7, five bins, list of classes, table read from the
# file of the value iteration (no sweeps). To be started in a directory that holds the binary colnext (built from
# ../colnext.c), the list allow_L7b5_200.txt and the table e_big27.bin.
# This is the script of the run with its directory names taken out; in the run the binary had the name colnext_cert.
echo "start $(date -u +%FT%TZ)  threads $(nproc)  gcc -O2 -fopenmp -frounding-math -D_GNU_SOURCE" >> cert27.log
LUMP=1 ALLOW=allow_L7b5_200.txt LOADE=e_big27.bin CKPT=ckpt.txt BLOCK=1000000000 ./colnext h3 289 100 4 7 64 80 1600 5 20 48 88 144 0 0 >> cert27.log 2>&1
echo "end $(date -u +%FT%TZ) exit $?" >> cert27.log
