#!/bin/bash
# The value iteration that made the table of the check at 27 cells: buffer 4, lag 7, five bins (20, 48, 88, 144),
# list allow_L7b5_200.txt. Float stage: no bound is printed. Output: e_big27.bin (10,283,606,424 bytes).
# This is the script of the run with its directory names taken out; in the run the binary was an earlier build
# of the program (name colnext6) with the same options.
echo "start $(date -u +%FT%TZ)" >> table_e.log
NOFINAL=1 LUMP=1 DISK=e2_big.tmp DUMPE=e_big27.bin SIM=250000000 SIMOUT=sim27_L7b5.txt ALLOW=allow_L7b5_200.txt ./colnext h3 289 100 4 7 64 80 1600 5 20 48 88 144 2e-6 45 >> table_e.log 2>&1
echo "end $(date -u +%FT%TZ) exit $?" >> table_e.log
