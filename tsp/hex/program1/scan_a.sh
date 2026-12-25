#!/bin/sh
# width scan at B = 4, lag 6, three bins (edges 0.4 and 1.2 in units of the mean gap); each run is itself a certificate
OMP_NUM_THREADS=4 ./hexcert 8 5 2 4 6 5 1024 64 1600 40 32 96  > scan_a16.log 2> scan_a16.err
OMP_NUM_THREADS=4 ./hexcert 17 10 2 4 6 5 1156 64 1600 40 32 96 > scan_a17.log 2> scan_a17.err
OMP_NUM_THREADS=4 ./hexcert 9 5 2 4 6 5 1296 64 1600 40 32 96  > scan_a18.log 2> scan_a18.err
