# Commands

    gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math m113.c -o m113 -lm

    ./m113 points                                  # the points of section 9 (points.txt)
    ./m113 slice 22/72 23/72 A 0.0025 3 2048 4 32  # one slice: quantity, h, g, N, sub-cells, sub-slices [, sub-cells for the means of lambda]
    ./m113 slice 22/72 23/72 B 0.00625 3 1024 4 4
    ./m113 slice 22/72 23/72 C 0.025 3 256 4 1 2
    ./m113 count 22/72 23/72 0.1 3 32 4            # loops against plain loops (count.txt)

    # coarse run (about 8 minutes on 4 cores)
    ./run113.sh ./m113 run_coarse/out.txt 128 "0.005 3 1024 4 8" "0.0125 3 512 4 2" "0.035 3 192 4 1 2"
    ./m113 J 0.005 1 8 0.001 6 4 160 > run_coarse/J.txt
    # full run
    ./m113 J 0.0025 1 12 0.0005 6 6 320 > run_full/J.txt
    ./run113.sh ./m113 run_full/out.txt 128 "0.0025 3 2048 4 16" "0.00625 3 1024 4 4" "0.02 3 320 4 1 2" down

    # the sum (exact rational arithmetic on the hexadecimal values; the better line per slice and quantity)
    python3 sum113.py run_coarse/out.txt run_coarse/J.txt run_full/out.txt run_full/J.txt

    # tests
    gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math tdiscs.c -o tdiscs -lm
    python3 tdiscs.py ./tdiscs 1                   # needs numpy and scipy
    python3 tbox113.py ./m113 2

Every output line of a slice ends with the value as a decimal (rounded down by the C library, for reading only)
and as a hexadecimal number (exact); sum113.py reads the hexadecimal one. run113.sh skips lines that are already
in the output file, so a run can be stopped and started again.
