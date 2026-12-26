# beta_TSP(3) <= 0.8822029: the buffer rule in hexagonal columns

Manan Gupta, 26 December 2026. Computer-assisted, not peer reviewed. The text is NOTE.md. It improves the upper
bound of ../buffer/NOTE.md (0.8940129, square columns).

The buffer rule of ../buffer/ is kept as it is: the same rule, the same discrete state, the same inequality (5.1)
and its proof. Only the columns change. Their cross-section is a regular hexagon of area a^2, cut into rhombic
cells (27, or 12 in the earlier setting) instead of 16 squares, and the columns are linked by a snake through the
hexagonal tiling. A point of a hexagonal column is on average closer to the other points of its column than a
point of a square column of the same area, and a finer cut into cells tells the rule more about where the
points are.

| setting (a = 17/10, buffer of 4, lag 6) | first program | second program | stated |
|---|---|---|---|
| **27 cells, three gap bins (edges 0.55, 1.5 mean gaps)** | 0.8821992886 (hexsym.c) | 0.8822028685 (colsym.c) | **0.8822029** |
| 12 cells, four gap bins (edges 0.3, 0.8, 1.6 mean gaps) | 0.8895530906 (hexcert.c) | 0.8895612960 (colcert.c) | 0.8895613 |
| 12 cells, three gap bins (edges 0.4, 1.2 mean gaps) | 0.8920746348 (hexcert.c) | | |

The two programs were written separately; the second from the proof text. The weaker value is stated:
**beta_TSP(3) <= 0.8822029** (12 cells: 0.8895613, so -0.0073584; square columns: 0.8940129). The two values of
a line differ by a few 1e-6 because the programs bound the table of step lengths in different ways (NOTE.md,
sections H4.4 and H8).

Page row (3D tour, upper bound): 0.8822029, previous 0.8895613.

## What is new for 27 cells

- Nothing in the proof: NOTE.md, sections H1 to H5, is written for a cut into 3 G^2 cells.
- With 27 cells the table of the finite check has 7,547,525,082 entries. Both programs store it by a pair of
  cells under the six maps of the cell pattern (NOTE.md, section H6): 1,304,510,508 numbers. The check itself is
  made at every one of the 7,547,525,082 post-decision states. The two programs use different pairs.
- hexsym.c is hexcert.c with this storage rule and with the 50 configurations that can occur (section H5).
  colsym.c is colcert.c with its storage rule. In both, the part that computes the table of step lengths is
  the text of the earlier program.

## Files

| file | what it is |
|---|---|
| NOTE.md | the changes to the buffer note (sections H1 to H9: cells, tiling, table, finite check, storage rule, results) |
| program1/hexsym.c | first program for 27 cells (C, OpenMP); iv.h, ivexp.h are the interval headers of ../../mst/interval/ |
| program1/logs27/ | main_27_B4_lag6_3bins.log (the main run; the .err file holds the progress lines), small_tests.log, the three runs of the test setting with 27 cells and B = 4, selftest_inf.log (a deliberate failure must end with FAILED) |
| program2/colsym.c | second program for 27 cells (C, OpenMP, no other files needed) |
| program2/logs27/ | main_27_B4_lag6_3bins.log (the main run), small_settings.log (colcert.c and colsym.c side by side), scan_width.log, tune_edges_12cells.log (choice of a and of the two bin edges, 12 cells) |
| program1/hexcert.c, program1/RESULT.md and the other files of program1/ | first program for 12 cells, its runs and logs |
| program1/check_table.py, table_small.txt | a float check of the table against sampling (not part of the proof) |
| program2/colcert.c, program2/CHECK.md, program2/logs/ | second program for 12 cells, its write-up and logs |
| program2/ref.py, fcheck.py | float reference values for small settings (not part of the proof) |

## Rerun, 27 cells

    cd program1
    gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o hexsym hexsym.c -lm
    OMP_NUM_THREADS=4 ./hexsym 17 10 3 4 6 5 1156 64 1600 36 44 120

Expected: `CERTIFIED: g* <= 0.8821992886`. 92 minutes on 4 threads (36 sweeps of about 130 s, then the check at
every state, 13 minutes); two tables of 5.22 GB, 10.4 GB in all. With `CKPT=file` the table is saved every 5 sweeps.

    cd program2
    gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o colsym colsym.c -lm
    OMP_NUM_THREADS=4 ./colsym h3 289 100 4 6 64 80 1600 3 44 120 2e-6 45

The run in the log was built with `gcc -O2 -fopenmp -frounding-math`; a repeat with the full line above gave the
same output. The first line of its log names the program "colcert" (the banner was not changed). Both programs need
a system with 64-bit `long` (they were run on x86-64 Linux).

Expected last line: `CERTIFIED  g* <= 0.8822028685`. 62 minutes on 4 threads (31 sweeps of about 100 s, then the
check at every state, 10 minutes); two tables of 5.22 GB, 10.5 GB in all.

A small setting for a quick test (27 cells, buffer 3, lag 4, two bins; a few seconds each):

    ./hexsym 17 10 3 3 4 5 1156 32 1600 80 56          expected: CERTIFIED: g* <= 0.9078316677
    ./colsym h3 289 100 3 4 32 80 1600 2 56 5e-6       expected: CERTIFIED  g* <= 0.9078478549

## Rerun, 12 cells

    cd program1
    gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o hexcert hexcert.c -lm
    OMP_NUM_THREADS=4 ./hexcert 17 10 2 4 6 5 1156 64 1600 36 24 64 128

Expected last line: `CERTIFIED: g* <= 0.8895530906`. About 2 hours on 4 threads, two tables of 2.64 GB.

    cd program2
    gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o colcert colcert.c -lm
    OMP_NUM_THREADS=4 ./colcert h2 289 100 4 6 64 80 1600 4 24 64 128 2e-6 40

Expected last line: `CERTIFIED  g* <= 0.8895612960`. About 40 minutes on 4 threads, two tables of 5.7 GB.

## Checks made on the new programs (not part of the proof)

- hexsym.c against hexcert.c on three settings: the same digits (on one of them only when all configurations
  are kept, otherwise 8e-9 lower); with the storage rule on and off the same digits (NOTE.md, section H8;
  program1/logs27/).
- colsym.c against colcert.c on six settings, three of them with 27 cells: the same digits
  (program2/logs27/small_settings.log, with stop tolerance 5e-6, and scan_width.log).
- The two new programs against each other: same counts of states and of stored numbers on every setting, values
  within 4e-5 (small settings, coarse lattice) and 3.6e-6 (main run).
- A direct simulation of the certified policy of hexsym.c on 2e7 points: 0.88218 per point.
- A wrong table address would not be seen by the guards inside hexsym.c. That its addresses are right rests on
  the comparison with hexcert.c above (which has no pair rule), on NOSYM=1 for the pair rule itself, and on the
  simulation.
