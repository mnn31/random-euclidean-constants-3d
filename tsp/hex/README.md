# beta_TSP(3) <= 0.8895613: the buffer rule in hexagonal columns

Computer-assisted, not peer reviewed. The text is NOTE.md. It improves the upper bound of ../buffer/NOTE.md
(0.8940129, square columns).

The buffer rule of ../buffer/ is kept as it is: the same rule, the same discrete state, the same inequality (5.1)
and its proof. Only the columns change. Their cross-section is now a regular hexagon of area a^2, cut into 12 rhombic
cells instead of 16 squares, and the columns are linked by a snake through the hexagonal tiling. A point of a
hexagonal column is on average closer to the other points of its column than a point of a square column of the same
area, and the step lengths of the rule fall accordingly.

| setting (a = 17/10, buffer of 4, lag 6, 12 cells) | first program | second program |
|---|---|---|
| three gap bins (edges 0.4, 1.2 mean gaps) | 0.8920746 | run in progress |
| four gap bins (edges 0.3, 0.8, 1.6 mean gaps) | 0.8895531 | **0.8895613** |

The two programs were written separately; the second from the proof text alone. The weaker value is stated:
**beta_TSP(3) <= 0.8895613** (square columns: 0.8940129, so -0.0044516). The two values differ by 8.2e-6 because the
second program rounds its table of step lengths a little more coarsely (program2/CHECK.md, section on the main run).

## Files

| file | what it is |
|---|---|
| NOTE.md | the changes to the buffer note (sections H1 to H9: cells, tiling, table, storage rule, results) |
| program1/hexcert.c | first program (C, OpenMP); iv.h, ivexp.h are the interval headers of ../../mst/interval/ |
| program1/RESULT.md | its runs and their logs (cert_B4_4bins.log is the main run; .err files hold the progress lines) |
| program1/check_table.py, table_small.txt | a float check of the table against sampling (not part of the proof) |
| program1/selftest_inf.log | the guard test: a deliberate failure must end with FAILED |
| program2/colcert.c | second program (C, OpenMP, no other files needed) |
| program2/CHECK.md | the line-by-line check of NOTE.md and the write-up of the second program |
| program2/ref.py, fcheck.py | float reference values for small settings (not part of the proof) |
| program2/logs/ | main_4bins_a17.log (the main run), small settings, deliberate errors, table entries |

## Rerun

    cd program1
    gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o hexcert hexcert.c -lm
    OMP_NUM_THREADS=4 ./hexcert 17 10 2 4 6 5 1156 64 1600 36 24 64 128

Expected last line: `CERTIFIED: g* <= 0.8895530906`. About 2 hours on 4 threads, two tables of 2.64 GB.

    cd program2
    gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o colcert colcert.c -lm
    OMP_NUM_THREADS=4 ./colcert h2 289 100 4 6 64 80 1600 4 24 64 128 2e-6 40

Expected last line: `CERTIFIED  g* <= 0.8895612960`. About 40 minutes on 4 threads, two tables of 5.7 GB.
