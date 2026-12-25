# The dominant corner rule in three dimensions

**Result.** For a Poisson process of intensity 1 in R^3, the rule of NOTE.md removes, per point, a certified length

    s >= 0.0093317

from the minimum spanning tree by replacing edge pairs with Steiner stars. So gamma_3 <= beta_3 - 0.0093317 for
the Steiner tree constant gamma_3 and the minimum spanning tree constant beta_3 of R^3. The earlier 3D rule gave
0.0061142; the gain is 0.0032175. With beta_3 <= 0.6659218 this reads gamma_3 <= 0.6565901, and with
beta_3 <= 0.6634078 (../../mst/two_move_w/) gamma_3 <= 0.6540761.

Computer-assisted, not peer reviewed.

Two programs were written separately. Program 1 (this folder's program1/) gives 0.0093317. Program 2 (program2/)
gives a larger value at the same block size. The smaller value is the stated one.

## Files

- NOTE.md: the rule, the proof that it is admissible, the integral formulas, and the cell bounds that the
  programs implement (section 6; the triple term is in 6.5). Values are in section 8.
- program1/: C sources. iv.h (intervals with one rounding mode), ugeo.h and geo3.h (areas and volumes of unions
  and intersections of discs and balls), main3.c (main term), rej3s.c (rejection term and the final sum; this is
  the exact source that gave 0.0093317). combine.py adds a main-term file and a rejection file block by block
  with exact sums. rej3s_v1.c is the first version of rej3s.c (no triple term); it produced the rows of NOTE.md
  section 8 without the triple term.
- program1/logs/:
  - m512_64.log, m512_64.txt: main term, cells 1/512, blocks 1/64.
  - m1024_128.log, m1024_128.txt: main term, cells 1/1024, blocks 1/128.
  - rt512_64.log, rt512_64.txt: rejection with the triple term and final sum on blocks 1/64 (s >= 0.0089845 with
    the main term of m512_64.txt).
  - st1024_64.log: the finer main term combined with the rejection of rt512_64.txt: **s >= 0.0093317**.
  - r512_64.log, r512_64.txt, s1024_64.log: the same three steps with rej3s_v1.c (0.0086256 and 0.0089651).
- program1/CHECK.md, program1/check/: a test of the rejection program against a direct simulation of the point
  process, per frame and class and point by point, and against 16 deliberately wrong versions of the program.
  Not part of the proof.
- program2/: the second program.

## Rerun

    cd program1
    gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o main3 main3.c -lm
    gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -DNTS=16 -o rej3s rej3s.c -lm
    ./main3 512 64 m512_64.txt                                        # about 8 minutes on 3 cores
    ./rej3s m512_64.txt 1024 1e-8 0.03 0.03125 0.002 rt512_64.txt     # about 1 hour on 4 cores
    ./main3 1024 128 m1024_128.txt                                    # about 35 minutes on 3 cores
    python3 combine.py m1024_128.txt rt512_64.txt                     # exact sums, a few seconds

The outputs must agree with logs/m512_64.log, logs/rt512_64.log, logs/m1024_128.log and logs/st1024_64.log. The
line "s >= ..." of the last one is the certified saving. The main-term bound of a block is a sum over its cells
and the rejection bound of a block does not depend on the cells, so a finer main-term file may be combined with
a rejection file on coarser blocks.

The four numbers after the subcell count (two tolerances, the box size below which a box is split only for the
gain test, and the smallest radial width) change the value but not its validity. The environment variables
REJ_THIN and REJ_SUB give diagnostic runs that are not bounds (the program says so in its first line); REJ_NOT
switches the triple term off.

The programs need a C compiler with OpenMP and IEEE double arithmetic with directed rounding (tested with GCC 13
on x86-64 Linux). The flags above are required: they stop the compiler from reordering or contracting floating
point operations.

## Reading the logs

- m512_64.log: the certified lower bound of the main term by class, the number of cells and the number of cells
  where an enclosure failed (must be 0).
- m512_64.txt: one line per block: block indices, main term by class, cell count.
- rt512_64.log: main term, upper bound of the rejection term and net value by class; the certified saving; the
  number of boxes and of skipped boxes (must be 0); the rejection by frame and class.
- rt512_64.txt: one line per block: block indices, main term by class, rejection by class.
- st1024_64.log: main term by class, net value by class, and the certified saving.
