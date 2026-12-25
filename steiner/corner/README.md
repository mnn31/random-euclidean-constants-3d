# The dominant corner rule in three dimensions

**Result.** For a Poisson process of intensity 1 in R^3, the rule of NOTE.md removes, per point, a certified length

    s >= 0.0102514

from the minimum spanning tree by replacing edge pairs with Steiner stars. So gamma_3 <= beta_3 - 0.0102514 for
the Steiner tree constant gamma_3 and the minimum spanning tree constant beta_3 of R^3. The earlier 3D rule gave
0.0061142; the gain is 0.0041372. With beta_3 <= 0.6621691 (../../mst/two_move_w/) this reads
gamma_3 <= 0.6519177. (The first release of this folder had s >= 0.0093317, from blocks 1/64; the finer run is the
same proof and program with finer blocks, cells and subcells.)

Computer-assisted, not peer reviewed.

Two programs were written separately. Program 1 (this folder's program1/) gives 0.0102514. Program 2 (program2/)
gives a larger value at the same block size (0.0108702). The smaller value is the stated one.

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
  - st1024_64.log: the finer main term combined with the rejection of rt512_64.txt: s >= 0.0093317 (the first release).
  - r512_64.log, r512_64.txt, s1024_64.log: the same three steps with rej3s_v1.c (0.0086256 and 0.0089651).
  - finer/: the stated run. main_2048_128.log and main_2048_128.txt.gz (main term, cells 1/2048, blocks 1/128; called
    m2048_128.txt in the logs), rej_1024_128_f4096.log, .txt.gz and .ckpt.gz (rejection with blocks 1/128, subcells
    1/4096, steering 1e-8 0.01 0.015 0.001; called f128.out and f128.ck in the logs), combine_main2048_rej128.log:
    **s >= 0.0102514**. combine_main1024_rej128.log (0.0100629) and combine_main2048_rej64.log (0.0095080) are the
    two intermediate rows of NOTE.md section 8; combine2_main2048_rej128_rej64.log takes the better of the fine and
    the coarse file per block (0.0102515). rej_512_64_triple.txt.gz is a copy of the block file of the earlier run.
    sample_*.log are float estimates on a subset of the blocks that chose the setting; they are not bounds.
- program1/rej3f.c: rej3s.c with a checkpoint file (REJ_CKPT) and a diagnostic selection of blocks (REJ_SEL, not a
  bound) added; the arithmetic is the same. combine2.py: the better of two rejection files per coarse block.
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

The stated value (logs/finer/):

    gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -DNTS=16 -o rej3f rej3f.c -lm
    ./main3 2048 128 m2048_128.txt                                    # about 2 hours on 2 cores
    REJ_CKPT=f128.ck ./rej3f m1024_128.txt 4096 1e-8 0.01 0.015 0.001 f128.out   # about 3 hours on 4 cores
    python3 combine.py m2048_128.txt f128.out                         # s >= 0.0102514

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
