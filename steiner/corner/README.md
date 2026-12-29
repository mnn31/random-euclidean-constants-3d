# The dominant corner rule in three dimensions

Manan Gupta, December 2026. Computer-assisted, not peer reviewed.

**Result.** For a Poisson process of intensity 1 in R^3, the rule of NOTE.md removes, per point, a certified length

    s >= 0.0113499

from the minimum spanning tree by replacing edge pairs with Steiner stars. So gamma_3 <= beta_3 - s for the
Steiner tree constant gamma_3 and the minimum spanning tree constant beta_3 of R^3. With beta_3 <= 0.6584736
(../../mst/three_move/) this reads gamma_3 <= 0.6471237 (0.6584736 - 0.0113499). NOTE.md uses the earlier
beta_3 <= 0.6621691, which gave 0.6508192.

**Second release.** The rule and its proof are those of the first release. What is new is the bound of the
rejection term on a box (NOTE.md section 9): the void volume is bounded with the identity for the union of three
sets, taken for a ball of full radius at the lower radius of the box, and the triple intersection is kept. Two
programs were written separately:

| | first release (NOTE.md 6.5) | second release (NOTE.md 9) |
|---|---|---|
| program 1 | 0.0102514 (program1/rej3f.c) | 0.0113499 (program1/rej3h.c) |
| program 2 | 0.0108702 (program2/corner_rej2.c) | 0.0113726 (program2/corner_rej2w.c) |
| stated (the smaller) | 0.0102514 | 0.0113499 |

The two programs use different main cells and different boxes, so their values differ. The earlier 3D rule gave
0.0061142. (The first version of this folder had s >= 0.0093317, from blocks 1/64.)

## Files

- NOTE.md: the rule, the proof that it is admissible, the integral formulas, and the cell bounds that the
  programs implement (section 6; the triple term is in 6.5). Values of the first release are in section 8.
  Section 9 has the sharper bounds on a box and the values of the second release (9.8).
- program1/: C sources. iv.h (intervals with one rounding mode), ugeo.h and geo3.h (areas and volumes of unions
  and intersections of discs and balls), main3.c (main term), rej3s.c (rejection term and the final sum; this is
  the exact source that gave 0.0093317). combine.py adds a main-term file and a rejection file block by block
  with exact sums. rej3s_v1.c is the first version of rej3s.c (no triple term); it produced the rows of NOTE.md
  section 8 without the triple term.
- program1/rej3h.c: program 1 of the second release (NOTE.md 9.3 and 9.4). It takes a block file of the main
  term (main3.c) and gives a block file of rejection bounds, which combine.py adds to the main file. The headers
  iv.h, ugeo.h and geo3.h are those of the first release, unchanged. Its head comment names "PROOF.md section 6"
  for the method: that is NOTE.md section 6. In the source: W1 and Wcf are the closed form at the lower radius
  (A, Lemma 1), the argument T of rowvals carries the triple terms that a box inherits (B), capf and kap are the
  growth along the ray (Lemma 4, C), sub is the sum over sub-boxes (D), rec is the recursion over boxes.
- program1/CHECK_H.md: the run of rej3h.c, the sums, the reruns made from this folder, the tests.
- program1/h/run/: the run that gives 0.0113499. RUN.txt (record with the sha256 of source, main file, class
  list, output and checkpoint), go.sh (the run line), rej_h.log (output of the program), rej_h.txt.gz (the block
  file of rejection bounds; inf marks a class entry that was left out), rej_h.ckpt.gz (checkpoint, one line per
  block in hexadecimal), skip.txt (the class list: block, block, mask of the classes to compute; a block that is
  not listed is computed in all classes), mkskip.py (makes the class list from a main file and a rejection file),
  combine_main2048_rej_h.log (output of combine.py: s >= 0.0113499), entrycmp.log and blockcmp.log (outputs of
  two tests). The main file m2048_128.txt of these logs is program1/logs/finer/main_2048_128.txt.gz, unpacked.
- program1/h/rerun/: runs made from this folder. small_m512_64_nf512_tol1e-6.log and .txt.gz (a small setting,
  5 minutes), sample18.txt, skip_sample18.txt, sample18.log, sample18_lines.txt (18 blocks at the full setting),
  count_entries.py and count_entries.log (counts of the class entries and exact sums), p1p2.log (output of
  h/check/p1p2.py: the rejection bounds of the two programs on the 15,880 class entries that both have).
- program1/h/check/, program1/h/mcf.py, vol.py, pointcmp.py: float tests of rej3h.c (point tests of the box
  routines, the bound of a whole box and of whole blocks against Monte Carlo values with exact volumes, two
  rejection files entry by entry). Not part of the proof.
- program1/logs/:
  - m512_64.log, m512_64.txt: main term, cells 1/512, blocks 1/64.
  - m1024_128.log, m1024_128.txt: main term, cells 1/1024, blocks 1/128.
  - rt512_64.log, rt512_64.txt: rejection with the triple term and final sum on blocks 1/64 (s >= 0.0089845 with
    the main term of m512_64.txt).
  - st1024_64.log: the finer main term combined with the rejection of rt512_64.txt: s >= 0.0093317.
  - r512_64.log, r512_64.txt, s1024_64.log: the same three steps with rej3s_v1.c (0.0086256 and 0.0089651).
  - finer/: the run of the first release. main_2048_128.log and main_2048_128.txt.gz (main term, cells 1/2048,
    blocks 1/128; called m2048_128.txt in the logs), rej_1024_128_f4096.log, .txt.gz and .ckpt.gz (rejection with
    blocks 1/128, subcells 1/4096, steering 1e-8 0.01 0.015 0.001; called f128.out and f128.ck in the logs),
    combine_main2048_rej128.log: s >= 0.0102514. combine_main1024_rej128.log (0.0100629) and
    combine_main2048_rej64.log (0.0095080) are the two intermediate rows of NOTE.md section 8;
    combine2_main2048_rej128_rej64.log takes the better of the fine and the coarse file per block (0.0102515).
    rej_512_64_triple.txt.gz is a copy of the block file of the earlier run. sample_*.log are float estimates on
    a subset of the blocks that chose the setting; they are not bounds.
- program1/rej3f.c: rej3s.c with a checkpoint file (REJ_CKPT) and a diagnostic selection of blocks (REJ_SEL, not a
  bound) added; the arithmetic is the same. combine2.py: the better of two rejection files per coarse block.
- program1/CHECK.md, program1/check/: a test of the rejection program against a direct simulation of the point
  process, per frame and class and point by point, and against 16 deliberately wrong versions of the program.
  Not part of the proof.
- program2/: the second program.
  - corner_main2.c, corner_rej2.c, CHECK.md and the logs without the prefix w_: the first release.
  - corner_rej2w.c: corner_rej2.c with the bounds (W1), (W2), (W3) of NOTE.md 9.5 added to its box routine, and
    the triple term of 9.6. The bounds of 6.5 are kept and the larger lower bound of W is used.
  - W_NOTE.md: where the references "W_NOTE.md" in the comments of corner_rej2w.c point to in NOTE.md.
  - CHECK_W.md: tests and runs of corner_rej2w.c.
  - resum_w.py: exact rational re-sum of a file of block lines, and a comparison block by block with a file of
    the first release.
  - sample107.txt: a list of 107 blocks for sample runs (not certificates).
  - blocks42.txt, logs/w_blocks42_rerun.log, logs/w_blocks42_rerun_checkpoint.txt: 42 blocks of the full run
    computed a second time; the block lines are identical to those of the run (not a certificate by itself).
  - logs/w_run_nb128_n4096_nf4096_tol2.5e-14.log, logs/w_blocks_nb128_checkpoint.txt: the run that gives
    0.0113726 and its 6,976 block lines.
  - logs/w_resum_nb128_vs_first_release.log: output of resum_w.py.
  - logs/w_run_nb32_n256_nf256_tol1e-12.log: a small setting (3 minutes) for a quick rerun.
  - logs/w_selftest.log, logs/w_sample107_tol2.5e-14.log, logs/w_sample107_tol1e-14.log: float self-test and two
    sample runs.

## Rerun

### Second release

Program 2. Memory: a few MB (3.9 MB resident, measured in the first minutes of the full run; the tables are small
and nothing is stored per box).

    cd program2
    gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -o corner_rej2w corner_rej2w.c -lm
    ALLBLK=1 ./corner_rej2w 32 256 256 1e-12                 # small setting: s >= 0.0085976, 3 minutes on 4 threads
    CKPT=w128.ck ./corner_rej2w 128 4096 4096 2.5e-14        # s >= 0.0113726, 2 h 43 min on 4 threads
    python3 resum_w.py w128.ck logs/blocks_nb128_checkpoint.txt       # exact re-sum, under a minute
    SELFTEST=1 SELFN=8000 ./corner_rej2w 128 4096 4096 2.5e-14        # float self-test, 1 minute, not a proof
    BLOCKS=blocks42.txt CKPT=b42.ck ./corner_rej2w 128 4096 4096 2.5e-14   # 42 blocks of the full run, 3 minutes; lines as in logs/w_blocks_nb128_checkpoint.txt

The arguments are: blocks 1/NB, main cells 1/N, subcells 1/NF, box tolerance. The outputs must agree with
logs/w_run_nb32_n256_nf256_tol1e-12.log and logs/w_run_nb128_n4096_nf4096_tol2.5e-14.log; the line
"CERTIFIED s >= ..." is the certified saving, and "ambiguous J" and "iv_fail blocks" must be 0. With CKPT the
program appends one line per finished block and a rerun continues from the file; the block lines must agree with
logs/w_blocks_nb128_checkpoint.txt (in another order; the number of threads did not change a block line in a test
at the small setting, program2/CHECK_W.md section 3). The tolerance changes the value but not its validity. NB must be
even, and N and NF must be multiples of NB: the program divides without a test, and with other numbers the
table Omega or the main cells would not fit the blocks and the printed value would not be a bound. The runs of
this release (128, 4096, 4096 and 32, 256, 256) satisfy this. Runs
with BLOCKS, FMASK, KMASK, BUG or a single block print "NOT A CERTIFICATE". NONEW=1 (bounds of 6.5 only),
NOTRIPLE=1 (no triple term), INH=0 (a triple term for every box) and NSLT=k (slices) give valid bounds of other
sizes.

Program 1. Memory: a few MB (4.9 MB resident, measured in a sample run at the full setting).

    cd program1
    gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -DNTS=64 -o rej3h rej3h.c -lm
    ./rej3h logs/m512_64.txt 512 1e-6 0.03 0.03125 0.002 0.05 1 small.txt      # small setting: s >= 0.0070425, 5 minutes on 4 threads
    python3 combine.py logs/m512_64.txt small.txt                               # the same value from exact sums
    gunzip -c logs/finer/main_2048_128.txt.gz > m2048_128.txt
    REJ_SKIP=h/run/skip.txt REJ_CKPT=rej_h.ckpt ./rej3h m2048_128.txt 4096 1e-9 0.01 0.015 0.001 0.05 2 rej_h.txt   # 4 h 31 min on 4 threads
    python3 combine.py m2048_128.txt rej_h.txt                                  # s >= 0.0113499
    REJ_SKIP=h/rerun/skip_sample18.txt ./rej3h m2048_128.txt 4096 1e-9 0.01 0.015 0.001 0.05 2 s18.txt   # 18 blocks of the full run, about 1 minute

The arguments are: main file, subcells 1/NF, absolute and relative stopping tolerance, the box size below which a
box is split only for the gain test, the smallest radial width, the box size above which triple terms are
computed (they are inherited below), the depth of the sub-boxes, the output file. They change the value but not
its validity. The outputs must agree with h/rerun/small_m512_64_nf512_tol1e-6.log, h/run/rej_h.log and
h/run/combine_main2048_rej_h.log; the lines of the 18 blocks of h/rerun/sample18.txt in s18.txt must be the lines
of h/rerun/sample18_lines.txt, which are the lines of these blocks in h/run/rej_h.txt.gz. REJ_SKIP names a class
list: the classes that it leaves out get the entry inf and count 0 in the sum, which can only lower s
(NOTE.md 9.8). In the line "boxes ... skipped ..." of rej3h the second number is the number of class entries
with a positive main term that were left out (4,571 in the full run), not a number of boxes. With REJ_CKPT the
program appends one line per finished block and a rerun reads them back; the full run was made in one piece.

### First release

    cd program1
    gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o main3 main3.c -lm
    gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -DNTS=16 -o rej3s rej3s.c -lm
    ./main3 512 64 m512_64.txt                                        # about 8 minutes on 3 cores
    ./rej3s m512_64.txt 1024 1e-8 0.03 0.03125 0.002 rt512_64.txt     # about 1 hour on 4 cores
    ./main3 1024 128 m1024_128.txt                                    # about 35 minutes on 3 cores
    python3 combine.py m1024_128.txt rt512_64.txt                     # exact sums, a few seconds

The value 0.0102514 (logs/finer/):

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
- program2/logs/w_run_*.log: first line: start time and sha256 of the source. Then the options of the volume
  bound; the setting, the number of blocks and boxes, "ambiguous J" and "iv_fail blocks" (both must be 0); main
  term and sum of the rejection bounds by class; with ALLBLK=1 the rejection by frame and class; the certified
  saving by class.
- program2/logs/w_blocks_nb128_checkpoint.txt: one line per block: program version, the setting, block indices,
  then main term, rejection bound and net term for the three classes as hexadecimal floats, and the number of
  boxes.
