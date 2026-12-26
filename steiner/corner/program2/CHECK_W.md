# corner_rej2w.c: the second program with the bounds (W1), (W2), (W3)

corner_rej2w.c is corner_rej2.c (the second program of the first release, CHECK.md) with one change in the
mathematics: the lower bound of W = |U u D| in the IN, OUT and CUT rows also uses the bounds (W1), (W2), (W3) of
NOTE.md 9.5, with the triple term of 9.6. The bounds of 6.5 are still computed and the larger value is used. The
main term, the frames, the row conditions, the gain test, the table Omega, the boxes, the far term and the final
sum are the code of corner_rej2.c. It was written from NOTE.md 9.2, 9.5 and 9.6 without reading the source of
program 1.

Options added: NONEW=1 (bounds of 6.5 only: this is corner_rej2.c), NOTRIPLE=1 (T_lo = 0), INH=0 (a triple term
for every box; the default takes the triple terms of the IN rows from the parent box where that already brings
the box under the tolerance), NSLT=k (slices of the triple term, default 16), BLOCKS=file (a list of blocks; the
output is then not a certificate). All of them except BLOCKS give valid bounds.

Build: gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -o corner_rej2w corner_rej2w.c -lm

## 1. The run of the second release

    CKPT=<file> OMP_NUM_THREADS=4 ./corner_rej2w 128 4096 4096 2.5e-14

Blocks 1/128, main cells 1/4096, subcells 1/4096, box tolerance 2.5e-14: the setting of the run of corner_rej2.c
at blocks 1/128 in the first release. One run without a restart on 26 December 2026, 05:52:16 to 08:35:20 UTC
(9,784 s, 4 threads, on a machine that ran other jobs part of the time). Log:
logs/w_run_nb128_n4096_nf4096_tol2.5e-14.log. Block lines: logs/w_blocks_nb128_checkpoint.txt (6,976 lines,
hexadecimal floats).

    corner_rej2w-r1  NB=128 N=4096 NF=4096 TOL=2.5e-14 DA=11  blocks 6976 boxes 12549092109 ambiguous J 0 iv_fail blocks 0
    options: FMASK=15 KMASK=15 BUG=none ALLBLK=0 single block=0 checkpoint file=yes
    main (blocks used) 0.0159784 = 0.0088213 + 0.0033835 + 0.0037734
    rej  (float sum)   0.0047262 = 0.0030099 + 0.0011967 + 0.0005195
    CERTIFIED s >= 0.0113726  (E1 0.0058831, E2 0.0022345, E3 0.0032549)

| | corner_rej2.c (first release) | corner_rej2w.c |
|---|---|---|
| value | 0.0108702 | **0.0113726** |
| E1, E2, E3 | 0.0056042, 0.0021120, 0.0031540 | 0.0058831, 0.0022345, 0.0032549 |
| sum of the rejection bounds of the blocks | 0.0053211 | 0.0047262 (ratio 0.888) |
| box evaluations | 12,850,387,122 | 12,549,092,109 |
| time, 4 threads | 12,236 s | 9,784 s |

The word "boxes" in the log lines counts box evaluations. In corner_rej2w.c a box that is not accepted with the
triple terms of its parent is evaluated a second time with its own, and both evaluations are counted; in
corner_rej2.c every box is evaluated once. So the two counts of the table are not the same thing.

The value is 4.6 percent above the one of the first release at the same setting. It comes from one run of this
program. The value of program 1 of the second release is in NOTE.md 9.8; the smaller of the two is the stated one.

## 2. Exact re-sum and comparison with the block lines of the first release

    python3 resum_w.py logs/w_blocks_nb128_checkpoint.txt logs/blocks_nb128_checkpoint.txt

resum_w.py reads the hexadecimal floats exactly and adds them as rational numbers. Output:
logs/w_resum_nb128_vs_first_release.log.

- 6,976 blocks in both files, the same blocks, none twice.
- Every net term lies in [0, main - rejection]. Exact sum of the net terms: 0.0113726227 (the program adds with
  rounding down and prints 0.0113726).
- The main terms are equal bit for bit in all 6,976 blocks. That part of the code is unchanged.
- The new rejection bound is not larger than the old one in 20,916 of the 20,928 class terms. In 12 class terms of
  11 blocks with small terms it is larger, by 8.6e-10 in total. The cause is the tolerance: a box is split while
  its bound, summed over the rows, is above the tolerance; with the smaller bounds of the other rows a box stops
  earlier, and a row whose bound did not change is then evaluated on larger boxes (for example block (0, 5):
  12,148 boxes against 15,330). Both values are valid bounds. Taking for every block and class the better of the
  two files would add 8.6e-10.

## 3. A small setting

    ALLBLK=1 ./corner_rej2w 32 256 256 1e-12

logs/w_run_nb32_n256_nf256_tol1e-12.log, 3 minutes on 4 threads: s >= 0.0085976, against 0.0078802 of
corner_rej2.c at the same setting (logs/run_nb32_n256_nf256_tol1e-12.log). The main terms agree in all digits
printed. By frame and class every rejection sum is smaller, except the row of frame 3 in E3 (OUT at e1), whose
bound is unchanged: 0.0003521 against 0.0003520, the effect of the tolerance described in section 2.
The same setting with 1 thread and with 3 threads, each with a checkpoint file, gives the same 503 block lines bit
for bit and the same printed values as the run with 4 threads.

## 4. Float self-test of the volume bound (not a proof)

    SELFTEST=1 SELFN=8000 ./corner_rej2w 128 4096 4096 2.5e-14          (logs/w_selftest.log)

For a random block, a random box and a random point of both, W of the three balls is computed in floating point
(closed lenses, triple term by 4000 midpoint slices, error about 1e-7) and compared with the lower bound W_lo of
the box, for the IN, OUT and CUT rows. Blocks 1/128, 8000 trials: 4,406 comparisons, none with W_lo > W, smallest
W/W_lo = 1.0000044. The two self-tests of corner_rej2.c (frames: 571,773 distance checks; rows: 4,619 row checks)
also pass. With SELFINH=1 the triple terms are taken from a box of twice the size whose lower radius is not
larger: 0 bad of 4,406 and of 4,416.

Mean of (W/W_lo)^(10/3), the factor lost in the density, at random points (uniform random boxes, not weighted by
the integrand), blocks 1/128:

| boxes | bound | IN E1 | IN E2 | IN E3 | OUT | CUT |
|---|---|---|---|---|---|---|
| 16/2048 of the angle range, 1/64 in r | 6.5 | 1.177 | 1.194 | 1.470 | 1.046 | 1.162 |
| | 9.5 without the triple term | 1.061 | 1.073 | 1.271 | 1.044 | 1.160 |
| | 9.5 | 1.054 | 1.057 | 1.125 | 1.024 | 1.061 |
| 4/2048, 1/256 in r | 6.5 | 1.077 | 1.088 | 1.330 | 1.043 | 1.154 |
| | 9.5 | 1.032 | 1.033 | 1.091 | 1.022 | 1.052 |

With blocks of side 1/4096, boxes of angular size 1/2048 of the range and 64 slices the mean factor is 1.002 to
1.008.

Commands (the first table row is the default; SELFWS is the angular size of the box in units of 1/2048 of the
range, SELFRD the divisor of its radial width, NSLT the number of slices):

    SELFTEST=1 SELFN=8000 ./corner_rej2w 128 4096 4096 2.5e-14                                  # rows 16/2048, 1/64
    SELFTEST=1 SELFN=8000 SELFWS=4 SELFRD=256 ./corner_rej2w 128 4096 4096 2.5e-14              # rows 4/2048, 1/256
    SELFTEST=1 SELFN=4000 SELFWS=1 SELFRD=4096 NSLT=64 ./corner_rej2w 4096 4096 4096 2.5e-14    # the last sentence

The rows "6.5" and "9.5 without the triple term" add NONEW=1 and NOTRIPLE=1. The second and third command were
run again for this file: 1.032, 1.033, 1.091, 1.022, 1.052 and 1.0017, 1.0021, 1.0077, 1.0015, 1.0054. So the bound tends to the exact value; what is lost at blocks 1/128 comes from the size of the block.

## 5. Sample runs (not certificates)

BLOCKS=sample107.txt, 107 blocks of side 1/128, main cells 1/1024, subcells 1/4096. Sample main term 0.0002509 in
all rows.

| run | rejection of the sample | net value of the sample | boxes |
|---|---|---|---|
| NONEW=1 (corner_rej2.c), tolerance 2.5e-14 | 0.0000851 | 0.0001700 | 2.02e8 |
| INH=0, tolerance 2.5e-14 | 0.0000754 | 0.0001783 | 1.76e8 |
| default, tolerance 2.5e-14 (logs/w_sample107_tol2.5e-14.log) | 0.0000756 | 0.0001782 | 1.98e8 |
| default, tolerance 1e-14 (logs/w_sample107_tol1e-14.log) | 0.0000734 | 0.0001799 | 4.79e8 |

## 6. What was not done

- No run with a tolerance below 2.5e-14 on all blocks. The last sample row suggests a gain of about 1 percent at
  2.4 times the boxes.
- The run of section 1 was made once in full. Its block lines were re-summed exactly. 42 of its 6,976 blocks
  (blocks42.txt: 40 taken at random, 2 by name) were computed a second time at that setting, 72,136,642 box
  evaluations in 150 s: all 42 block lines are identical to those of the run
  (logs/w_blocks42_rerun.log, logs/w_blocks42_rerun_checkpoint.txt).
- The deliberate-error tests of CHECK.md (BUG) were made for corner_rej2.c and were not repeated for this file;
  the code they test is unchanged.
