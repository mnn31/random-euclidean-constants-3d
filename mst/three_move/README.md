# A third move of the search: beta_MST(3) <= 0.6584736

Manan Gupta, December 2026. Computer-assisted, not peer reviewed.

**Result.** The search of ../two_move_w/ (rule W) is continued by a third move. The probability that the third
move finds a point to the left gives a further term Gain_3 > 0 in the bound of the number of components
(W3_LEMMA.md, section 7):

    beta_MST(3) <= 0.6721159872 - Gain_W - Gain_3 <= 0.6621691 - Gain_3,        Gain_3 >= 0.0036955674,

    0.6621691 - 0.0036955674 = 0.6584735326,   rounded up:   beta_MST(3) <= 0.6584736.

(0.6621691 is the bound of ../two_move_w/, itself rounded up; the subtraction is made from this rounded number.)

Gain_3 is an integral over 8 coordinates. Two programs bound it from below. They were written separately:
program 2 was written from W3_LEMMA.md only; program 1, W3_CERT.md and W3_CERT2.md were not opened for it.
W3_CERT.md and W3_CERT2.md list every fact program 1 uses, with proofs; program2/README.md does the same for
program 2, which has its own cell rule.

| program | cells | certified Gain_3 >= | beta_MST(3) <= |
|---|---|---|---|
| (rule W, ../two_move_w/) | | (no third move) | 0.6621691 |
| program 1, first version | side 1/8 | 0.0030373539 | 0.6591318 |
| program 1, second version | side 3/32 | 0.0037275126 | 0.6584416 |
| program 2 | 1/16 for q and q2, 1/32 by 1/32 for q3 | 0.0033635671 | 0.6588056 |
| program 2 | 1/20 for q and q2, 1/40 by 1/40 for q3 | 0.0036955674 | 0.6584736 |
| **stated** (the smaller of the two finest values) | | **0.0036955674** | **0.6584736** |

A float value of Gain_3 is 0.005145 +- 0.000003 (simulation of the search, not part of the proof). The stated
bound keeps 71.8 percent of it (program 1 at 3/32: 72.4 percent).

How much this is: a change in the third decimal of the bound (0.6622 to 0.6585).

## Files

| file | what it is |
|---|---|
| W3_LEMMA.md | the third move, the formula for Gain_3 and its proof (it was written before the programs, so its first lines say that the integral has only been evaluated in floats; the file STAGE_B.md named there, a float study, is not part of this folder) |
| W3_CERT.md | the facts behind program 1: volumes, tables, bounds on a cell, the boundary of the domain |
| W3_CERT2.md | the three changes of the second version of program 1, with the proof of the bound for cut leaves |
| program1/ | w3cert2.c, w3core2.h, w3prim.h (C, OpenMP): the second version, which made the run at 3/32; w3cert.c, w3core.h: the first version, which made the run at 1/8; w3test2.c, w3test.c, w3primtest.c: tests; w3mc.c: float Monte Carlo of the integral (not part of the proof); w3sum.py: the final sum from the progress files; SPLIT.md: parameters, order of the parts and record of the run at 3/32; p3_332_B_start.txt: a start file with placeholders; logs/: all progress files of both runs, the sums and the test logs |
| program2/ | the second program with its own README.md (cell rule and the facts it uses), the sources of its three versions, tests and run logs |
| SHA256SUMS | checksums of all files |

program1/w3cert.c and program2/src/w3cert.c are different programs with the same file name.

## Rerun

Program 2 gives the stated value (the smaller one); its rerun is the third block below.

Program 1 at cell side 3/32:

    cd program1
    gcc -O2 -fopenmp -ffp-contract=off -o w3cert2 w3cert2.c -lm
    DEPTH=3 THR=3e-5 ./w3cert2 3/32 3 p3_332.txt        # about 1 GB; can be stopped and started again
    python3 w3sum.py 11 p3_332.txt                      # exact sum of the 1,331 parts, rounded down: 0.0037275126

Time: the run behind 0.0037275126 was made on three machines (two with 4 threads, one with 3) with the same
sources and parameters, in about 7 hours of wall time and roughly 55 core hours (program1/SPLIT.md). On one
machine with 4 cores this is an estimated 14 to 16 hours; the run was not made that way. The progress files are
in logs/
(p3_332.txt and p3_332_A2.txt to _A5.txt, p3_332_B.txt, p3_332_C.txt), and

    python3 w3sum.py 11 logs/p3_332.txt logs/p3_332_A2.txt logs/p3_332_A3.txt logs/p3_332_A4.txt logs/p3_332_A5.txt logs/p3_332_B.txt logs/p3_332_C.txt

checks that every part is there and that parts computed twice agree (logs/sum_332.log). 103 parts were computed
on two machines; their lines are equal digit for digit.

Program 1 at cell side 1/8 (first version):

    gcc -O2 -fopenmp -ffp-contract=off -o w3cert w3cert.c -lm
    DEPTH=3 THR=3e-5 ./w3cert 1/8 3 p3_8.txt            # 1 h 45 min on 4 cores; logs/p3_8.txt
    python3 w3sum.py 8 p3_8.txt                         # Gain_3 >= 0.0030373539

The program itself prints its sum rounded to nearest (0.0030373540 for this run). The certified number is the
one of w3sum.py, rounded down.

Program 2 (stated value; 20 min for the tables and 80 min for the cells on 4 threads):

    cd program2/src_v3
    gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o w3cert w3cert.c -lm
    mkdir tab
    MT=40 LOG=parts.txt TDIR=tab ./w3cert 20 40 40 80 10 20 20      # prints CERTIFIED Gain_3 >= 0.0036955684
    cd .. && python3 sum_parts.py runs/run_20_40_40.parts 3200      # exact sum of the logged parts: 0.0036955684475

The value is quoted minus 1e-9: 0.0036955674 (see below and program2/README.md). The run at 1/16 and the tests
of program 2 are in program2/README.md. That README was written for the program alone; it gives two older float
values of Gain_3 (0.005138 +- 0.000006 and 0.005148 +- 0.000009), which agree with the one above.

Test of program 1 with the third move switched off (the same code bounds Gain_W of rule W):

    DEPTH=4 ./w3cert2 1/8 2 t.txt                       # Gain_W >= 0.0088304071; released value at a finer side: 0.0099469842

## Tests

Program 1:
- Bounds of single volumes against float quadrature: two balls 11,495 cases, three balls 1,131 cases, 0 violations
  (w3primtest 200 48 48).
- Linear bounds of A3 and L3 on leaves against float values at random points: 0 violations (w3test2 pt).
- Share bounds of cut boxes against counted random points: 0 violations (w3test2 meas).
- Values of cut leaves against Monte Carlo integrals: 0 violations (w3test2 cut).
- With the new bound for cut leaves switched off, the second version gives the digits of the first.
- Parts computed on two machines are equal digit for digit.
- Logs: program1/logs/cert_tests.log (first version), cert2_tests.log (second version).

Program 2: interval bounds of the volumes against float values on 3000 random triples of balls; 400 random cells
at the grid of the run with 2000 points each, five checks, no failure; five builds that are wrong on purpose, the
cell check fails for each; the source of the run at 1/16 built again, 8 parts equal bit for bit.

## Quick check of the folder (a few minutes)

Both programs were built again from this folder alone (gcc 13.3.0, x86-64, 4 threads), with these results:

    cd program1
    for p in w3cert2 w3cert w3test2 w3primtest; do gcc -O2 -fopenmp -ffp-contract=off -o $p $p.c -lm; done
    python3 w3sum.py 8 logs/p3_8.txt                    # ALL 512 PARTS, each once. Certified: gain >= 0.0030373539
    python3 w3sum.py 11 logs/p3_332.txt logs/p3_332_A2.txt logs/p3_332_A3.txt logs/p3_332_A4.txt logs/p3_332_A5.txt logs/p3_332_B.txt logs/p3_332_C.txt
                                                        # ALL 1331 PARTS, each once. Certified: gain >= 0.0037275126
    ./w3primtest 200 48 48                              # violations 0
    DEPTH=8 ./w3test2 pt 1500 1 1/8 3                   # cells 143, points 3220, violations 0
    DEPTH=8 ./w3test2 meas 1500 1 1/8 3                 # cut boxes 787, violations 0
    DEPTH=3 ./w3test2 cut 20000 2 1/8 3                 # cut leaves 193, violations 0

Single parts again, with a start file that has placeholders for all other parts (program1/SPLIT.md): the parts
(3,5,0), (7,3,4), (0,0,7), (5,1,2) of the run at 1/8 with w3cert (80 seconds) and the parts (0,0,10), (10,2,3),
(6,1,0), (8,8,1) of the run at 3/32 with w3cert2 (55 seconds) gave the lines of the logs digit for digit.

    cd program2
    python3 sum_parts.py runs/run_20_40_40.parts 3200   # exact sum of the parts, truncated: 0.0036955684475
    python3 sum_parts.py runs/run_16_32_32.parts 2048   # exact sum of the parts, truncated: 0.0033635671693
    cd src_v3      (and the same in src)
    gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o w3cert w3cert.c -lm
    mkdir t8 && TDIR=t8 ./w3cert 8 8 8 64 8 8 8         # CERTIFIED Gain_3 >= 0.0012844533 (40 seconds), both versions
    cd ../src_v2   (built in the same way)
    mkdir t16 && PARTS=1000:1008 LOG=p.txt TDIR=t16 ./w3cert 16 32 32 64 8 16 16
                                                        # 6 minutes; the 8 part lines equal those in runs/run_16_32_32.parts
    cd ../src
    gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o w3geo_test w3geo_test.c -lm
    gcc -O2 -fopenmp -DNS=64 -o w3cellchk w3cellchk.c -lm
    ./w3geo_test 32 3000                                # all tests passed
    ./w3cellchk ../tests/cells_20_40_40_v3.txt 2000 3   # all checks passed

## The Steiner constant

The bound gamma_3 <= beta_MST(3) - 0.0113499 of the corner rule (its own folder) uses beta_MST(3) only through
its upper bound, so it now reads

    gamma_3 <= 0.6584736 - 0.0113499 = 0.6471237        (before: 0.6621691 - 0.0113499 = 0.6508192).

## What is not claimed

- Arithmetic of program 1: double precision, round to nearest, with explicit margins at every step (W3_CERT.md,
  section 9). It is not interval arithmetic with directed rounding.
- Arithmetic of program 2: rounding downward in every thread, upper bounds by negation, interval arithmetic for
  the geometry and the exponential. Its value at 1/20 was printed as 0.0036955684 by version 3 and is quoted
  minus 1e-9, because one place (the centre value of a cell on a grid with 80 slices per unit) had no written
  slack; the effect is below 4e-11. Version 4 has the slack in the code and was not used for the long runs.
- The bound is far from the value of the integral: it keeps about 72 percent of the float value. The rest is
  lost at the boundary of the domain and in the bounds on cells.
- Nothing is claimed about the true value of beta_MST(3).
