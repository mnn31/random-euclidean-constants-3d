# Program 1, the run at cell side 3/32: parameters, order of the parts, split between three machines

Manan Gupta, 27 December 2026. Record of the run.

## Program and parameters

    sources     w3cert2.c, w3core2.h, w3prim.h
    build       gcc -O2 -fopenmp -ffp-contract=off -o w3cert2 w3cert2.c -lm
    run         DEPTH=3 THR=3e-5 ./w3cert2 3/32 3 <progress file>
    defaults    V2M 300, V3S 64, V3Y 64, MULTI 1, USE_TV 1, CUTM 1 (none of them set in the environment)
    first line of every progress file (the program refuses a file with another first line):
                # w3cert h=3/32 moves=3 depth=3 thr=3e-05 v2m=300 v3s=64 v3y=64
    machines    x86-64, gcc 13.3.0, glibc 2.39; about 1 GB of memory for the tables

sha256 of the sources of the run:

    45f41ec501a2eafd227fd4d77595b9e6548bcb306615c3741cc29a9f17107ac8  w3cert2.c
    e0e6abf888f97bf21b02aa8ace8db9efa1bd3f2cfc206af08cf001203b238941  w3core2.h
    20affd1dd9257c1e20f21e8817bcd8e860f18c6171818ba25a8ea35f2f293673  w3prim.h

## Parts and their order

N1 = ceil(1/(3/32)) = 11 cells per unit length. A part is a triple (k0, k1, k2), 0 <= k < 11: all cells whose
indices of (x_q, rho_q, x2) are k0, k1, k2. There are 11^3 = 1331 parts. Part number

    i = (k0 * 11 + k1) * 11 + k2,        i = 0, ..., 1330.

The program takes the parts that are not yet in the progress file in increasing order of i (one per thread at a
time) and appends one line per finished part:

    P k0 k1 k2 sum cells halfcells inside cut dropped sum_inside sum_cut

The value of a part does not depend on the order, on the number of threads or on what was computed before (the
tables are functions of their indices).

## How a machine computes only some parts

Start the program on a file that has the right first line and one placeholder line

    P k0 k1 k2 0 -1 0 0 0 0 0 0

(sum 0, cell count -1) for every part it should leave out. The program takes these as finished, computes the
others in order and appends their lines. Its own last line ("ALL PARTS DONE ... Certified ...") is then
meaningless, because the placeholders count as 0; the sum is made by w3sum.py, which skips the placeholders.
p3_332_B_start.txt is such a file (placeholders for the parts 0 to 604). Tried at cell side 1/8 with 505
placeholders: the program computed the other 7 parts and gave their lines as in the full run.

## The split

Three machines, called A, B and C here, with the same sources and parameters.

- A went upward from part 0 and reached part 398 (logs/p3_332.txt). It was restarted once by its host at 108
  parts and went on from its progress file.
- B went upward from part 605 (logs/p3_332_B.txt, 526 parts). It was stopped once from outside for about 50
  minutes and went on from its progress file.
- C computed the parts 363 to 365 first, then went downward from part 604 in blocks, then took the even part
  numbers from 1330 downward (logs/p3_332_C.txt, 335 parts).
- At the end A filled what was left: the odd parts of 1210 to 1330 (logs/p3_332_A2.txt), the odd parts of 1089
  to 1209 (logs/p3_332_A3.txt), the even parts of 1120 to 1170 (logs/p3_332_A4.txt), the parts 399 to 406 and
  the even parts of 1172 to 1198 (logs/p3_332_A5.txt).

The split by part number is not a split into equal work: the parts with small x_q are heavy. In the run at 1/8
the cells with x_q >= 0.5 held 28 percent of the work.

## The final sum

    python3 w3sum.py 11 logs/p3_332.txt logs/p3_332_A2.txt logs/p3_332_A3.txt logs/p3_332_A4.txt logs/p3_332_A5.txt logs/p3_332_B.txt logs/p3_332_C.txt

checks that all files have the same first line, that each of the 1331 parts is present, that a part present in
more than one file has the same value (if not, it says so and takes the smaller), skips the placeholders, adds
the parts exactly (rational arithmetic) and prints 4 pi_low S (1 - 1e-12) rounded DOWN to 10 decimals:

    ALL 1331 PARTS, each once. Certified: gain >= 0.0037275126        (logs/sum_332.log)

Parts computed on two machines: A and B 27, A and C 67, B and C 9. In all 103 the whole lines are equal digit
for digit. (With another C library the last digits of a line could differ, because of cbrt, pow, acos and sin;
both values would then be valid and w3sum.py would take the smaller. This did not happen.)

The run at 1/8 (first version, one machine): the program prints its sum rounded to nearest, 0.0030373540; the
exact sum is 0.00303735399..., so the certified statement is Gain_3 >= 0.0030373539 (w3sum.py 8 logs/p3_8.txt).
