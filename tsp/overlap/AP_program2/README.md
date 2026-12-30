# A and P, program 2 (paira.c): a lower bound of A - P by thinning

Manan Gupta, 30 December 2026. Computer-assisted, not peer reviewed.

This is the program for the first two terms of our earlier bound for this constant ([Gup2026-3D] in ../PROOF.md,
folder tsp/lower_table there, with its note NOTE_LOW.md, section 6, which the comments of paira.c cite). The copy
here differs from the public file in three points: larger arrays (20 radii, 1771 classes), the name paira-2k, and a
progress file (mode PROG). The bound of a cell is not touched. Its rule and its main program are separate from program 1
(../AP_program1); the interval header iv.h is another version of the header of program 1, and iv.h and ivx.h are the
same files as in ../G_program2.

## Result (table table_K20_ov.txt, M = 5000)

    RESULT paira-2k: 2 sum pi f >= 0.846659019618, Pair <= 0.186338058252, A_lo = 0.6603209613

In the notation of ../PROOF.md: A >= 0.846659019618, P <= 0.186338058252, **A - P >= 0.6603209613**.
Program 1 gives A - P >= 0.660521768298 for the same table, so this run is the weaker one, by 0.0002, and its value is
the one that counts in the stated bound.

## What it computes

A = 2 sum over the classes c of pi_c f_c, with pi_c the law of the class of o in Pi + o (one pass over the shells
with interval arithmetic; lower bound).

P = 2 pi * integral over 0 < s < 2F of s^2 Phi(s) ds, Phi(s) = E[(f(C_o) + f(C_y) - s)_+], |y| = s. The range (0, 2F]
is cut into cells (s_0, s_1] of side 1/M. M is a multiple of 20, so no radius rho_k, no |rho_a - rho_b| and no
rho_a + rho_b lies inside a cell. For a cell:

1. The shell of y about o (and of o about y) is the shell of s_1, the upper end, for every s of the cell.
2. Region (a, b) = points in shell a about o and shell b about y (shell K + 1: beyond rho_K); its volume V_ab(s) is
   an alternating sum of four lens volumes I(a, b)(s) = |B(o, rho_a) n B(y, rho_b)| (closed forms). The numbers of
   points of Pi in the regions are independent Poisson numbers, and the two classes are functions of these numbers.
3. A number V^lo_ab with 0 <= V^lo_ab <= V_ab(s) for all s of the cell: from the values at the two ends and an
   enclosure [D^lo, D^hi] of the derivative on the cell (dI/ds = -pi h^2, h the radius of the circle in which the
   two spheres meet): V_ab(s_0) if D^lo >= 0, V_ab(s_1) if D^hi <= 0, otherwise
   max(V_ab(s_0) + (s_1 - s_0) D^lo, V_ab(s_1) - (s_1 - s_0) D^hi), cut at 0.
4. Thinning: Poisson numbers N^lo with the means V^lo can be coupled with the true numbers N so that N^lo <= N in
   every region. Fewer points give classes that are not lower in any coordinate, so by (T2) the values of f do not
   fall: (f(C_o) + f(C_y) - s)_+ at N is at most (f(C_o) + f(C_y) - s_0)_+ at N^lo. The program tests (T2) at its
   start and stops if the table is not monotone.
5. So the integral of 2 pi s^2 Phi(s) over the cell is at most (2 pi/3)(s_1^3 - s_0^3) E[(f + f' - s_0)_+ at N^lo],
   and the mean is a finite sum over the pairs of classes (one pass over the regions; a class needs at most three
   points of a region). All sums are rounded up.

Output: 2 sum pi_c f_c (lower end, printed in decimals rounded down) minus the sum of the cells (upper bound).

## Files

| file | sha256 | what |
|---|---|---|
| paira.c | 8b7111f1c6afba9fd78478f81746dde50552f6dedeedc957cf41db34c8f44ce1 | the program |
| iv.h | f9a19296876f22d6095540804b1e5ccdcf573c31a27ef87f7340a40cd14c1125 | intervals, rounding mode downward |
| ivx.h | c0d2b5cf396473b58198414acd129f1c5c042610d3ee75703ea987909032ea1a | exp(-x), 4 pi/3 |
| logs/paira_5000.prog | a78964dbb48de31c16977eed468da3a6e8302a927a2920d6bb2c2248154e309a | part lines, one for each of the 8500 cells |
| logs/paira_5000.log | | output of the second start, with the RESULT line |
| logs/paira_5000_a.log | | output of the first start (cut off by the stop) |
| logs/times.log | | times of the starts and stops |

A part line: `tag cell UPPER end`, with tag = program version, K, M and a sum of the table values
(paira-2k/K20/M5000/T00df8058a93b7f4b), and UPPER the upper bound of the cell's part of P as a hexadecimal double.
P <= the sum of the 8500 values. ../readd.py adds them in exact fractions.

## How to repeat

    gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp paira.c -o paira -lm        (gcc 13.3.0)
    ./paira ../table_K20_ov.txt 5000 PROG paira_5000.prog

About 2 hours on 4 threads (8500 cells, about 3 core-seconds each). The run here went from 23:21 UTC on 29 December
to 01:44 UTC on 30 December: started on 2 threads, stopped by hand after 3219 cells and started again on 4 threads
with the same progress file (the program reads the finished cells and goes on).

## Limits

- A part line has no check sum of its own; the tag binds it to the program version, K, M and the table values.
- The lower bound of 2 sum pi_c f_c is printed in decimals only (rounded down by the program).
- The sha256 of the table file is not in the log of this program; the tag has a sum of the table values
  (K, radii, all 1771 values), and ../readd.py computes that sum again from the table file.
- The rule is first order in the cell side; at M = 5000 it loses about 0.0002.
