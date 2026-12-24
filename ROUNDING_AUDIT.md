# Rounding-mode audit of the C certificates

24 December 2026. Compiler: GCC 13.3.0 (Ubuntu 13.3.0-6ubuntu2~24.04.2), x86-64. Tools: audit/.

## The issue
With -O2 -frounding-math, GCC 13.3 may compute an expression once and reuse it across a call to fesetround, even when
the operands are volatile. Then a "rounded up" value can equal the "rounded down" one. audit/mode_switch_test.c
shows this with our flags:

    gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math mode_switch_test.c -lm
    parallel: down 0x1.5555555555556p-2 up 0x1.5555555555556p-2      (wrong: the two should differ)
    serial:   down 0x1.5555555555556p-2 up 0x1.5555555555556p-2      (wrong)

At -O0 it prints the two correct values (0x1.5555555555555p-2 and 0x1.5555555555556p-2) in both places. So the risk is
in code that evaluates the same expression in two rounding modes.

## Which programs switch modes
`grep -n fesetround` over the release:

| program | rounding | mode switches |
|---|---|---|
| mst/interval/d3cert.c, mst/lower2/lower3.c, mst/lower2/s2.c, mst/two_move/two_move_rel.c (iv.h, ivexp.h) | FE_DOWNWARD set once per thread; upper ends by negation, -((-a) op b) | none |
| mst/lower2/check/l3chk.c and s2chk.c, mst/two_move/check/tm_cert.c (their iv.h) | the same scheme | none |
| steiner/ball/rej_final.c | FE_UPWARD set once (serial); lower ends by negation | none |
| steiner/interval/r1cert3.c, matching/program2/mm3cert.c | FE_DOWNWARD with negation | around one cbrt call: FE_TONEAREST for the guess, then FE_DOWNWARD. The guess is only a starting point: it is widened until cubing in FE_DOWNWARD proves the enclosure, so no correctness depends on the mode of the guess. |
| tsp/program2/blocks/tsp3_cert.c, tsp5_cert.c | tables in FE_DOWNWARD with negation | the final sum switches to FE_UPWARD inside a parallel region (all terms >= 0); FE_TONEAREST only in the Monte Carlo option, which is not part of the proof |
| mst/interval/test_exp.c | test only | FE_TONEAREST around a long double reference value |

## Checks
1. **Primitives** (audit/negtest.c, audit/rejtest.c). Each interval header, built with the certificate flags, is
   evaluated on 2,000,000 random pairs in [1,2), inside an OpenMP parallel region (4 threads) and serially. Each result
   of add, sub, mul, div, sqr and scale is compared with the exact value: long double for sums, exact fma residuals
   for products and quotients.

   | header | parallel | serial |
   |---|---|---|
   | mst/interval/iv.h | 0 violations | 0 violations |
   | matching/program2/iv.h | 0 | 0 |
   | mst/lower2/check/iv.h (the same as two_move/check and tsp/program2/blocks) | 0 | 0 |
   | rej_final.c primitives (FE_UPWARD) | | 0 |

   The test does detect a fault: with up_mul replaced by a*b it reports 5,938,841 violations.

2. **Whole programs** (audit/cmp.sh). Each C certificate is built twice, at -O2 with the README flags and at -O0. Both
   builds run at a small grid with one thread, and every printed number is shown with 17 significant digits. With
   more threads, the last digits change from run to run (the order of the OpenMP reductions), so one thread is used.
   The compiled parallel regions are the same either way.

   | program | small grid | -O2 vs -O0 |
   |---|---|---|
   | test_exp | | identical |
   | d3cert lower | 12 256 | identical |
   | d3cert upper | 10 64 128 12 | identical (0.6741048243633273) |
   | lower3 | 100 100 128 40 40 0.875 | running (single mode) |
   | s2 | 30 30 50 30 16 64 | running (single mode) |
   | two_move_rel | 32 32 16 16 32 | identical |
   | l3chk | 200 200 256 32 32 64 4096 | identical |
   | s2chk | 40 40 80 80 32 256 | identical |
   | tm_cert | 32 32 2 0 | running (single mode) |
   | r1cert3 | 16 16 16 | identical (s* >= 0.0048637117850072134) |
   | rej_final | 32 16 0.0500001 5 0 4 0 2 | identical (19 lines) |
   | mm3cert | 10 2000 | identical |
   | tsp3_cert | 155 100 5 8 6 8 | identical (0.93207849569446111) |
   | tsp5_cert | 5 8 5 4 8 6 8 0.02 (3/10,1) | identical (0.92641393865526345) |

   At -O0 the mode-switch test behaves correctly. So an -O2 build that agrees with the -O0 build in every printed
   digit has not reused a value across a mode switch on the code paths these runs take.

## Conclusion
- The programs that switch modes (tsp3_cert, tsp5_cert, r1cert3, mm3cert) give identical output at -O2 and -O0.
- The other programs use a single mode, and their primitives enclose correctly in parallel regions.
- No certified value changes, and no rebuild was needed.
- The margins are also large where a C program is the second one: the TSP block rows are 0.9233660 against the stated
  0.9235058, and the first programs there are in ball arithmetic (python-flint).
- For the two MST rows where both programs are C (L' and U'), all six programs use one rounding mode and are
  identical at -O2 and -O0.
