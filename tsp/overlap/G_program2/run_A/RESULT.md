# Run A of the second program: G >= 0.0091585788

Author: Manan Gupta. Not peer reviewed. The number is a lower bound of the integral G of SPEC.md (version 2) under
the rule of NOTE2.md; it is NOT a bound for the tour constant by itself (see "What it is not").

    RESULT ovl2-4: G >= 0.0091585788  (0x1.2c1bba4c47b27p-7)
    7,258,760 boxes, 1,461,908 small boxes left out (cut by c = a + b or at a = 0), 4,893,671,801 volumes of three balls,
    no failure flag, no ambiguous lens; 4 threads, 42 minutes + 7769 seconds.

| what | value |
|---|---|
| program | ovl2.c, version ovl2-4, sha256 f2b9c7eba5f6799ab3bd7c79073197eba861396a5f3b88ddb01b72588e975f24 (geom.h, iv.h, ivx.h: sums at the head of out.txt) |
| statement | SPEC.md, version 2: lens rule, type by the table radius, G whole |
| table | table_K20_ov.txt, sha256 135e066f13c7dabf58c3689afdc5aa33a6ba462a4616a87628834348f836b706 |
| plan | plan_A2.txt, depth d per unit cell of side 1/20 (box side 1/(20 * 2^d)): 1856 cells at 1/40, 653 at 1/80, 646 at 1/160, 750 at 1/320, 105 at 1/640, 2 at 1/1280 |
| float value of G (map.txt, midpoints, no bound) | 0.009549 |
| share kept | 95.9 per cent |
| first program, box side 1/160 | G >= 0.0088263278 |

Checks after the run:
- The 4012 lines of progress.txt (one per unit cell, hexadecimal values) were added again as exact fractions in
  Python: the exact sum is 3.1e-17 above the program's sum (the program rounds every addition down).
- 0.0091585788 is the hexadecimal value cut after 10 decimals (0.00915857884006...), not rounded up.
- Stop and restart: the run itself was stopped once (after 42 minutes, to lower 12 cells from depth 6 to 5; the two
  heads are in out.txt) and read 311 cells back. A separate test at depth 1: stopped after 25 seconds with 841 cells
  saved, started again: same bits as the run in one piece (0x1.8e915f60e74dap-8).

## What it is not

- Not the bound for the constant. The bound is "first term + second term + G" with the first two terms certified
  for this table by their own programs; those runs are in ../../AP_program1 and ../../AP_program2.
- Not a check of the inequality itself. The proof that the three terms may be added when triangles overlap
  (L. Eriksson's Lemma 2 and T. Coleman's triangles with empty balls) is in the main text of this release.
- Not independent of the earlier programs of the same author in one place: the volume of the common part of three
  balls (geom.h, routine T3, by slices) is the routine of the earlier program for closed triples. It was tested
  again here against a separate quadrature (tgeom.txt).
- A progress line has no check sum of its own: a changed digit in progress.txt would not be noticed by a restart.
  The final sum above was recomputed from the file that is stored here.

## How much sharper could it get

The rule loses in first order in the box side. Measured: one more halving of all boxes costs about 6 times the
time and removes about half of the loss (about +0.0002 for about 12 more hours on 4 cores). The loss is
4.1 per cent of G now, that is 0.0004 of the constant.
