# Second program for the triangle term G (triangles that may overlap)

Author: Manan Gupta. Not peer reviewed.

This folder holds a second program for the triangle term G of SPEC.md (version 2), written from SPEC.md alone
with its own rule for boxes of triangles, and its first full run:

    G >= 0.0091585788  (0x1.2c1bba4c47b27p-7)

for the table table_K20_ov.txt (sha256 135e066f13c7dabf58c3689afdc5aa33a6ba462a4616a87628834348f836b706).
The float value of G (midpoints, no bound) is 0.009549, so the rule keeps 95.9 per cent.

The number is a lower bound of G only. It is not the bound for the constant: that needs the first two terms of the
inequality certified for the same table, by their own programs.

Credit: the lemma that lets the triangles overlap is L. Eriksson's (weighted deletion, Lemma 2 of his preprint of
27 December 2026); the triangles with empty balls about their points go back to T. Coleman. The proof of the
inequality is in the main text of this release, not here.

## Files

| file | what |
|---|---|
| ovl2.c | the program: modes POINT (one triangle), BOX (one box), CELL, MAP (float map, no bound), RUN (with a plan of depths and a progress file) |
| geom.h | volumes: lens of two balls (closed form), common part of three balls (slices, enclosures), unions |
| iv.h, ivx.h | interval arithmetic with one rounding mode (downward; upper ends by negation), exp(-x), 4 pi/3 |
| NOTE2.md | the rule for one box and its proof: one reference triangle per box, radii moved by the displacement of the corners, credit at the eight corners of the box |
| run2.sh | build and run; writes the sha256 of the sources, the table and the plan at the head of the output |
| mkplan.py | makes the plan of depths from the float map (any plan gives a valid bound; the plan only decides where the work goes) |
| tests2.txt | the tests: single triangles against the first program's test values, displacements, the box rule at single points, boxes on a diagonal, single cells, a mirror of the two ends of single levels, damaged copies, stop and restart |
| tdisp.py, tbox.py, tdiag.py, tmirror.py | the test scripts |
| tgeom.c, tgeom.py, tgeom.txt | test of the volumes of geom.h against a separate quadrature (1600 cases) |
| run_A/RESULT.md | the result, the checks after the run, and what the number is not |
| run_A/plan_A.txt, run_A/plan_A2.txt | the plan (the run was stopped once and went on with plan_A2.txt: 12 cells one depth lower) |
| run_A/map.txt | float map of G over the unit cells (no bound; used for the plan only) |
| run_A/progress.txt | one line per unit cell of side 1/20: tag, cell, depth, value in hexadecimal, counts |
| run_A/out.txt | output of the run: sums of the files, part sums by longest side, the RESULT line |

## How to repeat

    sh run2.sh table_K20_ov.txt run_A/plan_A2.txt WORKDIR

needs gcc with OpenMP; about 2.9 hours on 4 cores. The run can be stopped and started again: cells that are in
WORKDIR/progress.txt are read back (lines whose tag, cell and depth fit). The sum of the 4012 values of
progress.txt, added exactly, is the result (the program rounds every addition down).

Single values: `./ovl2 table_K20_ov.txt POINT a b c` (a, b, c the three sides themselves, for example
`0.2625 0.2875 0.3125`; the output shows them in units of 1/20) prints an interval for H at one
triangle; `BOX a0 a1 b0 b1 c0 c1` the bound of one box.

## Limits

- One shared routine: the volume of the common part of three balls (geom.h, by slices) is the routine of an
  earlier program of the same author. It is tested in tgeom.txt against a separate quadrature.
- A line of progress.txt has no check sum of its own.
- The test at single points does not notice displacements that are too small by a factor 2 (tests2.txt, part 8);
  that part rests on the proof in NOTE2.md, section 1, and on its own test (tdisp.py).
- The rule loses in first order in the box side (4.1 per cent of G in this run).
