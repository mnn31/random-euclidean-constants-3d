# A second program for the second-order bound of Gain_W (rule W, problem 113a)

Status: computer-assisted, not peer reviewed. One more independent program for a value that another program
already gives. Nothing here is claimed as a new result.

## What this is

`c2w.c` is a second program for the second-order lower bound of Gain_W, the gain of rule W in
`../NOTE.md` (rule W). With it, beta_MST(3) <= 0.6721159872 - Gain_W.

It was written separately, from two texts only:

* `../NOTE.md` (rule W, sections 2 to 7; the source calls it PROOF_W.md), and
* `../PROOF_D.md` (Lemmas V, S, I, T, R, B and section 9).

The first second-order program (`../program2/c2nd.c` with `ivn.h`) was not opened. The interval code is its own (`iv.h`, the
same header as in `../program3/`).

## Result

| mesh h | settings | certified Gain_W >= | beta_MST(3) <= | wall time, 4 cores |
|---|---|---|---|---|
| 1/8  | DMAX 1 | 0.0081521031 | 0.6639639 | under 1 min |
| 1/16 | DMAX 1 | 0.0094539930 | 0.6626620 | about 1 min |
| 1/16 | DMAX 3, LTOL 1e-12 | 0.0095928306 | 0.6625232 | about 2 min |
| 1/32 | DMAX 3, LTOL 3e-14, NPJ 32, T3 nodes 12 x 20 | 0.0099469842 | 0.6621691 | 59 min (tables 20 min, main pass 40 min) |

The goal was a gain of at least 0.0098 in under 2 hours on 4 cores. The last row meets it: 0.0099469842 in 59 minutes
(212 CPU minutes; the small tests of this file were running on the same machine at the time).

For comparison, the first second-order program reports 0.0092358 at h = 1/16, 0.0098469 at h = 1/32 and 0.0099519
on a finer mesh (beta <= 0.6621642). The two programs do not use the same cells or the same boundary treatment, so the values differ. If both are
accepted, the weaker one is the value to state: Gain_W >= 0.0099469, beta_MST(3) <= 0.6621691.

Command of the last row (log in `logs/h32.log`):

    gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o c2w c2w.c -lm
    NPJ=32 NT3S=12 NT3Y=20 LTOL=3e-14 ./c2w 1 5 3

## Choices that are mine and not in the two texts

These should be read by whoever checks this program.

1. **Lemma S on each side of the cell centre.** PROOF_D.md states (U) and (L) of Lemma S with one slope for
   Delta_i > 0 and another for Delta_i < 0, and then merges them into one linear form per cell with a term
   w_i |Delta_i|. This program does not merge. Every cell is cut once at its centre in all five variables, so every
   box lies in one orthant around the centre, and there (U) and (L) are linear without the w term. The statements
   used are exactly (U) and (L) of Lemma S; only the merging step is left out.
2. **Cubes per box.** (U3) and (L3) are applied on each box with the centre of the box as base point: with
   tau = (value of the linear form at the box centre) and r = Sum |m_i| (half-width_i). The proofs of (U3) and (L3)
   in PROOF_D.md go through word for word (they only use phi <= tau + m.Delta, or >=, on the box, tau >= 0 or > 0,
   and |m.Delta| <= r).
3. **Boundary.** A box Q x [z-range] with Q in (x_q, rho_q, x2, y2):
   * the part Q x [z0, z1] that lies inside D_W for every point of Q gets the cell rule (Lemma R);
   * the bands of the leaf below and above it get (lower bound of f on the band) x (lower bound of the rho-weighted
     measure of the allowed part of the band). The measure bound is the larger of Lemma B (corner means, concavity of
     the two square roots) and a plain 4 x 4 x 4 x 4 grid bound;
   * a box cut by the circle |q| = 1 is split in (x_q, rho_q) up to XD = 3 times, then two rectangles inside the
     disc are kept;
   * a box whose x2-range overlaps its x_q-range is split in (x_q, x2) up to XD times; what is left uses only the
     part |q2| >= 1 with E <= max(0, largest value of V(x2) - V(x_q) on the box);
   * a leaf with a large estimated loss is split into 16 (up to depth DMAX). The decision uses floating point; it
     only chooses which valid bound is used.
4. **Tables.** All node values are computed directly at the nodes (no interpolation). Slice integrals use a chord
   rule below and a midpoint tangent rule above; T3 uses Lemma T with NT3S x NT3Y nodes.

## Tests (all in `c2w.c`, script `run_tests.sh`, logs `tests_h8.log`, `tests_h16.log`, `tests_h32.log`)

| test | what it compares | result |
|---|---|---|
| 1 pointwise | every linear form of random boxes (J0, slab, J2, E, cap(x2), cap(x_q), I0, Jq, T3, c_W, three branches of L) and the lower bound of f on the box, against adaptive Simpson values of the definitions at random points and corners of the box | 0 violations: h = 1/8 (3000 cells), h = 1/16 (4000 cells), h = 1/32 (4000 cells) |
| 1 with NEAR=1 | the same, only on cells where a secant node has lower bound 0 while the centre value is positive | 0 violations: h = 1/8 (3000 cells), h = 1/16 (4000 cells), h = 1/32 (3000 cells) |
| 2 cell rule | Lemma R against 5-point Gauss-Legendre quadrature of rho Phi on 20000 random boxes | rule never above quadrature, ratio up to 0.99997 |
| 3 domain | every box given to the cell rule: 32 corners and 8 random points inside D_W; every band measure against a 6^4 midpoint estimate (every 37th cell) | 0 failures at h = 1/8 and h = 1/16 |
| 4 formulas | c_W and L from the closed formulas against Monte Carlo of the definitions (unions and intersections of balls), 10 points, 4,000,000 samples each | largest deviation 1.6 sigma |
| 5 G | enclosures of G, G', G'' against Simpson at 17 values of c | 0 failures, relative width 2.5e-12 |

## Deliberate errors

Each error is switched on with `MUT=n`. With an error the program prints "is NOT a bound". Every error below is
caught by the test named (h = 1/8, log `tests_h8.log`).

| MUT | error | caught by | what the test shows |
|---|---|---|---|
| 1 | a node with lower bound 0 enters Lemma S (U) | test 1, NEAR=1 | 365 violations, worst 6.5e-3 in "I0 upper" |
| 2 | a node with lower bound 0 enters Lemma S (L) | test 1, NEAR=1 | 1375 violations, worst 6.9e-2 in "J2 lower" |
| 3 | the two slopes of (U) swapped | test 1 | 6469 violations |
| 4 | the terms 3 tau r^2 + r^3 of (U3) dropped | test 1 | 195 violations |
| 5 | the two slopes of (L) swapped | test 1 | 13542 violations |
| 6 | remainder of the slab term dropped | test 1 | 926 violations |
| 7 | wrong smallest slice area in the J2 bound | test 1 | 7716 violations |
| 8 | remainder of E dropped | test 1 | 2189 violations |
| 9 | remainder of cap(x_q) dropped | test 1 | 4479 violations |
| 10 | T3 secants with H = h in place of 3h | test 1 | 580 violations |
| 11 | E left out of c_W on boxes with x2 > x_q | test 1 | 2550 violations |
| 12 | the G'' term of Lemma R dropped | test 2 | rule above quadrature in 10904 of 20000 boxes |
| 13 | wrong sign of the w_2 term of Lemma R | test 2 | rule above quadrature in 1886 boxes |
| 14 | E left out on mixed boxes | test 1 | 66 violations |
| 15 | chord of the T3 slice too large | test 1 | 1477 violations |
| 16 | lower and upper table values swapped | test 1 | 110 violations |
| 17 | lower bound of f on a band with the smallest c in place of the largest | test 1 | 168 violations in "f lower on the box" |
| 18 | corner means of Lemma B replaced by the top of the band | test 3 | 95851 failures |
| 19 | core of a left box starts at the smallest zA | test 3 | 206644 failures |
| 20 | core of a right box ends at the largest top | test 3 | 293892 failures |
| 21 | lower end of the enclosure of G raised by 0.1% (inside test 5; shows the test can see it) | test 5 | 17 failures |
| 22 | c_W formula without E (inside test 4; shows the test can see it) | test 4 | 9 deviations, up to 280 sigma |
| 23 | a box that is not on one side of the cell centre | test 1 | 7135 violations |
| 24 | grid measure of a left box computed with the rule of a right box | test 3 | 8235 failures |
| 25 | a box cut by the circle |q| = 1 used whole | test 3 | 840371 failures |

## Notes

* The program stops with "FAILED" if any interval operation is undefined. This did not happen.
* Floating point is used only for guesses (supports, where to split, which branch of L to take). A wrong guess can
  only make the bound smaller.
* Earlier versions of this program gave smaller values (0.0093736 and 0.0094847 at h = 1/32). The main loss was in
  cells whose x2-range and x_q-range overlap: their part with x2 > x_q was skipped. That was a loss, not an error.

## Two corrections after the first runs

The source differs from the one that first gave the h = 1/32 row in two places, and in no other line:

* `lens2`, the area of the intersection of two discs: the tests "the discs are disjoint" and "one disc lies in the
  other" now compare with the sum and difference of the radii rounded in the safe direction, and in the two thin
  gaps where rounding cannot decide the case the function returns an interval that covers both answers. Before,
  the enclosure could be wrong by less than 1e-22 in those cases; no printed digit can change.
* the bound of beta is printed in upward rounding (before, the printed digits of the beta line were cut).

The h = 1/32 row was run again with this source: the same ten digits of the gain, and the same numbers of cells,
boxes, leaves and nodes (`logs/h32.log`; the run with the earlier source is `logs/h32_first_text.log`).
