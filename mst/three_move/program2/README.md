# A certified lower bound of the gain of the third move (spanning tree constant, dimension 3)

Author: Manan Gupta. Date: 27 December 2026. Computer-assisted, not peer reviewed.

## What is proved

Let B(c) be the ball of radius 1 about c in R^3, X^- = X n {p1 < 0}, X^+ = X n {p1 >= 0}, and

    U_1 = B(0),  U_2 = U_1 u B(q),  U_3 = U_2 u B(q2),
    F_1 = U_1^+,
    F_2 = (B(0)^+ n {p1 > x_q}) u (B(q)^+ minus B(0)),
    F_3 = (F_2 n {p1 > x2}) u (B(q2)^+ minus (B(0) u B(q))),
    m_1 = max(x_q, x2, x3),  m_2 = max(x2, x3)        (x_q, x2, x3 the first coordinates of q, q2, q3),
    A3 = |U_3^-| + |U_1^+ n {p1 < m_1}| + |(U_2^+ minus U_1) n {p1 < m_2}| + |(U_3^+ minus U_2) n {p1 < x3}|,
    L3 = |B(q3)^- minus U_3|,
    G3(c) = int_0^{5/2} r^9 e^{-c r^3} dr,

    Gain_3 = int_{F_1} dq int_{F_2} dq2 int_{F_3} dq3 [ G3(A3) - G3(A3 + L3) ].

**Result.** Gain_3 >= 0.0036955674.

Gain_3 is the gain of the third move of the search in the note on the upper bound of the spanning tree constant in
dimension 3 (formula (G3) there). This folder bounds the integral only; it does not prove the formula.
Float values of Gain_3 for comparison (not part of the proof): 0.005138 +- 0.000006 by simulation of the search and
0.005148 +- 0.000009 by Monte Carlo of the integral (src/w3float.c).

The program w3cert was written from the statement of the integral alone. It shares no code with the other program
for the same integral.

## Runs

| cells for q, q2 | cells for q3 | version | printed | quoted | time, 4 threads | files in runs/ |
|---|---|---|---|---|---|---|
| 1/20 | 1/40 by 1/40 | 3 (src_v3/) | CERTIFIED Gain_3 >= 0.0036955684 | 0.0036955674 | tables 20 min, cells 80 min | cert_20_40_40_v3.log, cert_20_40_40_v3.err, run_20_40_40.parts |
| 1/16 | 1/32 by 1/32 | 2 (src_v2/) | CERTIFIED Gain_3 >= 0.0033635671 | 0.0033635671 | tables 4 min, cells 15 min | cert_16_32_32_v2.log, run_16_32_32.parts |
| 1/8 | 1/8 by 1/8 | 3 and 4 | CERTIFIED Gain_3 >= 0.0012844533 | | 40 seconds | (rerun at will) |

**Why the 1/20 number is quoted minus 1e-9.** It was printed by version 3. Its grid has M = 80 slices per unit, so
the grid points k/80 are rounded doubles. Version 3 takes the centre of a cell as the double of the middle index;
the true midpoint of the two double ends can be one last digit away. The centre value enters as an upper bound of
a mean, and for a function f >= 0 concave on a box of half width w, f(c + d) <= f(c)/(1 - d/w); this is a factor
1 + 1e-14 per coordinate. The effect on the sum is below 4e-11 (slope of G3 below 0.15, mass of all cells below
620). The printed number minus 1e-9 covers it with room to spare. Version 4 (src/) multiplies the centre value by
1 + 1e-12 and needs no such step. The 1/16 run has M = 64, where all grid points are exact doubles.

**The 1/20 run was made in two starts.** The machine went down after 516 of 3200 parts. The second start read the
516 part lines (same identity 7e4199e60931f333, which is a hash of the version, the grid and all tables) and
computed the other 2684. Both starts are in cert_20_40_40_v3.log and .err. The first start computed the node
tables of T ("T node tables computed in 477 s"); the second read them back with a checksum.

Each part line holds a lower bound of one part of the integral as a hexadecimal double. `python3 sum_parts.py
runs/run_20_40_40.parts 3200` adds them exactly: 0.0036955684475. For the 1/16 run:
`python3 sum_parts.py runs/run_16_32_32.parts 2048` gives 0.0033635671693.

## How to rerun

```bash
cd src_v3
gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o w3cert w3cert.c -lm
mkdir tab
MT=40 LOG=parts.txt TDIR=tab ./w3cert 20 40 40 80 10 20 20
```

```bash
cd src_v2
gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o w3cert w3cert.c -lm
mkdir tab
LOG=parts.txt TDIR=tab ./w3cert 16 32 32 64 8 16 16
```

Arguments: `w3cert N N3x N3r M NT NT3x NT3r`: cells 1/N for q and q2, 1/N3x by 1/N3r for q3, M slices per unit,
node tables of the triple volumes on the grid 1/NT (q, q2), 1/NT3x by 1/NT3r (q3), with MT slices per unit
(default 32). LOG is the progress file (one line per part; a restart continues after the finished parts), TDIR the
folder for the node tables. Start with an empty TDIR and a new progress file. The program is deterministic: the part
lines of a rerun should equal the lines in runs/ bit for bit (their order depends on the threads; sort before
comparing).
A value is a result only when the line CERTIFIED is printed with all parts done.

Version 4 (src/) is the current source: version 3 plus the factor on the centre value and the damaged variants
for the test below. It gives the same value at 1/8. It was not used for the two long runs.

## Tests (not part of the proof)

* tests/w3geo_test_32.log (`src/w3geo_test.c`): lens, WL, WR, T and G3 against float values for 3000 random
  triples of balls: all float values inside the bounds.
* tests/cellchk_20_40_40_v3.log (`src/w3cellchk.c`, input tests/cells_20_40_40_v3.txt from `TEST=400 SEED=3`
  of w3cert at the grid of the 1/20 run): 400 random cells, 2000 random points in each, five checks (share of the
  domain; A3 <= A^ and L3 >= L+; the ranges; the means; the cell value against the sampled integral): no failure.
* tests/damage_test_v4.log: five builds that are wrong on purpose (`-DDAMAGE=1..5`: least values in place of upper
  means of WL; the ball condition for q left out of the share; the largest N0 in l0; layer 3 left out of Abar;
  cell value times 1.5). The cell check fails for each. A damaged build runs in test mode only.
* The source of version 2 in src_v2/ was built again and 8 parts of the 1/16 run were recomputed: the lines are
  equal bit for bit.

Build of the tests:

```bash
cd src
gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o w3geo_test w3geo_test.c -lm
gcc -O2 -fopenmp -DNS=64 -o w3cellchk w3cellchk.c -lm
```

## Files

| path | what it is |
|---|---|
| src/ | version 4: w3cert.c, w3geo.h (interval geometry), iv.h, ivexp.h (interval arithmetic, exp), ugeo.h (area of a union of discs), tests, float tool |
| src_v3/ | the sources that printed the 1/20 number |
| src_v2/ | the sources that printed the 1/16 number |
| runs/ | logs and progress files of the two runs |
| tests/ | logs of the tests |
| sum_parts.py | exact sum of a progress file |
| ../SHA256SUMS | sums of all files of the whole folder |

The sources in src_v2/ and src_v3/ are kept exactly as they were run. In their comments, W3_LEMMA.md is the note on
the third move. The top comment of src_v2/w3cert.c still describes an older cell rule and names a file DESIGN.md
that is not part of this folder; the rule that the code of all three versions uses is the one in this README.

Version 2 to 3: a part computed after a rounding or interval failure is no longer written to the progress file (no
such failure occurred in either run); the identity covers all tables; the saved node tables carry a checksum;
slack for grids with M not a power of two; a tighter lens bound at distance 0.

# The mathematics of the program

## Coordinates

Rotation about the first axis puts q3 = (x3, r3, 0), r3 >= 0; the reflection z -> -z puts z_q >= 0. So

    Gain_3 = 4 pi int r3 Phi dq dq2 dx3 dr3,   Phi = G3(A3) - G3(A3 + L3),

over q in B(0), x_q >= 0, z_q >= 0; q2 in F_2; (x3, r3, 0) in F_3; 0 <= x3 < 1 (L3 = 0 for x3 >= 1).
The program works with these 8 coordinates.

## The two expressions

Notation: WL(a,b) = |B(a) n B(b) n {p1 < 0}|, WR(a,b;m) = |B(a) n B(b) n {0 <= p1 < m}|,
T(a,b,c) = |B(a) n B(b) n B(c) n {p1 < 0}|, cap(x) = pi (1-x)^2 (2+x)/3 (0 for x >= 1),
V(m) = pi (m - m^3/3), s(x,m) = |B(c) n {0 <= p1 < m}| for x_c = x, m_1 = max(x_q, x2, x3), m_2 = max(x2, x3).

    A^ = 2pi/3 + [cap(x_q) - WL(0,q)] + [cap(x2) - max(WL(0,q2), WL(q,q2))] + V(min(m_1,1))
         + [s(x_q,m_2) - WR(0,q;m_2)] + [s(x2,x3) - max(WR(0,q2;x3), WR(q,q2;x3))]
    L^ = [cap(x3) - WL(0,q3)] - WL(q,q3) - WL(q2,q3) + T(0,q,q3) + T(0,q2,q3)

A3 <= A^: the first, third and fourth terms are exact (|U_1^-|, |D_1|, layer 1, layer 2). The second replaces
|B(q2)^- minus (B(0) u B(q))| by |B(q2)^-| minus the larger of the two single common parts; the last does the same
for layer 3. L3 >= L^: |B(q3)^- minus (B(0) u B(q) u B(q2))| = cap(x3) - |B(q3)^- n (B(0) u B(q) u B(q2))| and the
volume of a union of three sets is at most the sum of the three minus two of the pairwise common parts that share
one set (here the pairs with B(0)). L3 >= 0, so L3 >= L+ = max(L^, 0).

Phi(A, L) falls in A and rises in L, so Phi(A3, L3) >= Phi(A^, L+) on the domain.

## Cell rule

Cell C = K_q x K_2 x K_3 with the product measure mu (uniform in q, q2, x3; density r3 in r3), normalised to 1.
Per cell the program has numbers with

    A_lo <= A^ <= A_hi on C,   mean_mu A^ <= Abar,
    l0 <= L+ <= l1 on C (l0 >= 0),   mean_mu L^ >= Lbar,
    p <= mu(domain n C).

G3 is positive, falling, convex, with G3'' falling. So Phi(., L) is convex and falling in A; Phi(A, .) is concave and
rising in L. With s = [G3(A_hi + l0) - G3(A_hi + l1)] / (l1 - l0) (the chord slope of Phi(A_hi, .), which is the
least chord slope over A <= A_hi):

    Phi(A^, L+) >= Phi(A^, l0) + s (L+ - l0)      on C.

First term. Let P = mu(domain n C) >= p. Jensen on the domain part: mean over it of Phi(A^, l0) >= Phi(a, l0),
a = mean of A^ over the domain part. From mean A^ <= Abar and A^ >= A_lo: a <= A_lo + (Abar - A_lo)/P, and
a <= A_hi. P Phi(min(A_hi, A_lo + (Abar - A_lo)/P), l0) rises in P, so it is at least p Phi(A~, l0),
A~ = min(A_hi, A_lo + (Abar - A_lo)/p).

Second term. int over the domain part of (L+ - l0) = int over C minus int over the rest
>= (Lbar - l0) - (1 - p)(l1 - l0), and it is >= 0.

    int_{C n domain} Phi dmu >= p [G3(A~) - G3(A~ + l0)] + s max(0, (Lbar - l0) - (1 - p)(l1 - l0)).

The program adds this times 4 pi times the mass of the cell (lower bound of the cell volume).

## How the cell numbers are found

Concavity. For convex bodies that move by translation and slabs whose end moves linearly, the cube root of the
volume of the common part is concave in the positions on the set where the common part is not empty (Brunn and
Minkowski). So W^(1/3) is concave for every W above, in all its coordinates, on its support (a convex set).

* Lower mean of W over a box: all corner values positive means the box is in the support; then the mean of W^(1/3)
  is at least the mean of its corner values (coordinate by coordinate), and mean W >= (mean W^(1/3))^3. If a corner
  value is 0 the bound 0 is used.
* Least value of W over a box: the least corner value (0 if a corner value is 0).
* Largest value: WL falls in both first coordinates and in the distance of the other coordinates, so the corner
  with least first coordinates and least distance has it. WR over a box of first coordinates: slices with the
  largest section radii and the least distance (w3_WR_up_cell).
* Upper mean of W = f^3, f concave on the box, m <= f <= Mf, fc = f(centre): t^3 is convex, so f^3 is below its
  chord on [m, Mf], mean f^3 <= m^3 + (mean f - m)(Mf^2 + Mf m + m^2) and mean f <= fc. If m = 0 (the box may
  leave the support) the bound Mf^3 is used. For the density r3 on [r0, r1]:
  mean_w g = mean_u g + mean_u[(g - c)(r - rm)]/rm <= mean_u g + (g_max - g_min)(r1 - r0)/(4 (r0 + r1)).
* T(0,c,q3): node table of lower bounds of T^(1/3) on a coarse grid of the five coordinates. On a node cell with
  all 32 node values positive, T^(1/3) is concave, so it is at least the multilinear interpolation of the node
  values. Least value over a fine cell: least of the 32 corner values of the interpolation (a multilinear function
  has its least value at a corner). Lower mean: the interpolation at the point of coordinate means (product
  measure), cubed.
* cap, V, s are explicit polynomials: exact means by moments, ranges by monotonicity (s(., m) has one top).
  V(min(m,1)) is concave and rising, so its mean is at most V at an upper bound of the mean of m_1.
* l0 = max(0, N0_min - WL_max(q,q3) - WL_max(q2,q3) + T_min(0,q,q3) + T_min(0,q2,q3)), N0 = cap(x3) - WL(0,q3)
  (N0 falls in x3 and rises in r3, so its range is at two corners).
* Lbar = N0 lower mean - upper means of WL(q,q3), WL(q2,q3) + lower means of the two T.
* l1 = N0_max - E_q - E_2, E_c = max(0, WL_min(c,q3) - min(WL_max(0,q3), WL_max(0,c))) (T(0,c,q3) is at most each
  of WL(c,q3), WL(0,q3), WL(0,c)).
* p: the domain in a cell is the disjoint union of 6 pieces (2 cases for q2, 3 for q3), each an intersection of
  conditions "in or out of a ball" and "first coordinate larger". P(piece) >= 1 - sum of P(condition fails); the
  ball conditions by sub-boxes inside or outside the ball, the order conditions exactly.

## Rounding

All sums that must be lower bounds are computed with rounding down, upper bounds by negation. The grid points are
the doubles k / M; cells are the boxes between them (they tile exactly). Where a formula of the ideal grid is used
(interpolation weights, shares of order conditions, difference distributions) a slack of 1e-12 to 1e-9 covers the
1e-15 distance between the two grids. The program stops if the rounding mode changes or an interval operation is
undefined. Zero is used whenever a comparison cannot be decided.

Three places where "the two grids are 1e-15 apart" needs an argument (M not a power of two):

* Centre values fc in mean_up: the true midpoint of a cell between two doubles can be one last digit away from the
  double used. For f >= 0 concave on a box of half width w, f(c + d) <= f(c)/(1 - d/w), a factor 1 + 1e-14 per
  coordinate. Version 4 multiplies fc by 1 + 1e-12. For the run of version 3 at 1/20 the effect on the sum is below
  4e-11 (slope of G3 below 0.15, mass of all cells below 620); its value is quoted minus 1e-9.
* Mirror in z for the T tables: the mirrored cell can stick out of its node cell by one last digit. A positive node
  value (slices 1/MT apart) means the common body holds a ball of radius at least (1/MT)^2/8; moving one centre by
  d shrinks the body at most by the factor 1 - d/radius, so T^(1/3) falls by less than 1e-11. The 1e-9 taken off
  every interpolated value covers it.
* Masses of the difference distributions (axis_diff, axis_unif) are those of the ideal grid: the same uniform
  numbers on the ideal cells and on the double cells give differences less than 1e-15 apart, and the sub-intervals
  are widened by 4e-15 and 1e-14.

