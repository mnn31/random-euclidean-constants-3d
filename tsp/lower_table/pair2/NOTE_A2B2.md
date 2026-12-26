# The second programs A2 and B2: what they compute and why it is a lower bound

These programs were written from NOTE_LOW.md and the two table files alone, separately from the first pair.
Results on the large table: A2 >= 0.6606204133, B2 >= 0.0054558254 (box side 1/600), sum >= 0.6660762387.

Notation of NOTE_LOW.md (the note). M = 20 m; all radii rho_k are whole multiples of 1/20, so in units of 1/M
every radius and every end of a cell or box is a whole number. Both programs stop if the table is not complete or
not monotone.

## 1. Interval arithmetic (ivl.h)

The rounding mode is upward all the time and is tested at the start and at the end (in every thread). Upper ends
are computed directly, lower ends as -((-a) op b). sqrt is the IEEE operation. exp, atan and acos are not taken
from the library:

- exp(x): halve x until |y| <= 1/8, Taylor polynomial of degree 14 in intervals with remainder 3e-26, then
  square;
- atan on [0, 1.01]: four times atan(t) = 2 atan(t/(1 + sqrt(1 + t^2))), then the alternating series up to
  t^19/19 with the next term as the upper error;
- acos(x) = 2 atan(sqrt((1 - x)/(1 + x))) for x >= 0 and pi minus this for x < 0;
- pi between two neighbouring doubles.

Test (t_ivl.c): 14,000,000 enclosures against quad precision, none failed (logs/t_ivl.log).

## 2. Program A2

**pi_c from below.** Shells k = 1..K in turn, state = class so far, Poisson probabilities of 0, 1, 2, >= 3
points from below. All f_c must be positive (tested), so sum pi_c^lo f_c is a lower bound.

**Pair from above.** Cells (j/M, (j+1)/M], j = 0, 1, ..., up to 2F. No radius, sum or difference of radii is
inside a cell. The shell of the point y is the shell of the inside of the cell, sigma((j+1)/M) (NOTE_LOW.md,
section 6).

- For every region (a, b): I(a, b) at the midpoint of the cell, and an enclosure D of dI/ds = -pi h^2 over
  the cell (0 where the lens is empty or is a whole ball; for equal radii the form pi (2r - s)^2 (s + 4r)/12
  without a division by s). V^lo = V(midpoint) - (half width) max |V'|, cut off at 0 (centred form). So
  0 <= V^lo <= V_ab(s) in the whole cell.
- By the corollary of the note, for every s of the cell

      Phi(s) <= sum over pairs of classes (c, c') of P^lo(c, c') (f_c + f_c' - s)_+ ,

  where P^lo is the law of the two classes for independent Poisson(V^lo_ab) counts (the point y included with
  the shell of the cell). The program bounds P^lo(c, c') from above (every Poisson probability from above; all
  terms are >= 0).
- **Own step:** the right side is integrated exactly: for a number F,
  int over the cell of 2 pi s^2 (F - s)_+ ds = 2 pi [F (e^3 - s_0^3)/3 - (e^4 - s_0^4)/4] with e = min(F, s_1),
  and 0 if F <= s_0. (The note bounds (F - s)_+ by its value at s_0.) The probabilities are collected by the
  value of f_c + f_c' (a multiple of 0.001).

Output: 2 sum pi^lo f - Pair^hi, rounded down.

## 3. Program B2

**Boxes.** Cubes (i/M, (i+1)/M] x (j/M, (j+1)/M] x (k/M, (k+1)/M] with 1 <= i <= j <= k and k + 1 <= i + j.
Then every point of the box is a triangle, and so are the two corners (i, j, k) and (i+1, j+1, k+1). Weight
of a box: 8 pi^2 (2i+1)(2j+1)(2k+1)/(8 M^6) times (number of different orders of (i, j, k))/6. Left out
(allowed, H >= 0): boxes with i = 0, and boxes with k >= i + j that the line c = a + b cuts.

Sides: a = |x_1 x_2|, b = |x_1 x_3|, c = |x_2 x_3|. Vertex 1 has the sides a, b; vertex 2 a, c; vertex 3 b, c.
Shells of the sides: of the upper ends. m_1 = shell of b, m_2 = m_3 = shell of c. R_1 = max(a, b) lies in
(j/M, (j+1)/M], R_2 = max(a, c) and R_3 = max(b, c) lie in (k/M, (k+1)/M] (inside a box no order of the sides is
assumed).

**First part** (as in the note). g_lo(t) with the upper ends of the sides, in whole units of 1/(1000 M); d(u)
its third backward difference; H >= sum_{d > 0} d(u) exp(-U^hi(u)) - sum_{d < 0} |d(u)| exp(-U^lo(u)), cut off
at 0, with U^hi at the corner (i+1, j+1, k+1) and U^lo at the corner (i, j, k). The radius of vertex v at a
corner (I, J, K') is J or K' (the longer side at v in that corner) if u_v = m_v, and rho_{u_v - 1} otherwise.
The upper corner of a box is the lower corner of the next box on the same diagonal, with the same radii, so
every enclosure of a union volume is computed once and used from both sides.

**Second part (own step).** Fix a box, a class vector t with g_lo(t) > 0, and a triangle (a, b, c) of the box.
Write x_e = f + f' - (upper end of e) for the three edges e, so g_lo(t) = min_e x_e > 0, and y_e = (upper end
of e) - (side e), 0 <= y_e < 1/M. Let E_t = {e : x_e < min x + 1/M}. An edge outside E_t has
x_e + y_e >= min x + 1/M > x_{e*} + y_{e*} for an edge e* with x_{e*} = min x, so it is not the smallest. Hence

    g(t) = min over e in E_t of (x_e + y_e) >= g_lo(t) + min over e in E_t of y_e.

For a non-empty set E of edges let q_E = P(closed, g_lo(t) > 0, E_t = E), with t the class vector of the
triangle. Then for every triangle of the box

    H(a, b, c) >= sum_t P(t) g_lo(t) + sum_E q_E(a, b, c) min over e in E of y_e.

q_E is again a sum over t of P(t) times a function of t that vanishes outside m <= t, so the survival form
holds for it with the third difference of the indicator of {g_lo > 0, E_t = E}, and the same bound with U^hi
and U^lo gives a number Q_E >= 0 with q_E >= Q_E in the whole box. The integral of a b c min_{e in E} y_e
over the box is at least (i j k/M^3)(1/M^3)(1/M) c_E with c_E = 1/2, 1/3, 1/4 for one, two, three edges (the
mean of the smallest of that many independent uniform numbers). So the box adds

    8 pi^2 (mult/6) (i j k / M^7) sum_E c_E Q_E

to the first part. The seven sets E are found from the whole numbers x_e (1/M is 1000 units).

**Union volume at a corner** (whole numbers in units 1/M): balls and lenses in closed form (the lens formula
of the note). Intersection T of the three balls: if a ball lies in another one (d_ij + r_j <= r_i), T is the
lens of the smaller one with the third. Otherwise slices at right angles to x_1 x_2, as in the note: area
A(s) of the intersection of two discs by the formula with two arccos and one square root, written so that it
also gives the right value when one disc lies in the other or the discs are apart (arguments of arccos cut
off at -1 and 1, the square root at 0). Nodes: 49 points, denser at both ends. A^(1/2) is concave where A > 0.

- below: the square of the chord, on slices with both ends positive;
- above: the square of the positive part of the continued chord of the left neighbour slice, or of the right
  one, or the first on the left part and the second on the right part of the slice (cut at the float crossing
  point), whichever is smallest; a continued chord is used only if both of its nodes have A > 0; if there is
  none, (width) x (area for the largest alpha and beta of the slice).

No derivative of A is used.

## 4. Tests

| test | result | log |
|---|---|---|
| intervals against quad precision | 14,000,000, none failed | logs/t_ivl.log |
| union volume and T against a grid count that uses none of the formulas (integral over the plane of the triangle of 2 max_i, 2 min_i of the heights), 90 random triangles and radii, 68 of them with slices | all inside; largest distance 6e-6 (the error of the grid) | logs/t_union.log |
| table_K2, direct enumeration (direct.py: pi_c by all shell counts, Phi(s) by all 4^8 count vectors, lens volumes by numerical integration, Gauss-Legendre in s) | 2 sum pi f = 0.822477995445, Pair = 0.169794037 | logs/direct_A_K2.log |
| A2 on table_K2 | 2 sum pi f >= 0.822477995446 (the direct value is float, last digit open); Pair <= 0.171906, 0.170306, 0.169921, 0.169826 at cell width 1/100, 1/400, 1/1600, 1/6400: above the direct value, the distance falls with the cell width | logs/A2_K2.log |
| H at single triangles of table_K2 and table_K6 by inclusion and exclusion (no survival form), union volumes by the grid count | every box bound lies below the direct value at triangles of the box (also with the second part); next to the upper corner of a box they meet (0.00895130 direct, 0.00895107 bound) | logs/H_K2.log, logs/H_K6.log |
| simulated points on tori, 40 tori of side 100 | K2: 2 sum pi f = 0.822479 +- 0.000090, Pair = 0.169808 +- 0.000026, G = 0.005014 +- 0.000004, V = 0.657685 +- 0.000076. K6: 0.830059 +- 0.000084, 0.169404 +- 0.000026, 0.005496 +- 0.000004, V = 0.666150 +- 0.000070 | logs/sim.log |
| B2 on table_K2 | 0.003562, 0.004344, 0.004766, 0.004892, 0.004952 at box side 1/20, 1/40, 1/100, 1/200, 1/400: below the simulated 0.005014, the distance halves with the box side | logs/B2_K2.log |
| bad tables (not monotone, class missing) | both programs stop | logs/wrong_inputs_and_wrong_copies.log |
| copies with rounding to nearest | NO BOUND | same |
| wrong copy of B2: multiplicity 6 for all boxes | comes out above the simulated G | same |
| wrong copy of A2: the point y left out of the classes | Pair 0.2946, far off | same |
| wrong copy of B2: the two corners exchanged | **not seen in the total** (it has the same limit); seen by the point test (0.00922 above the direct 0.00895) | same |

What the tests cannot show: an error in the direction of a bound that vanishes with the box side is not seen in
totals. For that, only the point tests and the reading of the program help.

## 5. Limits

- Boxes cut by c = a + b and boxes with i = 0 are left out; this loss falls with the box side.
- B2 needs M <= 2000 (whole numbers exact in doubles; every conversion is tested).
- The theorem on unions of three balls (monotone union volume, ../UNION3.md) is used exactly as in the note.
- Float values (direct.py, sim.c, the "float" lines of the programs) are tests, not bounds.

## 6. Results on table_K6 (sha256 f9f4b43d...)

| program | setting | result | exact value of the double | time |
|---|---|---|---|---|
| A2 | cells of width 1/200000 (296,000 cells) | 2 sum pi f - Pair >= 0.6606204133 | 0x1.523cd6bc903b5p-1 = 0.66062041332053... | 41 s |
| B2 | boxes of side 1/600, 48 slices; 49,046,902 boxes with g_lo > 0; 311,522,991 union volumes | G >= 0.0054558254 | 0x1.658d8fc07fef9p-8 = 0.00545582542008... | 41 min (15:04:44 to 15:45:51 UTC, 4 threads) |
| sum (exact sum of the two doubles, rounded down) | | **>= 0.6660762387** | 0.66607623874062... | |

Parts of A2: 2 sum pi f >= 0.8300292203, Pair <= 0.1694088071. Parts of B2: first part >= 0.0054201737, second
part >= 0.0000356517.

B2 at other box sides: 0.004751 (1/40), 0.005237 (1/100), 0.005375 (1/200), 0.005456 (1/600). Float values to
compare: the note gives G = 0.005493 and V = 0.666114 (before rounding the table); simulated tori (sim.c, the
frozen table) give G = 0.005496 +- 0.000004 and V = 0.666150 +- 0.000070. The distance of B2 to the float G is
0.000742, 0.000256, 0.000118, 0.000037: it falls like the box side. Loss of the sum against V = 0.666114:
about 0.00004, far below the stop rule 0.0015 of the note.

**About the printed decimals.** The programs run with upward rounding, and the C library then also rounds
printed decimals upward. So a printed "%.12f" lower bound can be too large by one unit in the last printed
digit (A2 prints 0.660620413321, the double is 0.6606204133205...). The hexadecimal value in brackets on the
last line of each program is exact. The numbers of this section are the exact doubles, rounded down by hand
(python fractions). A next version should print lower bounds rounded down.

Files: logs/A2_K6_m10000.log, logs/B2_K6_m30.log, logs/B2_K6_m10.log, logs/B2_K6_coarse.log, SHA256.txt.

## 7. Not done

- The slices: 48 nodes give a width of about 5e-4 in a union volume; more slices would add about 3e-6 to G
  (an estimate, consistent with the widths in section 3).
- Cut boxes not treated (a small gain is left there).
- The papers in which that theorem is known were not read; it is proved in ../UNION3.md.
- The comparison with the first pair of programs is in NOTE_LOW.md section 7.
- In section 3, "R_2 = max(a, c) and R_3 = max(b, c)" is the right reading of the head comment of B2.c
  ("R_2 = R_3 in (k/M, (k+1)/M]"): both lie in that interval and need not be equal. The program uses only the
  interval.
