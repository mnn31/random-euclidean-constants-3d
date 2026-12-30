# Second program for the five integrals (planar minimum matching, lower bound)

Manan Gupta, 30 December 2026. Not peer reviewed.

This folder holds a second, separately written program for the finite statement of the specification (SPEC.md,
section 6):

    beta >= 1/4 + sum over the slices of [ W - A + max(0, max over i of (c2(i) B - c3(i) C)) ] + J_lo.

It was written from the specification alone and shares no code with the first program. It certifies, with
directed rounding, W <= integral of w, A >= integral of m_1, B <= integral of m_2, C >= integral of m_3 for
every slice of the level x, and J_lo <= J.

Whose step this is. The rule p_v is L. Eriksson's. The cap, the blossoms on single linkage triples and the third
order correction for this rule are N. Tiruviluamala's (public bound 0.2764107204); the inequality behind the
correction is of Boros and Prekopa (1989). A later public bound is 0.277078809465 (J. Gast, 30 December 2026).
This program only evaluates the integrals of the specification.

## Result

RESULT.md (the sums, slice by slice in run_full/ and run_coarse/).

## Files

| file | what |
|---|---|
| m113.c | the program |
| discs.h | areas of lenses, intersections and unions of up to 6 discs, enclosures |
| iv.h | intervals with directed rounding |
| run113.sh, sum113.py | the run over the slices; the exact re-adding of the lines |
| tdiscs.c, tdiscs.py, tdiscs.txt | test of discs.h against areas by slices |
| tbox113.py, tbox113.txt | the bounds of random boxes against sampled points |
| points.txt | the values at the points of section 9 of the specification |
| count.txt | the loops over pairs and triples of cells against plain loops |
| run_coarse/, run_full/ | the lines of the two runs, the J lines, the sums |

## The cells

Rings [s0, s1] from s = 1 up to m(x1), width h (1 + g (s - 1)); one ring end lies at m(x0) (from below), so that
the rings below it lie in s < m(x) for the whole slice; only these enter the lower bound B. Every ring is cut into
the same number N of equal sectors. Then the lens of two inner (or outer) discs minus B0, and the condition
|z_a - z_b| >= max(c_a, c_b), depend only on the two rings and on the number of sectors between the two
directions: one table per slice. Per cell: the part of D that its disc covers, and the share of the condition
|z - e1| >= c. The mirror t -> -t keeps D, e1 and Omega; cells are numbered so that the mirror cell of the cell n
is n xor 1, and only tuples whose smallest number is even are evaluated, with the factor 2 (count.txt compares
this rule with plain loops over all cells).

## The bounds of a box (cells a, b, c and a slice [x0, x1])

Inner disc I and outer disc O of a cell as in section 7 of the specification, with eta = pi/N rounded up and the
radii rounded down (inner) and up (outer). A centre that is not a machine number is replaced by a machine point;
the error of an area of the form |X n S| is then at most pi eps (2 r + eps).

* k = 1: u_lo = |I minus B0|, u_hi = |O minus B0|, d_hi = |D(b(x0))| - |D(b(x0)) n I|,
  d_lo = |D(b(x1))| - |D(b(x1)) n O|.
* k = 2: u_hi = alpha_a^O + alpha_b^O - lambda_ab^O (exact for two discs); d_lo = |D(b(x1))| - delta_a^O - delta_b^O
  (a part of D covered by both is taken off twice: a lower bound); ubar = min(u_hi, mean of alpha_a + mean of
  alpha_b - lambda_ab^I). For Lemma 11: u_lo = alpha_a^I + alpha_b^I - lambda_ab^I and
  d_hi = |D(b(x0))| - max(delta_a^I, delta_b^I).
* k = 3: u_lo = sum of alpha^I - sum of lambda^I (the triple overlap is left out: a lower bound; and never below
  the union of two of the three); u_hi = sum of alpha^O - sum of lambda^O + the smallest lambda^O (the triple
  overlap is at most that); d_hi = |D(b(x0))| - the largest delta^I; d_lo = |D(b(x1))| - sum of delta^O.
  G = (sum of the means of alpha, from below) - (sum of the means of lambda, from above) - u_lo, a lower bound of
  the mean of u - u_lo for the very u_lo of the chord. The means of lambda come from 2 x 2 sub-cells per cell.
* Shares (Lemma 11): for every condition, the share of sub-boxes (4 x 4 sub-cells per cell, 2 sub-slices; weights
  s ds dt dx) on which it can hold (f_up = the smallest of these shares) or surely holds (f_lo = 1 - sum of
  (1 - share)). A sub-box is decided from the distance of the centres of the sub-cells and
  rho = half the width in s plus s1 times half the angle.
* No two bad points in one cell: the program stops unless the pair (cell, same cell) is surely outside Omega
  (diameter (s1 - s0) + s1 (t1 - t0) below the least c).
* Blossom term: cells in (sigma, phi, tau) with phi_0 >= acos(1/(2 sigma_1)); the third disc is put at
  z(sigma_1, phi_m) with the radius rho_z(sigma_1, tau_1) + sigma_1 eta. This also covers the move of the centre
  along the ray, because every branch of rho_z grows at least as fast as sigma.
* The chord of Lemma 9 is used only if u_hi > u_lo and its slope is positive after rounding. Inner discs go with
  b(x0) (for u_lo, d_hi), outer discs with b(x1) (for u_hi, d_lo); B0 is never moved.

## Areas (discs.h)

Two discs: the closed formula, with bounds from the length of the common chord near a tangency. Three and more:
the boundary of the union (or of the intersection) is cut into arcs; for one circle the parts inside other discs
are intervals of the angle, sorted by the lower ends of their enclosures and swept. If the true order of two
lower ends is not the order used, a point can be missed only inside the enclosure of a lower end, so the sum of
the widths of these enclosures times the largest value of the integrand is added to both ends of the result.
A flag is raised when a step is not defined on its interval; the program then uses the trivial bound and counts
the event (the runs have no such event).

## What the tests see and what they do not see

tdiscs.py: 136,000 areas of 1 to 6 discs (random, lattice, tangent, equal, moved by 1e-15 to 1e-8) against areas
by slices: none outside its enclosure. tbox113.py: for 2400 random boxes (every second one at the edge of Omega)
every number the bounds use is compared with sampled points: none wrong. The same test on ten wrong versions
of the program (one line changed each) finds eight of them. Not found are two changes of the shares that move
a share only a little on these grids ("can hold" without the radius of the sub-cells; the smallest share in the
place of 1 - sum of (1 - share)). The shares therefore rest on the reading of the code and on the sums of whole
slices, which approach the values of the specification from the right side as the grid gets finer.

## How to check

COMMANDS.md.
