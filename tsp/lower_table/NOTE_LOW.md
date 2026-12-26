# A lower bound for the 3D tour constant from a table of ball counts and closed triples

Author: Manan Gupta. Computer-assisted, not peer reviewed.

STATUS (26 Dec 2026): proof text, rules for the two programs, and full runs of two pairs of programs on two
tables (section 7); the second pair was written from this note and the table files alone. For each table the
smaller of the two totals is taken. Every number marked "float" is a floating-point estimate and proves
nothing. Not peer reviewed.

| | value |
|---|---|
| bound on page 12b of the table of constants now (ours, pair penalty with u = 0.5978 d2 - 0.0465) | 0.6599094 |
| this note, table with 10 radii: float value of V(f) | 0.66706 |
| this note, table with 10 radii: first pair of programs (A_lo + G_lo, section 7) | 0.667028 |
| this note, table with 10 radii: second pair of programs | 0.667026 |
| **this note: beta_TSP(3) >=** | **0.6670** |
| this note, table with 6 radii (both pairs) | 0.6660 |
| simulated constant | 0.6979 |

## 0. Notation and earlier work

- Pi is a Poisson process of intensity 1 in R^3. om = 4 pi/3. Po(v; n) = e^{-v} v^n/n!.
- beta = beta_TSP(3): for the shortest tour T_L through the points of Pi in Q_L = [0, L]^3, E T_L / L^3 -> beta
  (the Poissonised form of the Beardwood, Halton and Hammersley theorem; Steele 1997, ch. 2; Yukich 1998).
- d_1(x) <= d_2(x) <= d_3(x) are the distances from a point x of Pi to its three nearest other points of Pi.
  Almost surely no two distances between points of Pi are equal, and no distance equals one of the finitely
  many fixed numbers used below; such ties are ignored.

What is taken from earlier work, all from the planar problem (page 12a of the table):

- the Lagrangian bound with a penalty for every pair of points and the Mecke formula: [Kir2026];
- the extra term for the edge that a tour must omit from each of a family of disjoint triangles: [O2026b];
- closed triples as that family, with potentials that depend on the third neighbour: [KC2026];
- a potential that is a step function of one neighbour distance (with 43 radii): the Lean proof of the planar
  bound 0.650928770 by D. O'Keefe (repository devinokeefe/travelling-salesman-constant-bounds, files
  BHHBounds/Dual/PoissonIntegrals.lean and BHHBounds/Cert/Data.lean).

What is added here: the potential is a table of the shells of the three nearest points jointly, in three
dimensions, and it is used together with the closed triples. With a table every term of the bound is a finite
sum of Poisson probabilities times a one-dimensional or three-dimensional integral over simple cells.

## 1. Statement

Fix radii 0 = rho_0 < rho_1 < ... < rho_K and put rho_{K+1} = infinity.

- The **shell** of a distance d > 0 is sigma(d) = k if rho_{k-1} < d <= rho_k (k = 1, ..., K+1).
- The **class** of a point x of Pi is c(x) = (sigma(d_1(x)), sigma(d_2(x)), sigma(d_3(x))). It is one of the
  C(K+3, 3) triples (s_1, s_2, s_3) with 1 <= s_1 <= s_2 <= s_3 <= K+1.
- A **table** is a real number f_c for every class. F = max_c f_c; it is assumed that F > 0 (for the table used
  F = 0.740).
- A set S = {x_1, x_2, x_3} of three points of Pi is a **closed triple** if for each of its points the two
  nearest other points of Pi are the other two points of S.

**Theorem.** For every table f,

    beta >= V(f) = 2 sum_c pi_c f_c - Pair(f) + G(f),

where

- pi_c = P(c(0) = c) for the point 0 in Pi u {0};
- Pair(f) = (1/2) int_0^inf 4 pi s^2 Phi(s) ds, Phi(s) = E (f_{c(0)} + f_{c(y)} - s)_+ for two points 0, y at
  distance s, the classes taken in Pi u {0, y};
- G(f) = 8 pi^2 int_{0 < a <= b <= c <= a + b} a b c H(a, b, c) da db dc, where for a triangle x_1, x_2, x_3 with
  side lengths a, b, c, in Pi u {x_1, x_2, x_3},

      H(a, b, c) = E[ g ; {x_1, x_2, x_3} is a closed triple ],
      g = ( min over the three edges {i, j} of ( f_{c(x_i)} + f_{c(x_j)} - |x_i x_j| ) )_+ .

The table that is used: K = 10, radii 0.50, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.95, 1.05, 1.20, 286 classes,
entries multiples of 0.005 between 0.190 and 0.800, file `tables/table_K10.txt` (sha256
74ca8474508fbba05f2867f351479f773b70af6b8921a0c6f213371124a3847c). A coarser table, the first one that was
run, is kept as a second row: K = 6, radii 0.55, 0.65, 0.75, 0.85, 0.95, 1.10, 84 classes, entries multiples of
0.005 between 0.210 and 0.740, file `tables/table_K6.txt` (sha256
f9f4b43df7adc4363977782b8e5c0ce8f4c10eac38d9b070b02773f1fd23624b). Both are **monotone** (section 4). The proof
of the theorem does not need that; the cell rule of program A does.

## 2. The inequality for one tour

**Lemma 1.** Let X be a finite set of points with |X| >= 4, T a closed tour through all points of X, u_x real
numbers, and FF a family of pairwise vertex-disjoint triangles (3-subsets) of X. Put z_xy = |xy| - u_x - u_y and,
for S in FF, g_S = ( min over the three edges e of S of (-z_e) )_+. Then

    |T| >= 2 sum_{x in X} u_x - sum_{pairs {x, y} of X} (-z_xy)_+ + sum_{S in FF} g_S.

*Proof.* Every point has two tour edges, so |T| = 2 sum_x u_x + sum_{e in T} z_e, and z_e >= -(-z_e)_+. Hence

    |T| >= 2 sum u - sum_{e in T} (-z_e)_+ = 2 sum u - sum_{all pairs} (-z)_+ + sum_{pairs not in T} (-z)_+.

The triangles of FF are vertex-disjoint, so no pair lies in two of them. A tour through at least 4 points does
not contain all three edges of a triangle, so every S in FF has an edge e_S that is not in T, and these edges are
different for different S. All terms of the last sum are >= 0, so it is at least
sum_S (-z_{e_S})_+ >= sum_S g_S. QED

**Lemma 2.** (a) Two different closed triples have no common point. (b) In a closed triple with sides
|x_i x_j| the class of x_i is (sigma(shorter side at x_i), sigma(longer side at x_i), sigma(D_i)), where
D_i = d_3(x_i) is the distance from x_i to the nearest point of Pi outside the triple. (c) If g_S > 0 for a
closed triple S then all three sides of S are shorter than 2F.

*Proof.* (a) If x lies in the closed triples S and S', then S \ {x} and S' \ {x} are both the set of the two
nearest points of x. (b) is the definition. (c) g_S > 0 gives |e| < f + f' <= 2F for every edge. QED

## 3. From the tour to the constant

Take X = Pi n Q_L, u_x = f_{c(x)} with the class computed in the whole process Pi (Lemma 1 allows any real
numbers), and FF = the closed triples of Pi that lie in Q_L. On the event |X| >= 4, Lemma 1 gives

    T_L >= 2 sum_{x in X} u_x - sum_{pairs of X} phi(x, y) + sum_{S in FF} g_S,     phi(x, y) = (u_x + u_y - |xy|)_+ .

On the event |X| <= 3 the right side is at most 8F (at most three points and one triple, g_S <= 2F; here
F > 0 is used), and T_L >= 0. So in all cases

    T_L >= 2 sum_{x in X} u_x - sum_{pairs of X} phi + sum_{S in FF} g_S - 8F 1{|X| <= 3}.          (3.1)

Three expectations, each by the Mecke formula for the Poisson process and stationarity. All summands are
bounded by 2F and vanish beyond distance 2F, so everything is integrable.

- **Points.** E sum_{x in X} u_x = L^3 sum_c pi_c f_c.
- **Pairs.** phi >= 0, so sum_{pairs of X} phi <= (1/2) sum_{x in X} sum_{y in Pi, y != x} phi(x, y): a pair
  inside Q_L is counted from both ends, and pairs with one end outside only add. The expectation of the right
  side is (L^3/2) int_{R^3} Phi(|y|) dy = L^3 Pair(f). There is no boundary term.
- **Triples.** Let Q' = [2F, L - 2F]^3 (L > 4F). By Lemma 2 (c) a closed triple with g_S > 0 and a point in Q'
  lies in Q_L, and it has at most three points in Q'. So

      sum_{S in FF} g_S >= (1/3) sum_{x in Pi n Q'} g_{S(x)},

  where S(x) is the closed triple that contains x, and g_{S(x)} = 0 if there is none. By the Mecke formula for
  x and the unordered pair of the two other points, the expectation of the right side is

      (1/3) (L - 4F)^3 (1/2) int int H(0, y, w) dy dw = (L - 4F)^3 G(f).

  Here int int h(|y|, |w|, |y - w|) dy dw = 8 pi^2 int a b c h(a, b, c) da db dc over all (a, b, c) that satisfy
  the three triangle inequalities (dy = 4 pi a^2 da; dw = 2 pi b^2 sin(theta) d theta db and c dc =
  a b sin(theta) d theta). H is symmetric, and the six orderings of (a, b, c) give equal parts, so
  (1/6) int int H dy dw = 8 pi^2 int_{a <= b <= c <= a + b} a b c H = G(f).

With P(|X| <= 3) -> 0, (3.1) gives E T_L / L^3 >= 2 sum pi_c f_c - Pair(f) + (1 - 4F/L)^3 G(f) - o(1), and
L -> infinity proves the theorem, given E T_L / L^3 -> beta. That limit for a Poisson number of points follows
from the theorem for n points in the usual way: T_L = L T(N uniform points of the unit cube) with N Poisson
of mean L^3; T(n) <= C n^{2/3} for every set of n points of the unit cube; E T(n)/n^{2/3} -> beta; and
E |N^{2/3} - L^2| / L^2 -> 0. QED

## 4. The three terms as finite sums

**(a) pi_c.** The numbers of points of Pi in the shells rho_{k-1} < |z| <= rho_k (k = 1..K) are independent
Poisson with means v_k = om (rho_k^3 - rho_{k-1}^3). The class of 0 is the sorted list of the first three shell
indices, counted with multiplicity, filled up with K+1. So pi_c is a finite sum of products of Po(v_k; n) with
n = 0, 1, 2 and of tails 1 - Po(v; 0) - Po(v; 1) - Po(v; 2).

**(b) Phi(s).** Two points 0 and y, |y| = s. For a third point z put (a, b) = (sigma(|z|), sigma(|z - y|)).
The region R_ab(s) of the points z with the pair (a, b) has the volume

    V_ab(s) = I(a, b) - I(a-1, b) - I(a, b-1) + I(a-1, b-1),      I(a, b) = |B(0, rho_a) n B(y, rho_b)|,

with I(0, .) = I(., 0) = 0 and I(a, K+1) = om rho_a^3, I(K+1, b) = om rho_b^3. The lens of two balls with radii
r_1, r_2 at distance s is 0 for s >= r_1 + r_2, the smaller ball for s <= |r_1 - r_2|, and in between

    pi (r_1 + r_2 - s)^2 (s^2 + 2 s (r_1 + r_2) - 3 (r_1 - r_2)^2) / (12 s).

For equal radii the factor s cancels: pi (2r - s)^2 (s + 4r)/12, and this form is to be used near s = 0. For
different radii the lens case has s > |r_1 - r_2| > 0.

The counts N_ab of Pi in the (K+1)^2 - 1 regions with (a, b) != (K+1, K+1) are independent Poisson(V_ab(s)).
The class of 0 is the sorted list of the three smallest of: sigma(s) (the point y) and the index a once for
every point of every R_ab; the class of y the same with sigma(s) and the indices b. Four or more points in one
region act like three. So

    Phi(s) = sum over (n_ab) in {0, 1, 2, >= 3}^regions of  prod_ab P(N_ab = n_ab) (f_{c_0(n)} + f_{c_y(n)} - s)_+ ,

a finite sum (computed by one pass over the regions with the pair of partial classes as state). Phi(s) = 0 for
s >= 2F.

**(c) H(a, b, c).** Let R_i be the longer of the two sides at x_i. The triple is closed exactly if D_i > R_i for
i = 1, 2, 3, where D_i is the distance from x_i to Pi. For radii r_i >= R_i,

    P(closed and D_i > r_i for i = 1, 2, 3) = exp(-U(r_1, r_2, r_3)),
    U(r_1, r_2, r_3) = |B(x_1, r_1) u B(x_2, r_2) u B(x_3, r_3)|.

By Lemma 2 (b), on the closed event the class of x_i is fixed by the shells of its two sides and by
t_i = sigma(D_i) >= m_i := sigma(R_i). So g is a function g(t) of t = (t_1, t_2, t_3), m_i <= t_i <= K+1, once
the triangle is fixed.

**Survival form.** Put g(t) = 0 if some t_i < m_i, and let d(u) = sum over eps in {0,1}^3 of
(-1)^{eps_1 + eps_2 + eps_3} g(u - eps) be the third backward difference of g. Then g(t) = sum_{u <= t} d(u), and

    H = sum_t P(closed, sigma(D_i) = t_i) g(t) = sum_{u} d(u) S(u),
    S(u) = P(closed, sigma(D_i) >= u_i for all i) = exp(-U(r(u))),     r_i(u) = max(R_i, rho_{u_i - 1}),

the sum over m_i <= u_i <= K+1. (For u_i = m_i the condition is D_i > R_i, and rho_{m_i - 1} < R_i.) Every term
is one exponential of one union volume.

**Union of three balls.** U = sum_i om r_i^3 - sum_{i<j} lens(r_i, r_j, |x_i x_j|) + T, with T the volume of the
intersection of the three balls. T has no simple closed form; section 6 says how it is enclosed.

## 5. Monotone tables

Order the classes by coordinates: c <= c' if s_i <= s_i' for i = 1, 2, 3. The table is **monotone** if
f_c <= f_c' whenever c <= c'.

**Lemma 3.** Let the table be monotone. If points are added to a configuration, the class of every old point
does not go up, so every f_{c(x)}, every phi(x, y) and every g_S of old points does not go up.

*Proof.* A new point can only make the sorted list of the three smallest shell indices of an old point smaller
in each coordinate. QED

**Corollary (pairs).** Fix s and write psi_s(n) = (f_{c_0(n)} + f_{c_y(n)} - s)_+ for the counts n = (n_ab).
psi_s does not increase when a count goes up. If N_ab are independent Poisson(v_ab) and N'_ab independent
Poisson(v'_ab) with v'_ab <= v_ab for all (a, b), then E psi_s(N) <= E psi_s(N').

*Proof.* Couple them: N = N' + N'' with N''_ab independent Poisson(v_ab - v'_ab). QED

## 6. What the programs compute

All arithmetic in intervals with directed rounding; exp, the lens volumes and pi enclosed. The table entries and
the radii are read as exact decimals. Both programs must test that the table is monotone and stop if it is not.

### Program A: a lower bound of 2 sum_c pi_c f_c - Pair(f)

- pi_c from the finite sum 4 (a): lower bounds (all f_c of the frozen table are positive; in general the upper
  bound for classes with f_c < 0).
- Cells (s_0, s_1] that cover (0, 2F] and have none of the numbers rho_k, |rho_a - rho_b|, rho_a + rho_b in
  their interior. In a cell sigma(s) is constant and equal to sigma(s_1), **the shell of the upper end**: if
  s_0 is a radius rho_k, the cell has the shell k + 1 and not sigma(s_0) = k. (With a monotone table the wrong
  shell would give a bound that is too small.) Every I(a, b)(s) is given by one of its three formulas in a cell.
- For every region a number V^lo_ab with 0 <= V^lo_ab <= V_ab(s) for all s in the cell. Write psi*(n) for
  (f_{c_0(n)} + f_{c_y(n)} - s_0)_+ with the classes formed with the shell sigma(s_1) of the cell and with the
  number s_0 subtracted. Then psi_s <= psi* in the cell, and by the corollary

      int_{s_0}^{s_1} 2 pi s^2 Phi(s) ds <= (2 pi/3)(s_1^3 - s_0^3) E psi*(N^lo),    N^lo_ab ~ Poisson(V^lo_ab),

  and the right side is the finite sum of 4 (b) with the means V^lo_ab: an upper bound of it is needed.
  (A little sharper at no cost: Phi(s) <= sum over the pairs of classes of P^lo(c_0, c_y)(f + f' - s)_+ for
  every s of the cell, and the right side can be integrated against 2 pi s^2 exactly.)
- One way to get V^lo_ab: dI/ds = -pi h^2, where h is the radius of the circle in which the two spheres meet
  (h^2 = r_1^2 - ((s^2 + r_1^2 - r_2^2)/(2s))^2; the derivative is 0 where the spheres do not meet). So V_ab is
  differentiable in the cell, V'_ab is an alternating sum of four such terms, and with an enclosure
  [D^lo, D^hi] of V'_ab over the cell: V^lo = V_ab(s_0) if D^lo >= 0, V_ab(s_1) if D^hi <= 0, and
  max(V_ab(s_0) + (s_1 - s_0) D^lo, V_ab(s_1) - (s_1 - s_0) D^hi) otherwise, cut off at 0.
- Output: A^lo <= 2 sum pi_c f_c - Pair(f).

Float estimate of the loss: 0.84 times the cell width, so about 0.0001 with 13,000 cells.

### Program B: a lower bound of G(f)

- Cells in (a, b, c): boxes whose edges are such that no radius rho_k lies in the interior of a side interval,
  so the shells of the three sides are constant in a cell. The shell of a side interval (x_0, x_1] is
  sigma(x_1), the shell of its upper end, also when x_0 is a radius. Sum over boxes with a_0 <= b_0 <= c_0 of a grid that
  is symmetric under permutations, each multiplied by (number of different permutations of the box)/6; inside a
  box no order of the sides is assumed. (Equivalent: split a box of such a grid into smaller boxes in any way
  and give every part the multiplicity of the box it came from.) Boxes with a lower end >= 2F are left out (g = 0 there), and so are
  boxes that the triangle inequalities exclude. Leaving out any box is allowed, because H >= 0.
- A box that lies inside the region of the triangle inequalities gets the exact weight
  w = 8 pi^2 prod over the three sides of (x_1^2 - x_0^2)/2 (times its multiplicity over 6); a box that is cut by
  the boundary of that region is split further or left out.
- In a box [a_0, a_1] x [b_0, b_1] x [c_0, c_1] put for each vertex the shells of its two sides, and
  g_lo(t) = ( min over the edges of (f + f' - upper end of the side) )_+ . Then g >= g_lo in the box, and with
  d(u) the third difference of g_lo (section 4 (c)):

      H(a, b, c) >= sum_{d(u) > 0} d(u) exp(-U^hi(u)) + sum_{d(u) < 0} d(u) exp(-U^lo(u)),

  where U^lo(u) <= U(r(u)) <= U^hi(u) for all triangles of the box. If the right side is negative, 0 is used.
- **Second part: the sides inside a box.** This step comes from the second pair of programs; from version
  trib-4 on the first pair has it too. Let the box be a cube of side h. Fix a class vector t with g_lo(t) > 0
  and a triangle (a, b, c) of the box. For the three edges e write x_e = f + f' - (upper end of the side e),
  so g_lo(t) = min_e x_e > 0, and y_e = (upper end of e) - (side e), 0 <= y_e < h. Let
  E_t = {e : x_e < min x + h}. An edge outside E_t has x_e + y_e >= min x + h > x_{e*} + y_{e*} for an edge e*
  with x_{e*} = min x, so it is not the smallest one. Hence

      g(t) = min over e in E_t of (x_e + y_e) >= g_lo(t) + min over e in E_t of y_e.

  For a non-empty set E of edges let q_E(a, b, c) = P(closed, g_lo(t) > 0, E_t = E), t the class vector of
  the triangle. Then, for every triangle of the box,

      H(a, b, c) >= sum_t P(t) g_lo(t) + sum_E q_E(a, b, c) min over e in E of y_e.

  q_E is the sum over t of P(t) times the indicator of {g_lo(t) > 0, E_t = E}, a function of t that vanishes
  outside m <= t. So the survival form of section 4 (c) holds for it with the third difference d_E(u) of that
  indicator, and the same bounds of U give a number Q_E >= 0 with q_E >= Q_E in the whole box:
  Q_E = ( sum_{d_E > 0} d_E(u) exp(-U^hi(u)) + sum_{d_E < 0} d_E(u) exp(-U^lo(u)) )_+ . The three numbers y_e
  run independently over [0, h) in the cube, and the mean of the smallest of k independent uniform numbers
  on [0, h] is h/(k + 1), so

      int over the cube of a b c min_{e in E} y_e >= a_0 b_0 c_0 h^3 (h c_E),   c_E = 1/2, 1/3, 1/4 for |E| = 1, 2, 3.

  The cube adds 8 pi^2 (multiplicity/6) a_0 b_0 c_0 h^4 sum_E c_E Q_E to its first part. The sets E_t are
  found with exact numbers (the x_e and h are multiples of a fixed power of 2).
- **Bounds of U in a box.** U does not decrease when a radius grows. It also does not decrease when the three
  sides grow (the radii fixed). This is the one outside result that program B uses:

  > [Cs1998] B. Csikos, On the volume of the union of balls, Discrete Comput. Geom. 20 (4) (1998), 449-461,
  > doi 10.1007/PL00009395. Csikos's formula, as restated in [Go2013, Theorem 3.2]: for n >= 2, radii
  > r_1, ..., r_N (they may differ) and a smooth motion p(t) of N pairwise distinct points of R^n, the volume
  > V(t) of the union of the balls B(p_i(t), r_i) is differentiable and
  > V'(t) = sum_{i<j} d_ij'(t) Vol_{n-1}(W_ij), where d_ij = |p_i - p_j| and W_ij is the wall between the
  > truncated Voronoi regions of the balls i and j. The walls have volume >= 0, so V does not decrease when no
  > distance decreases.

  Three points with sides (a, b, c) are moved to sides (a', b', c') >= (a, b, c) along the straight path of the
  side lengths: the triangle inequalities hold along it (they are linear), every side grows, the points stay
  distinct, and the motion x_1 = 0, x_2 = (c, 0, 0), x_3 = (s_3, h, 0) is smooth as long as the triangle is not
  degenerate (h > 0); a degenerate end of the path is covered by the continuity of U. So U^hi may be taken at
  the triangle with the upper ends of the sides and with the upper ends of the radii r_i(u) (R_i at its upper
  end), and U^lo at the lower ends. If the upper ends (or the lower ends) violate a triangle inequality, the
  longest of the three is replaced by the sum of the other two; this is still above (below) every triangle of
  the box. (Boxes inside the region of the triangle inequalities never need this.)
  The case of three balls in R^3 is covered twice: by the formula above (any number of balls, any dimension
  n >= 2), and by the theorem of Bezdek and Connelly that the union does not shrink under ANY expansion of the
  centres, continuous or not, if N <= n + 3 [BC2002, as quoted in Go2013 after Corollary 2.3]. The
  bibliographic data of [Cs1998] were checked at Crossref, and the statements at the text of [Go2013]
  (arXiv:1006.0529v2, pages 1 to 3); the paper [Cs1998] itself was not read for this note.
  A comparison value without this result is also computed (program B with interval sides, see the logs): there
  U is bounded over a box from the monotonicity in the radii, the monotonicity of the lenses and the slice
  bounds below applied to intervals of distances. It needs smaller boxes for the same loss.
- **The intersection of three balls at one triangle.** Put x_1 at 0 and x_2 at distance d_12 on an axis; x_3 has
  the coordinate s_3 = (d_13^2 - d_23^2 + d_12^2)/(2 d_12) on the axis and the distance h = (d_13^2 - s_3^2)^{1/2}
  from it. The plane at the coordinate s cuts B_1 n B_2 in a disc around the axis with squared radius
  alpha(s) = min(r_1^2 - s^2, r_2^2 - (s - d_12)^2) and B_3 in a disc with squared radius
  beta(s) = r_3^2 - (s - s_3)^2 whose centre is at distance h from the axis. So T = int A(s) ds with A(s) the
  area of the intersection of two discs (closed form with two arccos and a square root).
  If one ball lies in another one (d_ij + r_j <= r_i), T is the intersection of the smaller one with the
  third ball, a lens in closed form, and no slices are needed (trib-4; the second pair does the same).
  The intersection of three balls is convex, so by the Brunn-Minkowski inequality A(s)^{1/2} is concave on the
  interval where A > 0. With nodes s_0 < ... < s_N and q_k = A(s_k)^{1/2}:
  - below: if q_k > 0 and q_{k+1} > 0, then int_{s_k}^{s_{k+1}} A >= (s_{k+1} - s_k)(q_k^2 + q_k q_{k+1} + q_{k+1}^2)/3
    (the square of the chord);
  - above: int_{s_k}^{s_{k+1}} A <= (s_{k+1} - s_k) A(largest alpha and largest beta of the slice), and also
    <= the integral of the square of the positive part of any line that lies above A^{1/2} on the slice.
    Such lines are the tangents at the two nodes: a concave function lies below each of its tangents, and
    outside the interval where A > 0 there is nothing to bound. The slope of the tangent is A'/(2 A^{1/2}) with
    A'(s) = th_a alpha'(s) + th_b beta'(s), where th_a and th_b are the half angles under which the common
    chord of the two discs is seen from their centres (dA/d(alpha) = th_a, dA/d(beta) = th_b; pi and 0 if one
    disc lies in the other). At the kink of alpha (where the two parabolas cross) the right tangent uses the
    larger and the left tangent the smaller of the two slopes. With both tangents, the slice may be cut at
    any point and each part bounded with its own tangent. (The continuations of the chords of neighbouring
    slices are lines of the same kind and need no derivative; a continued chord may be used only if both of
    its nodes have A > 0. The first pair of programs uses tangents, the second pair continued chords.)
- Output: G^lo <= G(f).

Float estimate of the loss: the rule keeps 78.7 percent of G with boxes of side 0.02 and
about 88 percent with 0.01, so about 6 percent are lost with 0.005.

### Result

beta >= A^lo + G^lo. Float values (`float/formula.py`, `float/fitformula.py`): table with 10 radii 2 sum pi f = 0.833456,
Pair = 0.172113, G = 0.005715, V = 0.667057; table with 6 radii 2 sum pi f = 0.830029, Pair = 0.169408,
G = 0.005493, V = 0.666114.

## 7. Tests before a long run, and stop rules

1. Small table: K = 2, radii 0.65 and 0.95, 10 classes, file `tables/table_K2.txt` (float value 0.6577). For this
   table Phi(s) is also computed by listing all 4^8 count vectors of the 8 regions, and the law of
   (sigma(D_1), sigma(D_2), sigma(D_3)) by inclusion and exclusion from the union volumes, without the survival
   form. Programs A and B must agree with these and with `float/formula.py` (float): the float value must lie between
   the interval bound and the interval bound plus the loss that the cells explain, and the bound must rise
   toward the float value when the cells are halved.
2. Union volumes and triple intersections against an independent volume count on a grid, at random triangles
   and radii; the monotonicity of U in the sides tested at random pairs of triangles.
3. Lemma 1 against the optimal tour on random small sets (done: 300 sets of 5 to 8 points, 0 failures; float,
   a test only, not in this folder).
4. The value of V(f) from simulated tori, a third code that uses only the points (done for the unrounded table:
   0.66607 +- 0.00004 on 28 tori of side 30, `float/torus_eval.py`).
5. Stop rules: stop if a program disagrees with `float/formula.py` on the small table, or if the
   total loss on a frozen table is above 0.0015.

Tests 1 and 2 were run for the first pair of programs and passed: `pair1/README.md`,
`logs/checkA_K2_M400.log`, `logs/checkB_K2.log`, `logs/checkB_K6.log`, `logs/checkB_K10.log` (these include
cells and boxes that start at a radius, triples of balls with one ball inside another, and the value of single
boxes, with and without the second part, against the integral of 8 pi^2 a b c H over the box).

### Runs of the first pair of programs (26 Dec 2026)

Versions paira-2 and trib-4. Sources and compiler in `logs/RUN_A1_B1.txt` (gcc 13.3.0, flags -O2
-frounding-math -ffp-contract=off -fno-fast-math -fopenmp, 4 threads; sha256 of paira.c 0c32a9e2..., of
trib.c 5139b97c...). trib-4 uses 24 slices for the intersection of three balls and has the second part of
section 6.

| table | program | command | result | time | log |
|---|---|---|---|---|---|
| K 10 | A | `paira table_K10.txt 200000` | 2 sum pi f >= 0.833455830579, Pair <= 0.172116158706, A_lo = 0.6613396718 (320,000 cells) | 2471 s | `logs/paira_K10_M200000.log` |
| K 10 | B | `trib table_K10.txt 3 7 2e-11` | G_lo = 0.0056886342, of which second part 0.0000292630 (45,696,351 boxes; 9,187,073 boxes cut by the triangle inequalities left out; 4,141,092,611 union volumes) | 6443 s | `logs/trib_K10_3_7_2e-11.log`, per unit cell in the `.ckpt` file |
| K 6 | A | `paira table_K6.txt 200000` | 2 sum pi f >= 0.830029220372, Pair <= 0.169411420235, A_lo = 0.6606178001 (296,000 cells) | 33 s | `logs/paira_K6_M200000.log` |
| K 6 | B | `trib table_K6.txt 3 6 3e-11` | G_lo = 0.0054627782, of which second part 0.0000338915 (24,302,899 boxes; 1,979,019 cut boxes left out; 1,209,573,527 union volumes) | 1591 s | `logs/trib_K6_3_6_3e-11.log`, `.ckpt` |

Sums: table with 10 radii A_lo + G_lo = 0.6670283060; table with 6 radii 0.6660805783. The float values of
V(f) are 0.667057 and 0.666114: the losses are 0.000029 and 0.000033, far below the stop rule 0.0015.

Coarser runs of B on the table with 10 radii, for the convergence: 0.0053552, 0.0055512 with boxes of 1/80 and
1/160, 0.0056242 with boxes down to 1/320, 0.0056886 with boxes down to 1/2560.
On the small table (`logs/trib_K2.log`, float value of G 0.005013): 0.0046996, 0.0048618, 0.0049376 with boxes
of 1/80, 1/160, 1/320, and 0.0044871, 0.0047428, 0.0048747 without the second part.

Earlier versions (paira-1, trib-2, without the second part and with the same first part up to the changes
listed in `pair1/README.md`) gave 0.6606178001 and 0.0054284144 on the table with 6 radii
(logs not in this folder).

### Runs of the second pair of programs (26 Dec 2026)

Written from this note and the table files alone, with its own interval arithmetic (exp, arctan and
arccos by series, no library function), cells and boxes of one size, and continued chords in place of
tangents. Its own description, with the proofs of two added steps, is `pair2/NOTE_A2B2.md`.

| table | program | setting | result | time |
|---|---|---|---|---|
| K 10 | A2k | cells of width 1/200000 | 2 sum pi f - Pair >= 0.6613422968 | 22 min |
| K 10 | B2k | boxes of side 1/800, 48 slices | first part >= 0.0056574817; second part >= 0.0000270318; G >= 0.0056845135. Third part (boxes cut by c = a + b, see below) >= 0.0000104231 | 161 min |
| K 6 | A2 | cells of width 1/200000 | 2 sum pi f - Pair >= 0.6606204133 | 41 s |
| K 6 | B2 | boxes of side 1/600, 48 slices | first part >= 0.0054201737; second part >= 0.0000356517; G >= 0.0054558254 | 41 min |

Sums: 0.6670268103 (10 radii) and 0.6660762387 (6 radii). The two added steps of the second pair are valid
sharpenings: A2 integrates (F - s)_+ over a cell exactly where the rule above takes its value at s_0; B2 adds
the gain from the position of the sides inside a box (the "second part", which the first pair took over in
trib-4).

**Boxes cut by c = a + b (second pair only, not used for the stated value).** B2k also bounds H on the boxes
(i, j, k)/M with k = i + j, i >= 1, which the first pair leaves out: all triangles of such a box have sides
at most (i+1, j+1, k+1)/M and at least (i, j, k-1)/M, both triangles that are not flat, so the bound of H
of section 6 holds with U^hi at the first and U^lo at the second of these corners, and the integral of
a b c over the part c <= a + b of the box is a whole number over 720 M^6 (the proof is section 3 of the
README in the folder k10 of that pair). This adds 0.0000104231 and gives 0.6670372335 for the second pair.
No second program has this step, so the stated value does not use it.

### Comparison

Table with 10 radii:

| | first pair | second pair | float |
|---|---|---|---|
| 2 sum pi f - Pair | >= 0.6613396718 | >= 0.6613422968 | 0.661343 |
| G | >= 0.0056886342 (boxes down to 1/2560, 24 slices) | >= 0.0056845135 (boxes 1/800, 48 slices) | 0.005715 |
| total | >= 0.6670283060 | >= 0.6670268103 | 0.667057 |
| total with the cut boxes | | >= 0.6670372335 | |

Table with 6 radii:

| | first pair | second pair | float |
|---|---|---|---|
| 2 sum pi f | >= 0.830029220372 | >= 0.830029220373 | 0.830029 |
| 2 sum pi f - Pair | >= 0.6606178001 | >= 0.6606204133 | 0.660621 |
| G | >= 0.0054627782 (boxes down to 1/1280, 24 slices) | >= 0.0054558254 (boxes 1/600, 48 slices) | 0.005493 |
| total | >= 0.6660805783 | >= 0.6660762387 | 0.666114 |

Every lower bound is below the float value of the same quantity. A third float code that uses only simulated
points (40 tori of side 100, with the second pair) gives V = 0.667019 +- 0.000086 for the table with 10
radii (G = 0.005721 +- 0.000005) and V = 0.666150 +- 0.000070 for the table with 6 radii.

Taking the smaller total for each table: **beta_TSP(3) >= 0.6670** (0.6670268 rounded down) from the table
with 10 radii, and 0.6660 (0.6660762 rounded down) from the table with 6 radii. The step from the coarser to
the finer table is 0.0010; against the bound on the page (0.6599094) the gain is 0.0071.

Without the quoted theorem [Cs1998] (first pair, B with interval sides, table with 10 radii, boxes down to
1/320): G >= 0.0052441
in place of 0.0056242 at the same boxes, so the theorem is worth 0.0004 at that box size
(`logs/trib_K10_nothm_3_4_1e-9.log`, `logs/trib_K10_3_4_1e-9.log`). The value 0.6670 needs the theorem.

## 8. What this note does not do

- Not peer reviewed. The value rests on two pairs of programs and on the proof above.
- The theorem of [Cs1998] is quoted, not proved again, and was read only in the restatement of [Go2013]. Nothing else from outside is used beyond the theorem of
  Beardwood, Halton and Hammersley, the Mecke formula and the Brunn-Minkowski inequality.
- The radii and the table were chosen by a float fit (`float/fitformula.py`); the proof only reads the table.

## References

- [BHH1959] J. Beardwood, J. H. Halton, J. M. Hammersley, The shortest path through many points, Proc. Cambridge
  Philos. Soc. 55 (1959), 299-327.
- [BC2002] K. Bezdek and R. Connelly, Pushing disks apart: the Kneser-Poulsen conjecture in the plane, J. reine
  angew. Math. 553 (2002), 221-236, arXiv:math/0108098 (cited through [Go2013]; not read for this note).
- [Cs1998] B. Csikos, On the volume of the union of balls, Discrete Comput. Geom. 20 (4) (1998), 449-461.
- [Go2013] I. Gorbovickis, Kneser-Poulsen conjecture for a small number of intersections, arXiv:1006.0529v2
  (25 Oct 2013).
- [KC2026] O. B. Kir and B. Cetin, lower bound for the planar constant (page 12a of the table of optimization
  constants, row 0.6656).
- [Kir2026] W. Kirschenman, lower bound 0.643016 for the planar constant (page 12a).
- [O2026b] D. O'Keefe, lower bound 0.665 for the planar constant (page 12a), and the Lean proof of 0.650928770
  named in section 0.
- J. M. Steele, Probability Theory and Combinatorial Optimization, SIAM 1997. J. E. Yukich, Probability Theory of
  Classical Euclidean Optimization Problems, Springer 1998.
