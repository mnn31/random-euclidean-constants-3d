# Bounds for the three-dimensional Euclidean minimum spanning tree constant

Manan Gupta, 24 December 2026. Status: computer-assisted, not peer reviewed.

## 1. Statement
Let M_n be the length of a Euclidean minimum spanning tree (MST) of n independent uniform points in [0,1]^3.
Then M_n / n^{2/3} converges almost surely and in mean to a constant beta_3 [Ste1988]. We prove

    LOWER <= beta_3 <= UPPER        with LOWER = 0.6418 and UPPER = 0.6674 (section 6)

Simulation gives beta_3 = 0.6451 (section 7; not part of the proof).

## 2. Reduction to a Poisson process on a torus
Let T_l = (R / lZ)^3 be the flat torus of side l with its quotient metric, Pi_l a Poisson process of intensity 1 on
T_l, N = |Pi_l| and M(l) the length of an MST of Pi_l in the torus metric. Then
beta_3 = lim_{l -> inf} E M(l) / l^3 (see also [Yuk1998] for Poissonisation and boundary functionals). Proof:
- Given N = n, Pi_l consists of n independent uniform points on T_l, so E[M | N = n] = l m(n), where m(n) is the
  mean torus MST length of n uniform points on the unit torus.
- Jaillet [Jai1993] proves m(n)/n^{2/3} -> beta_3 (in every dimension d >= 2, for uniform points).
- Any n points in a unit torus or cube have an MST of length at most C n^{2/3} (a classical worst-case bound).
- N/l^3 -> 1 in probability. So E M(l)/l^3 = E[(N/l^3)^{2/3} m(N)/N^{2/3}] -> beta_3 by dominated convergence:
  the integrand is at most C (N/l^3)^{2/3}, which is uniformly integrable.
For the lower bound alone, Jaillet's theorem is not needed: the torus distance is at most the Euclidean distance in
[0,l)^3, so the torus MST of a point set is at most its cube MST.

For a finite metric space with distinct distances, Kruskal's algorithm gives the layer-cake formula
    M = int_0^inf (K(r) - 1) dr,
where K(r) is the number of connected components of the graph G_r that joins two points at distance <= r. Also
K(r) = N - (number of MST edges of length <= r).

Notation: omega = 4 pi/3 is the volume of the unit ball. For a point v, H(v) is the half-ball
{p : p_1 < v_1, |p - v| <= r} and R(v) is {p : p_1 >= v_1, |p - v| <= r} (first coordinate measured in a lift).
On the event N = 0 (probability e^{-l^3}) put M = 0 and K = 0. The layer-cake formula and K >= 1 are used only on
N >= 1; since K >= 0, the expectation bounds below hold as stated (the lower bound loses at most 5/2, the upper
bound nothing). Throughout, l > 64 and r <= 5/2. Every set used in sections 3 and 4 (except the tail estimate,
treated separately) lies in a ball of radius 2r < l/8 about a point, and the torus is isometric to R^3 on such a
ball.

## 3. Lower bound
**Lemma 1 (lune).** If uv is an edge of an MST, no point w has max(|uw|, |vw|) < |uv|, that is, the open lune
L(u,v) = B(u,|uv|) n B(v,|uv|) is empty. Otherwise uv would be the longest edge of the cycle u w v (cycle
property).

**Lune volume.** Two balls of radius s at distance s meet in a lens made of two caps of height s/2:
2 * pi (s/2)^2 (3s - s/2)/3 = 5 pi s^3 / 12.

**Bound A.** For r <= 5/2 the MST edges of length <= r are among the pairs {u,v} with |uv| <= r and L(u,v) empty.
By the Mecke formula their expected number is
(l^3/2) int_{|y|<=r} e^{-5 pi |y|^3/12} dy = l^3 (8/5)(1 - e^{-5 pi r^3/12}). Hence
    E K(r) >= l^3 f_1(r),   f_1(r) = 1 - (8/5)(1 - e^{-5 pi r^3/12}) = (8 e^{-5 pi r^3/12} - 3)/5.

**Bound B.** K(r) is at least the number of components with one or two points (this is the truncation after size 2 of
K = sum_v 1/|C(v)|, the series of [AB1992]):
K(r) >= sum_v [1{v isolated} + (1/2) 1{v in a two-point component}]. By the Mecke formula
    E K(r) >= l^3 f_2(r),   f_2(r) = e^{-omega r^3} + (1/2) int_{|y|<=r} e^{-|B(0,r) u B(y,r)|} dy.
Two balls of radius r at distance s = r u have union volume r^3 V(u) with
V(u) = 2 omega - pi (4+u)(2-u)^2/12 = pi (8/3 - (4+u)(2-u)^2/12). So
    f_2(r) = e^{-omega r^3} + 2 pi r^3 int_0^1 u^2 e^{-r^3 V(u)} du.
V is increasing on [0,1], since d/du (4+u)(2-u)^2 = -3 (2-u)(2+u) < 0.

**Conclusion.** K >= 1, so E M(l) >= int_0^{5/2} (E K(r) - 1) dr >= l^3 int_0^{5/2} max(f_1, f_2) dr - 5/2. Dividing
by l^3 and letting l -> inf:
    beta_3 >= int_0^{5/2} max(f_1(r), f_2(r)) dr.                                                   (L)

## 3b. Stronger lower bound: 3- and 4-edge searches and components of 3 points
This transposes the planar lower bound of [Eri2026-109a] (edge exclusion by short paths, then small components) to
d = 3. It
replaces (L) by a larger value; sections 3 and 5 are not needed for it.

Write kappa(r) = lim E K(r)/l^3. As in section 3, beta_3 >= int_0^{5/2} kappa_lo(r) dr for any pointwise lower
bound kappa_lo. Below R = 7/8 we bound MST edges from above; above R we count small components. The two ranges are
disjoint, so nothing is counted twice. (R = 7/8 was chosen by a scan; 0.86 and 0.89 are worse.)

**Below R (edge exclusion).** K(r) = N - #(MST edges of length <= r), because these edges form a spanning forest of
the r-graph. An MST edge uv of length s has an empty lune (Lemma 1) and, by the cycle property, no path from u to
v whose edges are all shorter than s.

Search 1 looks for such a path:
- Let A_u = B(u,s) \ B(v,s) and A_v = B(v,s) \ B(u,s). They are disjoint from each other and from the lune.
- Let w1 be the point of A_u closest to v.
- Success if A_v holds a point c with |w1 c| < s. Then u w1 c v is a path with all edges shorter than s, so uv is
  not an MST edge.

Given an empty lune, the process outside it is Poisson. "w1 is the point of A_u closest to v" is the event that
A_u n B(v,|w1 v|) is empty; this region lies in A_u and the success region lies in A_v. Scaled to s = 1 (t = s^3),
the Mecke formula gives

    P(success | empty lune) = int_{A_u} t dw e^{-t a(w)} (1 - e^{-t b(w)}),

where
- a(w) = |A_u n B(v,|wv|)| = pi (d^3 (8 - 3d) - 5)/12 with d = |wv| (from the lens of radii 1 and d at distance 1;
  a is increasing in d);
- b(w) = |B(w,1) n A_v|.

With the pair density 2 pi s^2 (half of 4 pi s^2), the lune factor e^{-lam s^3} (lam = 5 pi/12) and the weight
(R - s):

    int_0^R kappa >= R - I,   I = I0 - 2 pi int_{A_u} dw D(lam + a(w), b(w)),
    I0 = int_0^R (R - s) 2 pi s^2 e^{-lam s^3} ds,
    D(c,b) = int_0^R (R - s) s^5 e^{-c s^3} (1 - e^{-b s^3}) ds = int_c^{c+b} H8,
    H8(c) = int_0^R (R - s) s^8 e^{-c s^3} ds.

D is decreasing in c and increasing in b, and H8 is decreasing.

Search 2 runs when search 1 fails, that is, when P1 = B(w1,1) n A_v is empty:
- Let E = B(w1,1) \ (B(u,1) u B(v,1)). E lies outside B(u) u B(v), which contains the lune, A_u and A_v, so it is
  unexplored.
- Let b be the point of E closest to v.
- Success if P2 = (B(b,1) n A_v) \ B(w1,1) holds a point c. Then u w1 b c v is a path of 4 edges, each shorter than
  s. (Removing B(w1,1) loses nothing: that part lies in P1, which is empty.)

The explored regions (the lune, A_u n B(v,|w1 v|), P1, E n B(v,|bv|) and P2) are pairwise disjoint, and the two
search events are disjoint. By the Mecke formula for w1 and then b, the term subtracted from I grows by 2 pi SS2:

    SS2 = int_{A_u} dw int_{E(w)} db D2(lam + a(w) + |P1(w)| + e(w,b), |P2(w,b)|),
    e(w,b) = |E n B(v,|bv|)|,   D2(c,p) = int_0^R (R - s) s^8 e^{-c s^3} (1 - e^{-p s^3}) ds = int_c^{c+p} H11,
    H11(c) = int_0^R (R - s) s^11 e^{-c s^3} ds.

**Above R (components).** K(r) >= sum_v 1/|C(v)| over components of 1, 2 or 3 points, so kappa >= C_1 + C_2 + C_3:
- C_1(r) = e^{-omega r^3} and C_2(r) = 2 pi r^3 int_0^1 u^2 e^{-r^3 V(u)} du, as in Bound B;
- C_3(r) = (1/3) P(the component of the origin has exactly 3 points)
  = (t^2/6) int int 1{0, y1, y2 connected} e^{-t |B(0,1) u B(y1,1) u B(y2,1)|} dy1 dy2 (unit radius, t = r^3).

So

    beta_3 >= R - I + 2 pi SS2 + int_R^{5/2} (C_1 + C_2 + C_3) dr.                                   (L')

**Certified evaluation (lower2/lower3.c, interval arithmetic with ../interval/iv.h and ivexp.h).**
- Tables: H8(c) on c in [1.25, 8.25] (step 0.001), and G3(c) = int_R^{5/2} r^6 e^{-c r^3} dr on [0, 13], each with
  40,000 monotone r-cells (lower and upper ends). D(c,b) >= sum_{j=1..16} (b/16) H8(c + j b/16), with table points at
  or above each argument.
- Search cells: w = (x, rho) on [-1, 1/2] x [0, 1], kept only when wholly inside A_u. a <= a(d_max). b is bounded
  below by slices x' in [1/2, 2]: in a slice the discs of B(u,1) and B(v,1) are concentric with D_u inside D_v, so
  |D_w n D_v \ D_u| = lens(r_w, r_v, rho) - lens(r_w, r_u, rho) exactly. This is increasing in r_w and r_v,
  decreasing in r_u, and Lipschitz in rho with constant <= 2 r_w. The program takes the radii at the safe ends,
  rho at the cell midpoint, and subtracts r_w h_rho. The cell then uses c = lam + a_max and b_min.
- C_1, C_2: monotone cells in r and u (V(u) at the upper end of each u cell).
- C_3: coordinates a = |y1|, b = |y2| and z = cos of their angle, with dy1 dy2 = 8 pi^2 a^2 b^2 da db dz.
  - A cell is kept only if two of the three distances are <= 1 on the whole cell. The third distance squared is
    convex in (a, b) and linear in z, so its maximum is at a vertex.
  - |U| <= 3 omega - (the two largest pairwise lens volumes J(d)), with J(d) = pi (4+d)(2-d)^2/12 decreasing,
    evaluated at the largest distances (inclusion-exclusion, the triple intersection bounded by the smallest lens).
  - A second evaluation by slices is also in the program (in a slice the discs of 0 and y1 are concentric, so the
    union area is exact). The larger of the two lower bounds is used.

**Search 2 (lower2/s2.c, same libraries).**
- w is in the cells of lower3.c; b is in cylindrical cells (x_b, rho_b, phi), with phi the azimuth relative to w
  over [0, pi], doubled by reflection. A pair is kept only if b's cell lies wholly in E (|b - w| <= 1 is tested at
  the convex maximum).
- |P1| and e are bounded above, and |P2| below, by slices perpendicular to uv. In each slice the discs of B(u),
  B(v) and B(v,|bv|) are concentric, so the areas are lens differences, monotone in the radii and Lipschitz in the
  centre offset. For |P2| the slice of B(b) n B(w) n A_v is bounded by the smaller of the P1 slice and the lens of
  D_b and D_w. The e table covers x' >= -1, which suffices: a pair contributes only if |P2| > 0, and then |bv| < 2.
- D2 >= sum_{j=1..8} (p/8) H11(c + j p/8), with c = lam + a_hi + |P1|_hi + e_hi and p = |P2|_lo. The cos phi values
  come from libm with a margin of 1e-12.

**Second programs (lower2/check/l3chk.c and s2chk.c).** Written from this section only, with their own
discretisations and interval library. For search 2, b is in spherical coordinates about v, and |P2| uses one global
minimum in place of the per-slice one. Their write-up is lower2/CHECK.md.

**Results.**

| term | first program | second program |
|---|---|---|
| search 1 and components (beta_3 >= R - I + C) | lower3.c 800 800 1024 140 140: 0.6415751071 | l3chk.c 800 800 1024 96 96 192 65536: 0.6416283182 |
| search 2 (2 pi SS2 >=) | s2.c 60 60 170 96 44 112: 0.0003172333 | s2chk.c 160 160 320 320 128 384: 0.0002158587 |
| total beta_3 >= | 0.6418923404 | 0.6418441769 |

Search 1 and search 2 exclude disjoint events, so their terms add. We state the slightly smaller
**beta_3 >= 0.6415255961 + 0.0003172333 = 0.6418428294**, where 0.6415255961 is the first value reported for the same
lower3.c grid, before the slice evaluation of C_3 was added (lower3_800_before_slices.log). Coarser
search-2 meshes give 0.0001908127 (40) and 0.0002705426 (50); logs s2_*.log.

Float checks (not part of the proof):
- C_1 = 0.0052802739 and C_2 = 0.0015667456 (scipy).
- The search formulas agree with direct simulations of searches 1 and 2.
- Monte Carlo gives C_3 = 0.00073 (the second program's estimate is 0.000694 +- 0.000010), a search-1 sum of 0.000418
  and a search-2 term of about 0.0006 (in 2 pi SS2 units).

A Monte Carlo of the exact exclusion classes (paths of at most 4 edges, components of at most 4 points) gives about
0.6433, so the method has more room than is certified here.

## 4. Upper bound
**Lemma 2 (one-move search).** Fix a point v of Pi_l and r <= 5/2. Rescale lengths by r around v, so the
threshold is 1 and the process has intensity t = r^3. Put H = {p_1 < 0, |p| <= 1} and R = {p_1 >= 0, |p| <= 1}.
(v sits at the origin, which lies in R.) Search: if R holds no point of Pi other than v, fail. Otherwise let q be the point of R other than v with the smallest first coordinate x_q.
Probe P(q) = (B(q,1) n {p_1 < 0}) \ H. If P(q) holds a point, succeed; otherwise fail.
- If the search succeeds, there is a point w with w_1 < 0, |wq| <= 1 and |qv| <= 1, so v is not the point with the
  least first coordinate in its component (in a lift).
- If H holds a point, the same holds.
- The regions H, P(q) and R_{<q} = R n {p_1 < x_q} are pairwise disjoint and do not contain q; "empty" below
  means holding no point of Pi other than v.
We use the Palm form of the Mecke formula, E sum_{v in Pi} f(v, Pi) = int E f(v, Pi u {v}) dv, once for v and once
more for q. So
    P(H empty and the search fails) = e^{-t omega/2} W(t),
    W(t) = e^{-t |R|} + t int_R e^{-t V_R(x_q)} e^{-t |P(q)|} dq,
with |R| = 2 pi/3 and V_R(x) = |R_{<x}| = pi (x - x^3/3).

**Bound C.** Call a component of G_r small if it has fewer than l/(8r) points.
- Any two points of a small component are joined by a path in G_r with fewer than l/(8r) edges of length <= r, so
  every point of the component lies within torus distance l/8 of a fixed point u of it.
- Lift the ball B(u, l/4) isometrically to R^3 (its radius is below l/2). Two points within l/8 of u are at
  distance < l/4, so their torus distance is the Euclidean distance of their lifts.
- The regions H(v), R(v) and P(q) used for points v of the component lie within l/8 + 2r < l/4 of u, so they are
  computed in the lift.
- So the component is a Euclidean point set with a unique point of least first coordinate (a.s.). For that point H
is empty and the search fails. A component that is not small has at least l/(8r) points, so there are at most
8 r N / l of them. Hence
    E K(r) <= l^3 U(r) + 8 r l^2,   U(r) = e^{-r^3 omega/2} W(r^3).

**Tail.** int_R^inf (K(r) - 1) dr = sum over MST edges e of (|e| - R)_+.
- Edges with |e| < l/4: by Lemma 1 and the Mecke formula, the expectation is at most l^3 T_R,
  T_R = (1/2) int_{|y| >= R} (|y| - R) e^{-c|y|^3} dy <= 2 pi int_R^inf s^3 e^{-c s^3} ds, with c = 5 pi/12.
  Using s^3 <= s^5/R^2 for s >= R:
  T_R <= (2 pi/(3 R^2)) e^{-c R^3} (R^3/c + 1/c^2).
- Edges with |e| >= l/4: the empty lune contains the open ball of radius |e|/2 >= l/8 about the midpoint. Any
  such ball contains a whole cube of the fixed grid of mesh l/14 (14^3 cubes; a cube has diameter sqrt3 l/14 < l/8).
  So the probability that one exists is at most 14^3 e^{-(l/14)^3}. There are at most N such edges, each of length at most
  sqrt3 l/2, so their contribution is at most E[N (sqrt3 l/2) 1{...}] <= (sqrt3 l/2) (E N^2)^{1/2} 14^{3/2} e^{-(l/14)^3/2},
  which is o(l^3).

**Conclusion.**
E M(l) <= int_0^{5/2} (l^3 U(r) + 8 r l^2) dr + l^3 T_{5/2} + o(l^3), so
    beta_3 <= int_0^{5/2} U(r) dr + T_{5/2}.                                                        (U)

## 4b. Stronger upper bound: a second move
This continues Lemma 2, in the spirit of the planar disjoint-region search of [Eri2026-109a]. Use the notation
there (threshold 1, intensity t = r^3, H, R, q and P(q)).

**Second move**, used only when P(q) is empty:
- S(q) = B(q,1) n {p_1 >= 0} \ B(0,1);
- q2 is the point of S(q) with the least first coordinate x2;
- the probe is P2 = B(q2,1) n {p_1 < 0} \ (B(0,1) u B(q,1));
- success if P2 holds a point w. Then w_1 < 0 and v - q - q2 - w is a path with steps <= 1, so v is not the point
  of least first coordinate of its component.

The regions H, R_{<x_q}, P(q), S(q)_{<x2} and P2 are pairwise disjoint and contain neither q nor q2:
- H, P(q) and P2 lie in {p_1 < 0}; P(q) and P2 avoid H by definition, and P2 avoids P(q) because it avoids B(q,1);
- R_{<x_q} and S(q)_{<x2} lie in {p_1 >= 0}; S(q) avoids R because it avoids B(0,1).

By the Mecke formula (once more, for q2), the probability that H is empty, the one-move search fails and the second
move succeeds is e^{-t 2pi/3} Gain(t), with

    Gain(t) = t int_R dq e^{-t V(x_q) - t|P(q)|} t int_{S(q)} dq2 e^{-t |S(q)_{<x2}|} (1 - e^{-t|P2|}).

So U(r) may be replaced by U(r) - e^{-t 2pi/3} Gain(t), and

    beta_3 <= (the value of (U)) - int_0^{5/2} e^{-r^3 2pi/3} Gain(r^3) dr.                          (U')

Bound C still holds: all regions lie within 3r of v, and l/8 + 3r < l/4 for large l. The tail is unchanged.

**Certified evaluation (two_move/two_move_rel.c, interval arithmetic with ../interval/iv.h and ivexp.h).**
- The r-integral: int_0^{5/2} e^{-t(2pi/3 + A)} t^2 (1 - e^{-tL}) dr = G(c) - G(c + L), with c = 2pi/3 + A and
  G(c) = int_0^{5/2} r^6 e^{-c r^3} dr. G(c) - G(c+L) is decreasing in c and increasing in L. G is enclosed on a
  c-grid (step 0.002) by monotone sums over 20,000 r-cells; the program uses G_lo at a grid point >= c and G_hi at a
  grid point <= c + L.
- Coordinates: q = (x_q, rho_q) with dq = 2 pi rho drho dx; q2 = q + u with u = (u_x, u_rho, psi), psi the angle
  between u's perpendicular part and q's radial direction (over [0, pi], doubled).
- A pair of cells is kept only if, on all of it, q is in R, |u| <= 1, 0 <= x2 < 1 and |q2| > 1. Dropped cells only
  lower the gain.
- Volumes are slice sums of disc areas; the disc lens area is increasing in both radii and decreasing in the
  distance, with interval acos.
  - |P(q)| <= cap(x_q lo) - I0 lo; V(x_q) <= V(x_q hi);
  - |S(q)_{<x2}| <= the slice sum of pi a_max^2 - lens(a_min, b_min, rho_max), up to a grid point >= x2 hi;
  - |P2| >= cap(x2 hi) - I0 - Iq (union bound), with I0 = |B(q2,1) n B(0,1) n {p_1 < 0}| and
    Iq = |B(q2,1) n B(q,1) n {p_1 < 0}| tabulated at grid points where they are largest.

**Second program (two_move/check/tm_cert.c).** Written from this section only: absolute Cartesian coordinates for
q2, adaptive cell splitting, its own G series and interval library. Its write-up is two_move/CHECK.md. With the same
union bound it certifies a larger gain, 0.0048594 (128 / 64 / depth 2). It also certifies 0.0060784 with a sharper
bound on |P2| (CHECK.md, section 3); we do not use that value.

**Results.**

| program | grid | gain >= | beta_3 <= | time |
|---|---|---|---|---|
| two_move_rel.c | 256 256 128 128 64 | 0.0047456897 | 0.6673702974 | 37 min |
| tm_cert.c, union bound | 128 64 2 0 | 0.0048593773 | 0.6672566098 | 4 min |

Float values (not part of the proof): a direct simulation of the two searches gives a gain of 0.0080, and the union
bound limits the certificate to about 0.0057.

## 5. Certified evaluation (interval/d3cert.c)
All arithmetic is interval arithmetic with directed rounding:
- iv.h: rounding mode downward; upper ends by negation; sqrt correctly rounded, upper end widened by one ulp;
  acos through atan with an explicit series remainder (atan(p) for p > 1 via pi/2 - atan(1/p)). In the lens
  routine an undecided case falls back to the bound pi min(a,b)^2 (section 5 below); every other failure flag
  (for example division by an interval containing 0) is combined over all threads and reported in the log.
- ivexp.h: exp(-x) = (exp(-x/2^k))^{2^k} with x/2^k <= 1/256, an alternating Taylor series through the z^7 term (8 terms) with remainder
  z^8/8!, and outward-rounded squaring. Tested against long double expl on 2,000,000 points with 0 failures.

**(L).** Cells [r_0, r_1] of width h = 2^-16 on [0, 5/2]. On a cell, f_1 >= f_1(r_1) (f_1 is decreasing) and
    f_2 >= e^{-omega t_1} + 2 pi t_0 sum_k e^{-t_1 V(u_k)} (u_k^3 - u_{k-1}^3)/3,
with t_i = r_i^3 and u_k = k/1024, since V is increasing. The lower sum h * max(...) is added rounded down.

**(U).** Here U is a positive combination of the terms e^{-t omega/2} e^{-t|R|} and
t e^{-t omega/2} e^{-t (V_R(x_q) + |P(q)|)}. On an r-cell with t in [t_0, t_1], bound t by t_1 and every exponential
by its value at t_0. The q-integral runs over cells in the coordinates (x, rho), rho = distance of q from the
first axis (dq = 2 pi rho drho dx), with cells of side 1/NQ refined in x by 16. The facts used are:
- V_R is increasing, so V_R(x) >= V_R(x_0).
- |P(q)| depends only on (x, rho). It is the integral over s in [x-1, 0] of |D_{a(s)} \ D_{b(s)}|, where D_a and
  D_b are discs of radii a(s) = sqrt(1 - (s-x)^2) and b(s) = sqrt(1 - s^2) whose centres are rho apart.
- |D_a \ D_b| is nondecreasing in a and in rho and nonincreasing in b (in rho because the derivative of the lens
  area with respect to the distance of the centres is minus the length of the common chord). Also a(s) and b(s) are increasing in s on
  [x-1, 0]. So a slice cell [s_i, s_{i+1}] contributes at least (s_{i+1} - s_i) |D_{a(s_i)} \ D_{b(s_{i+1})}|.
- |P| is nonincreasing in x (the range shrinks and a decreases) and nondecreasing in rho. So on a q-cell,
  |P| >= |P(x_1, rho_0)|.
- Moving q by delta changes |P(q)| by at most |B(q,1) \ B(q',1)| = omega - J(delta) <= pi delta, where
  J(d) = pi (4+d)(2-d)^2/12 is the volume of the intersection of two unit balls at distance d and
  J'(d) = -pi (4 - d^2)/4 >= -pi. The program uses the larger of the corner bound and the centre value
  minus pi times the half-diagonal.
- The volume of a cell inside R is at most pi max(0, min(rho_1^2, 1 - x_0^2) - rho_0^2) (x_1 - x_0); cells with
  zero bound are dropped.
- Exponents are rounded down to a grid of 2^-16, which only increases the bound.

The disc-difference area is pi a^2 minus an upper bound for the lens area: the standard formula, with the containment
cases decided by interval comparisons. If a case cannot be decided, the program uses the upper bound pi min(a,b)^2.

## 6. Results
| bound | interval program (interval/, logs *_final.log) | ball checker, written separately (ball/, python-flint) |
|---|---|---|
| (L) lower | >= 0.6384944802 (h = 2^-16, 1024 u-cells) | >= 0.63850425 (closed forms plus acb.integral) |
| (U) upper | <= 0.6721159872 (h = 2^-14, 512 x 512 q-cells, 1024 slices, tail 5.5e-9) | <= 0.67192611 (closed form for |P|, 4096 x 2048 cells) |

The checker was written from sections 1 to 5 of this note only, without reading d3cert.c. It uses different methods:
- it derives |P| in closed form, validated against rigorous slicing at 1000 points;
- it does the r-integral in closed form through Gamma functions;
- it uses a different cell scheme.
Its write-up is ball/CHECK.md; its comments on this note have been applied.

We state the weaker of the two in each direction, rounded outward: 0.6384 <= beta_3 <= 0.6722 from (L) and (U).

The stronger bounds of sections 3b and 4b, each also certified by two separately written programs:

| bound | first program | second program, written from the text only |
|---|---|---|
| (L') lower | >= 0.6418428 (lower2/lower3.c and s2.c) | >= 0.6418441 (lower2/check/l3chk.c and s2chk.c) |
| (U') upper | <= 0.6673703 (two_move/two_move_rel.c) | <= 0.6672566 (two_move/check/tm_cert.c) |

The weaker of the two in each direction, rounded outward:
    **0.6418 <= beta_3 <= 0.6674.**

The best bounds we found in print are much weaker. Formula (16) of [AB1992, section 5.1, p. 127] gives, in every
dimension, Gamma(1/d)/(d c_d^{1/d}) <= beta_d <= 2^{1/d} Gamma(1/d)/(d c_d^{1/d}), with c_d the volume of the unit
ball. At d = 3 this is 0.553960 <= beta_3 <= 0.697946:
- the lower value counts isolated points only;
- the upper value is the half-ball search bound.
[AB1992] also give a series whose truncations are lower bounds, but they evaluate it numerically only for d = 2.
As an illustration only (a Monte Carlo reconstruction, not a value printed in [AB1992]), keeping components of size
at most 3 gives about 0.625 for d = 3 (sim/ab_series.py).

Build: gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -o d3cert d3cert.c -lm. Runs:
`d3cert lower 16 1024` (about 40 s on 2 cores) and `d3cert upper 14 512 1024 16` (about 20 min).
During development, a float cross-check (sim/float_u1.py) caught one bug: x^2 was used for x^3 in V_R. It was fixed
before the logged runs.

## 7. Simulation (not part of the proof)
Three runs of a Poisson process of intensity 1 on a torus of side 60 (about 216,000 points), exact MST from the
24-nearest-neighbour graph: 0.64486, 0.64479, 0.64551 (sim/sim_mst3.py). Float values of the two bounds: 0.6385 and
0.6719 (sim/bounds3.py).

## 8. References
- [Ste1988] J. M. Steele, Growth rates of Euclidean minimal spanning trees with power weighted edges, Ann. Probab. 16
  (1988), 1767-1787.
- [Yuk1998] J. E. Yukich, Probability Theory of Classical Euclidean Optimization Problems, Lecture Notes in Math.
  1675, Springer, Berlin, 1998.
- [Eri2026-109a] L. Eriksson, Two-sided bounds for the planar Euclidean minimum spanning tree constant, AIRR.SCIENCE
  ARR-2026-136SKJ4K1M8V7AMG (22 December 2026).
- [Jai1993] P. Jaillet, Cube versus torus models and the Euclidean minimum spanning tree constant, Ann. Appl. Probab.
  3 (1993), 582-592.
- [AB1992] F. Avram and D. Bertsimas, The minimum spanning tree constant in geometrical probability and under the
  independent model: a unified approach, Ann. Appl. Probab. 2 (1992), 113-130.
- J. Mecke, Stationaere zufaellige Masse auf lokalkompakten Abelschen Gruppen, Z. Wahrscheinlichkeitstheorie verw.
  Gebiete 9 (1967), 36-58.
