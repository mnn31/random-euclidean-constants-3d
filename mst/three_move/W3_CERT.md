# Rule W3: what the program w3cert proves, and why

Manan Gupta, 26 December 2026. Not peer reviewed.

This text belongs to W3_LEMMA.md (the formula for the gain of the third move) and to the note on the second-order
cells for rule W, whose Lemmas V, S, I and R are used as stated there. It lists every fact the program uses, with
a proof for each fact that is not in those two texts. The program is w3core.h (all bounds), w3prim.h (volumes) and
w3cert.c (the run). Its output is a number g with

    Gain_3 >= g,        hence beta_MST(3) <= 0.6621691 - g      (W3_LEMMA.md, Theorem).

With MOVES = 2 the same code bounds Gain_W of rule W from below; this is used as a test.

## 1. The integral

Coordinates p = (x_q, rho_q, x2, y2, z2, x3, y3, z3) with q = (x_q, rho_q, 0), q2 = (x2, y2, z2), q3 = (x3, y3, z3),
rho_q >= 0, z2 >= 0 (W3_LEMMA.md, section 8):

    Gain_3 = 4 pi Int_Dom rho_q f(p) dp,     f = G(A3) - G(A3 + L3),     G(c) = Int_0^{5/2} r^9 exp(-c r^3) dr.

f >= 0, f decreases in A3 and increases in L3. So a lower bound of f comes from an upper bound of A3 and a lower
bound of L3, and any part of Dom may be left out.

Dom is cut to x_q <= 1, x2 <= 1, x3 <= 1 (for x3 >= 1 the integrand is 0; the other two cuts drop a part). In
terms of nine conditions ("atoms")

    Cq: |q| <= 1;   S20: |q2| <= 1;   S2q: |q2 - q| <= 1;   O2q: x2 > x_q;
    S30: |q3| <= 1; S3q: |q3 - q| <= 1; S32: |q3 - q2| <= 1; O3q: x3 > x_q; O32: x3 > x2

p is in Dom iff Cq and ((S20 and O2q) or (not S20 and S2q)) and (S30 or S3q or S32) and (S30 implies O3q and O32)
and (S3q implies O32), with x_q, x2, x3 >= 0. This is q in F_1, q2 in F_2, q3 in F_3 written out:
F_2 = (B(0)^+ n {p1 > x_q}) u (B(q)^+ minus B(0)) and F_3 = (F_2 n {p1 > x2}) u (B(q2)^+ minus (B(0) u B(q))).

**G.** With t = r^3: G(c) = gamma(e, cT)/(3 c^e), e = 10/3, T = 125/8, and G' = -gamma(e+1, cT)/(3 c^(e+1)),
G'' = gamma(e+2, cT)/(3 c^(e+2)). For c >= 2 (cT >= 31.25) the upper incomplete gamma function is below 1e-10 for
e = 10/3 and below 2.9e-9 for e + 1, so Gamma(e) - 1e-10 <= gamma(e, cT) <= Gamma(e), and G' differs from
-Gamma(e+1)/(3 c^(e+1)) by less than 1e-10. The program uses G only at arguments >= 2 (otherwise the leaf gets 0).

## 2. The volumes

Put C0 = B(0) n {p1 < m1}, C1 = B(q) n {p1 < m2}, C2 = B(q2) n {p1 < x3}, m2 = max(x2, x3), m1 = max(x_q, m2).

**Fact 1.** A3 = |C0 u C1 u C2|.

Proof. A3 = |U_3^-| + |seen_3|. On {p1 < 0} the union is U_3^-, because m1, m2, x3 >= 0. On {p1 >= 0} a point of
B(0) is in seen_3 iff p1 < m1, a point of B(q) minus B(0) iff p1 < m2, a point of B(q2) minus (B(0) u B(q)) iff
p1 < x3 (the layer formula of Lemma C), and x3 <= m2 <= m1, so this is the union. QED

**Fact 2.** With E = |C0| + |C1| + |C2| and

    a1 = |B(0) n B(q) n {p1 <= x_j}| (j = 2 or 3),  a2 = |B(0) n B(q2) n {p1 <= x3}|,  a3 = |B(q) n B(q2) n {p1 <= x3}|,
    T_v = |B(0) n B(q) n B(q2) n {p1 <= x3}|:

    A3 <= E - a1 - a2 - a3 + T_v     and     A3 <= E - (any two of a1, a2, a3).

Proof. |C0 n C1| = |B(0) n B(q) n {p1 < m2}| >= a1 because x_j <= m2. |C0 n C2| = a2 and |C1 n C2| = a3 because
x3 <= m2 <= m1, and |C0 n C1 n C2| = T_v. The first bound is inclusion and exclusion. For the second: the triple
intersection is at most each pair intersection. QED

**Fact 3.** For 0 <= x_q, x2, x3 <= 1:

    E = 2 pi/3 + V(m1) + cap(x_q) + slab(x_q, m2) + cap(x2) + slab(x2, x3),
    cap(x) = pi (1 - x)^2 (2 + x)/3,   V(x) = pi (x - x^3/3),   slab(x, s) = pi [s - ((s - x)^3 + x^3)/3].

Proof. Slices of a unit ball: the ball about a centre with first coordinate x has the slice area pi (1 - (p1 - x)^2).
cap(x) is the part with p1 < 0, V(m) the part of B(0) with 0 <= p1 < m, slab(x, s) the part with 0 <= p1 < s; the
last needs |s - x| <= 1 and x <= 1, which holds. QED

**Fact 4.** L3 >= cap(x3) - u1 - u2 - u3 + t1 + t2, where, with X^- = X n {p1 <= 0},
u1 = |B(0) n B(q3)^-|, u2 = |B(q) n B(q3)^-|, u3 = |B(q2) n B(q3)^-|, t1 = |B(0) n B(q) n B(q3)^-|,
t2 = |B(0) n B(q2) n B(q3)^-|. (W3_LEMMA.md, section 8.)

Two-move mode: c = 2 pi/3 + cap(x_q) + V(max(x_q, x2)) + slab(x_q, x2) - a1 with j = 2, and
L >= cap(x2) - |B(0) n B(q2)^-| - |B(q) n B(q2)^-| + |B(0) n B(q) n B(q2)^-|, as in the note on rule W.

Every volume above is the volume of a section of a convex set that depends affinely on the coordinates. By
Lemma V the cube root phi of each of a1, a2, a3, T_v, u1, u2, u3, t1, t2 is concave in the coordinates, on the
convex set where the volume is positive.

## 3. Bounds of single volumes (w3prim.h)

All are for unit balls or balls with given squared radii, cut by a slab sa <= p1 <= sb.

- **Two balls** (v2_bounds). The slice at p1 = s is a lens of two discs, with a closed form (lens_lo, lens_up, with
  guards where the formula is badly conditioned: then the lens for a larger distance, or 0, below, and the smaller
  disc above). The square root of the
  slice area is concave in s on its support (Brunn and Minkowski), so Lemma I gives both bounds of the integral from
  node values: below, chords between certified nodes; above, lines through two neighbouring nodes continued
  (int_concave). Here a new remark is used: **any run of consecutive nodes with positive lower values may be used
  for the upper rule**, because the rule only uses concavity on the support. The program takes the smallest of the
  results for the full run and for runs shortened by one or two nodes at the ends.
- **Three balls, lower** (v3_lower): slices p1 = s; in a slice, chords p2 = y of the intersection of three discs
  (an interval, exact); the chord length is concave in y, so chords of chords give a lower bound of the slice area,
  and Lemma I with the square root gives the volume.
- **Three balls, upper** (v3_bounds): the same with the two-sided rule in both levels; the slice area is also
  capped by the three lens areas and the volume by the three two-ball volumes.

Tests (w3primtest.c): against float quadrature on 20,000 random centre sets, 0 violations.

## 4. Tables

The lattice has step h/2 (h = cell side): even indices are cell corners, odd ones cell centres.

- JH: lower and upper bounds of phi for two unit balls with centres (a, 0, 0) and (b, d, 0), cut at p1 <= s, for
  a, b, s on the lattice and d^2 a multiple of (h/2)^2. All of a1, a2, a3, u1, u2, u3 at lattice points are of
  this form (the volume depends only on the two first coordinates, the distance of the centres across the first
  axis, and the cut).
- T5, T6: lower bounds of phi for t1 and t2 at cell corners.
- TV: lower and upper bounds of phi for T_v at cell centres.

Entries are computed when first needed and stored as floats rounded outward. An entry is a function of its
indices only, so the order in which threads fill the tables does not change any value.

## 5. Bounds on a cell

Every cell is split into its 2^8 half-cells (boxes of side h/2 with one corner at the centre of the cell). A leaf
is a box inside one half-cell.

**Lemma K (corner fit).** Let phi be concave on a box Q with phi >= v_c > 0 at every corner c, and let
l(p) = tau + m.(p - centre) be a linear function with l(c) <= v_c at every corner. Then phi >= l on Q.

Proof. Q is the convex hull of its corners. Write p = sum lambda_c c. All corners lie in the support of phi (their
values are positive), so Q does, and phi(p) >= sum lambda_c phi(c) >= sum lambda_c l(c) = l(p). QED

The program takes m = mean differences of the corner values and tau = the smallest remainder minus 1e-12; if a
corner value is not certified positive, or tau <= 0, the term gets the bound 0 (for a lower bound) on that box.

- a1, a2, a3: Lemma K on each half-cell in the variables of the term (corner values from JH).
- t1, t2: Lemma K on the whole cell (corner values from T5, T6).
- u1, u2, u3: Lemma S (U) at the centre t0 of the cell with nodes t0 -+ (h/2) e_i:
  phi(t0 + D) <= phi_U(t0) + sum_i s_i D_i, where s_i = (phi_U(t0) - phi_L(t0 - (h/2) e_i))/(h/2) for D_i > 0
  and s_i = (phi_L(t0 + (h/2) e_i) - phi_U(t0))/(h/2) for D_i < 0. On a half-cell all D_i have fixed signs, so
  this is one linear function there. It needs positive lower bounds at all nodes.
- T_v: the same with nodes t0 -+ h e_i (centres of the neighbouring cells).
- If a node of u_j is not certified positive: a constant (Lemma N below).

**Lemma N (monotone bound).** Jg(x_a, x_b, v) = |B((x_a, 0, 0)) n B((x_b, v)) n {p1 <= 0}| (v the offset across
the first axis) does not increase when x_a >= 0 grows, when x_b >= 0 grows, or when |v| grows.

Proof. For x' > x >= 0 and p1 <= 0, |p1 - x'| > |p1 - x|, so the cap B((x', c)) n {p1 <= 0} lies in the cap about
(x, c). This gives the first two claims. For the third: the two caps with v = 0 are convex and symmetric under
every rotation about the first axis. The volume of K n (L + v) is a log-concave function of v (Prekopa and
Leindler), and here it depends only on |v|; a log-concave function that is even on every line through 0 does not
increase along rays from 0. QED

So on a cell u_j <= Jg at the smallest x_a, x_b and the smallest |v| of the cell (v2_bounds, upper value).

**From phi to volumes on a leaf.** Let the leaf have centre p0 and half-widths e, and let phi >= l or phi <= l with
l(p) = tau + m.(p - p0) there.

- (L3) If tau > 0: V >= tau^3 + 3 tau^2 m.(p - p0). (Where l >= 0 by convexity of the cube; where l < 0 the right
  side is < tau^3 - 3 tau^3 < 0.)
- (U3) With r = sum |m_i| e_i and tau >= 0: V <= tau^3 + 3 tau^2 m.(p - p0) + 3 tau r^2 + r^3. (Where V > 0,
  V <= l^3 and |l - tau| <= r. Where V = 0 the right side is >= (tau - r)^3 + 2 r^3 >= 0.) If tau < 0:
  V <= max(tau + r, 0)^3.

**E on a leaf.** Upper bound by tangents plus second-order terms:
cap is convex with cap'' = 2 pi x, so cap(x) <= cap(xc) + cap'(xc)(x - xc) + pi x_max e^2;
V is concave and increasing on [0, 1];
slab(x, s) has the second derivatives -2 pi s, 2 pi (s - x), -2 pi (s - x), so
slab <= tangent plane + pi (2 d e_x e_s + max(x - s, 0) e_s^2) with d = the largest |s - x| on the leaf.
The maxima m1, m2 are replaced by the right coordinate when the order is decided on the leaf; otherwise V and
slab (both increasing in the cut) are taken at the largest possible cut, as functions of the other variable only.
In L the convex cap(x3) is bounded below by its tangent.

Together, on every leaf: A3 <= C + a.(p - p0) and L3 >= Lam + b.(p - p0), with margins 1e-11. For A3 the program
takes the first bound of Fact 2 when the upper bound of T_v at p0 is below the smallest pair term, else the
second bound without the smallest pair term. Both are valid everywhere.

Test (w3test pt): at random points of random leaves the bounds are compared with float values of A3 and L3:
0 violations.

## 6. Leaves inside Dom: Lemma R

A leaf on which all atoms are decided by interval arithmetic (squared distances with ranges of squares; margins
1e-12) so that p is in Dom everywhere gets, by Lemma R, with s = a + b, S1 = sum |s_i| e_i, S2 = sum s_i^2 e_i^2/3
and if Lam > 0, C >= 2, C + Lam - S1 > 2:

    Int_leaf rho f >= vol [ rho_c (G(C) - G(C + Lam) - G''(C + Lam - S1) S2/2) + ((G'(C) - G'(C + Lam)) a_1 - G'(C + Lam) b_1) e_1^2/3 ]

(index 1 = rho_q). Proof as in the note: f >= G(C + a.D) - G(C + Lam + s.D); G is convex, so the first term is
above its tangent; the second is below its tangent plus G''(xi)(s.D)^2/2 with xi >= C + Lam - S1 and G''
decreasing; integrate against rho = rho_c + D_1 over the box, where odd terms vanish.

## 7. Leaves cut by the boundary of Dom

A box on which some atoms are not decided is bisected along its longest edge among the coordinates of the atoms
that matter, up to DEPTH times. A leaf that is still cut gets

    Int_{leaf n Dom} rho f >= f_min rho_min share vol,

f_min = G(C_max) - G(C_max + Lam_min) from the linear bounds over the whole leaf (they hold at every point of the
leaf, in Dom or not), rho_min the smallest rho_q, and share a lower bound of |leaf n Dom|/|leaf| from:

**Lemma M1 (inside a sphere).** Let the atom be |u - w| <= 1 for two of the points (or one point and 0). The set
where it holds is convex in the coordinates. Fix one coordinate t of u. For fixed other coordinates the set of t
in the leaf where the atom holds is an interval of length len. len is concave on the convex set where it is
positive. If len > 0 at all corners of the box of the other coordinates, then the mean of len over the box is at
least the mean of its corner values. (A concave function on a box is above the multilinear interpolation of its
corner values, whose mean is the mean of the corner values.) The corner values are explicit.

**Lemma M2 (outside a sphere, order of two coordinates).** With n = u - w at the centre of the leaf, the half-space
n.(u - w) > |n| lies in |u - w| > 1 (Cauchy and Schwarz). For a half-space kap.p > c the signed length
min(hi_t - T, hi_t - lo_t), T = the solution for coordinate t, is linear or a minimum of two linear functions,
so concave, and is at most the true length; again the mean of the corner values is a lower bound. For an order
atom x_a > x_b the share is the area of a polygon in a rectangle, computed exactly and rounded down.

**Lemma M3 (several atoms).** Membership of p in Dom depends on the undecided atoms only through those that can
change the outcome (found by trying all values; the table cls_init). For every assignment of values to these J
atoms that gives membership, the share of the leaf where all J atoms have these values is at least
sum_j f_j - (J - 1), f_j = the share bound of atom j with its value (Bonferroni). Different assignments are
disjoint sets, so the positive ones add up. J > 4: the leaf gets 0.

Test (w3test meas): share bounds against counted random points, 0 violations.

## 8. The sum

Parts are the triples (k0, k1, k2) of cell indices of (x_q, rho_q, x2); a part is the sum over all cells with
these indices. Half-cells whose largest possible rho f (from the linear bounds) is at most THR are left out,
which only lowers the result. The progress file holds one line per finished part; a run that is started again
continues after the last finished part. The certified value is 4 pi_low (sum of the parts)(1 - 1e-12).

## 9. Arithmetic

Double precision, round to nearest, no fused operations (checked at the start, with the values of sqrt, cbrt, pow,
acos, sin and the gamma constants). Rounding is covered by explicit relative and absolute margins at each step
(1e-11 to 1e-16, far above the rounding errors of the few operations between them); table entries are rounded
outward to floats. This is not interval arithmetic with directed rounding. A second program written from this
text and W3_LEMMA.md alone is the check on the code.

## 10. What is not claimed

- The value is a lower bound of Gain_3 for the cut domain; nothing is claimed about how close it is.
- The share bounds and the tree bound are crude where several surfaces meet; those leaves give little or nothing.
