# The facts behind c2nd.c: a second-order certificate for the gain with bound (C)

This note states and proves every fact that the program `c2nd.c` uses beyond ../two_move_c/NOTE.md (bound (C)) and
section 4b of ../NOTE.md. Nothing here changes the bound that is certified; it only changes how the five-dimensional
integral is bounded from below on a mesh. The new ingredients are: Lemma V (cube roots of the volumes are concave),
Lemma S (secant bounds for concave functions), Lemma R (a second-order rule for one cell) and Lemma B (the part of
a boundary cell that a box does not cover).

## 0. Setting

Unit balls B(a) in R^3. The first point is q = (x_q, rho_q, 0) with x_q >= 0, rho_q >= 0, x_q^2 + rho_q^2 <= 1.
The second point is q2 = (x2, y2, z2) with 0 <= x2 <= 1, |q2| >= 1, |q2 - q| <= 1; by the reflection z2 -> -z2 we
take z2 >= 0 and double. With dq = 2 pi rho_q drho_q dx_q,

    Gain = 4 pi * Int rho_q f(p) dp,   p = (x_q, rho_q, x2, y2, z2) in the domain Dom,   f = G(c) - G(c + L),

    G(c) = Int_0^{5/2} r^6 exp(-c r^3) dr,
    c = 2 pi/3 + V(x_q) + |P(q)| + |S(q) n {p1 < x2}|,     L = |P2|,

with V(x) = pi (x - x^3/3), P(q) = B(q) n {p1 < 0} \ B(0), S(q) = B(q) n {p1 >= 0} \ B(0) and
P2 = B(q2) n {p1 < 0} \ (B(0) u B(q)). The certified statement is beta_3 <= 0.6721159872 - Gain, so a lower bound
of Gain is what is needed, and since f >= 0 any part of Dom may be left out.

Write cap(x) = pi (1 - x)^2 (2 + x)/3 = pi (2 - 3x + x^3)/3 = |B((x, ., .)) n {p1 < 0}| for 0 <= x <= 1, and

    J0(x, rho)       = |B(0) n B((x, rho, 0)) n {p1 <= 0}|,
    J2(x, rho, x2)   = |B(0) n B((x, rho, 0)) n {0 <= p1 <= x2}|,
    Jq(p)            = |B(q) n B(q2) n {p1 <= 0}|,
    T3(p)            = |B(0) n B(q) n B(q2) n {p1 <= 0}|,
    slab(x_q, x2)    = |B(q) n {0 <= p1 <= x2}| = pi [x2 - ((x2 - x_q)^3 + x_q^3)/3].

The last formula is Int_0^{x2} pi (1 - (s - x_q)^2) ds, valid because |s - x_q| <= 1 on the range.

**Formulas used.** (i) V(x) + cap(x) = 2 pi/3 and |P(q)| = cap(x_q) - J0(q), so 2 pi/3 + V + |P(q)| = 4 pi/3 - J0(q);
|S(q) n {p1 < x2}| = slab - J2. Hence

    c = 4 pi/3 - J0(x_q, rho_q) + slab(x_q, x2) - J2(x_q, rho_q, x2).

(ii) By inclusion and exclusion inside B(q2) n {p1 < 0}, whose volume is cap(x2),

    L = cap(x2) - J0(x2, |(y2, z2)|) - (Jq - T3),      and      0 <= Jq - T3 <= |P(q)| = cap(x_q) - J0(x_q, rho_q),

because Jq - T3 is the volume of B(q2) n B(q) n {p1 < 0} \ B(0), a subset of P(q). So L is bounded below by each of

    (A)  cap(x2) - I0 - (cap(x_q) - J0(q)),     (B0)  cap(x2) - I0 - Jq,     (B)  cap(x2) - I0 - Jq + T3,

where I0 = J0(x2, |(y2, z2)|), and in each of them any upper bound of a subtracted volume and any lower bound of
T3 or J0(q) may be used. This is bound (C) of ../two_move_c/NOTE.md (the minimum of the two subtracted terms).

The script `mc_formula.py` compares (i) and (ii) with volumes counted by random points (section 8).

## 1. Lemma V (concavity)

**Lemma V.** Let K be a convex subset of R^m x R^k, K_t = {p : (t, p) in K} and D = {t : K_t is not empty}.
Then D is convex and t -> |K_t|^(1/k) is concave on D (|.| is k-dimensional volume).

Proof. For t0, t1 in D and 0 <= lam <= 1, convexity of K gives K_{(1-lam) t0 + lam t1} contains
(1 - lam) K_{t0} + lam K_{t1}, which is not empty. The Brunn-Minkowski inequality
|X + Y|^(1/k) >= |X|^(1/k) + |Y|^(1/k) for nonempty compact X, Y finishes the proof. QED

A set {(t, p) : |p - l(t)| <= 1} with l linear is convex, and so is any half-space in (t, p). Therefore each of the
following is the k-th root of the volume of the sections of a convex set, hence concave on the set D where the
section is not empty, and D is convex:

* (V1) J0(x, rho)^(1/3) in (x, rho) in R^2; J0 is even in rho.
* (V2) J2(x, rho, x2)^(1/3) in (x, rho, x2) in R^3 (the half-space p1 <= x2 is linear in (x2, p)); even in rho.
* (V3) Jq^(1/3) and T3^(1/3) in p in R^5; I0^(1/3) = J0(x2, |(y2, z2)|)^(1/3) in (x2, y2, z2) in R^3.
* (V4) Jg(x1, x2, d)^(1/3) in d for fixed x1, x2, where Jg(x1, x2, d) = |B((x1,0,0)) n B((x2,d,0)) n {p1 <= 0}|;
  it is even in d, so it is nonincreasing in |d|. Note J0(x, rho) = Jg(0, x, rho) and Jq = Jg(x_q, x2, |(y2 - rho_q, z2)|).
* (V5) for a convex body in R^3: the square root of the area of the slice {p1 = s} is concave in s on its support,
  and the length of the chord {p1 = s, p2 = y} is concave in y on its support.

All these functions are defined for all real values of the variables (negative x_q, x2, rho_q, z2 included); the
program uses nodes outside the domain, and Lemma V covers them.

**Monotonicity.** For x' >= x >= 0 and p1 <= 0 we have 0 <= x - p1 <= x' - p1, so |p - (x, a, b)| <= |p - (x', a, b)|:
B((x', a, b)) n {p1 <= 0} is contained in B((x, a, b)) n {p1 <= 0}. Hence Jg(x1, x2, d) is nonincreasing in x1 >= 0
and in x2 >= 0 (and in |d| by V4). For x = 0, Jg(0, 0, d) is half of the lens of two unit balls at distance d, that
is pi (2 - d)^2 (4 + d)/24 for 0 <= d <= 2. Also Jg(x1, x2, d) = Jg(x2, x1, d). (Monotonicity in x is not used for
negative x, where it fails.)

## 2. Lemma S (secant bounds)

**Lemma S.** Let phi be concave on a convex set D in R^n, t0 in D, H_i > 0, and t0 - H_i e_i, t0 + H_i e_i in D for
all i. Put s_i^- = (phi(t0) - phi(t0 - H_i e_i))/H_i and s_i^+ = (phi(t0 + H_i e_i) - phi(t0))/H_i. Then

* (U) for every Delta with t0 + Delta in D:
  phi(t0 + Delta) <= phi(t0) + Sum_{Delta_i > 0} s_i^- Delta_i + Sum_{Delta_i < 0} s_i^+ Delta_i;
* (L) if Sum_i |Delta_i|/H_i <= 1 then t0 + Delta in D and
  phi(t0 + Delta) >= phi(t0) + Sum_{Delta_i > 0} s_i^+ Delta_i + Sum_{Delta_i < 0} s_i^- Delta_i.

Proof. Let sg_i be the sign of Delta_i and l_i = |Delta_i|/H_i.
(L) t0 + Delta = (1 - Sum l_i) t0 + Sum l_i (t0 + sg_i H_i e_i) is a convex combination of points of D, so
phi(t0 + Delta) >= phi(t0) + Sum l_i (phi(t0 + sg_i H_i e_i) - phi(t0)), which is the claim.
(U) With mu = 1/(1 + Sum l_i): t0 = mu (t0 + Delta) + Sum mu l_i (t0 - sg_i H_i e_i), a convex combination, so
phi(t0) >= mu phi(t0 + Delta) + Sum mu l_i phi(t0 - sg_i H_i e_i), that is
phi(t0 + Delta) <= phi(t0) + Sum l_i (phi(t0) - phi(t0 - sg_i H_i e_i)), which is the claim. QED

**With bounds of the node values.** The right side of (U) equals (1 + Sum l_i) phi(t0) - Sum l_i phi(t0 - sg_i H_i e_i):
it only grows if phi(t0) is replaced by an upper bound and the other values by lower bounds. The right side of (L)
is a convex combination of node values: it only decreases if all of them are replaced by lower bounds. A positive
lower bound of phi at a node proves that the node is in D.

**Linear form.** With numbers a_i >= b_i standing for the two slopes, a_i Delta_i for Delta_i > 0 and b_i Delta_i for
Delta_i < 0 is m_i Delta_i + w_i |Delta_i| with m_i = (a_i + b_i)/2, w_i = (a_i - b_i)/2 >= 0. So on a cell
|Delta_i| <= eta_i:

    (U)  phi(t0 + Delta) <= tau_U + m . Delta,   tau_U = (upper bound of phi(t0)) + Sum w_i eta_i,
    (L)  phi(t0 + Delta) >= tau_L + m . Delta,   tau_L = (lower bound of phi(t0)) - Sum |w_i| eta_i,

where in (L) the slopes are formed from lower bounds only (then a_i >= b_i can fail, and |w_i| is used, which only
weakens the bound) and Sum eta_i/H_i <= 1.

**Cubes.** Let V = phi^3 on D and V = 0 outside D (this is the volume when phi is one of V1 to V4), r = Sum |m_i| eta_i.

* (U3) If tau_U >= 0 then V(t0 + Delta) <= tau_U^3 + 3 tau_U^2 (m . Delta) + 3 tau_U r^2 + r^3 on the cell.
  Proof: put x = m . Delta, |x| <= r, u = tau_U + x. In D, 0 <= phi <= u and V <= u^3 = tau_U^3 + 3 tau_U^2 x +
  3 tau_U x^2 + x^3 <= the right side. Outside D, V = 0, and the right side is at least
  tau_U^3 - 3 tau_U^2 r + 3 tau_U r^2 + r^3 = (tau_U - r)^3 + 2 r^3 >= 0 (if tau_U < r use (tau_U - r)^3 >= -r^3).
* (L3) If tau_L > 0 then V(t0 + Delta) >= tau_L^3 + 3 tau_L^2 (m . Delta) on the cell.
  Proof: phi >= u = tau_L + x. If u >= 0, V >= u^3 >= tau_L^3 + 3 tau_L^2 x (tangent of the convex function u^3 on
  u >= 0). If u < 0 then x < -tau_L and the right side is below -2 tau_L^3 < 0 <= V.

The program uses: (U3) for Jq (5 variables, H = h) and I0 (3 variables, H = h); (L3) for T3 (5 variables, H = 3h,
Sum eta_i/H_i = 5/6), J2 (3 variables, H = 2h, sum 3/4) and J0(q) (2 variables, H = h, sum 1). Here h is the cell
side and eta_i = h/2. The cell side is m/2^k, so nodes, cell edges and half-widths are exact binary numbers.
If a needed node is not certified to be in D the program uses a first-order bound instead (section 5) or, for T3,
drops branch (B) for that cell.

## 3. Tables of Jg (interval arithmetic)

**Slice areas.** The slice {p1 = s} of B((x1,0,0)) n B((x2,d,0)) is the intersection of two discs of radii
sqrt(1 - (s - x1)^2), sqrt(1 - (s - x2)^2) with centres d apart. The program encloses its area A(s) by the usual lens
formula in interval arithmetic, with the cases "disjoint" and "one inside the other" treated separately and the
hull taken when the interval input does not decide the case. The area is increasing in each radius.

**Lemma I (integral of a slice area).** Let g = sqrt(A) be concave on its support (V5), let s_0 < ... < s_M be points
with A(s_j) > 0, inside [sa, sb]. Then

* lower: Int_{s_j}^{s_{j+1}} A >= (s_{j+1} - s_j)(g_j^2 + g_j g_{j+1} + g_{j+1}^2)/3 (g is above its chord, and this is
  the integral of the square of the chord); lower bounds of g_j may be used;
* upper: on [s_j, s_{j+1}], g <= the line through (s_{j-1}, g_{j-1}), (s_j, g_j) continued to the right, and g <= the
  line through (s_{j+1}, g_{j+1}), (s_{j+2}, g_{j+2}) continued to the left (concavity); on [sa, s_0] only the second
  kind of line (through nodes 0, 1) is available, on [s_M, sb] only the first; where a line is negative, A = 0
  (the point is outside the support, since g >= 0 on the support). The program integrates the square of the
  piecewise linear upper bound exactly: a linear piece from value u0 to u1 over a length len contributes
  len (u0^2 + u0 u1 + u1^2)/3, and if u1 < 0 at most len u0^2/3. Slopes that must be upper bounds are formed from
  (upper bound of the right value) - (lower bound of the left value), slopes that must be lower bounds the other
  way, and lengths are rounded in the direction that makes the bound larger.
* in addition a first-order upper bound (96 pieces, the largest radii on each piece) is computed and the smaller of
  the two upper bounds is used; if the nodes cannot be certified the lower bound is 0.

The nodes are clustered near an end of the support where A vanishes (found by bisection; this placement is not
part of the proof).

The tables hold enclosures of Jg(0, x, d)^(1/3) and Jg(x1, x2, d)^(1/3) for x, x1, x2 = (i + 1/2) h, i >= -K, and
d = k h/DSUB, and lower bounds of J2(x, rho, x2)^(1/3) at the nodes (sums of Lemma I lower bounds over
[0, x2]; for x2 > 1 the value at x2 = 1 is used, which is equal). Cube roots are checked by cubing.

**Lemma D (interpolation in d).** Let psi(d) = Jg(x1, x2, d)^(1/3) (V4: concave on its support, even, nonincreasing in
|d|), nodes d_k = k dl, and d_k <= d <= d_{k+1}.
* lower: if psi(d_k), psi(d_{k+1}) > 0 are certified, psi(d) >= the chord value; otherwise the bound 0 is used
  (and then the caller treats the point as not certified);
* upper: psi(d) <= psi(d_k); psi(d) <= psi(d_k) + slope(k-1, k)(d - d_k) if k >= 1 and node k-1 is certified in the
  support; psi(d) <= psi(d_{k+1}) - slope(k+1, k+2)(d_{k+1} - d) if node k+2 is certified in the support. The minimum
  is used; if it is negative the point is outside the support and the value is 0.

## 4. Lemma T (lower bound of T3 at a node)

T3 is the volume of the convex body W = B(0) n B(q) n B(q2) n {p1 <= 0}. For a point (s, y) the chord of W in the
third coordinate has length

    ch(s, y) = min(w0, wq, z2 + w2) - max(-min(w0, wq), z2 - w2),
    w0 = sqrt(1 - s^2 - y^2), wq = sqrt(1 - (s - x_q)^2 - (y - rho_q)^2), w2 = sqrt(1 - (s - x2)^2 - (y - y2)^2),

when the three radicands are positive and the value is positive. ch is increasing in w0, wq, w2, so lower bounds
of the three square roots give a lower bound of ch.

By (V5), y -> ch(s, y) is concave on its support, so for nodes y_0 < y_1 < ... the sum of the trapezoids
(y_{k+1} - y_k)(ch_k + ch_{k+1})/2 over those k with ch_k, ch_{k+1} > 0 is a lower bound of the slice area A(s).
By (V5) again sqrt(A) is concave in s, so the lower rule of Lemma I applies to nodes s_j <= 0 with A(s_j) > 0.
Where the nodes are placed (the program guesses the supports in floating point) does not matter for validity.
This code runs in plain double precision with explicit margins: each radicand is lowered by 4e-14 (its rounding
error is below 1e-14 because all coordinates are below 4 in absolute value), every product by a relative 4e-16,
and the total by a relative 1e-13; the stored single precision cube root is the cube root of (1 - 1e-6) T.

## 5. Elementary pieces

* cap is convex on x >= 0 (cap'' = 2 pi x). Lower bound: the tangent at the node. Upper bound: tangent plus
  pi x_max eta^2 (half of the largest second derivative times eta^2).
* slab(x_q, x2): first derivatives pi [(x2 - x_q)^2 - x_q^2] and pi [1 - (x2 - x_q)^2]; second derivatives
  -2 pi x2 (in x_q twice), 2 pi (x2 - x_q) (mixed), -2 pi (x2 - x_q) (in x2 twice). So on a cell
  slab <= tangent + pi [2 max|x2 - x_q| eta_1 eta_3 + max(0, x_q - x2) eta_3^2] (the first second derivative is <= 0
  since x2 >= 0).
* J2 for small x2 (also used when (L3) is not available or is weaker at the node): for 0 <= s <= x2 + eta the slice
  of B(0) n B(q) has area at least A_min, the lens area for the radii sqrt(1 - (x2 + eta)^2) and
  sqrt(1 - dm^2), dm = max(x_q + eta, x2 + eta - (x_q - eta)), at distance rho_q + eta. Hence J2 >= A_min x2 on the
  cell, which is linear in x2.
* First-order bounds (used only when a secant node is not certified): by the monotonicity of section 1,
  J0(q) >= J0 at the node (i + 1, j + 1) (larger x, larger rho);
  I0 <= J0(x', dmin) with x' the node below the cell if that node is >= 0, and x' = 0 (half lens) for the first layer;
  Jq <= Jg(x1', x2', dmin) with x1', x2' the nodes below the cell if they are >= 0, and 0 otherwise (table of
  Jg(0, x, d), or the half lens when both are 0); dmin is a lower bound of the distance on the cell.

Assembling: on a cell with centre p0 the program has numbers and vectors with

    c(p) <= C + a . (p - p0),     L(p) >= Lam_k + b_k . (p - p0)   for k = A, B0 and (when T3 has a bound) B.

## 6. Lemma R (the cell rule)

G is positive, G' < 0, G'' > 0, G''' < 0 (differentiate under the integral). Put Phi(c, L) = G(c) - G(c + L).
For L >= 0: Phi is nonincreasing in c (G' is increasing) and for every L it is increasing in L.

**Lemma R.** Let Box = Prod [lo_i, hi_i] in R^5 be contained in Dom, with centre pc, widths w_i, rho = p_2 >= 0 on it.
Suppose c(p) <= chat(p) = C + a . (p - pc) and L(p) >= Lhat(p) = Lam + b . (p - pc) on Box, and
m = C + Lam - Sum |a_i + b_i| w_i/2 > 0. Then

    Int_Box rho f dp >= vol(Box) [ rho_c ( Phi(C, Lam) - (1/2) G''(m) Sum_i (a_i + b_i)^2 w_i^2/12 )
                                  + ( Phi_c(C, Lam) a_2 + Phi_L(C, Lam) b_2 ) w_2^2/12 ],

where rho_c is the second coordinate of pc, Phi_c = G'(C) - G'(C + Lam), Phi_L = -G'(C + Lam).

Proof. On Box, L >= 0 (a volume), so f = Phi(c, L) >= Phi(chat, L) >= Phi(chat, Lhat) = g(p); the first step uses
c <= chat and L >= 0, the second L >= Lhat. g is a smooth function of the two linear forms. Along a direction
delta, with u = a . delta and v = b . delta, the second derivative of g is

    G''(chat) u^2 - G''(chat + Lhat)(u + v)^2 >= -G''(chat + Lhat)(u + v)^2 >= -G''(m)(u + v)^2,

since G'' > 0, G'' is decreasing and chat + Lhat >= m on Box. Taylor's formula along the segment from pc gives

    g(pc + delta) >= g(pc) + grad g(pc) . delta - (1/2) G''(m) ((a + b) . delta)^2.

Multiply by rho = rho_c + delta_2 >= 0 and integrate over the box (symmetric in delta): odd terms vanish,
Int delta_i delta_j = 0 for i != j, Int delta_i^2 = vol w_i^2/12, Int delta_2 ((a + b) . delta)^2 = 0. What remains is
the claim, with the second component of grad g(pc) equal to Phi_c a_2 + Phi_L b_2. QED

The rule is applied with the branch k whose centre value is largest; any branch is valid. If the bracket is
negative the box contributes 0 (f >= 0).

**G.** With t = c r^3: G(c) = gamma(7/3, cT)/(3 c^(7/3)), G'(c) = -gamma(10/3, cT)/(3 c^(10/3)),
G''(c) = gamma(13/3, cT)/(3 c^(13/3)), T = 125/8, gamma the lower incomplete gamma function. For c >= 2,
cT >= 31.25 and Gamma(a) - tau_a <= gamma(a, cT) <= Gamma(a) with tau_{7/3} = 3e-12, tau_{10/3} = 1e-10
(Gamma(a, x) <= x^(a-1) e^(-x) x/(x - a + 1) for x > a - 1: at x = 31.25 this is 2.8e-12 and 8.9e-11, and it
decreases in x). Gamma(7/3) = 1.190639348758998..., Gamma(10/3) = 2.778158480437664..., Gamma(13/3) =
9.260528268125547... are entered as enclosures. The program requires C >= 2 and m > 2 (the true c is at least
2 pi/3 > 2).

## 7. Lemma B (boundary cells)

A cell [four-dimensional box Q in (x_q, rho_q, x2, y2)] x [zl, zh] is cut as follows. If Q is not inside
{x_q^2 + rho_q^2 <= 1, 0 <= x2 <= 1} it is split into 16 or, at the last level, dropped. Otherwise, for p in Q the
allowed third coordinates are

    max(zl, zA(p)) <= z2 <= min(zh, zB(p)),
    zA = sqrt(max(0, 1 - x2^2 - y2^2)),      zB = sqrt(1 - (x2 - x_q)^2 - (y2 - rho_q)^2)   (no z2 if the radicand is < 0).

**Core.** With z0 = max(zl, max_Q zA) and z1 = min(zh, min_Q zB) (the extremes over Q are taken at explicit corners
or at 0, with outward rounding), Q x [z0, z1] is inside Dom and Lemma R is applied to it. If it is the whole
cell, done. Otherwise Q is split into 16 and the same is done for each part, down to a fixed depth. (At the
last level the program splits a little further in two cases: a box Q cut by the circle x_q^2 + rho_q^2 = 1 is
split in (x_q, rho_q) only, and a box with a corner where zB is not real is split into 16 once more. How boxes
are split does not matter for validity: the pieces are disjoint and each piece is treated as described here.)

**Left-out part at the last level.** Let E = {(p, z2) : p in Q, max(zl, zA) <= z2 <= min(zh, zB)} be the part of the
leaf inside Dom, and Core = Q x [z0, z1] (possibly empty), Core inside E. Then

    Int_E rho f >= [Lemma R on Core] + fmin ( Int_Q rho ell(p) dp - rho_c vol(Q) (z1 - z0)^+ ),

where ell(p) = (min(zh, zB) - max(zl, zA))^+ is the length of the allowed range and fmin is a lower bound of f on
the whole leaf: fmin = Phi(Cmax, Lmin) with Cmax = C + Sum |a_i| w_i/2 and Lmin = max_k (Lam_k - Sum |b_{k,i}| w_i/2),
used only if Lmin > 0 (centre values taken at the centre of Q x [zl, zh]). This is just f >= fmin >= 0 on E \ Core
and Int_{E \ Core} rho = Int_Q rho ell - Int_Core rho.

**Lemma B.** Suppose all 16 corners of Q have 1 - (x2 - x_q)^2 - (y2 - rho_q)^2 >= 0. Let n = (n1, n2, n3) be any
vector with n3 > 0. Then

    Int_Q rho ell dp >= vol(Q) [ W_lo (Bbar_lo - Abar) + W_hi (Bbar_hi - Abar) ],

where W_lo = rho_lo/3 + rho_hi/6, W_hi = rho_lo/6 + rho_hi/3, Bbar_lo (Bbar_hi) is the mean of min(zh, zB) over the 8
corners of Q with rho_q = rho_lo (rho_hi), and Abar is the mean over the 4 corners of the (x2, y2) rectangle of
max(zl, (|n| - n1 x2 - n2 y2)/n3).

Proof. (a) The set {p : 1 - (x2 - x_q)^2 - (y2 - rho_q)^2 >= 0} is convex and contains the corners, so it contains Q,
and zB is concave on Q (square root of a nonnegative concave function); so is min(zh, zB). A concave function on a
box is at least the multilinear interpolant of its corner values (apply the chord inequality one coordinate at a
time). (b) For every point of the unit ball, n . (x2, y2, z) <= |n|, so zA <= (|n| - n1 x2 - n2 y2)/n3 where
x2^2 + y2^2 <= 1; where x2^2 + y2^2 > 1, zA = 0 <= zl. Hence max(zl, zA) <= max(zl, (|n| - n1 x2 - n2 y2)/n3), a convex
function, which is at most the multilinear interpolant of its corner values. (c) So ell >= min(zh, zB) -
max(zl, zA) >= M(p), a multilinear function whose corner values are the differences of the corner values in (a)
and (b). (d) For multilinear M and rho = rho_lo + t (rho_hi - rho_lo):
Int_Q rho M = vol(Q) Int_0^1 rho(t) [(1 - t) Mbar_lo + t Mbar_hi] dt = vol(Q) [W_lo Mbar_lo + W_hi Mbar_hi], with
Mbar the means over the corners at the two values of rho_q. Since rho >= 0 and ell >= M, the claim follows. QED

The program takes n = (cx, cy, sqrt(1 - cx^2 - cy^2)) at the centre (cx, cy) of the rectangle (third component
0.05 when the radicand is below 0.0025). If a corner fails the hypothesis, or the bracket is not positive, the
left-out part contributes 0.

## 8. What the program adds up, and its tests

Sum over all cells of the mesh and all leaves: [Lemma R on Core] + [left-out part], times 4 pi (rounded down).
Cells are skipped by a floating-point test when they cannot meet Dom (skipping is always allowed), each cell's
linear bounds are valid on the whole cell whether or not it is inside Dom, and every box given to Lemma R is
certified to lie in Dom with outward rounding.

Rounding. Tables, G and the constants use interval arithmetic (each operation moved one ulp outward). The
assembly of the linear bounds and the cell rule use doubles with explicit absolute margins (1e-13 on each
volume bound, 1e-12 on C and Lam at a box centre) and relative margins on products; the sizes involved are
below 10, so each margin exceeds the accumulated rounding error of the few operations it covers. The single
precision copies (I0 bounds, T3 nodes) are rounded in the safe direction with a margin of 1e-6.

Tests (all in the program, see CHECK.md):
* pointwise: at random points of random cells the linear bounds of c and of L (three branches) are compared with
  values from an independent floating-point quadrature of the definitions in section 0;
* cell rule: Lemma R against 5-point Gauss-Legendre quadrature in each of the five variables of
  rho Phi(chat, Lhat) for random data;
* domain: random points and corners of the boxes given to Lemma R are tested for membership in Dom; the left-out
  weight of Lemma B is compared with a direct evaluation; fmin is compared with f at random points;
* formulas: `mc_formula.py` compares (i), (ii) of section 0 with Monte Carlo volumes of the sets in the definitions;
* deliberate errors: 14 numbered errors (env MUT) each must be reported by the matching test.

## 9. Rule W (NOTE.md)

With `RULE=W` the program bounds Gain_W of NOTE.md from below with the same lemmas. What changes:

**Domain.** D_W = {q in R, 0 <= x2 <= 1, and (|q2| >= 1 and |q2 - q| <= 1) or (|q2| <= 1 and x2 > x_q)}, z2 >= 0 doubled.

**Integrand.** c_W = c + E with E = max(0, V(x2) - V(x_q)), V(x) = pi (x - x^3/3) (NOTE.md, Lemma W3; x2 <= 1 on
every box that is used). L is given by the same formula (ii) of section 0 for every q2 with x2 >= 0 (NOTE.md,
Lemma 1), and 0 <= Jq - T3 <= |P(q)| still holds, so the branches (A), (B0), (B) are unchanged. The volumes J0, J2,
Jq, T3 are the same functions as before (Lemma V does not depend on the domain); the table of Jg goes up to
distance 2. In particular c_W and L are single formulas on a box that crosses the sphere |q2| = 1, and Lemma R
applies to such a box.

**Bound of E on a cell.** V'' = -2 pi x <= 0 on x >= 0. So V(x2) <= tangent at the node, and
-V(x_q) <= -(tangent at the node) + pi x_max eta^2. Their sum is a linear form u(p) >= V(x2) - V(x_q) on the cell.
* On a box with x2 >= x_q everywhere: E = V(x2) - V(x_q) <= u.
* On a box with x2 <= x_q everywhere: E = 0.
* On any box of the cell: E <= max(0, u) <= lam (u - umin), lam = umax/(umax - umin), where [umin, umax] contains
  the range of u on the cell and umin < 0 < umax (the chord of the convex function max(0, .); any larger lam is
  also valid).
Cells with x2-index above (below) the x_q-index are of the first (second) kind as a whole. For a cell with equal
indices the program chooses among the three forms for each box by the position of the box.

**Boxes.** Let Q be a 4-D box with q in R and 0 <= x2 <= 1 on it.
* x2 >= x_q on Q ("right"). For p in Q the allowed z2 are 0 <= z2 <= max(zA(p), zB(p)), where zB counts only when it
  is real: the points with z2 <= zA are in R to the right of q (the set x2 = x_q has measure zero), the points with
  zA <= z2 <= zB are in S(q). Core: Q x [zl, min(zh, max(min_Q zA, min_Q zB))]. It lies in D_W: if z2 <= min_Q zB then
  either z2 <= zA(p) or (|q2| > 1 and |q2 - q| <= 1).
  Left-out part: the allowed length is at least min(zh, zA) - zl and at least min(zh, zB) - zl. If the four corners
  of the (x2, y2) rectangle are in the closed unit disc, zA is concave on it and
  Int_Q rho ell >= vol(Q) rho_c (mean over the 4 corners of min(zh, zA) - zl); if the 16 corners have zB real,
  Int_Q rho ell >= vol(Q) (W_lo Bbar_lo + W_hi Bbar_hi - rho_c zl) as in Lemma B. The larger one is used.
* x2 <= x_q on Q: exactly as in section 7.
* Neither: the box is split further in (x_q, x2) a fixed number of times, and what still crosses x2 = x_q is
  treated as in section 7, that is, only its part in S(q) is used (valid for every point of the box) with the
  chord form of E.

