# beta_MST(3) <= 0.6634078: a better second point in the two-move search (rule W)

Manan Gupta, 25 December 2026. Status: computer-assisted, not peer reviewed. The value is certified by two
separately written programs (section 9); we state the weaker of the two.

"The published note" is ../NOTE.md of this repository (sections 4, 4b and 5); "shipped" means the two-move certificate
of ../two_move_c/ (gain 0.0061942, beta_MST(3) <= 0.6659218), which this folder improves.

**Claim.** beta_3 = beta_MST(3) satisfies

    beta_3 <= 0.6721159872 - Gain_W,        Gain_W = int_R dq int_{W(q)} dq2 [ G(c) - G(c + L) ],          (W)

with R, W(q), c, L, G defined in sections 1 to 5. Any lower bound of the double integral obtained cell by cell
with the bounds of section 7 may be used in place of Gain_W.

The number 0.6721159872 is the certified value of the one-move bound (U) of the published note (its section 4:
Lemma 2, Bound C, tail, and section 5 for the evaluation). The shipped two-move bound is the same statement with
S(q) in place of W(q) and V(x_q) in place of max(V(x_q), V(x2)) in c; its certified gain is 0.0061942.

## 1. Setting (as in the published note)

- Pi_l is a Poisson process of intensity 1 on the torus of side l > 64; r <= 5/2; G_r joins two points at distance
  <= r. beta_3 <= int_0^{5/2} (E K(r)/l^3) dr + tail + o(1), where K(r) is the number of components of G_r.
- Fix a point v of the process and rescale by r about v: threshold 1, intensity t = r^3, v = origin.
- Points are p = (p1, p') with p' in R^2. B(c) is the closed unit ball about c.
- H = B(0) n {p1 < 0}, R = B(0) n {p1 >= 0}. |H| = |R| = 2 pi/3.
- "Empty" means: no point of the process other than v.
- Published Lemma 2 (one-move search). If R is empty, fail. Otherwise q = the point of R other than v with the
  least first coordinate x_q, and P(q) = B(q) n {p1 < 0} minus B(0). If P(q) holds a point, succeed.
  P(H empty and the one-move search fails) = e^{-t 2pi/3} W1(t),
  W1(t) = e^{-t 2pi/3} + t int_R e^{-t V(x_q) - t|P(q)|} dq, with V(x) = |R n {p1 < x}| = pi (x - x^3/3) on [0, 1].
- Published Bound C: a component with fewer than l/(8r) points lies within l/8 of one of its points u, the ball
  B(u, l/4) lifts isometrically to R^3, and the component has a unique point of least first coordinate in the
  lift. For that point H is empty and every search described here fails (section 3). Hence
  E K(r) <= l^3 P(H empty and the search fails) + 8 r l^2.

## 2. Rule W

Used only when H is empty, q exists and P(q) is empty.

- S(q) = B(q) n {p1 >= 0} minus B(0).
- **W(q) = (R n {p1 > x_q}) u S(q).** This is the right half of B(0) u B(q) without the slab {p1 <= x_q} of R, in
  which q is already known to be the only point.
- If W(q) is empty, fail. Otherwise **q2 = the point of W(q) with the least first coordinate x2**
  (q2 is not v and not q, since neither lies in W(q)).
- Probe: **P2 = B(q2) n {p1 < 0} minus (B(0) u B(q))**. If P2 holds a point, succeed; otherwise fail.

The shipped rule is the same with S(q) in place of W(q).

## 3. Lemma W1 (a success is a connection to the left; locality)

If rule W succeeds with w in P2, then w1 < 0 and v is joined to w in G_r:
- if q2 is in R: |q2 - v| <= 1 and |w - q2| <= 1, path v, q2, w;
- if q2 is in S(q): |q - v| <= 1, |q2 - q| <= 1, |w - q2| <= 1, path v, q, q2, w.

So v is not the point of least first coordinate of its component, in the lift of Bound C. Conversely, for the
point of least first coordinate of a small component, H is empty and neither the first nor the second probe can
hold a point. All regions used (H, R, P(q), W(q), P2) lie within distance 3 of v, that is 3r <= 15/2 in the
original scale, and l/8 + 15/2 < l/4 for l > 64. So the lift argument of Bound C applies unchanged, as for the
shipped second move.

## 4. Lemma W2 (disjoint regions)

Let x_q, x2 be the first coordinates of q, q2 and put W(q)_{<x2} = W(q) n {p1 < x2}. The five regions

    H,   R_{<x_q} = R n {p1 < x_q},   P(q),   W(q)_{<x2},   P2

are pairwise disjoint, and none of them contains q or q2.

Proof.
- H, P(q), P2 lie in {p1 < 0}; the other two in {p1 >= 0}.
- P(q) avoids B(0), which contains H. P2 avoids B(0) and B(q), which contain H and P(q).
- R_{<x_q} lies in R n {p1 < x_q}. W(q) is the union of R n {p1 > x_q} and of S(q), and S(q) avoids B(0), which
  contains R. So R_{<x_q} and W(q) are disjoint.
- q lies in R with p1 = x_q: it is not in R_{<x_q}, not in R n {p1 > x_q}, not in S(q). q2 is not in W(q)_{<x2}
  (strict inequality) and not in R_{<x_q} (it lies in W(q)). Both have p1 >= 0. QED

The volume of the fourth region is

    |W(q)_{<x2}| = |S(q)_{<x2}| + |R n {x_q < p1 < x2}| = |S(q)_{<x2}| + ( V(min(x2, 1)) - V(x_q) )_+ ,

where S(q)_{<x2} = S(q) n {p1 < x2}. **The slab of R counts whenever x2 > x_q, also when q2 lies in S(q).**

## 5. Lemma W3 (the probability, and the r-integral)

Let E be the event: H is empty, q exists, P(q) is empty, W(q) holds a point, and P2 holds a point. Then

    P(E) = e^{-t 2pi/3} Gain_W(t),
    Gain_W(t) = t int_R dq  t int_{W(q)} dq2  e^{-t A(q, q2)} ( 1 - e^{-t L(q, q2)} ),
    A = max( V(x_q), V(min(x2, 1)) ) + |P(q)| + |S(q)_{<x2}|,        L = |P2|.

Proof. Apply the Mecke formula for pairs of distinct points to the sum over (q, q2) of the indicator that q is the
point chosen by the first move, q2 the point chosen by rule W, and E holds. For fixed q in R and q2 in W(q) the
indicator, evaluated on the process with q and q2 added, is: the four regions H, R_{<x_q}, P(q), W(q)_{<x2} hold no
point, and P2 holds one. (With q and q2 added, q is still the leftmost point of R because q2 is not in R_{<x_q},
and q2 is the leftmost point of W(q) because q is not in W(q).) The regions are disjoint (Lemma W2), so the
probability is e^{-t(2pi/3 + V(x_q) + |P(q)| + |W(q)_{<x2}|)} (1 - e^{-t|P2|}), and
V(x_q) + (V(min(x2,1)) - V(x_q))_+ = max(V(x_q), V(min(x2,1))). QED

E is contained in {H empty, the one-move search fails}, and on E the point v is not the point of least first
coordinate of its component (Lemma W1). So in Bound C the probability e^{-t 2pi/3} W1(t) may be replaced by
e^{-t 2pi/3} (W1(t) - Gain_W(t)), and

    beta_3 <= (value of (U)) - int_0^{5/2} e^{-r^3 2pi/3} Gain_W(r^3) dr.

All integrands are >= 0, so the r-integral may be done first (Tonelli). With t = r^3,

    int_0^{5/2} e^{-t(2pi/3 + A)} t^2 (1 - e^{-tL}) dr = G(c) - G(c + L),
    G(c) = int_0^{5/2} r^6 e^{-c r^3} dr,        c = 2pi/3 + A.

This gives (W). G is positive, decreasing and convex, so **G(c) - G(c + L) is decreasing in c and increasing in
L**. Hence any upper bound of c and any lower bound of L give a lower bound of the integrand, and any part of
the domain may be dropped.

## 6. The volumes

Slices: for a centre with first coordinate x, the slice {p1 = s} of its ball is a disc of radius
a_x(s) = sqrt(1 - (s - x)^2) (empty if |s - x| >= 1); for B(0) it is b(s) = sqrt(1 - s^2). lens(a, b, d) is the
area of the intersection of two discs of radii a, b with centres at distance d; it is increasing in a and b and
decreasing in d.

By rotation about the p1-axis, q = (x_q, rho_q, 0) with rho_q >= 0, and dq = 2 pi rho_q drho_q dx_q.
q2 = (x2, y2, z2); the integrand is even in z2. rho2 = sqrt(y2^2 + z2^2), d = sqrt((y2 - rho_q)^2 + z2^2).

- V(x) = pi (x - x^3/3) for 0 <= x <= 1; increasing.
- cap(x) = |B(c) n {p1 < 0}| for a centre with first coordinate x in [0, 1]: pi (1 - x)^2 (2 + x)/3; decreasing;
  0 for x >= 1.
- I0(x, rho) = |B(c) n B(0) n {p1 < 0}| = int_{-1}^{0} lens(a_x(s), b(s), rho) ds; decreasing in x >= 0 and in rho.
- |P(q)| = cap(x_q) - I0(x_q, rho_q).
- |S(q)_{<x2}| = int_0^{x2} [ pi a_{x_q}(s)^2 - lens(a_{x_q}(s), b(s), rho_q) ] ds   (b(s) = 0 for s >= 1).
- Iq = |B(q2) n B(q) n {p1 < 0}| = int_{-1}^{0} lens(a_{x2}(s), a_{x_q}(s), d) ds; decreasing in x2, in x_q and
  in d.
- T3 = |B(q2) n B(q) n B(0) n {p1 < 0}| = int_{-1}^{0} area(D2(s) n Dq(s) n D0(s)) ds, with the slice discs
  D0(s) = D((0, 0), b(s)), Dq(s) = D((rho_q, 0), a_{x_q}(s)), D2(s) = D((y2, z2), a_{x2}(s)).

For s < 0 <= x the radius a_x(s) is increasing in s and decreasing in x. This is where x_q >= 0 and x2 >= 0 are
used. Nothing below uses |q2| > 1.

**Lemma 1 (decomposition of L).** For every q in R and every q2 with x2 >= 0:

    |P2| = cap(x2) - I0(x2, rho2) - Iq + T3,     and     0 <= Iq - T3 = |B(q2) n P(q)| <= |P(q)|.

Proof. Inside Z = B(q2) n {p1 < 0}, inclusion and exclusion for B(0) and B(q) give
|Z n (B(0) u B(q))| = I0 + Iq - T3, and |P2| = |Z| - |Z n (B(0) u B(q))|. Also
B(q2) n P(q) = (B(q2) n B(q) n {p1 < 0}) minus B(0), of volume Iq - T3. QED

So, with U for upper bounds and T_lo <= T3:

    (C)     L >= cap_lo - I0_U - min( P_U, Iq_U - T_lo ).

**Lemma 4 (cap - I0 as one monotone function).** For a centre c = (x, .) with x >= 0 at distance rho from the
p1-axis put

    F(x, rho) = |B(c) n {p1 < 0} minus B(0)| = cap(x) - I0(x, rho)
              = int_{-1}^{0} [ pi a_x(s)^2 - lens(a_x(s), b(s), rho) ] ds.

The bracket is the area of the slice disc of B(c) outside the slice disc of B(0). It is increasing in the radius
a of the first disc, decreasing in the radius b of the second, and increasing in rho. Since a_x(s) is decreasing
in x for s < 0 <= x, **F is decreasing in x and increasing in rho.** Hence for x in [xlo, xhi], rho in
[rlo, rhi] and slices [s0, s1] of [-1, 0]:

    F(x, rho) >= sum (s1 - s0) [ pi a^2 - lens(a, b(s1), rlo) ]_+     with a = a_{xhi}(s0),
    F(x, rho) <= sum (s1 - s0) [ pi a^2 - lens(a, b(s0), rhi) ]_+     with a = a_{xlo}(s1).

The same number a is used in both places of a bracket. Rounding, lower sum: a down, b(s1) up, pi a^2 down, lens
up, sum down. Upper sum: a up, b(s0) down, pi a^2 up, lens down, sum up.

Proof. The bracket is the area of D(c', a) minus D(0, b), a set that grows with a, shrinks with b, and whose area
grows with the distance rho of the centres because lens is decreasing in the distance. On a slice,
a_{xhi}(s0) <= a_x(s) <= a_{xlo}(s1) and b(s0) <= b(s) <= b(s1). The bracket is >= 0, so [.]_+ changes nothing in
the upper sum and is allowed in the lower one. QED

Use: |P(q)| = F(x_q, rho_q) and cap(x2) - I0(x2, rho2) = F(x2, rho2). So

    P_U may be the smaller of the old bound and the upper sum of F on the q-cell,
    (C')    L >= max( cap_lo - I0_U,  F_lo ) - min( P_U, Iq_U - T_lo ),

with F_lo the lower sum of F on the cell of q2 (or a table value at a grid point >= x2b and a grid point <= r2a).
Why this is sharper: an error da in the radius changes pi a^2 by 2 pi a da, but the bracket only by (length of the
part of the circle outside B(0)) da. For a second point inside B(0) almost all of the circle is inside, so
cap_lo - I0_U is the difference of two large numbers with unrelated errors and F_lo is not.

Iq_U - T_lo >= Iq - T3 >= 0 always; a program should count a negative value as an error, not clamp it.

**Lemma 2 (T3 on a box).** Take a box x_q in [xa, xb], rho_q in [ra, rb], 0 <= x2 <= x2b,
(y2, z2) in [ya, yb] x [za, zb], and a slice interval [s0, s1] with -1 <= s0 < s1 <= 0. Choose any points (rm, 0)
and (yc, zc). Let eq >= max(rm - ra, rb - rm), e2 >= the largest distance from (yc, zc) to a corner of the
rectangle, and

    b' = sqrt(1 - s0^2),   aq' = sqrt(1 - (s0 - xb)^2) - eq,   a' = sqrt(1 - (s0 - x2b)^2) - e2

(the slice contributes 0 if |s0 - xb| >= 1, |s0 - x2b| >= 1, aq' <= 0 or a' <= 0). Then for every point of the box
and every s in [s0, s1], D0(s) n Dq(s) n D2(s) contains D((0,0), b') n D((rm,0), aq') n D((yc,zc), a').
Hence T3 >= sum over slices of (s1 - s0) area(that intersection).

Proof. b(s) >= b(s0). x_q - s <= xb - s0, so a_{x_q}(s) >= sqrt(1 - (s0 - xb)^2), and the centre (rho_q, 0) is
within eq of (rm, 0), so Dq(s) contains D((rm, 0), aq'). The same for D2(s). QED

**Lemma 3 (area of an intersection of discs from below).** Let E be the intersection of n discs D(c_i, r_i),
c_i = (cy_i, cz_i), and [Y, Y + w] a strip in y. Put d_i = max(|Y - cy_i|, |Y + w - cy_i|). If d_i < r_i for
all i, put w_i = sqrt(r_i^2 - d_i^2), lo = max_i (cz_i - w_i), hi = min_i (cz_i + w_i); then
area(E n strip) >= w max(0, hi - lo). If some d_i >= r_i use 0. Sum over disjoint strips.

Proof. For y in the strip the line {y} meets D(c_i, r_i) in an interval containing [cz_i - w_i, cz_i + w_i].
QED

## 7. Cell bounds, with the direction of every rounding

The domain of (W) is

    D = { (q, q2) : q in R,  x2 >= 0,  and  ( |q2| > 1 and |q2 - q| <= 1 )  or  ( |q2| <= 1 and x2 > x_q ) }.

The first case is q2 in S(q), the second is q2 in R n {p1 > x_q}. **In the second case q2 need not be within
distance 1 of q**: it is joined to v directly. Cut any part of D into cells; on a cell let the coordinates range over
x_q in [xa, xb], rho_q in [ra, rb], x2 in [x2a, x2b], rho2 >= r2a, d >= da.

**Keep a cell only if every point of it lies in D** (up to a set of measure zero):
1. xb^2 + rb^2 <= 1 (q in R);
2. x2a >= 0;
3. one of the following holds on the whole cell:
   (a) |q2| > 1 and |q2 - q| <= 1;
   (b) |q2| <= 1 and x2 >= x_q;
   (c) x2 >= x_q and |q2 - q| <= 1 (such a cell may straddle the sphere |q2| = 1: every point of it is in the first
       or in the second case of D, and both cases have the same integrand and the same bounds below).
A cell with x2b >= 1 has cap_lo = 0 and contributes nothing. Dropped cells only lower the result.

**Upper bound of c** (every term rounded up):
- V_U = V(max(xb, min(x2b, 1))). This is the only change in c against the shipped certificate, which has V(xb).
  For a cell with x2b <= xa it is V(xb) as before.
- P_U >= |P(q)|: cap(xa) rounded up, minus a lower bound of I0(x_q, rho_q): lower Riemann sum over slices
  [s0, s1] of [-1, 0] of lens(a_{xb}(s0), b(s0), rb), every term rounded down (radii rounded down, distance up).
- S_U >= |S(q)_{<x2}|: for slices [s0, s1] covering [0, x2b] (up to a grid point >= x2b), the sum of
  (s1 - s0) [ pi amax^2 - lens(amin, bmin, rb) ], where amax >= a_{x_q}(s) and amin <= a_{x_q}(s) for all s in
  the slice and all x_q in [xa, xb], and bmin = b(s1) (0 beyond 1). amax up, amin and bmin down, lens down, the
  bracket and the sum up; a negative bracket is replaced by 0.
- c_U = 2pi/3 (rounded up) + V_U + P_U + S_U.

**Lower bound of L** by (C):
- cap_lo = cap(x2b), rounded down (0 if x2b >= 1).
- I0_U >= I0(x2, rho2): upper Riemann sum of lens(a_{x2a}(s1), b(s1), r2a) over slices of [-1, 0], rounded up
  (radii up, distance down). A table on a grid may be used at grid points <= x2a and <= r2a.
- Iq_U >= Iq: upper Riemann sum of lens(a_{x2a}(s1), a_{xa}(s1), da), rounded up.
- T_lo by Lemmas 2 and 3 on a box that contains the cell (the box may be larger): eq, e2 and d_i rounded up; radii,
  w_i and hi rounded down; lo rounded up; products and sums rounded down.
- F_lo: Lemma 4, lower sum at (x2b, r2a) or at grid points >= x2b and <= r2a, rounded down.
- L_lo = max(cap_lo - I0_U, F_lo) - min(P_U, Iq_U - T_lo), rounded down. If L_lo <= 0 the cell contributes 0.
- P_U above may be replaced by the smaller of itself and the upper sum of Lemma 4 at (xa, rb).

**Constants.** Divide by 3 and by the number of slices with a rounded division of intervals; do not multiply by
a rounded reciprocal such as 1.0/3.0, whose rounding goes one way only. Mesh numbers that are powers of two make
all cell and slice ends exact.

**The r-integral.** Enclose G on a grid of c (for example by monotone sums over cells of r: G_lo from the smallest
value of r^6 e^{-c r^3} on each r-cell, G_hi from the largest). Use G_lo at a grid point g1 >= c_U and G_hi at a
grid point g2 <= c_U + L_lo; if g2 <= g1 the cell contributes 0. Since G is decreasing,
G(c) - G(c + L) >= G(c_U) - G(c_U + L_lo) >= G_lo(g1) - G_hi(g2).

**The sum.** Gain_W >= sum over kept cells of (lower bound of the measure of the cell) (G_lo(g1) - G_hi(g2)), all
rounded down. The measure is 2 pi rho_q drho_q dx_q times Lebesgue measure for q2; with z2 >= 0 only, doubled.

**What differs from the shipped certificate (and only this):**
1. cells of kinds (b) and (c) are kept (the shipped certificate keeps kind (a) only);
2. V(xb) becomes V(max(xb, min(x2b, 1)));
3. Lemma 4 for P_U and for L_lo. This one is independent of rule W and may be used with the shipped rule.
With kind (a) only, V(xb) in place of V_U and without Lemma 4, a program must return its shipped value. A program in coordinates
relative to q may keep only the part |q2 - q| <= 1 of kind (b); that drops a part of D and is still a valid
lower bound.

## 8. Float values (not part of the proof)

Direct simulation of the searches (sim3.c: 2 seeds, 1e5 samples per r-cell, standard error 0.00004), gain
against the one-move bound:

| rule for the second point | gain |
|---|---|
| leftmost point of S(q) (shipped) | 0.00798 |
| **leftmost point of W(q) (rule W)** | **0.01019** |
| leftmost of S(q); the second point of R only if S(q) is empty | 0.00964 |

## 9. Programs and values

| program | mesh | gain >= | beta_3 <= |
|---|---|---|---|
| program1/tm_certW.c (first-order cells, section 7) | 128/128/2 | **0.0087082454** | **0.6634077418** |
| program2/c2nd.c (second-order cells, proofs in PROOF_D.md) | cell side 1/32 | 0.0098468882 | 0.6622690991 |
| program2/c2nd.c | cell side 3/128 | 0.0099518730 | 0.6621641143 |
| program3/two_move_W.c (first-order cells, relative coordinates) | 256 | 0.0078173448 | 0.6642986424 |

Programs 1 and 2 were written separately, from the text of sections 2 to 7 (program 2: sections 2 to 5 and Lemma 1).
The stated value is the weaker of the two: 0.6721159872 - 0.0087082454 = 0.6634077418.

Program 3 is the shipped first program with the changes of section 7. Its cells are coarser than those of program 1,
so its lower bound of the same integral is smaller; it is kept as a third check and is not used for the stated value.
An early variant of it applied change 2 only to cells with |q2| <= 1, which is wrong (section 4, last line); its
values were discarded.
