# Specification: what the two programs for the triangle term G have to certify

Manan Gupta, 29 December 2026 (version 2). Computer-assisted, not peer reviewed. Nothing in this file is certified;
all numbers called "float" are simulations. Program 2 is written from this file alone.

Credit. The lemma that lets triangles overlap (cycles with different greatest edges) and its use for tours are
due to **L. Eriksson**, "A lower bound for the three-dimensional Euclidean travelling salesman constant",
27 Dec 2026, airr.science ARR-2026-2MP4FCHQE2919B2G (his Lemma 2 and inequality (1); not peer reviewed). Anchored
triangles are due to **T. Coleman** (reference [Col2026-12b] of PROOF.md). The proof of the inequality below is in
PROOF.md (Lemmas A to D and the Theorem of its section 5). This file only fixes WHAT is computed. How a program
bounds it on boxes is free.

## 0. Why this class rule (version 2)

A class rule that is exact with two outer points has the float total 0.6707. It is not used:
1. **This file specifies a rule that is exact with ONE outer point.** With one outer point the credit is a function
   of three shell numbers and eight types, and its law is a closed form in volumes of unions of three balls
   (section 4). With two outer points it is a function of six shell numbers: (K+1)^6 = 85,766,121 level vectors
   for every box in place of (K+1)^3 = 9,261, and the cells of six balls. That is too much computation.
2. **(New in version 2.) The type of a corner counts the outer points within a TABLE radius, not within the side.**
   Version 1 counted the outer points within the longer side R_v at the corner. Then every volume contains balls
   whose radius moves with the triangle, and a first program lost 30 to 57 per cent of the term on boxes of side
   1/320 and 1/160. With the table radius rho_sigma(R_v) all radii are fixed numbers, except the radius of the
   lens; the same boxes lose 5 to 18 per cent. The price in float is 0.00025 (0.67019 -> 0.66994).
   Because of this change **G is certified whole; nothing is taken from the programs for closed triples.**

Section 8 says what else was tried.

## 1. The inequality

Notation. Radii 0 = rho_0 < rho_1 < ... < rho_K. Shell of a distance d: sigma(d) = k if rho_(k-1) < d <= rho_k,
and K + 1 if d > rho_K. Class of a point p of a point set S: the sorted triple of the shells of its three nearest
other points (a missing point counts as shell K + 1). Table f on the classes (s1 <= s2 <= s3) with

    (T1) 0 <= f <= F := max f,        (T2) f(s) <= f(s') if s <= s' in every coordinate.

phi_S(p) = f(class of p in S); w_S(p, q) = (phi_S(p) + phi_S(q) - |pq|)_+ .
Pi = Poisson process of intensity 1 in R^3; o = the origin.

    A = 2 E[ phi_(Pi + o)(o) ],
    P = (1/2) * integral over y in R^3 of E[ w_(Pi + o + y)(o, y) ] dy,
    G = 8 pi^2 * integral over {0 < a < b < c < a + b} of  a b c H(a, b, c)  da db dc,       H as in section 3.

**Theorem (PROOF.md, section 5).** beta_3 >= A - P + G, where beta_3 is the limit of L_n / n^(2/3) for n
independent uniform points in the unit cube (L_n = length of the shortest tour).

There is no error term in the limit. (For a finite set the inequality has one more term, at most 2F for the whole
tour: Lemma C of PROOF.md. It is not part of the number.)

A and P are the first two terms of the bound, with the SAME table. They are computed by the programs in
AP_program1 and AP_program2 with the table of section 2. This file is about G only.
**The closed and anchored terms of the earlier bounds are NOT added to G: they are inside it (PROOF.md section 3).**

The number claimed at the end is  (lower bound of A) - (upper bound of P) + (lower bound of G).

## 2. The frozen table

File table_K20_ov.txt, sha256 135e066f13c7dabf58c3689afdc5aa33a6ba462a4616a87628834348f836b706 .

K = 20, radii in units of 1/20: 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 26 28 (so rho_1 = 0.35,
rho_20 = 1.4). 1771 lines "s1 s2 s3 v" with 1 <= s1 <= s2 <= s3 <= 21 and f(s1, s2, s3) = v / 1000 exactly.
Smallest value 0.158 at (1, 1, 1), largest F = 0.850. (T1) and (T2) hold (checked: no pair of neighbouring classes
against (T2)). The table was fitted in floats; that does not matter, any table with (T1), (T2) gives a bound.

## 3. The triangle term: family, class rule, H

Fix a triangle x, y, z with sides a = |xy| < b = |xz| < c = |yz| (so c < a + b <= 2b). "Outer points" are the
points of Pi.

**Family (lens rule).** Lam = B(y, b) n B(z, b) (open balls). The triangle is in the family exactly if no outer
point lies in Lam. (Then x is the point with the smallest longer arm to the pair y, z, so the longest side yz
determines the triangle: Lemma B.) Nothing else has to be empty. In particular outer points may be nearer to x,
y, z than the sides.

**The three corners.** For v = x, y, z let s_v < R_v be the two sides at v:

    x: s = a, R = b;        y: s = a, R = c;        z: s = b, R = c.

D_v = distance from v to its nearest outer point; t_v = sigma(D_v), a number in 1 .. K+1.
m_v = sigma(R_v). If m_v <= K: N_v = number of outer points at distance <= rho_(m_v) from v (so: the outer points
in the shells 1 .. m_v of v), and the type is tau_v = 1 if N_v <= 1, tau_v = 2 if N_v >= 2.
If m_v = K + 1 (R_v > rho_K): tau_v = 2 always.

**Class rule.**

    cls_v = sorted( sigma(s_v), sigma(R_v), t_v )            if tau_v = 1,
    cls_v = ( min(sigma(s_v), t_v), t_v, t_v )               if tau_v = 2.

Why this is allowed. The true class of v is the three smallest of sigma(s_v), sigma(R_v) and the shells of all
outer points. For tau_v = 1 at most one outer point has a shell <= sigma(R_v), so the three smallest are
sigma(s_v), sigma(R_v), t_v: cls_v is the true class. For tau_v = 2 at least two outer points have shells
t_v = t1 <= t2 <= sigma(R_v) (if m_v = K + 1 this holds in every configuration, because shells stop at K + 1 and
there are always two outer points). Then the true class is sorted(sigma(s_v), t1, t2), and this is at least
(min(sigma(s_v), t1), t1, t1) in every coordinate. This is Lemma D of PROOF.md.

**Credit.** For tau in {1, 2}^3 and t in {1..K+1}^3:

    gt_tau(t; a, b, c) = [ min( f(cls_x) + f(cls_y) - a,  f(cls_x) + f(cls_z) - b,  f(cls_y) + f(cls_z) - c ) ]_+ .

    **H(a, b, c) = E[ 1{no outer point in Lam} * gt_tau(t; a, b, c) ]**,   tau and t those of the configuration.

By (T2) and the last paragraph, gt_tau(t) is at most the true credit g, and it depends only on distances, so the Theorem
applies with gh = gt. gt_tau = 0 if c >= 2F = 1.7, so only triangles with c < 1.7 matter. H >= 0.

Ties (two equal distances, a distance equal to a radius or to a side, a = b, b = c, c = a + b) have probability
or measure zero and do not matter for G. A program must still take every shell on the right side when a cell
of a side ends at a radius: sigma uses "rho_(k-1) < d <= rho_k".

## 4. H as a finite sum (exact)

**Volumes.** For radii r = (r_x, r_y, r_z) >= 0 let

    W(r) = volume of  Lam u B(x, r_x) u B(y, r_y) u B(z, r_z).

If r_y >= b or r_z >= b the lens is inside the balls and W = U3(r_x, r_y, r_z), the volume of the union of the
three balls. For r_y < b and r_z < b, by |(A n B) u U| = |A u U| + |B u U| - |A u B u U|:

    W(r) = U3(r_x, b, r_z) + U3(r_x, r_y, b) - U3(r_x, b, b).

(A ball of radius 0 is empty. So only volumes of unions of three balls about x, y, z are needed.)

For a subset T of {x, y, z} let r^T be r with r_v replaced by max(r_v, rho_(m_v)) for the v in T, and w_T = W(r^T).
So w_0 := W(r) (T empty) and there are eight numbers w_0, w_x, w_y, w_z, w_xy, w_xz, w_yz, w_xyz.
(If m_v = K + 1, the sets T with v in them are not used: see "Law".)

**Cells.** Given that Lam and the three balls B(v, r_v) hold no outer point, the outer points in
A_v = B(v, rho_(m_v)) minus (Lam u the three balls B(., r)) are what decides the types. The seven cells of A_x, A_y, A_z
have the volumes

    q_x  = w_xyz - w_yz,   q_y = w_xyz - w_xz,   q_z = w_xyz - w_xy              (in one A only)
    q_xy = w_xz + w_yz - w_z - w_xyz,   q_xz = w_xy + w_yz - w_y - w_xyz,   q_yz = w_xy + w_xz - w_x - w_xyz   (in two, not the third)
    q_xyz = w_x + w_y + w_z - w_xy - w_xz - w_yz + w_xyz - w_0                  (in all three)

all >= 0, with sum w_xyz - w_0. The numbers n_C of outer points in the cells are independent Poisson variables
with these means, and N_x = n_x + n_xy + n_xz + n_xyz, and so on.

**Law.** S_tau(r) := P( no outer point in Lam, D_v > r_v for v = x, y, z, type tau )
                  = exp(-w_0) * P( type tau ),
where P(type tau) is the probability, for the seven independent Poisson numbers, that N_v <= 1 for the v with
tau_v = 1 and N_v >= 2 for the v with tau_v = 2. In closed form: for a subset T let
pi_T = P(N_v <= 1 for all v in T):

    pi_0 = 1,
    pi_{v} = exp(-(w_v - w_0)) (1 + (w_v - w_0)),
    pi_{v,u} = exp(-(w_vu - w_0)) (1 + (w_vu - w_0) + (w_vu - w_u)(w_vu - w_v)),
    pi_{xyz} = exp(-(w_xyz - w_0)) (1 + (w_xyz - w_0) + q_x q_y + q_x q_z + q_y q_z + q_x q_yz + q_y q_xz + q_z q_xy + q_x q_y q_z),

    P(type tau) = sum over T containing T1(tau) of (-1)^(|T| - |T1(tau)|) pi_T,     T1(tau) = { v : tau_v = 1 },

with pi_T := 0 for every T that contains a corner with m_v = K + 1 (that corner never has type 1).

(Any other exact way to get P(type tau) from the seven means is as good, for example the sum over the patterns
"0, 1, at least 2" in each cell.) The eight S_tau(r) are >= 0 and their sum is exp(-w_0).

**Survival form.** A level vector is l = (l_x, l_y, l_z) in {1..K+1}^3, with radii r(l) = (rho_(l_x - 1),
rho_(l_y - 1), rho_(l_z - 1)), rho_0 = 0. Then {t_v >= l_v for all v} = {D_v > r_v(l) for all v}. With
gt_tau(t) := 0 if some t_v = 0, let d_tau be the third backward difference

    d_tau(l) = sum over e in {0, 1}^3 of (-1)^(e_x + e_y + e_z) gt_tau(l - e).

    **H(a, b, c) = sum over the 8 types tau, sum over the (K+1)^3 level vectors l, of d_tau(l) * S_tau(r(l)).**

(Summation by parts of H = sum_tau sum_t gt_tau(t) P(type tau, shells t). Equivalent forms may be used.)

## 5. The closed triples are inside (nothing to add, nothing to split)

Version 1 split G into the closed part and the rest. With the type radius of version 2 that split is no longer an
identity, so it is dropped: **a program certifies G whole**, and the third term of the bound is this G alone.
The closed and anchored terms of the earlier bounds must NOT be added (PROOF.md section 3).

## 6. Rounding and what may be dropped

- The result of a program is a LOWER bound of G. Every step rounds so that the result can only
  go down: volumes are enclosed from both sides; a term d_tau(l) S_tau with d > 0 takes the lower end of S, with
  d < 0 the upper end; exp, products and sums are rounded outward; the weight a b c is taken from below.
- H >= 0 at every triangle. So a program may drop any part of the domain (boxes cut by
  a = b, b = c, c = a + b; triangles with c >= 1.7, where H = 0 anyway), and may cut a negative box bound to 0.
- A program may replace gt_tau by any function gt* with 0 <= gt* <= gt_tau on a box (for example the value at
  the upper ends of the three sides), because H = sum over (tau, t) of gt_tau(t) times a probability that does
  not depend on gt.
- The table values are exact thousandths; the radii are exact twentieths; pi must be enclosed.
- A program prints the final number in decimal, rounded down, and as a hexadecimal float; it saves progress
  with a head line (program version, sum of the source, sum of the table, parameters) and part sums per group
  of boxes.

## 7. Float sizes and test values (they prove nothing)

Simulation sim/ovl.py (CR=Q1), 1,000,000 points on a torus, test sample not used by the fit, this table: first two
terms 0.66039; lens rule with the TRUE classes 0.67090; with the class rule of section 3 **0.66994**, so G is about
0.0096 in float (sample noise of a total about 0.0003).

Test value of H at one triangle, by two ways that share no formula:

    a = 137/320, b = 201/320, c = 233/320:   H = 0.0096598  (formula of section 4, program O1, mode P)
                                             H = 0.009657 +- 0.000031  (Monte Carlo from section 3, mc_point.py)

More test values: G_program1/tests/TESTS.md.

## 8. What was tried for a larger class rule (floats, 300,000 points, table fitted for true classes)

| class rule | total | needs |
|---|---|---|
| true classes | 0.67042 | (not computable) |
| three smallest of sigma(s), sigma(R), t1, t2, t2 (two nearest outer points, no types) | 0.67025 | six shell numbers |
| exact with two outer points within R, else lower class | about 0.6701 | six shell numbers and types |
| exact with one outer point within R, else lower class (version 1) | 0.66938 | three shell numbers, eight types, radii that move |
| **exact with one outer point within rho_sigma(R), else lower class (this file)** | about 0.6691 | three shell numbers, eight types, fixed radii |
| three smallest of sigma(s), sigma(R), t1, t1, t1 (nearest outer point, no types) | 0.66739 | three shell numbers |

(The sample of 300,000 points lies about 0.0006 below the sample of one million; compare inside the table only.)
