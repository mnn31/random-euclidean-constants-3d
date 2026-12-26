# The union of three balls does not shrink when the centres move apart: a proof

Manan Gupta, 26 December 2026. Not peer reviewed.

**What this file is for.** NOTE_LOW.md (section "Bounds of U in a box") uses one outside result: the volume of
the union of three balls in R^3 does not decrease when the three distances between the centres grow, the radii
fixed. The statement is known [Cs1998]. This file proves it from first principles, with
all degenerate cases. Nothing is quoted except calculus (differentiation under the integral, the divergence
theorem on a ball, dominated convergence). The statement is known; no novelty is claimed for it. We do not
know whether the form of the argument used here (a smoothed minimum in place of the walls of the Voronoi cells)
is in the literature.

## 0. Statement

B(p, r) is the closed ball of centre p and radius r >= 0 in R^3 (for r = 0 a point). Open balls give the same
volumes.

**Theorem.** Let r_1, r_2, r_3 >= 0, and let p_1, p_2, p_3 and q_1, q_2, q_3 be points of R^3 with

    |q_i - q_j| >= |p_i - p_j|      for all i < j.

Then

    Vol( B(q_1, r_1) u B(q_2, r_2) u B(q_3, r_3) )  >=  Vol( B(p_1, r_1) u B(p_2, r_2) u B(p_3, r_3) ).

No further condition: the centres may be equal, the triangles may be flat, a ball may lie inside another, and
the union may be disconnected.

**The form used in NOTE_LOW.md.** The volume depends only on the three distances (Lemma 3 below). So
U(a, b, c), the volume for the sides a = |p_2 - p_3|, b = |p_1 - p_3|, c = |p_1 - p_2|, is a function on the
set of triples (a, b, c) >= 0 that satisfy the three triangle inequalities (every such triple is the triple of
sides of three points, see the proof of Lemma 2), and the theorem says: if (a, b, c)
and (a', b', c') are two such triples with a <= a', b <= b', c <= c', then U(a, b, c) <= U(a', b', c'). A
triple that violates a triangle inequality is not a configuration, and the theorem says nothing about it.

## 1. Notation, and a smoothed minimum

Lemma 1 is not harder for N balls in R^n, so sections 1 and 2 are written for N >= 1 points P_1, ..., P_N of
R^n with radii r_i >= 0. Put

    pow_i(x) = |x - P_i|^2 - r_i^2,        m(x) = min_i pow_i(x).

x lies in the union of the balls B(P_i, r_i) exactly if m(x) <= 0. For beta > 0 put

    S(x) = sum_i exp(-beta pow_i(x)),    m_beta(x) = -(1/beta) log S(x),    lam_i(x) = exp(-beta pow_i(x)) / S(x).

So lam_i > 0 and sum_i lam_i = 1. Put c(x) = sum_i lam_i(x) P_i. All of these are smooth in x. Facts:

- (1.1) m - (log N)/beta <= m_beta <= m.
  (exp(-beta m) <= S <= N exp(-beta m).)
- (1.2) grad m_beta = sum_i lam_i grad pow_i = 2 (x - c(x)).
- (1.3) grad lam_i = 2 beta lam_i (P_i - c(x)).
  (grad log lam_i = -beta grad pow_i - grad log S = -beta grad pow_i + beta grad m_beta
  = -2 beta (x - P_i) + 2 beta (x - c).)
- (1.4) If |P_i| <= R for all i and r_i <= r for all i, then pow_i(x) >= |x|^2/2 - R^2 - r^2, so
  m_beta(x) >= |x|^2/2 - R^2 - r^2 - (log N)/beta.
  (|x - P_i|^2 >= (|x| - R)^2 on |x| >= R, and (|x| - R)^2 - |x|^2/2 + R^2 = (|x|/sqrt2 - sqrt2 R)^2 >= 0; for
  |x| < R the right side |x|^2/2 - R^2 is negative and |x - P_i|^2 >= 0.)

**The functions phi_k.** For k > 0 let

    phi_k(s) = 1  for s <= 0,        phi_k(s) = (1 + k s) exp(-k s)  for s > 0.

- (a) phi_k is continuously differentiable, with phi_k' = 0 on s <= 0 and phi_k'(s) = -k^2 s exp(-k s) on s > 0.
  So 0 < phi_k <= 1 and phi_k does not increase.
- (b) -k phi_k <= phi_k' <= 0.      (For s > 0: k^2 s <= k (1 + k s).)
- (c) For fixed s, phi_k(s) does not increase in k, and phi_k(s) -> 1 for s <= 0, -> 0 for s > 0, as k -> infinity.
  (d/dk of (1 + k s) exp(-k s) is -k s^2 exp(-k s) <= 0.)
- (d) For every constant C, the function (1 + |x|) phi_k(|x|^2/2 - C) is integrable over R^n.
  (It is continuous, and for |x|^2 > 2 C it is a polynomial in |x| times exp(-k |x|^2/2 + k C).)

## 2. Lemma 1: the derivative along a motion

**Lemma 1.** Let J be an open interval, P_1, ..., P_N : J -> R^n continuously differentiable, r_i >= 0,
beta > 0, k > 0. Write s_ij(t) = |P_i(t) - P_j(t)|^2 and

    Phi(t) = integral over R^n of phi_k( m_beta(x, t) ) dx

(m_beta for the centres P_i(t)). Then Phi is differentiable on J and

    Phi'(t) = sum over i < j of  s_ij'(t) * integral of lam_i lam_j [ beta phi_k(m_beta) + phi_k'(m_beta) ] dx.     (2.1)

**Corollary.** If beta >= k and no distance decreases (s_ij' >= 0 on J for all i < j), then Phi' >= 0 on J.
(By (b), beta phi_k + phi_k' >= (beta - k) phi_k >= 0, and lam_i lam_j > 0.)

There is no condition of general position: the centres need not be distinct, and no distance is divided by.

Proof. Fix a compact interval J_0 in J; on it |P_i| <= R and |P_i'| <= v. Write phi for phi_k and ' for d/dt.

(i) The time derivative. pow_i' = -2 (x - P_i) . P_i', and m_beta' = sum_i lam_i pow_i' (differentiate
-(1/beta) log S). So

    m_beta' = -2 sum_i lam_i P_i' . (x - P_i).

(ii) Two identities. Put u(x, t) = sum_i lam_i P_i' (a convex combination of the velocities, so |u| <= v).
First,

    sum_i lam_i P_i' . (c - P_i) = sum_{i,j} lam_i lam_j P_i' . (P_j - P_i)
                                 = (1/2) sum_{i,j} lam_i lam_j (P_i' - P_j') . (P_j - P_i)
                                 = -(1/4) sum_{i,j} lam_i lam_j s_ij'
                                 = -(1/2) sum_{i<j} lam_i lam_j s_ij'.                                    (2.2)

(First line: c - P_i = sum_j lam_j (P_j - P_i). Second: exchange the names i and j and take the mean. Third:
s_ij' = 2 (P_i - P_j) . (P_i' - P_j').) Now split x - P_i = (x - c) + (c - P_i) in (i) and use (1.2), (2.2):

    m_beta' = -2 u . (x - c) - 2 sum_i lam_i P_i' . (c - P_i) = - u . grad m_beta + sum_{i<j} lam_i lam_j s_ij'.     (2.3)

Second, by (1.3) and (2.2),

    div u = sum_i P_i' . grad lam_i = 2 beta sum_i lam_i P_i' . (P_i - c) = beta sum_{i<j} lam_i lam_j s_ij'.        (2.4)

(iii) Differentiation under the integral. For every x the function t -> phi(m_beta(x, t)) is continuously
differentiable with derivative phi'(m_beta) m_beta'. On J_0, by (i), |m_beta'| <= 2 (|x| + R) v, and by (b),
(a) and (1.4), |phi'(m_beta)| <= k phi(m_beta) <= k phi(|x|^2/2 - C) with C = R^2 + r^2 + (log N)/beta. By (d)
the derivative is bounded by one integrable function of x for all t in J_0. So Phi is differentiable in the
interior of J_0 and

    Phi'(t) = integral of phi'(m_beta) m_beta' dx.

(iv) Integration by parts. Put F(x) = phi(m_beta(x)), a continuously differentiable function with
grad F = phi'(m_beta) grad m_beta. By (2.3),

    Phi' = - integral of u . grad F dx + sum_{i<j} s_ij' integral of lam_i lam_j phi'(m_beta) dx.

The field u F is continuously differentiable, div(u F) = (div u) F + u . grad F, and F, |grad F| and
(div u) F are bounded by a constant times (1 + |x|) phi(|x|^2/2 - C) (for grad F use (1.2) and |c| <= R; div u
is bounded by (2.4)). So the divergence theorem on the ball |x| <= rho, with rho -> infinity, gives
integral of div(u F) dx = 0 (the boundary term is at most v times the area of the sphere times
phi(rho^2/2 - C), which tends to 0). Hence, with (2.4),

    - integral of u . grad F dx = integral of (div u) F dx = beta sum_{i<j} s_ij' integral of lam_i lam_j phi(m_beta) dx.

Adding the two parts gives (2.1). QED.

## 3. Lemma 2: a path between two triangles on which every side grows

**Lemma 2.** Let (a, b, c) and (a', b', c') be triples of numbers >= 0, each satisfying the three triangle
inequalities, with a <= a', b <= b', c <= c'. For 0 <= t <= 1 put

    a_t = (1 - t) a + t a',     b_t = (1 - t) b + t b',     c_t = (1 - t) c + t c'.

Then there are continuous maps P_1, P_2, P_3 : [0, 1] -> R^3, infinitely differentiable on the open interval
(0, 1), with

    |P_2(t) - P_3(t)| = a_t,     |P_1(t) - P_3(t)| = b_t,     |P_1(t) - P_2(t)| = c_t      for all t in [0, 1].

Proof. If a' = b' = c' = 0, all six numbers are 0 and constant maps do. Otherwise name the points so that
c' > 0 (this permutes the sides of both triples in the same way; at the end the points get their old names
back, so each keeps its radius). Then c_t > 0 for 0 < t <= 1. The triangle inequalities are linear, so they hold for (a_t, b_t, c_t).
Put P_1 = 0, P_2 = (c_t, 0, 0), P_3 = (x_t, y_t, 0) with

    x_t = (c_t^2 + b_t^2 - a_t^2) / (2 c_t),        y_t = sqrt( b_t^2 - x_t^2 ),        0 < t <= 1.

Here b_t^2 - x_t^2 = Q_t / (4 c_t^2) with

    Q_t = (a_t + b_t + c_t) (-a_t + b_t + c_t) (a_t - b_t + c_t) (a_t + b_t - c_t) >= 0

(4 b^2 c^2 - (c^2 + b^2 - a^2)^2 = (a^2 - (b - c)^2) ((b + c)^2 - a^2)), so y_t is defined, and
|P_3|^2 = x_t^2 + y_t^2 = b_t^2, |P_3 - P_2|^2 = b_t^2 - 2 x_t c_t + c_t^2 = a_t^2. The distances are right.

Smooth on (0, 1): x_t is a quotient of polynomials with c_t > 0. Each of the last three factors of Q_t is a
polynomial of degree at most 1 in t that is >= 0 at t = 0 and t = 1; such a function is either identically 0
or positive on (0, 1). The first factor is positive on (0, 1]. So either Q_t = 0 for all t in (0, 1), and then
y_t = 0 there (the triangle is flat all along), or Q_t > 0 for all t in (0, 1), and then
y_t = sqrt(Q_t) / (2 c_t) is smooth there.

Continuous at t = 1: c_1 = c' > 0, and the formulas are continuous there. Continuous at t = 0: if c > 0, in
the same way. If c = 0, then the triangle inequalities of (a, b, 0) give a = b, so b_t - a_t = t (b' - a') and
c_t = t c', and

    x_t = c_t / 2 + (b_t - a_t)(b_t + a_t) / (2 c_t) = c_t / 2 + (b' - a')(b_t + a_t) / (2 c'),

a polynomial in t. So x_t extends continuously to t = 0, and with it y_t = sqrt(b_t^2 - x_t^2) (the square
root of a continuous function that is >= 0 on (0, 1], hence at 0). The three distances are continuous in t, so
they have the stated values at t = 0 as well. QED.

**Lemma 3 (the volume depends on the distances only).** If two triples of points of R^3 have the same three
distances, an isometry g of R^3 maps one to the other. For an isometry, pow_i(g x) with the centres g P_i is
pow_i(x) with the centres P_i; so m and m_beta are carried along, and the integrals of phi_k(m_beta), of
phi_k(m) and the volume of the union are the same for the two triples (g keeps the Lebesgue measure).

(The first sentence is the standard fact that a distance-preserving map between two subsets of R^3 extends to
an isometry of R^3. For three points it can be seen directly: move P_1 to the origin and P_2 to the positive
first axis, then rotate about that axis until P_3 lies in the half plane y >= 0, z = 0; the three distances
then fix the coordinates as in Lemma 2. If P_1 = P_2, apply this with another pair first, or all points are
equal.)

## 4. Proof of the theorem

Let a = |p_2 - p_3|, b = |p_1 - p_3|, c = |p_1 - p_2| and a', b', c' the same for q. Both triples satisfy the
triangle inequalities, and a <= a', b <= b', c <= c'. Take the path P(t) of Lemma 2. Fix k > 0 and beta >= k,
and put

    F(t) = integral over R^3 of phi_k( m_beta(x) ) dx      for the centres P_1(t), P_2(t), P_3(t).

Step 1: F is continuous on [0, 1]. The integrand is continuous in (x, t), and by (1.4) and (a) it is bounded by
the integrable function phi_k(|x|^2/2 - C), with R a bound for |P_i(t)| on [0, 1]. Dominated convergence.

Step 2: F' >= 0 on (0, 1). There the P_i are continuously differentiable and
s_ij' = 2 d_ij d_ij' >= 0, because every distance d_ij is one of a_t, b_t, c_t, which is >= 0 and does not
decrease. The Corollary of Lemma 1 applies.

Step 3: F(1) >= F(0), by the mean value theorem (F continuous on [0, 1], differentiable on (0, 1) with
F' >= 0). By Lemma 3, F(0) is the integral for the centres p and F(1) the integral for the centres q. So for
all k > 0 and beta >= k:

    integral of phi_k( m_beta^q ) dx  >=  integral of phi_k( m_beta^p ) dx.                                 (4.1)

Step 4: beta -> infinity. By (1.1), m_beta -> m at every x, and phi_k is continuous. For beta >= 1 the
integrands are bounded by phi_k(|x|^2/2 - R^2 - r^2 - log 3). Dominated convergence gives

    integral of phi_k( m^q ) dx  >=  integral of phi_k( m^p ) dx          for every k > 0.                  (4.2)

Step 5: k -> infinity. By (c), phi_k(m(x)) is 1 for every k if m(x) <= 0 and decreases to 0 if m(x) > 0. So it
tends to the indicator function of the union of the closed balls; for k >= 1 it is bounded by phi_1(m(x)),
which is integrable. So
both sides of (4.2) tend to the volumes of the unions, and the theorem follows. QED.

## 5. The degenerate cases, one by one

- **Flat triangles** (three centres on a line), at one end of the path, at both, or all along it. Lemma 2
  covers all of them: the path is smooth on (0, 1) in every case, and at the ends only continuity is used.
  Lemma 1 has no condition on the position of the centres.
- **Equal centres** (two or all three), at the start, at the end, or all along. Lemma 1 does not ask for
  distinct centres: its proof uses the squared distances s_ij, which are differentiable everywhere, and
  divides by no distance. In Lemma 2 a side that is 0 at t = 0 is treated at the end of the proof; a side that
  is 0 at both ends is 0 all along, and the two centres move together.
- **A ball inside another ball, or inside the union of the two others.** No case distinction is needed: the
  union is the set m <= 0 whatever the position of the balls.
- **Balls that do not meet.** The same. The volume is then constant, and the theorem gives >=.
- **Radius 0.** Allowed (r_i >= 0); such a ball has volume 0 and changes nothing.
- **Sides that violate a triangle inequality.** Not a configuration of points. NOTE_LOW.md replaces the longest
  side of such a corner of a box by the sum of the two others before it uses the theorem.

## 6. Remarks

1. **More balls, other dimensions.** Lemma 1 and Steps 1 to 5 hold for N balls in R^n. So for every motion of
   the centres that is continuous on [0, 1] and continuously differentiable on (0, 1) (or on finitely many
   pieces), and on which no distance decreases, the volume of the union at the end is at least the volume at
   the start. This is the statement known from [Cs1998], here for motions that are
   continuously differentiable in pieces. What Lemma 2 adds for three points: any two triangles with a <= a',
   b <= b', c <= c' are joined by such a motion. For more points this can fail in the same space. Example with
   five points in R^3: A, B, C, D fixed, D not in the plane of A, B, C, and E on the side of D moved to its
   mirror image in that plane. Only |DE| changes, and it grows. On a motion on which no distance decreases, all
   other distances would be constant, so A, B, C, D would stay rigid and E would keep its distances to A, B, C,
   which leaves only the two positions. (Four points are not looked at here.)
2. **Why not the formula with the walls.** The quoted formula V' = sum_{i<j} d_ij' Area(W_ij), with W_ij the
   wall between the cells of the balls i and j, asks for distinct centres and for a convention when two of the
   three radical planes coincide (for example three centres on a line, all three spheres through one circle).
   The smoothed form (2.1) has neither problem and gives the sign directly. Formally, (2.1) with beta -> infinity and then
   k -> infinity turns into a formula of that kind; this limit is not needed and is not carried out here.
3. **Only the sign is used.** NOTE_LOW.md needs "does not decrease", not the value of the derivative.

## 7. A float check (no part of the proof)

`pair1/union3_check.py` (numpy), log `logs/union3_check.log`:

- the identity (2.1) on a grid of 200^3 points in R^3, for four motions (two random ones, one with two equal
  centres, one with three centres on a line) and three pairs (beta, k), one of them with beta < k: difference
  quotient of Phi against the right side, relative difference at most 1.1e-3 in all 12 cases (the size of the
  error of the grid);
- the theorem itself on 120 random pairs of triangles (also flat ones, equal centres, all centres equal, one
  large ball that holds the others), volume by the formula V = integral of 2 sqrt(max_i (r_i^2 - |w - P_i|^2)_+)
  over the plane of the centres: the smallest difference V(larger) - V(smaller) is -7e-6, inside the error of
  the grid (1e-4).

## References

- [Cs1998] B. Csikos, On the volume of the union of balls, Discrete Comput. Geom. 20 (4) (1998), 449-461.
  Not used in this file, and not read for it; named as the known source of the statement.
