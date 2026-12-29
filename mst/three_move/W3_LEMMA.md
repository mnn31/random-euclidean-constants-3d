# Rule W3: a third move of the search. Lemma and proof

Manan Gupta, 26 December 2026. Not peer reviewed. This text continues the note on rule W (two moves) and uses its
setting and its Bound C. It proves the formula for the third move. It does not give a number: the integral (G3)
below has only been evaluated in floats (STAGE_B.md).

## 1. Setting

- Pi_l is a Poisson process of intensity 1 on the torus of side l > 80; r <= 5/2; G_r joins two points at distance
  <= r; K(r) is the number of components of G_r.
- Fix a point v of the process and rescale by r about v: threshold 1, intensity t = r^3, v = 0. Points are
  p = (p1, p'). B(c) is the closed unit ball about c. For a set X write X^- = X n {p1 < 0}, X^+ = X n {p1 >= 0}.
- "Holds no point" always means: no point of the process other than v.
- For points q, q2, q3 put U_1 = B(0), U_2 = U_1 u B(q), U_3 = U_2 u B(q2), U_4 = U_3 u B(q3).

## 2. The search

Stop at the first success or failure.

- Start. If U_1^- holds a point: stop, v has a neighbour on the left.
- Move 1. F_1 = U_1^+. If F_1 holds no point: fail. q = the point of F_1 with the least first coordinate x_q.
  Z_1 = F_1 n {p1 < x_q}. Probe D_1 = U_2^- minus U_1^-. If D_1 holds a point: success.
- Move 2. F_2 = U_2^+ minus (U_1^+ n {p1 <= x_q}). If F_2 holds no point: fail. q2 = its point with the least
  first coordinate x2. Z_2 = F_2 n {p1 < x2}. Probe D_2 = U_3^- minus U_2^-. If D_2 holds a point: success.
- Move 3. F_3 = U_3^+ minus [(U_1^+ n {p1 <= x_q}) u (F_2 n {p1 <= x2})]. If F_3 holds no point: fail. q3 = its
  point with the least first coordinate x3. Z_3 = F_3 n {p1 < x3}. Probe D_3 = U_4^- minus U_3^-. If D_3 holds a
  point: success. Otherwise fail.

In the notation of the notes: U_1^- = H, F_1 = R, D_1 = P(q), F_2 = W(q), D_2 = P2. Moves 1 and 2 are the one-move
search and rule W. Also F_3 = (W(q) n {p1 > x2}) u (B(q2)^+ minus (B(0) u B(q))), because the two sets removed
from U_3^+ lie in U_2.

Ties (two points with the same first coordinate, a point on a boundary) have probability 0 and are ignored.

## 3. Lemma A (a success is a connection to the left; locality)

(a) If move 3 succeeds with a point w of D_3, then w1 < 0 and v is joined to w in G_r by a path of at most four
steps, all of whose points lie within distance 4 of v.

Proof. w lies in B(q3), so |w - q3| <= 1. q3 lies in U_3, so it is within 1 of 0, of q or of q2. q2 lies in U_2,
so it is within 1 of 0 or of q. q lies in U_1 = B(0). So one of the paths (v, q3, w), (v, q, q3, w),
(v, q2, q3, w), (v, q, q2, q3, w) has all steps <= 1. QED

(b) All regions of the search (U_1^-, F_j, Z_j, D_j) lie in U_4, within distance 4 of v. In the original scale
this is 4r <= 10.

(c) Bound C with three moves. Call a component of G_r small if it has fewer than l/(8r) points. As in the note, a
small component lies within l/8 of one of its points u, and the ball B(u, l/4) lifts isometrically to R^3. The
regions of the search for a point v of the component lie within l/8 + 10 of u, and l/8 + 10 < l/4 because l > 80.
So the search for v is the same in the lift, and the first coordinate of the lift orders the points of the
component. Let v be the point of the component with the least first coordinate in the lift (unique, almost surely).
Then U_1^- holds no point (it would be a neighbour of v with a smaller first coordinate), and no move succeeds: by (a) and by the same statement for moves 1 and 2, a success gives
a point of the same component with a smaller first coordinate. A component that is not small has at least l/(8r)
points, so there are at most 8 r N / l of them. Hence

    E K(r) <= l^3 P(U_1^- holds no point and no move succeeds) + 8 r l^2,

where P is the probability for a Poisson process of intensity t = r^3 in R^3 with the point v = 0 added (the
Mecke formula for one point; the regions lie in a ball of radius 10 < l/2 about v, where the torus and R^3 agree).

## 4. Lemma B (disjoint regions)

For q in F_1, q2 in F_2, q3 in F_3 the seven sets U_1^-, D_1, D_2, D_3, Z_1, Z_2, Z_3 are pairwise disjoint, and
none of them contains q, q2 or q3.

Proof.
- U_1^-, D_1, D_2, D_3 are the successive differences of the increasing sets U_1^-, U_2^-, U_3^-, U_4^-. They lie
  in {p1 < 0}. Z_1, Z_2, Z_3 lie in {p1 >= 0}.
- Z_1 lies in U_1^+ n {p1 <= x_q}, which is removed from F_2 and from F_3; Z_2 lies in F_2 and Z_3 in F_3. So Z_1
  meets neither Z_2 nor Z_3. Z_2 lies in F_2 n {p1 <= x2}, which is removed from F_3. So Z_2 does not meet Z_3.
- q, q2, q3 have first coordinate >= 0, so they are in none of the four left sets. q is not in Z_1 (strict
  inequality), and it lies in U_1^+ n {p1 <= x_q}, so it is not in F_2 or F_3. q2 lies in F_2, so not in Z_1; it is
  not in Z_2 (strict), and it lies in F_2 n {p1 <= x2}, so not in F_3. q3 lies in F_3, so not in Z_1 or Z_2, and
  not in Z_3 (strict). QED

## 5. Lemma C (the seen part of the right half)

Up to sets of volume 0,

    Z_1 u Z_2 u Z_3 = seen_3 := (U_1^+ n {p1 < x_q}) u (U_2^+ n {p1 < x2}) u (U_3^+ n {p1 < x3}),

so |Z_1| + |Z_2| + |Z_3| = |seen_3|. In layers, with m_1 = max(x_q, x2, x3) and m_2 = max(x2, x3):

    |seen_3| = |U_1^+ n {p1 < m_1}| + |(U_2^+ minus U_1) n {p1 < m_2}| + |(U_3^+ minus U_2) n {p1 < x3}|.

In particular |seen_3| depends on q3 only through x3.

Proof. Put seen_1 = U_1^+ n {p1 < x_q} = Z_1 and seen_2 = seen_1 u (U_2^+ n {p1 < x2}). F_2 is U_2^+ minus the
closure-in-p1 of seen_1 (the set with <= in place of <), which differs from seen_1 by a part of a plane. So
Z_2 = F_2 n {p1 < x2} = (U_2^+ n {p1 < x2}) minus seen_1 up to volume 0, and Z_1 u Z_2 = seen_2. In the same way
F_3 is U_3^+ minus seen_2 up to parts of two planes, so Z_3 = (U_3^+ n {p1 < x3}) minus seen_2 and
Z_1 u Z_2 u Z_3 = seen_3. The sets are disjoint (Lemma B), so the volumes add. The layer formula sorts the points
of seen_3 by the first of the sets U_1, U_2, U_3 that contains them: a point of U_1^+ is in seen_3 iff p1 < m_1, a
point of U_2^+ minus U_1 iff p1 < m_2, a point of U_3^+ minus U_2 iff p1 < x3. QED

## 6. Lemma D (the probability and the r-integral)

Let E3 be the event: U_1^- holds no point, moves 1 and 2 choose points and do not succeed, move 3 chooses a point
and succeeds. Then

    P(E3) = t^3 int_{F_1} dq int_{F_2(q)} dq2 int_{F_3(q, q2)} dq3  e^{-t A3} (1 - e^{-t L3}),          (P3)
    A3 = |U_3^-| + |seen_3|,        L3 = |D_3| = |U_4^-| - |U_3^-|.

Proof. Apply the Mecke formula for ordered triples of distinct points to

    h(a, b, c; Pi) = 1{E3 holds, and a, b, c are the points chosen by moves 1, 2, 3}.

On E3 the three chosen points are unique, so the sum of h over all triples is the indicator of E3, and
P(E3) = t^3 int int int E h(q, q2, q3; Pi u {q, q2, q3}) dq dq2 dq3. If q is not in F_1, or q2 not in F_2(q), or
q3 not in F_3(q, q2), then h = 0. Otherwise, on the process Pi' = Pi u {q, q2, q3}:

    h = 1  iff  Pi has no point in U_1^-, Z_1, D_1, Z_2, D_2, Z_3 and Pi has a point in D_3.

"If": U_1^- holds no point of Pi' (Lemma B). In F_1 no point of Pi lies to the left of q (Z_1), and q2, q3 are not
in Z_1, so move 1 chooses q; D_1 holds no point of Pi', so it does not succeed. In F_2 no point of Pi lies to the
left of q2 (Z_2), q is not in F_2 and q3 is not in Z_2, so move 2 chooses q2; D_2 holds no point of Pi'. In F_3 no
point of Pi lies to the left of q3 (Z_3), and q, q2 are not in F_3, so move 3 chooses q3; D_3 holds a point.
"Only if": by the definition of the moves.
The seven sets are pairwise disjoint (Lemma B), so the counts of Pi in them are independent and

    E h = e^{-t (|U_1^-| + |D_1| + |D_2| + |Z_1| + |Z_2| + |Z_3|)} (1 - e^{-t |D_3|}).

|U_1^-| + |D_1| + |D_2| = |U_3^-| and |Z_1| + |Z_2| + |Z_3| = |seen_3| (Lemma C). QED

**The r-integral.** The integrand of (P3) is >= 0, so the r-integral may be done first (Tonelli). With t = r^3,

    int_0^{5/2} t^3 e^{-t A3} (1 - e^{-t L3}) dr = G3(A3) - G3(A3 + L3),      G3(c) = int_0^{5/2} r^9 e^{-c r^3} dr.

G3 is positive, decreasing and convex, so G3(c) - G3(c + L) is decreasing in c and increasing in L: an upper bound of
A3 and a lower bound of L3 give a lower bound of the integrand, and any part of the domain may be dropped.

## 7. Theorem

    beta_MST(3) <= 0.6721159872 - Gain_W - Gain_3,
    Gain_3 = int_{F_1} dq int_{F_2(q)} dq2 int_{F_3(q, q2)} dq3 [ G3(A3) - G3(A3 + L3) ].                    (G3)

Any lower bound of Gain_3 may be used. With the certified value of the first two terms, beta_MST(3) <= 0.6621691 - Gain_3.

Proof. The events "move 1 succeeds", "move 2 succeeds" (the event E of the note on rule W) and E3 are disjoint and
contained in {U_1^- holds no point}. So

    P(U_1^- holds no point and no move succeeds) = e^{-t 2pi/3} (W1(t) - Gain_W(t)) - P(E3)

in the notation of that note. Put this into Lemma A (c) and integrate over r from 0 to 5/2 as in the note: the
first term gives 0.6721159872 - Gain_W, with the same tail (the tail does not involve the search), and the second
gives Gain_3 by Lemma D. The term 8 r l^2 is o(l^3). QED

## 8. Remarks for the evaluation

- L3 = 0 if x3 >= 1 (then B(q3)^- is empty). The domain may be cut to x3 < 1.
- For x3 < 1: L3 = cap(x3) - |B(q3)^- n U_3| with cap(x) = pi (1 - x)^2 (2 + x)/3, and by inclusion and exclusion
  |B(q3)^- n U_3| = J_0 + J_q + J_2 - T_{0q} - T_{02} - T_{q2} + Q, where J are the intersections of B(q3)^- with one
  ball, T with two and Q with all three. Q <= each T, so
      L3 >= cap(x3) - J_0 - J_q - J_2 + (the sum of the two largest of T_{0q}, T_{02}, T_{q2}).
- |U_3^-| and the three layers of |seen_3| are sums and differences of volumes of intersections of balls with the
  half-spaces {p1 < 0}, {p1 >= 0}, {p1 < m}. Each such volume is the volume of the sections of a convex set, so
  its cube root is concave in the centres and in m (Lemma V of the note on the second-order cells). The maxima
  m_1, m_2 split the domain by the order of x_q, x2, x3.
- By the rotation about the first axis and one reflection: q = (x_q, rho_q, 0), q2 = (x2, y2, z2) with z2 >= 0,
  q3 = (x3, y3, z3), and Gain_3 = 4 pi int rho_q [ ... ] over 8 coordinates.
