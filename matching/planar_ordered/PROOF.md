# A lower bound beta_MM(2) >= 0.2816 for the planar random Euclidean matching constant

Manan Gupta, 30 December 2026. Status: computer-assisted, not peer reviewed.
Two separately written programs give the number (section 10).

**Result.** beta_MM(2) >= 0.2816.
- Earlier rigorous or claimed lower bounds: 1/4 [Pap1977]; 0.2735 [Eri2026-OC]; 0.27357 [Eri2026-MM];
  0.2740588764 [Ye2026-MM]; 0.2764107204 [Tir2026-113a]; 0.277078809465 [Gast2026-MM]; 0.281515289158 [Gast2026-OP].
- Simulated value: 0.3104(2) [BdMM1997].

**Attribution.** The method is not ours. Our part is the evaluation of integrals that others set up, and the
proofs as they are written here (see the last point of this list).
- The vertex rule p = (a r + h)/2 ("a charge at the other endpoint") is L. Eriksson's planar lower bound
  [Eri2026-MM], with the same a = 17/20.
- The cap y = min(p, (1 + b0) r/2), the removal of the overlap of three discs in the first order term, the
  single-linkage triples with the blossom variable z_T, and the correction of third order for this very rule are
  N. Tiruviluamala's [Tir2026-113a], at the same parameters a = 17/20, b0 = 1/2. The bound 0.2764107204 of that work has four
  parts by the page of the constant: capped vertex rule 0.2737052876; three-disc cut 0.0003842521; third order
  correction 0.0015633011; blossoms 0.0007578795. Sections 2 to 7 below prove these steps again, in our own
  words. The integrals of sections 5 to 7 are set up there in the same form, and so is the nesting of the
  discs over a box of the grid (M3). The comparison is with the proof text at commit aaebf66; the programs there were
  not read or run.
- The inequality behind the third order correction is the Bonferroni inequality of order three, in the sharper
  form of Boros and Prekopa [BP1989].
- Odd cuts were used first for this constant by L. Eriksson [Eri2026-OC] (a hierarchy of lower bounds from
  packings of odd cuts). Isolated triples were used by Z.-N. Ye [Ye2026-MM] and, before that, in the certificate
  [Pin-c113a] that the page cites with it. No step of these three is used here, and we have not read them; we know
  them from the page of the constant.
- **Ours:** the evaluation (sections 9, 9A and 9B). Areas of unions of discs are taken exactly, in place of envelopes;
  on a box of the grid the integrand is bounded with the mean of the empty area, not only with its extreme
  values (Lemmas 9.2 to 9.4); and the third order inequality is used in a form that needs no bound on the number
  of bad points (Lemma 6.1). The gain over 0.2764107204 comes from there and, where K_lo > 0 is certified, from
  sections 7A and 7B.
- The claim 0.277078809465 of J. Gast [Gast2026-MM] appeared on 30 December 2026, while the programs of this text
  were running. By the page of the constant it has three parts at (a, c) = (17/20, 3/4): a vertex term
  0.276102603613980187 (the capped rule, refined by counting pairs of failed candidates), the triple term of
  [Tir2026-113a] 0.0008252544074099, and an extra charge on crossing edges 0.00015095144376444. A second claim,
  0.281515289158 [Gast2026-OP], followed on the same day. By the page of the constant it has three parts at
  the same (a, c): a vertex term 0.27671657496233848650, a triple term 0.00431221451830222 (with the slack of
  the inner edges and an order of the outside points) and a term of mutual pairs 0.00048649967769685500. His vertex
  term corrects the first moment in another way than section 6: it adds back pairs of bad points whose first member
  is the first bad point, with the ordered argument inside. It is larger than the vertex part of this text
  (0.2766637 and 0.2767048 by the two programs), and this text has no term of mutual pairs. The gain
  over 0.281515289158 comes only from the evaluation of the triple term, which is J_lo + K_lo here
  (0.0051200054 and 0.0049786237 by the two programs).
- **Sections 7A and 7B.** The ideas of these sections are J. Gast's. They are taken from the public texts of
  [Gast2026-OP] (version of 06:46 UTC, 30 December 2026, commit 1c5c59bf: ORDER.md, TRIANGLE.md, PAIRS.md and
  the others), which were read during this work. The four ideas: to raise
  the charge of a triple above the value that the worst case of the outside points allows; to use the slack
  of the inner edges of the triple; to bound the probability of a layer by removing the test places in the
  order of their levels (the ordered bound); and to use mutual nearest pairs (not used in this text). The rule of the potentials is L. Eriksson's, the
  cap and the charges on single-linkage triples are N. Tiruviluamala's, as said above. The statements and
  proofs of sections 7A and 7B as they stand here, and the evaluation of sections 9A and 9B, and the programs were written for this
  work; the main statements are his, as follows.
  - The slack (section 7A.1) is the same as in TRIANGLE.md and LONG_EDGE.md: our sl and sl' are his sigma and
    sigma + Delta, and the longer inner edge serves the same point. He pays the charge from the matched inner
    edge; Lemmas 7A.1 and 7A.2 give prices of a dual instead.
  - Theorem 7B.1 is the inequality of ORDER.md and of (1) in TRIANGLE.md, for levels that are radii (his form is
    more general), and our proof follows the same steps: slices of the levels, no point or one point in a slice, the
    tests near the new point left out and restored by it.
  - Lemma 7B.4 is his bound (1) for a triple with two changes. Our level rho_q uses the bound of the price of q from all three
    points at once, so it is at least his level k(p). The discs that we remove at a level use one of his two conditions
    only, so they are at least as large as his, which makes our bound weaker at that place.
  - The evaluation differs. He averages over the intensity and the directions with Jensen's inequality and bounds the
    areas from below; here the areas of the unions of discs are enclosed on boxes of the shape, the level and
    the place of q, and the sizes are summed.
  - His programs were not used. They were not read or run. The lower bound of a layer by a
  first moment inside the event that the half-rule region is empty (Lemma 7A.5 (ii)) was not found in the texts
  named here; no wider search for it was made.

## 0. Normalisation and notation

- U_1, U_2, ... are i.i.d. uniform in [0,1]^2 and X_n = {U_1, ..., U_n}.
- For a finite set X in R^2, M(X) is the least total Euclidean length of a matching that covers all of X,
  except exactly one point when |X| is odd. Each edge is counted once.
- M(X_n)/n^(1/2) -> beta = beta_MM(2) almost surely [Pap1977], [Ste1981], [Rhe1993]. This is the constant C_113a
  of the collection.
- Pi is a homogeneous Poisson process of intensity 1 in R^2. Q_l = [0, l]^2. B(p, R) is the open disc, |.| of a
  set is its area, B0 = B(0, 1), e_1 = (1, 0), z(s, t) = s (cos t, sin t). E^0 is the mean for Pi with a point
  added at 0 (Palm mean), E^{0,y,z} with points added at 0, y, z.
- Parameters: **a = 17/20, b0 = 1/2.** For a level x in (0, b0] and s >= 1:

      p(x) = 1 - a + x = 3/20 + x,     b(x) = 1 - x/a = 1 - 20x/17,     m(x) = 1 + x/(1 - a) = 1 + 20x/3,
      c(x, s) = (s - p(x))/a = (20 s - 3 - 20 x)/17.

  Then 0 < b < 1; c(x, 1) = b(x); c grows with s at the rate 1/a > 1 and falls with x; c(x, s) < s for s < m(x)
  and c(x, s) >= s for s >= m(x); c(x, s) >= b(x) for s >= 1.
- D(b) = B(e_1, b) minus B0. Its area is pi b^2 minus the lens of the two discs:

      |D(b)| = pi b^2 - arccos(1 - b^2/2) - b^2 arccos(b/2) + (b/2) sqrt(4 - b^2),    0 < b < 1.

- The nearest point of 0 is at a distance r_0 with P(r_0 > r) = exp(-pi r^2) under E^0, so E^0 r_0 = 1/2. For
  v >= 0 and k = 0, 1, 2, 3:

      E^0[ (r_0/2) r_0^(2k) exp(-v r_0^2) ] = (1/4) pref_k (1 + v/pi)^(-(k + 3/2)),                         (0.1)
      pref_0 = 1,   pref_1 = 3/(2 pi),   pref_2 = 15/(4 pi^2),   pref_3 = 105/(8 pi^3),

  because the integral of 2 pi r^(2k+2) exp(-(pi + v) r^2) over r > 0 is pi Gamma(k + 3/2) (pi + v)^(-(k + 3/2)),
  the left side is half of it (the factor r_0/2), and pref_k = 2 Gamma(k + 3/2)/pi^(k + 1/2).
- F_k(y) = (1 + y)^(-(k + 3/2)) and psi_k(u, d) = F_k(u/pi) - F_k((u + d)/pi) for u, d >= 0.
- Some letters are used twice, and the section says which is meant: x is a level in (0, b0] and, in section 4
  only, a point of a triple; u is a point (sections 2 to 4) and an area (sections 6, 8, 9); z is a point and, with
  an index T, the blossom variable z_T; y is a point and, with an index, the potential y_v; W is an event
  (section 5) and, with an index j, a number (section 8). In sections 7A and 7B and 9A: Y with an index is a
  bound of a potential (Y alone is the nearest point of 0 in section 5); N with the index T is a number of
  points and, with the index of a disc, a vector; h_j is a width of a box; delta(q) is a least distance; v is a
  point and, in sections 7B.3 and 9A, a size (the square of the scale r); F is a family of clusters (7A) and
  an event (7B.1); L, m, I and S_lam in section 7B.1 are a slice of levels, its mass, an integral and an event;
  t_u(q) is a radius (t alone is an angle or a bound of distances); Q2 and Q3 are integrals, while in
  section 9A a box is called Q as in section 9, and x is a point of a box; mu is a measure on the plane in
  section 7B.1 (a measure on a box in section 9); G_lam is a set; P_i, P_ii, P_iii are the three bounds of a
  layer; in section 9A, b alone is a box of (sigma, phi, tau), L_i and N_i belong to a disc, and j numbers the
  sizes v_j in 9A.1 and the variables of a box from 9A.2 on; Ro_u, lw_u and t_u are radii, Ps_u a set of angles
  with Lp_u and Np_u; ee, mm, spr, Ec and Mv are the numbers of Lemma 9A.3a; pos is a number between 0 and 1,
  sq = sigma^2/2, zm a point, eta half the width of a box in phi (as in section 9); xi = x - mid in Lemma 9A.3a (xi_v is
  a number of section 2); S is an area in Lemma 9A.2a and a set of indices in Lemma 9A.5 (S_j is a slice in
  section 8); m is the step of the sizes in 9A.1; c and c' are exponents in 9A.1. In section 9B: p is a point
  of a cell and xi = p - mid; hh_k are half widths; lam_k, w_k, l_k, rad_k, Hd_k, Hm_kj, Hr_kj, Qb, c_lo, c_hi are the
  numbers of Lemma 9B.2; a_k and b_k are numbers of a cell (a alone is the parameter 17/20); ph is a function;
  S is a half space with the signs sg_k and the weights al_k; mu_k, m1_k, m2_k are moments; Dl is a set of discs;
  kk and Df are the numbers of Lemma 9B.1.

## 1. Two deterministic lemmas

**Lemma 1.1 (worst case).** For every finite X in [0,1]^2, M(X) <= 3 |X|^(1/2).

*Proof.* Let k >= 2 points in the unit square have least distance delta. The discs of radius delta/2 round them
are disjoint and lie in a square of side 1 + delta, so k (pi/4) delta^2 <= (1 + delta)^2; with delta <= sqrt 2 this
gives delta <= C0 k^(-1/2), C0 = (1 + sqrt 2)(4/pi)^(1/2) < 2.73. Match the closest pair, remove it, and repeat. The
u-th last step has at least 2u points, so M(X) <= C0 2^(-1/2) sum_{u <= k/2} u^(-1/2) <= C0 2^(-1/2) 2 (k/2)^(1/2)
= C0 k^(1/2) < 3 k^(1/2). QED

**Corollary 1.2.** For finite A, B in [0,1]^2 with |B| = j: |M(A u B) - M(A)| <= 3 (j + 1)^(1/2).
(Upward: keep a best matching of A and match B together with the free point of A, if any. Downward: in a best
matching of A u B delete the edges that touch B and match the at most j + 1 exposed points of A among
themselves.) On Q_l all lengths scale by l.

## 2. The rule (Eriksson) and the cap (Tiruviluamala)

Let V be a locally finite set of points of R^2 with at least 2 points. For v in V:

    r_v = min over w != v of |vw|,     h_v = min over w != v of ( |vw| - a r_w ),
    p_v = (a r_v + h_v)/2,             y_v = min( p_v, (1 + b0) r_v / 2 ).

**Lemma 2.1.** For distinct u, q in V:
(i) (1 - a) r_v <= h_v <= r_v, so r_v/2 <= y_v <= (1 + b0) r_v/2;
(ii) y_u + y_q <= p_u + p_q <= |uq|;
(iii) y_q <= min( (1 + b0)|uq|/2 , (1 + a)|uq|/2 - a r_u/2 ).

*Proof.* (i) r_w <= |vw|, so |vw| - a r_w >= (1 - a)|vw| >= (1 - a) r_v; only finitely many w lie in a disc, so
the minimum is attained. For w the nearest point of v: h_v <= r_v - a r_w <= r_v. (ii) h_u <= |uq| - a r_q and
h_q <= |uq| - a r_u; add. (iii) r_q <= |uq| gives the first bound; p_q <= (a|uq| + |uq| - a r_u)/2 the second. QED

**Layer formula.** By (i), xi_v = h_v/r_v - (1 - a) is >= 0, p_v = (r_v/2)(1 + xi_v), and so

    y_v = (r_v/2) ( 1 + min(b0, xi_v) ) = (r_v/2) ( 1 + integral over x in (0, b0) of [ h_v > p(x) r_v ] dx ).      (2.1)

## 3. Triples and feasibility (Tiruviluamala)

Let V have at least 4 points. For a set T of 3 points of V: d_int(T) is the middle one of its three distances;
R_u^out(T) = min over q not in T of |uq| (u in T); R_out(T) = min over u in T of R_u^out(T).
T is a **cluster** if d_int(T) < R_out(T).

**Lemma 3.1.** Two different clusters have no common point.

*Proof.* Let T1 != T2 be clusters with a common point and d_int(T1) <= d_int(T2). The two shortest edges of T1 form
a path through its three points, with edges of length <= d_int(T1). T1 has a point in T2 and a point outside
T2, so one edge of the path joins a point of T2 to a point outside T2. Hence R_out(T2) <= d_int(T1) <= d_int(T2),
against d_int(T2) < R_out(T2). QED

For a cluster T put

    Phi(d, rho) = min( d/2 , max( (1 - b0) d/2 , (1 - a) d/2 + a rho/2 ) ),
    z_T = max( 0 , min over u in T of ( Phi(R_u^out(T), r_u) - y_u ) ).

Phi is nondecreasing in d. An edge uq is **cut** by T if exactly one of u, q is in T.

**Lemma 3.2 (feasibility).** For all distinct u, q in V:  y_u + y_q + (sum of z_T over the clusters T cut by uq) <= |uq|.

*Proof.* Write d = |uq|. By Lemma 3.1 a point is in at most one cluster, so a cluster that cuts uq is the cluster
of u or the cluster of q, and these two are different.
- No cluster with z_T > 0 cuts uq: Lemma 2.1 (ii).
- Exactly one, say T with u in T and q not in T, has z_T > 0. Then d >= R_u^out(T); and because z_T > 0, z_T is
  the minimum in its definition, so z_T <= Phi(R_u^out(T), r_u) - y_u. Hence
  y_u + z_T <= Phi(R_u^out(T), r_u) <= Phi(d, r_u) <= max( (1 - b0) d/2 , (1 - a) d/2 + a r_u/2 )
  = d - min( (1 + b0) d/2 , (1 + a) d/2 - a r_u/2 ) <= d - y_q, by Lemma 2.1 (iii).
- Two, T1 with u and T2 with q, both with z > 0: in the same way y_u + z_T1 <= Phi(R_u^out(T1), r_u) <= R_u^out(T1)/2 <= d/2,
  because q is outside T1; the same for q. Add. QED

**Lemma 3.3 (weak duality).** Let X be a finite subset of V and M a matching on X that leaves at most one point
v* of X free. Then

    length(M) >= sum over v in X, v != v*, of y_v  +  sum of z_T over the clusters T of V with T inside X and v* not in T.

Here r, h, y, the clusters and z are those of the whole set V.

*Proof.* Sum Lemma 3.2 over the edges of M. Every point of X other than v* is an end of exactly one edge. A
cluster T inside X without v* has three matched points, an odd number, so at least one edge of M has exactly
one end in T. All terms are >= 0, so the terms not listed can be dropped. QED

None of the statements of sections 2 and 3 uses the dimension.

## 4. The limit

**Theorem 4.1.**

    beta >= E^0 y_0  +  integral over y, z with |y| < |z| < |y - z| of E^{0,y,z}[ z_T ; T = {0, y, z} is a cluster ] dy dz.

*Proof.* Almost surely Pi is locally finite and infinite and no two of its distances are equal. Take V = Pi.

1. **Poisson square.** Let X = Pi n Q_l and M a best matching of X. By Lemma 3.3, and because v* lies in at most
   one cluster,

       M(X) >= sum_{v in X} y_v - max_{v in X} y_v + sum_{T inside X} z_T - max_{T meets X} z_T.           (4.1)

   - By the Mecke formula and stationarity, E sum_{v in X} y_v = l^2 E^0 y_0. (The potentials use all of Pi;
     points outside Q_l are allowed in the minima.)
   - y_v <= r_v, so E max_{v in X} y_v <= (E sum_{v in X} r_v^2)^(1/2) = (l^2 E^0 r_0^2)^(1/2) = l pi^(-1/2).
   - Triples. Each triple has exactly one labelling (x, y, z) with |xy| < |xz| < |yz|. Fix t > 0 and count only
     the clusters with x in [t, l - t]^2 and |xy|, |xz| <= t; they lie in Q_l. By the Mecke formula for three
     points and stationarity, the mean of the sum of their z_T is (l - 2t)^2 J_t, where J_t is the integral of
     the theorem over |y|, |z| <= t.
   - For every u in T: z_T <= Phi(R_u^out, r_u) <= R_u^out(T)/2 <= D_3(u)/2, with D_3(u) the distance from u to its
     third nearest point (one of the three nearest points of u is outside T). If T meets X, take u in T n X;
     so the maximum of z_T over these T is at most the maximum of D_3(u)/2 over the points u of X, and
     E max_{T meets X} z_T <= (1/2)(l^2 E^0 D_3^2)^(1/2) = O(l).
     (E^0 D_3^2 is finite: P(D_3 > s) = exp(-pi s^2)(1 + pi s^2 + pi^2 s^4/2).)

   So E M(Pi n Q_l) >= l^2 E^0 y_0 + (l - 2t)^2 J_t - O(l).
2. **From the Poisson square to n points.** Let N be Poisson(n), independent of the U_i; then Pi_n = {U_1, ..., U_N}
   is a Poisson process of intensity n on [0,1]^2. By Corollary 1.2 and Jensen,
   |E M(X_n) - E M(Pi_n)| <= 3 E(|N - n| + 1)^(1/2) <= 3 (sqrt n + 1)^(1/2). With l = n^(1/2), l Pi_n has the law
   of Pi n Q_l and M(Pi_n) = M(l Pi_n)/l. Hence

       E M(X_n)/n^(1/2) >= E^0 y_0 + (1 - 2t/l)^2 J_t - O(n^(-1/2)) - O(n^(-1/4)).

3. **Limit.** M(X_n)/n^(1/2) -> beta almost surely and is at most 3 (Lemma 1.1), so E M(X_n)/n^(1/2) -> beta by
   dominated convergence, and beta >= E^0 y_0 + J_t for every t. Let t grow (monotone convergence). QED

## 5. Levels and bad points

Put a point at 0. Let r = r_0 and Y the nearest point. Given r and Y, the other points form a Poisson process on
{|w| > r} (Mecke formula at Y). Scale lengths by 1/r and turn Y to e_1: the other points form a Poisson process
Pi' of intensity r^2 outside B0.

Fix a level x in (0, b0) and write p, b, m, c(s) for p(x), b(x), m(x), c(x, s). Let E_x = { h_0 > p r }. By (2.1),

    E^0 y_0 = 1/4 + integral_0^{b0} E^0[ (r/2) [E_x] ] dx.                                                  (5.1)

Call a point w **bad** if |w| - a r_w <= p, in scaled lengths: r_w is the distance from w to its nearest
point in the scaled set {0, e_1} u Pi'. E_x is the event that no point is bad.

**Lemma 5.1.** Almost surely [E_x] = [W][N = 0], where
- W = { Pi' has a point in D(b) };
- N = the number of points w of Pi' with |w| = s < m, |w - e_1| >= c(s), and no other point of Pi' in B(w, c(s)).

*Proof.*
- **Y is bad** iff 1 - a r_Y <= p iff r_Y >= b. The point 0 is at distance 1 > b from Y, so Y is bad iff
  B(e_1, b) has no point of Pi', that is, iff D(b) has none. So W is the event that Y is not bad.
- **A point w of Pi' at distance s** is bad iff r_w >= (s - p)/a = c(s). For s > m this is impossible, since
  r_w <= |w| = s < c(s). For 1 < s < m we have c(s) < s, so 0 is outside B(w, c(s)), and w is bad iff
  |w - e_1| >= c(s) and B(w, c(s)) has no other point of Pi'. The cases s = m and |w - e_1| = c(s) have
  probability 0. So N is the number of bad points of Pi'. QED

N is finite, because Pi' has finitely many points with s < m.

## 6. The correction of third order

**Lemma 6.1.** For every integer N >= 0 and every integer i >= 2, with

    c2(i) = 2 (2i - 1)/(i (i + 1)),    c3(i) = 6/(i (i + 1)):      [N = 0] >= 1 - N + c2(i) C(N, 2) - c3(i) C(N, 3).

Also [N = 0] >= 1 - N.

*Proof.* The right side is a polynomial of degree 3 in N with leading coefficient -1/(i (i + 1)). It is 1 at N = 0
and 0 at N = 1, i, i + 1 (put them in), so it equals -(N - 1)(N - i)(N - i - 1)/(i (i + 1)). For an integer N >= 1
the factor N - 1 is >= 0 and the product of the two consecutive integers N - i, N - i - 1 is >= 0. QED

For i = 2, c2 = c3 = 1: this is the Bonferroni inequality of order three. For larger i the form is that of
[BP1989]. No bound on N is used, so no packing argument is needed. i = 3 is better than i = 2 exactly when the
third moment is more than a third of the second.

By Lemma 5.1, for every level x and every i:

    [E_x] >= [W] ( 1 - N + c2(i) C(N, 2) - c3(i) C(N, 3) ),     and     [E_x] >= [W] (1 - N).                 (6.1)

**The moments.** For k = 1, 2, 3 and points z_j = z(s_j, t_j), c_j = c(x, s_j), j = 1, .., k, put

    U_k = ( B(z_1, c_1) u .. u B(z_k, c_k) ) minus B0,      u = |U_k|,      d = |D(b(x)) minus U_k|,
    Omega_k(x) = { 1 <= s_j < m(x),   |z_j - e_1| >= c_j for all j,   |z_i - z_j| >= max(c_i, c_j) for all i < j }.

**Lemma 6.2.** For every level x in (0, b0):

    E^0[ (r/2) [W] ]          = (1/4) ( 1 - (1 + |D(b(x))|/pi)^(-3/2) )                                              =: g(x),
    E^0[ (r/2) [W] C(N, k) ]  = (1/4) (pref_k / k!) * integral over Omega_k(x) of psi_k(u, d) s_1 .. s_k ds dt   =: m_k(x),

the integral over ordered k-tuples, t_j in (-pi, pi]. All four are finite.

*Proof.* Given r, Pi' is a Poisson process of intensity r^2 outside B0, so P(W | r) = 1 - exp(-r^2 |D|), and
(0.1) with k = 0 gives g. Next, C(N, k) is 1/k! times the number of ordered k-tuples of different bad points.
By the Mecke formula for k points of Pi', given r, the mean of [W] times that number is r^(2k) times the
integral over (z_1, .., z_k) outside B0 of the probability that, with these points added to Pi', all of them are
bad and W holds. With the points added:
- all z_j are bad iff s_j < m and |z_j - e_1| >= c_j for all j, no z_i lies in B(z_j, c_j) for i != j, that is
  |z_i - z_j| >= max(c_i, c_j), and Pi' has no point in U_k. That is (z_1, .., z_k) in Omega_k and an empty set of
  area u, in scaled units: probability exp(-r^2 u).
- W holds iff D has a point. No z_j lies in D, because |z_j - e_1| >= c_j >= b. So, given that U_k is empty, W
  needs a point of Pi' in D minus U_k, a set of area d that is disjoint from U_k: probability 1 - exp(-r^2 d).

The product is exp(-r^2 u) - exp(-r^2 (u + d)). Now take the mean over r with (0.1): the factor r^(2k) and the two
exponentials give (1/4) pref_k psi_k(u, d). In polar coordinates dz_j = s_j ds_j dt_j. The integrals are finite
because 0 <= psi_k <= 1 and Omega_k is bounded. QED

So, for every x and i, by (5.1), (6.1) and Lemma 6.2 (all terms are finite, so the mean may be taken term by term):

    E^0[ (r/2) [E_x] ] >= g(x) - m_1(x) + max( 0 , c2(i) m_2(x) - c3(i) m_3(x) ).                             (6.2)

The term g - m_1 is the first order term with the three-disc cut: d in place of |D| is the cut. The terms m_2 and
m_3 are the correction of third order.

## 7. The blossoms (Tiruviluamala's integral)

Label a triple (0, y, z) with |y| = r < |z| = sigma r < |y - z|. Scale by 1/r and turn: y = e_1,
z = z(sigma, phi), sigma > 1, and |z| < |y - z| iff cos phi < 1/(2 sigma). For tau >= 0 put

    Yz(sigma) = min( (1 + a) sigma/2 - a/2 , (1 + b0) sigma/2 )                    = min( 37 sigma/40 - 17/40 , 3 sigma/4 ),
    rho_x(sigma, tau) = max( sigma , 1 + 2 tau , min( (1 + 2 tau)/(1 - b0) , (1 + 2 tau - a)/(1 - a) ) )
                      = max( sigma , 1 + 2 tau , min( 2 + 4 tau , 1 + 40 tau/3 ) ),
    nu = 2 (Yz + tau),
    rho_z(sigma, tau) = max( sigma , nu , min( nu/(1 - b0) , (nu - a sigma)/(1 - a) ) ) = max( sigma , nu , min( 2 nu , (20 nu - 17 sigma)/3 ) ),
    V3(sigma, phi, tau) = | B(0, rho_x) u B(e_1, rho_x) u B(z, rho_z) |.

**Lemma 7.1.** If Pi has no further point in r (B(0, rho_x) u B(e_1, rho_x) u B(z, rho_z)), the discs taken closed
here, then T = {0, y, z} is a cluster and z_T >= tau r. (Closed or open discs have the same probability of
being empty.)

*Proof.* All radii are >= sigma, so all distances from T to other points exceed sigma r = d_int(T): T is a
cluster, r_0 = r_y = r and r_z = sigma r. Next h_0 <= |0y| - a r_y = (1 - a) r <= h_0, so y_0 = r/2; the same at y.
By Lemma 2.1 (iii) with u = 0, q = z: y_z <= Yz r. Phi is nondecreasing in d, and Phi(rho r, r)/r >= 1/2 + tau
iff rho >= 1 + 2 tau and (rho >= (1 + 2 tau)/(1 - b0) or rho >= (1 + 2 tau - a)/(1 - a)); so
Phi(R_0^out, r) - y_0 >= tau r, and the same at y. At z: Phi(rho r, sigma r)/r >= Yz + tau iff rho >= nu and
(rho >= nu/(1 - b0) or rho >= (nu - a sigma)/(1 - a)); so Phi(R_z^out, sigma r) - y_z >= tau r. QED

**Lemma 7.2.** rho_x does not fall when sigma or tau grows. For sigma >= 1: rho_z = min( 2 nu , (20 nu - 17 sigma)/3 );
it does not fall when tau grows, and it grows by at least 3 (sigma' - sigma) when sigma grows to sigma'.

*Proof.* The first statement is plain. 2 Yz = min(37 sigma/20 - 17/20, 3 sigma/2) >= sigma for sigma >= 1, so
nu >= sigma, and then 2 nu >= nu and (20 nu - 17 sigma)/3 >= nu. As a function of sigma, nu has slope 37/20 or
3/2, so 2 nu has slope >= 3 and (20 nu - 17 sigma)/3 has slope >= (30 - 17)/3 > 3. QED

By Lemma 7.1, E^{0,y,z}[z_T ; cluster] >= r integral_0^inf exp(-V3 r^2) dtau. With dy = 2 pi r dr,
dz = r^2 sigma dsigma dphi, the two signs of phi (factor 2), and
integral_0^inf r^4 exp(-V r^2) dr = (3/8) pi^(1/2) V^(-5/2), the triple integral of Theorem 4.1 is at least

    J = (3/(2 pi)) * integral over sigma > 1, arccos(1/(2 sigma)) < phi < pi, tau > 0 of sigma (V3/pi)^(-5/2) dtau dphi dsigma.

(4 pi sigma (3/8) pi^(1/2) V3^(-5/2) = (3/(2 pi)) sigma (V3/pi)^(-5/2).) For tau >= 3/28 the radius rho_x is at
least 2 + 4 tau, so the integrand falls like tau^(-5); the programs integrate over a bounded range of sigma and
tau and leave the rest out (the integrand is positive).

## 7A. The raised charge with the slack of the inner edges (the ideas are Gast's)

Section 3 gives a cluster the charge z_T that every position of the outside points allows. Here the charge is
as large as the outside points that are really there allow, and it also uses the room that the two inner
edges to the far point leave. Sections 2 and 3 stay as they are: no potential y_v is changed. The layers of
the new charge have the lower bound of section 7 as well (Lemma 7A.5 (i)), so J stays a part of the bound.

### 7A.1 The charge

Let V be as in section 3, with all distances different (almost sure for Pi), and T a cluster. Name its
points u1, u2, z so that

    |u1 u2| = r < |u1 z| = R < |u2 z| = R'.

All distances from T to other points exceed R = d_int(T), so r_u1 = r_u2 = r and r_z = R. Put

    Y_z = min( (1 + b0) R/2 , ((1 + a) R - a r)/2 ),        sl = R - r/2 - Y_z,        sl' = R' - r/2 - Y_z,

and, for a point q of V outside T, with d_u = |uq| for the three points u of T:

    H_T(q) = min_u ( d_u - a r_u ),      delta_T(q) = min_u d_u,      ybar_T(q, s) = min( (1 + b0) s/2 , (a s + H_T(q))/2 ),
    rm_u(q) = min( d_u/2 , d_u - ybar_T(q, r_q) )                                         (the room that q leaves to u),

    zeta_T = max( 0 , min over the points q of V outside T of min( rm_z(q) - Y_z , sl' + rm_u1(q) - r/2 , sl + rm_u2(q) - r/2 ) ).

sl is the slack of the inner edge u1 z when its ends have the potentials r/2 and Y_z, and sl' that of the
longer inner edge u2 z. The point u1 gets the slack of the edge that stays when u1 leaves the triple, and
that is u2 z.

- **(P1)** y_u1 = y_u2 = r/2, and y_z <= Y_z. (h_u1 <= |u1 u2| - a r_u2 = (1 - a) r <= h_u1 by Lemma 2.1 (i), so
  p_u1 = r/2; the same at u2. Lemma 2.1 (iii) with u = u1, q = z gives y_z <= Y_z.)
- **(P2)** y_q <= ybar_T(q, r_q) for q outside T: the points of T are points of V with the nearest distances r_u,
  so h_q <= H_T(q). Nothing else about q is used; q may lie in another cluster.
- **(P3)** rm_u(q) >= r/2 for u = u1, u2 and every q outside T. (d_u >= r. And H_T(q) <= d_u - a r and r_q <= d_u give
  ybar_T(q, r_q) <= ((1 + a) d_u - a r)/2, so d_u - ybar_T(q, r_q) >= ((1 - a) d_u + a r)/2 >= r/2.)
- **(P4)** sl >= (1 - a)(R - r)/2 > 0, and 0 < sl' - sl = R' - R <= r (triangle inequality).
- **(P5)** The minimum is attained: r_q <= d_u, so rm_u(q) >= (1 - b0) d_u/2, which is large outside a bounded
  set; V is locally finite.

zeta_T depends on T and on the nearest distances of the points round it, on no potential and on no other
charge.

**Lemma 7A.1 (a dual from rooms).** Let F be any family of clusters, and for every T in F let numbers pi_u >= 0
(u in T) and b_T >= 0 be given with

    (R1)  pi_u + pi_v <= |uv| for u, v in T,          (R2)  pi_u + b_T <= rm_u(q) for every u in T and every q of V outside T.

Put pi_v = y_v for the points v of no cluster of F. Then for all distinct u, q in V:

    pi_u + pi_q + (sum of b_T over the clusters T of F that contain exactly one of u, q) <= |uq|.

*Proof.* By Lemma 3.1 only the cluster of u and the cluster of q can contain exactly one of the two.
- u and q in the same cluster of F: (R1), and the sum is empty.
- Neither in a cluster of F: Lemma 2.1 (ii).
- u in a cluster T of F, q in no cluster of F: by (R2) and (P2),
  pi_u + b_T + y_q <= ( d_u - ybar_T(q, r_q) ) + ybar_T(q, r_q) = |uq|.
- u in T1 and q in T2, two clusters of F: q is outside T1, so pi_u + b_T1 <= rm_u(q) <= |uq|/2 by (R2); in the
  same way pi_q + b_T2 <= |uq|/2. Add. QED

A cluster that is not in F counts as three single points. In the last case ybar is not used: the potential
of a point of another charged cluster may be raised, and the half d_u/2 inside rm_u covers it.

**Lemma 7A.2 (the prices).** Let T be a cluster with lv = zeta_T > 0, and

| range | pi_u1 | pi_u2 | pi_z | b_T |
|---|---|---|---|---|
| lv <= sl | r/2 | r/2 | y_z + lv | 0 |
| sl < lv <= sl' | r/2 - (lv - sl)/2 | r/2 + (lv - sl)/2 | y_z + (lv + sl)/2 | (lv - sl)/2 |
| lv > sl' | r/2 - (sl' - sl)/2 | r/2 + (sl' - sl)/2 | y_z + (sl + sl')/2 | lv - (sl + sl')/2 |

Then pi_u >= 0, b_T >= 0, (R1) and (R2) hold, and pi_u1 + pi_u2 + pi_z + b_T = y_u1 + y_u2 + y_z + zeta_T.

*Proof.* pi_u1 >= r/2 - (sl' - sl)/2 = (r + R - R')/2 >= 0 by (P4); the other numbers are plainly >= 0. The sum is
r + y_z + lv in each row, and r = y_u1 + y_u2 by (P1).
(R1), with y_z <= Y_z, r/2 + Y_z + sl = R and r/2 + Y_z + sl' = R': the edge u1 u2 has pi_u1 + pi_u2 = r in each row.
Row 1: both inner edges have r/2 + y_z + lv <= r/2 + Y_z + sl = R < R'. Rows 2 and 3: the edge u1 z has
r/2 + y_z + sl <= R; the edge u2 z has r/2 + y_z + min(lv, sl') <= R'.
(R2): in each row pi_u1 + b_T = r/2 + max(0, lv - sl'), pi_u2 + b_T = r/2 + max(0, lv - sl) and
pi_z + b_T = y_z + lv <= Y_z + lv. Now lv = zeta_T is the minimum of its definition, so for every q outside T:
Y_z + lv <= rm_z(q); r/2 + lv - sl' <= rm_u1(q) and r/2 + lv - sl <= rm_u2(q); and r/2 <= rm_u(q) for u = u1, u2 by
(P3). QED

Here pi_u1 can be below y_u1 = r/2. That is why the next proof chooses the family F after the set X.

**Lemma 7A.3 (weak duality).** Lemma 3.3 holds with zeta_T in place of z_T: for a finite subset X of V and a
matching M on X that leaves at most one point v* of X free,

    length(M) >= sum over v in X, v != v*, of y_v  +  sum of zeta_T over the clusters T of V with T inside X and v* not in T.

*Proof.* Let F be the family of the clusters T inside X without v* that have zeta_T > 0, with the numbers of
Lemma 7A.2; every other point keeps y_v. Sum the inequality of Lemma 7A.1 over the edges of M. Every point of
X other than v* is an end of exactly one edge, and every T of F has three matched points, so at least one
edge of M has exactly one end in T, and b_T >= 0. Hence
length(M) >= sum over v in X, v != v*, of pi_v + sum over T in F of b_T, and by the last statement of Lemma 7A.2
this is the right side. QED

The family F depends on X and v*, the two sides of the inequality do not: y_v and zeta_T are those of the
whole set V. It is essential that the clusters of F are disjoint; for clusters of three points this is
Lemma 3.1 (clusters of different sizes can lie inside each other).

### 7A.2 The layers of the charge

By the definition and (P5), for lv >= 0: zeta_T > lv exactly when, for every q of V outside T,

    rm_z(q) > Y_z + lv,        rm_u1(q) > r/2 - sl' + lv,        rm_u2(q) > r/2 - sl + lv.

Put

    Yc_u1 = r/2 - sl' = r + Y_z - R',      Yc_u2 = r/2 - sl = r + Y_z - R,      Yc_z = Y_z,
    cap_T(q) = min_u ( d_u/2 - Yc_u ),        gamma_T(q) = min_u ( d_u - Yc_u ).

Yc_u1 and Yc_u2 can be zero or negative. Since rm_u(q) = min(d_u/2, d_u - ybar_T(q, r_q)), the three conditions
say cap_T(q) > lv and gamma_T(q) - ybar_T(q, r_q) > lv. Say that a point q outside T **blocks the level lv** if
ybar_T(q, r_q) >= gamma_T(q) - lv, and let N_T(lv) be the number of the points that block lv. Then, for lv >= 0:

    zeta_T > lv   exactly when   cap_T(q) > lv for every q outside T, and no point blocks lv.                 (7A.1)

**Normal form.** Let T = r {0, e_1, z} with z = z(sigma, phi), sigma > 1, cos phi < 1/(2 sigma), be a cluster of V.
Then u1 = 0 and u2 = e_1 (0 is the end of the shortest edge that is nearer to z), R = sigma r and R' = sigma' r,
Y_z = Yz(sigma) r with Yz as in section 7, and in units of r:

    sigma' = |z - e_1| = (1 + sigma^2 - 2 sigma cos phi)^(1/2),        Yc_0 = 1 + Yz - sigma',        Yc_1 = 1 + Yz - sigma,
    nu_0 = 2 (Yc_0 + tau),        nu_1 = 2 (Yc_1 + tau),        nu_z = nu = 2 (Yz + tau)         (nu as in section 7).

By (P4), Yc_0 < Yc_1 < 1/2, so nu_0 < nu_1 < 1 + 2 tau. All the quantities above are homogeneous of degree 1 in r.
At scale 1, for a place q of the plane, with d_0 = |q|, d_1 = |q - e_1|, d_z = |q - z|:

    gamma(q) = min( d_0 - Yc_0 , d_1 - Yc_1 , d_z - Yz ),      H(q) = min( d_0 - a , d_1 - a , d_z - a sigma ),      delta(q) = min( d_0 , d_1 , d_z ),
    rho_q = rho_q(sigma, phi, tau) = max( 2 (gamma(q) - tau)/(1 + b0) , (2 (gamma(q) - tau) - H(q))/a ),
    Lambda = B(0, sigma) u B(e_1, sigma) u B(z, sigma),
    Delta_tau = B(0, nu_0) u B(e_1, nu_1) u B(z, nu)         (the half-rule region; a disc of radius <= 0 is empty),
    Theta_tau = { q outside Lambda and outside Delta_tau :  rho_q < delta(q) }.

Since nu >= sigma (proof of Lemma 7.2), Lambda u Delta_tau = B(0, s_0) u B(e_1, s_1) u B(z, nu) with
s_0 = max(sigma, nu_0), s_1 = max(sigma, nu_1).

**Lemma 7A.4.** Let T = r {0, e_1, z} be a cluster of V, tau >= 0 and lv = tau r.
1. cap_T(q) > lv for every q outside T exactly when no point of V outside T lies in the closure of r Delta_tau.
2. For a point q outside r Delta_tau: rho_{q/r} > 0, and q blocks lv exactly when r_q >= r rho_{q/r}.
3. Suppose no point of V outside T lies in the closure of r Delta_tau. Then every point q that blocks lv has
   rho <= delta at the place q/r. And a point q with q/r in Theta_tau blocks lv exactly when no point of V other
   than q lies in the open disc B(q, r rho_{q/r}).
4. Theta_tau lies in B(0, rho_x) u B(e_1, rho_x) u B(z, rho_z), the three discs of section 7.

*Proof.* Take r = 1. The constants Yc_u may have any sign; every step is taken for one u at a time.
1. cap(q) > tau for all q means d_u > nu_u for all u and q. For nu_u <= 0 this is no condition.
2. Let q be outside Delta_tau, so d_u >= nu_u. Then d_u - Yc_u - tau = d_u - nu_u/2, which is >= d_u/2 if nu_u > 0
   and >= d_u if nu_u <= 0; in both cases it is > 0. So gamma - tau > 0 and rho_q > 0. ybar(q, s) grows with s, and
   ybar(q, s) >= gamma - tau exactly when both of its terms are, that is when s >= rho_q.
3. r_q <= delta(q), because the points of T are points of V. So a point that blocks lv has rho_q <= r_q <= delta(q).
   If q is in Theta_tau, the points of T are at distances >= delta(q) > rho_q from q, so r_q >= rho_q exactly when
   no other point of V is nearer to q than rho_q.
4. Let q be in Theta_tau and u a point of T with gamma(q) = d_u - Yc_u. From rho_q < delta(q) <= d_u:
   2 (d_u - Yc_u - tau) < (1 + b0) d_u, that is d_u < nu_u/(1 - b0) (so nu_u > 0 for this u); and
   2 (d_u - Yc_u - tau) < a d_u + H(q) <= (1 + a) d_u - a r_u, that is d_u < (nu_u - a r_u)/(1 - a). For u = 0, e_1
   (r_u = 1, nu_u < 1 + 2 tau) this gives d_u < min( (1 + 2 tau)/(1 - b0) , (1 + 2 tau - a)/(1 - a) ) <= rho_x. For u = z
   (r_u = sigma) it gives d_z < min( nu/(1 - b0) , (nu - a sigma)/(1 - a) ) <= rho_z. QED

So ybar enters only through rho_q, and Theta_tau is the exact set of the places where a point can block the
level; nothing is enlarged. The places with rho_q = delta(q) are a null set: where the minima are given by
fixed points, rho_q = delta(q) reads 2 d_u - (1 + b0) d_w = const or 2 d_u - d_v - a d_w = const, and the gradient
of the left side does not vanish (|2 e| = 2 > 1 + b0 and 2 > 1 + a for unit vectors e), or d_u = const.

**Lemma 7A.5 (two lower bounds of a layer).** Let T = r {0, e_1, z} be three points added to Pi, lv = tau r, and

    Vh(sigma, phi, tau) = | Lambda u Delta_tau |,          Vq(q) = Vq(sigma, phi, tau; q) = | Lambda u Delta_tau u B(q, rho_q) |.

Then the probability that T is a cluster and zeta_T > lv is at least each of

    (i)    exp( -r^2 V3 ),
    (ii)   exp( -r^2 Vh ) - r^2 * integral over q in Theta_tau of exp( -r^2 Vq(q) ) dq.

*Proof.* Almost surely T is a cluster exactly when Pi has no point in r Lambda.
(i) Let Pi have no point in r (B(0, rho_x) u B(e_1, rho_x) u B(z, rho_z)). The radii are >= sigma, and
rho_x >= 1 + 2 tau > nu_1 > nu_0, rho_z >= nu, so Pi has no point in r Lambda and none in r Delta_tau; and none at a
place of r Theta_tau by Lemma 7A.4 (4), so almost surely no point blocks lv by Lemma 7A.4 (3). By (7A.1) and
Lemma 7A.4 (1), zeta_T > lv.
(ii) By (7A.1) and Lemma 7A.4 (1), up to a null event the event is "Pi has no point in r (Lambda u Delta_tau) and
N_T(lv) = 0", and [N = 0] >= 1 - N (Lemma 6.1). The probability that Pi has no point in r (Lambda u Delta_tau) is
exp(-r^2 Vh). By the Mecke formula and Lemma 7A.4 (3), and because Theta_tau is disjoint from Lambda u Delta_tau,

    E[ [no point in r (Lambda u Delta_tau)] N_T(lv) ] = integral over q in r Theta_tau of P( no point in r (Lambda u Delta_tau) u B(q, r rho_{q/r}) ) dq,

which is r^2 times the integral of exp(-r^2 Vq(q)) over Theta_tau. QED

(i) is the event of Lemma 7.1: the layer of zeta_T has the same lower bound as the layer of z_T in section 7.
(That zeta_T >= z_T on every set is not needed and not claimed.) (ii) is a first moment taken inside the event
that the half-rule region is empty. Section 7B gives a third bound.

## 7B. The ordered bound (the idea is Gast's)

Lemma 7A.5 (ii) counts the points that block a level and gives away every sample with two of them. The bound
of this section does not: it removes the test places one by one, in the order of their levels.

### 7B.1 A lower bound for "every point is served"

Let mu be a locally finite measure on R^2 without atoms and Pm a Poisson process with the intensity measure
mu. Let TR be a measurable set with mu(TR) finite (the test region) and lev a measurable function from TR to
(0, infinity) (the level of a place). A point p of Pm in TR is **served** if Pm has another point in the open
disc B(p, lev(p)). Points outside TR ask nothing, but they serve. For p in TR put

    TR_p = B(p, lev(p)) minus the places q of TR with lev(q) < lev(p).

**Condition (A).** mu{ p in TR : lev(p) = c } = 0 for every number c.

**Theorem 7B.1.** Under (A),

    P( every point of Pm in TR is served )  >=  exp( - integral over TR of exp( -mu(TR_p) ) dmu(p) ).

**Corollary 7B.2.** Let Cr be a measurable set, disjoint from TR, with mu(Cr) finite. Under (A),

    P( Pm has no point in Cr, and every point of Pm in TR is served )  >=  exp( - mu(Cr) - integral over TR of exp( -mu(TR_p minus Cr) ) dmu(p) ).

(mu(TR_p) is measurable in p: it is the integral over q of the indicator of |q - p| < lev(p) and (q not in TR or
lev(q) >= lev(p)).)

For 0 <= lam <= infinity let G_lam be the plane without the places p of TR with lev(p) <= lam, Pm_lam the part of Pm
in G_lam, and S_lam the event that every point of Pm_lam in TR has another point of Pm_lam in its disc. So S_0
is the event of the theorem, and S_infinity is sure.

**Lemma 7B.3 (one slice).** Let 0 <= lam0 < lam1 <= infinity, L = { p in TR : lam0 < lev(p) <= lam1 } and m = mu(L). Then

    P(S_lam0)  >=  P(S_lam1) exp(-m) ( 1 + m - I ),        I = integral over L of exp( -mu( B(p, lev(p)) n G_lam1 ) ) dmu(p).

*Proof.* Pm_lam0 is the union of Pm_lam1 and of the part Pm_L of Pm in L, and the two are independent. Pm_L has no
point with the probability exp(-m), and exactly one point, in dp, with the probability exp(-m) dmu(p) (mu has
no atoms). The event that Pm_L has two or more points is dropped.
If Pm_L has no point, S_lam0 = S_lam1.
Let Pm_L have the one point p, and write B_p = B(p, lev(p)). Let E1 be the event that Pm_lam1 has a point in B_p,
and F the event that every point of Pm_lam1 in TR outside B_p has another point of Pm_lam1 in its disc. Then E1
and F together give S_lam0: p is served by E1; a point q of Pm_lam1 in TR inside B_p is served by p, because
lev(q) > lam1 >= lev(p) > |pq|; the other points of Pm_lam1 in TR are served by F.
P(E1 and F) >= P(E1) P(F): the parts Pm_in and Pm_out of Pm_lam1 inside and outside B_p are independent; E1 says
that Pm_in is not empty; F asks something only of points of Pm_out, and a point of Pm_in can serve but asks
nothing. So if F holds for (empty, Pm_out), it holds for (Pm_in, Pm_out) with every Pm_in. With f the probability
that F holds for (empty, Pm_out): P(E1 and F) >= P(E1) f, and P(F) = P(not E1) f + P(E1 and F), so

    P(E1) P(F) = P(E1) P(not E1) f + P(E1) P(E1 and F) <= P(not E1) P(E1 and F) + P(E1) P(E1 and F) = P(E1 and F).

P(E1) = 1 - exp(-mu(B_p n G_lam1)), and F holds whenever S_lam1 holds, so P(F) >= P(S_lam1). Together

    P(S_lam0) >= exp(-m) P(S_lam1) + exp(-m) * integral over L of ( 1 - exp(-mu(B_p n G_lam1)) ) P(S_lam1) dmu(p). QED

*Proof of Theorem 7B.1.* Put Io = integral over TR of exp(-mu(TR_p)) dmu(p) and let eps > 0. The function
lam -> mu{ p in TR : lev(p) <= lam } is nondecreasing from 0 to mu(TR), and continuous by (A). So there are levels
0 = lam_0 < lam_1 < .. < lam_n = infinity whose slices L_i = { lam_(i-1) < lev <= lam_i } have m_i = mu(L_i) <= eps. By
Lemma 7B.3 and ln(1 + t) >= t - t^2/2 for t = m_i - I_i in [0, m_i]:

    P(S_lam_(i-1)) >= P(S_lam_i) exp( -I_i - m_i^2/2 ),        so        P(S_0) >= exp( - sum of I_i - eps mu(TR)/2 ).

For p in L_i: B_p n G_lam_i is B_p without the places of TR of level <= lam_i; TR_p is B_p without those of a level
below lev(p); the difference lies in L_i. So mu(B_p n G_lam_i) >= mu(TR_p) - eps and
I_i <= exp(eps) * integral over L_i of exp(-mu(TR_p)) dmu(p). Hence P(S_0) >= exp( -exp(eps) Io - eps mu(TR)/2 ) for
every eps > 0. QED

*Proof of Corollary 7B.2.* The parts of Pm in Cr and outside Cr are independent. On the event that Cr has
no point, the event of the theorem is that of the process outside Cr, which is a Poisson process with the
measure mu outside Cr and 0 on Cr. This measure has (A), because TR is disjoint from Cr. Apply the theorem. QED

**Equal levels.** Without (A) the statement is false. Let mu be carried by a set TR of diameter less than 1,
with the total mass m, and lev = 1 on TR. Any two points serve each other, so the event fails exactly when Pm has one
point: its probability is 1 - m exp(-m). No place has a lower level, TR_p holds all of TR, and the right side
would be exp(-m exp(-m)), which is larger. The removal of the places of a lower level is needed as well: give
the places of this example different levels near 1 (all above the diameter); the probability stays
1 - m exp(-m), and the formula without the removal still gives exp(-m exp(-m)). (A) is the condition under
which the order is defined almost everywhere.

### 7B.2 The third lower bound of a layer

**Lemma 7B.4.** In the setting of Lemma 7A.5 put, for a place q of Theta_tau,

    t_0(q) = max( s_0 , nu_0/2 + (1 + b0) rho_q/2 ),     t_1(q) = max( s_1 , nu_1/2 + (1 + b0) rho_q/2 ),     t_z(q) = max( nu , nu/2 + (1 + b0) rho_q/2 ),
    So(q) = So(sigma, phi, tau; q) = | B(q, rho_q) minus ( B(0, t_0(q)) u B(e_1, t_1(q)) u B(z, t_z(q)) ) |.

Then the probability that T is a cluster and zeta_T > lv is at least

    (iii)   exp( -r^2 Vh - r^2 * integral over q in Theta_tau of exp( -r^2 So(q) ) dq ),

and (iii) is at least (i) of Lemma 7A.5.

*Proof.* Take mu = the area, Cr = r (Lambda u Delta_tau), TR = r Theta_tau and lev(q) = r rho_{q/r}. By (7A.1) and
Lemma 7A.4 (1) and (3), almost surely

    { T is a cluster and zeta_T > lv } = { Pi has no point in Cr } n { no point of Pi in TR blocks lv },

and, when Cr has no point, a point q of Pi in TR blocks lv exactly when it is not served: the three points of
T are not points of Pi, they lie in Cr, and their distances from q are >= delta(q) > rho_q, so they are in no disc
B(q, lev(q)) with q in TR. Points of Pi outside Cr and outside TR never block lv, and they serve.
lev > 0 on TR by Lemma 7A.4 (2), and |TR| is finite by Lemma 7A.4 (4).
(A) holds: rho_q is the larger of br_1 = 2 (gamma - tau)/(1 + b0) and br_2 = (2 (gamma - tau) - H)/a. On the open
set where the minima in gamma and H are taken at fixed points u and v, the gradient of br_1 by q is
2 dir_u/(1 + b0) and that of br_2 is (2 dir_u - dir_v)/a, with unit vectors dir; neither is 0. The rest is a null
set. A Lipschitz function has the gradient 0 at almost every point of a level set, so the level sets of br_1
and br_2 are null, and a level set of rho_q lies in the union of two of them.
Corollary 7B.2, in the scale r, gives the bound (iii) with the area of
B(q, rho_q) minus (Lambda u Delta_tau) minus { q' in Theta_tau : rho_q' < rho_q } in the place of So(q). This area is
at least So(q): rho_q' < rho_q gives 2 (gamma(q') - tau)/(1 + b0) < rho_q, that is d_u(q') < Yc_u + tau + (1 + b0) rho_q/2
= nu_u/2 + (1 + b0) rho_q/2 for some u; so the places of a lower level lie in the three discs B(u, nu_u/2 + (1 + b0) rho_q/2),
and Lambda u Delta_tau is the union of the three discs B(u, s_u) (s_z = nu). A smaller area gives a larger integral
and a smaller bound.
(iii) >= (i): exp(-r^2 So) <= 1, so the exponent of (iii) is at least -r^2 (Vh + |Theta_tau|), and Vh + |Theta_tau| is
the area of Lambda u Delta_tau u Theta_tau, which lies in the three discs of section 7 (Lemma 7A.4 (4), and the
radii in the proof of Lemma 7A.5 (i)). QED

So(q) is again an area of four discs minus an area of three; the three radii now depend on q through rho_q.
With lw_u = nu_u/2 + (1 + b0) rho_q/2 they read t_u(q) = max(sigma, nu_u, lw_u) for the two near points and
t_z(q) = max(nu, lw_z); all are >= sigma >= 1, whatever the signs of nu_0 and nu_1. The area that Corollary 7B.2
gives, with the places of a lower level taken out exactly, is at least So(q), and larger at some places, so
it would give a larger bound; So(q) is used because it is made of discs, so that section 9A can enclose it.

The proof of Lemma 7A.4 (4) gives more than its statement: for a place q of Theta_tau and the point u of
gamma(q), d_u < min( nu_u/(1 - b0) , (nu_u - a r_u)/(1 - a) ). So Theta_tau lies in the three discs B(u, Ro_u),

    Ro_u = max( s_u , min( nu_u/(1 - b0) , (nu_u - a r_u)/(1 - a) ) )        (r_u = 1, 1, sigma; nu_z = nu; s_z = nu),

which lie in the three discs of section 7 (nu_0 < nu_1 < 1 + 2 tau, and Ro_z = rho_z). These smaller discs are
the ones that the cells of section 9A cover.

### 7B.3 The limit

For v > 0 put

    P_i(v) = exp(-v V3),        P_ii(v) = exp(-v Vh) - v * integral over q in Theta_tau of exp(-v Vq(q)) dq,
    P_iii(v) = exp( -v Vh - v * integral over q in Theta_tau of exp(-v So(q)) dq ),

    Sz(sigma, phi, tau) = (4 pi^2/3) * integral over v > 0 of v^(3/2) max( P_i(v) , P_ii(v) , P_iii(v) ) dv,

    K = (3/(2 pi)) * integral over sigma > 1, arccos(1/(2 sigma)) < phi < pi, tau > 0 of sigma ( Sz - (V3/pi)^(-5/2) ) dtau dphi dsigma.

(4 pi^2/3) * integral of v^(3/2) exp(-v c) dv = (c/pi)^(-5/2), so P_i alone gives Sz = (V3/pi)^(-5/2): the integrand of
K is >= 0 at every (sigma, phi, tau).

**Theorem 7B.5.**

    beta >= E^0 y_0 + integral over y, z with |y| < |z| < |y - z| of E^{0,y,z}[ zeta_T ; T = {0, y, z} is a cluster ] dy dz
         >= E^0 y_0 + J + K.

*Proof.* First inequality: the proof of Theorem 4.1 with zeta_T in place of z_T and Lemma 7A.3 in place of
Lemma 3.3. That proof takes V = Pi, the whole process, and X = Pi n Q_l, and it uses Lemma 3.3 once, as an
inequality for this X and its best matching (line (4.1)); after that only the two sides are averaged. The
prices of Lemma 7A.2 do not appear in it, so it does not matter that they are chosen after X. Three places of
that proof use a property of z_T:
- zeta_T >= 0 is a measurable function of the triple and of Pi (a minimum over countably many points), so the
  Mecke formula for three points and monotone convergence apply as before;
- in (4.1) the largest charge is subtracted because v* can lie in one cluster; only clusters inside X are in
  the sum, so the maximum over the clusters inside X is enough, and for such a T, with q the point outside T
  nearest to z: if zeta_T > 0, then zeta_T <= rm_z(q) - Y_z <= |zq|/2 <= D_3(z)/2, with z in X. This is the bound used
  there for z_T;
- clusters that are not inside X are dropped, and zeta_T >= 0.

Second inequality. E^{0,y,z}[zeta_T ; cluster] is the integral over lv > 0 of P(cluster and zeta_T > lv). With
dy = 2 pi r dr, dz = r^2 sigma dsigma dphi, the two signs of phi (factor 2) and lv = tau r, the integral over
y, z and lv is the integral over sigma, phi, tau and r of 4 pi sigma r^4 P. (i), (ii) and (iii) are lower bounds
of the same probability, for the same triple, level and size, so P >= max( P_i(r^2), P_ii(r^2), P_iii(r^2) ) at
every r. With v = r^2 the integral of r^4 f(r^2) dr is (1/2) * integral of v^(3/2) f(v) dv, and
4 pi (1/2) = (3/(2 pi)) (4 pi^2/3). So the integral is at least the integral of (3/(2 pi)) sigma Sz, which is
J + K by the definition of J in section 7. All parts are integrable: each of the three is at most exp(-v Vh)
where it is positive, so Sz <= (Vh/pi)^(-5/2), and Vh >= pi nu^2 with nu >= max(sigma, 2 tau). QED

Remarks.
- The best of the three bounds is taken at every shape, level and size; this mixes nothing, because all
  three bound one probability.
- Sz is at least (Vh/pi)^(-5/2) - (5/(2 pi)) * integral over Theta_tau of (Vq/pi)^(-7/2) dq, the value that (ii) alone
  gives (the integral of r^6 exp(-c r^2) is (15/16) pi^(1/2) c^(-7/2)).
- A lower bound of P(cluster and charge > lv) for a smaller charge is one for zeta_T as well. What may not
  enter the maximum is a bound of an event that is not inside { cluster and zeta_T > lv }.
- The old term of section 7 is subtracted inside K, and it is taken with the radii of section 7 (no slack).
  There is one charge on a cluster, zeta_T, and J + K is one integral, the lower bound of its mean: J is the
  part of it that the bound of section 7 gives, with the integrand (V3/pi)^(-5/2), and K is what the three bounds
  add; the term subtracted inside K is this integrand, on the same domain and with the same constant. A
  number J made for the charge with slack may not be put beside this K.
- For a lower bound of K the maximum need not be computed. On any set of (sigma, phi, tau) one of the three
  bounds may be used alone, and the set may be cut into boxes: the integral of sigma (Sz - (V3/pi)^(-5/2)) over a
  box is >= 0 and at least the integral of sigma times (the value of Sz for that one bound) minus the integral
  of sigma (V3/pi)^(-5/2). This is the form of Lemma 9A.1.

## 8. The finite statement

**Proposition 8.1.** Cut (0, b0] into slices S_1, .., S_n. Let W_j, A_j, B_j, C_j, J_lo and K_lo be numbers with

    W_j <= integral over S_j of g(x) dx,           A_j >= integral over S_j of m_1(x) dx,
    0 <= B_j <= integral over S_j of m_2(x) dx,    C_j >= integral over S_j of m_3(x) dx,     J_lo <= J,     K_lo <= K,

and let I be a finite set of integers i >= 2. Then, with a = 17/20, b0 = 1/2:

    beta >= 1/4 + sum over j of [ W_j - A_j + max( 0 , max over i in I of ( c2(i) B_j - c3(i) C_j ) ) ] + J_lo + K_lo.

*Proof.* Theorem 7B.5 and (5.1) give beta >= 1/4 + integral_0^{b0} E^0[(r/2)[E_x]] dx + J + K. On a slice S_j
use (6.2) with the same choice for all x of the slice: either the bracket 1 - N, or one i in I. Integrate over
the slice; c2(i) and c3(i) are >= 0, so B_j from below and C_j from above are on the safe side. QED

K >= 0, so K_lo = 0 is allowed; this is the statement of sections 2 to 7 alone.
The vertex part (the sum over the slices) and J_lo are not touched by the new sections: the numbers
certified for them stay as they are.

So a program must give g from below, m_1 from above, m_2 from below, m_3 from above, and J, K from below
(0 is allowed for K). The number
1/4 is exact; pi enters through pref_k and through the areas.

## 9. The evaluation on boxes (ours)

### 9.1 Facts

- **(M1)** psi_k is nonincreasing and convex in u, nondecreasing and concave in d. (F_k' < 0, F_k'' > 0,
  F_k''' < 0: the derivative of psi_k in u is (F_k'(u/pi) - F_k'((u + d)/pi))/pi <= 0, the second one is
  (F_k''(u/pi) - F_k''((u + d)/pi))/pi^2 >= 0; in d they are -F_k'((u + d)/pi)/pi > 0 and -F_k''((u + d)/pi)/pi^2 < 0.)
- **(M2)** With fixed centres, a union of discs grows with every radius. So u grows with every c_j; d grows with
  b and falls with every c_j.
- **(M3)** Nested discs on a ray: for s <= s', B(z(s, t), c(x, s)) lies in B(z(s', t), c(x, s')), because the centre
  moves by s' - s and the radius grows by (s' - s)/a >= s' - s.
- **(M4)** |z(s, t) - z(s, t')| = 2 s sin(|t - t'|/2) <= s |t - t'|.
- **(M5)** c(x, s) and b(x) fall with x.
- **Areas.** The area of a union of discs is taken exactly, from the arcs of its boundary: an arc of the circle
  round (p1, p2) with radius R from the angle th1 to th2, free of the other discs, adds
  (1/2)( R^2 (th2 - th1) + R ( p1 (sin th2 - sin th1) - p2 (cos th2 - cos th1) ) ) (Green's formula). Areas of
  differences and intersections follow from unions: |A minus B| = |A u B| - |B|.

### 9.2 A box

Q = cell_1 x .. x cell_k x [x0, x1] with cell_j = [s_j0, s_j1] x [t_j0, t_j1]. **mu** is the probability measure on Q
with density proportional to s_1 .. s_k (in ds dt dx). Every mean and every share of a box below is taken with
mu. The weight of Q is the integral of s_1 .. s_k over Q, that is (x1 - x0) times the product of
(s_j1^2 - s_j0^2)(t_j1 - t_j0)/2.

For a direction t_jm in the cell and eta_j >= max(t_j1 - t_jm, t_jm - t_j0) put

    inner disc  I_j = B( z(s_j0, t_jm), c(x1, s_j0) - s_j0 eta_j )   (left out if the radius is <= 0),
    outer disc  O_j = B( z(s_j1, t_jm), c(x0, s_j1) + s_j1 eta_j ).

**Lemma 9.1.** For every point of Q: I_j lies in B(z_j, c_j), and B(z_j, c_j) lies in O_j.

*Proof.* Let z_j = z(s, t), c_j = c(x, s) with (s, t) in the cell and x in [x0, x1]. Outer: the centres are at most
(s_j1 - s) + s_j1 eta_j apart (along the ray, then (M4) at the radius s_j1), and c(x, s) <= c(x0, s) =
c(x0, s_j1) - (s_j1 - s)/a <= c(x0, s_j1) - (s_j1 - s). Inner: the centres are at most (s - s_j0) + s_j0 eta_j apart,
and c(x, s) >= c(x1, s) >= c(x1, s_j0) + (s - s_j0). QED

Put

    u_lo = |(union of the I_j) minus B0|,          u_hi = |(union of the O_j) minus B0|,
    d_hi = |D(b(x0)) minus union of the I_j|,      d_lo = |D(b(x1)) minus union of the O_j|.

B0 is the same disc in all four. By Lemma 9.1, (M2) and (M5): u_lo <= u <= u_hi and d_lo <= d <= d_hi on Q, and by (M1)

    psi_k(u_hi, d_lo) <= psi_k(u, d) <= psi_k(u_lo, d_hi)      on Q.                                       (B1)

This holds at every point of Q, also outside Omega_k.

### 9.3 Bounds with the mean of the area

Let alpha(x, s) = |B(z(s, 0), c(x, s)) minus B0|; it depends on x and s only, grows with s by (M3) and falls with
x. Let lambda_ij = |B(z_i, c_i) n B(z_j, c_j) minus B0|; it grows with both discs. Let

    abar_j^lo <= mean of alpha over cell_j x [x0, x1] <= abar_j^hi,
    lbar_ij^lo <= mean of lambda_ij over cell_i x cell_j x [x0, x1] <= lbar_ij^hi

(means with the weight s, as said), and let alpha_j^I, lambda_ij^I be the same areas for the inner discs of the
box (0 if a disc is left out). Put

    G = sum over j of ( abar_j^lo - alpha_j^I ) - sum over i < j of ( lbar_ij^hi - lambda_ij^I ).

**Lemma 9.2 (upper bound, k = 1, 2, 3).** Let u_hi > u_lo and kappa = ( psi_k(u_lo, d_hi) - psi_k(u_hi, d_hi) )/(u_hi - u_lo) >= 0. Then

    mean over Q of psi_k(u, d) <= psi_k(u_lo, d_hi) - kappa * max(0, G).                                   (B2)

*Proof.* For k <= 3 discs, u = sum of alpha_j - sum of lambda_ij + (the area of the common part of three discs
outside B0), and the same holds for the inner discs. The common part of the inner discs lies in that of the
discs. So u - u_lo >= sum (alpha_j - alpha_j^I) - sum (lambda_ij - lambda_ij^I), and the mean of the right side
is >= G, because under mu the pair (z_j, x) has the law with weight s on cell_j x [x0, x1], and the same for
triples (z_i, z_j, x). Also u - u_lo >= 0. By (M1), psi_k(u, d) <= psi_k(u, d_hi), and a convex function lies
below its chord: psi_k(u, d_hi) <= psi_k(u_lo, d_hi) - kappa (u - u_lo) on [u_lo, u_hi]. Take the mean. QED

In a program: the left end of the chord may be any number <= u_lo and the right end any number >= u_hi; in G the
areas alpha_j^I are rounded up and the lambda_ij^I down; kappa and G are rounded down. If the two ends cannot be
told apart, (B1) is used.

**Lemma 9.3 (lower bound, k = 2).** With ubar = min( u_hi , abar_1^hi + abar_2^hi - lbar_12^lo ):

    mean over Q of psi_2(u, d) >= psi_2(ubar, d_lo).                                                     (B3)

*Proof.* psi_2(u, d) >= psi_2(u, d_lo). By Jensen for the convex function psi_2(., d_lo), the mean is at least
psi_2(mean of u, d_lo). For two discs u = alpha_1 + alpha_2 - lambda_12, so the mean of u is <= ubar, and psi_2
falls in u. QED

**Lemma 9.4 (boxes at the edge of the domain).** Let Omega be the set of the points (z_1, .., z_k, x) of Q with
(z_1, .., z_k) in Omega_k(x), and f_lo <= mu(Omega) <= f_up. Then

    mean over Q of [Omega] psi_k <= min( f_up * psi_k(u_lo, d_hi) ,  (B2) - (1 - f_up) * psi_k(u_hi, d_lo) ),
    mean over Q of [Omega] psi_2 >= max( 0 ,  f_lo * psi_2(u_hi, d_lo) ,  (B3) - (1 - f_lo) * psi_2(u_lo, d_hi) ),

where (B2) and (B3) stand for the right sides of these bounds.

*Proof.* The first entries are (B1). For the second ones write [Omega] psi = psi - [not Omega] psi and use (B1)
for the part outside Omega; psi >= 0. QED

f_up and f_lo may be found from sub-boxes. A sub-box on which one condition of Omega_k fails everywhere lies
outside Omega. f_up may be the smallest, over the conditions, of the mu-share of the sub-boxes on which that
condition can hold; f_lo may be 1 minus the sum, over the conditions, of 1 minus the mu-share of the sub-boxes on
which it surely holds. The shares are by mu, not by the number of sub-boxes, unless all sub-boxes have the same
mu-measure.

### 9.4 From boxes to the integrals

Fix a slice S = (x0, x1] and a division of the ring 1 <= s <= m(x1) (all directions) into cells.

- **Different cells.** Suppose every cell has a diameter below c(x1, s_0), with s_0 its lower end; the diameter is
  at most (s_1 - s_0) + s_1 (t_1 - t_0). Then two points of a k-tuple in Omega_k(x), x in S, never lie in one cell,
  because they are at least max(c_i, c_j) >= c(x1, s_0) apart. The integrand and Omega_k are symmetric in the
  points, so the integral over ordered k-tuples is k! times the sum, over the sets of k different cells, of the
  integral over the box of these cells. Hence

      integral over S of m_k(x) dx = (pref_k/4) * sum over sets of k different cells of weight(Q) * mean over Q of [Omega] psi_k.

- **Upper bounds (A_j, C_j).** All boxes of the ring are taken, each with the bound of Lemma 9.4 or of (B1),
  (B2) with f_up = 1. Boxes may reach beyond s = m(x); the bounds hold at every point of Q. The check of the
  diameters is part of the program.
- **Lower bound (B_j).** Any family of boxes with different cells may be taken, each with the lower bound of
  Lemma 9.4; boxes inside the domain use (B3).
- **W_j.** g falls with x (|D(b)| grows with b, and b falls with x), so the value at the right end times the
  length of the slice is a lower bound; finer sub-slices give more.
- **J_lo.** Cells [sigma_0, sigma_1] x [phi_0, phi_1] x [tau_0, tau_1] with sigma_0 >= 1, tau_0 >= 0, phi_1 <= pi and
  phi_0 >= arccos(1/(2 sigma_1)) lie in the domain; the cells that are counted have disjoint interiors. On a cell the factor sigma is at least sigma_0, and V3 is at most the area of
  B(0, R) u B(e_1, R) u B( z(sigma_1, phi_m), rho_z(sigma_1, tau_1) + sigma_1 eta ), R = rho_x(sigma_1, tau_1),
  with phi_m in the cell and eta >= max(phi_1 - phi_m, phi_m - phi_0): by Lemma 7.2, a disc
  B(z(sigma, phi), rho_z(sigma, tau)) of the cell has its centre within (sigma_1 - sigma) + sigma_1 eta of
  z(sigma_1, phi_m) and a radius <= rho_z(sigma_1, tau_1) - 3 (sigma_1 - sigma). (A program that puts the third
  centre elsewhere must add the distance along the ray to the radius.)

### 9.5 Directions

| quantity | side | areas | rounding |
|---|---|---|---|
| W_j | below | D(b) from below | down |
| A_j (k = 1) | above | u from below (inner discs), its mean from below, d from above (inner discs, b at x0) | up |
| B_j (k = 2) | below | u from above (outer discs), its mean from above, d from below (outer discs, b at x1); f_lo | down |
| C_j (k = 3) | above | as A_j; f_up | up |
| J_lo | below | V3 from above | down |
| final sum | below | pi, pref_k, the powers and all sums in the safe direction | down |

### 9.6 The two programs

Both programs use rings s0 -> s0 + h (1 + 3 (s0 - 1)) cut into equal sectors, slices of the level of length 1/128,
the mirror symmetry in the axis through 0 and e_1 (one box of each mirror couple is computed and counted twice),
means and shares with the weight s, and the set I = {2, .., 7} (program 1) or {2, .., 8} (program 2, and readd.py for both) in the sum.
They differ in everything else.

- **Program 1** (cert1/, rules in cert1/README.md). Intervals of doubles with the rounding mode downward;
  pi, square root, arctangent, sine and cosine enclosed by the program itself. Areas of unions of up to 5 discs by
  the arc formula with intervals; where a comparison is not decided, the radii are moved in the safe direction
  and the area is computed again. The centres of the discs are doubles with a proved error bound, which is taken
  off the inner radii and added to the outer radii. Shares from 8 x 8 sub-cells per cell. It stops if a cell is
  not smaller than the least distance of two points of the domain. u_lo and u_hi are areas of unions.
- **Program 2** (cert2/, rules in cert2/README.md). Written from SPEC.md alone, without program 1.
  Its own interval arithmetic and its own area routines for intersections and unions of up to 6 discs (two
  methods, tested against each other and against areas by slices). Every ring has the same number of sectors, so
  that all quantities of two cells come from one table per slice. For k = 3 it does not use the union of three
  discs: u_lo = sum of alpha^I - sum of lambda^I (the common part of three discs is left out) and
  u_hi = sum of alpha^O - sum of lambda^O + the smallest lambda^O; in the same way d_hi takes off only the largest
  covered part of D and d_lo takes off the sum of the covered parts, and is 0 if this is negative (Lemma 9.3
  needs d_lo >= 0: psi_2(., d) is convex for d >= 0 only). These are weaker than the areas of section
  9.2 and on the safe side. G is formed with the same u_lo as the chord. The third disc of a blossom cell is put
  at the upper end of sigma, as in 9.4.

## 9A. The evaluation of K on boxes

This section is the rule that the two programs of section 9B carry out.

### 9A.1 The sum over boxes and sizes

A **box** b is a set [sigma_0, sigma_1] x [phi_0, phi_1] x [tau_0, tau_1] with sigma_0 >= 1, tau_0 >= 0,
phi_0 >= arccos(1/(2 sigma_1)), phi_1 <= pi. For a function f on b write

    wt_b = integral over b of sigma dtau dphi dsigma = (sigma_1^2 - sigma_0^2)(phi_1 - phi_0)(tau_1 - tau_0)/2,
    mn_b[f] = (1/wt_b) * integral over b of sigma f dtau dphi dsigma        (the mean over b with the weight sigma).

For a size v > 0 put

    Q2(v) = Q2(sigma, phi, tau; v) = integral over q in Theta_tau of exp( -v Vq(q) ) dq,
    Q3(v) = Q3(sigma, phi, tau; v) = integral over q in Theta_tau of exp( -v So(q) ) dq,

so that P_ii(v) = exp(-v Vh) - v Q2(v) and P_iii(v) = exp( -v (Vh + Q3(v)) ). Q2 and Q3 fall when v grows, and
they are convex in v (integrals of functions exp(-v c) with c >= 0).

**Lemma 9A.1.** Let the boxes b have disjoint interiors, let 0 < v_0 < v_1 < .. < v_n be sizes, and for each box
let numbers be given with

    Ah_b >= mn_b[ Vh ],        X2_b(j) >= mn_b[ Q2(v_j) ],        X3_b(j) >= mn_b[ Q3(v_j) ]        (j = 0, .., n - 1),
    old_b >= integral over b of sigma (V3/pi)^(-5/2) dtau dphi dsigma.

For j = 0, .., n - 1 put

    pc2_b(j) = integral over v in [v_j, v_(j+1)] of v^(3/2) ( exp(-v Ah_b) - v X2_b(j) ) dv,
    pc3_b(j) = integral over v in [v_j, v_(j+1)] of v^(3/2) exp( -v (Ah_b + X3_b(j)) ) dv.

Then

    K >= (3/(2 pi)) * sum over b of max( 0 , (4 pi^2/3) wt_b * sum over j of max( pc2_b(j) , pc3_b(j) ) - old_b ).

In place of pc2_b(j) and pc3_b(j) any smaller numbers may be taken, for example

    pc3_b(j) >= v_j^(3/2) ( exp(-c v_j) - exp(-c v_(j+1)) )/c        with c = Ah_b + X3_b(j),
    pc2_b(j) >= v_j^(3/2) ( exp(-Ah_b v_j) - exp(-Ah_b v_(j+1)) )/Ah_b - (2/7) X2_b(j) ( v_(j+1)^(7/2) - v_j^(7/2) ).

*Proof.* The integrand of K is sigma (Sz - (V3/pi)^(-5/2)) >= 0 (section 7B.3), and the boxes lie in the domain
of K, so K is at least (3/(2 pi)) times the sum over b of max(0, wt_b mn_b[Sz] - old_b). It remains to bound
mn_b[Sz] = (4 pi^2/3) * integral over v of v^(3/2) mn_b[ max(P_i, P_ii, P_iii)(v) ] dv from below. The mean of a
maximum is at least the maximum of the means, and P_iii > 0. Let v be in [v_j, v_(j+1)].
- (iii). exp is convex, so by Jensen's inequality for the mean mn_b:
  mn_b[P_iii(v)] >= exp( -v ( mn_b[Vh] + mn_b[Q3(v)] ) ) >= exp( -v ( Ah_b + X3_b(j) ) ), because Q3(v) <= Q3(v_j).
- (ii). mn_b[P_ii(v)] = mn_b[exp(-v Vh)] - v mn_b[Q2(v)] >= exp(-v Ah_b) - v X2_b(j), by Jensen for the first term
  and Q2(v) <= Q2(v_j) for the second.
So mn_b[max(..)(v)] is at least the larger of the two right sides, and at least 0. The integral over the piece
of the larger of two functions is at least the larger of their two integrals. The sizes below v_0 and above
v_n add something >= 0 and are left out. The two simpler bounds use v^(3/2) >= v_j^(3/2) for the positive parts
and the exact integral of v^(5/2). QED

**Lemma 9A.1a (pieces from chords).** In the setting of Lemma 9A.1 let X2_b(j) and X3_b(j) be given for j = 0, .., n
and nonincreasing in j. (They can be made so: put the least of X_b(0), .., X_b(j) in the place of X_b(j). This is
right, because mn_b[Q(v_j)] <= mn_b[Q(v_i)] <= X_b(i) for i <= j.) On [v_j, v_(j+1)] let ch2 and ch3 be the linear
functions with the values X2_b(j), X2_b(j+1) and X3_b(j), X3_b(j+1) at the two ends. Cut the piece into parts
[lo, hi] with the middle md = (lo + hi)/2, and put for each part

    pt3 = (hi - lo) (lo hi)^(3/4) exp( -md ( Ah_b + ch3(md) ) ),
    pt2 = (hi - lo) ( (lo hi)^(3/4) exp( -md Ah_b ) - ch2(lo) hi^(5/2) ).

Then the sum over all parts of all pieces of max(pt2, pt3) may stand in Lemma 9A.1 in the place of the sum
over j of max(pc2_b(j), pc3_b(j)).

*Proof.* By the proof of Lemma 9A.1 it is enough to show, for a part [lo, hi] of the piece [v_j, v_(j+1)], that the
integral over the part of v^(3/2) exp(-v (Ah_b + mn_b[Q3(v)])) is at least pt3, and that of
v^(3/2) (exp(-v Ah_b) - v mn_b[Q2(v)]) at least pt2.
mn_b[Q3(v)] and mn_b[Q2(v)] are convex in v, so on the piece each lies below its own chord, and that chord lies
below ch3 or ch2, whose end values are not smaller.
- pt3. Put cc(v) = Ah_b + ch3(v), a linear function that does not grow. Then k(v) = -v cc(v) is convex, so it
  lies above its tangent tg at md. The function v^(3/2) exp(tg(v)) is log-concave; so on the part it lies
  above the function that is log-linear between its two end values f_lo, f_hi, whose integral is (hi - lo) times
  the logarithmic mean of f_lo and f_hi, and this mean is at least (f_lo f_hi)^(1/2) = (lo hi)^(3/4) exp(tg(md))
  = (lo hi)^(3/4) exp(k(md)) (tg is linear, and tg(md) = k(md)).
- pt2. The same argument with cc = Ah_b constant gives the first term. For the second, on the part
  mn_b[Q2(v)] <= ch2(v) <= ch2(lo) (ch2 does not grow) and v^(5/2) <= hi^(5/2). QED

**Lemma 9A.1b (sizes between the sizes).** Let X3_b(j) >= mn_b[Q3(v_j)] and X3_b(j+1) >= mn_b[Q3(v_(j+1))], and let
v = (1 - pos) v_j + pos v_(j+1) with 0 < pos < 1. Then

    mn_b[ Q3(v) ] <= X3_b(j)^(1 - pos) * X3_b(j+1)^pos,

and the same holds for Q2 with X2. So further sizes may be put between the sizes, with these numbers as their
bounds, and Lemma 9A.1a applied to the longer list; no integral over q is computed anew.

*Proof.* mn_b[Q3(v)] is the integral of exp(-v c) against a measure >= 0 (c = So(q), over the places q of Theta_tau
and the points of b with the weight sigma/wt_b). exp(-v c) = exp(-v_j c)^(1 - pos) exp(-v_(j+1) c)^pos, so by Hoelder's
inequality with the exponents 1/(1 - pos) and 1/pos the integral is at most
mn_b[Q3(v_j)]^(1 - pos) mn_b[Q3(v_(j+1))]^pos, and this grows with each factor. QED

The left value in the place of the chord. Let the X3_b(j) be nonincreasing in j and gg(v) = X3_b(j)^(1 - pos) X3_b(j+1)^pos
on [v_j, v_(j+1)], pos = (v - v_j)/(v_(j+1) - v_j). Then mn_b[Q3(v)] <= gg(v), and gg does not grow. So on a part [lo, hi] of
the piece mn_b[Q3(v)] <= gg(lo), and by the last step of the proof of Lemma 9A.1a the part may count with

    (hi - lo) (lo hi)^(3/4) exp( -md ( Ah_b + gg(lo) ) ),        and for (ii) with        (hi - lo) ( (lo hi)^(3/4) exp( -md Ah_b ) - gg2(lo) hi^(5/2) ),

gg2 the same function made from the X2_b(j); the larger of the two, and never a negative number. With many
parts this form gives more than the chord (section 11).

What a program must respect.
- **Every box is optional, and so is every piece.** A box that comes out negative adds 0; then J + K keeps for
  this box only what J has: the old term of section 7, taken with the radii of section 7 (no slack), is the
  floor. old_b must be a bound of that same old term.
- **Means, not largest values.** The numbers Ah_b, X2_b(j), X3_b(j) are bounds of means over the box. That is
  what a sum over cells with shares gives (9A.5), and it is enough for the lemma in this form. A product form
  exp(-v A)(1 - v X) is **not** covered by the lemma. It belongs to the relative integral
  Qr(v) = integral over q in Theta_tau of exp( -v (Vq(q) - Vh) ) dq, for which P_ii = exp(-v Vh)(1 - v Qr), and not to
  Q2. With an upper bound A of Vh it is a lower bound of P_ii on the box if X is at least the largest value of
  Qr on the box and 1 - v X >= 0; with a bound X of the mean of Qr only if 1 - v Qr >= 0 on the whole box (the
  mean of a product is not the product of the means). In the form of the lemma no sign has to be watched.
- **The best per piece.** The better of (ii) and (iii) may be taken for each box and each piece of sizes
  separately; both bound the mean of the same probability.
- **Chords** are those of the upper bounds at both ends, after these were made nonincreasing (Lemma 9A.1a).
- **A part of a box.** The numbers of Lemma 9A.1 may be made for a box b' inside b (with wt and mn of b'); the
  integrand sigma Sz is >= 0 on the rest. But old_b must cover all of b.
- **One loop for all sizes.** The geometry of a cell does not depend on the size. If v_(j+m) = 2 v_j for all j
  (for example v_j = v_0 2^(j/4), m = 4), then exp(-v_(j+m) c) = exp(-v_j c)^2: for each exponent c of a cell
  the exponentials at the m smallest sizes are computed and the others come by squaring, upper bounds
  rounded up and lower bounds rounded down. Squaring goes upward only. A bound that overflows is useless and
  the other bound of the cell is taken; a lower bound that falls to 0 is still a lower bound.
- **Which sizes.** The window [v_0, v_n] is a free choice: sizes outside it are left out, which is safe because
  the integrand is >= 0. For a constant exponent c the part of the integral over v outside [0.1/c, 10/c] is
  0.2 per cent. A window from 0.03/c' to 25/Ah_b, with c' an estimate of the largest Ah_b + X3_b(j) and
  v_j = v_0 2^(j/4), has about 40 sizes; in the boxes of section 11 it lost less than 0.01 per cent.
- **The variable sigma^2/2.** With sq = sigma^2/2 in the place of sigma the measure sigma dsigma dphi dtau is the
  volume in (sq, phi, tau). Then wt_b is the volume of the box, mn_b is a plain mean, and the cell rule of 9A.5
  is used without the weight: Mv is the last line of Lemma 9A.3a, the factors sigma_top in (i) and sigma_bot in
  (ii) are replaced by 1, and the term with chi_1 in Ah_b (9A.6) falls away. Three more things change with the
  variable: the middle of a
  cell is the middle in sq, which is sigma = ((sigma_0^2 + sigma_1^2)/2)^(1/2) and not the middle in sigma; the
  derivative by sq is the derivative by sigma divided by sigma (as intervals); and the share of Lemma 9A.5
  takes the gradient by sq.

The integrals mn_b[Q2(v_j)] and mn_b[Q3(v_j)] are integrals over the five variables (sigma, phi, tau, q_1, q_2). The
plane of q is cut into cells; a 5-box is b times a cell. The factor [q in Theta_tau] is handled in 9A.5.

### 9A.2 Two lemmas

**Lemma 9A.2 (the derivative of the area of a union).** Let discs i = 1, .., n have the centres ctr_i and the radii
R_i > 0, no two circles equal. Let Fr_i be the set of the angles theta for which ctr_i + R_i (cos theta, sin theta)
lies in no other open disc (the free part of circle i), and

    L_i = R_i |Fr_i|,        N_i = R_i * integral over Fr_i of (cos theta, sin theta) dtheta.

Then the area of the union is a C^1 function of the centres and the radii, with

    d|union| = sum over i of ( L_i dR_i + N_i . dctr_i ),        |union| = (1/2) sum over i of ( R_i L_i + ctr_i . N_i ).

*Proof.* Call a position generic if no two circles touch and no three pass through one point. There the
boundary of the union is the free arcs, its outer normal on circle i is n = (cos theta, sin theta), and the
point ctr_i + R_i n moves outward at the speed dR_i + n . dctr_i; integrating over the arc length R_i dtheta gives
the first formula. The area is (1/2) times the integral of P . n over the boundary, with P = ctr_i + R_i n: the
second formula (it is the formula of 9.1). Now:
- the arc of circle i covered by disc j has the direction of ctr_j - ctr_i and the half width
  arccos(clamp(cs)), cs = (|ctr_j - ctr_i|^2 + R_i^2 - R_j^2)/(2 |ctr_j - ctr_i| R_i), clamp to [-1, 1]. The half
  width is continuous where the two circles are not equal (near ctr_j = ctr_i it is constant, 0 or pi);
- the measure of a union of arcs, and the integral of (cos, sin) over it, change by at most the sum of the
  moves of the ends. So L_i and N_i are continuous on the whole domain;
- the area is locally Lipschitz, and the positions that are not generic are a null set.
A locally Lipschitz function whose gradient agrees almost everywhere with a continuous field is C^1 with that
gradient (integrate along almost every segment, then use continuity). QED

At a tangency the gradient is continuous but not Lipschitz. This makes the enclosures below wide in boxes
that contain a tangency; it does no harm to their validity.

**Lemma 9A.2a (the derivative of a disc minus three discs).** Let the discs u = 0, e_1, z have the centres u and
the radii t_u > 0, and let a fourth disc have the centre q and the radius rho > 0; no two of the four circles
equal. Let Fr_q be the free part of circle q among the four discs (Lemma 9A.2), and for each u let **Ps_u be the
set of the angles theta for which the point u + t_u (cos theta, sin theta) lies in neither of the two other discs
of T and inside the open disc B(q, rho)**. Put

    L_q = rho |Fr_q|,   N_q = rho * integral over Fr_q of (cos theta, sin theta) dtheta,
    Lp_u = t_u |Ps_u|,   Np_u = t_u * integral over Ps_u of (cos theta, sin theta) dtheta.

Then S = | B(q, rho) minus the three discs B(u, t_u) | is a C^1 function of the centres and radii, with

    dS = L_q drho + N_q . dq - sum over u of ( Lp_u dt_u + Np_u . du ),
    S = (1/2) ( rho L_q + q . N_q - sum over u of ( t_u Lp_u + u . Np_u ) ).

*Proof.* S = |the union of the four discs| - |the union of the three|. Apply Lemma 9A.2 to both. Circle q is in
the first union only. On circle u the free part among the four discs lies in the free part among the three,
and the difference of the two is Ps_u. QED

**Lemma 9A.3 (mean value form).** Let f be Lipschitz on a box Q of R^k with the middle point mid and the widths
h_j, and let [lo_j, hi_j] contain the partial derivative of f by the j-th variable at almost every point of Q. Let
chi_j be any numbers and w_j >= max(hi_j - chi_j, chi_j - lo_j). Then for every point x of Q

    | f(x) - f(mid) - sum_j chi_j (x_j - mid_j) | <= sum_j w_j |x_j - mid_j|.

If the first variable is sigma > 0 on Q, with the middle value sigma_mid and the width h_1:

    mean over Q of sigma f <= sigma_mid f(mid) + chi_1 h_1^2/12 + sigma_mid * sum_j w_j h_j/4,
    mean over Q of sigma f >= sigma_mid f(mid) + chi_1 h_1^2/12 - sigma_mid * sum_j w_j h_j/4

(means with the uniform measure on Q; in this section x is a point of a box, not a level).

*Proof.* For almost every x the gradient exists, with the j-th component in [lo_j, hi_j], at almost every point
of the segment from mid to x (polar coordinates round mid). Then f(x) - f(mid) - chi . (x - mid) is the integral
along the segment of (gradient - chi) . (x - mid), and every component of gradient - chi is at most w_j in size.
By continuity the inequality holds for every x. For the means write dev = sigma - sigma_mid: the mean of sigma is
sigma_mid; the mean of sigma chi_1 dev is chi_1 h_1^2/12; the mean of sigma chi_j (x_j - mid_j) is 0 for j > 1; the
mean of sigma |x_j - mid_j| is sigma_mid h_j/4 for j > 1, and for j = 1 it is the mean of (sigma_mid + dev)|dev|,
again sigma_mid h_1/4, because dev |dev| is odd. QED

For f = f0 + chi . (x - mid) + sum w_j |x_j - mid_j| the line from above is an equality, and with - in the place
of + before the sum the line from below.

**Lemma 9A.3a (second order form for an exponential).** In the setting of Lemma 9A.3, with the first variable
sigma > 0 and sigma_top its largest value on Q, put

    ee = sum_j w_j h_j/4,        mm = sum_j chi_j^2 h_j^2/12 + sum_j w_j^2 h_j^2/48 + ee^2,        spr = sum_j ( |chi_j| + w_j ) h_j/2.

Then |f - f(mid)| <= spr on Q, and for every v > 0, with Ec = exp(-v f(mid)),

    mean over Q of sigma exp(-v f)  <=  sigma_mid Ec + v Ec ( sigma_mid ee - chi_1 h_1^2/12 ) + sigma_top v^2 Ec exp(v spr) mm/2.

Without the weight: the mean over Q of exp(-v f) is at most Ec + v Ec ee + v^2 Ec exp(v spr) mm/2.

*Proof.* Write xi = x - mid and dn = chi . xi - sum_j w_j |xi_j|. By Lemma 9A.3, f >= f(mid) + dn and
|f - f(mid)| <= sum_j (|chi_j| + w_j)|xi_j| <= spr; also |dn| <= spr. The function exp(-v c) falls in c, and its second
derivative v^2 exp(-v c) falls as well, so by Taylor's formula at f(mid), with a point between f(mid) and
f(mid) + dn, which is >= f(mid) - spr,

    exp(-v f) <= exp(-v (f(mid) + dn)) <= Ec - v Ec dn + v^2 Ec exp(v spr) dn^2/2.

Multiply by sigma = sigma_mid + xi_1 > 0 and take the mean; in the last term sigma <= sigma_top. The xi_j are
independent and symmetric with the mean of |xi_j| = h_j/4 and of xi_j^2 = h_j^2/12. So the mean of sigma dn is
chi_1 h_1^2/12 - sigma_mid ee (the mean of xi_1 |xi_j| is 0 for every j), and the mean of dn^2 is mm: the mixed
terms chi_i xi_i w_j |xi_j| have the mean 0 for all i and j, and the mean of (sum_j w_j |xi_j|)^2 is
sum_j w_j^2 h_j^2/12 + sum over j != k of w_j w_k h_j h_k/16 = ee^2 + sum_j w_j^2 h_j^2/48. The line without the
weight is the same with sigma replaced by 1. QED

The right side is called Mv in 9A.5. For f = f0 + chi . xi - sum w_j |xi_j| only Taylor's formula and the step
sigma <= sigma_top lose. sigma_top cannot be replaced by sigma_mid, and no term can be left out (section 11). With rounding: f(mid) is an interval; Ec is taken from its lower end in
the first and third term, and in the second term from the lower end if the bracket is >= 0 and from the upper
end if it is negative.

### 9A.3 The discs

The variables are (sigma, phi, tau, q_1, q_2). The kink of Yz is at sigma = a/(a - b0) = 17/7; Yz' = (1 + a)/2 = 37/40
below it and (1 + b0)/2 = 3/4 above it. sigma' = (1 + sigma^2 - 2 sigma cos phi)^(1/2) > sigma > 1 on the domain, with

    the derivative of sigma' by sigma = (sigma - cos phi)/sigma',        by phi = sigma sin(phi)/sigma'.

The constants of the two near points and their derivatives:

| constant | value | by sigma | by phi | by tau |
|---|---|---|---|---|
| Yc_0 | 1 + Yz - sigma' | Yz' - (sigma - cos phi)/sigma' | -sigma sin(phi)/sigma' | 0 |
| Yc_1 | 1 + Yz - sigma | Yz' - 1 (plane: -3/40 below 17/7, -1/4 above) | 0 | 0 |
| nu_0 | 2 (Yc_0 + tau) | twice that of Yc_0 | twice that of Yc_0 | 2 |
| nu_1 | 2 (Yc_1 + tau) | 2 Yz' - 2 (plane: -3/20, -1/2) | 0 | 2 |

Yc_0, Yc_1, nu_0 and nu_1 can be zero or negative, and nu_0, nu_1 can be below 1. **No program may divide by them
or take them as radii.** The radii that are used are s_0, s_1 and nu, and they are >= sigma >= 1.

| disc | centre | radius | derivatives of the radius | derivatives of the centre |
|---|---|---|---|---|
| 0 | (0, 0) | s_0 = max(sigma, nu_0) | where sigma > nu_0: 1 by sigma, 0 by phi and tau; else those of nu_0 | none |
| 1 | (1, 0) | s_1 = max(sigma, nu_1) | where sigma > nu_1: 1 by sigma, 0 by tau; else those of nu_1 | none |
| z | sigma (cos phi, sin phi) | nu = 2 Yz + 2 tau | by sigma: 2 Yz'; by tau: 2 | by sigma: (cos phi, sin phi); by phi: sigma (-sin phi, cos phi) |
| q | (q_1, q_2) | rho_q | below | by q_1: (1, 0); by q_2: (0, 1) |

For u = 0, e_1, z let dir_u = (q - u)/d_u. The derivatives of d_u are: by q: dir_u; and for u = z also by sigma:
-dir_z . (cos phi, sin phi), by phi: -sigma dir_z . (-sin phi, cos phi). Write gamma_u = d_u - Yc_u (Yc_z = Yz) and
H_u = d_u - a r_u (r_u = 1, 1, sigma), and br_1 = 2 (gamma - tau)/(1 + b0), br_2 = (2 (gamma - tau) - H)/a, so that
rho_q = max(br_1, br_2). Where gamma = gamma_u and H = H_v:

    grad br_1 = 2 ( grad gamma_u - grad tau )/(1 + b0),        grad br_2 = ( 2 ( grad gamma_u - grad tau ) - grad H_v )/a.

Unlike in the charge without slack, gamma_0 and gamma_1 depend on sigma, and gamma_0 on phi, through Yc_0 and Yc_1.

**Kinks.** s_0, s_1, Yz, gamma, H and rho_q are Lipschitz and piecewise smooth; the kinks (sigma = nu_0, sigma = nu_1,
sigma = 17/7, gamma_u = gamma_v, H_u = H_v, br_1 = br_2) are null sets in the five variables. Over a box a derivative
is enclosed by the hull of all branches that can be active on the box: both branches of s_0 if the box meets
sigma = nu_0, the same for s_1; both values of Yz' if it meets sigma = 17/7 (this kink enters nu, nu_0, nu_1 and all
three gamma_u); the branch br_1 if br_1 can be >= br_2 on the box, br_2 if br_2 can be >= br_1; the point u for gamma
if the lower bound of gamma_u is at most the least of the upper bounds of the gamma_v, and the same for H. Also
2 gamma - H = min over u of max over v of (2 gamma_u - H_v) (a sum of a function of u and a function of v), and in
the term v = u the distance d_u has the coefficient 1: 2 gamma_u - H_u = d_u - 2 Yc_u + a r_u. Value and gradient of
this term are taken in that form.

By Lemma 9A.2 and the chain rule, Vq and Vh are Lipschitz in the five variables where rho_q > 0, and almost
everywhere

    the derivative of Vq by the j-th variable = sum over the four discs of ( L_i * (derivative of R_i) + N_i . (derivative of ctr_i) ),

the same for Vh with the three discs 0, 1, z, and for V3 with the radii rho_x, rho_x, rho_z of section 7 (their
kinks by the hull as well).

**The area So.** So(q) is the area S of Lemma 9A.2a with rho = rho_q and the radii t_u(q) of Lemma 7B.4. Write
lw_u = nu_u/2 + (1 + b0) rho_q/2 = Yc_u + tau + (1 + b0) rho_q/2 (Yc_z = Yz, nu_z = nu), so that

    t_u(q) = max( sigma , nu_u , lw_u )   for u = 0, e_1,        t_z(q) = max( nu , lw_z );        all t_u >= sigma >= 1.

| radius | by sigma, by phi | by tau | by q |
|---|---|---|---|
| lw_u | those of Yc_u plus (1 + b0)/2 times those of rho_q | 1 + (1 + b0)/2 times that of rho_q | (1 + b0)/2 times that of rho_q |
| t_u | the hull of the terms of the maximum that can be active: (1, 0, 0, 0, 0) for sigma, the gradient of nu_u, the gradient of lw_u | | |

On a box a term of a maximum can be active if its upper end is at least the largest lower end of the terms;
the interval of the maximum is [the largest lower end, the largest upper end]. Where u is the point of gamma
and br_1 is the branch of rho_q, lw_u = d_u: circle u then passes through q. This is no tangency and does no
harm. By Lemma 9A.2a and the chain rule, where rho_q > 0, So is Lipschitz in the five variables and almost
everywhere

    the derivative of So by the j-th variable = L_q * (that of rho_q) + N_q . (that of q) - sum over u of ( Lp_u * (that of t_u) + Np_u . (that of u) ),

where only the centre z moves, as in the table of the discs. The value of So at a point: the second formula
of Lemma 9A.2a, or two areas of unions: four discs from below and three from above for the lower end
So(mid)-, four from above and three from below for the upper end So(mid)+. In a cell where no
enclosure is made, So >= 0 is always right (the cell then counts with exp(0) = 1).

### 9A.4 The free arcs over a box

Given: for each disc i an interval vector for ctr_i and an interval [R_i-, R_i+] with R_i- > 0 for R_i, valid on the
box. For circle i and each other disc j:

1. Dij = ctr_j - ctr_i as an interval vector, with dist- <= |Dij| <= dist+ and dist- > 0; Dij_c a point of Dij and
   sp a bound of the distance from Dij_c to the points of Dij; theta_c a direction, and ang a bound of the angle
   between theta_c and every point of Dij (arcsin(sp/|Dij_c|) plus the angle between theta_c and Dij_c, if
   sp < |Dij_c|; else pi).
2. [cs-, cs+] an enclosure of (|Dij|^2 + R_i^2 - R_j^2)/(2 |Dij| R_i); hw- = arccos(clamp(cs+)),
   hw+ = arccos(clamp(cs-)). (A point of circle i at the angle theta from the direction of Dij lies in the open
   disc j exactly when cos theta > cs.)
3. The sure cover is the arc round theta_c with the half width max(0, hw- - ang), its ends rounded inward; the
   possible cover is the arc round theta_c with the half width min(pi, hw+ + ang), its ends rounded outward.
4. Fr- = the circle minus the possible covers of all j; Fr+ = the circle minus the sure covers of all j.
5. len- <= |Fr-|, len+ >= |Fr+|, gap = len+ - len-, and nv- an enclosure of the integral of (cos, sin) over Fr-.

**Lemma 9A.4.** At every point of the box: Fr- lies in Fr_i and Fr_i lies in Fr+;

    R_i- len- <= L_i <= R_i+ len+,        N_i lies in [R_i-, R_i+] * ( nv- + [-gap, gap]^2 ),   and no component of N_i exceeds 2 R_i+ in size.

*Proof.* The arc covered by j has a direction within ang of theta_c and a half width in [hw-, hw+], so it
contains the sure cover and lies in the possible cover. Take complements. N_i/R_i - (the integral over Fr-) is
the integral of a unit vector over Fr_i minus Fr-, a set of measure <= |Fr+| - |Fr-|. The integral of cos over
any set of angles is at most 2. QED

**The arcs Ps_u over a box (Lemma 9A.4a).** For circle u and the three other discs (the two of T, and q) let steps
1 to 3 give the sure and the possible covers. Put

    Ps- = the sure cover by disc q, minus the possible covers by the two other discs of T,
    Ps+ = the possible cover by disc q, minus the sure covers by the two other discs of T.

Then at every point of the box Ps- lies in Ps_u and Ps_u lies in Ps+, and with len-, len+, gap and nv- of step 5
for these two sets: t_u- len- <= Lp_u <= t_u+ len+, and Np_u lies in [t_u-, t_u+] * ( nv- + [-gap, gap]^2 ), no component
above 2 t_u+ in size. (Proof: as for Lemma 9A.4; a point of circle u is in Ps_u exactly when it is in the cover
by q and in neither of the two other covers.) With a routine "circle minus a list of covers": the outside of
disc q is a cover round the opposite direction, theta_c + pi, with the half width pi minus that of the cover by
q; so Ps- is the circle minus that cover with the sure half width of q and minus the possible covers of the
two others, and Ps+ the same with sure and possible exchanged. A cover of half width >= pi leaves nothing, and
one of half width <= 0 is left out.

**Fallback.** If a step cannot be done for a pair (dist- = 0, R_i- <= 0 or R_j- <= 0, a rounding that fails), the
sure cover of that pair is empty and its possible cover is the whole circle. This is always valid. If the
lower bound of rho_q is <= 0 on the box: the fallback for the three pairs with the disc q, and 0 <= L_q <= R_q+ len+.
No decision of a program depends on the order of two uncertain angles: the arcs of step 3 have fixed ends.
2 pi is enclosed like every other number (the split of an arc at 2 pi, the length of the whole circle).

### 9A.5 The cells of q

**The outer radii.** For u = 0, e_1, z put (r_u = 1, 1, sigma; nu_z = nu; s_z = nu)

    Ro_u = max( s_u , min( nu_u/(1 - b0) , (nu_u - a r_u)/(1 - a) ) ).

Theta_tau lies in B(0, Ro_0) u B(e_1, Ro_1) u B(z, Ro_z): the proof of Lemma 7A.4 (4) shows d_u < min( nu_u/(1 - b0),
(nu_u - a r_u)/(1 - a) ) for the point u of gamma(q) (see the end of 7B.2). Ro_u = s_u when nu_u <= 0, and Ro_u is
at most the radius rho_x or rho_z of section 7 (nu_0 < nu_1 < 1 + 2 tau, and Ro_z = rho_z).

**Lemma 9A.5a (the discs of a box).** Let b = [sigma_0, sigma_1] x [phi_0, phi_1] x [tau_0, tau_1] be a box, phi_m its
middle angle, eta = (phi_1 - phi_0)/2 and zm = sigma_1 (cos phi_m, sin phi_m). Put

    Yc_1^- = 1 + Yz(sigma_1) - sigma_1,        Yc_1^+ = 1 + Yz(sigma_0) - sigma_0,
    Yc_0^- = 1 + Yz(sigma_0) - sigma'(sigma_1, phi_1),        Yc_0^+ = 1 + Yz(sigma_1) - sigma'(sigma_0, phi_0),

and for u = 0, e_1: nu_u^+ = 2 (Yc_u^+ + tau_1), s_u^+ = max(sigma_1, nu_u^+), s_u^- = max(sigma_0, 2 (Yc_u^- + tau_0)),
Ro_u^+ = max( s_u^+ , min( nu_u^+/(1 - b0) , (nu_u^+ - a)/(1 - a) ) ); and nu^+, Ro_z^+ the values of nu and Ro_z at
(sigma_1, tau_1), nu^- the value of nu at (sigma_0, tau_0). Then at every point of b:
1. Yc_u^- <= Yc_u <= Yc_u^+, s_u^- <= s_u <= s_u^+ and Ro_u <= Ro_u^+ for u = 0, e_1; nu^- <= nu <= nu^+ and Ro_z <= Ro_z^+;
2. Lambda u Delta_tau lies in B(0, s_0^+) u B(e_1, s_1^+) u B(zm, nu^+ + sigma_1 eta);
3. Theta_tau lies in B(0, Ro_0^+) u B(e_1, Ro_1^+) u B(zm, Ro_z^+ + sigma_1 eta).

*Proof.* Yz grows with sigma; sigma' grows with sigma and with phi (its derivatives in 9A.3 are > 0 and >= 0);
Yc_1 falls with sigma (Yz' < 1). This gives the four ends, and with them those of nu_u and s_u. Ro_u grows with
nu_u. nu has the slope 2 Yz' >= 1 in sigma, and so have nu/(1 - b0) and (nu - a sigma)/(1 - a) (2 Yz' - a >= 1 - a), hence
Ro_z; all grow with tau. So for a point of b the disc of z with the radius nu or Ro_z lies in the disc round
sigma_1 (cos phi, sin phi) with the radius at (sigma_1, tau_1), because the centre moves by sigma_1 - sigma and the radius
grows by at least that; and this centre is within sigma_1 eta of zm. The discs round 0 and e_1 have fixed
centres. QED

Unlike in section 9, the radii round 0 and e_1 are not the same and they can fall when sigma grows; that
is why the ends are taken from the intervals of Yc_0 and Yc_1 and not from one corner of the box.

**The cells.** The squares of q cover the three discs of Lemma 9A.5a (3). A cell is Q = b' times a square, b' a
box inside b (b itself or a part of it), with the middle mid and the widths h_j. Let enclosures on Q be given
for d_u, the radii s_0, s_1, nu, for rho_q (with the form of 9A.3 for the term v = u) and for delta(q); lower ends
are marked -, upper ends +. sigma_bot and sigma_top are the ends of sigma on Q.

- **Outside.** The cell adds 0 if one of these holds: d_u+ < (the lower end of the radius of disc u) for some
  u in {0, e_1, z} (then q is in Lambda u Delta_tau at every point of Q); d_u- >= Ro_u^+ of the cell for all u (then
  q is outside the three discs that hold Theta_tau); rho_q- >= delta+.
- **The share** of a cell is an upper bound of the part of Q, by volume, on which q is in Theta_tau (share = 1 is
  always right). It comes from Lemma 9A.5 with one of the functions con = d_u - (radius of disc u) (q is
  outside disc u where con > 0) or con = delta(q) - rho_q (rho_q < delta(q) where con > 0); they are Lipschitz on Q,
  also where rho_q <= 0, with the gradients of 9A.3 (delta(q) = min d_u: the hull over the u that can be nearest).
  With several of them, the least share. A cell may also be cut and its parts classified again.
- **Two numbers of a cell.** If rho_q- > 0 and all d_u- > 0 on Q, the enclosures of the five derivatives of So
  exist (9A.3, 9A.4); with chi_j, w_j from them and ee, mm, spr of Lemma 9A.3a put

      So_low = max( 0 , So(mid)- - spr ),        So_high = So(mid)+ + spr.

  Else So_low = 0, and there is no So_high. So_low <= So <= So_high on Q. So_low = 0 is always allowed.
- **The bound of a cell** for the size v is the least of

      (i)    |Q| * share * sigma_top * exp( -v So_low ),
      (ii)   |Q| * ( Mv - (1 - share) * sigma_bot * exp( -v So_high ) ),        only if rho_q- > 0 and all d_u- > 0 on Q,

  where Mv is the right side of Lemma 9A.3a for f = So. It is added to the sum Sum3_b(j) for v = v_j.

**Lemma 9A.5b.** (i) and (ii) are upper bounds of the integral of sigma exp(-v So) over the part of Q on which q
is in Theta_tau. If the cells cover the product of b and the three discs of Lemma 9A.5a (3) (the parts b' cover b,
and over each part the squares cover the discs), then with a lower bound wt_b^- of wt_b

    X3_b(j) = Sum3_b(j)/wt_b^-   is at least   mn_b[ Q3(v_j) ].

*Proof.* (i): on that part sigma <= sigma_top and So >= So_low, and its volume is at most share |Q|. (ii): where
rho_q > 0 the function sigma exp(-v So) is defined and positive on all of Q; its integral over Q is at most
|Q| Mv by Lemma 9A.3a; on the rest of Q it is at least sigma_bot exp(-v So_high), and the rest has at least the
volume (1 - share) |Q|. For the sum: wt_b mn_b[Q3(v_j)] is the integral of sigma exp(-v_j So) over the points of b
and the places q of Theta_tau; every such pair lies in a cell by Lemma 9A.5a (3), a cell that is outside holds
none, and every other cell counts at least its part. The sum is >= 0, so the division by a lower bound of
wt_b does not lower it. QED

For X2 the same rule holds with Vq in the place of So: the enclosures of the derivatives of Vq are those of
Lemma 9A.2 for the four discs with the radii s_0, s_1, nu, rho_q, and Vq >= Vh gives a lower bound that needs no
enclosure. The sums over cells bound the means mn_b[Q2(v_j)] and mn_b[Q3(v_j)], which is what Lemma 9A.1 asks,
and not the largest values of Q2 and Q3 over the box.

The rule of this section was first run in floats (section 11): the formula of Lemma 9A.3a on its extremal
function, the enclosures and the bounds (i), (ii) on random cells, and whole boxes against a direct
integration. The programs with rounding are those of section 9B. The widths of the boxes and cells, the
window and the number of the sizes, and the number of parts in Lemma 9A.1a are free choices of a program;
they change the value and not the validity.

**Lemma 9A.5 (share).** Let con be Lipschitz on Q, [lo_j, hi_j] enclose its partial derivatives almost everywhere,
chi_j and w_j as in Lemma 9A.3, con(mid) <= pm, top = pm + sum_j w_j h_j/2 and amp_j = |chi_j| h_j/2. Then the part of
Q with con > 0 has at most the share

    P( top + sum_j amp_j omega_j > 0 ),        omega_j independent and uniform on [-1, 1].

If all amp_j > 0 (n of them), then for every real s

    P( sum_j amp_j omega_j <= s ) = (1/(n! prod_j (2 amp_j))) * sum over the sets S of indices of (-1)^|S| ( s + sum_j amp_j - 2 sum_{j in S} amp_j )_+^n,

and the share is 1 minus this at s = -top. A term may be moved into top (top raised by amp_j, the term left
out); this only raises the bound.

*Proof.* By Lemma 9A.3, con(x) <= pm + chi . (x - mid) + sum w_j |x_j - mid_j| <= top + chi . (x - mid) on Q. Under
the uniform measure x_j - mid_j = (h_j/2) omega_j, and chi_j (h_j/2) omega_j has the law of amp_j omega_j. For the
formula: sum amp_j omega_j = sum (2 amp_j) (1 + omega_j)/2 - sum amp_j, the numbers (1 + omega_j)/2 are uniform on
[0, 1], and the volume of the part of the unit cube with sum c_j x_j <= y is
(1/(n! prod c_j)) sum over S of (-1)^|S| ( y - sum_{j in S} c_j )_+^n. QED

A program rounds the alternating sum outward and cuts the share to [0, 1] (share 1 if the enclosure is wide).
The share is taken with the uniform measure on Q and the weight sigma is bounded by sigma_top in (i) and by
sigma_bot in (ii); that is why these factors stand in the bounds of a cell.

### 9A.6 The mean of Vh and the old term

Ah_b: Vh at the middle of b from above and the mean value form of Lemma 9A.3 (the line from above) for f = Vh in
the three variables, with the derivatives of 9A.3 and 9A.4 for the three discs:

    Ah_b = Vh(mid)+ + ee + chi_1 h_1^2/(12 sigma_mid)        (ee and chi_1 for f = Vh; wt_b = |b| sigma_mid);

or simply an upper bound of Vh on b, for example the area of the three discs of Lemma 9A.5a (2); or the mean
of such values over parts of b, each with the weight wt of its part. old_b from the line from above for f = (V3/pi)^(-5/2), with V3(mid) from below and the derivative
-(5/(2 pi)) (v/pi)^(-7/2) of (v/pi)^(-5/2). A program may also bound Vh from above and V3 from below on a box by
nested discs, in the manner of the bound of J_lo in 9.4.

### 9A.7 Directions

| quantity | side | areas | rounding |
|---|---|---|---|
| Ah_b | above | Vh from above | up |
| X2_b(j) | above | bound (i) or (ii) of the cell with Vq, with the same sides as in the next row; share from above; every cell that is not outside is counted; wt_b from below | up |
| X3_b(j) | above | bound (i) or (ii) of the cell with So (So(mid) from below in So_low and in Ec, but from above in the second term of Mv if its bracket is negative, and from above in So_high), or So_low = 0; share from above; every cell that is not outside is counted; wt_b from below | up |
| numbers at sizes between the sizes (Lemma 9A.1b) | above | the two powers | up |
| pc2_b(j), pc3_b(j), pt2, pt3 | below | exp of the lower end, the powers of v_j and v_(j+1) in the safe direction | down |
| old_b | above | V3 at the middle from below | up |
| K_lo | below | the factors 3/(2 pi) and 4 pi^2/3 in the safe direction; the max with 0 per box | down |

## 9B. The two programs for K_lo

Two programs carry out section 9A with rounding: program 1 (ord1/cord.c) and program 2 (ord2/ord2.c). They
were written separately, program 2 from the rule alone. Each prints one line per box b with lower bounds I3_b (program 1: four of them) and a number old_b,

    I3_b <= (4 pi^2/3) wt_b * (the sum over the parts of Lemma 9A.1a or 9A.1b),        old_b as in Lemma 9A.1,

and a script adds (3/(2 pi)) * sum over b of max(0, I3_b - old_b) in exact fractions (9B.3). By Lemma 9A.1 this is
a lower bound of K. Both use a = 17/20, b0 = 1/2, the bound (iii), and sizes v_j next to 2^(j/4): four machine numbers next to 1,
2^(1/4), 2^(1/2), 2^(3/4) and their exact doublings (so v_(j+4) = 2 v_j exactly, and the exponentials of the larger
sizes come by squaring; Lemma 9A.1 holds for any increasing sizes). They differ in the variables, in the enclosures of
the arcs, in the forms on a cell and at the edge of Theta_tau. What follows says what each program does where
section 9A leaves a choice, and proves the forms that are a program's own. Everything else is section 9A.

### 9B.1 Program 1

**Variables and cells.** (sigma, phi, tau, q_1, q_2) with the weight sigma. A cell is the box b times a square of
q with the side m 2^k (m from 4 to 7, k an integer), so its ends are machine numbers; the squares cover the
three discs of Lemma 9A.5a (3). Intervals of doubles with the rounding mode downward; the square root, the
arctangent, sine, cosine and exp (a Taylor polynomial with its rest for a small argument, then squarings) are
enclosed by the program itself. The numbers of a box (Yc_u, nu_u, s_u, Ro_u, the centre z) are intervals over the
box, with the hull at the kinks (9A.3).

**The arcs.** 9A.4 and Lemma 9A.4a with one routine "a circle minus a list of covers"; for Ps_u the outside of
disc q is the cover round the opposite direction. The angles are kept on a line, in a window:
- For the upper end of the free length (the circle minus the sure covers) the routine measures the union of
  the sure covers from below. The window is [L0, E], L0 the least lower end of a sure cover and E a number
  below L0 + 2 pi. A cover that starts before E gives its part up to E, and its part past E is counted again
  from L0, one turn back. A cover that starts at or after E is first taken one turn back, with its ends
  rounded inward. Every piece lies in the window and in a copy of a cover, and the window is shorter than a
  turn, so no point of the circle is counted twice; a piece that is lost makes the bound weaker.
- For the lower end (the circle minus the possible covers) every point of the window [L0, L0 + 2 pi] that lies
  in a copy of a possible cover must be taken off. A cover that starts after E is first taken one turn back,
  with its ends rounded outward; then a cover that ends by E is one piece, and one that ends later is the
  piece up to the end of the window and the piece from L0 to its end minus a turn. (All lower ends lie within
  two turns of L0, so one step back is enough.) The free arcs are what is left between the joined pieces.
A first version of this routine turned such a cover back only if it then ended by E; a cover that, one turn
back, still ended after E kept its start after the window, which left a free arc that was none. This
happened only for the cover that stands for the outside of disc q. The
program's own sampling test found it, and no line made with that version is used.

**The cell rule** is that of 9A.5: the bounds (i) and (ii) with Mv of Lemma 9A.3a, for So and, for the bound
(ii) of Lemma 9A.1, for Vq; a cell without enclosures counts with So_low = 0. Two refinements at the edge of
Theta_tau:

*The share* comes from Lemma 9A.5 with the exact formula (terms amp_j below 0.03 of the largest are moved into
top; 1e-9 is added to the result), or from the cruder bound of the earlier program, whichever is smaller;
both are upper bounds.

*Which branch of rho_q is active.* With kk = 1/a - 1/(1 + b0) the difference of the two branches is

    Df = br_2 - br_1 = 2 kk (gamma - tau) - H/a.

**Lemma 9B.1.** On a cell let [Df-, Df+] enclose Df at the middle point, let G_j enclose the hull of
2 kk ( grad gamma_u - grad tau ) - ( grad H_v )/a over the points u that can give gamma and v that can give H on
the cell (9A.3), and rad = sum_j max|G_j| h_j/2. If Df- - rad > 0, then br_2 > br_1 on the whole cell, and
rho_q = br_2 there with the gradient of br_2. If Df+ + rad < 0, then rho_q = br_1 with the gradient of br_1.

*Proof.* Df is Lipschitz, and almost everywhere its gradient is one of the vectors of the hull. By Lemma 9A.3
with chi = 0, |Df(x) - Df(mid)| <= rad on the cell. QED

Without the lemma the gradient of rho_q is the hull of both branches wherever the enclosures of br_1 and br_2
overlap, which is the case in most cells near the surface br_1 = br_2 and in many others.

**The box.** wt_b = |b| sigma_mid from below. Ah_b and old_b by the nested discs of 9A.6 (its last sentence), as sums over 6^3 parts of the box: on a part sigma <= sigma_1 and V3 is taken at the lower corner (sigma_0, tau_0), with the disc of z made smaller as in 9.4; this is of first order in the width, so old_b lies some per cent above the integral. The number of parts, 6, is given on the command line and is not in the line; a number below 1 would give old_b = 0, and a line with old_b <= 0 is refused by ksum.py. The sums
of the cells are divided by the lower end of wt_b, and the lists X2_b(j), X3_b(j) are made nonincreasing. The
sizes run from the last v_j at or below 0.1/E0 to the first at or above 12/A-, with E0 a number above the area
of the three discs of section 7 and A- a lower bound of Vh on the box: 34 to 45 sizes on the boxes of the runs.

**Four numbers a line.** Each line holds four lower bounds of the same integral, and each is at least the one
before it (the program takes the running maximum):
- a: Lemma 9A.1a with pt3 alone, 4 parts a piece;
- b: Lemma 9A.1a with the larger of pt2 and pt3 on every part, 4 parts;
- c: as b with 128 parts;
- d: the form with the left value after Lemma 9A.1b, with 256 parts a piece. The number of parts is a power of
  2, so the places pos = k/256 are exact and the values gg come by repeated square roots, rounded up, between
  two neighbours that are already known; a value is cut to its left neighbour, so the list does not grow.
  The ends of the parts are rounded up, so that the place whose value is used lies at or before the part.
In a run without the bound (ii) the sums for Vq are not made; then b = a, and c and d use pt3 alone. Which of
the four is used is said in section 10.

**Tests of program 1** (floats against the enclosures; they prove nothing).
- Test values at five points and four places (Yc_u, nu_u, s_u, Ro_u, Vh; rho_q, t_u, So, the four arcs, the
  gradients of rho_q and So) to 6 digits or better against a float table.
- The parts of Lemma 9A.1a and 9A.1b on 300 made-up convex tables against a numerical integral: never above;
  0.991 to 0.9995 of it for column a, at least 0.998 for column d.
- Sampling: 700 cells at each of the widths 0.045, 0.03, 0.02: rho_q, the radii t_u, the lengths of Ps_u and Fr_q
  against their enclosures, the mean value enclosures of Vq and So, and the cell bounds against sampled means
  (pairs that are flagged are sampled again with 20,000 points): 0 faults with the present routine.
- One whole box against a plain sum over 1,000,000 random points: the bounds X2_b(j), X3_b(j) are above the
  sampled values at all 41 sizes.
- Five errors put in on purpose (the term of the moving centre left out; Yc_u left out of the gradient of
  rho_q; the lower end of an arc made from the wrong cover; the third term of t_u left out of its gradient; a
  share made too small): each is found by the sampling test.
- A test of the arc routine that was written separately and is built on the program's own routine
  (sim/tarc.c, sim/tcell.c). 3,000,000 circles with up to three other discs over boxes, half of them with the
  cover that stands for the outside of a disc, with directions near pi, -pi and 0, half angles near 0 and pi,
  and discs that just miss, touch or hold the circle: at 26,102,332 single configurations (the free part by
  sorting the ends of the arcs, exact) the length and the integrals of cos and sin lie in the enclosures; on
  899,788 boxes that are points the enclosure is never wider than 2.8e-7. 400,000 real cells at four widths:
  rho_q, t_u and 76,800,000 arcs at the corners and at random points lie in the enclosures. With the first
  version of the routine a shorter run of the first test (300,000 circles) finds 8,858 circles outside, and
  the second test finds an arc outside on 20,000 cells.

### 9B.2 Program 2

**Variables and cells.** p = (q_1, q_2, sq, phi, tau) with sq = sigma^2/2, so that the measure is the plain volume
(9A.1, last bullet). A cell lies in a cube with the middle mid and the half widths hh_k (k = 1, .., 5); the part
of the cube outside the cell has at most the share rm1 of the cube (it comes from rounding only). Write
xi = p - mid. Every function is carried as a jet: an enclosure of its value at mid, its range on the cell, and
enclosures of its five partial derivatives on the cell.

**The arcs.** One routine "a circle minus covers" as in 9A.4. With cs the number of 9A.4, step 2: for each
circle, if for every other disc cs stays inside (-1, 1) on the cell, or is >= 1 on all of it (no cover), or
<= -1 on all of it (nothing free), the ends of the arcs are jets (a fixed angle plus a jet, so that no order
of two ends is decided by an uncertain comparison), and so are the length and the integrals of cos and sin.
If the range of cs reaches 1 or -1 without staying beyond it, the routine gives ranges and no jets, and only
if cs > 1/2 or cs < -1/2 on the cell: a cover that may vanish is left out, its largest length is taken off the
lower end of the length, and the integrals of cos and sin are widened by it on both sides; a set that lies
in a short arc has a length between 0 and that arc. In every other case So is bounded without arcs, as the
difference of the areas of the four discs and of the three, each from the arcs at the middle point widened
by the largest move of their ends. (F3) below needs jets for all four circles. Where t_u = lw_u on the whole cell for the radii concerned, cs is also formed from the difference of
the radii, cs = Dl/D + (D^2 - Dl^2)/(2 D R_i) with Dl = R_i - R_j, in which, for two discs of T, the common part (1 + b0) rho_q/2 has
cancelled; both forms enclose the same number, and the intersection is used.

**Lemma 9B.2 (three lines for So on a cell).** Let rho_q > 0 and all d_u > 0 on the cell, let [lam_k - w_k, lam_k + w_k] contain the
enclosure of the k-th derivative of So on the cell, and c_lo <= So(mid) <= c_hi. Then on the cell

    (F1)   So(p) >= c_lo + sum_k ( lam_k xi_k - w_k |xi_k| ),
    (F2)   So(p) <= c_hi + sum_k ( lam_k xi_k + w_k |xi_k| ).

If moreover every branch is decided on the cell (the form of Yz, s_u = sigma or nu_u, the point of gamma, the
point of H, the branch of rho_q, the term of every t_u) and all arcs have jets, let l_k be any numbers, rad_k at
least the distance from l_k to every point of the enclosure of the k-th derivative at mid, Hd_k a lower bound
of the second derivative by xi_k twice, and Hm_kj +- Hr_kj an enclosure of the mixed second derivative, k < j,
all on the cell. Then

    (F3)   So(p) >= c_lo + sum_k l_k xi_k + qlo(xi),
           qlo(xi) = - sum_k rad_k |xi_k| + (1/2) sum_k Hd_k xi_k^2 + sum_{k<j} ( Hm_kj xi_k xi_j - Hr_kj |xi_k xi_j| ),

and |qlo(xi)| <= Qb = sum_k rad_k hh_k + (1/2) sum_k |Hd_k| hh_k^2 + sum_{k<j} ( |Hm_kj| + Hr_kj ) hh_k hh_j on the cube.

*Proof.* (F1), (F2): the first line of Lemma 9A.3, whose proof holds for any point mid of the cell in the place
of the middle. (F3): in such a cell the radii and centres are smooth functions of p, and for each pair of
circles either |cs| < 1 on the whole cell, and its ends are smooth functions, or cs >= 1 or <= -1 on the whole
cell, and the pair gives no end; the lengths and integrals of Lemma
9A.2a are made from the ends by sorting, so they are Lipschitz, and so is the gradient of So. Its derivatives
exist almost everywhere and lie in the enclosures, which are hulls over the patterns of the arcs that can
occur in the cell; the matrix of the second derivatives is symmetric almost everywhere. For almost every xi
Taylor's formula holds along the segment from mid, So(p) = So(mid) + grad So(mid) . xi + the integral over t in
(0, 1) of (1 - t) xi^T Hess(mid + t xi) xi dt, and the integral is at least the last two sums of qlo. The first
order term is at least sum_k ( l_k xi_k - rad_k |xi_k| ). By continuity (F3) holds for every xi. QED

**The bound of a cell.** Let vol be the volume of the cube. For each size v the cell adds vol * min( (i), (ii) )
to the sum of the box:

    (i)    (1 - out + rm1) exp( -v So_low ),
    (ii)   full - cut        (only if rho_q > 0 and all d_u > 0 on the cell),

where So_low <= So on the cell, S is a half space on which q is not in Theta_tau, out is a lower bound of the
share of S in the cube (so the part of S in the cell has at least the share out - rm1), full is an upper bound of the mean over the cube of an upper
envelope of exp(-v So), and cut is a lower bound of (1/vol) times the integral of exp(-v So) over the part of
S in the cell. (i) is the bound (i) of 9A.5 with the share 1 - out + rm1. (ii) is right because the envelopes below
are positive on the whole cube, which holds the cell.

The half space: one of the functions f = s_u - d_u or f = rho_q - delta(q) (f >= 0 means that q is not in
Theta_tau) has f(p) >= f(mid)- + sum_k ( g_k xi_k - e_k hh_k ) on the cell by Lemma 9A.3 (g_k the middle and e_k the half width
of the enclosure of its k-th derivative), so S = { sum_k g_k xi_k >= sum_k e_k hh_k - f(mid)- } will do; the errors
of rounding go into the right side. In Lemma 9B.5 this is al_k = |g_k|, sg_k the sign of g_k.

**Lemma 9B.3 (full, product form).** With (F1), a_k = hh_k (w_k - lam_k), b_k = hh_k (w_k + lam_k) and
ph(y) = (e^y - 1)/y (ph(0) = 1):

    mean over the cube of exp( -v ( c_lo + sum_k ( lam_k xi_k - w_k |xi_k| ) ) )  =  exp(-v c_lo) * prod_k ( ph(v a_k) + ph(v b_k) )/2.

*Proof.* The function is a product over k, and the mean of exp(-v lam_k xi + v w_k |xi|) over [-hh_k, hh_k] is
half the sum of the means of exp(v a_k x) and exp(v b_k x) over x in [0, 1]. QED

**Lemma 9B.4 (full, tilted form).** With (F3), y_k = -v l_k hh_k and Rr = (1/2) (v Qb)^2 exp(v Qb):

    (1/vol) * integral over the cell of exp(-v So)  <=  exp(-v c_lo) * M * ( 1 + Rr - v T ),        M = prod_k sinh(y_k)/y_k,

for every T that is at most

    - sum_k rad_k hh_k m1_k + (1/2) sum_k Hd_k hh_k^2 m2_k + sum_{k<j} ( Hm_kj hh_k hh_j mu_k mu_j - Hr_kj hh_k hh_j m1_k m1_j ),
    mu_k = coth(y_k) - 1/y_k,      m2_k = 1 - 2 mu_k/y_k,      m1_k = 1 - tanh(y_k/2)/y_k

(for y_k = 0: mu = 0, m2 = 1/3, m1 = 1/2). The right side is the mean over the cube of a function that is positive
on the cube and at least exp(-v So) on the cell.

*Proof.* e^(-x) <= 1 - x + (X^2/2) e^X for |x| <= X (Taylor with the rest of Lagrange). With x = v qlo(xi) and
X = v Qb, by (F3): exp(-v So) <= exp(-v c_lo) exp(-v l . xi) ( 1 + Rr - v qlo(xi) ), and the bracket is at least
e^(-x) > 0. The mean of exp(-v l . xi) over the cube is M. Divided by M, the weight exp(-v l . xi) makes the
numbers x_k = xi_k/hh_k independent with the densities proportional to exp(y_k x) on [-1, 1], for which the
mean of x is mu_k, of x^2 is m2_k and of |x| is m1_k (from the integrals of e^(y x), x e^(y x), x^2 e^(y x)). So the
mean of qlo under this weight is at least T. The function is positive on the cube, so its integral over the
cell is at most that over the cube. QED

The program encloses the three moments (a series for |y| < 1/4, the closed forms otherwise) and takes the
lower end of T. It uses the tilted form when v Qb < 2 and the product form when v Qb >= 0.3 or no (F3) exists;
where both exist, the smaller counts.

**Lemma 9B.5 (cut).** Let S = { sum_k sg_k al_k xi_k >= t } with al_k >= 0 and sg_k in {+1, -1, 0}, and
n_k(xi) = exp( -v lam_k xi - v w_k |xi| ), so that exp(-v So) >= exp(-v c_hi) prod_k n_k(xi_k) on the cell by (F2). Call
k good if sg_k = 0, or sg_k = +1 and b_k <= 0, or sg_k = -1 and a_k <= 0. Then

    (1/vol) * integral over the part of S in the cube of prod_k n_k
        >=  share(S) * prod over the good k of ( ph(-v a_k) + ph(-v b_k) )/2 * prod over the other k of exp( -v max(a_k, b_k) ),

share(S) the share of S in the cube.

*Proof.* With x = xi_k/hh_k: n_k = exp(-v b_k x) for x > 0 and exp(v a_k x) for x < 0, and a_k + b_k >= 0. So for
sg_k = +1 and b_k <= 0 (then a_k >= 0) n_k does not fall when x grows, and for sg_k = -1 and a_k <= 0 it does not
grow. The least value of n_k on [-1, 1] is exp(-v max(a_k, b_k)), and its mean is ( ph(-v a_k) + ph(-v b_k) )/2.
For the k that are not good take the least value. Integrate the indicator of S over these coordinates: the
result is a function of the good coordinates that does not depend on those with sg_k = 0 and, like the
product of the good n_k with sg_k != 0, is monotone in every other one in the direction of sg_k. For the
uniform measure on a cube, which is a product measure, the mean of a product of two functions that are
monotone in the same direction in every coordinate is at least the product of their means (Harris'
inequality); the good k with sg_k = 0 factor out. QED

So (1/vol) times the integral of exp(-v So) over the part of S in the cell is at least

    cut = out * exp(-v c_hi) * ( the two products of the lemma )  -  rm1 * Nmax,

Nmax a number that is at least the largest value of exp(-v c_hi) prod_k n_k on the cube: the envelope is below
exp(-v So) on the cell only, and the part of the cube outside the cell has at most the share rm1. The simple
value (out - rm1) exp(-v So_high) is taken when it is larger.

**Lemma 9B.6 (discs left out).** For a set Dl of the discs u of T let So' be the area of B(q, rho_q) minus the
discs that are not in Dl. Then

    So' - lens <= So <= So',        for every lens >= sum over u in Dl of | B(q, rho_q) meet B(u, t_u) |.

The area of the common part of two discs with the radii R1, R2 at the distance R1 + R2 - dl grows with dl, and
at a fixed dl with each radius; so its value at the upper ends of rho_q, t_u and dl = rho_q + t_u - d_u on the cell
is such a bound.

*Proof.* B(q, rho_q) minus all three discs is So' minus the parts of the discs of Dl. For the second claim: at
fixed radii the common part does not grow with the distance of the centres (its derivative is minus the
length of the common chord, or 0); and at a fixed dl, if a radius grows by e and its centre moves away by e,
the new disc holds the old one. QED

The lines (F1) to (F3) for So', with c_lo lowered by lens, are a second set of lines for the same cell; both
sets bound the same integral, and for every size the smaller bound counts. The program makes the second set
only when the first has no (F3). This helps where a disc of T only
just reaches B(q, rho_q), where the arcs have no jets. The program leaves out the discs with lens at most 0.05,
and those with lens at most 0.75 that may miss B(q, rho_q) in the cell; this choice changes the value only.

**Cells that add 0** are those of 9A.5 ("outside"). A cell that is not surely inside Theta_tau may be cut in
four in q.

**The box.** Ah_b by the first order form of Lemma 9A.3 for Vh over the box, or a plain bound. The window of
sizes is 0.05/x_hi <= v_j <= 16/Ah_b, x_hi the area of the union of the three discs B(u, Ro_u) from above (the choice
of the window changes the value only). I3_b is the larger of Lemma 9A.1a with 4 parts a piece and the form with the left value after
Lemma 9A.1b with 256 parts (as column d of program 1, with pt3 alone). exp is enclosed by a routine of the
program (reduction by ln 2, a Taylor polynomial of degree 13 with its rest).

**old_b of program 2** is a form of its own (program 1 uses the nested discs of 9A.6). The box is cut in two
a given number of times (an argument of the run; 3 in the runs of section 10), and the parts are added.

**Lemma 9B.7.** Let F0(t) = (t/pi)^(-5/2) and g = V3 sigma^(-2/5), so that sigma (V3/pi)^(-5/2) = F0(g). Let P be a box in
(sigma, phi, tau) with the half widths h_k, with the uniform measure, and mid a point such that P lies in the cube
round mid with the half widths hh_k, where hh_k <= 2 h_k. Let g(mid) >= L > 0, let [lam_k - w_k, lam_k + w_k] enclose the
k-th derivative of g on P, T = sum_k |lam_k| hh_k, W = sum_k w_k hh_k, el = sum_k |lam_k| (hh_k - h_k), and
base = L - T - W > 0. Then

    mean over P of sigma (V3/pi)^(-5/2)  <=  F0(L) + |F0'(L)| ( W/2 + el ) + (1/2) F0''(base) ( sum_k (lam_k hh_k)^2/3 + (el + W)^2 ),

and the same holds with el^2 + W^2 in the place of (el + W)^2 if W = 0 or W >= 4 el. Also the mean is at most
F0(g_low) for any g_low with 0 < g_low <= g on P.

*Proof.* F0 is positive, falling and convex, and F0'' is falling. Write xi = x - mid, A = lam . xi,
B = sum_k w_k |xi_k| and dn = A - B. By Lemma 9A.3, g >= L + dn >= base on P, so
F0(g) <= F0(L + dn) <= F0(L) - |F0'(L)| dn + F0''(base) dn^2/2. The middle of P differs from mid by de_k with
|de_k| <= hh_k - h_k <= h_k in the k-th variable. So |mean of A| <= el; the mean of |xi_k| is h_k/2 + de_k^2/(2 h_k) <= hh_k/2,
so the mean of B is at most W/2; and the mean of -dn is at most W/2 + el. The mean of A^2 is the variance of A
plus the square of its mean, at most sum_k (lam_k hh_k)^2/3 + el^2. The covariance of xi_k and |xi_k| is
de_k h_k/2 - de_k^3/(6 h_k), at most |de_k| h_k/2 in size, so by independence |mean of A B| <= el W/2 + el W/2 = el W. With
0 <= B <= W the mean of B^2 is at most W^2, and also at most W times the mean of B, that is W^2/2. So the mean of dn^2
is at most sum_k (lam_k hh_k)^2/3 + el^2 + 2 el W + W^2, and also at most the same with W^2/2 in the place of the last
term, which is at most sum_k (lam_k hh_k)^2/3 + el^2 + W^2 if W >= 4 el; for W = 0, dn = A. QED

In the program hh_k is h_k rounded up, so el is of the size of the rounding; it has el^2 + W^2 and does not test
W >= 4 el. In a separate test on 8,489 parts of boxes of widths from 0.1 to 0.0001 the least value of W/el was
1.5 * 10^8.

**Tests of program 2** (floats against the enclosures; they prove nothing).
- 159 test values of the rule (the numbers of the discs, rho_q, t_u, So, the arcs, the gradients): 0 misses.
  Gradients against differences at 400 places: 0 misses. exp at 200,000 points, the moments at 3,000 values,
  the parts of Lemma 9A.1a and 9A.1b on 100 tables against a numerical integral (the left value form with 64
  parts there, 256 in the runs): 0 misses, never above.
- 600 random cells at each of the relative widths 0.1, 0.05, 0.025: every enclosure, the three lines with the
  numbers that the bound uses, and the cell bound against the sampled mean: 9,429,300 checks, 0 misses.
- Changes made on purpose that these tests find: a missing term Np_z . dz, a wrong factor in the gradient of
  t_u, a missing a/sigma in the gradient of H, a wrong sign in a derivative of Yc_0. **They do not find a wrong
  choice of the good coordinates in Lemma 9B.5**: there the bound has room (the cut reaches a part of the true
  value only).
- Tests written separately and built on the program's own routines (sim/tcut.c, ttilt.c, tform.c, tsmall.c).
  The cut alone, on a model in which (F2) is an equality, against the sampled mean over S: 400 cases of
  1,000,000 points, never above, up to 0.98 of it; three wrong rules for the good coordinates are found in 196,
  42 and 149 of the 400 cases. The tilted form alone, where (F3) is an equality: 300 cases, never below by more than the error of the sampling (least ratio 0.9972); three
  wrong inputs are found in 231, 78 and 168. On 80,000 real cells at four widths, with So and Theta_tau computed
  by separate code: 113,378,700 checks of the lines (F1) to (F3), of both sets, and of So_low and So_high, 0 misses; no share and none of
  240,000 cell bounds on the wrong side. The bound of Lemma 9B.6 on 2,000,000 pairs of discs: never below.

### 9B.3 The lines and the sums

- A line of program 1 holds the name of its step, the indices of the coarse box and of the box, the six ends
  of the box, the four numbers a to d and old_b. A line of program 2 holds the indices and the six ends of the
  box, I3_b and old_b. A line of either program ends with a mark that holds a check sum of the line. All bounds are printed as exact
  binary fractions (hexadecimal floats).
- The sum scripts (ord1/sumord.py, ord2/ordsum.py) read these fractions and add them exactly. What must hold
  for the sum: every box that is counted lies in the domain of Lemma 9A.1 (sigma_0 >= 1, tau_0 >= 0,
  phi_0 >= arccos(1/(2 sigma_1)), phi_1 <= pi), and the boxes that are counted have disjoint interiors. Program 2 itself
  refuses a box outside the domain (a test with enclosures), and both programs make disjoint boxes; the
  scripts are to check both points again from the lines alone, with exact numbers, for every pair of boxes
  that are counted. ksum.py does this for both programs (the domain with exact fractions and enclosures of pi and of the
  cosine; the overlaps by a sweep that misses no pair), and the stated number is taken from it. ord1/sumord.py makes
  the same checks for program 1 in exact fractions. ord2/ordsum.py tests the domain in floats and compares
  neighbouring parts only; its sum is used as a comparison. Where a region was computed at several widths, each result is a bound
  of the same integral over that region, and for each region one result counts, the largest. The factor
  3/(2 pi) is taken with pi from above, and the sum is rounded down.
- **Whole records only.** A run can be stopped while a line is written. A line that is cut can still look like
  a record: a number that is cut can be read as another number (0x1.12a63b2 followed by the B of the next
  record is a hexadecimal number without an exponent; a single 0 is a number), and if the next record is then
  written on the same line, its first fields stand where the bounds are read. So a line counts only if it is a
  whole record: the right number of fields, the key words in their places, every bound in the hexadecimal form
  with its exponent, a line end and the right check sum; any other line stops the script and
  is not skipped. A program that goes on with a file makes the box of a line that is not whole again; program 2
  first writes the file anew without that line, program 1 closes the cut line with a line end and leaves it in
  the file, where the sum scripts stop at it until it is taken out by hand. sumord.py, ordsum.py and ksum.py all take whole records only. 65 of the 322 files of program 2 in this folder were made before the check sum was added to
  its lines (form 4 in the head line): their lines are checked for the whole form, but carry no check sum.
- **No switches.** Both programs read some settings from the environment (they are for the tests: errors put
  in on purpose, the first version of the arcs, other windows and numbers of parts), also in a run. The runs
  of section 10 are made with none of them set.
- K_lo of a program is its sum. As in section 10, the weaker of the two is stated.

## 10. Certification

Each program has two runs on 4 threads (30 December 2026, UTC): a first run of all 64 slices, and a finer run
that goes through the slices from x = 1/2 downward. Every part line is a proved bound of the integral of its
slice, so for each slice and each quantity the better line of the two runs is taken (the largest W and B, the
smallest A and C). SLICES.txt names the run and the grid of every line taken.
Both finer runs are complete.

| term | program 1 | program 2 | side | float value (section 11) |
|---|---|---|---|---|
| sum of W_j | 0.0394329184 | 0.0394331946 | below | 0.039433 |
| sum of A_j | 0.0151579770 | 0.0151821303 | above | 0.01514 |
| sum of B_j | 0.0027815920 | 0.0028266712 | below | 0.00289 |
| sum of C_j | 0.0003927851 | 0.0003729039 | above | 0.00030 |
| J_lo | 0.0008245492 | 0.0008243150 | below | 0.00084 |
| K_lo | 0.0042954562 | 0.0041543086 | below | at most about 0.0054 |
| chosen i (number of slices) | i = 2: 64 | i = 2: 64 | | |
| slices with A, B, C from the finer run | A: 64, B: 64, C: 64 | A: 64, B: 64, C: 64 | | |
| beta >= | 0.2817837540 | 0.2816834554 | | at most about 0.2831 |

Grids. Program 1, first run: cells with h = 1/20 (C), 1/40 (B), 1/320 with 8 sub-slices (A); finer run: h = 1/36
(C), 1/80 on the two halves of a slice (B), 1/1280 with 32 sub-slices (A); J_lo with 1000^3 cells, sigma < 16,
tau < 8. Program 2, first run: h = 0.035 with 192 sectors (C), 0.0125 with 512 sectors and 2 sub-slices (B),
0.005 with 1024 sectors and 8 sub-slices (A), J_lo with 3.6 * 10^7 cells, sigma < 8, tau < 4; finer run: h = 0.02
with 320 sectors (C), 0.00625 with 1024 sectors and 4 sub-slices (B), 0.0025 with 2048 sectors and 16 sub-slices
(A), J_lo with 3.8 * 10^8 cells, sigma < 12, tau < 6.

K_lo (section 9B): program 1: 125,172 lines for boxes; 630 coarse boxes, 360 at the width 0.03, 270 at the width 0.045 (where a coarse box was computed at two widths the
larger sum counts); 98,768 boxes are counted. Of the four numbers a to d of a line the sum takes d; each of the four is
a proved bound, and with a, b or c in its place on the same boxes the sum is 0.0042224761, 0.0042279158, 0.0042630356. Program 2: 125,284 lines for
boxes; 208 rectangles, 114 at the width 0.03, 94 at the width 0.045; 100,250 boxes are counted. No box of either program lies outside the domain, and no two
counted boxes overlap (ksum.py, exact).

The part lines of all runs were made with the source files whose checksums are in cert1/run/SOURCES.sha256 and
cert2/run_full/sha256.txt. For program 1 these are the files of this folder with one exception: after the runs the
header iv.h was given a test at the start of the program (the program stops if directed rounding does not work in
the build), and sum.py and the run scripts were changed to take whole lines only. No line was made again. The
header of the runs is kept as cert1/run/iv_of_the_runs.h; the lines of program 1 of section 9B were made with it
too (ord1/run/ORD_SOURCES_NOTE.txt). With one thread the builds with the old and the new header print the same
numbers at the test points.

readd.py adds the part lines of both programs again in exact fractions, with code of its own, takes the better
line by the same rule, and repeats both final lines. We state the weaker of the two values, rounded down:
**beta_MM(2) >= 0.2816.**

The two programs do not agree digit for digit and are not meant to: they use different cells and different
bounds on a box. The base values differ by 0.0000408, the values of K_lo by 0.0001411.
Both are below the float value of Proposition 8.1, which is 0.2777 with K_lo = 0 and at most about 0.2831 with all
terms. Most of the distance to 0.2777 is in C_j, which is of first order in the size of the cells: the sums of C_j are 1.29 and 1.23 times the float
value of the integral of m_3. Both are above the claimed 0.277078809465 [Gast2026-MM]. Both are above the claimed 0.281515289158 [Gast2026-OP]. So is the stated bound.

## 11. Cross-checks (float and simulation; not part of the proof)

1. **The integrals in floats** (own area routine, tested against a grid; x over (0, 1/2]):

   | quantity | quadrature or Monte Carlo of the integral | simulation of the points |
   |---|---|---|
   | integral of g | 0.0394333 | 0.039421 +- 0.000013 |
   | integral of m_1 | 0.0151396 +- 0.0000049 | 0.015112 +- 0.000010 |
   | integral of m_2 | 0.0028938 +- 0.0000033 | 0.0028952 +- 0.0000044 |
   | integral of m_3 | 0.0003034 +- 0.0000019 | 0.0003030 +- 0.0000012 |
   | 1/4 + g - m_1 + m_2 - m_3 | 0.276884 +- 0.000006 | 0.276901 +- 0.000010 |
   | mean of the exact y, with E r/2 = 1/4 | | 0.276919 +- 0.000010 |
   | J | 0.00083 to 0.00084 | |
   | blossoms with the exact potential at the third point | | 0.0008516 +- 0.0000014 |

   Simulation: 32 samples of 1,000,000 uniform points on a torus, from the definitions of sections 2 and 3 alone
   (no area is computed); standard errors from the 32 samples. Monte Carlo of the integrals: 6 * 10^7, 1.2 * 10^8
   and 2 * 10^8 samples for k = 1, 2, 3. J: midpoint rule with 60^3 points (sigma < 6, tau < 3): 0.0008325; with
   110^3 points (sigma < 8, tau < 4): 0.0008371.
   So the float value of Proposition 8.1 with I = {2} is about 0.27690 + 0.00084 = 0.2777.
2. **Against the parts of 0.2764107204** (by the page; floats on our side): first order with the cut,
   1/4 + g - m_1 = 0.2743 against 0.27409; third order, m_2 - m_3 = 0.00259 against 0.00156; blossoms 0.00084
   against 0.00076. Most of the room is in the third order term.
3. **Pointwise in the simulation:** the layer formula (2.1) against y (largest difference 2 * 10^(-16)); Lemma 6.1
   in the integrated form at every point (no violation in 32 million points); no point in two clusters.
4. **Boxes:** 3000 random boxes with k = 1, 2, 3, 60 random points each: no violation of Lemma 9.1, (B1), (B2),
   (B3) or of mean(u) - u_lo >= G. On these boxes (B2) and (B3) each close about half of the distance between
   (B1) and the true mean.
5. **Lemma 7.2:** least growth of rho_z per unit of sigma over 200,000 random steps: 3.0000.
6. **The programs against floats.** Both programs print the test points of SPEC.md, section 9, and agree with
   the table there (cert1/run/pt.txt, cert2/points.txt). Program 1 has a test build that compares random
   boxes with sampled means (cert1/README.md). Program 2: 2400 random boxes against sampled points with an own
   area routine, no wrong bound; its area routines against areas by slices on 136,000 values, none outside; its
   loops over pairs and triples of cells against plain loops (cert2/tbox113.txt, tdiscs.txt, count.txt).
7. **Lemmas on random planar sets** (sim/t_lemmas.py): 3,000 random sets of 5 to about 60 points, uniform or in
   clumps: Lemmas 2.1, 3.1 and 3.2 on all 1,977,060 pairs (17,452 clusters, 8,370 with z_T > 0); Lemma 3.3 against 11,766 exact minimum
   matchings of subsets of up to 12 points, even and odd, every choice of the free point; Lemma 7.1 on 60,000
   random cases with outside points. No failure.
8. **The charge of section 7A** (sim/s1chk.py; uniform points on a torus, floats).
   - Lemma 7A.1 with the prices of Lemma 7A.2 at every pair: 20 sets of 3,000 points, 9,102 clusters, 4,624 of
     them with a charge > 0, all 89,970,000 pairs: the least value of |uq| - pi_u - pi_q - (the charges) is
     -2.2e-16; among them 4,812,048 pairs between two charged clusters and 13,872 pairs inside a charged cluster.
     (P1), (P2), (P3), (P4), the sum of the prices in Lemma 7A.2 and the form (7A.1) hold at every cluster up to
     rounding; the least price pi_u1 is 1.2e-8 of r/2, never negative.
   - Lemma 7A.3 against the shortest matching (networkx): 2,000 sets of 24 or 25 points and 150 sets of 60, the
     set X all points or a part, every choice of the free point: 9,433 cases, the least value of
     (matching - bound) is -2.2e-16.
   - Four wrong variants, each on 4 sets of 3,000 points. With the same slack sl for both near points:
     without the half d_u/2 in the room the inequality fails at 76 pairs, all between two charged clusters;
     with all of the charge as a cluster charge and no raised price of z, at 185. With the charge of 7A.1: with
     the first two rows of the table of Lemma 7A.2 only, at 59; with the prices of the two near points
     exchanged, at 908. So the test can see such errors.
   - Mean of the charge per point at intensity 1: 0.00551 without slack (the charge of the definition in
     section 7A.1 with sl = sl' = 0), 0.00626 with it; J is 0.00084. So K is at most about 0.0054.
9. **The layers and the three bounds** (sim/ordchk.c; plane, floats). For a shape (sigma, phi, tau) and a size v
   the program draws Poisson points round T = {0, e_1, z}, decides the event { cluster and zeta_T > tau r } from
   the definition of section 7A.1 and, separately, from the regions of Lemma 7A.4, and computes (i), (ii), (iii)
   with exact areas of unions of discs.
   - 93 cases (33 shapes, three sizes for 30 of them; sigma from 1.01 to 8, 13 shapes above the kink 17/7, 7 with
     sigma >= 4; tau from 0.005 to 2.5; 64 cases with Yc_0 <= 0 and 39 with nu_0 <= 0), 96,000,000 samples: in no
     sample do the definition and the regions differ.
   - The best of the three bounds is between 0.70 and 1.00 of the simulated probability and in no case above
     it (in the nearest case it is 0.06 standard errors below). (ii) is the best in 28 of the 90 cases of the
     30 shapes, mostly at large sizes; (iii) in the others.
   - The step of Lemma 7B.4 from the exact set of the places of a lower level to the three discs: 23.9
     billion pairs (place, place of a lower level) on grids, none outside the three discs (tolerance 1e-12
     for equal levels on the grid).
10. **Theorem 7B.1 on a line** (sim/toyO.py): a Poisson process on the line, the test region an interval, the
   level a linear function of the place; 2,000,000 samples a case. With a level that is not constant the
   bound is below the simulated probability in 6 of 6 cases. With a constant level (condition (A) fails) the
   formula is above it in 3 of 4 cases. The formula without the removal of the lower places is above it in
   9 of 10 cases.
11. **The rule of section 9A in floats** (sim/geoord.py with t_mvform.py, t_gl.py, t_ord.py, t_pair.py,
   outer.py, t_svar.py, t_lemV.py, wholebox.py; no rounding control, so no bound).
   - Lemma 9A.3a on its extremal function f0 + chi . xi - sum w_j |xi_j|, where the mean is a product of integrals
     in one variable: in 200,000 random cases Mv was never below the exact mean (least margin 7e-15 of it).
     Nine wrong forms were each below it: the last term with exp(-v spr) in 166,809 cases, without the
     exponential in 111,872, with sigma_mid in the place of sigma_top in 3,470, left out in 199,999; the second
     term with the other sign of chi_1 in 30,235.
   - Lemma 9A.2a and the tables of 9A.3 at 12,000 places of Theta_tau: the two formulas for So agree to 1.4e-12,
     the five derivatives agree with central differences to 8.7e-7.
   - Enclosures of 9A.3, 9A.4 and Lemma 9A.4a on 19,600 random cells (widths 0.3 to 0.01; among them cells with
     sigma near 1, with small tau, on sigma = 17/7, with nu_0 <= 0, with large sigma, and round the edge of
     Theta_tau), at 32 corners and 160 random points each: 199,380,480 comparisons of a quantity with its
     enclosure, none outside; Lemma 9A.3 for So at the 3,761,472 points of the 19,591
     cells with enclosures of the derivatives. Covers pair by pair on 4,800 cells:
     5,299,200 comparisons, none wrong, and Ps- in Ps_u in Ps+ at 3.8 million angles. Faults put in on purpose
     were seen (no hull at a kink: 6,558 outside; rho_q without the derivatives of Yc_0, Yc_1: 43,541; Ps- from
     the sure covers: 77,888), but not a missing margin ang in step 1 of 9A.4, which the enclosure of the cosine
     hides in this program.
   - The bounds of a cell: Mv against Gauss rules with 3 and 4 points a variable on 480 cells that meet
     Theta_tau (1,440 comparisons, Mv always above; least margin 1e-5 of the mean, where the two rules differ
     by up to 3e-5 on a cell with a kink); the least of (i), (ii) against the sampled integral over the part
     in Theta_tau on the 19,600 cells and three sizes (58,800 comparisons, none below by 5 standard errors);
     the share against the sampled part (19,600 cells, none below). Sum of the bounds over the sum of the
     sampled integrals at v So(mid) = 0.5, 2, 6, for 700 cells a width at random places of Theta_tau: 1.026, 1.10,
     2.9 at width 0.1; 1.002, 1.007, 1.020 at 0.03; 1.000, 1.001, 1.002 at 0.01. With sigma below 1.08: 1.19, 2.4,
     89 at 0.1; 1.017, 1.05, 1.38 at 0.03; 1.004, 1.008, 1.018 at 0.01. Round the edge of Theta_tau: 1.10, 1.15,
     1.27 at 0.03 and 1.03, 1.04, 1.07 at 0.01.
   - Lemma 9A.5a on 9,000 random boxes (2,691 at the edge of the domain, 3,296 with nu_0^+ <= 0): the ends, the
     outer discs and the cover of Theta_tau, 7.7 million comparisons, none wrong. The variable sigma^2/2: 2,400
     cells, no failure.
   - Lemmas 9A.1a and 9A.1b on 1,500 random mixtures: 13,500 sums, none above the integral; with sizes
     v_0 2^(j/4) and 4 parts a piece the sum is 0.996 of the integral over the window in the mean (exact end
     values), with 4 sizes between the
     sizes 0.9993. The form with the left value (after Lemma 9A.1b): 6,000 sums, none above; with 4, 16, 64, 256
     parts a piece 0.984, 0.996, 0.9985, 0.9992 of the integral in the mean.
   - Whole boxes by the rule with the bound (iii) alone (cells of 9A.5, Lemma 9A.5b, Ah_b of 9A.6, about 40
     sizes, Lemma 9A.1a with 4 parts) against a direct integration over the box: the box
     [1.30, 1.32] x [2.00, 2.02] x [0.20, 0.21] gives 0.966 of the direct value with squares of q of width 0.04
     and 0.978 with 0.02; [1.05, 1.06] x [3.00, 3.02] x [0.05, 0.055] (nu_0 <= 0): 0.981 and 0.988 with 0.02 and
     0.01; [2.42, 2.44] x [1.80, 1.82] x [0.10, 0.11] (it holds sigma = 17/7): 0.982 and 0.987 with 0.06 and 0.03;
     [1, 1.01] x [1.053, 1.073] x [0, 0.005] (at the edge of the domain): 0.951 and 0.963 with 0.02 and 0.01.
     Never above. The Jensen step costs 0.01 to 0.06 per cent, Lemma 9A.1a 0.06 to 0.43 per cent, the rest is
     the cells.

## 12. Files

- PROOF.md, this text; README.md (build lines, the quick check quick.sh, the full runs full.sh); SPEC.md, the
  statement from which program 2 of the base value was written.
- cert1/: c113a.c, geo.h, iv.h, ugeo.h, selftest.h, run.sh, run_full.sh, sum.py; run/ with the part lines of
  both runs.
- cert2/: m113.c, discs.h, iv.h, run113.sh, sum113.py, its tests and their outputs; run_coarse/ and run_full/
  with the part lines.
- readd.py: adds the part lines of both programs again in exact rational arithmetic and repeats the final lines;
  SLICES.txt is its list of the lines taken, slice by slice.
- sim/: the checks of section 11 (not part of the proof); for sections 7A and 7B: s1chk.py, ordchk.c, toyO.py, for section 9A geoord.py with t_mvform.py, t_gl.py, t_ord.py, t_ord_lib.py, t_pair.py,
  outer.py, t_svar.py, t_lemV.py, wholebox.py, pointphi.py, for section 9B tarc.c, tcell.c (program 1) and tcut.c,
  ttilt.c, tform.c, tsmall.c (program 2), and NAMES.md, the list of the names that these programs use for the
  objects of this text.
- ord1/, ord2/: the two programs of section 9B with their sum scripts and the lines of their runs. Program 1
  uses cut1/area4.h and the headers of cert1/, program 2 the headers fat.h, jet.h, discs.h, iv.h of cert2/.
- ksum.py: adds the lines of both programs of section 9B again in exact fractions, with code of its own, and
  checks from the lines alone that the boxes that are counted lie in the domain and do not overlap.
- lines_K1.tar.xz, lines_K2.tar.xz: the lines of the runs of the two programs of section 9B, packed; unpack.sh puts
  them into ord1/run/ and ord2/out*/ and checks them against LINES.sha256. KSUM.txt, FINAL.txt: the outputs of
  ksum.py and final.py on these lines; STATED.txt: the stated bound, which quick.sh gives to final.py.
- SHA256SUMS, LICENSE (MIT).

## 13. Prior work, and what was searched (30 December 2026)

| source | finding |
|---|---|
| Page of the constant 113a with its pull requests, 30 December 2026 | lower bounds 1/4 [Pap1977], 0.2735 [Eri2026-OC], 0.27357 [Eri2026-MM], 0.2740588764 [Ye2026-MM], 0.2764107204 [Tir2026-113a] (pull request 1668, carried by 1691), 0.277078809465 [Gast2026-MM] and 0.281515289158 [Gast2026-OP] (pull request 1691, merged 30 December 2026) |
| [Tir2026-113a], the row and the reference on the page | four parts at a = 17/20, b0 = 1/2: capped vertex rule; three-disc cut; packing cap N <= K(b) with a Boros and Prekopa bound of degree 3; single-linkage blossoms with an envelope for the union area. Proof text compared at commit aaebf66; verifier not read or run |
| [Eri2026-MM] | for this text only its row on the page was read: the rule with a = 17/20; first order |
| [Eri2026-OC], [Ye2026-MM], [Pin-c113a] | not read; only the page of the constant was read |
| [Gast2026-MM], its row and its reference on the page | three parts at (a, c) = (17/20, 3/4): vertex term with a count of pairs of failed candidates; the triple term of [Tir2026-113a]; an extra charge on crossing edges. README and parts of two sections compared at commit 9e25e72; programs not run |
| [Gast2026-OP], its row and its reference on the page; its texts at commit 1c5c59bf | three parts at (a, c) = (17/20, 3/4): vertex term; triple term with the slack of the inner edges and an order of the outside points; mutual pairs. The ideas of sections 7A and 7B are taken from these texts; compared statement by statement in the attribution above; programs not read or run |
| Collection with its pull requests, catalogue of AIRR.SCIENCE, Zenodo, arXiv (the 600 newest titles since 23 December 2026 in math.PR, math.CO, cs.CG), a web search for the numbers 0.2764107204 and 0.281515289158; 30 December 2026, 15:44 to 16:02 UTC | no lower bound above 0.281515289158 found |

Sections 2 to 7 claim no new method: there the claim is a larger certified value from the same inequalities.
Sections 7A and 7B: the ideas are J. Gast's (see the attribution); Lemma 7A.5 (ii) was not found in the texts named here;
no wider search for it was made.

## 14. What this text does not do

- The programs of [Tir2026-113a], [Gast2026-MM] and [Gast2026-OP] were not run.
- Mutual pairs [Gast2026-OP] are not used.
- Lemmas 9B.4 and 9B.5 (the tilted form and the cut of program 2) are forms of that program alone; its own tests
  do not reach the cut, which rests on the proof and on the separate tests of 9B.2.

## References

- [BdMM1997] J. H. Boutet de Monvel and O. C. Martin, Mean field and corrections for the Euclidean minimum matching problem, Phys. Rev. Lett. 79 (1997), 167-170.
- [BP1989] E. Boros and A. Prekopa, Closed form two-sided bounds for probabilities that at least r and exactly r out of n events occur, Math. Oper. Res. 14 (1989), 317-342.
- [Eri2026-MM] L. Eriksson, Two bounds for Papadimitriou's matching constant and the cost of recursive straight-line partitions, AIRR.SCIENCE, 23 December 2026, ARR-2026-1R91C8S60G8JX89C.
- [Eri2026-OC] L. Eriksson, Odd cuts and the planar Euclidean matching constant, AIRR.SCIENCE, 23 December 2026, ARR-2026-08X5PJ5GBK975RMD.
- [Gast2026-MM] J. Gast, Counting repeated exclusions and pricing odd triples in random Euclidean matching, 30 December 2026, github.com/jg-codes/random-euclidean-matching, commit 9e25e72.
- [Gast2026-OP] J. Gast, An ordered Poisson argument for lower bounds on random Euclidean matching, 30 December 2026, github.com/jg-codes/random-euclidean-matching, commit 1c5c59bf, folder v2.
- [Pap1977] C. H. Papadimitriou, The probabilistic analysis of matching heuristics, Proc. 15th Allerton Conference (1977), 368-378.
- [Pin-c113a] The isolated-triple certificate in the folder c113a of the repository github.com/rpinho/math (commit 1a408fa), as cited on the page of the constant.
- [Rhe1993] W. T. Rhee, A matching problem and subadditive Euclidean functionals, Ann. Appl. Probab. 3 (1993), 794-801.
- [Ste1981] J. M. Steele, Subadditive Euclidean functionals and nonlinear growth in geometric probability, Ann. Probab. 9 (1981), 365-376.
- [Tir2026-113a] N. Tiruviluamala, A Zero-Float Third-Order Bonferroni and Edmonds 3-Vertex Blossom Lower Bound for the Planar Random Euclidean Minimum Matching Constant, 29 December 2026, github.com/theslyprofessor/c113a-2d-matching-blossom-2026, commit aaebf66.
- [Ye2026-MM] Z.-N. Ye, Lower bounds for random Euclidean minimum matching in dimensions two and three, preprint and verification archive, doi:10.5281/zenodo.25748566, 29 December 2026.
