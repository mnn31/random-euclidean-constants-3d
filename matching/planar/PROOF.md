# A lower bound beta_MM(2) >= 0.2774 for the planar random Euclidean matching constant

Manan Gupta, 30 December 2026. Status: computer-assisted, not peer reviewed.
Two separately written programs give the number (section 10).

**Result.** beta_MM(2) >= 0.2774.
- Earlier rigorous or claimed lower bounds: 1/4 [Pap1977]; 0.2735 [Eri2026-OC]; 0.27357 [Eri2026-MM];
  0.2740588764 [Ye2026-MM]; 0.2764107204 [Tir2026-113a]; 0.277078809465 [Gast2026-MM].
- Simulated value: 0.3104(2) [BdMM1997].

**Attribution.** The method is not ours. Our part is a sharper evaluation of integrals that others set up.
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
- **Ours:** only the evaluation (section 9). Areas of unions of discs are taken exactly, in place of envelopes;
  on a box of the grid the integrand is bounded with the mean of the empty area, not only with its extreme
  values (Lemmas 9.2 to 9.4); and the third order inequality is used in a form that needs no bound on the number
  of bad points (Lemma 6.1). The gain over 0.2764107204 comes from there and from nothing else.
- The claim 0.277078809465 of J. Gast [Gast2026-MM] appeared on 30 December 2026, while the programs of this text
  were running. By the page of the constant it has three parts at (a, c) = (17/20, 3/4): a vertex term
  0.276102603613980187 (the capped rule, refined by counting pairs of failed candidates), the triple term of
  [Tir2026-113a] 0.0008252544074099, and an extra charge on crossing edges 0.00015095144376444. It corrects
  the first moment in another way: it adds back pairs of bad points whose first member is the earliest eligible
  point, with no third order term. Its extra charge, from the actual prices of outside points, is a step that this
  text does not have. The comparison is with its README and parts of the sections on pairs and on the extra charge,
  made after both programs here had been written; nothing of it is used here.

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
  and pref_k = 2 Gamma(k + 3/2)/pi^(k + 1/2).
- F_k(y) = (1 + y)^(-(k + 3/2)) and psi_k(u, d) = F_k(u/pi) - F_k((u + d)/pi) for u, d >= 0.
- Some letters are used twice, and the section says which is meant: x is a level in (0, b0] and, in section 4
  only, a point of a triple; u is a point (sections 2 to 4) and an area (sections 6, 8, 9); z is a point and, with
  an index T, the blossom variable z_T; y is a point and, with an index, the potential y_v; W is an event
  (section 5) and, with an index j, a number (section 8).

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

## 8. The finite statement

**Proposition 8.1.** Cut (0, b0] into slices S_1, .., S_n. Let W_j, A_j, B_j, C_j and J_lo be numbers with

    W_j <= integral over S_j of g(x) dx,           A_j >= integral over S_j of m_1(x) dx,
    0 <= B_j <= integral over S_j of m_2(x) dx,    C_j >= integral over S_j of m_3(x) dx,     J_lo <= J,

and let I be a finite set of integers i >= 2. Then, with a = 17/20, b0 = 1/2:

    beta >= 1/4 + sum over j of [ W_j - A_j + max( 0 , max over i in I of ( c2(i) B_j - c3(i) C_j ) ) ] + J_lo.

*Proof.* Theorem 4.1, (5.1) and section 7 give beta >= 1/4 + integral_0^{b0} E^0[(r/2)[E_x]] dx + J. On a slice S_j
use (6.2) with the same choice for all x of the slice: either the bracket 1 - N, or one i in I. Integrate over
the slice; c2(i) and c3(i) are >= 0, so B_j from below and C_j from above are on the safe side. QED

So a program must give g from below, m_1 from above, m_2 from below, m_3 from above, J from below. The number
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
- **J_lo.** Cells [sigma_0, sigma_1] x [phi_0, phi_1] x [tau_0, tau_1] with phi_0 >= arccos(1/(2 sigma_1)) lie in the
  domain. On a cell the factor sigma is at least sigma_0, and V3 is at most the area of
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

- **Program 1** (program1/, rules in program1/README.md). Intervals of doubles with the rounding mode downward;
  pi, square root, arctangent, sine and cosine enclosed by the program itself. Areas of unions of up to 5 discs by
  the arc formula with intervals; where a comparison is not decided, the radii are moved in the safe direction
  and the area is computed again. The centres of the discs are doubles with a proved error bound, which is taken
  off the inner radii and added to the outer radii. Shares from 8 x 8 sub-cells per cell. It stops if a cell is
  not smaller than the least distance of two points of the domain. u_lo and u_hi are areas of unions.
- **Program 2** (program2/, rules in program2/README.md). Written from SPEC.md alone, without program 1.
  Its own interval arithmetic and its own area routines for intersections and unions of up to 6 discs (two
  methods, tested against each other and against areas by slices). Every ring has the same number of sectors, so
  that all quantities of two cells come from one table per slice. For k = 3 it does not use the union of three
  discs: u_lo = sum of alpha^I - sum of lambda^I (the common part of three discs is left out) and
  u_hi = sum of alpha^O - sum of lambda^O + the smallest lambda^O; in the same way d_hi takes off only the largest
  covered part of D and d_lo takes off the sum of the covered parts. These are weaker than the areas of section
  9.2 and on the safe side. G is formed with the same u_lo as the chord. The third disc of a blossom cell is put
  at the upper end of sigma, as in 9.4.

## 10. Certification

Each program has two runs on 4 threads (30 December 2026, UTC): a first run of all 64 slices, and a finer run
that goes through the slices from x = 1/2 downward. Every part line is a proved bound of the integral of its
slice, so for each slice and each quantity the better line of the two runs is taken (the largest W and B, the
smallest A and C). SLICES.txt names the run and the grid of every line taken.
At the time of this text the finer run has reached 32 of 64 slices in program 1 and 31 of 64 in
program 2; the other slices use the first run.

| term | program 1 | program 2 | side | float value (section 11) |
|---|---|---|---|---|
| sum of W_j | 0.0394329184 | 0.0394331946 | below | 0.039433 |
| sum of A_j | 0.0151947176 | 0.0152035925 | above | 0.01514 |
| sum of B_j | 0.0027506065 | 0.0028091437 | below | 0.00289 |
| sum of C_j | 0.0004027880 | 0.0003791716 | above | 0.00030 |
| J_lo | 0.0008245492 | 0.0008243150 | below | 0.00084 |
| chosen i (number of slices) | none: 1, i = 2: 63 | i = 2: 64 | | |
| slices with A, B, C from the finer run | A: 31, B: 31, C: 32 | A: 32, B: 32, C: 31 | | |
| beta >= | 0.2774105699 | 0.2774838894 | | 0.2777 |

Grids. Program 1, first run: cells with h = 1/20 (C), 1/40 (B), 1/320 with 8 sub-slices (A); finer run: h = 1/36
(C), 1/80 on the two halves of a slice (B), 1/1280 with 32 sub-slices (A); J_lo with 1000^3 cells, sigma < 16,
tau < 8. Program 2, first run: h = 0.035 with 192 sectors (C), 0.0125 with 512 sectors and 2 sub-slices (B),
0.005 with 1024 sectors and 8 sub-slices (A), J_lo with 3.6 * 10^7 cells, sigma < 8, tau < 4; finer run: h = 0.02
with 320 sectors (C), 0.00625 with 1024 sectors and 4 sub-slices (B), 0.0025 with 2048 sectors and 16 sub-slices
(A), J_lo with 3.8 * 10^8 cells, sigma < 12, tau < 6.

The part lines of the first runs were made with exactly the source files of this folder. The lines of the finer
runs were made with the same source files (checksums in program1/run/SOURCES.sha256 and
program2/run_full/sha256.txt).

readd.py adds the part lines of both programs again in exact fractions, with code of its own, takes the better
line by the same rule, and repeats both final lines. We state the weaker of the two values, rounded down:
**beta_MM(2) >= 0.2774.**

The two programs do not agree digit for digit and are not meant to: they use different cells and different
bounds on a box. Both are below the float value 0.2777 of Proposition 8.1. Most of the distance to it is in
C_j, which is of first order in the size of the cells: the sums of C_j are 1.33 and 1.25 times the float
value of the integral of m_3. Both are above 0.277078809465.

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
   the table there (program1/run/pt.txt, program2/points.txt). Program 1 has a test build that compares random
   boxes with sampled means (program1/README.md). Program 2: 2400 random boxes against sampled points with an own
   area routine, no wrong bound; its area routines against areas by slices on 136,000 values, none outside; its
   loops over pairs and triples of cells against plain loops (program2/tbox113.txt, tdiscs.txt, count.txt).
7. **Lemmas on random planar sets** (sim/t_lemmas.py): 3,000 random sets of 5 to about 60 points, uniform or in
   clumps: Lemmas 2.1, 3.1 and 3.2 on all 1,977,060 pairs (17,452 clusters, 8,370 with z_T > 0); Lemma 3.3 against 11,766 exact minimum
   matchings of subsets of up to 12 points, even and odd, every choice of the free point; Lemma 7.1 on 60,000
   random cases with outside points near the three circles: no violation beyond rounding (1e-12).

## 12. Files

- PROOF.md, this text; README.md; SPEC.md, the statement from which program 2 was written.
- program1/: c113a.c, geo.h, iv.h, ugeo.h, selftest.h, run.sh, run_full.sh, sum.py; run/ with the part lines of
  both runs.
- program2/: m113.c, discs.h, iv.h, run113.sh, sum113.py, its tests and their outputs; run_coarse/ and run_full/
  with the part lines.
- readd.py: adds the part lines of both programs again in exact rational arithmetic and repeats the final lines;
  SLICES.txt is its list of the lines taken, slice by slice.
- sim/: the checks of section 11 (not part of the proof).
- SHA256SUMS, LICENSE (MIT).

## 13. Prior work, and what was searched (30 December 2026)

| source | finding |
|---|---|
| Page of the constant 113a with its open pull requests, 30 December 2026 | lower bounds 1/4 [Pap1977], 0.2735 [Eri2026-OC], 0.27357 [Eri2026-MM], 0.2740588764 [Ye2026-MM], 0.2764107204 [Tir2026-113a] (pull request 1668, open), 0.277078809465 [Gast2026-MM] (pull request 1691, open, 30 December 2026) |
| [Tir2026-113a], the row and the reference on the page | four parts at a = 17/20, b0 = 1/2: capped vertex rule; three-disc cut; packing cap N <= K(b) with a Boros and Prekopa bound of degree 3; single-linkage blossoms with an envelope for the union area. Proof text compared at commit aaebf66; verifier not read or run |
| [Eri2026-MM] | for this text only its row on the page was read: the rule with a = 17/20; first order |
| [Eri2026-OC], [Ye2026-MM], [Pin-c113a] | not read; only the page of the constant was read |
| [Gast2026-MM], its row and its reference on the page | three parts at (a, c) = (17/20, 3/4): vertex term with a count of pairs of failed candidates; the triple term of [Tir2026-113a]; an extra charge on crossing edges. README and parts of two sections compared at commit 9e25e72; programs not run |
| Collection with its pull requests, catalogue of AIRR.SCIENCE, Zenodo, arXiv (titles of the past week in math.PR, math.CO, cs.CG), a web search for the number 0.2764107204; 30 December 2026, 03:04 to 03:07 UTC | no lower bound above 0.2764107204 at that time |

Nothing in this text is claimed as a new method. The claim is a larger certified value from the same
inequalities.

## 14. Not finished

The rest of the finer runs of both programs. They can only raise the two values.

## References

- [BdMM1997] J. H. Boutet de Monvel and O. C. Martin, Mean field and corrections for the Euclidean minimum matching problem, Phys. Rev. Lett. 79 (1997), 167-170.
- [BP1989] E. Boros and A. Prekopa, Closed form two-sided bounds for probabilities that at least r and exactly r out of n events occur, Math. Oper. Res. 14 (1989), 317-342.
- [Eri2026-MM] L. Eriksson, Two bounds for Papadimitriou's matching constant and the cost of recursive straight-line partitions, AIRR.SCIENCE, 23 December 2026, ARR-2026-1R91C8S60G8JX89C.
- [Eri2026-OC] L. Eriksson, Odd cuts and the planar Euclidean matching constant, AIRR.SCIENCE, 23 December 2026, ARR-2026-08X5PJ5GBK975RMD.
- [Gast2026-MM] J. Gast, Counting repeated exclusions and pricing odd triples in random Euclidean matching, 30 December 2026, github.com/jg-codes/random-euclidean-matching, commit 9e25e72.
- [Pap1977] C. H. Papadimitriou, The probabilistic analysis of matching heuristics, Proc. 15th Allerton Conference (1977), 368-378.
- [Pin-c113a] The isolated-triple certificate in the folder c113a of the repository github.com/rpinho/math (commit 1a408fa), as cited on the page of the constant.
- [Rhe1993] W. T. Rhee, A matching problem and subadditive Euclidean functionals, Ann. Appl. Probab. 3 (1993), 794-801.
- [Ste1981] J. M. Steele, Subadditive Euclidean functionals and nonlinear growth in geometric probability, Ann. Probab. 9 (1981), 365-376.
- [Tir2026-113a] N. Tiruviluamala, A Zero-Float Third-Order Bonferroni and Edmonds 3-Vertex Blossom Lower Bound for the Planar Random Euclidean Minimum Matching Constant, 29 December 2026, github.com/theslyprofessor/c113a-2d-matching-blossom-2026, commit aaebf66.
- [Ye2026-MM] Z.-N. Ye, Lower bounds for random Euclidean minimum matching in dimensions two and three, preprint and verification archive, doi:10.5281/zenodo.25748566, 29 December 2026.
