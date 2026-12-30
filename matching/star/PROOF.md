# A lower bound beta_MM(3) >= 0.2963 for the 3D random Euclidean matching constant

Manan Gupta, 30 December 2026. Status: computer-assisted, not peer reviewed.
Two separately written programs give the number (section 9).

**Result.** beta_MM(3) >= 0.2963.
- Earlier rigorous or claimed lower bounds: 0.276980 [BvR1990]; 0.2934 [Gup2026-3D]; 0.2945778054 [Ye2026-MM];
  0.2950595577 [Tir2026-113b]; 0.296153568564 [Gast2026-MM].
- Simulated value: 0.3172(2) [HBM1998].

**Attribution.** The method is mostly not ours.
- The vertex rule p = (a r + h)/2 ("a charge at the other endpoint") is L. Eriksson's planar lower bound
  [Eri2026-MM]; its 3D version with the two-ball exclusion is [Gup2026-3D].
- The cap y = min(p, (1 + b0) r/2), the single-linkage triples, the blossom variable z_T, its feasibility and
  the three-point integral are N. Tiruviluamala's [Tir2026-113b]. Sections 2, 3 and 7 below are statements of that work,
  proved here again in our own words; the limit (section 4) is written for the potentials of the whole Poisson
  sample, as in [Gup2026-3D].
- Isolated triples were used first for this constant by Z.-N. Ye [Ye2026-MM]. No step of that paper is used here,
  and we have not read the preprint; we know its bound from the page of the constant.
- For the planar constant, N. Tiruviluamala [Tir2026-113a] already goes beyond the first moment for the same capped
  rule: with a packing cap for the number of bad points and their second and third factorial moments (an inequality
  of Boros and Prekopa). We use another correction, the star, which needs one integral over pairs and no packing cap.
- **The star term (section 6)**, a second-order correction of the first-moment exclusion, was found here separately,
  but it is not new: J. Gast [Gast2026-MM] published nearly the same correction for both constants on 30 December
  2026, before this file was public. There the first eligible point takes the place of the second nearest point. No
  step of that work is used here.
- **Our addition:** two
  programs for all terms at a = 3/4, b0 = 8/25; and exact volumes of unions of three balls in the star and blossom
  integrals, in place of envelopes. The star inequality itself is the classical bound of Hunter [Hun1976] and
  Worsley [Wor1982] for the probability of a union, with a star as the tree.

## 0. Normalisation and notation

- U_1, U_2, ... are i.i.d. uniform in [0,1]^3 and X_n = {U_1, ..., U_n}.
- For a finite set X in R^3, M(X) is the least total Euclidean length of a matching that covers all of X,
  except exactly one point when |X| is odd. Each edge is counted once.
- M(X_n)/n^(2/3) -> beta = beta_MM(3) almost surely [Pap1977], [Ste1981], [Yuk1998].
- Pi is a homogeneous Poisson process of intensity 1 in R^3. K = 4 pi/3. Q_l = [0, l]^3. B(p, R) is the open
  ball, |.| is volume, e_1 = (1, 0, 0). E^0 is the mean for Pi with a point added at 0 (Palm mean), E^{0,y,z}
  with points added at 0, y, z.
- Parameters: **a = 3/4, b0 = 8/25.** For a level x in (0, b0) and s >= 1:

      b(x) = 1 - x/a,     m(x) = 1 + x/(1 - a),     c(x, s) = b(x) + (s - 1)/a.

  Then 0 < b < 1; for 1 <= s < m: s - 1 < c(x, s) < s and c >= b; c(x, m) = m.
- lens(R1, R2; d) = |B(0, R1) n B(d e_1, R2)| = pi (R1 + R2 - d)^2 (d^2 + 2d(R1 + R2) - 3(R1 - R2)^2)/(12 d)
  for |R1 - R2| <= d <= R1 + R2; it is 0 for larger d and the smaller ball for smaller d.
- E r = Gamma(4/3) K^(-1/3) = 0.5539603 is the mean distance from a point of Pi to its nearest point:
  under E^0, P(r_0 > r) = exp(-K r^3). We use, for v >= 0,

      E^0[r_0 exp(-K v r_0^3)] / E r = (1 + v)^(-4/3),
      E^0[r_0^4 exp(-K v r_0^3)] / E r = (4/(3K)) (1 + v)^(-7/3),                                   (0.1)
      E^0[r_0^7 exp(-K v r_0^3)] / E r = (28/(9K^2)) (1 + v)^(-10/3),

  which follow from E^0[r_0^k exp(-w r_0^3)] = K Gamma(k/3 + 1)/(K + w)^((k+3)/3).
- Some letters are used twice, and the section says which is meant: x is a level in (0, b0) and, in section 4
  only, a point of a triple; w is a point (sections 2 and 5), a cosine (sections 6 and 8) and a length (section 7);
  V is a point set (sections 2 to 4) and a volume (section 6). J_t in section 4 is the triple integral itself;
  J in section 7 is that integral divided by E r/2.

## 1. Two deterministic lemmas

**Lemma 1.1 (worst case).** For every finite X in [0,1]^3, M(X) <= 3 |X|^(2/3).

*Proof.* Let k >= 2 points in the unit cube have least distance delta. The balls of radius delta/2 round them are
disjoint and lie in a cube of side 1 + delta, so k (pi/6) delta^3 <= (1 + delta)^3; with delta <= sqrt 3 this gives
delta <= C0 k^(-1/3), C0 = (1 + sqrt 3)(6/pi)^(1/3) < 3.4. Match the closest pair, remove it, and repeat. The u-th
last step has at least 2u points, so M(X) <= C0 2^(-1/3) sum_{u <= k/2} u^(-1/3) <= (3/4) C0 k^(2/3) < 3 k^(2/3). QED

**Corollary 1.2.** For finite A, B in [0,1]^3 with |B| = j: |M(A u B) - M(A)| <= 3 (j + 1)^(2/3).
(Upward: keep a best matching of A and match B together with the free point of A, if any. Downward: in a best
matching of A u B delete the edges that touch B and match the at most j + 1 exposed points of A among
themselves.) On Q_l all lengths scale by l.

## 2. The rule (Eriksson) and the cap (Tiruviluamala)

Let V be a locally finite set of points of R^3 with at least 2 points. For v in V:

    r_v = min over w != v of |vw|,     h_v = min over w != v of ( |vw| - a r_w ),
    p_v = (a r_v + h_v)/2,             y_v = min( p_v, (1 + b0) r_v / 2 ).

**Lemma 2.1.** For distinct u, q in V:
(i) (1 - a) r_v <= h_v <= r_v, so r_v/2 <= y_v <= (1 + b0) r_v/2;
(ii) y_u + y_q <= p_u + p_q <= |uq|;
(iii) y_q <= min( (1 + b0)|uq|/2 , (1 + a)|uq|/2 - a r_u/2 ).

*Proof.* (i) r_w <= |vw|, so |vw| - a r_w >= (1 - a)|vw| >= (1 - a) r_v; only finitely many w lie in a ball, so
the minimum is attained. For w the nearest point of v: h_v <= r_v - a r_w <= r_v. (ii) h_u <= |uq| - a r_q and
h_q <= |uq| - a r_u; add. (iii) r_q <= |uq| gives the first bound; p_q <= (a|uq| + |uq| - a r_u)/2 the second. QED

**Layer formula.** By (i), t_v = h_v/r_v - (1 - a) lies in [0, a], and

    y_v = (r_v/2) ( 1 + integral over x in (0, b0) of [ h_v > (1 - a + x) r_v ] dx ).                (2.1)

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

## 4. The limit

**Theorem 4.1.**

    beta >= E^0 y_0  +  integral over y, z with |y| < |z| < |y - z| of E^{0,y,z}[ z_T ; T = {0, y, z} is a cluster ] dy dz.

*Proof.* Almost surely Pi is locally finite and infinite and no two of its distances are equal. Take V = Pi.

1. **Poisson cube.** Let X = Pi n Q_l and M a best matching of X. By Lemma 3.3, and because v* lies in at most
   one cluster,

       M(X) >= sum_{v in X} y_v - max_{v in X} y_v + sum_{T inside X} z_T - max_{T meets X} z_T.           (4.1)

   - By the Mecke formula and stationarity, E sum_{v in X} y_v = l^3 E^0 y_0. (The potentials use all of Pi;
     points outside Q_l are allowed in the minima.)
   - y_v <= r_v, so E max_{v in X} y_v <= (E sum_{v in X} r_v^2)^(1/2) = (l^3 E^0 r_0^2)^(1/2) = O(l^(3/2)).
   - Triples. Each triple has exactly one labelling (x, y, z) with |xy| < |xz| < |yz|. Fix t > 0 and count only
     the clusters with x in [t, l - t]^3 and |xy|, |xz| <= t; they lie in Q_l. By the Mecke formula for three
     points and stationarity, the mean of the sum of their z_T is (l - 2t)^3 J_t, where J_t is the integral of
     the theorem over |y|, |z| <= t.
   - For every u in T: z_T <= Phi(R_u^out, r_u) <= R_u^out(T)/2 <= D_3(u)/2, with D_3(u) the distance from u to its
     third nearest point (one of the three nearest points of u is outside T). If T meets X, take u in T n X;
     so the maximum of z_T over these T is at most the maximum of D_3(u)/2 over the points u of X, and
     E max_{T meets X} z_T <= (1/2)(l^3 E^0 D_3^2)^(1/2) = O(l^(3/2)).
     (E^0 D_3^2 is finite: P(D_3 > s) = exp(-K s^3)(1 + K s^3 + K^2 s^6/2).)

   So E M(Pi n Q_l) >= l^3 E^0 y_0 + (l - 2t)^3 J_t - O(l^(3/2)).
2. **From the Poisson cube to n points.** Let N be Poisson(n), independent of the U_i; then Pi_n = {U_1, ..., U_N}
   is a Poisson process of intensity n on [0,1]^3. By Corollary 1.2 and Jensen,
   |E M(X_n) - E M(Pi_n)| <= 3 E(|N - n| + 1)^(2/3) <= 3 (sqrt n + 1)^(2/3). With l = n^(1/3), l Pi_n has the law
   of Pi n Q_l and M(Pi_n) = M(l Pi_n)/l. Hence

       E M(X_n)/n^(2/3) >= E^0 y_0 + (1 - 2t/l)^3 J_t - O(n^(-1/2)) - O(n^(-1/3)).

3. **Limit.** M(X_n)/n^(2/3) -> beta almost surely and is at most 3 (Lemma 1.1), so E M(X_n)/n^(2/3) -> beta by
   dominated convergence, and beta >= E^0 y_0 + J_t for every t. Let t grow (monotone convergence). QED

## 5. The first term: the capped first moment

Put a point at 0. Let r = r_0 and Y the nearest point. Given r and Y, the other points form a Poisson process on
{|w| > r} (Mecke formula at Y). Scale lengths by 1/r and turn Y to e_1: the other points form a Poisson process
Pi' of intensity r^3 outside B(0, 1).

Fix a level x in (0, b0) and write b, m, c(s) for b(x), m(x), c(x, s). By (2.1) and (0.1),

    E^0 y_0 = (E r/2) ( 1 + integral_0^{b0} L(x) dx ),     L(x) = E^0[ r_0 ; E_x ] / E r,     E_x = { h_0 > (1 - a + x) r_0 }.   (5.1)

Call a point w **bad** if |w| - a r_w <= (1 - a + x), in scaled lengths: r_w is the distance from w to its nearest
point in the scaled set {0, e_1} u Pi'. E_x is the event that no point is bad.

- **Y is bad** iff r_Y >= b. The point 0 is at distance 1 > b from Y, so Y is bad iff
  D = B(e_1, b) minus B(0, 1) has no point of Pi'. Let W = {Y is not bad}.
- **A point w of Pi' at distance s** is bad iff r_w >= c(s) (because (s - (1 - a + x))/a = c(s)). For s > m this
  is impossible, since r_w <= |w| = s < c(s). For 1 < s < m we have c(s) < s, so 0 is outside B(w, c(s)), and w
  is bad iff |w - e_1| >= c(s) and B(w, c(s)) has no other point of Pi'. (The cases s = m and |w - e_1| = c(s)
  have probability 0.) Let F be the set of bad points of Pi' and N = |F|.

Then [E_x] = [W][N = 0] >= [W](1 - N), and by the Mecke formula on Pi' and (0.1):

    L(x) >= L1(x) - L2(x),
    L1(x) = 1 - (1 + Bt)^(-4/3),          Bt = |D|/K = b^3 (8 + 3b)/16,
    L2(x) = integral over 1 < s < m, -1 < u < Ucap of 2 s^2 ( (1 + At)^(-7/3) - (1 + At + Bt - Vcut)^(-7/3) ) du ds,

with z = s (u, sqrt(1 - u^2), 0) and

    Ucap(x, s) = (s^2 + 1 - c^2)/(2s)                       (u <= Ucap iff |z - e_1| >= c),
    At(x, s)   = |B(z, c) minus B(0, 1)|/K = c^3 - lens(1, c; s)/K,
    Vcut(x, s, u) = |B(e_1, b) n B(z, c) minus B(0, 1)|/K.

(A bad z needs its ball empty: volume K At r^3. W then needs a point in D minus B(z, c): volume
K (Bt - Vcut) r^3, a region disjoint from the first. The inserted z is not in D because |z - e_1| >= c >= b.
The factor 2 s^2 is (4/(3K)) times 2 pi s^2.) Put

    I1 = integral_0^{b0} L1(x) dx,     I2 = integral_0^{b0} L2(x) dx.

With Vcut replaced by 0 this is formula (2) of [Gup2026-3D] with the cap; the three-ball volume Vcut is in
[Tir2026-113b] through an envelope and is exact here.

## 6. The second term: the star

Let q be the nearest point of Pi' to 0, that is, the second nearest point of 0.

**Lemma 6.1 (star).** [E_x] >= [W] ( 1 - N + [q in F](N - 1) ).

*Proof.* [E_x] = [W][N = 0]. If q is not in F, the bracket is 1 - N <= [N = 0]. If q is in F, then N >= 1 and the
bracket is 0. QED

This is the bound P(no bad point) >= 1 - sum P(A_z) + sum over the edges of a tree P(A_z and A_z') of [Hun1976],
[Wor1982], for the star with centre q, written pointwise. It is exact when q is bad or when N <= 1.

So L(x) >= L1(x) - L2(x) + L3(x) with L3(x) = E^0[ r_0 [W] S ]/E r, S = [q in F] * (number of z in F, z != q).
S counts the ordered pairs (q, z) of different points of Pi' such that B(0, |q|) has no point of Pi' and both are
bad. By the Mecke formula for two points and (0.1),

    I3 = integral_0^{b0} L3(x) dx = integral over x in (0, b0), (q, z) in G(x) of
         (28/(9K^2)) ( (1 + U)^(-10/3) - (1 + U + V)^(-10/3) ) dq dz dx,

    G(x):  1 < |q| <= |z| < m,   |q - e_1| >= c_q,   |z - e_1| >= c_z,   |q - z| >= c_z      (c_q = c(x, |q|), c_z = c(x, |z|)),
    U = |B(0, |q|) u B(q, c_q) u B(z, c_z)|/K - 1,
    V = |B(e_1, b) minus ( B(0, |q|) u B(q, c_q) u B(z, c_z) )|/K.

(The three balls must be empty; the unit ball lies in B(0, |q|), hence "- 1". Each of q, z is outside the ball
of the other because c_q <= c_z <= |q - z|, and e_1 is outside both. W needs a point in the rest of D.)

The fourth volume is bounded from below without a union of four balls:

    V >= Vlo = max( 0 , b^3 - lens(b, |q|; 1)/K - P_q - P_z ),
    P_q = |B(e_1, b) n B(q, c_q) minus B(0, |q|)|/K,     P_z = |B(e_1, b) n B(z, c_z) minus B(0, |q|)|/K,

because the three removed parts cover B(e_1, b) n (the three balls). The integrand grows in V, so I3 >= I3',
the same integral with Vlo. In the coordinates q = s_q (u_q, sqrt(1 - u_q^2), 0) and z at distance s_z,

    I3' = (7/pi) integral of s_q^2 s_z^2 ( (1 + U)^(-10/3) - (1 + U + Vlo)^(-10/3) )

over x, s_q, s_z and three angles; (7/pi) = (28/(9K^2)) * 2 pi * 2, the last 2 for a mirror symmetry. Program 1
uses u_q, w (the cosine of the angle between q and z) and psi (the angle of z round the axis of q, counted from
the half plane of e_1, 0 < psi < pi), so that the cosine u_z of the angle between z and e_1 is
u_z = u_q w + sqrt(1 - u_q^2) sqrt(1 - w^2) cos psi and |q - z|^2 = s_q^2 + s_z^2 - 2 s_q s_z w. Then U depends on
(x, s_q, s_z, w) only.

## 7. The third term: the blossoms (Tiruviluamala's integral, exact unions)

Label a triple (0, y, z) with |y| = r < |z| = sigma r < |y - z|. Scale by 1/r and turn: y = e_1,
z = sigma (u, sqrt(1 - u^2), 0), sigma > 1, -1 < u < 1/(2 sigma). For tau >= 0 put

    Yz(sigma) = min( (1 + a) sigma/2 - a/2 , (1 + b0) sigma/2 )                    = min( 7 sigma/8 - 3/8 , 33 sigma/50 ),
    rho_x(sigma, tau) = max( sigma , 1 + 2 tau , min( (1 + 2 tau)/(1 - b0) , (1 + 2 tau - a)/(1 - a) ) )
                      = max( sigma , 1 + 2 tau , min( 25 (1 + 2 tau)/17 , 1 + 8 tau ) ),
    w = 2 (Yz + tau),
    rho_z(sigma, tau) = max( sigma , w , min( w/(1 - b0) , (w - a sigma)/(1 - a) ) ) = max( sigma , w , min( 25 w/17 , 4w - 3 sigma ) ),
    V3(sigma, u, tau) = |B(0, rho_x) u B(e_1, rho_x) u B(z, rho_z)|/K.

rho_x and rho_z do not fall when sigma or tau grows.

**Lemma 7.1.** If Pi has no further point in r (B(0, rho_x) u B(e_1, rho_x) u B(z, rho_z)), the balls taken closed
here, then T = {0, y, z} is a cluster and z_T >= tau r. (Closed or open balls have the same probability of
being empty.)

*Proof.* All distances from T to other points exceed sigma r = d_int(T), so T is a cluster, r_0 = r_y = r and
r_z = sigma r. Next h_0 <= |0y| - a r_y = (1 - a) r <= h_0, so y_0 = r/2; the same at y. By Lemma 2.1 (iii) with
u = 0, q = z: y_z <= Yz r. Phi is nondecreasing in d, and Phi(rho r, r)/r >= 1/2 + tau iff rho >= 1 + 2 tau and
(rho >= (1 + 2 tau)/(1 - b0) or rho >= (1 + 2 tau - a)/(1 - a)); so Phi(R_0^out, r) - y_0 >= tau r, and the same at
y. At z: Phi(rho r, sigma r)/r >= Yz + tau iff rho >= w and (rho >= w/(1 - b0) or rho >= (w - a sigma)/(1 - a)). QED

So E^{0,y,z}[z_T ; cluster] >= r integral_0^inf exp(-K V3 r^3) dtau. With dy = 4 pi r^2 dr, dz = 2 pi r^3 sigma^2 dsigma du and
integral of 8 pi^2 r^6 exp(-K V3 r^3) dr = (E r/2) * 4 V3^(-7/3), the triple integral of Theorem 4.1 is at least (E r/2) J,

    J = 4 integral over sigma > 1, -1 < u < 1/(2 sigma), tau > 0 of sigma^2 V3(sigma, u, tau)^(-7/3) dtau du dsigma.

For tau >= 4/43 the radius rho_x is at least 25 (1 + 2 tau)/17, so the integrand falls only like tau^(-7); the
programs integrate over sigma <= 5 and tau <= 3 and leave the rest out (the integrand is positive).

## 8. The finite statement

**Proposition 8.1.**   beta >= (E r/2) ( 1 + I1 - I2 + I3' + J ),   with a = 3/4, b0 = 8/25.

*Proof.* Theorem 4.1, (5.1), sections 5 to 7. QED

A program must give I1 from below, I2 from above, I3' and J from below, E r/2 from below. I2 is split as
I2 = I20 - I2c, where I20 is I2 with Vcut = 0 (then the u integral is the factor 1 + Ucap) and I2c >= 0 is
the gain of Vcut.

The integrands are monotone in the volumes: g(U, V) = (1 + U)^(-p) - (1 + U + V)^(-p) falls in U and grows in V
(p = 7/3 or 10/3); (1 + At + Bt - Vcut)^(-7/3) - (1 + At + Bt)^(-7/3) grows in Vcut and falls in At + Bt. So each
box of a grid needs volumes of balls from one side. Both programs use boxes and bound from the safe side on
each box; boxes that are not inside the domain are left out in lower bounds and taken whole in the upper bound.
(Program 1 has one exception: where a box is cut by a condition on x and the radial variables alone, s < m(x) or
s_q <= s_z, it takes the exact share of the box; see 8.1.)
All sums are of first order in the size of the boxes, which is why the certified value is below the float
value 0.29658.

### 8.1 Rules of program 1

Grids: x_i = 8i/(25N), s_j = 1 + 32 j/(25 N RS), so that m(x_i) = s_(RS i).

- **(N) Nested balls.** For x' >= x, s' <= s and a unit vector e: B(s' e, c(x', s')) lies in B(s e, c(x, s)), because
  c(x, s) - c(x', s') >= (s - s')/a >= s - s'. So over a box the largest ball of q or z sits at the corner
  (x_i, s_(j+1)) and the smallest at (x_(i+1), s_j); B(0, s_q) is largest at s_(j+1).
- **(A) Arcs.** A circular arc of at most a half circle lies in the disc whose diameter is its chord. So the
  points s (w, sqrt(1 - w^2)), w in a cell, lie within rho = half the chord of the middle of the chord.
- **(C) One ball for a cell.** Let the directions of a cell lie within rho of a point, by (A), and let s run
  over [s_j, s_(j+1)]. A ball that covers all balls B(q, c(x, s)) of the cell is built at the upper end only: with
  p the point at distance s_(j+1), |q - p| + c(x, s) <= rho + (s_(j+1) - s) + c(x, s_(j+1)) - (s_(j+1) - s)/a
  <= rho + c(x, s_(j+1)), so B(p, c(x, s_(j+1)) + rho) covers them. In the same way a ball inside all of them is
  built at the lower end: B(p', c(x, s_j) - rho) with p' at distance s_j. The reason is the same as in (N): c grows
  by 1/a > 1 for each unit of s, and the centre moves by 1.
- **(M) A moved ball.** |B(p, R) minus B(p', R)| <= pi R^2 |p - p'|, that is (3/4) R^2 |p - p'| in units of K. So a
  union of balls grows by at most (3/4) R^2 rho when one centre moves by rho. For intersections the ball is made
  larger or smaller by rho instead.
- **(S) Slices.** If two of three balls have their centres on an axis, a plane across the axis cuts them in two
  discs with a common centre (their union is the larger one) and the third ball in a disc at a fixed distance. So
  |B3 n (B1 u B2)| = integral of the area of the intersection of two discs, and
  |B1 u B2 u B3| = |B1 u B2| + |B3| - |B3 n (B1 u B2)|, with |B1 u B2| from the lens formula. The area of the
  intersection of two discs is a closed formula with two arccosines. On a slice [t1, t2] the radii of the discs
  are bounded by their smallest or largest values, and the area is monotone in the radii: lower and upper sums.
  The same with the axis through 0 and e_1 gives |B(e_1, b) n B(z, R) minus B(0, s)| (the first and the third
  ball have their centres on the axis).
- **Arithmetic.** Rounding mode upward in every operation; a lower bound x is kept as an upper bound of -x.
  sqrt is checked with a fused multiply-add; atan (two half-angle steps and the alternating series), cos
  (alternating series) and the cube root (checked by cubing) have their own enclosures; pi is enclosed by two
  neighbouring doubles. No library value is trusted.
- **Star (star.c).** Box: x cell i, s cells j <= k for q and z, w cell, u_q cell, psi cell. U from above: (N) at
  the corner (x_i, s_(j+1), s_(k+1)), (S) along the axis 0q with lower sums, (M) for the arc of z over the w cell.
  Vlo from below: b^3 - lens(b, s_q; 1)/K at (b(x_(i+1)), s_(j+1)) (this volume |B(e_1, b) minus B(0, s_q)| grows
  with b and falls with s_q); P_q and P_z from above by (N), (A) and (S) with upper sums, the removed ball B(0, s_q) at its
  smallest (s_j), and for P_z the largest
  entry over the cells of u_z that the box can reach. A box counts only if u_q <= Ucap and u_z <= Ucap hold on it
  (the limits are taken from below over the box) and |q - z| >= c_z holds on it; the cells of u_q and w are cut
  at these limits. The weight is the exact integral of s_q^2 s_z^2 over the s cells; where s_q <= s_z or
  s_z < m(x) cuts a box, the exact share of the box is taken with the weight at the lower corner.
  (1 + v)^(-10/3) comes from a table with step 1/8192, read on the safe side.
- **First moment (term1.c).** I1: the integrand falls with x; value at the right end of each cell. I20: At from
  below at (x_(i+1), s_j), Bt from above at x_i, 1 + Ucap from above by interval evaluation over the box. A box
  with s_(j+1) <= m(x_i) lies in the domain and has the exact weight, the integral of s^2 over the s cell. A box cut
  by s < m(x) has the weight s_(j+1)^2 (the largest s^2 of the box) times the exact area of its part with
  s < m(x). Boxes above the line are outside the domain. I2c: Vcut from below by (N), (A) and (S)
  (the ball of z made smaller by rho, lower sums), At + Bt from above; only boxes inside the domain.
- **Blossoms (bloss.c).** Cells in (sigma, u, tau), sigma on [1, 2] and [2, 5], tau on [0, 1/10], [1/10, 1/2], [1/2, 3].
  The radii rho_x, rho_z (and Yz) at the upper ends of sigma and tau, where they are largest. The third centre
  is put at one point: sigma at the middle of its cell, the direction at the middle of the chord of the u cell.
  Every centre of the cell is within delta = (half the width of the sigma cell) + (half the chord, by (A)) of
  that point, so by (M) the union grows by at most (3/4) rho_z^2 delta. V3 from above by (S) along the axis
  through 0 and e_1. The u cells are cut at 1/(2 sigma_(j+1)), which is inside the domain.
- **E r/2 (total.c).** E r = integral_0^inf exp(-K r^3) dr >= integral over [0, 3/2], which is the series
  sum_n (-K)^n R^(3n+1)/(n! (3n+1)) at R = 3/2, summed in interval arithmetic to n = 150 (the terms fall from
  n = 14 on, so the rest is below the next term).

### 8.2 Program 2

Program 2 was written from a specification with the content of sections 0, 2, 3 and 5 to 7 and of the first
lines of this section (program2/SPEC.md), without the text of 8.1 and without the first program. Its rules are in
program2/README.md: it rounds downward, evaluates every volume at one corner of a box with a closed formula for
the union of three balls, and uses that this union does not fall when radii or distances of the centres grow. That is not obvious; it is
proved for three balls in program2/GEOMETRY.md (section 9.6 there).

## 9. Certification

### 9.1 Program 1 (program1/)

C with interval arithmetic and the rules of 8.1. Runs of 29 and 30 December 2026 (UTC), on 4 threads or, for J and I2c, on 2 (commands and logs in
README.md):

| term | certified | side | float value | in the constant |
|---|---|---|---|---|
| E r/2 | 0.276980126753 | below | 0.276980139183 | |
| I1 | 0.0992603740 | below | 0.0992603887 | |
| I20 | 0.0394698812 | above | 0.0394573349 | |
| I2c | 0.0010829769 | below | 0.0011508 | 0.0002999 |
| I3' | 0.0051038499 | below | 0.00586 +- 0.00003 | 0.0014136 |
| J | 0.0038398038 | below | about 0.00396 | 0.0010635 |

    beta >= 0.2963180825

### 9.2 Program 2 (program2/)

Written separately (8.2). From its run/SUM_A.txt: E r/2 >= 0.276980139181, I1 >= 0.0992596874,
I2 <= 0.0394763812 (with Vcut = 0), gain of Vcut >= 0.0011050948, I3' >= 0.0050243617, J >= 0.0038886970, and

    beta >= 0.2963137571

### 9.3 The stated bound

readd.py adds the part lines of both programs again in exact arithmetic and repeats both final lines. (For
program 2 it prints 0.2963137572, the hexadecimal final value cut after ten places; program 2 itself prints
0.2963137571, because it rounds down once more. Both are true.)
We state the weaker of the two values, rounded down: **beta_MM(3) >= 0.2963.**

The two programs do not agree digit for digit and are not meant to: they use different boxes and different
bounds on a box. Both are below the float value 0.29658 of Proposition 8.1, and both are above 0.2950595577.

## 10. Cross-checks (float and simulation; not part of the proof)

1. **Simulation of the rule** (sim/sim.py, sim/sim2.py, sim/ana.py): 16 samples of 200,000 uniform points on a
   torus, a = 3/4, b0 = 0.32, scaled with the exact E r. Standard errors from the 16 samples, as printed by ana.py: 0.00001 for the star
   row and for the total; they were not computed for the other rows (the first-moment row should be within
   about 0.00003).

   | quantity | simulation | from the integrals in floats |
   |---|---|---|
   | mean of y (exact rule with cap) | 0.29609 | |
   | first-moment bound (E r/2)(1 + I1 - I2) | 0.29389 | 0.29386 |
   | with the star: (E r/2)(1 + I1 - I2 + I3) | 0.29551 | 0.29549 |
   | blossoms with the exact potential at the third point | 0.00111 | |
   | blossoms as in section 7 (Yz at the third point): (E r/2) J | 0.00109 | 0.00110 |
   | float value of Proposition 8.1 | 0.2966 | 0.29658 |

   Third column: I1 = 0.0992603887, I20 = 0.0394573349, I2c = 0.0011508 (quadrature with two separate volume
   rules), I3' = 0.00586 +- 0.00003 (Monte Carlo), J = 0.00396 (quadrature, sigma <= 5 and tau <= 3).

   So the star recovers 0.00162 of the 0.00220 that the first moment loses.
2. **Star integral by Monte Carlo** (sim/istar3.py): (E r/2) I3' = 0.00165 +- 0.00006, against 0.00162 from the
   simulation of the points.
3. **Other parameters** (same simulation): at Tiruviluamala's point a = 7/10, b0 = 13/50 the float values are
   0.29364 (first moment), 0.29459 (with the star) and 0.29633 (with blossoms, exact potentials); the certified
   total is 0.2950596. Near (3/4, 8/25) the value with star and blossoms changes little: 0.29654, 0.29662, 0.29662
   for a = 0.70, 0.75, 0.80 at b0 = 0.32 (sim/RESULTS.txt).
4. **Programs against float volumes.** In program 1, about 400,000 boxes of the three integrals were compared
   with float volumes at random points of the box (domain conditions, U, Vlo, V3, Vcut, integrand): no violation.
   About 20,000 random cases for each interval function against exact or 60-digit values: no violation. (These
   test programs are not in this folder.) A separate Monte Carlo of the four integrals gave I3' = 0.005848 +- 0.000028, I20 = 0.03957 +- 0.00032,
   I2c = 0.001174 +- 0.000020, all consistent with the bounds. Program 2 has its own checks (program2/README.md).
5. **Lemmas on random point sets.** Lemmas 3.1 and 3.2 on 1,345 random sets of 5 to 199 points (all pairs);
   Lemma 3.3 against exact minimum matchings on subsets of up to 14 points of a larger set (47,675 cases, even
   and odd, every choice of the free point); Lemma 7.1 on 224,246 random cases with outside points near the
   surfaces of the balls: no violation beyond rounding (1e-15). (These test programs are not in this folder.)
6. **Context.** Exact matchings of 1,000 torus points give 0.318 [Gup2026-3D]; the published simulation is 0.3172(2).

## 11. Files

- program1/: ball.h, star.c, term1.c, bloss.c, total.c; logs/ with the part lines of every run; README.md.
- program2/: the second program with its part lines, its sums, its specification and its own README.
- readd.py: adds the part lines of both programs again in exact rational arithmetic and repeats the final line.
- sim/: the simulations of section 10 (not part of the proof).
- SHA256SUMS, LICENSE (MIT).

## 12. Prior work, and what was searched (29 and 30 December 2026)

| source | finding |
|---|---|
| Page of the constant 113b with its open pull requests, 29 December 2026 | lower bounds 0.2769 [BvR1990], 0.2934 [Gup2026-3D], 0.2945778054 [Ye2026-MM], 0.2950595577 [Tir2026-113b] |
| [Eri2026-MM], full text | planar; first-moment exclusion; no second-order term |
| [Tir2026-113b], proof text at commit e9e4c04 (read; the verifier was not run by us) | cap, single-linkage triples, blossom integral with an envelope in two variables; first-moment exclusion with a three-ball envelope; no second-order term |
| [Ye2026-MM] | not read; known only from the page |
| [Tir2026-113a], proof text at commit aaebf66 (searched for the correction terms, not checked) | planar constant, same capped rule; a third-order correction of the first moment by factorial moments and a packing cap; no star |
| [Gast2026-MM], README and parts of the sections on the pair argument and on the raised triple charge at commit 9e25e72 (read on 30 December 2026, after the programs here had ended; the programs there were not run by us) | both constants, capped rule; pairs of bad points whose first member is the earliest eligible point; three-ball overlap; the original triples and a raised triple charge; 0.296153568564 for space |
| [Eri2026-OC], abstract only (full text not read) | planar constant; a hierarchy of lower bounds from packing odd cuts on at most k points; its numerical bound uses single points. As far as we know the first public use of odd cuts for this family of constants, before [Tir2026-113b] |
| Three web searches (matching constant with second-order Bonferroni, Hunter or Worsley bound; Euclidean matching lower bound 2026; minimum matching with second nearest point and void probabilities) | no use of the star step in a bound for a matching constant |

A correction beyond the first moment is therefore not new for this family of constants, and nearly the same correction
as the star was public before this file, for the plane and for space [Gast2026-MM]. The search was short, not a survey.

## References

- [BvR1990] D. Bertsimas and G. van Ryzin, An asymptotic determination of the minimum spanning tree and minimum matching constants in geometrical probability, Oper. Res. Lett. 9 (1990), 223-231.
- [Eri2026-MM] L. Eriksson, Two bounds for Papadimitriou's matching constant and the cost of recursive straight-line partitions, AIRR.SCIENCE, 23 December 2026, ARR-2026-1R91C8S60G8JX89C.
- [Eri2026-OC] L. Eriksson, Odd cuts and the planar Euclidean matching constant, AIRR.SCIENCE, 23 December 2026, ARR-2026-08X5PJ5GBK975RMD.
- [Gup2026-3D] M. Gupta, Bounds for four three-dimensional random Euclidean optimization constants, folder matching/ of the repository random-euclidean-constants-3d (computer-assisted, not peer reviewed).
- [HBM1998] J. Houdayer, J. H. Boutet de Monvel and O. C. Martin, Comparing mean field and Euclidean matching problems, Eur. Phys. J. B 6 (1998), 383-393.
- [Hun1976] D. Hunter, An upper bound for the probability of a union, J. Appl. Probab. 13 (1976), 597-603.
- [Pap1977] C. H. Papadimitriou, The probabilistic analysis of matching heuristics, Proc. 15th Allerton Conference (1977), 368-378.
- [Ste1981] J. M. Steele, Subadditive Euclidean functionals and nonlinear growth in geometric probability, Ann. Probab. 9 (1981), 365-376.
- [Gast2026-MM] J. Gast, Counting repeated exclusions and pricing odd triples in random Euclidean matching, 30 December 2026, not peer reviewed, github.com/jg-codes/random-euclidean-matching, commit 9e25e72.
- [Tir2026-113a] N. Tiruviluamala, A Zero-Float Third-Order Bonferroni and Edmonds 3-Vertex Blossom Lower Bound for the Planar Random Euclidean Minimum Matching Constant, 29 December 2026, github.com/theslyprofessor/c113a-2d-matching-blossom-2026, commit aaebf66.
- [Tir2026-113b] N. Tiruviluamala, A Zero-Float Edmonds 3-Vertex Blossom Lower Bound for the Three-Dimensional Random Euclidean Minimum Matching Constant, 29 December 2026, github.com/theslyprofessor/c113b-3d-matching-blossom-2026, commit e9e4c04.
- [Wor1982] K. J. Worsley, An improved Bonferroni inequality and applications, Biometrika 69 (1982), 297-302.
- [Ye2026-MM] Z.-N. Ye, Lower bounds for random Euclidean minimum matching in dimensions two and three, preprint and verification archive, doi:10.5281/zenodo.25748566, 29 December 2026.
- [Yuk1998] J. E. Yukich, Probability Theory of Classical Euclidean Optimization Problems, Lecture Notes in Math. 1675, Springer, 1998.
