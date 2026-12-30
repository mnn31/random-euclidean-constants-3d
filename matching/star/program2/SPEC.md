# 113b lower (3D minimum matching): the statement and the three integrals to certify

29 December 2026. This is the text from which the second program was written, without sight of the first
(only this sentence was changed for the release; the full proof is in PROOF.md). One float value in section 7
is a little high: the first moment 0.29389 is a simulated value; from the integrals it is 0.29386 (PROOF.md,
section 10). Everything is a LOWER bound for beta = beta_MM(3), the limit of
M(X_n)/n^(2/3) for n uniform points in the unit cube (M = least length of a matching that leaves at most one
point free).

Credits. The rule p = (a r + h)/2 and its layer formula: L. Eriksson (planar); in 3D with the exclusion lemma
and the limit: our note (public folder matching/NOTE.md). The cap, the single-linkage triples, the blossom
variable z_T and its feasibility: N. Tiruviluamala (proof of 29 December 2026); sections 2 and 3 below are
statements of that work, proved here again in our own words. Isolated triples were used first on this page by Ye; no
step of Ye is used here. New in this file when it was written: the star term (section 5; a nearly equal term was published by J. Gast on 30 December 2026) and the blossom integral with exact
unions of three balls (section 6).

## 0. Parameters and notation (exact)

    a = 3/4,   b0 = 8/25.          K = 4 pi / 3.          E r = Gamma(4/3) K^(-1/3) = 0.553960278365...

For a level x in (0, b0) and s >= 1:

    b(x) = 1 - x/a = 1 - 4x/3,     m(x) = 1 + x/(1 - a) = 1 + 4x,     c(x, s) = b(x) + (s - 1)/a = b(x) + 4(s - 1)/3.

Facts: 0 < b < 1; for 1 <= s < m: s - 1 < c(x, s) < s and c >= b; c(x, m) = m; c grows in s.
B(p, R) is the open ball, |.| volume, e_1 = (1, 0, 0). All volumes below are divided by K ("normalised").

    lens(R1, R2; d) = |B(0, R1) n B(d e_1, R2)| = pi (R1 + R2 - d)^2 (d^2 + 2 d (R1 + R2) - 3 (R1 - R2)^2) / (12 d)
                      for |R1 - R2| <= d <= R1 + R2;   0 for d >= R1 + R2;   K min(R1, R2)^3 for d <= |R1 - R2|.

**The inequality to certify.**

    beta  >=  (E r / 2) * ( 1 + I1 - I2 + I3 + J ),

with I1 (section 4), I2 (section 4), I3 (section 5), J (section 6). A program must give a lower bound of I1, an
upper bound of I2, lower bounds of I3 and J, a lower bound of E r / 2, and combine them downward.

## 1. The rule (Eriksson) and the cap (Tiruviluamala)

Let V be a locally finite set of points of R^3 with at least 2 points (a finite set, or a Poisson sample of
the whole space). For v in V:

    r_v = min over w != v of |vw|,     h_v = min over w != v of ( |vw| - a r_w ),
    p_v = (a r_v + h_v)/2,             y_v = min( p_v, (1 + b0) r_v / 2 ).

**Lemma 1.** For distinct u, q in V:
(i) (1 - a) r_v <= h_v <= r_v, so r_v/2 <= y_v <= (1 + b0) r_v / 2;
(ii) y_u + y_q <= p_u + p_q <= |uq|;
(iii) y_q <= min( (1 + b0)|uq|/2 , (1 + a)|uq|/2 - a r_u/2 ).

*Proof.* (i) r_w <= |vw|, so |vw| - a r_w >= (1 - a)|vw| >= (1 - a) r_v (and the minimum is attained, since only
finitely many w lie in a ball). For w the nearest point of v: h_v <= r_v - a r_w <= r_v. (ii) h_u <= |uq| - a r_q
and h_q <= |uq| - a r_u; add. (iii) r_q <= |uq| gives the first bound; p_q <= (a |uq| + |uq| - a r_u)/2 gives
the second. QED

**Layer formula.** t_v = h_v / r_v - (1 - a) lies in [0, a], and

    y_v = (r_v / 2) ( 1 + integral over x in (0, b0) of [ h_v > (1 - a + x) r_v ] dx ).

## 2. Triples and feasibility (Tiruviluamala's Lemmas 3 and 4, own proof)

For a set T of 3 points of V (V has at least 4 points): d_int(T) = the middle one of its three distances;
R_u^out(T) = min over q not in T of |uq| (u in T); R_out(T) = min over u in T of R_u^out(T).
T is a **cluster** if d_int(T) < R_out(T).

**Lemma 2 (clusters are disjoint).** Two different clusters have no common point.

*Proof.* Let T1 != T2 be clusters with a common point and d_int(T1) <= d_int(T2). The two shortest edges of T1
form a path through its three points, with edges of length <= d_int(T1). T1 has a point in T2 and a point
outside T2, so one edge of this path joins a point of T2 to a point outside T2. Hence
R_out(T2) <= d_int(T1) <= d_int(T2), against d_int(T2) < R_out(T2). QED

For a cluster T put

    Phi(d, rho) = min( d/2 , max( (1 - b0) d / 2 , (1 - a) d / 2 + a rho / 2 ) ),
    z_T = max( 0 , min over u in T of ( Phi(R_u^out(T), r_u) - y_u ) ).

Phi is nondecreasing in d. An edge uq is **cut** by T if exactly one of u, q is in T.

**Lemma 3 (feasibility).** For all distinct u, q in V:   y_u + y_q + (sum of z_T over the clusters T cut by uq) <= |uq|.

*Proof.* Write d = |uq|. By Lemma 2 a point is in at most one cluster; a cluster that cuts uq is the cluster of
u or the cluster of q, and these are different (or one is missing).
- No cluster with z_T > 0 cuts uq: Lemma 1 (ii).
- Exactly one, say T containing u (q not in T), has z_T > 0. Then d >= R_u^out(T), and
  y_u + z_T <= Phi(R_u^out(T), r_u) <= Phi(d, r_u) <= max( (1 - b0) d/2 , (1 - a) d/2 + a r_u/2 )
  = d - min( (1 + b0) d/2 , (1 + a) d/2 - a r_u/2 ) <= d - y_q by Lemma 1 (iii).
- Two, T1 containing u and T2 containing q, both with z > 0: y_u + z_T1 <= Phi(R_u^out(T1), r_u) <= R_u^out(T1)/2
  <= d/2 because q is outside T1; the same for q. Add. QED

**Lemma 4 (weak duality with triples).** Let X be a finite subset of V and M a matching on X that leaves at most
one point v* of X free. Then

    length(M) >= sum over v in X, v != v*, of y_v  +  sum of z_T over the clusters T of V with T inside X and v* not in T.

(The clusters, r, h, y, z are those of the whole set V.)

*Proof.* Sum Lemma 3 over the edges of M. Every point of X other than v* is an end of exactly one edge. A
cluster T inside X without v* has three matched points, so at least one edge of M has exactly one end in T,
i.e. is cut by T. All terms are >= 0, so the terms not listed can be dropped. QED

## 3. The limit

**Theorem.** Let Pi be a Poisson process of intensity 1 in R^3, E^0 the mean with a point added at 0, and
E^{0,y,z} the mean with points added at 0, y, z. Then

    beta >= E^0 y_0  +  integral over y, z with |y| < |z| < |y - z| of E^{0,y,z}[ z_T ; T = {0, y, z} is a cluster ] dy dz.

*Proof.* Take V = Pi (locally finite, infinitely many points, all minima attained), Q_l = [0, l]^3,
X = Pi n Q_l, M an optimal matching of X. Lemma 4 gives

    M(X) >= sum over v in X of y_v  -  max over v in X of y_v  +  sum of z_T over clusters T inside X  -  max of z_T over clusters T that meet X

(v* is in at most one cluster, Lemma 2).
- First sum: by the Mecke formula its mean is l^3 E^0 y_0.
- Triples: almost surely the three distances of a triple differ, so each triple has exactly one labelling
  (x, y, z) with |xy| < |xz| < |yz|. Fix t > 0. The clusters with x in [t, l - t]^3 and |xy|, |xz| <= t lie in
  Q_l; by the Mecke formula for three points their z_T have mean (l - 2t)^3 times the integral of the theorem
  restricted to |y|, |z| <= t. Divide by l^3, let l grow, then t (monotone convergence).
- The two maxima: y_v <= r_v, and z_T <= R_u^out(T)/2 <= D_3(u)/2 with D_3(u) the distance from u to its third
  nearest point. E max over Q_l of r_v <= (E sum of r_v^2)^(1/2) = O(l^(3/2)), the same for D_3.
So liminf of E M(Pi n Q_l) / l^3 is at least the right side. From the Poisson cube to n points and to the
limit: steps 2 and 3 of Proposition 1 of matching/NOTE.md, unchanged (they use only the worst-case bound
M(X) <= 3 |X|^(2/3) and the almost sure limit). QED

## 4. First term: the capped first moment (I1 - I2)

Put a point at 0, let r = r_0, Y the nearest point; scale so that r = 1, Y = e_1. Given this, the other points
form a Poisson process Pi' of intensity r^3 outside B(0, 1). For the level x write b, m, c(s) as in section 0.
A point w is **bad** if |w| - a r_w <= (1 - a + x). E_x = {h_0 > (1 - a + x) r_0} = {no bad point}.

- Y is bad iff D = B(e_1, b) minus B(0, 1) has no point of Pi'. W = {Y not bad}.
- A point w of Pi' at distance s is bad iff 1 <= s < m, |w - e_1| >= c(x, s), and B(w, c(x, s)) has no other
  point of Pi'. F = set of bad points of Pi', N = |F|. (For s >= m: |w| - a r_w >= (1 - a) s >= 1 - a + x, bad
  only on a null set. For s < m: c < s, so 0 is not in the ball; r_w >= c iff the ball is empty and Y is outside.)

First moment: [E_x] = [W][N = 0] >= [W] - [W] N. With E[r e^(-K v r^3)] / E r = (1 + v)^(-4/3),
E[r^4 e^(-K v r^3)] / E r = (4 / (3 K)) (1 + v)^(-7/3), and z = s (u, sqrt(1 - u^2), 0):

    I1 = integral over x in (0, b0) of ( 1 - (1 + Bt(b(x)))^(-4/3) ) dx,            Bt(b) = |D| / K = b^3 (8 + 3 b) / 16

    I2 = integral over x in (0, b0), s in (1, m(x)), u in (-1, Ucap(x, s)) of
         2 s^2 ( (1 + At)^(-7/3) - (1 + At + Bt - Vcut)^(-7/3) ) du ds dx

    Ucap(x, s) = (s^2 + 1 - c^2) / (2 s)           (the condition |z - e_1| >= c;  -1 < Ucap < 1 on the domain)
    At(x, s)   = | B(z, c) minus B(0, 1) | / K = c^3 - lens(1, c; s) / K                       (does not depend on u)
    Vcut(x, s, u) = | B(e_1, b) n B(z, c) minus B(0, 1) | / K                                    (three balls)

(The bad point z needs its ball empty: volume At; W then needs a point in D minus B(z, c): volume Bt - Vcut.
z itself is not in D because |z - e_1| >= c >= b.)

Directions. I1: lower bound. I2: UPPER bound over the WHOLE domain; the integrand falls in At, grows in Bt and
falls in Vcut, so At from below, Bt from above, Vcut from below. Vcut >= 0 may be replaced by 0 (this is the
formula (2) of NOTE.md; it costs about 0.0003 in the constant). For each x, the lower bound of the whole
bracket "layer x" (terms 1, 2 and the star term 3 together) may be replaced by 0 if it is negative.

## 5. Second term: the star (I3)

Let q be the nearest point of Pi' to 0 (the second nearest point of 0).

**Lemma S.** [E_x] >= [W] ( 1 - N + [q in F] (N - 1) ).

*Proof.* [E_x] = [W][N = 0]. If q is not in F: 1 - N <= [N = 0]. If q is in F: N >= 1 and the bracket is 0. QED

So the layer x gains E[ r [W] S ] / E r with S = [q in F] * (number of z in F, z != q). By the Mecke formula for
two points (q, z) of Pi', with E[r^7 e^(-K v r^3)] / E r = (28 / (9 K^2)) (1 + v)^(-10/3):

    I3 >= I3' = integral over x in (0, b0) and (q, z) in G(x) of
               (28 / (9 K^2)) ( (1 + U)^(-10/3) - (1 + U + Vlo)^(-10/3) ) dq dz dx

    G(x):  1 <= |q| <= |z| < m,   |q - e_1| >= c_q,   |z - e_1| >= c_z,   |q - z| >= c_z,      c_q = c(x, |q|), c_z = c(x, |z|)
    U   = | B(0, |q|) u B(q, c_q) u B(z, c_z) | / K  -  1                                       (union of three balls)
    Vlo = max( 0 , b^3 - lens(b, |q|; 1)/K - P_q - P_z ),
          P_q = | B(e_1, b) n B(q, c_q) minus B(0, |q|) | / K,     P_z = | B(e_1, b) n B(z, c_z) minus B(0, |q|) | / K

Meaning: B(0, |q|) empty (q is the second nearest point), B(q, c_q) and B(z, c_z) empty (both bad; each is
outside the other's ball and Y outside both); the unit ball lies inside B(0, |q|), hence "- 1". W needs a
point in the rest of D; the exact rest has volume V = |B(e_1, b) minus the three balls| / K >= Vlo (the parts
removed are counted without their overlap). The integrand grows in V, so Vlo is on the safe side. I3 is the
integral with V; a program may use V or anything between Vlo and V.

Coordinates: q = s_q (u_q, sqrt(1 - u_q^2), 0), z = s_z (u_z, sqrt(1 - u_z^2) cos phi, sqrt(1 - u_z^2) sin phi),
phi in (0, pi) (the other half by symmetry):

    I3' = (7 / pi) * integral of s_q^2 s_z^2 ( (1 + U)^(-10/3) - (1 + U + Vlo)^(-10/3) ) dx ds_q du_q ds_z du_z dphi

    over 0 < x < b0, 1 <= s_q <= s_z < m(x), -1 < u_q <= Ucap(x, s_q), -1 < u_z <= Ucap(x, s_z), 0 < phi < pi,
    |q - z|^2 = s_q^2 + s_z^2 - 2 s_q s_z ( u_q u_z + sqrt(1 - u_q^2) sqrt(1 - u_z^2) cos phi ) >= c_z^2.

Directions. Lower bound. The integrand is >= 0, so any part of the domain may be left out. It falls in U and
grows in Vlo: U from above, Vlo from below (lens and P_q, P_z from above).

## 6. Third term: the blossoms (J)

Label a triple (0, y, z) with |y| = r < |z| = sigma r < |y - z|; scale r = 1, y = e_1,
z = sigma (u, sqrt(1 - u^2), 0), sigma > 1, -1 < u < 1/(2 sigma) (this is |z - e_1| > sigma). For tau >= 0 put

    Yz(sigma)      = min( (1 + a) sigma / 2 - a / 2 , (1 + b0) sigma / 2 )            = min( 7 sigma / 8 - 3/8 , 33 sigma / 50 )
    rho_x(sigma, tau) = max( sigma , 1 + 2 tau , min( (1 + 2 tau)/(1 - b0) , (1 + 2 tau - a)/(1 - a) ) )
                      = max( sigma , 1 + 2 tau , min( 25 (1 + 2 tau)/17 , 1 + 8 tau ) )
    w = 2 (Yz + tau):
    rho_z(sigma, tau) = max( sigma , w , min( w/(1 - b0) , (w - a sigma)/(1 - a) ) ) = max( sigma , w , min( 25 w/17 , 4 w - 3 sigma ) )
    V3(sigma, u, tau) = | B(0, rho_x) u B(e_1, rho_x) u B(z, rho_z) | / K                         (union of three balls)

**Lemma B.** If no further point lies in r (B(0, rho_x) u B(e_1, rho_x) u B(z, rho_z)), then {0, y, z} is a
cluster and z_T >= tau r.

*Proof.* All outside distances exceed sigma r = d_int, so T is a cluster, r_0 = r_y = r and r_z = sigma r.
h_0 <= |0y| - a r_y = (1 - a) r <= h_0, so y_0 = r/2; the same for y. By Lemma 1 (iii) with u = 0, q = z:
y_z <= Yz r. Phi is nondecreasing in d, and Phi(rho r, r)/r >= 1/2 + tau iff rho >= 1 + 2 tau and
(rho >= (1 + 2 tau)/(1 - b0) or rho >= (1 + 2 tau - a)/(1 - a)); so Phi(R_0^out, r) - y_0 >= tau r, the same at y.
At z: Phi(rho r, sigma r)/r >= Yz + tau iff rho >= w and (rho >= w/(1 - b0) or rho >= (w - a sigma)/(1 - a)). QED

With dy = 4 pi r^2 dr, dz = 2 pi r^3 sigma^2 dsigma du, the level tau r, and
integral of 8 pi^2 r^6 e^(-K V3 r^3) dr = (E r / 2) * 4 V3^(-7/3), the triple integral of the theorem is at least (E r / 2) J,

    J = 4 * integral over sigma > 1, -1 < u < 1/(2 sigma), tau > 0 of  sigma^2 V3(sigma, u, tau)^(-7/3)  dtau du dsigma.

Directions. Lower bound. Integrand > 0: the domain may be cut anywhere (sigma and tau bounded). V3 from above.
rho_x, rho_z are nondecreasing in sigma and tau.

## 7. Test values (floats; volumes from a grid of 360^3 cells, last digit not safe)

    E r / 2 = 0.276980139183
    I1 = 0.0992603887
    I2 with Vcut = 0:  0.0394573349            ( (E r / 2)(1 + I1 - I2) = 0.2935444 )
    A  x = 1/10, s = 6/5, u = -1/5:  b = 13/15, m = 7/5, c = 17/15, Ucap = 0.4814814815, Bt = 0.4312629630,
       At = 1.1604938272, Vcut = 0.00283, integrand of I2 = 0.164345 (with Vcut = 0: 0.165142)
    B  x = 1/5, s_q = 6/5, u_q = -3/10, s_z = 3/2, u_z = -1/2, phi = pi/2:  b = 11/15, m = 9/5, c_q = 1, c_z = 7/5,
       |q - z| = 1.7748239349, U = 3.57207, lens(b, s_q; 1)/K = 0.229393, P_q = P_z = 0, Vlo = V = 0.16498,
       integrand of I3' (with the factor 7/pi s_q^2 s_z^2) = 0.005072
    B2 x = 1/5, s_q = 6/5, u_q = 2/5, s_z = 3/2, u_z = 1/5, phi = pi/2:  c_q = 1, c_z = 7/5, |q - z| = 1.8444511379,
       U = 3.58895, lens(b, s_q; 1)/K = 0.229393, P_q = 0.01284, P_z = 0.01504, Vlo = 0.13710 (exact V = 0.13755),
       integrand of I3' = 0.004202
    C  sigma = 5/4, u = -1/4, tau = 1/20:  Yz = 23/32, rho_x = 7/5, rho_z = 615/272 = 2.2610294118,
       |z - e_1| = 1.7853571071, V3 = 12.7207, integrand of J (4 sigma^2 V3^(-7/3)) = 0.016546

Expected sizes (simulation of 3.2 million points and Monte Carlo of the integrals; not test values, the last
digit moves): (E r / 2)(1 + I1 - I2) = 0.29389 with the exact Vcut (0.29354 with Vcut = 0);
(E r / 2) I3 = 0.00162, and (E r / 2) I3' = 0.00165 +- 0.00006 by Monte Carlo (so Vlo loses nothing visible);
(E r / 2) J = 0.00109 (0.00110 with the exact y at the third point); sum about 0.2966.

## 8. What a program must print

For each of I1, I2, I3 (or I3'), J: the bound in decimal (rounded in its safe direction) and in hexadecimal,
the grid or the number of boxes, and part sums that can be added again (one line per part, saved as the run
goes, so that a stopped run can go on). Then E r / 2 from below and the final line

    beta >= (E r / 2)_lo * ( 1 + I1_lo - I2_hi + I3_lo + J_lo )   (rounded down).

Arithmetic: every operation rounded in the safe direction (interval arithmetic or exact rationals); enclosures
of pi, of cube roots and of Gamma(4/3) proved in the program or stated with their proof; no result of a
floating-point library function used without an enclosure.
