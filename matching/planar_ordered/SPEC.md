# 113a lower (minimum matching in the plane): the statement and the five integrals to certify

30 December 2026. Version 1. This is the text from which program 2 was written and which program 1 follows; it is kept as it was,
except for this paragraph, two pointers to proofs (head of section 1, Lemma 8), one file name in section 10
and one pronoun. The full text
with all proofs is PROOF.md. Names that differ there: w(x) is g(x); the slope sigma of Lemma 9 is kappa; the
number w of section 5 is nu; Lemmas 5 to 11 are Lemmas 5.1, 6.1, 6.2, 7.1 and 9.2 to 9.4. Section 9 of PROOF.md
also says five things more exactly than section 7 here (the measure of the shares and means, the diameter of a
cell, the third disc of a blossom cell, the ends of the chord, the direction for each quantity); both programs
follow them.

Whose step this is. The rule p_v is L. Eriksson's. The cap, the blossoms on single linkage triples, and the idea of
a third order correction for this very rule are N. Tiruviluamala's (pull request 1668 of the collection,
a = 17/20, b0 = 1/2, claim 0.2764107204); the inequality behind the correction is of Boros and Prekopa (1989).
**The step is N. Tiruviluamala's. What is specified here is only a sharper evaluation of the same integrals** (exact areas of
unions of discs, box bounds of second order in the empty area), with the remark that the plain third order bound
needs no packing cap.

A second program is to be written from this file alone. It may choose its own cells; it must keep the directions
of section 8 and print what section 11 asks.

## 0. Parameters (exact)

    a = 17/20,  b0 = 1/2.
    for a level x in (0, b0]:   p(x) = 3/20 + x,   b(x) = 1 - 20 x / 17,   m(x) = 1 + 20 x / 3,
    for s >= 1:                 c(x, s) = (s - p(x)) / a = (20 s - 3 - 20 x) / 17.

B(q, t) is the open disc, B0 = B(0, 1), e1 = (1, 0), D(b) = B(e1, b) minus B0, z(s, t) = s (cos t, sin t).
|.| of a set is its area. The constant: beta = lim E M(n uniform points in a square of area n) / n
(E r / 2 = 1/4 for the nearest distance r at intensity 1).

## 1. Rule, cap, triples (statements; the proofs are in sections 1 to 4 of PROOF.md)

For a locally finite set V of the plane and v in V: r_v = min over w != v of |vw|, h_v = min over w != v of
(|vw| - a r_w), p_v = (a r_v + h_v)/2, y_v = min(p_v, (1 + b0) r_v/2).

**Lemma 1.** (i) (1 - a) r_v <= h_v <= r_v; (ii) y_u + y_q <= |uq|; (iii) y_q <= min((1 + b0)|uq|/2, (1 + a)|uq|/2 - a r_u/2).
Proof. (i) r_w <= |vw| gives |vw| - a r_w >= (1 - a)|vw| >= (1 - a) r_v; the nearest point w of v gives h_v <= r_v.
(ii) h_u <= |uq| - a r_q and h_q <= |uq| - a r_u; add. (iii) r_q <= |uq|, and p_q <= (a|uq| + |uq| - a r_u)/2. QED

A set T of 3 points is a **cluster** if the middle one of its three distances is smaller than every distance from a
point of T to a point outside T. R_u(T) = distance from u in T to the nearest point outside T.
Phi(d, rho) = min(d/2, max((1 - b0) d/2, (1 - a) d/2 + a rho/2)),  z_T = max(0, min over u in T of (Phi(R_u(T), r_u) - y_u)).

**Lemma 2.** Two different clusters are disjoint. **Lemma 3.** For all u != q: y_u + y_q + (sum of z_T over the
clusters that contain exactly one of u, q) <= |uq|. **Lemma 4.** A matching of a finite X inside V that leaves at
most one point v* free has length >= sum over X minus v* of y_v + sum of z_T over the clusters inside X without v*.

**Theorem 1.** For a Poisson process of intensity 1 in the plane, with E^0 the mean with a point added at 0 and
E^{0,y,z} with points added at 0, y, z:

    beta >= E^0 y_0 + integral over y, z with |y| < |z| < |y - z| of E^{0,y,z}[ z_T ; T = {0, y, z} is a cluster ] dy dz.

(The proof for space carries over with squares [0, l]^2; the two maxima are O(l) in the mean, and the passage
from the Poisson square to n points uses M(X) <= C |X|^(1/2).)

## 2. Levels

**Lemma 5.** Let r = r_0 and Y the nearest point of 0. Then y_0 = (r/2)(1 + integral over x in (0, b0) of [E_x] dx),
E_x = {h_0 > p(x) r}, and almost surely E_x = W(x) n {N(x) = 0}, where, with everything scaled by r and Y = e1,
- W(x) = {some point other than 0, Y lies in D(b(x))};
- N(x) = number of points z other than 0, Y, with 1 <= |z| = s < m(x), |z - e1| >= c(x, s), and no other point in
  B(z, c(x, s)) (such a z is called bad).

Proof. By Lemma 1 (i), xi = h_0/r - (1 - a) >= 0 and p_0 = (r/2)(1 + xi), so y_0 = (r/2)(1 + min(b0, xi)) and
min(b0, xi) = integral of [xi > x]. h_0 > p r iff no w has |w| - a r_w <= p r. For w = Y: r - a r_Y <= p r iff
r_Y >= b r iff no other point in B(Y, b r), and B(0, r) is empty. For z with |z| = s r: r_z >= c(x, s) r; for s >= m(x)
this needs r_z >= c r >= s r = |z|, the distance from z to 0, which has probability 0; for s < m(x), c < s, so 0 is outside B(z, c r). QED

## 3. The third order inequality

**Lemma 6.** For every integer N >= 0:  [N = 0] >= 1 - N + C(N,2) - C(N,3).  More generally, for an integer i >= 2 and

    c2(i) = 2 (2 i - 1) / (i (i + 1)),   c3(i) = 6 / (i (i + 1)):     [N = 0] >= 1 - N + c2(i) C(N,2) - c3(i) C(N,3).

Proof. The right side is a cubic in N with leading coefficient -1/(i(i + 1)), value 1 at N = 0 and roots
N = 1, i, i + 1 (put them in), so it equals -(N - 1)(N - i)(N - i - 1)/(i(i + 1)). For integers N >= 1 the product of
the two consecutive integers N - i, N - i - 1 is >= 0. i = 2 gives c2 = c3 = 1. QED

No bound on N is used. The bracket may be chosen level by level (also 1 - N alone).

## 4. The moments as integrals

For k = 1, 2, 3 put q_k = k + 3/2, F_k(y) = (1 + y)^(-q_k), pref_1 = 3/(2 pi), pref_2 = 15/(4 pi^2),
pref_3 = 105/(8 pi^3), and for points z_i = z(s_i, t_i), c_i = c(x, s_i):

    U_k = (B(z_1, c_1) u .. u B(z_k, c_k)) minus B0,      u = |U_k|,   d = |D(b(x)) minus U_k|,
    psi_k(u, d) = F_k(u/pi) - F_k((u + d)/pi),
    Omega_k(x) = { 1 <= s_i < m(x),  |z_i - e1| >= c_i for all i,  |z_i - z_j| >= max(c_i, c_j) for all i < j }.

**Lemma 7.** With the mean E^0 and everything scaled by r:

    E^0[ (r/2) [W(x)] ]            = (1/4) ( 1 - (1 + |D(b(x))|/pi)^(-3/2) )                                 =: w(x),
    E^0[ (r/2) [W(x)] C(N(x), k) ] = (1/4) (pref_k / k!) * integral over Omega_k(x) of psi_k(u, d) s_1 .. s_k ds dt  =: m_k(x)

(ordered k-tuples, t_i in (-pi, pi]). Proof. r has density 2 pi r exp(-pi r^2) and, given r and Y, the other
points are a Poisson process outside B(0, r). By the Mecke formula the mean number of k-tuples of bad points
on W is the integral over ordered k-tuples in r Omega_k of P(no point in r U_k, a point in r D); no z_i lies in
D because |z_i - e1| >= c_i >= b; so the probability is exp(-r^2 u) - exp(-r^2 (u + d)). The integral over r of
2 pi r (r/2) r^(2k) exp(-r^2 (pi + v)) is (1/4) pref_k (1 + v/pi)^(-q_k). QED

## 5. The blossom term

Label a triple (0, y, z) with |y| = r < |z| = sigma r < |y - z|; scale r = 1, y = e1, z = z(sigma, phi) with
cos phi < 1/(2 sigma). For tau >= 0:

    Yz(sigma)         = min( 37 sigma/40 - 17/40 , 3 sigma/4 )
    rho_x(sigma, tau) = max( sigma , 1 + 2 tau , min( 2 + 4 tau , 1 + 40 tau/3 ) )
    w = 2 (Yz + tau),   rho_z(sigma, tau) = max( sigma , w , min( 2 w , (20 w - 17 sigma)/3 ) )
    V3(sigma, phi, tau) = | B(0, rho_x) u B(e1, rho_x) u B(z, rho_z) |.

**Lemma 8.** If no further point lies in r (B(0, rho_x) u B(e1, rho_x) u B(z, rho_z)), then {0, y, z} is a cluster and
z_T >= tau r. (Proof: Lemma 7.1 of PROOF.md.) Hence the triple integral of Theorem 1 is at least

    J = (3/(2 pi)) * integral over sigma > 1, phi in (arccos(1/(2 sigma)), pi), tau > 0 of sigma (V3/pi)^(-5/2) dtau dphi dsigma

(dy = 2 pi r dr; dz = r^2 sigma dsigma dphi, both signs of phi give the factor 2; level r dtau;
integral of r^4 exp(-V r^2) dr = (3/8) pi^(1/2) V^(-5/2)).

## 6. The finite statement

Cut (0, b0] into slices S_1, .., S_n. For numbers W_j, A_j, B_j, C_j, J_lo with

    W_j <= integral over S_j of w(x) dx,       A_j >= integral over S_j of m_1(x) dx,
    0 <= B_j <= integral over S_j of m_2(x) dx,     C_j >= integral over S_j of m_3(x) dx,     J_lo <= J,

and any finite set I of integers i >= 2:

    beta >= 1/4 + sum over j of [ W_j - A_j + max( 0 , max over i in I of ( c2(i) B_j - c3(i) C_j ) ) ] + J_lo.

(Lemmas 5, 6, 7, Theorem 1 and Lemma 8.) Target: the public 0.2764107204. Limit with exact integrals and I = {2}:
0.27690 + 0.00084 = 0.27773.

## 7. Facts used by the box bounds

(M1) psi_k is nonincreasing and convex in u, nondecreasing and concave in d (F' < 0, F'' > 0, F''' < 0).
(M2) The area of a union of discs is nondecreasing in every radius. So u grows with every c_i; d grows with b and
     falls with every c_i.
(M3) Nested discs on a ray: for s <= s', B(z(s, t), c(x, s)) is inside B(z(s', t), c(x, s')), since the centre moves by
     s' - s and the radius grows by (s' - s)/a.
(M4) |z(s, t) - z(s, t')| = 2 s sin(|t - t'|/2) <= s |t - t'|.
(M5) c(x, s) and b(x) fall with x.

**Box.** Q = cell_1 x .. x cell_k x [x0, x1], cell_i = [s_i0, s_i1] x [t_i0, t_i1]; mu = the probability measure on Q
proportional to s_1 .. s_k ds dt dx; weight of Q = (x1 - x0) * product of (s_i1^2 - s_i0^2)(t_i1 - t_i0)/2.
For a direction t_im in the cell and eta_i >= max(t_i1 - t_im, t_im - t_i0):

    inner disc  I_i = B( z(s_i0, t_im), c(x1, s_i0) - s_i0 eta_i )   (left out if the radius is <= 0),
    outer disc  O_i = B( z(s_i1, t_im), c(x0, s_i1) + s_i1 eta_i ).

By (M3) to (M5), I_i is inside B(z_i, c_i) and this is inside O_i for every point of Q. (If a centre is only known
within eps, eps is taken off, or added to, the radius.) Put

    u_lo = |(union of the I_i) minus B0|,  u_hi = |(union of the O_i) minus B0|,
    d_hi = |D(b(x0)) minus union of the I_i|,  d_lo = |D(b(x1)) minus union of the O_i|.

Then u_lo <= u <= u_hi and d_lo <= d <= d_hi on Q, and by (M1)

    (B1)  psi_k(u_hi, d_lo) <= psi_k(u, d) <= psi_k(u_lo, d_hi)   on Q.

**Means of areas.** alpha(x, s) = |B(z(s, 0), c(x, s)) minus B0| depends on s and x only, grows with s (M3) and
falls with x. lambda_ij = |B(z_i, c_i) n B(z_j, c_j) minus B0| grows with both discs. With abar_i^lo <= mean of alpha
over cell_i x [x0, x1] <= abar_i^hi and lbar_ij^lo <= mean of lambda_ij over cell_i x cell_j x [x0, x1] <= lbar_ij^hi
(from sub-cells and sub-slices: alpha at the lower s end and upper x end, or the other way; lens of the inner or
outer discs of the sub-cells), and alpha_i^I, lambda_ij^I the same areas for the inner discs I_i of the box:

    G = sum over i of ( abar_i^lo - alpha_i^I ) - sum over i < j of ( lbar_ij^hi - lambda_ij^I ).

**Lemma 9 (upper bound, k = 1, 2, 3).** With sigma = ( psi_k(u_lo, d_hi) - psi_k(u_hi, d_hi) ) / (u_hi - u_lo) >= 0:

    (B2)  mean over Q of psi_k(u, d) <= psi_k(u_lo, d_hi) - sigma * max(0, G).

Proof. u = sum of alpha_i - sum of lambda_ij + (area of the triple overlap minus B0), and the same for the inner
discs; the triple overlap is monotone, so u - u_lo >= sum (alpha_i - alpha_i^I) - sum (lambda_ij - lambda_ij^I), and the
mean of the right side is >= G. Also u - u_lo >= 0. By (M1), psi_k(u, d) <= psi_k(u, d_hi) <= the chord of
psi_k(., d_hi) over [u_lo, u_hi], which is psi_k(u_lo, d_hi) - sigma (u - u_lo). Take the mean. QED

**Lemma 10 (lower bound, k = 2).** With ubar = min( u_hi , abar_1^hi + abar_2^hi - lbar_12^lo ):

    (B3)  mean over Q of psi_2(u, d) >= psi_2(ubar, d_lo).

Proof. psi_2(u, d) >= psi_2(u, d_lo); Jensen for the convex function psi_2(., d_lo); the mean of u = alpha_1 +
alpha_2 - lambda_12 is <= ubar; psi_2 falls in u. QED

**Lemma 11 (boxes at the edge of Omega).** Let f_up >= mu(Q n Omega) and f_lo <= mu(Q n Omega) (Omega as a set of
(z, x), with s_i < m(x)). Then

    mean of [Omega] psi_k <= min( f_up * psi_k(u_lo, d_hi) ,  (B2) - (1 - f_up) * psi_k(u_hi, d_lo) ),
    mean of [Omega] psi_2 >= max( 0 ,  f_lo * psi_2(u_hi, d_lo) ,  (B3) - (1 - f_lo) * psi_2(u_lo, d_hi) ).

Proof. (B1), and [Omega] psi = psi - [not Omega] psi. QED
f_up and f_lo may be found from sub-cells: a sub-box on which one condition fails everywhere is outside Omega;
f_up = the smallest, over the conditions, of the share of sub-boxes on which that condition can hold;
f_lo = 1 - sum over the conditions of (1 - share of sub-boxes on which it surely holds).

Slices and cells. For an upper bound the cells must cover 1 <= s <= m(x1) and the whole circle (boxes may reach
beyond m(x); the formulas stay valid upper bounds there). For a lower bound only boxes with s_i1 <= m(x0) count.
A_j = (pref_1/4) * sum of weight * bound, B_j = (pref_2/4) * sum over unordered pairs of cells, C_j = (pref_3/4) * sum
over unordered triples of cells (the factors 1/2 and 1/6 are then already taken). For the upper bounds the program must check that every cell
has a diameter below its least c(x1, s_i0), so that two bad points never lie in one cell; otherwise such boxes must
be added with their factor.
W_j: |D(b)| at x1. J_lo: cells in (sigma, phi, tau) inside the domain, sigma at the lower end, V3 from above with
rho_x, rho_z at the upper ends of sigma and tau (they do not fall in sigma and tau) and the z disc moved as in (M4).

## 8. Directions

| quantity | direction | areas |
|---|---|---|
| W_j | lower | D(b) from below |
| A_j (k = 1) | upper | u from below (and its mean from below), d from above |
| B_j (k = 2) | lower | u from above (and its mean from above), d from below; f_lo |
| C_j (k = 3) | upper | u from below, mean from below, d from above; f_up |
| J_lo | lower | V3 from above |
| final sum | lower | pi, pref_k, powers, all sums rounded in the safe direction |

sigma of Lemma 9 is rounded down, G down. Areas of unions of at most 5 discs: exact arc formula evaluated with
intervals; where a comparison is not decided, the radii are moved in the safe direction by a small amount and the
evaluation repeated.

## 9. Test values (floats, not safe in the last digits)

Areas and integrand at single points (a = 17/20):

| x | points (s, t) | c | b | u | u + d | psi_k |
|---|---|---|---|---|---|---|
| 0.3125 | (1.2, 0.9) | 0.8676470588 | 0.6323529412 | 1.7039213869 | 2.2219555004 | 7.5904320923e-02 |
| 0.3125 | (1.2, 0.9), (1.5, -1.4) | 0.8676470588, 1.2205882353 | 0.6323529412 | 5.5745292005 | 6.0601657490 | 4.8592078575e-03 |
| 0.3125 | (1.2, 0.9), (1.5, -1.4), (1.1, 2.6) | .., .., 0.75 | 0.6323529412 | 6.7367160805 | 7.2223526291 | 1.1205444314e-03 |
| 0.45 | (1.05, 1.1), (1.3, -1.9), (1.6, 3.0) | 0.5294117647, 0.8235294118, 1.1764705882 | 0.4705882353 | 5.9347410710 | 6.3175326844 | 1.4325165988e-03 |
| 0.1 | (1.1, 2.0), (1.3, -2.0) | 1, 1.2352941176 | 0.8823529412 | 5.6980943403 | 7.1545357805 | 1.1069029847e-02 |

All five lie in Omega_k.

Blossom integrand: (sigma, phi, tau) = (1.2, 2.0, 0.1): Yz 0.685, rho_x 2.3333333333, rho_z 3.14, V3 35.3077930416,
sigma (V3/pi)^(-5/2) = 2.8338672162e-03. (2.0, 1.5, 0.5): 1.425, 4, 7.7, 186.2650284313, 7.3888418285e-05.
(1.05, 3.0, 0.02): 0.54625, 1.2666666667, 1.6, 12.1117101166, 3.5979101308e-02.

Integrals (sampling of the integrals with 3 to 4 * 10^7 samples; the standard error is in the last digit or two):

| slice | integral of w | integral of m_1 | integral of m_2 | integral of m_3 |
|---|---|---|---|---|
| (0, 1/2] | 0.039433 | 0.0151323 | 0.0028965 | 0.0003024 |
| (9/72, 10/72] | | 0.000397029 | 0.000037319 | 0.000001083 |
| (22/72, 23/72] | | 0.000504423 | 0.000098963 | 0.000007831 |
| (34/72, 35/72] | | 0.000458648 | 0.000168463 | 0.000029818 |
| (22/72, 45/144] | | 0.000251875 | 0.000048766 | 0.000003790 |

J = 0.00083 to 0.00084 (midpoint rule: 0.0008317 with 100^3 points, sigma < 6, tau < 3; 0.0008367 with 200^3,
sigma < 8, tau < 4). Independent simulation of the point process: m_1, m_2, m_3 over (0, 1/2]: 0.015152, 0.002902,
0.000303; 1/4 + w - m_1 + m_2 - m_3 = 0.276915 +- 0.00002; blossoms with the exact y: 0.000858.

## 10. What a float prototype reached (for orientation)

Slice (22/72, 23/72], cells of side h at s = 1 growing like h (1 + 3 (s - 1)):
C_j / true: 3.7 (h = 0.10), 2.4 (0.07), 1.8 (0.05, 28 s on 4 threads); slices (9/72, 10/72] and (34/72, 35/72] at
h = 0.05: 1.9 and 1.8. B_j / true: 0.845 (h = 0.05), 0.904 (0.025), 0.932 (0.0125, 40 s); half slice at 0.0125: 0.952.
Without Lemmas 9 to 11 (only (B1)): C_j / true 4.2 at h = 0.05 and B_j / true 0.766 at h = 0.0125.

## 11. What a program must print

For every slice: W_j, A_j, B_j, C_j with the number of boxes and the grid; J_lo; the chosen i per slice; the final
lower bound of beta; and, as a self check, its values of the points of section 9.
