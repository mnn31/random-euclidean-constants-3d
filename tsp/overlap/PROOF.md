# A lower bound beta_TSP(3) >= 0.6694 for the 3D Euclidean travelling salesman constant

Manan Gupta, 30 December 2026. Status: computer-assisted, not peer reviewed.
Each of the numbers A - P and G is bounded by two separately written programs, and the weaker value of each pair is
used (section 10).

**Result.** beta_TSP(3) >= A - P + G >= 0.6603209613 + 0.0091585788 = 0.6694795401, so **beta_TSP(3) >= 0.6694**.
- Lower bounds with a public proof: 0.646287 [BHH1959], [BvR1990]; 0.6599 and 0.6670 [Gup2026-3D] (the second with
  [KC2026], [O2026b]); 0.6671 [Col2026-12b], the largest lower bound on the page of the constant on 30 December
  2026 (and the preprint of L. Eriksson, next item, whose number we did not check).
- **Other claims.** 0.6686233, L. Eriksson, 27 December 2026 [Eri2026-TSP] (a preprint with its proof; not peer
  reviewed); the bound of this note is above it by about 0.0008 and uses his lemma.
  **A larger claim:** 0.6739688, O. B. Kir and B. Cetin,
  announcement of 29 December 2026 [KC2026c]: **larger than the bound of this note; its proof and programs are not
  public**, and the pull request that proposed it for the page of the constant was closed without being merged
  on 30 December 2026 (section 13).
- Simulated value: about 0.698 [PM1996].

**Attribution.** Most of the method is not ours.
- The pair penalty, |tour| >= 2 sum phi - sum over pairs of (phi_p + phi_q - |pq|)_+, is W. Kirschenman's
  [Kir2026] (for the planar constant).
- Potentials that depend on the three nearest points, and credits for closed triangles, are from [KC2026]; the
  argument for triangles that share no edge is from [O2026b].
- Anchored triangles are T. Coleman's [Col2026-12b].
- **The deletion lemma for cycles with different greatest edges, its use for triangles that may overlap, and the
  step from forests to tours are L. Eriksson's** [Eri2026-TSP] (his Lemma 2 and inequality (1)). Sections 2 and 4
  below are his statements, proved here again in our own words. His family of triangles ("x is the nearest
  point to the pair y, z") is the family E of section 3.
- **Our additions:** the potential as a table over the shells of the three nearest points (introduced with ten radii
  in our earlier bound [Gup2026-3D]; here 20 radii, 1771 values, fitted again); the lens rule for the apex of a triangle (section 3; we have not found it elsewhere, search of
  29 December 2026, section 13); the class rule with the
  exact joint law of the three corners through volumes of unions of three balls (sections 6 and 7); and the
  programs.

## 0. Normalisation and notation

- L_n is the length of the shortest closed tour through n independent uniform points of [0,1]^3.
  L_n / n^(2/3) -> beta_3 = beta_TSP(3) almost surely and in mean, and there is a constant c with
  (length of the shortest tour through any n points of the unit cube) <= c n^(2/3) [BHH1959], [Ste1997].
- Pi is a homogeneous Poisson process of intensity 1 in R^3; o is the origin. B(p, r) is the open ball, |.| is
  volume or Euclidean length.
- **Radii** 0 = rho_0 < rho_1 < ... < rho_K. The **shell** of a distance d is sigma(d) = k if
  rho_(k-1) < d <= rho_k, and K + 1 if d > rho_K.
- The **class** of a point p of a locally finite set S is the sorted triple of the shells of its three nearest
  other points of S (a missing point counts as shell K + 1).
- A **table** f on the classes (s1 <= s2 <= s3) with

      (T1)  0 <= f <= F := max f,        (T2)  f(s) <= f(s') whenever s <= s' in every coordinate.

- phi_S(p) = f(class of p in S).   w_S(p, q) = (phi_S(p) + phi_S(q) - |pq|)_+ .
  g_S(x, y, z) = min(w_S(x, y), w_S(x, z), w_S(y, z)).
- The table of this note: K = 20, radii 7, 8, ..., 24, 26, 28 twentieths (rho_1 = 0.35, rho_20 = 1.4), 1771 values
  in thousandths, F = 0.850; file table_K20_ov.txt. Both programs for G and program 2 for A and P test (T2) at
  their start, and program 1 for A and P tests f >= 0; with (T2) and the least value f(1, 1, 1) = 0.158, (T1) holds.
  The table was fitted by a float optimisation; that plays no role in the proof.
- All point sets below have pairwise different distances (true almost surely for Pi and for uniform points).
  "Longest", "nearest" and the order of edges are by length.

## 1. The pair inequality (Kirschenman)

For any real numbers phi_p and any two points, |pq| >= phi_p + phi_q - (phi_p + phi_q - |pq|)_+ . Summed over the
edges of a tour, in which every point has two edges, this gives the pair penalty bound. Sections 2 to 4 give back
a part of the penalty.

## 2. The deletion lemma (Eriksson)

**Lemma A.** Let V be a finite set, let the edges of the complete graph on V carry a strict total order and
weights w_e >= 0. Let C_1, ..., C_m be simple cycles, p_i the greatest edge of C_i, and assume that p_1, ..., p_m
are different edges. Put m_i = the least weight on C_i. Then for every forest F on V

    sum_{e in F} w_e + sum_i m_i <= sum_{all e} w_e.

*Proof.* Fix t >= 0. E_t = the edges with w_e > t; I_t = the indices i with m_i > t (all edges of C_i lie in
E_t); D_t = { p_i : i in I_t }, a set of |I_t| edges. Delete the edges of D_t from (V, E_t) one at a time, the
greatest first. When p_i is deleted, every edge deleted before is greater than p_i, and every other edge of C_i
is smaller than p_i and lies in E_t: the rest of C_i is still present and joins the two ends of p_i. So no
deletion cuts a component: (V, E_t \ D_t) has the same number k of components as (V, E_t), hence at least
|V| - k edges, and |E_t| - |I_t| >= |V| - k. The edges of F in E_t form a forest inside those components, at
most |V| - k edges. So |F n E_t| + |I_t| <= |E_t| for every t >= 0. Integrate over t from 0 to infinity: for
s >= 0 the integral of 1{s > t} is s. QED

The order need not be related to the weights; below it is the order of the lengths. The condition on the
greatest edges cannot be dropped (four points, all weights 1, all four triangles: 3 + 4 > 6).

## 3. Families with different longest sides; the lens rule

**Lemma B.** Let S be a locally finite set with different distances. Suppose that for every pair {y, z} of S a
rule gives either nothing or one point x = x(y, z) of S, other than y and z, with |xy| < |yz| and |xz| < |yz|.
Then the triangles {x(y, z), y, z} are simple cycles whose greatest edges are different.

*Proof.* In such a triangle yz is the longest side. So a triangle of the family comes from its own longest side,
and the rule gives that side one apex. QED

- **Family E** [Eri2026-TSP]: x(y, z) = the point p that makes min(|py|, |pz|) least, if both of its distances
  are below |yz|.
- **Family M (lens rule, used here):** x(y, z) = the point p that makes max(|py|, |pz|) least, if that value
  is below |yz|.

For a triangle with apex x, label y and z so that a = |xy| < b = |xz| < c = |yz|. Then x = x(y, z) under the lens
rule exactly if no other point of S has both distances to y and z below b, that is, if

    the lens  Lam = B(y, b) n B(z, b)  contains no point of S other than x, y, z

(x itself is on the boundary of B(z, b)). A closed triangle (each corner has the other two as its two nearest
points) is anchored. An anchored triangle (a < b < c, every other point farther than b from x and from y and farther
than a from z) has an empty lens. So both kinds are in the family M, and their credits must not be added to G.
Only one family may be used: E and M together can give one side two apexes.

## 4. From forests to tours (Eriksson)

**Lemma C.** Let X be a finite set of n >= 3 points with different distances, phi a real function on X with
phi <= F, F >= 0, w(p, q) = (phi_p + phi_q - |pq|)_+ , and let a family of triangles on X be given whose longest
sides are different. For each triangle T of the family let c_T be a number with 0 <= c_T <= the least of the
three w on T. Then every tour through X has

    length >= 2 sum_p phi_p - sum_{pairs} w + sum_T c_T - 2F.

*Proof.* Sum the pair inequality over the n edges of the tour, edge set R: length >= 2 sum phi - sum_{e in R} w_e.
Take out the edge e0 of R with the least w; w_{e0} <= 2F. The rest of R is a path, a forest. Lemma A with the
order of the lengths, the weights w and the triangles as cycles gives
sum_{e in R, e != e0} w_e <= sum_{pairs} w - sum_T (least w on T) <= sum_{pairs} w - sum_T c_T. QED

The term - 2F pays for the step from a tour to a forest; it disappears in the limit.

## 5. The limit

Let gh be a measurable function of three points x, y, z and a configuration that depends only on distances (it
does not change under translations, rotations and reflections) with

    0 <= gh <= g_S(x, y, z)       for S = the configuration with the three points.

Define

    A = 2 E[ phi_{Pi + o}(o) ],
    P = (1/2) * integral over y in R^3 of E[ w_{Pi + o + y}(o, y) ] dy,
    G = integral over y, z of E[ 1{ o = x(y, z) in Pi + o + y + z, |oy| < |oz| } gh ] dy dz
      = 8 pi^2 * integral over {0 < a < b < c < a + b} of a b c H(a, b, c) da db dc,
    H(a, b, c) = E[ 1{no point of Pi in B(y, b) n B(z, b)} gh ]     for a triangle x, y, z with |xy| = a, |xz| = b, |yz| = c.

(The measure: 4 pi a^2 da for y, 2 pi b^2 sin(theta) d(theta) db for z, and c dc = a b sin(theta) d(theta). Each
triangle is counted once: x is opposite its longest side and y is at the shorter arm.)

**Theorem.** beta_3 >= A - P + G.

*Proof.* Let lam = 2F + rho_K, L > 2 lam, Q = [0, L]^3, Q'' = [rho_K, L - rho_K]^3, Q' = [lam, L - lam]^3,
X = Pi n Q, N = the number of points of X.

Step 1. Take the triangles {x(y, z), y, z} that the lens rule gives in Pi and that have all three points in Q.
Their longest sides are different (Lemma B for Pi; this is a property of the triangles alone, so the triangles with
all corners in Q are a family on X). Lemma C for X with phi = phi_X and c_T = g_X(T): if N >= 3,

    |tour of X| >= 2 sum_{p in X} phi_X(p) - sum_{pairs of X} w_X + sum_T g_X(T) - 2F.                    (1)

For N <= 2 the right side is at most 4F, so (1) holds for every N with - 6F in place of - 2F.

Step 2. A class depends only on the points within rho_K. If B(p, rho_K) lies in Q, the classes of p in X and in
Pi are the same. In general the three nearest points of p in X are not nearer than those in Pi, so by (T2)
phi_X >= phi_Pi.

Step 3. sum_{p in X} phi_X(p) >= sum_{p in Pi n Q} phi_Pi(p), whose mean is L^3 A / 2 (Mecke formula).

Step 4. For a pair with both points in Q'', w_X = w_Pi. Any other pair of X has a point in Q \ Q'' and
w_X <= 2F 1{|pq| < 2F}; the mean number of ordered pairs (p, q) of Pi with p in Q \ Q'' and |pq| < 2F is at most
6 rho_K L^2 (32 pi/3) F^3. The mean of the sum of w_Pi over unordered pairs in Q is at most half the mean over
ordered pairs (p, q) with p in Q, which is L^3 P (Mecke formula; w >= 0). So

    E[ sum_{pairs of X} w_X ] <= L^3 P + c_1 L^2,      c_1 = 128 pi rho_K F^4.

Step 5. Let T = {x, y, z} be a triangle of the rule in Pi with apex x in Q' and g_Pi(T) > 0. Then all three w are
positive, all sides are below 2F, the points y, z are in Q and the balls of radius rho_K about x, y, z lie in Q.
So T is in the family of step 1 and g_X(T) = g_Pi(T) >= gh. All other credits are >= 0. Hence
sum_T g_X(T) >= the sum over ordered triples (x, y, z) of different points of Pi with x in Q' of
1{x = x(y, z), |xy| < |xz|} gh, in which every triangle is one triple (the apex and the order of the two arms are
fixed by the triangle). By the Mecke formula for three points its
mean is (L - 2 lam)^3 G.

Step 6. From (1) and steps 3 to 5:

    E|tour of X| / L^3 >= A - P - c_1 / L + (1 - 2 lam / L)^3 G - 6F / L^3.

Given N = n, the points of X are independent and uniform in Q, so E|tour of X| = L E[l_N] with l_n = E L_n.
l_n / n^(2/3) -> beta_3 and l_n <= c n^(2/3); N is Poisson with mean L^3, N / L^3 -> 1 in probability, and
(N / L^3)^(2/3) <= 1 + N / L^3 is uniformly integrable. So the left side tends to beta_3. Let L go to
infinity. QED

No error term remains. What a certificate needs: a lower bound of A, an upper bound of P, a lower bound of G,
**all three with the same table**, and G for one family only.

## 6. The class rule

The true credit g needs the classes of x, y, z among all points. The programs use a lower bound gt that needs,
for each corner, only the shell of its nearest outer point and one bit. "Outer points" are the points of Pi.

For v = x, y, z let s_v < R_v be the two sides at v (x: a, b; y: a, c; z: b, c), D_v the distance from v to its
nearest outer point, t_v = sigma(D_v), and m_v = sigma(R_v).

- If m_v <= K: N_v = the number of outer points within rho_(m_v) of v; **type** tau_v = 1 if N_v <= 1 and
  tau_v = 2 if N_v >= 2.
- If m_v = K + 1: tau_v = 2.

      cls_v = sorted( sigma(s_v), sigma(R_v), t_v )      if tau_v = 1,
      cls_v = ( min(sigma(s_v), t_v), t_v, t_v )         if tau_v = 2.

**Lemma D.** cls_v is at most the true class of v in every coordinate.

*Proof.* The true class is the three smallest of sigma(s_v), sigma(R_v) and the shells t_v = u_1 <= u_2 <= ... of
the outer points. If tau_v = 1, at most one outer point lies within rho_(m_v), so u_2 > m_v = sigma(R_v): the
three smallest are sigma(s_v), sigma(R_v), u_1, and cls_v is the true class. If tau_v = 2, then
u_1 <= u_2 <= sigma(R_v) (for m_v = K + 1 this holds always, because shells end at K + 1 and there are infinitely
many outer points). The true class is then sorted(sigma(s_v), u_1, u_2): its least entry is min(sigma(s_v), u_1)
and the two others are at least u_1. QED

    gt_tau(t; a, b, c) = [ min( f(cls_x) + f(cls_y) - a,  f(cls_x) + f(cls_z) - b,  f(cls_y) + f(cls_z) - c ) ]_+ .

By (T2) and Lemma D, 0 <= gt <= g, and gt depends only on distances: it is an admissible gh. So with

    **H(a, b, c) = E[ 1{no outer point in Lam} gt_tau(t; a, b, c) ]**,     tau and t those of the configuration,

the Theorem holds. gt = 0 when c >= 2F = 1.7.

## 7. H as a finite sum

Fix the triangle. The law of the outer points is Poisson; all events below are about numbers of outer points in
regions, so only volumes are needed. The empty set Lam reaches up to x and cuts the balls about all three
corners, and one outer point can be near two or three corners: the three corners are handled jointly.

**Volumes.** For radii r = (r_x, r_y, r_z) >= 0 let U3(r) be the volume of B(x, r_x) u B(y, r_y) u B(z, r_z) and

    W(r) = | Lam u B(x, r_x) u B(y, r_y) u B(z, r_z) |.

If r_y >= b or r_z >= b the lens is inside a ball and W(r) = U3(r). Otherwise, by
|(A n B) u U| = |A u U| + |B u U| - |A u B u U| with A = B(y, b), B = B(z, b):

    W(r) = U3(r_x, b, r_z) + U3(r_x, r_y, b) - U3(r_x, b, b).                                              (2)

**Levels.** A level vector is l in {1, ..., K + 1}^3 with radii r(l) = (rho_(l_x - 1), rho_(l_y - 1), rho_(l_z - 1)).
{t_v >= l_v for all v} = {no outer point in the three balls of radii r(l)}. For a set T of corners let r^T be
r with r_v replaced by max(r_v, rho_(m_v)) for v in T, and w_T = W(r^T); w_0 = W(r).

**Law.** Let Omega = Lam u the three balls of radii r(l), and A_v = B(v, rho_(m_v)) \ Omega. Given that Omega
has no outer point (probability exp(-w_0)), the outer points in A_x u A_y u A_z are a Poisson process there,
N_v = the number of them in A_v, and the union of the A_v, v in T, has volume w_T - w_0. For a set T of corners
with m_v <= K for all v in T put

    E_T(l) = P( no outer point in Omega, N_v <= 1 for all v in T ) = exp(-w_T) poly_T,

    poly_0 = 1,
    poly_v = 1 + (w_v - w_0),
    poly_uv = 1 + (w_uv - w_0) + (w_uv - w_u)(w_uv - w_v),
    poly_xyz = 1 + (w_xyz - w_0) + q_x q_y + q_x q_z + q_y q_z + q_x q_yz + q_y q_xz + q_z q_xy + q_x q_y q_z,

with the volumes of the cells "in A_x only" and so on:

    q_x = w_xyz - w_yz,   q_y = w_xyz - w_xz,   q_z = w_xyz - w_xy,
    q_xy = w_xz + w_yz - w_z - w_xyz,   q_xz = w_xy + w_yz - w_y - w_xyz,   q_yz = w_xy + w_xz - w_x - w_xyz.

(The patterns with every N_v <= 1: no point; one point anywhere; two points in two cells that share no corner;
three points, one in each "only" cell. For two corners the two "only" cells have volumes w_uv - w_v and
w_uv - w_u.) If T contains a corner with m_v = K + 1, put E_T = 0.

**Types.** For a type tau let T1(tau) = {v : tau_v = 1}. Since 1{N >= 2} = 1 - 1{N <= 1},

    S_tau(l) := P( no outer point in Omega, type tau ) = sum over T containing T1(tau) of (-1)^(|T| - |T1(tau)|) E_T(l).

**Sum.** Put gt_tau(t) = 0 if some t_v = 0, and let d_tau be the third backward difference of gt_tau,
d_tau(l) = sum over e in {0, 1}^3 of (-1)^(e_x + e_y + e_z) gt_tau(l - e). Summation by parts gives

    H = sum_tau sum_t gt_tau(t) P(Lam empty, shells t, type tau) = sum_tau sum_l d_tau(l) S_tau(l)
      = sum_l sum_T D_T(l) E_T(l),       D_T = sum over S inside T of (-1)^(|T| - |S|) d_(type with T1 = S).        (3)

So H is a finite sum of terms D_T(l) exp(-w_T) poly_T, where D_T(l) is a combination of table values and sides, and
w_T and poly_T are made from volumes of unions of three balls. At the upper corner of a box of section 9 the D_T are
whole numbers in units 1/(1000 M). Formula (3) was compared with a simulation straight from the definition of section 6 (section 11).

## 8. A and P

A = 2 E[f(class of o in Pi + o)] is a closed form: the numbers of points of Pi in the shells about o are
independent Poisson numbers. P = 2 pi * integral over 0 < d < 2F of d^2 E[(f(C_o) + f(C_y) - d)_+] dd with the
classes of o and of y, |y| = d, in Pi + o + y; the joint law of the two classes is a finite expression in volumes
of unions of two balls.

- **Program 1** encloses the joint law of the two classes on each cell of d of side 1/1000 (64 term differences of
  survival probabilities, Taylor form of second order in d) and integrates in closed form; it gives both ends of A
  and of P. Steps with proofs: AP_program1/README.md.
- **Program 2** (the program of [Gup2026-3D] for the first two terms, with larger arrays) uses (T2): on a cell
  (s_0, s_1] of d of side 1/5000 the numbers of points in the regions "shell a about o and shell b about y" are
  replaced by Poisson numbers with smaller means, lower bounds of the region volumes on the cell. Fewer points give
  classes that are not lower, hence by (T2) values of f that are not lower; with the shell of s_1 for the pair
  itself and s_0 subtracted this gives an upper bound of the mean E[(f(C_o) + f(C_y) - d)_+] for all d of the cell; it
  is multiplied by (2 pi/3)(s_1^3 - s_0^3), the integral of 2 pi d^2 over the cell. Steps: AP_program2/README.md.

The two programs have different rules and were written separately, but they share the basic interval operations:
AP_program1/iv.h and AP_program2/iv.h are two versions of one header (the routines for exp(-x) are different).
Program 2 loses about 0.0002 against program 1 by its coarser rule.

## 9. The box rules for G

Rules (R1) to (R6) are those of program 1; (R7) is the rule of program 2.

Lengths are whole numbers in units 1/M, M a multiple of 20. A box is

    (a, b, c) in (i/M, (i+1)/M] x (j/M, (j+1)/M] x (k/M, (k+1)/M],     1 <= i <= j <= k,   k + 1 <= i + j.

Every point of such a box is a triangle, and so are its corners L = (i, j, k)/M and U = (i+1, j+1, k+1)/M. Boxes
cut by c = a + b are left out (H >= 0). Of a box with i = j < k or i < j = k half lies in a < b < c, of a box with
i = j = k one sixth. The bound H >= Hb + Qb mu of (R4) is needed, and shown, only on the part a < b < c of the box;
the weight a b c and the right side Hb + Qb mu are symmetric in the sides that have the same range, so the integral
of the right side over the part is that share of its integral over the box. The radii are multiples of 1/20: the shells of the three sides, the numbers
m_v, and every comparison "rho_e < side" are the same on the whole box.

**(R1) Monotone volumes.** For fixed radii, U3 does not decrease when the three sides grow: two triangles with
sides (a, b, c) <= (a', b', c') are joined by the triangles with sides (1 - s)(a, b, c) + s (a', b', c'), 0 <= s <= 1.
These are triangles that are not degenerate (the strict triangle inequalities are kept by convex combinations), so
the three centres can be moved analytically in s, and no distance decreases. The volume of a union of balls does not
decrease under such a motion [Cs1998] (the derivative of the volume is a combination of the derivatives of the
distances with coefficients >= 0). For three balls in space the same follows without a motion from the result for at
most n + 1 balls in R^n of [CP1991], which we know only through its quotation in [BC2002]. U3 also grows with every
radius. Hence for fixed radii U3(L) <= U3 <= U3(U) on the box.

**(R2) W on a box.** W grows with the lens radius, and the lens radius is the side b, j/M < b <= (j+1)/M. So first
the lens radius is lowered to j/M (for a lower bound of W) or raised to (j+1)/M (for an upper bound), at the same
triangle; then (2) and (R1) are used with that fixed radius. When r_y, r_z <= j/M:

    W >= U3(r_x, j/M, r_z)(L) + U3(r_x, r_y, j/M)(L) - U3(r_x, j/M, j/M)(U),
    W <= U3(r_x, (j+1)/M, r_z)(U) + U3(r_x, r_y, (j+1)/M)(U) - U3(r_x, (j+1)/M, (j+1)/M)(L),

and W <= each of the first two terms of the second line. When r_y >= (j+1)/M or r_z >= (j+1)/M: U3(r)(L) <= W <= U3(r)(U).

**(R3) Terms.** In (3), E_T with a corner v in T whose level radius already reaches rho_(m_v) equals E_(T \ v)
(then N_v = 0), and terms with E_T = 0 are dropped. So for each level the D_T are added up to numbers De_S over the
sets S of corners with l_v - 1 < m_v <= K, and H(level) = sum_S De_S E_S. Each E_S is enclosed from the enclosures of the w: exp(-w_S)
from below with the upper end of w_S, the polynomial from below with differences (lower end minus upper end, cut
at 0), and the other way for the upper end; for one corner exp(-w_v)(1 + w_v - w_0) falls in both arguments on
w_v >= w_0: its lower end is taken at the upper ends of w_v and w_0, its upper end at the lower end of w_0 and at
w_v = max(lower end of w_v, lower end of w_0). Terms with De_S > 0 take the lower end, terms with De_S < 0 the upper end.

**(R4) The credit on a box.** With (A, B, C) the upper ends of the sides and mu = min(A - a, B - b, C - c) >= 0:

    gt_tau(t; a, b, c) >= gt_tau(t; A, B, C) + mu 1{gt_tau(t; A, B, C) > 0}.

Both terms on the right are functions of (tau, t) that are fixed on the box; so (3) and (R3), applied to each,
give numbers Hb, Qb >= 0 with H(a, b, c) >= Hb + Qb mu on the box. The integral of a b c over the box is
(2i+1)(2j+1)(2k+1)/(8 M^6), a b c >= i j k / M^3, and the mean of mu over the box is 1/(4M) (the least of three
independent uniform numbers on [0, 1/M]). So

    integral over the box of a b c H >= Hb (2i+1)(2j+1)(2k+1)/(8 M^6) + Qb i j k / (4 M^7).

With s = 1, 1/2, 1/6 the share of the box,

    G >= 8 pi^2 * sum over the boxes of s [ Hb (2i+1)(2j+1)(2k+1)/(8 M^6) + Qb i j k / (4 M^7) ].

A negative value of Hb or Qb is replaced by 0, which is allowed because gt and the indicator are >= 0. Boxes on
which gt is 0 at the upper corner for all (tau, t) give 0.

**(R5) Volumes of three balls.** U3 = balls - lenses + (common part of the three balls). Balls and lenses are
closed forms. The common part is cut into slices across the axis through two centres; the square root of the
slice area of a convex body is concave on its support (Brunn-Minkowski), which gives a lower bound from chords
and an upper bound from the continued chords of the neighbours; where there is no such chord, the upper bound is the
thickness times an upper bound of the slice area on the slice. Slice areas are lenses of two discs. If one ball
contains another, the common part is a lens of two balls, in closed form.

**(R6) Rounding.** Rounding mode upward all the time; lower ends are computed as negated upper ends. exp, arc
cosine and arc tangent are enclosed by series with remainder bounds, not taken from a library. Sides, radii and
table values are whole numbers.

**(R7) Program 2** uses none of (R1) to (R4), and no theorem on moving balls. Its rule and the proof are in
G_program2/NOTE2.md. In short:

- Boxes (a0, a1] x (b0, b1] x (c0, c1] inside one cell of side 1/20 with c1 < a0 + b0; box sides 1/40 to 1/1280
  (before further cuts at c = a + b), chosen for each cell by a plan (any plan gives a valid bound).
- One reference triangle for each box, at its centre. Every triangle p of the box is placed so that each corner v
  lies within delta_v of the corner of the reference triangle; delta_v comes from the mean value theorem with an
  interval enclosure of the Jacobian over the box.
- All sets are then taken at the reference triangle with radii moved by delta_v (the lens radius by the range of
  b and by delta): a larger empty set and smaller cells give a lower end of S_tau(l) for all p of the box at once,
  the other way an upper end. The laws are summed over the patterns "0, 1, at least 2 points" in each cell.
- The credit: where gt is positive at the upper corner of the box it is a minimum of affine functions of (a, b, c)
  on the box, so it is concave, and gt(p) >= the mean of its values at the eight corners with the trilinear
  weights of p. The weights are integrated against a b c in closed form. Where gt is 0 at the upper corner it is
  replaced by 0. The rule with the upper corner alone is also valid; the program takes the larger of the two.
- Boxes on a diagonal by symmetry; boxes that touch c = a + b are cut further or left out.
- Rounding mode downward, upper ends by negation; interval arithmetic separate from that of program 1 for G.

The two programs for G share no code (program 2 for G uses the same interval header as program 2 for A and P). In
each, the routine for the common part of three balls goes back to one of
the two programs of [Gup2026-3D], which were written separately.

## 10. Certification

All programs read the same table, table_K20_ov.txt (sha256 in SHA256SUMS, in the logs of both programs for G, and in
AP_program1/run/hashes_table_K20_ov.txt; the part lines of AP_program2 carry a sum of the table values, not the
sha256; readd.py computes that sum again from the table file).

| number | program 1 | program 2 | weaker value |
|---|---|---|---|
| A (lower bound) | >= 0.846659019618 | >= 0.846659019618 | |
| P (upper bound) | <= 0.186137251320 | <= 0.186338058252 | |
| A - P | >= 0.660521768298 | >= 0.6603209613 | 0.6603209613 |
| G | >= 0.0091742190 (box side 1/320; 0.0088263278 at box side 1/160) | >= 0.0091585788 (box sides 1/40 to 1/1280) | 0.0091585788 |
| A - P + G | >= 0.6696959873 | >= 0.6694795401 | **0.6694795401** |

**Stated bound: beta_TSP(3) >= 0.6694** (the sum of the weaker values, rounded down).
For both terms the weaker value is that of program 2, so the sum of the weaker values is the total of the two
programs 2. The two bounds of G differ by 0.0000156, the two bounds of A - P by 0.0002008.

The programs write part lines for P and G (hexadecimal doubles; with a check sum for each line in program 1 of
either term) while they run; readd.py adds them again in exact rational arithmetic and compares with the printed results in the safe direction. A is one closed
form and has no parts.

## 11. Cross-checks (float and simulation; not part of the proof)

- H by formula (3) (G_program1, point mode) against a simulation from the definition of section 6
  (G_program1/tests/mc_point.py: Poisson points, lens, nearest outer points, types, classes, table; no volume
  formula) at eight triangles (and at one of them also for the family E): all nine within 1.2 standard errors; the list is in G_program1/tests/TESTS.md.
- The lens term, the products of cells and the type at x were each tested apart with copies of the program that
  are wrong on purpose: the simulation is 9 standard errors away from the copy without products, and the lens
  term 2.83e-06 of one triangle agrees with the simulated 2.78e-06 +- 0.15e-06.
- The box bound of (R4) was compared with point values at up to 27 inner points of each of ten boxes (those with
  a <= b <= c): it holds at all of them.
- G in floats: midpoint rule over boxes of side 1/20, 1/40, 1/80: 0.0087075, 0.0091631, 0.0093588 (the steps
  halve; limit about 0.00955). A simulation with one million points on a torus gives A - P = 0.66039 and
  G = 0.00955, both with noise about 0.0003.
- At side 1/160 the bound is about 6.5 per cent below the midpoint value on the same boxes (a sample of every 1000th
  box), and about 7.6 per cent below the float value 0.00955 of G; at side 1/320 about 3.3 per cent (a sample of
  every 8000th box) and 3.9 per cent. Program 2 for G
  keeps 95.9 per cent of its own float value 0.009549.
- The eight test values of H of program 1 lie inside the intervals that program 2 gives for H at the same triangles
  (G_program2/tests2.txt, first part). The two programs for A and P: program 1 encloses A - P in [0.660521768298, 0.660521787257]; the bound
  0.6603209613 of program 2 lies below this interval, as expected from its coarser rule.

## 12. Files

README.md lists the folders. SHA256SUMS lists every file. LICENSE: MIT.

## 13. Prior work, larger claims, and what was searched (29 and 30 December 2026)

The page of the constant in the repository of optimisation constants (constant 12b, with the pull requests up to
number 1687) was searched, last on 30 December 2026 at commit fb28f7f of that repository: its largest lower bound
is 0.6671 [Col2026-12b]; it lists neither the number of [Eri2026-TSP] nor that of [KC2026c].

- **What comes from L. Eriksson** [Eri2026-TSP]: the idea that makes the step beyond 0.6671 possible, namely triangles
  that may share edges, with the deletion lemma for cycles with different greatest edges (Lemma A), a family with one
  triangle for each longest side (his family E), and the step from forests to tours with the term for the edge taken
  out (Lemma C). He claims beta_TSP(3) >= 0.6686233 with potentials of another kind. His evaluation of his integrals
  and his number were not checked here and are not used.
- **What is ours:** the lens rule (the family M), the table over shells with 20 radii, the class rule with the joint
  law of the three corners, and the programs. We found no earlier use of the lens rule. With his family E in place
  of the lens rule our simulation gives a total about 0.0004 lower for this table.
- **A larger claim without a public proof.** O. B. Kir and B. Cetin announced on 29 December 2026 [KC2026c] the
  bounds 0.6739688 <= beta_TSP(3) <= 0.8652282 (pull request 1687 of the repository of constants, 30 December 2026,
  lists them as 0.67396 and 0.86523). The announcement gives statements and SHA-256 fingerprints of manuscripts and
  program archives; the proofs and programs are not public (the authors write in that pull request that they
  expect to publish them in January 2027). The pull request was closed on 30 December 2026 without being merged,
  with the reason that an announcement alone does not qualify and a bound needs a public proof or certificate
  that a reader can check. **The bound of this note, 0.6694, is below that claim.** As far as we know on
  30 December 2026 it is the largest lower bound for which the proof and the programs are public.
- **Which of the cited texts we read.** Read (25 to 30 December 2026): [Eri2026-TSP], version 1
  (his numerical evaluation was not checked); the public text of [KC2026c]; the pages of the constants 12a and 12b
  of the repository of constants and its pull requests 1588 and 1687. Not opened for this note: [Kir2026],
  [KC2026], [O2026b] and the certificate of [Col2026-12b]; we know them through their entries on those pages and
  through [Gup2026-3D], every statement taken from them is proved again in sections 1 to 4, and their numbers and
  programs were not checked by us. Not read: [Cs1998] and [CP1991]; of [BC2002] only extracts of the introduction.
  These three enter only (R1) of section 9, which program 1 for G uses and program 2 for G does not; the stated
  bound takes G from program 2. [BHH1959], [BvR1990] and [PM1996] are cited for their numbers and were not opened.

## References

- [BC2002] K. Bezdek and R. Connelly, Pushing disks apart: the Kneser-Poulsen conjecture in the plane, J. reine
  angew. Math. 553 (2002), 221-236; arXiv:math/0108098.
- [BHH1959] J. Beardwood, J. H. Halton and J. M. Hammersley, The shortest path through many points, Proc.
  Cambridge Philos. Soc. 55 (1959), 299-327.
- [BvR1990] D. Bertsimas and G. van Ryzin, An asymptotic determination of the minimum spanning tree and minimum
  matching constants in geometrical probability, Oper. Res. Lett. 9 (1990), 223-231.
- [Col2026-12b] T. Coleman, Certified lower bound C_12b > 6671/10000 for the three-dimensional
  Beardwood-Halton-Hammersley TSP constant via edge-disjoint 1-NN-anchored triples, computer-assisted proof,
  self-archived, not peer reviewed (2026), repository c1theo/c12b-bhh-tsp-3d-certificate, commit 02f2de7.
- [CP1991] V. Capoyleas and J. Pach, On the perimeter of a point set in the plane, DIMACS Ser. Discrete Math.
  Theoret. Comput. Sci. 6 (1991), 67-76 (not seen; quoted from [BC2002]).
- [Cs1998] B. Csikos, On the volume of the union of balls, Discrete Comput. Geom. 20 (1998), 449-461 (not seen;
  its statement as described in [BC2002]).
- [Eri2026-TSP] L. Eriksson, A lower bound for the three-dimensional Euclidean travelling salesman constant,
  27 December 2026, airr.science ARR-2026-2MP4FCHQE2919B2G, version 1 (not peer reviewed).
- [Gup2026-3D] M. Gupta, Bounds for four three-dimensional random Euclidean optimization constants, computer-assisted
  proofs, self-archived, not peer reviewed (2026), repository mnn31/random-euclidean-constants-3d, commit 259e05c,
  folder tsp.
- [KC2026] O. B. Kir and B. Cetin, Bounds 0.6656 <= beta <= 0.8356 for the Euclidean traveling salesman constant,
  preprint (2026), doi:10.5281/zenodo.24704779.
- [KC2026c] O. B. Kir and B. Cetin, New bounds for the Euclidean traveling salesman constants, announcement,
  29 December 2026, doi:10.5281/zenodo.25775365 (statements and SHA-256 fingerprints; proofs not public).
- [Kir2026] W. Kirschenman, A lower bound beta_2 >= 0.643016 for the Beardwood-Halton-Hammersley constant (2026),
  https://github.com/willk30/optimization-certificates/tree/050834834ebc5da7ddb43a9ee3a8710278706793/c12a-lower
- [O2026b] D. O'Keefe, Certified bounds on the planar Euclidean travelling salesman constant (2026), repository
  devinokeefe/travelling-salesman-constant-bounds, release bhh-2026-11-23.
- [PM1996] A. G. Percus and O. C. Martin, Finite size and dimensional dependence in the Euclidean traveling
  salesman problem, Phys. Rev. Lett. 76 (1996), 1188-1191.
- [Ste1997] J. M. Steele, Probability Theory and Combinatorial Optimization, SIAM, 1997.
