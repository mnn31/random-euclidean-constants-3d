# Volumes of two and three balls: closed forms and monotonicity

This is section 9 of our note for the constant 12b (3D travelling salesman, lower bound), copied without change,
because program 2 uses its formulas (ball3.h) and its derivatives (README.md, section 3). The section numbers
are those of that note.

## 9. Monotonicity of the union of three balls

This section gives the closed form of the volume of the union of three balls, its derivatives, and the theorem that
the volume grows with the radii and with the distances of the centres. Everything here is elementary.

Notation: B_i = B(x_i, r_i) closed balls in R^3, i = 1, 2, 3, r_i > 0, the centres distinct, d_ij = |x_i x_j|.

### 9.1 Power cells (P)

pow_i(x) = |x - x_i|^2 - r_i^2, so B_i = {pow_i <= 0}. Let C_i = {x : pow_i(x) >= pow_j(x) for all j}. The sets
C_i cover the space and two of them meet in a subset of a plane. If x is in C_i, then x lies in all balls exactly
if pow_i(x) <= 0. Hence

    B_1 n B_2 n B_3 = union of (B_i n C_i),     |B_1 n B_2 n B_3| = sum_i |B_i n C_i|,

and the same for two balls. With u_ij = (x_j - x_i)/d_ij,

    pow_i(x) - pow_j(x) = 2 d_ij (x - x_i).u_ij - d_ij^2 - r_i^2 + r_j^2,

so C_i = {x : (x - x_i).u_ij >= t_ij for the other j},  t_ij = (d_ij^2 + r_i^2 - r_j^2)/(2 d_ij).
No case distinction is needed: disjoint balls, a ball inside another one, three spheres with or without common
points are all covered.

### 9.2 Cap and lens (C)

cap(r, t) = |{|x| <= r, x.u >= t}| = int_t^r pi (r^2 - s^2) ds = pi (r - t)^2 (2r + t)/3 for -r <= t <= r; it is 0
for t >= r and the ball for t <= -r. It grows with r and falls with t.

Two balls: |B_1 n B_2| = cap(r_1, t_12) + cap(r_2, t_21) by (P). It grows with the radii and falls with d.

### 9.3 A ball cut by two planes (W)

Q = {|x| <= r, x.u_1 >= t_1, x.u_2 >= t_2}, u_1, u_2 unit vectors with angle th, 0 < th < pi, and |t_1| < r,
|t_2| < r. (If t_k >= r, Q is empty up to measure 0; if t_k <= -r, the plane k does not cut the ball and Q is a
cap.) Put c_k = t_k/r, s_k = (1 - c_k^2)^(1/2), al_k = acos(c_k) in (0, pi).

**Divergence theorem.** The boundary of Q is: the part r Sigma of the sphere, Sigma = K_1 n K_2 with the caps
K_k = {w on the unit sphere : w.u_k >= c_k}; and the faces F_k of Q in the planes x.u_k = t_k. On the sphere
x.n = r; on F_k the outer normal is -u_k, so x.n = -t_k. With the field x/3:

    |Q| = ( r^3 area(Sigma) - t_1 |F_1| - t_2 |F_2| )/3.

This holds in every position (Q is a convex body or has measure 0).

**The faces.** Take coordinates (p, s, z) with u_1 = (1, 0, 0), u_2 = (cos th, sin th, 0). F_1 is the set of (t_1,
s, z) with s^2 + z^2 <= r^2 - t_1^2 and t_1 cos th + s sin th >= t_2, that is s >= m_1 = (t_2 - t_1 cos th)/sin th.
So |F_1| = seg(r^2 - t_1^2, m_1), where seg(R^2, m) = |{s^2 + z^2 <= R^2, s >= m}| = R^2 acos(m/R) - m (R^2 -
m^2)^(1/2) for |m| < R, 0 for m >= R, pi R^2 for m <= -R. The same for F_2 with m_2 = (t_1 - t_2 cos th)/sin th. seg
grows with R^2 and falls with m.

**The area of two caps.** Define, with every argument of acos cut to [-1, 1],

    eta = acos( (cos th - c_1 c_2)/(s_1 s_2) ),
    ph_1 = acos( (c_2 - c_1 cos th)/(s_1 sin th) ),   ph_2 = acos( (c_1 - c_2 cos th)/(s_2 sin th) ).

Claim: area(K_1 n K_2) = 2 (pi - eta) - 2 c_1 ph_1 - 2 c_2 ph_2 in all positions.

(i) The circles cross (|al_1 - al_2| < th < min(al_1 + al_2, 2 pi - al_1 - al_2)). Sigma is bounded by one arc of
each circle. A point of circle 1 at the angle ph from the direction of u_2 (measured around u_1) has
w.u_2 = c_1 cos th + s_1 sin th cos(ph); it lies in K_2 exactly if cos(ph) >= (c_2 - c_1 cos th)/(s_1 sin th). So the
arc of circle 1 has the angle 2 ph_1 and the length 2 ph_1 s_1; its geodesic curvature (region on the left) is
cot(al_1) = c_1/s_1. The same for circle 2. At a corner v the region K_k is, to first order, the half plane of
the directions with a non-negative component along the great circle from v to u_k; the two great circles make
the angle eta with cos th = c_1 c_2 + s_1 s_2 cos(eta) (spherical law of cosines), so the inner angle of Sigma at
each of its two corners is pi - eta and the outer angle is eta. Gauss-Bonnet for the disc Sigma on the unit sphere:
area + 2 c_1 ph_1 + 2 c_2 ph_2 + 2 eta = 2 pi.

(ii) Disjoint caps (al_1 + al_2 <= th): cos th <= cos(al_1 + al_2) = c_1 c_2 - s_1 s_2, so eta = pi;
c_2 >= cos(th - al_1) = c_1 cos th + s_1 sin th, so ph_1 = 0, and ph_2 = 0. The formula gives 0.

(iii) Nested caps, say al_2 <= al_1 - th: cos th >= cos(al_1 - al_2) = c_1 c_2 + s_1 s_2, so eta = 0;
c_2 >= cos(al_1 - th), so ph_1 = 0; c_1 <= cos(th + al_2) = c_2 cos th - s_2 sin th, so ph_2 = pi. The formula
gives 2 pi - 2 pi c_2 = area of K_2.

(iv) The caps cover the sphere (al_1 + al_2 >= 2 pi - th): cos(al_1 + al_2) >= cos th, so eta = pi;
al_2 >= 2 pi - th - al_1, both in [0, pi], so c_2 <= cos(th + al_1) = c_1 cos th - s_1 sin th and ph_1 = pi; likewise
ph_2 = pi. The formula gives -2 pi (c_1 + c_2) = area K_1 + area K_2 - 4 pi.

The four cases cover all positions of two caps.

### 9.4 Three balls

By (P), T = |B_1 n B_2 n B_3| = sum_i W_i, W_i = |Q| of (W) with r = r_i, the numbers t_ij, t_ik of (P) and
th = the angle of the triangle at x_i: cos th = (d_ij^2 + d_ik^2 - d_jk^2)/(2 d_ij d_ik),
sin th = 2 Area/(d_ij d_ik), 16 Area^2 = (a + b + c)(a + b - c)(a - b + c)(-a + b + c) for the sides a, b, c.
The union: U = sum of the balls - sum of the lenses + T.

Simple bounds that need no formula (used when a denominator cannot be bounded away from 0, and always cut
with the formula): 0 <= W <= min(cap_1, cap_2), W >= cap_1 + cap_2 - ball; 0 <= T <= min of the three lenses,
T >= lens_ij + lens_ik - ball_i.

### 9.5 Derivatives of the union

Setting: three balls with centres x_1, x_2, x_3 (no two equal, not on a line) and radii r_i > 0;
U = |B_1 u B_2 u B_3| as a function of the six numbers r_1, r_2, r_3, d_12, d_13, d_23.

**(D1) Radii.** dU/dr_i = the area of the part of the sphere S_i that lies outside the other two balls
("free area"), and this is continuous.

**Proof.** In polar coordinates around x_i, U(r_i + e) - U(r_i) is the integral over rho from r_i to r_i + e of the
area of the sphere of radius rho around x_i outside B_j u B_k. That area is continuous in rho and in all the
numbers, because the centres are different (a sphere around x_i never contains a piece of positive area of a
sphere around x_j). QED

Formula: a point of S_i is in B_j exactly if (x - x_i).u_ij >= t_ij (as in (P)). So the free area is
4 pi r_i^2 - A_ij - A_ik + r_i^2 Om_i, with the cap areas A_ij = 2 pi r_i (r_i - t_ij) cut to [0, 4 pi r_i^2] and
Om_i the spherical area of (W) for the two caps (if one cap is empty, Om_i = 0; if one cap is the whole sphere,
Om_i is the area of the other cap; these are the limits of the formula of (W)).

**(D2) Sides.** dU/d(d_ij) = pi R_ij^2 - |F_ij| at fixed radii and fixed other sides, and this is continuous.
Here R_ij^2 = max(r_i^2 - t_ij^2, 0) (the squared radius of the circle S_i n S_j) and F_ij is the flat face
between the pieces Q_i and Q_j of (P): the part of the plane (x - x_i).u_ij = t_ij inside B_i and inside the
half space (x - x_i).u_ik >= t_ik.

**Proof.** U = sum of balls - sum of lenses + T. The lens of two balls is a C^1 function of the distance with
derivative -pi R_ij^2 (elementary from (C); the derivative tends to 0 at both tangencies). In detail: the lens is
cap(r_i, t_ij) + cap(r_j, t_ji) with t_ij + t_ji = d_ij, the derivative of cap(r, t) in t is -pi (r^2 - t^2), and
r_i^2 - t_ij^2 = r_j^2 - t_ji^2 = R_ij^2 where the spheres meet; elsewhere the lens is constant. R_ij^2 is a
continuous function of d_ij, r_i and r_j together, so this derivative is continuous in all the numbers. For T move the
centres with velocities v_i, radii fixed.

Step 1 (one ball moves). For a bounded function g that is continuous at almost every point of S_1 (surface
measure), the integral of g over B(x_1 + e v, r_1) minus the integral over B(x_1, r_1) is
e * integral over S_1 of g (v.n) dS + o(e), n the outer normal (write the two crescents in the coordinates
(point of S_1, height along n) and use dominated convergence). Take g = indicator of B_2 n B_3: it is
discontinuous only on S_2 u S_3, which meets S_1 in a set of area 0. So T has a derivative in every centre,
grad_{x_i} T = integral of n dS over the patch P_i = S_i n B_j n B_k, and these integrals are continuous in the
centres and radii. Hence T is C^1 in the nine coordinates of the centres.

Step 2 (the patch integral). On S_i a point is in B_j exactly if it is in the half space of (P), so P_i is the
curved part of the boundary of the piece Q_i = B_i n C_i. The flat parts are F_ij and F_ik with outer normals
-u_ij and -u_ik. The integral of the outer normal over a closed surface is 0, so
integral over P_i of n dS = |F_ij| u_ij + |F_ik| u_ik. (If Q_i is empty all three terms are 0.)

Step 3. dT/dt = sum_i v_i . (|F_ij| u_ij + |F_ik| u_ik) = sum over pairs of |F_ij| (v_i - v_j).u_ij
= - sum over pairs of |F_ij| d'_ij, because d'_ij = (v_j - v_i).u_ij. The face F_ij seen from Q_i and from
Q_j is the same set (on that plane the two conditions "inside B_i", "inside B_j" agree, and so do the two half
space conditions for k). A triangle with given sides can be placed with centres that are smooth functions of
the sides (away from flat triangles), so dT/d(d_ij) = -|F_ij|. QED

So U is a C^1 function of the six numbers on the open set {triangle not flat, radii > 0}. The second program uses this
with radii that are constants or sides: the derivative in a side is then dU/d(side) + the sum of dU/dr_i over
the balls whose radius is that side.

### 9.6 The theorem

**Theorem.** For three balls in R^3 with centres forming a non-flat triangle, the volume of the union is
non-decreasing in each radius and in each of the three distances. In full: let (a, b, c) and (a', b', c') be the sides
of two triangles with a <= a', b <= b', c <= c', and let r_i <= r_i' be radii > 0. Then the union with the sides
(a, b, c) and the radii r_i has at most the volume of the union with the sides (a', b', c') and the radii r_i'. This
also holds when one or both of the triangles are flat. (In this section a, b, c are any three sides, in any order.)

**Proof.** *Radii.* At fixed centres the set grows with each radius. (Also dU/dr_i >= 0 by (D1), an area.)

*Distances, triangles not flat.* Keep the radii fixed. The part of the radical plane (x - x_i).u_ij = t_ij inside B_i
is the disc of radius R_ij (empty or one point if R_ij = 0), and F_ij is a subset of this disc. So by (D2)

    dU/d(d_ij) = pi R_ij^2 - |F_ij| >= 0,

and both terms are 0 when the spheres do not meet. U is C^1 on the open set {triangle not flat, radii > 0}. The set of
the non-flat triangles is {(a, b, c) : a < b + c, b < a + c, c < a + b}. It is an intersection of open half spaces, so
it is convex, and the straight path from (a, b, c) to (a', b', c') stays in it. Along this path no side decreases, so
the derivative of U along the path is a sum of products of numbers >= 0, and U does not decrease.

*Flat end points.* U is a continuous function of the sides of a triangle, flat or not: the centres can be placed as
continuous functions of the sides, and the volume of the union is continuous in the centres. For e > 0 the triangles
(a + e, b + e, c + e) and (a' + e, b' + e, c' + e) are not flat and are ordered in the same way, so the inequality
holds for them. Let e tend to 0.

*Both together.* First move the centres with the radii r_i fixed, then let the radii grow to r_i'. QED

The same statement for any number of balls under a continuous expansion of the centres is in [Cs1998]; this is given as
a reference only, and the proof above does not use it.

