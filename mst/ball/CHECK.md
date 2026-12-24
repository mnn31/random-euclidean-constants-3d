# Independent ball-arithmetic check of the bounds (L) and (U)

Written from the statement and sections 1 to 5 of NOTE.md only; the interval program was not read or run.
All numerics use python-flint 0.9.0 (arb/acb ball arithmetic). Every arb operation returns a ball that
contains the exact result, so all rounding is covered; the only places where an endpoint is taken
explicitly are listed in section 5.

## 0. Results

    (L) = int_0^{5/2} max(f1, f2) dr  >=  0.63850425      (ball [0.6385042507609889 +/- 2.80e-17])
    (U) = int_0^{5/2} e^{-t omega/2} W(t) dr + T  <=  0.67192611   (printed as <= 0.671927)

For comparison: the interval program gives lower >= 0.638494 and upper <= 0.672116. Both are consistent with the above.
A non-rigorous float midpoint estimate of the exact value of (U) is 0.6719094 (grid 4096 x 2048, stable to
1e-8 between 2048 x 1024 and 4096 x 2048), so the certified upper bound is within 2e-5 of the true value.
The certified (L) bound is within 1e-16 of the exact value of (L) (see 2.4).

Run times (2 cores available):

    lcert.py check        0.1 s  CPU   (lcert.log)
    check_p.py 1000 2026  11.6 s CPU   (check_p.log)
    ucert.py 4096 2048 2  6 min 44 s CPU, 3 min 26 s wall on 2 workers (ucert_4096x2048.log)

Total about 7 minutes CPU (plus about 1 minute of small exploratory runs).

## 1. Files

- `lcert.py`      rigorous lower bound of (L); `python3 lcert.py check` also runs two cross-checks.
- `pclosed.py`    closed form for |P(x,rho)| in ball arithmetic (section 3).
- `check_p.py`    validates pclosed.py against an independent rigorous slice integration (acb.integral).
- `ucert.py`      rigorous upper bound of (U); `python3 ucert.py NX NV NPROC`.
- `fmt.py`        decimal printing rounded outward (dec_up / dec_down).
- `*.log`         logs of the final runs.

## 2. (L)

### 2.1 Formulas re-derived (all agree with NOTE.md section 3)
- Lens of two balls of radius s at distance d: pi (4s+d)(2s-d)^2/12. At d = s: 5 pi s^3/12. Check:
  two caps of height s/2, each pi (s/2)^2 (3s - s/2)/3.
- (l^3/2) int_{|y|<=r} e^{-c|y|^3} dy = (l^3/2) 4 pi (1 - e^{-c r^3})/(3c) = l^3 (8/5)(1 - e^{-c r^3})
  for c = 5 pi/12. So f1 = (8 e^{-c r^3} - 3)/5.
- Union of two unit balls at distance u: 2 omega - pi (4+u)(2-u)^2/12. Expanding (4+u)(2-u)^2 = 16 - 12u + u^3
  gives V(u) = pi (4/3 + u - u^3/12), so V'(u) = pi (1 - u^2/4) > 0 on [0,1]. With y = r u e, dy = 4 pi r^3 u^2 du,
  (1/2) int_{|y|<=r} e^{-|B(0,r) u B(y,r)|} dy = 2 pi r^3 int_0^1 u^2 e^{-r^3 V(u)} du.

### 2.2 Lemmas
- **L1 (split).** For any r* in [0, 5/2]: int_0^{5/2} max(f1,f2) >= int_0^{r*} f1 + int_{r*}^{5/2} f2.
  Proof: max(f1,f2) >= f1 and >= f2 pointwise.
- **L2 (Fubini and substitution).** For V > 0 and 0 <= a < b,
  int_a^b r^3 e^{-r^3 V} dr = V^{-4/3} (Gamma(4/3, V a^3) - Gamma(4/3, V b^3))/3.
  Proof: substitute y = V r^3, so r^3 dr = V^{-4/3} y^{1/3} dy/3. The integrand of the double integral is
  continuous and nonnegative, so the order (r,u) can be swapped.
- **L3 (analyticity).** V^{-4/3} = exp(-(4/3) log V) and Gamma(4/3, z) are analytic where Re V > 0 and Re z > 0
  (principal branches; the only cut is the negative real axis). e^{-c r^3} and e^{-omega r^3} are entire. So the
  acb.integral calls are legitimate: on analytic=True calls the integrand of I3 returns NaN unless Re V(u) > 0 on the
  whole complex ball u, which is the contract acb.integral requires.

### 2.3 Computation (lcert.py)
r* = 0.8619267689371248 (an exact binary64 number, near the crossing f1 = f2). Then
(L) >= I1 + I2 + I3 with I1 = int_0^{r*} f1, I2 = int_{r*}^{5/2} e^{-omega r^3}, I3 = 2 pi int_0^1 u^2 J(u) du,
J as in L2 with a = r*, b = 5/2. Each by acb.integral at 80 bits with tolerance 2^-60:

    I1 in [0.63052787693920644599 +/- 3.63e-21]
    I2 in [0.006121672032751170921 +/- 6.83e-22]
    I3 in [0.0018547017890313 +/- 4.49e-17]
    sum in [0.6385042507609889 +/- 2.80e-17]   =>   (L) >= 0.63850425

### 2.4 Cross-checks (lcert.py check)
- I1 recomputed by the closed form (8 c^{-1/3} gamma(1/3, c r*^3)/3 - 3 r*)/5 with arb gamma_lower: overlaps.
- I3 bracketed without the Gamma closed form and without nested quadrature: J(u) is decreasing in u, so with 64
  u-cells, sum w_k J(u_k) <= I3/(2 pi) <= sum w_k J(u_{k-1}), each J(u_k) a single-level acb.integral of an entire
  integrand at an exact point. The bracket [0.0018224, 0.0018882] contains I3.
- Soundness note: every acb.integral used for the certified value (I1, I2, I3) is single-level, on an integrand
  that is entire (f1, e^{-omega r^3}) or analytic with a checked condition (g3: Re V > 0 for the principal branches
  of V^{-4/3} and Gamma(4/3, z)). The max in (L) is never integrated: it is removed by the split at r*. ucert.py
  uses no numerical integration at all (closed forms and cell sums). check_p.py uses single-level acb.integral
  split at the breakpoint s*, with branch checks; it is a validation, not part of the certificate.
- f1 - f2 evaluated rigorously at r = 0.5, 0.86, 0.8619 (positive) and 0.862, 0.87, 1.5 (negative), and a float
  scan shows a single sign change in (0, 5/2). This is not needed for validity of the bound (L1 holds for any r*),
  but it shows the split loses only O((r* - r_cross)^2), i.e. below 1e-20: the bound is the exact value of (L).
- mpmath (float, 20 digits) quadrature of max(f1,f2) gives 0.63850425076098888654, inside the ball.

## 3. Closed form for |P(x,rho)|

Notation: q = (x, rho, 0) with x >= 0, rho >= 0, d = |q|, n = q/d, B_c = B(c,1), H0 = {p_1 < 0}.
P(q) = (B_q n H0) \ (B_0 n H0) = {p : p_1 < 0, |p - q| <= 1, |p| > 1}. |P| depends only on (x, rho) by rotation
about the first axis.

- **Lemma P0.** |P(x, 0)| = 0. Proof: if p_1 < 0 and |p - q| <= 1 with q = x e1, then
  |p|^2 = |p - q|^2 + 2 x p_1 - x^2 <= 1.
- **Lemma P1 (decomposition).** |P| = cap(x) - |B_0 n B_q n H0|, cap(x) = |B_q n H0| = pi (1-x)^2 (2+x)/3
  (cap of height h = 1-x: pi h^2 (3-h)/3).
- **Lemma P2 (reflection).** Let S be the bisector plane {n.p = d/2} and sigma the reflection in it.
  B_0 n B_q = (B_0 n {n.p >= d/2}) u (B_q n {n.p <= d/2}) (on the q side of S, |p-q| <= |p|, and conversely).
  sigma maps B_q to B_0, {n.p <= d/2} to {n.p >= d/2}, and H0 to {(-e1').p > x} with e1' = e1 - (2x/d) n, a unit
  vector with n.(-e1') = x/d. Hence
      |B_0 n B_q n H0| = Phi(d/2, 0, -x/d) + Phi(d/2, x, x/d),
  where Phi(h1, h2, ct) = |B_0 n {n1.p >= h1} n {n2.p >= h2}| for unit n1, n2 with n1.n2 = ct.
  Proof: substitute p = sigma(p') in p_1 < 0: p_1 = e1.p' - (2 n.p' - d)(x/d) < 0 iff e1'.p' < -x.
  For the first piece n2 = -e1, h2 = 0, n.n2 = -x/d. In both cases sin(theta) = rho/d.
- **Lemma P3 (divergence theorem).** For K = B_0 n {n1.p >= h1} n {n2.p >= h2},
  |K| = (1/3) int_{boundary K} p.nu dA = (A_S - h1 |F1| - h2 |F2|)/3, where A_S is the area of K on the unit
  sphere (p.nu = 1 there) and F_i is the flat facet on {n_i.p = h_i} (p.nu = -h_i there). Proof: div(p/3) = 1.
  Check: one half-space alone gives (2 pi (1-h) - h pi (1-h^2))/3 = pi (1-h)^2 (2+h)/3, the cap volume.
- **Lemma P4 (facets).** F1 is the disc of radius s1 = sqrt(1-h1^2) in the plane {n1.p = h1} cut by the half-plane
  {w.u >= delta1}, delta1 = (h2 - h1 ct)/st, since n2.(h1 n1 + w) = h1 ct + st (w.u). Its area is
  Seg(s1, delta1), Seg(R, delta) = R^2 acos(delta/R) - delta sqrt(R^2 - delta^2) for |delta| <= R, 0 for
  delta >= R, pi R^2 for delta <= -R. Likewise F2 with s2 = sqrt(1-h2^2), delta2 = (h1 - h2 ct)/st.
- **Lemma P5 (two caps, Gauss-Bonnet).** Let C_i be the spherical cap {n_i.p >= h_i}, angular radius
  alpha_i = acos h_i, centres at angle theta. If |alpha1 - alpha2| < theta < alpha1 + alpha2, C1 n C2 is bounded
  by one arc of each circle, meeting at two corners. On the arc of circle i the geodesic curvature is
  cot(alpha_i) and the arc has azimuthal half-width phi_i with cos(phi_i) = C_i (C1 = (h2 - ct h1)/(st s1),
  C2 = (h1 - ct h2)/(st s2); a point of circle 1 at azimuth phi from n2 has n2.p = h1 ct + s1 st cos(phi)).
  The exterior angle at each corner is the angle psi between the directions to n1 and n2, with
  cos(psi) = CP = (ct - h1 h2)/(s1 s2) (spherical law of cosines in the triangle n1 n2 corner).
  Gauss-Bonnet: A_S = 2 pi - 2 psi - 2 phi1 cos(alpha1) - 2 phi2 cos(alpha2)
                    = 2 (pi - acos CP - h1 acos C1 - h2 acos C2).
  Check: two hemispheres at angle theta give 2 (pi - theta), the lune.
- **Lemma P6 (clamping).** With every acos argument clamped to [-1,1] and every sqrt argument clamped to
  [0, inf), the formulas of P4 and P5 are valid in all cases when h1, h2 >= 0 (alpha_i <= pi/2) and st > 0.
  Proof for P5: if theta >= alpha1 + alpha2 (disjoint) then cos(theta) <= cos(alpha1 + alpha2) gives CP <= -1, and
  cos(theta - alpha1) <= cos(alpha2) gives C1 >= 1, likewise C2 >= 1, so the formula gives 0. If
  theta <= alpha2 - alpha1 (C1 inside C2) then CP >= 1, cos(alpha2) <= cos(theta + alpha1) gives C1 <= -1, and
  cos(alpha1) >= cos(alpha2 - theta) gives C2 >= 1, so the formula gives 2 pi (1 - h1), the area of C1.
  Symmetric case likewise. Since alpha1 + alpha2 <= pi, no other configuration occurs. For Seg the clamped
  formula gives 0 and pi R^2 in the two outer cases directly.

Hence, for rho > 0 and x < 1:
    |P(x,rho)| = pi (1-x)^2 (2+x)/3 - Phi(d/2, 0, -x/d) - Phi(d/2, x, x/d),  st = rho/d,
    Phi(h1,h2,ct) = (2 (pi - acos CP - h1 acos C1 - h2 acos C2) - h1 Seg(s1,delta1) - h2 Seg(s2,delta2))/3.
Exact check: |P(0,1)| = 2pi/3 - (5pi/12)/2 = 11 pi/24; the code gives a ball overlapping 11 pi/24.

**Validation (check_p.py, check_p.log).** Independently of P1 to P6, |P| is computed by slicing:
|P| = int_{x-1}^0 |D_a(s) \ D_b(s)| ds with a = sqrt(1-(s-x)^2), b = sqrt(1-s^2), centre distance rho. Since
b^2 - a^2 = x^2 - 2 s x >= 0 for s <= 0, the discs are nested or disjoint for s < s* and cross for s > s*, where
s* = x/2 - sqrt(1 - d^2/4) rho/d is the least first coordinate of the circle where the two spheres meet. On
[s*, 0] the integrand is the 2D lens formula (analytic in the interior; the code checks every branch cut on
analytic calls), integrated by acb.integral; [x-1, s*-2^-40] is done in closed form (0 or int pi a^2) and the
2^-39 strip around s* is enclosed by [0, pi * width]. At 1000 random points (seed 2026) the closed-form ball and
the slice ball overlap at every point; the largest midpoint difference is 2.9e-12 (the width of the slice
balls). The same run spot-checks monotonicity in x and rho at 2000 points (no violation; not used in the proof).
A float check against scipy adaptive quadrature during development agreed to 2e-9 at 3000 points.

## 4. (U)

### 4.1 Re-derivation of the integrand (agrees with NOTE.md section 4)
H, R_{<q} and P(q) are disjoint, so by the Mecke formula the probability that H is empty and the search fails is
e^{-t omega/2} (e^{-t |R|} + t int_R e^{-t V_R(x_q)} e^{-t |P(q)|} dq), |R| = 2 pi/3,
V_R(x) = int_0^x pi (1 - s^2) ds = pi (x - x^3/3). Note omega/2 + 2 pi/3 = omega.

### 4.2 Lemmas
- **U1 (drop the cut-off).** With A(q) = omega/2 + V_R(x) + |P(q)| >= omega/2 > 0 and Tonelli,
  int_0^{5/2} e^{-t omega/2} W(t) dr <= int_0^inf e^{-omega r^3} dr + int_R int_0^inf r^3 e^{-A(q) r^3} dr dq
  = Gamma(4/3) omega^{-1/3} + (Gamma(4/3)/3) int_R A(q)^{-4/3} dq.
  Proof: integrands are nonnegative; substitute y = omega r^3, resp. y = A r^3. (The added mass is of order
  e^{-(omega/2)(5/2)^3}, about 1e-14; it can only increase the bound.)
- **U2 (coordinates).** With rho = v sqrt(1-x^2), dq = 2 pi rho drho dx = 2 pi (1-x^2) v dv dx and R becomes the
  square [0,1]^2 in (x, v). No boundary cells are needed.
- **M1 (|P| nonincreasing in x).** If q' = q + tau e1, tau > 0, then P(q') is a subset of P(q).
  Proof: for p_1 < 0 <= x, |p - q'|^2 = |p - q|^2 - 2 tau (p_1 - x) + tau^2 > |p - q|^2.
  (Valid for every q with x >= 0, also outside R.)
- **M2 (|P| nondecreasing in rho).** In the slice p_1 = s, |P_s| = pi a^2 - g(c), g(c) = |D(c,a) n D(0,b)|, c the
  in-plane centre of D_a with |c| = rho. g is the convolution of the indicators of two centred discs, hence even and
  log-concave (Prekopa-Leindler), so g(lambda c) >= g(c)^{(1+lambda)/2} g(-c)^{(1-lambda)/2} = g(c) for lambda in
  [0,1]: g is nonincreasing in |c|. The s-range [x-1, 0] does not depend on rho; integrate over s.
- **Cell bound.** On a cell [x0,x1] x [v0,v1] put rho_c = v0 sqrt(1-x1^2). For (x,v) in the cell,
  rho = v sqrt(1-x^2) >= rho_c, so by M1 then M2, |P(x,rho)| >= |P(x1,rho)| >= |P(x1,rho_c)|. Hence
  A >= c_cell + V_R(x), c_cell = omega/2 + |P(x1, rho_c)| (and |P| >= 0 when rho_c = 0, Lemma P0).
- **C (convexity).** For c > 0, g(x) = (c + V_R(x))^{-4/3} is convex on [0,1]:
  g'' = (4/3)(c+V_R)^{-10/3} ((7/3) V_R'^2 - (c + V_R) V_R'') with V_R'' = -2 pi x <= 0. So g lies below its chord
  and, with the weight 1 - x^2 >= 0,
  int_{x0}^{x1} (1-x^2) g dx <= g(x0) w0 + (g(x1) - g(x0)) w1,
  w0 = int (1-x^2) dx, w1 = int (1-x^2)(x - x0)/(x1 - x0) dx (exact polynomials).
- **Assembly.** int_R A^{-4/3} dq <= 2 pi sum_cells [(v1^2 - v0^2)/2] [g_cell(x0) w0 + (g_cell(x1) - g_cell(x0)) w1].
- **T (tail).** (1/2) int_{|y|>=R} (|y|-R) e^{-c|y|^3} dy <= 2 pi int_R^inf s^3 e^{-c s^3} ds
  <= (2 pi/R^2) int_R^inf s^5 e^{-c s^3} ds = (2 pi/(3 R^2)) e^{-c R^3} (R^3/c + 1/c^2), using s^3 <= s^5/R^2 and
  int_{R^3}^inf w e^{-c w} dw = e^{-c R^3}(R^3/c + 1/c^2). Value at R = 5/2: 5.497e-9.

### 4.3 Computation (ucert.py)
Uniform grid NX = 4096 in x, NV = 2048 in v (dyadic nodes, exact in arb), 64-bit precision, 2 worker processes.
For each cell |P(x1, rho_c)| is enclosed by pclosed.P_ball (rho_c is itself a ball containing the true value), the
lower end is taken (and replaced by 0 if negative), c_cell is the exact lower end of omega/2 + |P|_lo, and the
chord bound is evaluated in ball arithmetic. Each worker returns the exact upper end of its partial sum
(mantissa, exponent); the parent adds these exactly and adds the remaining terms in ball arithmetic.

    int_0^inf e^{-omega r^3} dr in [0.553960278365090205 +/- 6.37e-19]
    q-part                      in [0.117965821461840448 +/- 5.33e-19]   (upper end is used)
    T(5/2)                      in [5.497084029e-9 +/- 1.01e-19]
    total                       in [0.671926105324014682 +/- 5.69e-19]   =>  (U) <= 0.67192611

Convergence (same program, upper bounds): 128 x 64: 0.672448; 1024 x 512: 0.671977; 4096 x 2048: 0.671927.
The float prototype of the same scheme gave identical numbers (0.6719763 at 1024 x 512, 0.6719261 at 4096 x 2048).

## 5. Rounding

- All arithmetic, sqrt, acos, exp, pow, Gamma, incomplete Gamma and pi are arb/acb ball operations.
- acos and sqrt of possibly out-of-range balls (pclosed.acos_cl, sqrt_nn): the exact endpoints lo, hi of the ball
  are clamped, the function is evaluated at the two exact points, and the union is returned. This is a valid
  enclosure because acos is decreasing and sqrt increasing, and clamping is monotone.
- Endpoints taken explicitly: |P|_lo = P.lower() (a lower bound); c_cell = (omega/2 + |P|_lo).lower() (used where
  a smaller c only increases the bound, since g decreases in c); each worker's partial sum is replaced by its exact
  upper end (sum of upper ends >= upper end of the sum).
- Decimal output is rounded outward (fmt.py: ceil for upper bounds, floor for lower bounds), so a printed
  certificate never exceeds the true bound in the wrong direction.

## 6. Comments on NOTE.md sections 1 to 5

(Items 1 to 5 refer to an earlier draft of NOTE.md and have all been applied in the version in this folder.)

I re-derived every formula in sections 2 to 5 and found no error that affects the bounds. Points to tidy:

1. Section 4, Tail, second bullet: "a cube of a fixed grid of mesh l/(8 sqrt 3) (at most 14^3 cubes, since
   8 sqrt 3 < 14)". A grid of mesh l/(8 sqrt 3) does not tile the torus (8 sqrt 3 = 13.86 is not an integer). Use
   the grid of mesh l/14 instead: it has exactly 14^3 cubes, each of diameter sqrt3 l/14 < l/8, so any ball of
   radius l/8 contains the whole grid cube containing its centre. This is also what the subsequent bound
   14^3 e^{-(l/14)^3} uses, so only the wording changes.
2. Section 5, cell volume "at most pi (min(rho_1^2, 1 - x_0^2) - rho_0^2)(x_1 - x_0)": this needs a positive part,
   max(0, ...). A cell with rho_0^2 > 1 - x_0^2 lies outside R, and a negative "volume" multiplied by a positive
   integrand bound would wrongly decrease the upper bound. (The interval program does take the positive part: it
   drops cells with a nonpositive volume bound.)
3. Sections 2 to 4 use K(r) >= 1 and K(r) = N - #edges; both need N >= 1. If N = 0 then M = 0 and the lower-bound
   inequality M >= int_0^{5/2} (K - 1) dr = -5/2 still holds; in the upper bound the event N = 0 adds at most
   (5/2) P(N = 0) = (5/2) e^{-l^3}. Harmless, but worth one sentence.
4. Lemma 2: "If R holds no point" should say "no point of the process other than v" (v itself lies in R at the
   origin; the Mecke computation of W correctly excludes it).
5. Section 4, Tail, second bullet: the Cauchy-Schwarz step gives (sqrt3 l/2)(E N^2)^{1/2} ...; the note drops the
   factor 1/2, which is harmless (it is an upper bound).
6. Section 1 says the lower bound is "about 0.6384"; the exact value of (L) is 0.638504250760989 (this check), so
   the quoted certified 0.63849 is 1.4e-5 below it, as expected from a first-order cell scheme.
7. Section 5 facts checked and correct: f1 decreasing; the f2 cell bound; a(s), b(s) increasing on [x-1,0];
   |D_a \ D_b| monotone in a, b, rho; |P| monotone in x and rho (M1, M2 above);
   d/dd lens(1,1,d) = -pi (4 - d^2)/4, hence omega - lens(1,1,delta) = pi (delta - delta^3/12) <= pi delta;
   rounding exponents down only increases the bound.

The upper bound certified here, 0.671927, is 0.0002 below the interval program's 0.672116; the difference is
discretisation slack, not a disagreement about the quantity being bounded (the float value of (U) is 0.67191).
