# The second program: one reference triangle per box

Author: Manan Gupta. Not peer reviewed. This note gives the rule of the second program (ovl2.c, version ovl2-4) for
one box of triangles, with its proof. The program follows ../SPEC.md (version 2). The value of the run
is in run_A/RESULT.md.

Credit: the lemma for triangles that overlap is L. Eriksson's (Lemma 2 of his preprint of 27 December 2026);
triangles with empty balls are T. Coleman's. This note is only about how a box of triangles is bounded.

## 0. What is bounded

G = 8 pi^2 * integral over {0 < a < b < c < a + b} of a b c H(a, b, c), with H of SPEC.md (version 2), section 4:

    H(p) = sum over the types tau and the level vectors l of  d_tau(p; l) * S_tau(p; l),          p = (a, b, c),

- S_tau(p; l) = P( no outer point in Lam or in the balls B(v, r_v), type tau ), r_v = rho_(l_v - 1),
  Lam = B(y, b) n B(z, b), type of v: 1 if at most one outer point lies in
  A_v = B(v, rho_(m_v)) minus (Lam u the three balls), 2 if at least two; m_v = shell of the longer side at v;
  a corner with m_v = K + 1 has type 2 always (a FORCED corner);
- d_tau(p; l) = third backward difference of the credit gt_tau(p; t) = [ min( f_x + f_y - a, f_x + f_z - b,
  f_y + f_z - c ) ]_+ , the f's read from the table at the classes of the class rule.

Equivalent: H(p) = sum over (tau, t) of gt_tau(p; t) * pi_p(tau, t), pi_p the probability of (lens empty, type tau,
shells t). The program proves a lower bound of the integral over one box and adds the boxes.

A box is B = (a0, a1] x (b0, b1] x (c0, c1], inside one cell of side 1/20 (so the shells of the three sides, and
the m_v, are the same for all its triangles) and with c1 < a0 + b0. Lengths are in units of 1/20 in the program.

## 1. Placement (B1)

For p in B put y = (-c/2, 0), z = (c/2, 0), x = (xi, eta), xi = (a^2 - b^2)/(2c), eta = sqrt(Heron)/(2c),
move the centroid to the origin (points P_v(p)) and turn about the origin by theta(p) = g . (p - p0), p0 the
centre of B, g a fixed vector: Q_v(p) = Rot(theta(p)) P_v(p). This is a triangle with sides p for ANY g. The
reference triangle is v0 = Q_v(p0) = P_v(p0); it has the sides p0.

**delta_v >= |Q_v(p) - v0| for all p in B.** Proof: for each coordinate of Q_v the mean value theorem gives
Q_v(p) - Q_v(p0) = M (p - p0) with rows of M in the interval matrix [Rot(theta)] ([J_v] + [P_v^perp] g^T) over B
(J_v the Jacobian of P_v, written out in the source; cos theta in [1 - th^2/2, 1], sin theta in [-th, th],
th = sum |g_k| h_k / 2). For a fixed M, |M D| is convex in D, so its largest value on the box of the D = p - p0 is
at one of the 8 corners (4 up to sign); the program takes, for each corner, the largest magnitude of the interval
vector. g is computed in plain doubles (it makes the first-order motion free of rotation); its value does not
matter for the proof. Test: tests2.txt, part DISP (707,400 random checks, none above the bound).

The process of outer points is invariant under motions, so S_tau(p; l) may be computed with the triangle at Q(p).

## 2. Both ends of S_tau(p; l) for all p in B at once (B2 to B5)

Write V' for the corners that are not forced, rho_v for rho_(m_v), b for the middle side (b0 < b <= b1),
dyz = max(delta_y, delta_z). All sets below are at the REFERENCE triangle.

**Lower end.** Radii eps_v = r_v + delta_v, iota_v = max(eps_v, rho_v - delta_v), omega_v = max(eps_v, rho_v + delta_v)
(for a forced corner iota_v = omega_v = eps_v), beta+ = b1 + dyz.

    Lam+ = B(y0, beta+) n B(z0, beta+),      Z+ = Lam+ u B(x0, eps_x) u B(y0, eps_y) u B(z0, eps_z),
    Omega = Z+ u union over V' of B(v0, omega_v),
    c_C = { u not in Z+ : |u - v0| < iota_v for v in C,  |u - v0| >= omega_v for v in V' minus C }     (C in V', not empty).

For every p in B: (i) Lam(p) u balls(p) is inside Z+ (B(Q_v, r_v) in B(v0, r_v + delta_v); B(Q_y, b) in B(y0, beta+));
(ii) a point of c_C is outside Lam(p) u balls(p), inside B(Q_v, rho_v) for v in C (|u - Q_v| < iota_v + delta_v
<= rho_v; if iota_v = eps_v the cell is empty) and outside it for the other v (|u - Q_v| >= omega_v - delta_v >= rho_v):
it lies in the cell C of p; (iii) a point outside Omega lies in no A_v(p). The c_C are disjoint and inside Omega.
So on the event "no outer point in Omega minus the c_C, and the numbers n_C of outer points in the c_C form a
pattern of the type tau on V'", the triangle p has no outer point in Lam(p) u balls(p) and has type tau (forced
corners: type 2). The n_C are independent Poisson numbers, hence

    S_tau(p; l) >= exp(-|Omega|) * Q_tau(|c_C|),
    Q_tau(q) = sum over the patterns (0, 1, at least 2 points in each cell) of type tau of  prod_C w(q_C),
    w = 1, q, e^q - 1 - q.

Q_tau has non-negative terms and is non-decreasing in every q_C. So an upper bound of |Omega| and lower bounds of
the |c_C| give a lower bound S^-. (For a forced corner no cell contains it and the type is written 2.)

**Upper end.** Radii eps'_v = max(r_v - delta_v, 0), mu_v = max(eps'_v, rho_v + delta_v),
chi_v = max(eps'_v, rho_v - delta_v) (forced: mu_v = chi_v = eps'_v), beta- = max(b0 - dyz, 0),
Lam- and Z- as above with beta-, eps'. Then Z- is inside Lam(p) u balls(p) for every p, the cell C of p is inside

    c'_C = { u not in Z- : |u - v0| < mu_v for v in C,  |u - v0| >= chi_v for v in V' minus C },

and Lam(p) u balls(p) u the balls B(Q_v, rho_v) contains Omega' = Z- u union over V' of B(v0, chi_v). The exact law
at p is S_tau(p; l) = exp(-w_xyz(p)) Q_tau(q(p)) (SPEC.md section 4, summed over patterns), so by monotonicity

    S_tau(p; l) <= exp(-|Omega'|) * Q_tau(|c'_C|) =: S^+.

**Volumes.** With W(r) = |Lam u B(x0, r_x) u B(y0, r_y) u B(z0, r_z)| (Lam with radius beta):

    |c_C| = sum over non-empty D in C of (-1)^(|D|+1) W(iota on D, base elsewhere) - W(base),   base = eps on C, omega off C,

(inclusion and exclusion for the intersection of the sets B(v0, iota_v) minus Base, v in C), |Omega| = W(omega),
and the same with (eps', mu, chi). W comes from unions of three balls only:

    W(r) = U(r_x, max(r_y, beta), r_z) + U(r_x, r_y, max(r_z, beta)) - U(r_x, max(r_y, beta), max(r_z, beta)),

since Lam = P n Q with P = B(y0, beta), Q = B(z0, beta) and |(P n Q) u U| = |P u U| + |Q u U| - |P u Q u U|.
U = three balls - three lenses of two balls + the common part of the three balls; the common part is enclosed by
slices (geom.h, routine T3, taken from the earlier program for closed triples of this project, tested again in
tgeom.txt against an independent quadrature: 1600 cases, none outside).

## 3. The sum over the levels (B6)

For a function Phi(tau, t) >= 0 (with Phi = 0 if a shell is 0) and its third difference dPhi:
sum over (tau, t) of Phi * pi_p = sum over (tau, l) of dPhi_tau(l) S_tau(p; l)
>= sum over dPhi > 0 of dPhi * S^- + sum over dPhi < 0 of dPhi * S^+ =: L(Phi), cut at 0. This holds for all p in B.

## 4. The credit inside the box: eight corners

For S a set of sides let p^S be the corner of B with the sides of S at their LOWER ends and the others at the upper
ends, and

    Phi_S(tau, t) = gt_tau(p^S; t)  if gt_tau(p^0; t) > 0   (p^0: all upper ends),      Phi_S = 0 otherwise.

**Claim: for p in B, with d_k = (upper end - p_k) / h_k in [0, 1),
gt_tau(p; t) >= sum over S of lambda_S(p) Phi_S(tau, t),  lambda_S = prod_{k in S} d_k * prod_{k not in S} (1 - d_k).**
Proof. If gt(p^0; t) = 0 the right side is 0. Otherwise the three brackets are positive at p^0, and they only grow
when sides get shorter, so on all of B the credit is g(p) = min of the three brackets, without the cut at 0. g is a
minimum of affine functions of p, so it is concave; p is the mean of the corners p^S with the weights lambda_S; by
Jensen g(p) >= sum lambda_S g(p^S).

Hence H(p) >= sum_S lambda_S(p) L(Phi_S), and

    integral over B of 8 pi^2 a b c H >= 8 pi^2 * sum_S L(Phi_S) * prod_k w_k(S),
    w_k = integral of p_k d_k = e1 h / 2 - h^2 / 3  (k in S),      integral of p_k (1 - d_k) = e1 h / 2 - h^2 / 6  (k not in S).

The rule with the upper ends alone (S = 0 with the whole weight) is also valid; the program takes the larger.

## 5. Boxes on a diagonal, boxes left out (B7)

A box with the same range for a and b (and b1 <= c0) contributes only its part a < b. The bound of section 4 holds
at every p of the box (nothing in sections 1 to 4 uses a < b). Let s exchange the sides a and b. The weights satisfy
integral over {a < b} of a b c (lambda_S + lambda_sS) = integral over B of a b c lambda_S, so with the smaller of L(Phi_S)
and L(Phi_sS) in place of both, the part a < b gets exactly half of the sum of section 4. The same for b = c; for a
cube on a = b = c the least value over the sets S of equal size and the factor 1/6.

Left out (allowed, H >= 0): boxes that touch c = a + b or a = 0 after XD further cuts, and c >= 2 F (credit 0).

## 6. Rounding

Mode "towards minus infinity" throughout; every quantity is carried with the end that makes the result smaller:
radii eps, omega, mu, beta+ up, iota, chi, eps', beta- down; volumes as intervals; cells: lower ends for c_C, upper
ends for c'_C; e^q - 1 - q from below by its series and from above by series plus remainder; exp from ivx.h. The
credits and their differences are exact in doubles (table in thousandths, sides dyadic times 50). The number pi is
an interval. Failures of an interval operation set a flag and the run ends with FAILED.

## 7. Tests (tests2.txt)

- Single triangles (mode POINT, both ends): the 8 values of TESTS.md of the first program, a separate sum in Python at
  8 triangles and a simulation all lie inside the intervals.
- The box rule at single points: for random boxes (also on the diagonals) and random p in them, the lower function
  of section 4 is below the interval of H(p): no violation; near the upper corner the ratio reaches 0.99, so the
  test is sharp.
- Boxes on a diagonal against a regular sum of point values over the part a < b < c.
- Displacements: random checks of section 1.
- The two ends of single levels against a mirror in Python that builds the sets of section 2 as inequalities and
  measures them by counting grid points (tmirror.py): 480 values, none on the wrong side.
- Damaged copies: which test notices which error is listed in tests2.txt, part 8. The test at single points does
  NOT notice displacements that are too small by a factor 2 (see section 8); that part rests on the proof of
  section 1 and on its own test.

## 8. What this rule costs

All loss is first order in the box side: the radii move by delta (about 0.4 to 0.7 of the side), and the lens by the
side. The rule pays for a displacement of every corner in every direction (a ball of radius r + delta), while the
true probability changes much less from the centre of the box to its corners; this is the price of using no
theorem on moving balls. Measured on single unit cells: at box side 1/160 the bound keeps 86 to 95 per cent of the
float value, at 1/320 91.5 to 97.4 per cent (tests2.txt, part 5).
