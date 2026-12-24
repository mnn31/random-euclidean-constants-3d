# Independent check of P and Rej_bound (NOTE sections 3 and 4)

Written from sections 1 to 4 of NOTE.md only, without reading or running the interval program.

## Results (certified)

| quantity | certified bound | float reference |
|---|---|---|
| P | P >= 0.0070540579 (enclosure [0.0070540579, 0.0070547338]) | 0.00705440131763603 |
| Rej_bound | Rej_bound <= 0.00070962 | 0.00067015 +- 3e-7 and 0.00067095 +- 6e-7 (two Monte Carlo runs) |
| net P - Rej_bound | >= 0.0063444 | about 0.00638 |

So s* >= 0.0063444. That is consistent with the interval program (P >= 0.0070449, Rej <= 0.00093, net >= 0.0061142)
and tighter than it. Our Rej bound is about 6% above the Monte Carlo value.

## 1. Re-derivation of the formulas (lemmas, one-line proofs)

Notation: x = 0, d1 < d2 = R, t = d1/R, c = cos theta, omega = 4 pi/3, and intensity 1.

- **L1 (lens volume).** For two unit balls at distance d <= 2, the intersection has volume J(d) = pi (4+d)(2-d)^2/12.
  For d >= 2 it is 0. J'(d) = -pi (4 - d^2)/4 <= 0, so J is decreasing, and J is C^1 on [0, inf) with J'(2) = 0.
  *Proof:* two caps of height 1 - d/2 give 2 pi h^2 (3 - h)/3, which expands to the formula; differentiate.
- **L2 (Steiner saving).** With |y1 y2| >= d2 > d1, the angle at x is the largest. If theta < 2pi/3, then
  SMT = sqrt(d1^2 + d2^2 - 2 d1 d2 cos(theta + pi/3)) (Torricelli construction: rotate y1 by 60 degrees about x),
  so s = R sigma with sigma as stated. Otherwise SMT = d1 + d2 and sigma = 0. Also
  cos(theta + pi/3) = c/2 - (sqrt3/2) sqrt(1 - c^2). *Proof:* the classical Fermat point construction.
- **L3 (Lemma S, monotonicity).** sigma is nondecreasing in t and in c on {-1/2 <= c <= 1}.
  *Proof:* d sigma/dt = 1 - (t - c')/sqrt((t - c')^2 + 1 - c'^2) >= 0, and c' = cos(theta + pi/3) decreases in
  theta on [0, 2pi/3], so sigma increases in c.
- **L4 (proposal event).** "0 proposes with nearest neighbour y1 and second-nearest y2" means:
  B(0,R) holds no point except y1, B(y1,R) holds no point except 0, and |y1 y2| >= R. The last condition is
  exactly c <= t/2, because |y1 - y2|^2 = R^2 (1 + t^2 - 2tc).
  The empty region is B(0,R) u B(y1,R), with volume R^3 (2 omega - J(t)) = R^3 a(t).
  *Remark:* NOTE calls |y1 y2| >= R "the second neighbour condition". In fact it comes from the proposal condition,
  because y2 is not in B(y1, d2). This is a wording slip only; the formula is right.
- **L5 (Mecke and Jacobian).** E_Palm sum over (y1, y2) of g = int int E[g(Phi + y1 + y2)] dy1 dy2.
  Write y2 = R e and y1 = R t (c e + sqrt(1-c^2) f). Then dy2 = R^2 dR de (|de| = 4 pi in total) and
  dy1 = (Rt)^2 d(Rt) dc dphi = R^3 t^2 dt dc dphi at fixed R (|dphi| = 2 pi in total).
  Together: 8 pi^2 R^5 t^2 dR dt dc. *Checked.*
- **L6 (Gamma factors).** int_0^inf R^k e^{-A R^3} dR = Gamma((k+1)/3)/(3 A^{(k+1)/3}). k = 6 (R^5 times s = R sigma)
  gives Gamma(7/3)/(3 a^{7/3}). k = 9 (an extra R^3 from dz = R^3 dzeta) gives Gamma(10/3)/(3 U^{10/3}). *Checked.*
- **L7 (rejection).** y1 never has priority (its second distance is >= d2, with equality of probability 0). y2 shares
  an edge with 0 only if 0 is one of its two nearest neighbours. 0 is at distance exactly d2 from y2, so y2 has
  priority only through a d2-tie with a larger first distance. That requires exactly one point z in B(y2, d2),
  with d1 < |y2 z| < d2. y2 proposes iff B(z, d2) holds no point but y2, which gives |0 z| >= d2 and |y1 z| >= d2.
  Also y1 is not in B(y2, d2) since |y1 y2| >= d2. The event is contained in "some z in Z, and U4 holds no other
  point". Mecke for the triple (y1, y2, z) then gives Rej = int ... e^{-|U4|} (with equality in fact).
  *Checked; agrees with NOTE.*
- **L8 (Bonferroni).** |U4| = |B0 u B1| + |B2 \ (B0 u B1)| + |Bz \ (B0 u B1 u B2)|, and each set difference is at
  least (ball) - (sum of the pairwise intersections), and at least 0. This gives |U4|/R^3 >= a + E2 + Ez, with
  |0 y2| = R giving the J(1) term. U^{-10/3} is decreasing, so a lower bound on U gives an upper bound on Rej.
  *Checked.* Note that J must be set to 0 for d >= 2 (|zeta - y1| can reach 3); the formula pi(4+d)(2-d)^2/12 is
  positive for d > 2. Here J = 0 is used for d >= 2.
- **L9.** E2 >= omega - 2 J(1) = pi/2 > 0 on the domain, since |y1 - y2|/R >= 1. So the max in E2 is never active.
  Also a + E2 >= omega + pi/2.
- **L10 (reflection).** y1, y2 and 0 lie in the plane zeta3 = 0, so Z_1 and the integrand are invariant under
  zeta3 -> -zeta3. Hence int_{Z_1} = 2 int_{Z_1, zeta3 >= 0}.

No error was found in the formulas for P and Rej_bound, or in the conditions c <= t/2 and c > -1/2 (sigma > 0 iff
theta < 2pi/3).

## 2. Method

### P (p_cells.py, python-flint arb; no numerical-integration routine)
- Substitute c = -1/2 + u(t+1)/2 (so dc = (t+1)/2 du). Then P = K7 int_0^1 int_0^1 h(t,u) du dt with
  h = t^2 (t+1)/2 a(t)^{-7/3} sigma(t, c(t,u)) and K7 = 8 pi^2 Gamma(7/3)/3.
- h is C^1 on the closed square: Q = 1 + t^2 - tc + sqrt3 t sqrt(1-c^2) > 0, 1 - c^2 >= 3/4, a > 0.
- Use a 1024 x 1024 grid of cells. On each cell, apply the mean-value theorem and int_cell (z - z_m) = 0:
  |int_cell h - area h(z_m)| <= area sum_i width(G_i) Delta_i/4.
  Here G_i is an arb-ball enclosure of dh/dz_i over the whole cell, from hand-derived partial derivatives.
- Summing the cells gives the enclosure. This is a single-level, cell-sum certificate.
- A float cross-check (scipy dblquad, not a proof) gives 0.00705440131763603, inside the enclosure.

### Rej_bound (rej_final.c, C, IEEE double with the FPU in FE_UPWARD; lower bounds by negation)
- **Outer variables.** (t,u) on a uniform 128 x 64 grid of cells.
- **Inner variables.** Spherical coordinates about y2: zeta = y2 + r (mu, nu cos beta, nu sin beta),
  nu = sqrt(1-mu^2), r^3 = t^3 + (1-t^3) q, beta = pi b, with q, b in [0,1] and mu in [-1,1].
  - Then dzeta = (1-t^3)/3 * pi dq dmu db, and t < r < 1 holds exactly.
  - |zeta| >= 1 iff 2mu + r >= 0.
  - |zeta - y1|^2 = D12^2 + 2r(mu(1-tc) - nu cos(beta) t sqrt(1-c^2)) + r^2.
  - Rej_bound = 2 pi K10 S, with K10 = 8 pi^2 Gamma(10/3)/3 and
    S = int dt du [t^2 sigma (t+1)/2 (1-t^3)/3] int dq dmu db 1_{Z_1} U^{-10/3}.
  - The change of variables was checked by Monte Carlo in both coordinate systems (rej_mc.py, rej_mc_sph.py):
    0.00067095 +- 6e-7 and 0.00067015 +- 3e-7.
- **Octree.** For each cell, an octree in (q, mu, b) starts from 4 boxes. A box is split to depth Dmax = 5 if it is a
  boundary box for the cell's midpoint parameters, or if it is interior and its relative mean-value remainder is
  > 0.05. This heuristic only decides where to refine; it does not affect validity.
- **Bounds.** Each (cell, box) pair contributes the minimum of three valid upper bounds for
  int_cell w int_box 1_Z f:
  1. **Sup bound.** W * vol * volfac * phi(ALO + Ez_lo).
     - W >= int_cell w is an upper Riemann sum on 16 x 16 subcells. It bounds the monotone factors of w by L3 and
       the monotonicity of c(t,u).
     - ALO <= a + E2 on the cell, using a(t0) and the minimum of |y1-y2|.
     - Ez_lo uses distance lower bounds clamped by |zeta| >= 1, |zeta - y1| >= 1 and r >= t0, which hold on Z_1.
     - volfac clips the box, which only shrinks the set covered. It uses mu >= -R_hi/2. It also uses
       cos beta <= gmax, the sup over box x cell of (mu(1-tc) - K)/(nu t sqrt(1-c^2)) with
       K = (1 - D12^2 - r^2)/(2r), found with a table of rigorous cos enclosures.
  2. **Mean-value bound in x** (box inside Z_1 for the whole cell). Here f <= ft = phi(ALO + Ez_raw), which is C^1,
     and int_box ft <= vol [ft(m) + sum width(G_i) h_i/4]. The result is multiplied by W.
  3. **5D mean-value bound** in (q, mu, b, t, u), with ft = phi(A(t,u) + Ez_raw).
     - A = 3 omega - J(1) - J(t) - J(D12), by L9. Ez is dropped when Ez <= 0 on box x cell.
     - The bound is vol [W0 ft(z_m) + grad_p ft(z_m).W1 + W0 sum_x width(G_x)h_x/4 + sum_p width(G_p) M1_p].
     - W0 = int w, W1 = int w (p - p_m) and M1 = int w |p - p_m| are each enclosed by 16 x 16 Riemann sums, using
       upper and lower monotone bounds of w.
     - The G are interval enclosures of the hand-derived partial derivatives over box x cell.
- **Rounding.**
  - All enclosures are outward rounded; the program checks at run time that FE_UPWARD is in effect.
  - Compile with -O2 -frounding-math -ffp-contract=off (no FMA contraction, no fast-math).
  - sqrt is IEEE correctly rounded in the current mode, and lower sqrt bounds use nextafter.
  - cbrt from libm is only a starting guess: each result is verified by outward-rounded cubing and stepped with
    nextafter until verified.
  - cos and sin at beta = pi k/2^14 come from interval Taylor series to order 60 with a remainder < 1e-40 (no libm
    trig). pi is enclosed by [M_PI, nextafter(M_PI, 4)].
- **Final combination.** finish.py converts the two partial sums from exact hex to arb and multiplies by
  2 pi K10 (arb Gamma) with upward rounding. The P lower bound is reduced by 1e-15 to absorb decimal printing.

## 3. Which quantities are certified, and how
- **P >= 0.0070540579.** Certified by p_cells.py N=1024: arb ball arithmetic, a single-level mean-value cell sum,
  and arb Gamma(7/3) for the constant. No acb.integral is involved.
- **Rej_bound <= 0.00070962.** Certified by rej_final.c (directed-rounding interval arithmetic, cell and box sums,
  no integration routine) and finish.py (arb).
- **net >= 0.0063444.** This is the difference of the two certified bounds.
- **Not certified, and not used:** rej_mc.py, rej_mc_sph.py (Monte Carlo).

## 4. Run times (2 cores)
- p_cells.py N=1024: 31 s.
- rej_final.c 128 x 64, Dmax 5: 173 s + 167 s wall, one process per core, 168 M boxes.
- The logs in this folder are a rerun of the final source of rej_final.c (Rej_bound <= 0.0007096136254). A first
  run, made before a last edit of the file, gave 0.0007096136034; both are valid and round to 0.00070962.
- Monte Carlo checks: a few seconds each.
- Development and tuning runs: roughly 25 CPU-minutes.

## 5. Disagreements with NOTE
- **None in the mathematics.**
- **Wording** (applied to NOTE.md). In section 4, "The second neighbour condition |y1 y2| >= R" really comes from the proposal condition,
  because y2 is not in B(y1, d2). The formula is unaffected.
- **Implementation caution** (stated in NOTE.md). J must be taken as 0 for d >= 2 inside Ez; the closed formula is wrong there.
  Using the formula there would only make Rej larger (conservative), so it does not invalidate an upper bound.
