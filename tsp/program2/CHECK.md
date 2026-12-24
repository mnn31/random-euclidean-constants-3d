# Independent check of NOTE.md and the second programs: 3D TSP bounds

Claim: 0.6599094 <= beta_TSP(3) <= 0.9742543. Published: [0.64629, 1.06991]; simulation 0.6979.

Scope: written from the text of NOTE.md only, without reading the first programs or their logs. The programs in this folder share no code with them.

## VERDICT: CORRECT

Both arguments are sound, and both numbers are reproduced by the programs in this folder, which use different discretisations from the first programs:

| side | first program | this folder (certified) | float value at these parameters |
|---|---|---|---|
| lower, (lam, c) = (0.5978, -0.0465) | 0.6599094 | **0.6601682** (h = 1/4000) | 0.660376 (my float, independent code) |
| upper, a = 1.455 | 0.9742543 | **0.9742527** (NX = 600) | 0.97425180 (mpmath, Struve closed form) |

There are four minor remarks (section 4). None changes a number.

## 1. Upper bound (NOTE section 1): checked

**Per-point cost.**
- Within a column of cross-section a' x a' at intensity 1, the gap to the next point above is Exp(a'^2) (truncated at the top face, which only lowers the sum).
- The (x, y) marks are i.i.d. uniform in the square. A coordinate difference is triangular on [-a', a'].
- By the Mecke formula, E sum_p |p - next(p)| <= a'^2 L f(a'), with f(a) = E sqrt(X^2 + Y^2 + Z^2). Correct.

**Joins.**
- Points in adjacent columns are horizontally at most sqrt5 a' <= 2 sqrt2 a' apart, plus the vertical distances G + G' to the shared end face. Each join is O(1) in expectation.
- There are m^2 joins plus the closing edge, O(L) in all, so the total is O(L^2) = o(L^3). Correct.
- See remark R2 on empty columns.

**Limit.** beta = lim E T_L / L^3 (the Poissonised Beardwood-Halton-Hammersley theorem); a' -> a, and f is continuous. Correct.

**No Jensen.** f is evaluated exactly, not through sqrt(E X^2 + E Y^2 + E Z^2). Check of the Jensen value: E X^2 = a^2/6 per coordinate and E Z^2 = 2/a^4; minimising sqrt(a^2/3 + 2/a^4) gives a^6 = 12 and the value 12^{1/6}/sqrt2 = 1.069913. Correct.

**The first program, as described in NOTE.md.**
- h(x, y) = E ||(x, y, Z)|| is convex, so it lies below its linear interpolant on each triangle.
- Weight times interpolant is a cubic.
- The triangle rule with weights (1/20 at vertices, 2/15 at edge midpoints, 9/20 at the centroid) is exact for cubics. The weights sum to 1.
- h(0, 0) = 1/a^2.
- Tail: int_40^inf a^2 e^{-a^2 z}(z + r) dz = e^{-40 a^2}(40 + a^{-2} + r) with r <= sqrt2 a.

All correct as described.

**My independent program (upper_arb.py, upper_a1455.log).** It uses a different scheme:
- g = sqrt(x^2 + y^2 + z^2) is convex in each coordinate SEPARATELY. So on every box of a tensor grid in (|X|, |Y|, Z), g lies below its trilinear interpolant: interpolate in x, and the result is still convex in y, then in z.
- Hence f <= sum over grid corners of g x Wx Wy Wz + tail, with exact 1D hat weights:
  - the triangular density in rational arithmetic (total mass checked to be exactly 1);
  - the exponential density in arb.
- Tail z > 16: e^{-16 a^2}(16 + a^{-2} + sqrt2 a) <= 3.6e-14.
- Rounding:
  - the weights are rounded up;
  - every float operation is followed by nextafter(+inf), which emulates upward rounding (IEEE +, x and sqrt are correctly rounded);
  - each numpy sum of n <= 4e5 nonnegative terms is inflated by 1 + 4e-10, which is at least 1/(1 - gamma_{n-1}) (Higham; valid for any summation order).
- Result at a = 291/200, NX = 600, 6000 z-points (48 s): **f(1.455) <= 0.97425267 < 0.9742543.**
- Convergence is second order (float prototype: NX = 200/400/800 gives errors 7.9e-6, 2.0e-6, 0.5e-6).
- The true value 0.97425180 comes from mpmath with E_Z sqrt(r^2 + Z^2) = (pi r/2)[H_1(a^2 r) - Y_1(a^2 r)], checked against direct quadrature.
- This also reproduces f(1.45) = 0.97426468.
- a = 1.455 is essentially optimal (float scan: f(1.46) = 0.974278, f(1.47) = 0.974426).

## 2. Lower bound (NOTE section 2): checked

1. **Lagrangian identity.** |T| = 2 sum u + sum_T z_xy needs every vertex to have degree 2, and z_xy >= -(u_x + u_y - |xy|)_+. Summing over all pairs instead of tour edges only subtracts more. Correct for |S| >= 3 (see remark R1 for |S| <= 2).
2. **Potentials.** u_x = lam d2(x) + c, using the whole process: any real u is allowed. The double-count over x in Q_L, y in Pi gives the factor 1/2 for pairs inside S, and pairs with y outside only subtract more. Correct.
3. **Mecke and stationarity.**
   - E sum_{Q_L} u = L^3 E^0 u.
   - The pair term equals L^3 int E^{0,y} phi dy, with X = d2(0) in Pi u {y} and Y = d2(y) in Pi u {0}.
   - There is no boundary term. Correct.
4. **E d2.** P(d2 > r) = e^{-Vr^3}(1 + Vr^3), so E d2 = (4/3) Gamma(4/3) V^{-1/3} = Gamma(7/3) V^{-1/3} = 0.7386137. Correct.
5. **Decomposition of E phi.** (x + y - q)_+ = int_R 1{x > al, y > q - al} d al. The ranges al < 0 and al > q give int_q^inf P(Y > t) dt + int_q^inf P(X > t) dt. Since q = (s - 2c)/lam > s (lam < 1, c < 0), P(X > t) = e^{-Vt^3} for t >= q: y lies inside B(0, t). So E phi = 2 lam T(q) + lam int_0^q J. Correct.
6. **The four cases of J.**
   - Rederived: the counts N1 = Pi(B(0,al) \ B(y,be)), N2 = Pi(B(y,be) \ B(0,al)) and N12 = Pi(lens) are independent Poisson variables.
   - "Neither" case: (N12 = 0, N1 <= 1, N2 <= 1) or (N12 = 1, N1 = N2 = 0), giving p0[(1 + A - m)(1 + B - m) + m]. Correct.
   - Monte Carlo (check_J.py), 6 points: all agree within 1 sigma, except the first at 2.6 sigma. A rerun of that point with 3e5 samples gives 0.3320 +- 0.0009 against the formula's 0.3314. All agree.
7. **P1 by Tonelli.** 8 pi lam int_{t >= -2c/lam} e^{-Vt^3}(lam t + 2c)^3/3 dt. Correct.
   - My evaluation: an alternating series for int_0^{t0}, with the error bounded by the first omitted term, plus Gamma functions. This gives P1 = 0.018847010050936, which matches scipy.
8. **Cell certificate (as described).** Using J's monotonicity in (al, be) at the lower corner, with s kept as a ball, is valid.
9. **Tail s > 3.5.**
   - X <= D0 (adding a point lowers d2), and c < 0 can be dropped.
   - (u + v - 2t)_+ <= u 1{u > t} + v 1{v > t}.
   - Correct. The "extra conservative term" is not specified in the NOTE text (R3); the tail is below 1e-20 regardless.
10. **Limit.** beta = lim E T_L / L^3 >= B. Correct.

**My independent program (lower_arb.py, lower_K*.log).** It uses a different discretisation.
- **Change of variables.** P2 = lam int 4 pi s^2 int_0^q J(al, q - al; s) dal ds. Substituting (s, al) -> (al, be) with s = lam(al + be) + 2c (Jacobian lam) gives
  P2 = lam^2 int int_{al, be >= 0, s >= 0} 4 pi s^2 J(al, be; s) dal dbe.
  My float value of the whole functional, from this form, is B = 0.660376, matching NOTE.md (0.660376).
- **New monotonicity fact.** For fixed (al, be), s -> J(al, be; s) is nonincreasing within each case region and jumps only at s = al and s = be.
  - J is increasing in the lens volume m. Its m-derivatives, up to positive factors, are: e^m (both case), e^m (B - m) (one case), and e^m[(A - m)(B - m) + m] (neither case). All are >= 0 because m <= min(A, B).
  - m is nonincreasing in s.
  - Checked numerically: 3000 random (al, be), 4000 values of s each, no increase away from the jumps (largest 2e-16).
- **Cell bound.** Hence on a cell [a0, a0 + h] x [b0, b0 + h]:
  J <= max( J(a0, b0; s_lo), J(a0, b0; a0+), J(a0, b0; b0+) ),
  where the last two apply only if the jump falls inside [s_lo, s_hi].
  - All evaluations are at EXACT rational points.
  - All case and lens-regime decisions are made on exact integers (lam = 5978/10^4, c = -465/10^4, h = 1/K).
  - The weight int_cell s^2 is exact.
  - Cells crossing s = 0 use J <= 1.
  - al <-> be symmetry halves the work.
- **Truncation to [0, 2]^2, with a rigorous tail.** J <= min(G(al), G(be)) <= sqrt(G(al) G(be)), with G(t) = e^{-Vt^3}(1 + Vt^3), and s^2 <= 2 lam^2(al^2 + be^2). With closed-form 1D integrals this gives tail <= 3.9e-6.
- **Results (python-flint arb, 64-bit):**

| h | certified B |
|---|---|
| 1/250 | 0.6570388 |
| 1/500 | 0.6587160 |
| 1/1000 | 0.6595477 |
| 1/2000 | **0.6599617** (43 s), already > 0.6599094 |
| 1/4000 | **0.6601682** (151 s) |

The loss halves with h (first order). The first program's grid reached 0.6599094 in 554 s; this scheme is tighter per cell because it has no ball dependence in s.

## 3. Soundness of my programs
- **Lower.** Every quantity is an arb ball built from exact rationals. Branch decisions are integer comparisons, so no ball ever straddles a case boundary.
- **python-flint quirk.** `x ** 2` on a ball containing 0 returns nan (found here). The programs use explicit products for every power of a ball that might contain 0. Powers of strictly positive balls are unaffected.
- **Upper.** IEEE emulated directed rounding as described. The weights come from exact Fractions or arb upper ends, and the summation bound is a priori. There are no acb.integral calls anywhere, and no nested integration.

## 4. Remarks (minor; no effect on any number; all four are applied in NOTE.md)
- **R1 (lower, |S| <= 2).**
  - The degree-2 identity fails for |S| = 1: T = 0 while 2u_x can be positive.
  - For |S| = 2 the tour uses the pair twice, but the halved pair sum counts phi once.
  - These events have probability <= (1 + L^3 + L^6/2) e^{-L^3}, so E T_L / L^3 >= B - o(1) still holds. (Applied in NOTE.md.)
- **R2 (upper, empty columns).** "Skipping only shortens the tour by the triangle inequality" is loose. After a skip, the up/down alternation must be re-indexed over the NONEMPTY columns, otherwise a join can cost about L. Either fix works: alternate directions over nonempty columns only (a join then spans a few column widths), or note P(empty) = e^{-a'^2 L}, so the expected extra cost is <= m^2 O(L) e^{-a'^2 L} -> 0.
- **R3 (lower tail).** The "extra conservative term" should be written out. Its size (<= 6.2e-22) is irrelevant.
- **R4 (citation of 1.06991).**
  - Bertsimas and van Ryzin (1989/90), Thm 4, prints min[2^{1/d+1} Gamma(1/d)/(d c_d^{1/d}), sqrt(d/6) 12^{1/(2d)}]. At d = 3 this formula gives min(1.39589, 1.06991) = 1.06991.
  - But their own Table 2 lists **1.39589** as the best known d = 3 upper bound, and the text says "for d = 3, 4 the bound from the MST is better". Their table at d >= 5 also does not match sqrt(d/6) 12^{1/(2d)}: d = 5 gives 1.1703 against the tabled 1.50053.
  - So the printed BHH formula and the table disagree, and the "published 1.06991" should be checked against BHH 1959 itself before any page cites it. (Pages 14-15 of the BvR report.)
  - The new 0.97425 beats both numbers, so the claim stands either way.

## 5. Files (this folder and ../sim/)
- upper_arb.py and upper_a1455.log: certified upper bound.
- upper_float.py: mpmath reference using the Struve closed form.
- upper_scheme_float.py: float prototype and scan over a.
- lower_arb.py and lower_K{1000,2000,4000}.log: certified lower bound.
- lower_float.py and lower_scheme_float.py: float functional and prototype.
- check_J.py: Monte Carlo check of J and the monotonicity check.
