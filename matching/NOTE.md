# A certified lower bound beta_MM(3) > 0.2934 for the 3D random Euclidean matching constant

Manan Gupta, 24 December 2026. Status: computer-assisted, not peer reviewed.
Two separately written programs certify the number (section 5).

**Result.** beta_MM(3) >= 0.293445 > 0.2934.
- Previous rigorous bound: Bertsimas and van Ryzin (1990), eq. (5): (1/2) E d1 = 0.276980.
- Simulated true value: 0.3172(2) (Houdayer, Boutet de Monvel and Martin 1998, Table 5).
- The gain is +0.0165, which closes 41% of the gap.

**Attribution.** The METHOD is Eriksson's planar lower bound (L. Eriksson, "Two bounds for Papadimitriou's matching constant and the cost of recursive straight-line partitions", airr.science ARR-2026-1R91C8S60G8JX89C, 23 Dec 2026, section 3: "a charge at the other endpoint"). It is a nearest-neighbour charge that is exactly dual-feasible, evaluated by a first-moment exclusion. This note transposes it to d = 3 and certifies the number. The d = 3 value is new as far as checked (section 8). The method is not ours.

## 0. Normalisation
- Let U_1, U_2, ... be i.i.d. uniform in [0,1]^3, and let X_n = {U_1, ..., U_n}.
- For a finite set X in R^3, M(X) is the least total Euclidean length of a matching that covers all of X, except exactly one point when |X| is odd. Each edge is counted once.
- M(X_n)/n^{2/3} -> beta_MM(3) almost surely, for a constant beta_MM(3). The minimal matching functional is not monotone; the limit for it in every dimension d >= 2 is in Yukich (Probability Theory of Classical Euclidean Optimization Problems, Lecture Notes in Math. 1675, Springer 1998); see also Steele (1981) and Papadimitriou (1977).
- This is the normalisation of Houdayer, Boutet de Monvel and Martin (L = beta N^{1-1/d}, with N points in the unit cube) and of Bertsimas and van Ryzin (BvR) with a = 1. At Poisson intensity 1 it is the matching length per point (section 2).
- Notation:
  - Pi is a homogeneous Poisson process of intensity 1 on R^3.
  - K = 4 pi/3.
  - Q_l = [0, l]^3.
  - B(z, r) is the open ball.
  - |.| is Lebesgue volume.

## 1. Deterministic lemmas
**Lemma 1 (weak duality, any parity).** Let X be finite and let p: X -> [0, inf) satisfy p_x + p_y <= |x - y| for all x != y in X. Then
- sum_{x in X} p_x <= M(X) + max_{x in X} p_x,
- and if |X| is even, sum_{x in X} p_x <= M(X).

*Proof.* Take an optimal matching. Each edge {x, y} has p_x + p_y <= |x - y|. Sum over the edges. At most one point is uncovered, and it contributes p_x <= max p. QED

**Lemma 2 (worst case).** For every finite X in [0,1]^3, M(X) <= 3 |X|^{2/3}.

*Proof.*
- Let k >= 2 points in the unit cube have minimal pairwise distance delta.
  - The balls B(x, delta/2) are disjoint and lie in [-delta/2, 1 + delta/2]^3.
  - So k (pi/6) delta^3 <= (1 + delta)^3.
  - Since delta <= sqrt 3, this gives delta <= C0 k^{-1/3} with C0 = (1 + sqrt 3)(6/pi)^{1/3} < 3.4.
- Now repeatedly match the closest remaining pair, at population sizes k, k-2, ..., down to 2 or 3.
  - The u-th smallest population t satisfies t >= 2u.
  - So M(X) <= C0 2^{-1/3} sum_{u <= k/2} u^{-1/3} <= C0 2^{-1/3} (3/2)(k/2)^{2/3} = (3/4) C0 k^{2/3} < 3 k^{2/3}.
- At odd k, the final point stays free. QED

**Corollary (add/remove).** For finite A and B in [0,1]^3 with |B| = j, |M(A u B) - M(A)| <= 3 (j+1)^{2/3}.
- Upward: keep an optimal matching of A, and match B together with A's free point, if there is one. The parity works out, so at most one point of A u B is free.
- Downward: in an optimal matching of A u B, delete the edges that touch B. At most j + 1 points of A are then exposed; match them among themselves. Apply Lemma 2.
- On Q_l, all bounds scale by l.

## 2. From a Palm expectation to beta_MM(3)
Let p = p(x, Pi) be a translation-covariant, nonnegative charge defined for every x in Pi. Assume:
- (i) p_x + p_y <= |x - y| for all x != y in Pi;
- (ii) p_x <= r_x := dist(x, Pi \ {x}).

Write E^0 for the Palm expectation, meaning Pi u {0} viewed from the origin.

**Proposition 1.** beta_MM(3) >= E^0 p_0.

*Proof.*
1. **Poisson cube.**
   - By the refined Campbell (Mecke) formula and stationarity, E sum_{x in Pi cap Q_l} p_x = l^3 E^0 p_0. The charges use the FULL configuration Pi on R^3; points outside Q_l are allowed in the minima.
   - Lemma 1 holds by (i), for either parity of |Pi cap Q_l|.
   - The max term: E max_{x in Q_l} p_x <= E max r_x <= (E sum_{Q_l} r_x^2)^{1/2} = (l^3 E^0 R^2)^{1/2} = O(l^{3/2}), where R = r_0 under Palm and E^0 R^2 = Gamma(5/3) K^{-2/3}.
   - So E M(Pi cap Q_l) >= l^3 E^0 p_0 - O(l^{3/2}).
2. **De-Poissonisation.**
   - Let N ~ Poisson(n) be independent of the U_i. Then Pi_n := {U_1, ..., U_N} is Poisson of intensity n on [0,1]^3.
   - By the Corollary and Jensen, |E M(X_n) - E M(Pi_n)| <= 3 E(|N - n| + 1)^{2/3} <= 3(sqrt n + 1)^{2/3}.
   - Scaling by l = n^{1/3} maps Pi_n to Pi cap Q_l in law, with M(Pi_n) = M(l Pi_n)/l.
   - Hence E M(X_n)/n^{2/3} >= E^0 p_0 - O(n^{-1/2}) - O(n^{-1/3}).
3. **Limit.**
   - M(X_n)/n^{2/3} -> beta_MM(3) almost surely (section 0), and it is <= 3 by Lemma 2.
   - Dominated convergence gives E M(X_n)/n^{2/3} -> beta_MM(3), so beta_MM(3) >= E^0 p_0. QED

(This argument is the 3D version of Eriksson's section 2. It only needs convergence in probability plus Lemma 2.)

## 3. The charge (Eriksson's, in 3D)
Fix 0 < a < 1. For x in Pi let r_x be the nearest-neighbour distance and set

  h_x = min_{y in Pi, y != x} ( |x - y| - a r_y ),    p_x = (a r_x + h_x)/2.

- **The minimum is attained.** Since r_y <= |x - y|, every candidate is >= (1 - a)|x - y|, and bounded balls hold finitely many points.
- **(i) holds.** We have h_x <= |x - y| - a r_y and h_y <= |x - y| - a r_x. Adding these gives p_x + p_y <= |x - y|.
- **(ii) holds, and p >= 0.**
  - Every candidate is >= (1 - a)|x - y| >= (1 - a) r_x, so h_x >= (1 - a) r_x.
  - Taking y = NN(x) gives h_x <= r_x - a r_y <= r_x.
  - Hence (1 - a) r_x <= h_x <= r_x and r_x/2 <= p_x <= r_x.

Under Palm, write R = r_0 and H = h_0. Then P(R > r) = e^{-K r^3}, and E R = Gamma(4/3) K^{-1/3} = 0.5539603.

**Layer formula.** We have (1 - a)R <= H <= R, so H - (1 - a)R = R int_0^a 1{H > (1 - a + x)R} dx. Therefore

  E^0 p_0 = (1/2) E R + (1/2) int_0^a E[ R ; E_x ] dx,    E_x := { H > (1 - a + x) R }.        (1)

## 4. The 3D exclusion lemma
For 0 <= x < a and s >= 1, set b = 1 - x/a, c(s) = b + (s - 1)/a and m = 1 + x/(1 - a). Then define:
- B = |B(e1, b) \ B(0, 1)|;
- A(s) = |B(s e1, c(s)) \ B(0, 1)|;
- J(s) = (1 + U)/2, where U = (s^2 + 1 - c^2)/(2s).

These satisfy:
- on 1 <= s <= m, s - 1 < c(s) <= s, and b <= c(s);
- J is the fraction of the sphere of radius s on which |z - e1| >= c. Spherical caps have area linear in height, and U lies in [-1, 1).

**Lemma 3.** For almost every r > 0:

  P(E_x | R = r) >= (1 - e^{-B r^3}) ( 1 - 4 pi r^3 int_1^m s^2 J(s) e^{-A(s) r^3} ds ).

*Proof.*
1. **Conditioning.** Let Y be the almost surely unique nearest point. By the Mecke formula applied at Y, conditional on (R, Y) = (r, y), Pi \ {y} is a Poisson process Pi' on {|z| >= r}. Points on the sphere occur with probability 0.
2. **Inclusion.** Let W = {Pi' hits D}, with D = B(y, b r) \ B(0, r). For z in Pi' with r <= |z| < m r, let fail_z = { r_z >= c(|z|/r) r }. Then W minus the union of the fail_z is contained in E_x. Check every z != 0, using the identity a b = a - x:
   - **z = y:** W gives r_y < b r. The origin is at distance r > b r from y, so it is not the witness. Hence |y| - a r_y > r - a b r = (1 - a + x) r.
   - **r <= |z| < m r with z != y:** not fail_z means r_z < c r. Then |z| - a r_z > s r - a c r = (1 - a + x) r.
   - **|z| > m r:** r_z <= |z| because 0 is a point. Then |z| - a r_z >= (1 - a)|z| > (1 - a + x) r, since c(s) > s for s > m. The case |z| = m r has probability 0.
   - The minimum H is attained, so H > (1 - a + x) r.
3. **First moment.** P(E_x | r) >= P(W) - E sum_z 1{W and fail_z}. Here P(W) = 1 - e^{-|D|} = 1 - e^{-B r^3}. Apply the Mecke formula to Pi' and insert z. A failing inserted z forces:
   - (a) |z - y| >= c r;
   - (b) Pi'(B(z, c r)) = 0. The origin is not inside, because |z| = s r >= c r: on 1 <= s <= m we have c(s) <= s. The excluded region has volume A(s) r^3, since B(0, r) is already empty.
   Also z is not a witness for W, because |z - y| >= c r >= b r. So W and fail_z together force Pi' to hit D \ B(z, c r), a region disjoint from B(z, c r). By independence, the probability is <= e^{-A r^3}(1 - e^{-B r^3}). Integrate over r <= |z| < m r using polar coordinates: dz = r^3 s^2 ds dOmega, and the angular fraction allowed by (a) is J. QED

Now average over R, which has density 4 pi r^2 e^{-K r^3}. Use

  g_k(v) := E[R^k e^{-v R^3}] = K Gamma(k/3 + 1) / (K + v)^{(k+3)/3}

(substitute t = (K + v) r^3), and the fact that E[R ; E_x] >= 0. This gives

  E[R ; E_x] >= Lambda(x) := [ g_1(0) - g_1(B) - 4 pi int_1^m s^2 J(s) ( g_4(A(s)) - g_4(A(s) + B) ) ds ]_+ .        (2)

**Proposition 2.** beta_MM(3) >= (1/2) E R + (1/2) int_0^a Lambda(x) dx, for every 0 < a < 1. This follows from Proposition 1, (1) and (2).

Volumes, valid when |1 - c| <= s <= 1 + c (partial overlap, which always holds in the domain used):
- A = K c^3 - V(1, c; s) and B = K b^3 - V(1, b; 1);
- the lens is V(R1, R2; d) = pi (R1 + R2 - d)^2 (d^2 + 2d(R1 + R2) - 3(R1 - R2)^2)/(12 d).

## 5. Certification

### 5.1 First program (program1/cert_e3.py)
**Setup.**
- python-flint 0.9.0 (arb ball arithmetic), 80-bit precision, a = 3/4.
- [0, a) is split into NX equal x-cells. On each cell X:
  - b, B and g_1(0) - g_1(B) are enclosed as balls over the whole cell.
  - The inner integral is bounded ABOVE: the integrand is >= 0, so it is integrated over [1, m(x_hi)] (at least m(x) for every x in the cell), in NS s-cells. On each box (s-cell x x-cell), the integrand's upper end is taken from its ball enclosure.
  - If a box fails the partial-overlap check (ball dependency), the program uses the crude rigorous bound s^2 g_4(0) (J <= 1, diff <= g_4(0)). At NX = 3000 this happens for 7 of the 6 x 10^6 boxes; the log prints the count.
  - The cell contributes width x max(0, lower end of (g_1(0) - g_1(B) - 4 pi * upper)). The cell where b reaches 0 is skipped; it is >= 0 by the [.]_+.
- The final bound is the lower end of the ball ER/2 + (1/2) sum.
- Powers of balls are written as explicit products: in python-flint, x ** k on a ball containing 0 returns nan.

**Run (program1/cert_e3.log).**

    python3 cert_e3.py 3000 2000      # about 3 minutes
    ER/2 = [0.27698013918254510235056 +/- 2.72e-24]
    int_0^a Lambda >= 0.0329301589163890925687
    boxes using the crude fallback: 7
    CERTIFIED: beta_MM(3) >= 0.29344521864073964863488 (+/- 4.8e-24);   bound > 1467/5000 = 0.2934 : True

**Grid convergence (same program).**

| grid (NX, NS) | certified bound |
|---|---|
| 40, 30 | 0.28700 |
| 200, 150 | 0.29165 |
| 600, 400 | 0.29283 |
| 1500, 1000 | 0.29328 |
| 3000, 2000 | 0.293445 |

The float limit of formula (2) is 0.29361 (next section).

### 5.2 Second program (program2/mm3cert.c)
Written separately from the text of sections 0 to 4 only, in C with interval arithmetic and directed rounding
(program2/iv.h). It uses monotonicity instead of ball enclosures of the integrand:
- b is decreasing in x and B is increasing in b, so B >= B(x_1) on an x-cell;
- the inner integral is extended to [1, m(x_1)] (the integrand is >= 0);
- A(s, c) is increasing in s and in c, and c >= c_lo = b(x_1) + (s_0 - 1)/a on a box, so A >= A(s_0, c_lo);
  (s_0, c_lo) is in the partial-overlap domain since s_0 <= m(x_1);
- g_4(A) - g_4(A + B) is decreasing in A and increasing in B;
- J = (1 + U)/2 <= 1 with an explicit upper bound for U on the box, and s^2 <= s_1^2.
With 2^15 x-cells and 16000 s-cells per x-cell (program2/mm3cert_15_16000.log, 2.4 min on 2 cores):

    CERTIFIED beta_MM(3) >= 0.2936088027   (iv_fail=0)

Its write-up, with a re-derivation of every step of sections 1 to 4, is program2/CHECK.md.

We state the weaker of the two values: **beta_MM(3) >= 0.293445 > 0.2934.**

**Choice of a (float, sim/charge3_float.py).**

| a | 0.6 | 0.7 | 0.75 | 0.8 | 0.85 | 0.9 |
|---|---|---|---|---|---|---|
| float value of formula (2) | 0.29285 | 0.29351 | 0.29361 | 0.29357 | 0.29337 | 0.29300 |

## 6. Cross-checks (float and simulation; not part of the proof)
1. **Same formula, independent quadrature** (sim/charge3_float.py, Gauss-Legendre in r, s and x): 0.29361 at a = 3/4. This is above the certified value, as it should be. Taking [.]_+ pointwise in r gives 0.29366.
2. **The charge itself** (sim/eriksson3.py and sim/check_layers.py, torus L = 25-30, about 15k-27k points, 5 runs): E p at a = 3/4 is 0.2961-0.2982 (+-0.0008 each). This is >= the formula (exclusion loss about 0.003) and <= 0.3172.
3. **Layer by layer** (sim/check_layers.py): the simulated E[R ; E_x] is >= Lambda(x) at all ten tested x in [0, 0.7] (margins +0.0000 to +0.086). So Lemma 3 is not violated anywhere in simulation.
4. **Transcription check in 2D** (sim/charge2_check.py): the same code in 2D (disc areas, J = 1 - arccos(U)/pi, a = 17/20, x <= 12/25) gives 0.27381. Eriksson's certified value is 0.273579, and his integer rounding is conservative. Agreement is 2e-4.
5. **Context:**
   - exact blossom matching on 1,000 torus points: 0.318 (sim/sim_mm3.py);
   - LP relaxation ceiling about 0.310;
   - BvR exodic heuristic, simulated: 0.366;
   - published simulation 0.3172(2).
   - A penalised dual u = a d1 gives only 0.2860 in float, so it is not used.

## 7. Files
- program1/: cert_e3.py (python-flint ball arithmetic) and its log.
- program2/: mm3cert.c and iv.h (C interval arithmetic), its logs, and CHECK.md.
- sim/ (not part of the proof):
  - charge3_float.py: float formula (2);
  - charge2_check.py: 2D reproduction of Eriksson's value;
  - eriksson3.py: simulation of the charge;
  - check_layers.py: per-layer Monte Carlo check of Lemma 3;
  - sim_mm3.py: exact matchings;
  - float_check.py: formula (2) by scipy quadrature, and a simulation of the charge.

## 8. Prior work (searched 24 Dec 2026)
| source | finding |
|---|---|
| Bertsimas-van Ryzin, Oper. Res. Lett. 9 (1990) 223-231 (scanned MIT working paper, all 16 pages read) | Best d = 3 bounds: 0.27698 <= beta_M(3) <= 0.41877, eqs. (5) and (16). |
| Eriksson, airr ARR-2026-1R91C8S60G8JX89C and ARR-2026-08X5PJ5GBK975RMD (both 23 Dec 2026; full PDFs read, sha256 = catalog) | Planar only; no d = 3 remark. They cite BvR only for the "nearest-neighbour lower bound, high-dimensional regime". |
| Houdayer, Boutet de Monvel, Martin 1998; Boutet de Monvel, Martin 1997 | Simulation only (0.3172(2) at d = 3). |
| Zenodo API (8 queries: matching constant, Euclidean/minimum/perfect matching, Papadimitriou, BvR, Houdayer, three dimensions) | Nearest hit: Shmalo, record 24465762 (fluctuations of H_n in [0,1]^d, not the constant). |
| aiXiv search (6 queries) | Bipartite or transport constants only: 2611.02821 (d -> inf), 2611.03185, 2612.02601; random-link 2612.07596. Nothing on the monopartite Euclidean d = 3 constant. |
| arXiv and web | Goldman-Trevisan 2009.04128 and Boutet de Monvel-Martin math/0205140: bipartite, no numbers. Steinerberger 1311.6338: TSP, planar. |

The d = 3 lower bound 0.2934 is new as far as we could find. The method is Eriksson's.
