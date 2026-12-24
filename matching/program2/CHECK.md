# Independent check of the NOTE and a second certificate: beta_MM(3) >= 0.2936088 (> 0.2934)

Independent check of NOTE.md (sections 0 to 4), written from the text only; the first program (program1/) was not
read or run. This program (mm3cert.c, interval arithmetic in C with directed rounding) shares no code with it.

| item | result |
|---|---|
| Lemmas 1, 2, Corollary (sections 1) | correct |
| Proposition 1 (Palm to beta, odd n, de-Poissonisation, limit) | correct |
| Charge, dual feasibility (i), bounds (ii), layer formula (1) (section 3) | correct |
| Lemma 3 (inclusion, first moment, independence, volumes, J) | correct |
| Averaging (2), g_k, Proposition 2 | correct |
| Volumes and the partial-overlap domain | correct |
| Number | my certificate: >= 0.2936088 at a = 3/4 (NOTE: 0.293445); float limit of (2): 0.293613 |

## 1. Mathematics, re-derived

**Lemma 1.** Each edge of an optimal matching gives p_x + p_y <= |x - y|; summing covers all points but at most one,
which contributes at most max p. Correct for both parities.

**Lemma 2.** k points at minimal distance delta: disjoint balls of radius delta/2 in [-delta/2, 1 + delta/2]^3 give
k (pi/6) delta^3 <= (1 + delta)^3, and delta <= sqrt3 gives delta <= (1 + sqrt3)(6/pi)^{1/3} k^{-1/3} = 3.390 k^{-1/3}.
Greedy closest-pair matching at populations k, k - 2, ...: the u-th smallest population is >= 2u, and
sum_{u <= N} u^{-1/3} <= (3/2) N^{2/3}, so M <= (3/4) C0 k^{2/3} = 2.54 k^{2/3} < 3 k^{2/3}. Correct.

**Corollary.** Upward: the free point of A (if any) joins B; at most one point stays free. Downward: deleting the
edges at B exposes at most j points of A, plus A's point that may have been free; rematch them. Both give
3 (j + 1)^{2/3}. Correct.

**Proposition 1.**
- (i) is needed only for pairs inside Pi n Q_l, and holds there because it holds on all of Pi.
- Campbell/Mecke with stationarity: E sum_{Q_l} p_x = l^3 E^0 p_0. Correct.
- E max p <= E max r <= (E sum r^2)^{1/2} = (l^3 Gamma(5/3) K^{-2/3})^{1/2}. Correct.
- Coupling X_n with {U_1, ..., U_N}: |M(X_N) - M(X_n)| <= 3(|N - n| + 1)^{2/3}, and Jensen (concavity of t^{2/3})
  with E|N - n| <= sqrt n gives 3 (sqrt n + 1)^{2/3}. Scaling by l = n^{1/3}: E M(Pi_n) = E M(Pi n Q_l)/l. Correct.
- Domination by Lemma 2 (M(X_n)/n^{2/3} <= 3) and the almost sure limit give the expectation limit. Correct.

**Charge (section 3).**
- h_x <= |x - y| - a r_y and h_y <= |x - y| - a r_x add to p_x + p_y <= |x - y|.
- Every candidate is >= (1 - a)|x - y| >= (1 - a) r_x, because r_y <= |x - y| (x is a point). With y = NN(x),
  h_x <= r_x. So (1 - a) r_x <= h_x <= r_x and r_x/2 <= p_x <= r_x. Correct.
- Only y with |x - y| <= r_x/(1 - a) can attain the minimum, so it is attained.
- Layer formula: for H in [(1 - a)R, R], the set of x in [0, a] with (1 - a + x) R < H has length
  (H - (1 - a) R)/R. Hence E p = E R/2 + (1/2) int_0^a E[R; E_x] dx. Correct.

**Lemma 3.**
- Given R = r and nearest point y = r e1, Pi \ {y} is Poisson on {|z| >= r}. Correct.
- Identities used: a b = a - x; a c(s) = a b + s - 1; c(s) <= s iff (s - 1)(1 - a) <= x iff s <= m;
  c >= b for s >= 1; s - 1 < c since (s - 1)(1 - 1/a) <= 0 < b.
- Inclusion, all three cases:
  - z = y: W gives r_y < b r < r, so |y| - a r_y > r - a b r = (1 - a + x) r.
  - r <= |z| < m r, z != y, not failing: |z| - a r_z > s r - a c r = (1 - a + x) r.
  - |z| > m r: |z| - a r_z >= (1 - a)|z| > (1 - a) m r = (1 - a + x) r. (The origin gives r_z <= |z|.)
  - A witness w of W is never failing: r_w <= |w - y| < b r <= c r. Correct.
- First moment and independence: with z inserted, fail_z means |z - y| >= c r, |z| >= c r (true, as c <= s) and
  no point of Pi' in B(z, c r). Since |z - y| >= c r >= b r, z is not in D, so W means Pi' hits D. The events
  "Pi' hits D minus B(z, c r)" and "Pi' misses B(z, c r) minus B(0, r)" concern disjoint regions, so the probability
  is at most (1 - e^{-B r^3}) e^{-A(s) r^3}. The volume A(s) r^3 is taken outside B(0, r), where Pi' lives. Correct.
- J: on the sphere of radius s about the origin, |z - e1| >= c iff cos(angle) <= U = (s^2 + 1 - c^2)/(2s), and the
  area fraction with cos <= U is (1 + U)/2 (Archimedes). U < 1 iff s - 1 < c; U >= -1 iff c <= s + 1. Correct.
- Polar coordinates dz = r^3 s^2 ds dOmega give the stated bound. Correct.

**Averaging.** R has density 4 pi r^2 e^{-K r^3}. With t = (K + v) r^3:
E[R^k e^{-v R^3}] = (4 pi/3) Gamma(k/3 + 1) (K + v)^{-(k+3)/3} = K Gamma(k/3 + 1)(K + v)^{-(k+3)/3}. Then
E[R (1 - e^{-B R^3})] = g1(0) - g1(B) and E[R^4 (e^{-A R^3} - e^{-(A+B) R^3})] = g4(A) - g4(A + B). Taking [.]_+
is valid because E[R; E_x] >= 0. Correct.

**Volumes.** Lens of radii 1 and R2 at distance d: pi (1 + R2 - d)^2 (d^2 + 2d(1 + R2) - 3(1 - R2)^2)/(12 d)
(standard). Partial overlap holds in the domain: for A, |1 - c| <= s <= 1 + c follows from s - 1 < c <= s; for B,
d = 1 and 0 <= b <= 1. Correct.

**Remarks (minor, no gap; both applied to NOTE.md).**
- R1. Proposition 1 cites Steele (1981) and Papadimitriou (1978; the Allerton paper is dated 1977) for the almost sure limit in d = 3. The matching
  functional is not monotone. Please make sure the cited theorem covers it in d = 3, or cite Yukich, Probability
  Theory of Classical Euclidean Optimization Problems (LNM 1675, 1998), which treats minimal matching in every
  d >= 2.
- R2. Lemma 3, step 3: it would help to say explicitly that |z| >= c r (so the origin does not spoil fail_z) is the
  fact c(s) <= s for s <= m.

## 2. Simulation and float checks (not part of the proof; ../sim/float_check.py)
- Formula (2) by adaptive scipy quadrature: 0.293613 at a = 3/4. This agrees with the NOTE's 0.29361.
- The charge itself, simulated on a torus of side 25 (about 15,600 Poisson points, two seeds): E p = 0.2961 and
  0.2976. That is above the formula, as it should be (the exclusion step loses about 0.003).

## 3. My certificate (mm3cert.c)
Interval arithmetic with directed rounding (iv.h: rounding mode downward, upper ends by negation; cube roots from a
float guess verified by cubing). Gamma(4/3) is enclosed in [0.8929795115692491, 0.8929795115692493] (checked in arb).

Cells. The x-range [0, 3/4) is cut into NX = 2^15 equal cells (exact binary endpoints). For x-cell [x0, x1], the
s-range [1, m(x1)] is cut into NS = 16000 cells. Bounds used, all by monotonicity:
- **First term.** b is decreasing in x, and B = |B(e1, b) minus B(0,1)| is increasing in b. So B >= B(x1), and
  g1(0) - g1(B) >= g1(0) - g1(B(x1)).
- **Range.** m(x) is increasing in x and the integrand is >= 0, so integrating over [1, m(x1)] is an upper bound.
- On a box [s0, s1] x [x0, x1], for every point with s <= m(x):
  - **c.** c = b(x) + (s - 1)/a >= c_lo = b(x1) + (s0 - 1)/a.
  - **A.** A(s, c) = |B(s e1, c) minus B(0,1)| is increasing in c (larger ball) and in s (the intersection with
    the unit ball shrinks as the centres separate). So A >= A(s0, c_lo). (s0, c_lo) is in the partial-overlap
    domain because s0 <= m(x1); the program checks this and would fall back to A >= 0. The fallback was used
    0 times.
  - **g4 difference.** g4(A) - g4(A + B) is decreasing in A (g4 is convex and decreasing) and increasing in B.
    So it is at most g4(A_lo) - g4(A_lo + B(x0)).
  - **J.** U = s/2 + (1 - c^2)/(2s) <= s1/2 + (1 - c_lo^2)/(2 s0) if 1 - c_lo^2 >= 0, and otherwise
    <= s1/2 + (1 - c_lo^2)/(2 s1). Then J <= min(1, (1 + U)/2).
  - **s^2.** s^2 <= s1^2.
- Each x-cell contributes (x1 - x0) max(0, lower end of [g1(0) - g1(B(x1)) - 4 pi S_hi]), where S_hi is the sum of
  the box upper bounds times the box widths. The sums are rounded down (lower bound) and up (S_hi). Per-thread sums
  are combined after the parallel loop, and the failure flags of all threads are OR-ed and printed.

Results (logs in this folder):

| NX, NS | certified bound | time (2 cores) |
|---|---|---|
| 2^8, 200 | 0.2931385 | under 1 s |
| 2^10, 1000 | 0.2935011 | under 1 s |
| 2^12, 2000 | 0.2935778 | 2 s |
| 2^13, 4000 | 0.2935955 | 9 s |
| 2^15, 16000 | **0.2936088** | 2.4 min |

Final run (mm3cert_15_16000.log):

    a = 3/4, NX = 2^15, NS = 16000, fallback boxes 0
    E R/2 in [0.276980139182544, 0.276980139182545]
    int_0^a Lambda >= 0.033257327175
    CERTIFIED beta_MM(3) >= 0.2936088027   (iv_fail=0)

So the NOTE's claim beta_MM(3) > 0.2934 is confirmed by a separate program. The method certifies up to about
0.29361 (the float value of formula (2)). At this grid my program gives 0.29360, slightly more than the NOTE's
0.293445.

Build and run:

    gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -o mm3cert mm3cert.c -lm
    OMP_NUM_THREADS=2 ./mm3cert 15 16000
