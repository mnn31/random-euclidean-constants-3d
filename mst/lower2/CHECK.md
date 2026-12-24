# Independent check of the lower bound of NOTE.md section 3b (search 1, search 2 and components 1-3)

24 Dec 2026. I checked the text of section 3b (first for search 1 alone, when it claimed
beta_3 >= 0.6415255). The check is written from the text only; lower3.c was not read.

**VERDICT: CORRECT**, both for the search-1 version below and for the search-2 version in section 4. With my own terms, beta_3 >= 0.6418441, which is above the claimed 0.6417961.
- My own program certifies **beta_3 >= 0.6416283** for the same exclusion classes: search 1 below R = 7/8, and
  components of 1, 2 or 3 points on [7/8, 5/2].
- That is above the claimed 0.6415255. Every term agrees with the text.
- No disagreement on the d = 3 geometry. One minor float point is noted in section 3.

## 1. Logic and geometry check (from the text)

- **The layer cake.**
  - beta_3 = int_0^inf kappa(r) dr, by the torus/Poissonisation argument of the release NOTE. Truncating at 5/2 is
    valid since kappa >= 0.
  - Below R: kappa(r) = 1 - E#(MST edges <= r)/N, so int_0^R kappa = R - int_0^R (R-s) 2 pi s^2 p(s) ds. Here
    2 pi s^2 = (1/2) 4 pi s^2 is the pair density per point, and p(s) <= P(empty lune and search 1 fails).
- **The lune** B(u,s) n B(v,s) has volume 5 pi s^3/12. (Two unit balls at distance 1:
  J(1) = pi (4+1)(2-1)^2/12 = 5 pi/12.)
- **Search 1.**
  - Take u = 0 and v = e1 (the text's coordinates x in [-1, 1/2] and slices x' in [1/2, 2] imply this placement;
    it could be stated).
  - A_u, A_v and the lune are pairwise disjoint. Given an empty lune, Mecke over w1 (the point of A_u closest to v)
    gives the stated formula, with the disjoint regions A_u n B(v,|wv|) and B(w,1) n A_v.
  - The path u w1 c v has all edges < s, so uv is the longest edge on a cycle.
- **a(w).** |B(u,1) n B(v,d)| = pi d^3 (8 - 3d)/12 is the two-sphere lens with radii 1 and d at distance 1. Minus
  the unit lens 5 pi/12, this gives the text's formula, valid for 1 <= d <= 2 and increasing (derivative
  pi d^2 (2 - d) >= 0).
- **The s-integral.** 2 pi s^2 e^{-lam s^3} times s^3 e^{-s^3 a} (1 - e^{-s^3 b}) gives (R-s) s^5. Also
  e^{-cs^3} - e^{-(c+b)s^3} = int_c^{c+b} s^3 e^{-c's^3} dc', which gives H8 with s^8. Correct.
- **Slices of b.**
  - In a slice x' >= 1/2, the discs of B(u,1) and B(v,1) are concentric and D_u lies inside D_v, since
    r_v^2 - r_u^2 = 2x' - 1 >= 0. So the area is lens(r_w, r_v) - lens(r_w, r_u).
  - The monotonicity directions and the Lipschitz constant 2 r_w are right: the derivative of a lens in the centre
    distance is minus the common chord, which is at most 2 r_w.
- **The C_k terms.**
  - C_1 = e^{-omega r^3} and C_2 = 2 pi r^3 int u^2 e^{-r^3 V(u)} du are as in the release.
  - C_3 = (1/3) (1/2) int int t^2 1{conn} e^{-t|U|} = (t^2/6) int int ..., and dy1 dy2 = 4 pi * 2 pi a^2 b^2 da db dz.
  - The third distance sqrt(a^2 + b^2 - 2abz) is a norm in (a,b) for |z| <= 1, so it is convex there and linear in
    z after squaring, and its maximum over a cell is at a vertex.
  - |U| <= 3 omega - (the two largest J) is inclusion-exclusion with the triple intersection at most min J.
- **The total**, as tabulated: 0.875 - 0.2409127 + 0.0052800 + 0.0015646 + 0.0005936 = 0.6415255, which matches.

## 2. My program (`check/l3chk.c`, C, interval arithmetic with directed rounding)

The methods differ from lower3.c in every part.
- **No r- or s-quadrature.** Every r-integral is exact, by the series

      int_0^X r^p e^{-c r^3} dr = (1/3) X^{p+1} e^{-cX^3} sum_k (cX^3)^k / prod_{i<=k} ((p+1)/3 + i)

  (positive terms, geometric tail bound, X^3 exact).
  - This gives I0, C_1 and K(V) = int_R^{5/2} r^3 e^{-V r^3} dr for C_2.
  - It also gives E(c) = int_0^R (R-s) s^5 e^{-cs^3} ds, used as D(c,b) = E(c) - E(c+b), and G3.
  - E and G3 are tabulated at the nodes j/4096.
- **Search cells in (d, z):** d = |wv|, and z is the cosine of the angle at v between w - v and u - v.
  - A_u is exactly {1 < d <= 2z}. The d^2-weighted measure of each cell inside A_u is integrated exactly (piecewise
    polynomial), so boundary cells are kept, not dropped.
  - dw = 2 pi d^2 dd dz.
- **b by slices perpendicular to the line vw**, not to the line uv as in the text.
  - There B(v) and B(w) are concentric, so the slice of B(w) n B(v) \ B(u) is D_min \ D_u, with D_u offset by
    sin = sqrt(1 - z^2) and centred at height z.
  - Lower bound per slice: pi r^2 - lens(r, r_u,max, rho_min), with r = min(r_v, r_w) at its smallest. The expression
    is increasing in r and rho and decreasing in r_u.
- **C_3 rooted at the middle point** by mass transport, with weight 1 + 2 * 1{|y1 - y2| > 1} (as in my 2D CTAIL
  work).
  - |U| = |B0 u B1| + |B2 \ (B0 u B1)| = 2 omega - J(a) + Q. This is exact, not inclusion-exclusion.
  - Q is computed by slices perpendicular to 0y1, where B0 and B1 are concentric, so the slice of B0 u B1 is one
    disc.
  - The angle uses t-cells with z = (1-t^2)/(1+t^2) and sin = 2t/(1+t^2), which is rational, so no trigonometry is
    needed.
- **Arithmetic:** interval lens areas, exp by halving, Taylor with remainder, and squaring (iv.h, as in my other
  checks). No ambiguous lens decisions occurred, and iv_fail = 0.

**Results** (4 threads):

| ND NZ MS / NA NT MC / NU(C2) | I0 <= | S >= | C1 >= | C2 >= | C3 >= | **beta_3 >=** | time |
|---|---|---|---|---|---|---|---|
| 100 100 128 / 32 32 64 / 4096 | 0.2434417115 | 0.0024181 | 0.0052802739 | 0.0015662959 | 0.0005687 | 0.6413916 | 8 s |
| 400 400 512 / 64 64 128 / 16384 | 0.2434417115 | 0.0025471 | 0.0052802739 | 0.0015666331 | 0.0006314 | 0.6415837 | 2.3 min |
| 800 800 1024 / 96 96 192 / 65536 | 0.2434417115 | 0.0025693 | 0.0052802739 | 0.0015667174 | 0.0006538 | **0.6416283** | 14 min |

**Term-by-term comparison with the text:**
- I0: 0.2434417 here, against <= 0.2434422 there.
- C_1 and C_2: mine equal the text's scipy floats (0.0052802739 and 0.0015667456) to 7 digits; the text's
  certified values are 0.0052800 and 0.0015646.
- The search term (the text's search sum x 2 pi): 0.0025693 here, against 0.0025295 there.
- C_3: 0.0006538 here, against 0.0005936 there.

## 3. Float checks (`float_S.c`, `float_chk.py`, `float.log`)

- **S:** the float value (midpoint in (d,z), fine slices) is 0.0026025, against the text's float 0.000418 x 2 pi
  = 0.002626. Both lie above my certified 0.0025693, as they should.
- **C_3:** the float value (Monte Carlo of the rooted formula, exact union volumes by Monte Carlo) is
  0.000694 +- 0.000010, above my certified 0.0006538.
  - The text quotes a float C_3 of 0.00073 with no error bar, which is about 3.5 sigma above mine. This is only a
    float, not part of either proof. It may be worth one more look (a different estimator, or noise).

## Reproduce

    cd mst/lower2/check
    gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -o l3chk l3chk.c -lm
    OMP_NUM_THREADS=4 ./l3chk 800 800 1024 96 96 192 65536     # beta_3 >= 0.6416283182, 14 min

## 4. Search 2 (claim beta_3 >= 0.6417961 at the time of this check)

Written from the search-2 text only; s2.c was not read.

**Logic check: CORRECT.**
- **The path:** if search 1 fails (P1 = B(w1,1) n A_v empty), take b as the point of
  E = B(w1,1) \ (B(u,1) u B(v,1)) closest to v. Success means a point of P2 = (B(b,1) n A_v) \ B(w1,1). The path
  u w1 b c v has 4 edges, each <= 1.
- **Disjointness.** The regions are: the lune, A_u n B(v,|w1v|), P1, E n B(v,|bv|) and P2.
  - E lies outside B(u) u B(v), and the other regions lie inside, so E is disjoint from them.
  - P2 lies in A_v \ B(w1) and P1 in A_v n B(w1), so they are disjoint.
  - So given what is explored, E's points are a fresh Poisson process, and the Mecke formula applies to w1 and b.
- **The two search events are disjoint** (search 2 needs P1 empty), so the gains add.
- **The powers of s:** two Mecke factors s^3 s^3 times the pair density s^2 give s^8, so D2 uses s^8 and the H table
  uses s^11. Correct.
- **e:** e(w1, b) = |E n B(v,|bv|)| <= |B(v,d) \ (B(u) u B(v))| with d = |bv|. This is nondecreasing in d, as the text
  says.
  - In closed form it is (4 pi/3)(d^3 - 1) - a(d) for d <= 2, and (4 pi/3)(d^3 - 1) - 11 pi/12 above 2.
- **|P2|:** |P2| = |B(b) n A_v| - |B(b) n P1|. The text's lower bound subtracts min(lens(D_b, D_w1), slice of P1)
  per slice, which is valid since B(b) n P1 lies inside both.

**My program (`check/s2chk.c`), with my own scheme:**
- **w1:** in (d1, z1) coordinates as in section 2, where A_u = {1 < d1 <= 2 z1} is measured exactly.
- **b:** in spherical coordinates about v: (db, zb, psi). psi = 2 atan t, or pi - 2 atan t, on t-cells, so cos and
  sin are rational. The psi-measure comes from interval atan.
  - {|b - u| > 1} = {db > 2 zb} is measured exactly.
  - |b - w1| <= 1 must hold on the whole pair of cells.
- **The volumes:**
  - |P1| upper: slices perpendicular to v w1.
  - |B(b) n A_v| lower: slices perpendicular to v b.
  - e upper: the closed form above.
  - |P2| >= |B(b) n A_v| - min(J(|b - w1|_min), |P1|_up). This uses a global min, simpler than the text's
    per-slice min.
- **The integral:** E11(c) = int_0^R (R-s) s^8 e^{-cs^3} ds from the exact series, tabulated.

**Runs** (s2_runs.log):

| N1D N1Z NBD NBZ NT MS | pairs | 2 pi SS2 >= | time |
|---|---|---|---|
| 40 40 80 80 32 256 | 2.2e6 | 0.0001496 | 1 s |
| 80 80 160 160 64 256 | 8.2e7 | 0.0001905 | 43 s |
| 120 120 240 240 96 384 | 6.5e8 | 0.0002078 | 5 min |
| **160 160 320 320 128 384** | 2.8e9 | **0.0002158587** | 20 min |

- **Float:** 0.000590 +- 0.000046 (float_s2.py: Monte Carlo of the exact formula with exact volumes). The text
  quotes 0.00065. Both certificates lie below it.
- **My search-2 term is smaller than the text's** (0.0002159 against 0.0002705). That is expected: my |P2| bound uses a
  global min where the text uses a per-slice min, and my grid converges slowly (first order). It is not a
  disagreement.
- **Total with my own terms:** 0.6416283182 (section 2) + 0.0002158587 = **0.6418441769 >= 0.6417961**. So the claimed
  **beta_3 >= 0.6417961 is independently certified. VERDICT for search 2: CORRECT.**
