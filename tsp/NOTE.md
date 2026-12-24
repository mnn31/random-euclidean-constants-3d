# beta_TSP(3): 0.6599094 <= beta_TSP(3) <= 0.9235058

Manan Gupta, 24 December 2026. Status: computer-assisted, not peer reviewed. Each bound is certified by two
separately written programs (sections 1, 1b, 1c, 1d and 2).

Notation.
- beta = beta_TSP(3) is the BHH constant: the shortest tour through n uniform points of [0,1]^3 has length
  ~ beta n^{2/3}, almost surely and in mean.
- Equivalently, for a Poisson process of intensity 1 restricted to Q_L = [0,L]^3, E T_L / L^3 -> beta, where T_L is
  the shortest tour length. This is the standard Poissonised form of the BHH theorem (Steele 1997, ch. 2;
  Yukich 1998); by scaling, T_L is L times the tour of Poisson(L^3) points in [0,1]^3. The tour functional is
  monotone, so the de-Poissonisation is standard.
- V = 4 pi / 3 is the volume of the unit ball.

Published rigorous bounds: 0.64629 <= beta <= 1.06991.
- The lower bound is (E d1 + E d2)/2 = 0.646287 (BHH 1959; tabulated for d = 3 by Bertsimas and van Ryzin 1990,
  Table 2).
- The upper bound is the BHH column bound sqrt(d/6) 12^{1/(2d)} at d = 3 (BHH 1959). It is listed as
  12^{1/6} 6^{-1/2} = 0.61772 in the normalisation L/(n^{2/3} sqrt 3) by Finch (Mathematical Constants, section 8.5;
  CRC Concise Encyclopedia of Mathematics, "Traveling Salesman Constants"). Bertsimas and van Ryzin (1990, Thm 4)
  print the same formula, but their Table 2 lists the weaker 1.39589 (twice an MST bound) for d = 3.
- We have not seen the full text of BHH 1959. In the plane they evaluated their strip construction numerically,
  without Jensen's inequality. We found no d = 3 value of that kind in any later source.
- Simulation (Percus and Martin 1996; Cerf et al. 1997): beta = 0.6979 +- 0.0002.

## 1. Upper bound: beta <= 0.9742543

**Construction.**
- Fix a > 0. Let m = floor(L/a) and a' = L/m, so a' -> a.
- Cut Q_L into m^2 columns, each a' x a' x L.
- In each column, visit the points in increasing z. Go up in one column and down in the next, taking the columns in
  serpentine order over the m x m grid of cross-sections, so consecutive columns are adjacent. Close the tour with
  one edge.

**Joins.**
- A join links the extreme points of two adjacent columns at the same end of Q_L.
- Its length is at most 2 sqrt(2) a' + G + G'. Here G and G' are the distances of those points from that end face;
  each is Exp(a'^2) or the column is empty.
- So E(join) = O(1). There are m^2 joins plus the closing edge, so their total is O(L^2) = o(L^3).
- Empty columns: alternate the up/down directions over the nonempty columns only. A join then spans k skipped
  columns at horizontal cost at most (k + 2) 2 sqrt2 a'. Since P(empty) = e^{-a'^2 L}, the expected extra cost is
  at most m^2 O(L) e^{-a'^2 L} -> 0.

**Inside one column.**
- The points form a Poisson process of rate a'^2 per unit height, with independent uniform (x, y) marks in the
  a' x a' square.
- By the Mecke formula, the expected sum over points p of |p - next(p)| is at most a'^2 L f(a'), where
  f(a) = E sqrt(X^2 + Y^2 + Z^2), with X, Y iid triangular on [-a, a] (density (a - |x|)/a^2) and Z ~ Exp(a^2).
- Reason: the point above a point at height z is at gap Z, truncated at L - z, which only lowers the sum, and the
  marks are independent.
- Summing over the m^2 columns: E T_L <= L^3 f(a') + O(L^2). Since f is continuous, beta <= f(a) for every a > 0.

**First program (program1/column_cells_arb.py, python-flint ball arithmetic).**
- Write f(a) = (4/a^4) int_0^a int_0^a (a-x)(a-y) h(x,y) dx dy, with h(x,y) = E sqrt(x^2 + y^2 + Z^2).
- h is convex in (x, y), being an expectation of a Euclidean norm. So on each triangle of a uniform N x N grid
  (each square cut in two), h is at most its linear interpolant.
- The weight (a-x)(a-y) is nonnegative, and weight times interpolant is a cubic. It is integrated exactly by the
  degree-3 triangle rule: vertices 1/20, edge midpoints 2/15, centroid 9/20, times the area.
- Vertex values:
  - h(0,0) = 1/a^2 exactly.
  - Otherwise, one acb.integral over z in [0, 40] of a^2 e^{-a^2 z} sqrt(r^2 + z^2). The branch points +-ir are
    flagged to the integrator. This is a single-level integral at exact real points.
  - Plus the tail bound e^{-40 a^2}(40 + a^{-2} + 2a), from sqrt(r^2 + z^2) <= z + r.
- Result: a = 1.455, N = 320 gives **beta <= 0.9742543**. The upper sum converges as O(N^-2); float value
  f(1.455) = 0.97425.
- Float checks of f(1.45): scipy 0.974265, mpmath 0.974264684, Monte Carlo 0.974235 +- 0.000032. Certified upper
  sums at a = 1.45 for N = 20, 40, 80, 320: 0.97490, 0.97442, 0.97430, 0.97426716.

**Relation to 1.0699.** BHH's bound is this same construction with Jensen applied to the 3D distance. With Jensen,
the per-point cost is at most sqrt(E X^2 + E Y^2 + E Z^2) = sqrt(a^2/3 + 2/a^4); minimised over a, that gives
12^{1/6}/sqrt 2 = 1.06991. Removing Jensen is the whole gain, so this is an evaluation of the classical
construction, not a new idea. We know of no smaller published d = 3 upper bound.

**Second program (program2/upper_arb.py).** Written from this text only, with a different scheme:
g = sqrt(x^2 + y^2 + z^2) is convex in each coordinate separately, so on every box of a tensor grid in (|X|, |Y|, Z)
it lies below its trilinear interpolant. Hence f <= sum over grid corners of g Wx Wy Wz + tail, with exact 1D hat
weights (rational for the triangular density, arb for the exponential one); tail z > 16 at most 3.6e-14; upward
rounding emulated by nextafter after each IEEE operation, and an a priori bound on summation error. Result at
a = 291/200, NX = 600, 6000 z-points: **f(1.455) <= 0.9742527**. The float value is 0.9742518 (mpmath, with
E_Z sqrt(r^2 + Z^2) = (pi r/2)[H_1(a^2 r) - Y_1(a^2 r)]). We state the first program's value, 0.9742543.

**Room left (float only, sim/window_mc.py).** Within a column, allow any visiting order in which each point moves at
most k places from its z-rank (exact DP per column):
- a = 1.45: k = 0, 1, 2 give 0.977, 0.917, 0.907;
- a = 1.8: 1.038, 0.924, 0.878;
- a = 2.2: 1.193, 1.006, 0.914.
A certificate would need a renewal or Markov-chain argument like those used for the planar constant. Not done.

## 1b. Second upper row: beta <= 0.9483034 (columns with period-3 swaps)

**Construction.** Take the column tour of section 1 with a = 1.52, and let L run through multiples of a, so that
the column width is a' = a = 1.52 exactly (beta is a limit, so any sequence L -> infinity may be used). Inside each column, change the order as follows.

1. Order of points.
   - The points of a column are S_1 < S_2 < ... in height. Generating them from the column bottom as a renewal
     process with iid Exp(lam) gaps, lam = a'^2, and iid uniform lateral marks gives exactly the Poisson process of
     the column.
   - Write P_k for the k-th point.
2. Blocks.
   - For j >= 0 the block B_j is (P_{3j+1}, P_{3j+2}, P_{3j+3}, P_{3j+4}), called (p0, p1, p2, p3).
   - Its gaps are g1, g2, g3 = S_{3j+2} - S_{3j+1}, and so on.
   - A block is complete if P_{3j+4} is in the column.
3. Discretised data.
   - Cut the a' x a' cross-section into an m x m grid of cells (m = 8).
   - Put each gap into one of 6 bins, with edges (0.12, 0.3, 0.6, 1, 1.8)/lam (the last bin is unbounded).
   - The data of a block is tau = (cells of p0..p3, bins of g1..g3). A fixed set A of such tuples is chosen once and
     for all (below).
4. Rule. In every complete block with tau in A, the path uses p0 p2 p1 p3 instead of p0 p1 p2 p3. Everything else
   (incomplete last block, the joins between columns) is as in section 1.

**Validity.**
- A swap only permutes the two interior points of its block.
- Consecutive blocks share only an end point (P_{3j+4} = P_{3(j+1)+1}), which is never moved.
- So each column is still visited by a Hamiltonian path with the same two end points (its lowest and highest
  points). The serpentine joins and the closing edge of section 1 are unchanged, and the result is a tour.

**Cost.**
- Swapping block j changes the length by -G_j, where G = |p0p1| + |p2p3| - |p0p2| - |p1p3|. The middle edge p1p2
  is kept.
- Different blocks change disjoint edge sets, so the total saving in a column is the sum over complete blocks of
  G_j 1{tau_j in A}.
- For each j, the block data (marks of the 4 points and the 3 gaps) is independent of S_{3j+1} and has the iid law
  above.
- Let U_j = g1 + g2 + g3. Then |1{S_{3j+1} + U_j <= L} - 1{S_{3j+1} <= L - K}| <= 1{S_{3j+1} <= L} 1{U_j > K} +
  1{L - K < S_{3j+1} <= L}. Also sum_j P(S_{3j+1} <= x) lies in [lam x/3, lam x/3 + 1], and E|G| < inf since
  |G| <= 4(sqrt 2 a' + U).
- So the expected saving per column is (lam L / 3) E[G 1{tau in A}] + O(L eps_K + K), where
  eps_K = E[|G| 1{U > K}] -> 0. Take K = sqrt L.
- Summing over the m'^2 columns (m' = L/a) and using section 1 gives
  beta <= f(a) - E[G 1{tau in A}] / 3, for every fixed set A.

**Evaluating E[G 1{tau in A}].** Each lateral position is in a given cell with probability 1/m^2, and the gaps are
independent. So for each tuple tau,

  E[G 1_tau] = m^-8 [ F1(c0,c1,b1) P(b2) P(b3) + F1(c2,c3,b3) P(b1) P(b2)
                      - F2(c0,c2,b1,b2) P(b3) - F2(c1,c3,b2,b3) P(b1) ].

- F1(c, c', b) = E[ |p' - p| 1{g in b} | p in c, p' in c' ], with height difference one gap g.
- F2(c, c', b, b') is the same with height difference g + g', with g in b and g' in b'.
- P(b) = e^{-lam lo} - e^{-lam hi}.
- F depends on the cells only through the offsets (|di|, |dj|). The lateral difference then has the product law
  T(s) T(t), where T is the triangular density (h - |s - d h|)/h^2 on [dh - h, dh + h], with h = a/m.
- So F = int int T(s) T(t) H(sqrt(s^2 + t^2)) ds dt, where H(r) = int w(z) sqrt(r^2 + z^2) dz.
  - w is the unnormalised density of the height difference on the bin event: lam e^{-lam z} on the bin for F1, and
    lam^2 e^{-lam z} len(z) for F2.
  - len(z) is the piecewise linear length of {z1 in b : z - z1 in b'}.
- Any fixed A gives a valid bound. We take A = {tau : certified lower bound of E[G 1_tau] > 0}, so the total is a
  sum of certified lower bounds.

**First program (program1/swap_arb.py, python-flint).**
- H on an r-grid of 1601 points in [0, 1.0001 sqrt 2 a]: one single-level acb.integral per analytic piece of w
  (at most 3), at exact real r, with z in [0, 40]. The branch points +-ir are flagged, and r = 0 uses the integrand
  z directly.
- Tail z > 40: w(z) <= lam^2 z e^{-lam z} or lam e^{-lam z}, and sqrt(r^2 + z^2) <= z + r, which gives a closed
  form.
- H is increasing and convex in r, and phi(s,t) = H(sqrt(s^2 + t^2)) is convex in (s,t).
- F1 (enters with +, so needs a LOWER bound):
  - Each axis range [dh - h, dh + h] is cut into 16 parts, so every kink of T is a grid line.
  - On each sub-rectangle K, Jensen gives int_K T T phi >= (int_K T T) phi(xbar_K), where xbar_K is the T T-weighted
    centroid.
  - Then phi(xbar_K) >= H(r_k), where r_k is the r-grid point below |xbar_K|.
- F2 (enters with -, so needs an UPPER bound):
  - phi is at most its linear interpolant on each triangle, with vertex values bounded by the chord of H on the
    r-grid.
  - Weight times interpolant is a cubic, integrated exactly by the degree-3 triangle rule.
- Grid zeros are exact (integer numerators), so no square root of a ball around 0 is taken.
- Selection and sum:
  - The set A is selected in floating point. Correctness does not depend on how A is chosen.
  - The sum over A is exact: integer counts of how often each table entry occurs in A, times the arb table entries
    and bin probabilities.
- Result (a = 1.52, m = 8, 6 bins, 896,204,760 of 3,623,878,656 tuples in A, 287 s):
  E[G 1_A] >= 0.08642141622, so the saving per point is >= 0.02880713874.
- With f(1.52) <= 0.9771104960 (program1/column_cells_arb.py, N = 640), **beta <= 0.9483033573**.

Checks.
- Monte Carlo of E[G 1_A] for the SAME rule A (sim/mc_check.py, 4e7 blocks), sitting slightly above each
  certificate as it should:

  | Configuration | Certified | Monte Carlo |
  |---|---|---|
  | a = 1.5, m = 4, 4 bins | 0.074446 | 0.075141 +- 0.000037 |
  | a = 1.52, m = 5, 5 bins | 0.082479 | 0.083124 +- 0.000038 |

- Individual F1 entries also agree with Monte Carlo within noise.

Other runs (program1/swap_runs.log):

| a, m | bound |
|---|---|
| a = 1.5, m = 6 | 0.94883 |
| a = 1.5, m = 7 | 0.94854 |
| a = 1.5, m = 8 | 0.94835 |
| a = 1.52, m = 7 | 0.94850 |
| a = 1.53, m = 7 | 0.94865 |
| a = 1.55, m = 6 | 0.94959 |

Float ideal for this block structure (swap iff G > 0): 0.9473 at a = 1.5.

**Second program (program2/swap_cert.py).** Written from this text only, with a different scheme: full 3D tensor
cell sums for phi(v) = |v|.
- F1 (lower): Jensen on every product cell, mass(cell) times phi(centroid), with exact 1D centroids.
- F2 (upper): phi is separately convex, so it is at most its multilinear interpolant on every box; the expected hat
  functions are exact. The z tail beyond 30/lam is bounded in closed form.
- 1D masses and moments are exact (lateral in rationals, z in arb at 120 bits). The 3D sums are in doubles with an a
  priori error bound and safety factors 1 -+ 1e-9 and an absolute 1e-15.
- The sum over its own set A uses exact integer multiplicities and one arb sum.
- Result (a = 38/25, m = 8, the same 6 bins, NL = 64 lateral pieces): E[G 1_A] >= 0.0867363510, saving per point
  >= 0.0289121170. With f(1.52) <= 0.9771103584 (program2/upper_arb.py 38/25 800 6000), **beta <= 0.9481983**.
- Its write-up is program2/CHECK_1b.md. We state the first program's value, 0.9483034.


## 1c. Third upper row: beta <= 0.9320836 (columns with period-4 blocks)

This transposes the planar block construction of Dong and Cao [DC2026] (blocks of consecutive points in a strip,
with one visiting order fixed for each cell of a grid of the discretised block data) to columns of square
cross-section. Here consecutive blocks share their end points, and only the interior points are reordered.

**Construction.** Use the column tour of section 1 (width a, lam = a'^2), with the points of a column
P_1 < P_2 < ... generated as in section 1b.

1. Blocks.
   - For j >= 0 the block B_j is (P_{4j+1}, ..., P_{4j+5}), called p0..p4.
   - Its gaps, in rescaled units u = lam z, are u1..u4: iid Exp(1).
2. Discretised data.
   - tau = (cells of p0..p4 in an m x m grid of the cross-section, bins of u1..u4).
   - The bin edges are rational numbers, and the last bin is unbounded.
3. Rule.
   - A fixed map ord(tau) picks one of the 6 orders of the interior points p1, p2, p3.
   - In every complete block (P_{4j+5} in the column), the path runs p0, then the interior in the order ord(tau),
     then p4.
   - An incomplete last block (at most 4 points) uses plain z order.

**Validity.**
- Consecutive blocks share only an end point, which is never moved, and each block's interior is permuted among
  itself.
- So each column is still visited by a Hamiltonian path from its lowest to its highest point. The joins of section 1
  are unchanged, and the result is a tour.

**Cost.**
- All block costs are >= 0, and a block can be complete only if S_{4j+1} <= L.
- The block data is independent of S_{4j+1}, and sum_j P(S_{4j+1} <= L) <= lam L/4 + 1.
- So the expected column cost is at most (lam L/4 + 1) E[block cost] + O(1). The O(1) covers the incomplete block,
  whose at most 3 edges have finite mean.
- Summing over the columns as in section 1 gives beta <= E[block cost]/4.
- From a' to a: the map ord is defined on rescaled gap bins (u = lam' z, lam' = a'^2) and on cells relative to the
  column. So the law of the block data and the rule do not depend on a', and E[block cost](a') is an integral of
  Euclidean lengths of points whose coordinates scale continuously with a'. It is therefore continuous in a', and
  a' -> a gives beta <= E[block cost](a)/4. (Equivalently, take L in a N, so that a' = a.) The same remark applies
  to section 1b.

**Evaluation.** Cells have probability 1/m^2 each and bins P(b) = e^{-lo} - e^{-hi}. So

  E[block cost] = m^-10 sum over tau of sum over edges (i,j) of the path ord(tau) of
                  F(offset(c_i,c_j); b_{i+1..j}) prod_{k not in (i,j]} P(b_k).

- F(offset; bins) = E[ |p_j - p_i| 1{u_{i+1..j} in those bins} | cells ]
  = int int T(s) T(t) H(sqrt(s^2 + t^2)) ds dt, with the triangular lateral law T of section 1b and
  H(r) = int e^{-u} vol(u) sqrt(r^2 + (u/lam)^2) du.
- vol(u) is the (k-1)-volume of {u_{i+1..j} in the bins : sum = u}, for k = j - i gaps in 1..3 (the edge p0 p4 is
  never used).
- vol is an exact piecewise polynomial with rational coefficients, computed by repeated convolution with bin
  indicators. A test confirms that the sum over all bin tuples is exactly u^{k-1}/(k-1)!.

**First program (program1/block4_arb.py, python-flint).** Every quantity is an UPPER bound.
- H on a 1601-point r-grid: one single-level acb.integral per polynomial piece, at exact real r, with u in [0, 90].
  The integrand is entire apart from the flagged branch points of the square root.
- Tail: vol(u) <= u^3 and sqrt <= r_max + u/lam, giving r_max Gamma(4, 90) + Gamma(5, 90)/lam.
- F as in section 1b's F2: convex interpolation on triangles of a 24 x 24 grid per offset, exact degree-3 rule,
  vertex values from the chord of H.
- The map ord is chosen in floating point: for each tau, the order with the smallest float upper bound. Correctness
  does not depend on this choice.
- The sum is exact: integer counts of each (edge type, offset, bins) occurrence, times arb table entries.
- Every acb.integral in block4_arb.py is single-level: the only call is in Hup, and its integrand is
  e^{-u} vol(u) sqrt(r^2 + (u/lam)^2), with vol an explicit polynomial on each piece. No acb.integral is called
  inside another integrand. The same holds for column_cells_arb.py, swap_arb.py and pair_lower_arb.py.
- Sanity check: the same tables summed for the plain column order give f(a) from above. For a = 1.55, m = 5 they
  give <= 0.98023, against f(1.55) <= 0.98015 from section 1.

**Results.**

| a | m | bin edges | bound |
|---|---|---|---|
| 1.5 | 3 | (3/10, 1) | 0.9407198 |
| 1.5 | 4 | (1/5, 3/5, 3/2) | 0.9360407 |
| 1.55 | 4 | (1/5, 3/5, 3/2) | 0.9343962 |
| 1.6 | 4 | (1/5, 3/5, 3/2) | 0.9350718 |
| 1.55 | 4 | (3/20, 2/5, 4/5, 8/5) | 0.9337393 |
| 1.58 | 4 | (3/20, 2/5, 4/5, 8/5) | 0.9338775 |
| 1.55 | 5 | (1/5, 3/5, 3/2) | 0.9327530 |
| **1.55** | **5** | **(3/20, 2/5, 4/5, 8/5)** | **0.9320836** (4332 s, 6.1e9 tuples) |

**Check.** Monte Carlo of the SAME rule (sim/mc4.py, 2e7 blocks) at a = 1.5, m = 3: 0.940100 +- 0.000051, against
the certified 0.9407198. Float ideal for period-4 blocks with perfect information: 0.9300 at a = 1.5.

**Second program (program2/blocks/tsp3_cert.c, C interval arithmetic).** Written from this text only, with no
integrals at all.
- F = E[sqrt(W) 1{bins}], with W = s^2 + t^2 + (U/lam)^2, is bounded on product boxes in (s, t, u's) by concavity:
  E[sqrt W | B] <= sqrt(mu) - V/(2 sqrt(mu) (sqrt(Wmax) + sqrt(mu))^2), with closed-form moments mu = E[W|B],
  V = Var(W|B).
- Its own order map is the argmin of its certified sums.
- Result at a = 155/100, m = 5, bins (3/20, 2/5, 4/5, 8/5): **beta <= 0.9320088991** (program2/blocks/
  tsp3_cert_runs.log). Its write-up is program2/CHECK_1c.md. We state the first program's value, **0.9320836**.

## 1d. Fourth upper row: beta <= 0.9235058 (columns with period-5 blocks)

**Construction.** Exactly as in section 1c, with blocks of 6 points p0..p5 (B_j = (P_{5j+1}, ..., P_{5j+6})) and 5
gaps u1..u5.
- The rule ord(tau) picks one of the 24 orders of the interior points p1..p4.
- The data is tau = (cells of p0..p5 in an m x m grid, bins of u1..u5).
- Validity, the cost bound beta <= E[block cost]/5, and the a' -> a step are word for word as in 1c, with 4
  replaced by 5.
- Edges (i,j) span k = j - i gaps, k = 1..4 (p0 p5 is never used), so vol is needed for up to 4 gaps.
  - vol(u) <= u^3/6 <= u^3 for u >= 90, so the tail bound of 1c still holds.

**Symmetry reduction (exact, not an approximation).**
- The 8 symmetries g of the square act on the cells.
- For c0 in the orbit of a representative r, fix one g with g(r) = c0 and define ord(tau) = ord(g^-1 tau). The
  interior order is the same permutation.
- The tables depend on cells only through the offsets (|di|, |dj|), and F(di,dj) = F(dj,di).
- So the contribution of all tuples with c0 in the orbit is |orbit| times that of the representative. The count
  aggregation multiplies by the orbit size.
- Check: at m = 3 (3 orbits), SYM = 0 and SYM = 1 give the identical bound 0.9312843662.

**First program (program1/block5_arb.py).**
- Same tables and upper-bound scheme as 1c (k = 1..4 gaps), with single-level acb.integral only.
- Float selection of ord.
- Exact aggregation by integer counts (times orbit sizes).

**Float values (sim/float5.py).** The rule is chosen from Monte Carlo tables; its cost is measured on independent
samples.

| a | m | bins | rule | ideal (perfect information) |
|---|---|---|---|---|
| 1.6 | 4 | (0.3, 1) | 0.92618 +- 0.00014 | 0.91413 |
| 1.6 | 4 | (0.2, 0.6, 1.5) | 0.92325 | |
| 1.55 | 4 | (0.3, 1) | 0.92662 | |
| 1.65 | 4 | (0.3, 1) | 0.92748 | |

**Results.**

| a | m | bin edges | grid | bound |
|---|---|---|---|---|
| 1.6 | 3 | (3/10, 1) | NR = 800, NL = 16 | 0.9312844 |
| 1.6 | 4 | (3/10, 1) | NR = 1600, NL = 24 | 0.9263826 (780 s, 4.1e9 tuples) |
| **1.6** | **4** | **(1/5, 3/5, 3/2)** | NR = 1600, NL = 24 | **0.9235058** (3660 s, 1.7e10 tuples) |

**Check.** Monte Carlo of the SAME rule at m = 3 (sim/mc5.py, 2e7 blocks): 0.930643 +- 0.000044, against the
certified 0.9312844.

**Proof summary (1d).**
1. Valid tour.
   - Blocks of 6 consecutive points (in z order) of a column share only their end points P_{5j+1}, which are never
     moved. Each block permutes its 4 interior points among themselves.
   - So every column is still a Hamiltonian path from its lowest to its highest point.
   - The serpentine joins and the closing edge of section 1 are unchanged; their total is O(L^2) = o(L^3).
2. Discretised decisions.
   - ord(tau) depends only on tau = (cells of p0..p5 in an m x m grid, bins of the 5 rescaled gaps).
   - Any fixed map is allowed. The float argmin and the symmetry extension only define which map is used.
   - Rescaled bins and relative cells make the rule independent of a'. That gives the a' -> a step (section 1c).
3. Counting.
   - In a column with N points (a Poisson variable, mean lam L), the complete blocks are those j with
     S_{5j+6} <= L. Their number is at most ceil(N/5), and only blocks with S_{5j+1} <= L can be complete.
   - Each block's data is independent of S_{5j+1}, and E[ceil(N/5)] <= lam L/5 + 1. So
     E[column cost] <= (lam L/5 + 1) E[block cost] + O(1); the O(1) is the incomplete block, at most 4 edges in plain
     order.
   - Hence beta <= E[block cost]/5.
4. Evaluation.
   - E[block cost] = m^-12 sum over tau of sum over the 5 path edges (i,j) of F(offset; bins of u_{i+1..j})
     times the product of P(b_k) over the other gaps.
   - The sum is computed exactly from integer counts, times orbit sizes, of each (edge type, offset, bin tuple)
     used. Every F and P(b) is an arb upper bound.
5. Single-level integrals.
   - The only acb.integral call (in Hup) integrates e^{-u} vol(u) sqrt(r^2 + (u/lam)^2) over one polynomial piece
     of vol, at an exact real r. No integral is nested inside another.
   - The lateral integrals are exact degree-3 triangle rules on convex interpolants. The tail beyond u = 90 is
     closed form (Gamma(4, 90), Gamma(5, 90)).

**Second program (program2/blocks/tsp5_cert.c).** The same program as for section 1c, with blocks of 6 points and
the dihedral reduction. It certifies **beta <= 0.9233659883** at a = 8/5, m = 4, bins (1/5, 3/5, 3/2), and
0.9262604834 for the earlier bins (3/10, 1) (program2/blocks/tsp5_cert_runs.log). Its write-up is
program2/CHECK_1d.md. We state the first program's value, **0.9235058**.

We stop at period 5. m = 4 with 5 bins would take about 2.5 hours in the first program; m = 5 is out of reach for it.

## 2. Lower bound: beta >= 0.6599094

**Lagrangian inequality.**
- For any finite set S, any tour T on S, and any real numbers u_x:
  |T| = sum_{xy in T} (z_xy + u_x + u_y) = 2 sum_x u_x + sum_{xy in T} z_xy, with z_xy = |xy| - u_x - u_y,
  since every vertex has degree 2. This needs |S| >= 3, so that the tour is a cycle with distinct edges.
- Each z_xy >= -(u_x + u_y - |xy|)_+, so
  |T| >= 2 sum_x u_x - sum_{pairs {x,y}} (u_x + u_y - |xy|)_+.
- For |S| <= 2 the inequality can fail, but P(N <= 2) <= (1 + L^3 + L^6/2) e^{-L^3} and the potentials have all
  moments, so these events change E T_L / L^3 by o(1).
- This is the 3D version of the pair-penalty argument of Kirschenman (2026) for the planar constant.

**Potentials.**
- u_x = lam d2(x) + c, where d2(x) is the distance from x to its second-nearest neighbour in the WHOLE Poisson
  process Pi. Any real u is allowed, so using Pi rather than Pi n Q_L is legitimate.
- The pairs of the tour have both ends in Q_L. Counting each such pair from both ends, and then adding the
  pairs with y outside Q_L (phi >= 0), gives
  T_L >= 2 sum_{x in Q_L} u_x - (1/2) sum_{x in Q_L} sum_{y in Pi, y != x} phi(x,y),
  with phi(x,y) = (u_x + u_y - |xy|)_+ >= 0.
- By the Mecke formula and stationarity there is no boundary term:
  E T_L / L^3 >= B := 2 lam E d2 + 2c - (1/2) P,   P = int_0^inf 4 pi s^2 E phi(s) ds.
  - E d2 = Gamma(7/3) V^{-1/3} = 0.738614.
  - E phi(s) = E(lam(X + Y) + 2c - s)_+.
  - X is the second-nearest distance from 0 in Pi u {y}, Y that from y in Pi u {0}, and |y| = s.

**Exact formula for E phi.** Take lam < 1 and c < 0, and write q = (s - 2c)/lam > s. Using
(x + y - q)_+ = int 1{x > a, y > q - a} da:

  E phi(s) = 2 lam T(q) + lam int_0^q J(a, q - a; s) da.

- T(q) = int_q^inf e^{-V t^3} dt. For t >= q > s, X > t exactly when Pi has no point in B(0,t), because y lies
  inside B(0,t).
- J(a,b;s) = P(X > a, Y > b) comes from the Poisson counts in B(0,a) \ B(y,b), B(y,b) \ B(0,a) and the lens:
  - A = V a^3, B = V b^3, m = lens volume
    = pi (a+b-s)^2 (s^2 + 2s(a+b) - 3(a-b)^2) / (12 s), for |a-b| < s < a+b.
  - p0 = e^{-(A+B-m)}.
  - J = p0 if s < a and s < b;
  - J = p0 (1 + B - m) if only s < a;
  - J = p0 (1 + A - m) if only s < b;
  - J = p0 [(1 + A - m)(1 + B - m) + m] if neither.

**First program (program1/pair_lower_arb.py).**
- P1, the T-part over all s, by Tonelli:
  8 pi lam int_{a >= -2c/lam} e^{-V a^3} (lam a + 2c)^3 / 3 da.
  This is an entire integrand, done by one acb.integral.
- P2, the J-part for s <= 3.5, by 2D cells in (s, w), with a = w q:
  - J is decreasing in a and in b at fixed s (the events shrink), so on each cell it is at most J at the cell's
    lower (a, b) corner (exact points), with s kept as a ball.
  - Case splits that a ball cannot decide are covered by the hull of the candidate formulas.
  - A lens that cannot be decided is covered by [0, V min(a,b)^3].
- Tail, s > 3.5:
  - phi <= (lam(D0 + Dy) - s)_+, where D0, Dy are d2 in Pi alone (adding a point only lowers d2).
  - (u + v - 2t)_+ <= u 1{u > t} + v 1{v > t} gives E phi <= 2 lam E[D 1{D > t}], with t = s/(2 lam). The program
    adds the further nonnegative term 2 lam sqrt(E D^2 P(D > t)).
  - These are summed on cells of width 0.01 up to s = 40, using monotonicity: <= 6.2e-22.
- Run (lam, c) = (0.5978, -0.0465):

  | Grid | Bound |
  |---|---|
  | 1600 x 800 | 0.6565948 |
  | 3200 x 1600 | 0.6585006 |
  | 6400 x 3200 | 0.6594416 |
  | 12800 x 6400 | **0.6599094** (554 s) |

- Float value at these parameters (sim/pair_float.py, scipy): 0.660376. The optimum over (lam, c) is 0.6603765, at
  (0.59777, -0.04652). Monte Carlo of the same functional (6 tori of 216k points): 0.66026 +- 0.00033.

**Second program (program2/lower_arb.py).** Written from this text only, with a different discretisation.
- Change of variables (s, a) -> (a, b) with s = lam(a + b) + 2c gives
  P2 = lam^2 int int_{a, b >= 0, s >= 0} 4 pi s^2 J(a, b; s) da db.
- For fixed (a, b), s -> J(a, b; s) is nonincreasing except upward jumps at s = a and s = b: J is increasing in the
  lens volume m (its m-derivatives are e^m, e^m (B - m) and e^m [(A - m)(B - m) + m] up to positive factors, all >= 0
  since m <= min(A, B)), and m is nonincreasing in s.
- So on a cell [a0, a0 + h] x [b0, b0 + h], J <= max(J(a0, b0; s_lo), J(a0, b0; a0+), J(a0, b0; b0+)), the last two
  only if the jump lies in the cell's s-range. All evaluations are at exact rational points, all case decisions on
  exact integers; cells crossing s = 0 use J <= 1.
- Truncation to [0, 2]^2 with the rigorous tail J <= sqrt(G(a) G(b)), G(t) = e^{-Vt^3}(1 + Vt^3): at most 3.9e-6.
- Result with h = 1/4000: **beta >= 0.6601682** (151 s). We state the first program's value, 0.6599094.

**Room left (float, sim/lag3.py).** The degree-2 form, where sum_{e in T} z_e >= (1/2) sum_x (two smallest z_xy),
reaches 0.6738 with u = 0.546 d2 + 0.319 d3 - 0.006. Certifying it needs the joint law of a point's whole
neighbourhood, as in the planar work of Kir and Cetin (2026).

## 3. Soundness notes

- The first programs use only single-level acb.integral calls, on integrands that are analytic on the integration
  region (branch points flagged or guarded), plus cell sums with monotonicity or convexity. The second programs use
  no integration routine at all: only closed forms, exact rational points and cell sums.
- A nested acb.integral (an integral whose integrand is another acb.integral) is not a proof: the outer level
  cannot check analyticity through the inner one. In one test it returned a wrong enclosure (0.974189855 +- 4e-10
  against a true 0.9742647).

## Files
- program1/: column_cells_arb.py (upper; usage: a N), swap_arb.py (section 1b; usage: a m edges NR NL), block4_arb.py and block5_arb.py
  (sections 1c and 1d; usage: a m edges NR NL [SYM]), pair_lower_arb.py (lower; usage: lam c NS NW SMAX), their logs, and pair_runs.log (the two largest grids of section 2).
- program2/: upper_arb.py (usage: a NX NZ), lower_arb.py (usage: K R), swap_cert.py (section 1b; usage: a m NL),
  logs, CHECK.md (a re-derivation of sections 1 and 2) and CHECK_1b.md (of section 1b); blocks/
  (tsp3_cert.c and tsp5_cert.c with their own iv.h, sections 1c and 1d, logs) and CHECK_1c.md, CHECK_1d.md.
- sim/ (float only, not part of the proof): pair_float.py, lower_float.py, lower_scheme_float.py, upper_float.py,
  upper_scheme_float.py, check_J.py, column2.py, window_mc.py, lag3.py, mc_check.py, mc_swap.py,
  swap_float_check.py, term_check.py, mc_tables.py, mc4.py, mc5.py, float5.py.

## References
- [DC2026] Z. Dong and J. Cao, New bounds for the Euclidean TSP constant, preprint (2026), arXiv:2610.02809.
- J. Beardwood, J. H. Halton and J. M. Hammersley, The shortest path through many points, Proc. Cambridge Philos.
  Soc. 55 (1959), 299-327.
- D. Bertsimas and G. van Ryzin, An asymptotic determination of the minimum spanning tree and minimum matching
  constants in geometrical probability, Oper. Res. Lett. 9 (1990), 223-231.
- S. R. Finch, Mathematical Constants, Cambridge University Press, 2003, section 8.5.
- W. Kirschenman, A lower bound beta_2 >= 0.643016 for the Beardwood-Halton-Hammersley constant (2026),
  https://github.com/willk30/optimization-certificates/tree/050834834ebc5da7ddb43a9ee3a8710278706793/c12a-lower
- A. G. Percus and O. C. Martin, Finite size and dimensional dependence in the Euclidean traveling salesman problem,
  Phys. Rev. Lett. 76 (1996), 1188-1191.
- J. M. Steele, Probability Theory and Combinatorial Optimization, SIAM, 1997.
- O. B. Kir and B. Cetin, Bounds 0.6656 <= beta <= 0.8356 for the Euclidean traveling salesman constant (2026),
  https://github.com/ozgunbaris/bhh-tsp-bounds/releases/tag/v1.2
- J. E. Yukich, Probability Theory of Classical Euclidean Optimization Problems, Lecture Notes in Math. 1675,
  Springer, 1998.
