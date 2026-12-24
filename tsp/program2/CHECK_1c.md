# Independent check of NOTE.md section 1c (beta_TSP(3) <= 0.9320836, period-4 blocks)

24 Dec 2026. Written from the NOTE text only: program1/block4_arb.py and sim/mc4.py were not read.


**VERDICT: CORRECT.**
- The construction gives a valid tour, and the bound beta <= E[block cost]/4 is proved correctly.
- My own program, using different numerics (no integrals at all), certifies
  **beta_TSP(3) <= 0.9320088991** at the same parameters: a = 155/100, m = 5, bin edges (3/20, 2/5, 4/5, 8/5).
- That is below the NOTE's 0.9320836.

## 1. Logic check

1. **Valid tour.**
   - Blocks B_j = (P_{4j+1}, ..., P_{4j+5}) overlap only in their end points P_{4j+5} = P_{4(j+1)+1}, which are never
     moved. Each complete block is replaced by p0, a permutation of (p1, p2, p3), p4. The incomplete last block keeps
     z order.
   - So the column is still a Hamiltonian path from its lowest to its highest point. The serpentine joins and the
     closing edge of section 1 are unchanged, and the result is a tour.
2. **Decisions use only discretised data.**
   - ord is a fixed map of tau = (cells of p0..p4, bins of u1..u4). It is chosen once, before any points are drawn,
     from the tables alone.
   - The only other decision is whether a block is complete, which is not part of the cost formula: cost >= 0 and
     {complete} is contained in {S_{4j+1} <= L}.
3. **Cost accounting.**
   - With renewal generation from the column bottom, the block data (5 marks, 4 gaps) is independent of S_{4j+1}.
   - So E[cost_j 1{complete}] <= E[cost] P(S_{4j+1} <= L), and sum_j P(S_{4j+1} <= L) = E[ceil(N/4)] <= lam L/4 + 1,
     where N ~ Poisson(lam L) is the column count.
   - The incomplete block has at most 3 edges, each at most sqrt2 a' + (one height difference), so it costs O(1).
   - Summed over the L^2/a'^2 columns, and with the O(L^2) joins, this gives beta <= E[block cost]/4. The limit
     a' -> a is harmless: for fixed ord and m the block cost is continuous in a'.
4. **The cost formula.**
   - E[block cost] = m^-10 sum_tau sum_{edges (i,j)} F(offset; b_{i+1..j}) prod_{k not in (i,j]} P(b_k) is the
     expectation over iid uniform cells (probability 1/m^2 each) and independent gap bins.
   - Here F = E[|p_j - p_i| 1{bins} | cells]. The lateral difference per axis is h*offset + (U - U'), which is
     triangular, and the height difference is (u_{i+1} + ... + u_j)/lam. I agree with all of this.

No gaps found.

## 2. My certificate (`tsp3_cert.c`, C, interval arithmetic with directed rounding)

Different numerics from the NOTE, which uses acb.integral for H and convex interpolation on triangles.

**F upper bound by second-order concavity on boxes.**
- Cut the space of (s, t, u_{i+1}, .., u_j) into product boxes B:
  - the lateral law is cut into NS pieces per axis, aligned with its kinks;
  - each finite bin is cut into NU pieces;
  - the last bin is cut into NL pieces on [8/5, 8/5 + 6], plus [8/5 + 6, inf).
- With W = s^2 + t^2 + (U/lam)^2, mu = E[W|B], V = Var(W|B) and Wmax = sup_B W, the identity
  sqrt W - sqrt mu = (W - mu)/(2 sqrt mu) - (W - mu)^2/(2 sqrt mu (sqrt W + sqrt mu)^2) gives

      E[sqrt W 1_B] <= P(B) [ sqrt(mu) - V / (2 sqrt(mu) (sqrt(Wmax) + sqrt(mu))^2) ].

  - The unbounded box uses plain Jensen, sqrt(P E[W 1_B]).
  - The loss is third order in the box size.
- **Closed-form moments, no integrals:**
  - Triangular pieces: polynomial integrals of s^0, s^2, s^4 at exact dyadic ends.
  - Exp(1) pieces: int_{v0}^{v1} u^k e^{-u} du = e^{-v0} p_k(v0) - e^{-v1} p_k(v1), k <= 4.
  - Moments of U = sum u_i by binomial convolution. E[W], E[W^2] then follow from the independence of s, t and the u's.
- exp(-x) is computed by halving, a Taylor series with remainder, and squaring. Interval arithmetic uses
  FE_DOWNWARD plus negation (blocks/iv.h). iv_fail = 0 in every run.

**The rule and the sum.**
- ord(tau) is the order with the smallest certified upper bound. Any fixed map is valid, and this one is
  determined by the tables.
- The full sum over all 6.1e9 tuples runs in FE_UPWARD mode. All terms are >= 0, so every sum and product is an
  upper bound, and the minimum of upper bounds bounds the chosen order.
- Middle edges are shared across orders, so each tuple costs 6 additions.

**Runs** (a = 155/100, m = 5, edges 3/20, 2/5, 4/5, 8/5; 4 threads; cert_runs.log, cert_small.log):

| NS, NU, NL | certified beta <= | plain z-order (sanity, = f(a) from above) | time |
|---|---|---|---|
| 8, 6, 8 | 0.9320784957 | 0.9802302 | 18 s |
| 16, 8, 12 | 0.9320214479 | 0.9801765 | 64 s |
| **32, 12, 16** | **0.9320088991** | 0.9801650 | 11 min |

- The plain-order column converges down towards f(1.55), against the NOTE's f(1.55) <= 0.98015.
- At a = 1.5, f = 0.975661 (mpmath), and my plain order gives 0.975740 at 16/8/12.

## 3. Cross-checks

- **Same rule by Monte Carlo** (`MC=` mode, 2 x 1e7 blocks, mc.log): for the 8/6/8 rule I get
  0.931930 +- 0.00007 and 0.931961 +- 0.00007. The certificate for that rule is 0.9320785, above both, as it
  should be.
- **The NOTE's small case** a = 1.5, m = 3, edges (3/10, 1):
  - NOTE: certified 0.9407198, Monte Carlo of their rule 0.940100 +- 0.000051.
  - Mine: certified 0.9402395, Monte Carlo of my rule 0.940134 +- 0.000072.
  - Consistent.

## Reproduce

    cd program2/blocks
    gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -o tsp3_cert tsp3_cert.c -lm
    OMP_NUM_THREADS=4 ./tsp3_cert 155 100 5 32 12 16 "3/20,2/5,4/5,8/5"     # 0.9320088991, 11 min
    MC=10000000 SEED=1 OMP_NUM_THREADS=4 ./tsp3_cert 155 100 5 8 6 8 "3/20,2/5,4/5,8/5"   # MC of the same rule
