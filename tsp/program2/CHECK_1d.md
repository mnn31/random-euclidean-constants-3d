# Independent check of NOTE.md section 1d (frozen row beta_TSP(3) <= 0.9235058, and the earlier 0.9263826)

**Update for the frozen row (the 19:01Z version of the note).**
- That version changes section 1d only in its result: 4 gap bins with edges (1/5, 3/5, 3/2), at the same a = 1.6 and
  m = 4, certified beta <= 0.9235058. The construction text is unchanged.
- My program already certified exactly this setting: **beta_TSP(3) <= 0.9233659883**, which is below 0.9235058.
- **VERDICT for the frozen row: CORRECT.**

24 Dec 2026. I checked the NOTE text and its proof summary at an earlier version of the note. On re-fetching
at the end of this check, there was still no 4-bin certified value, so I checked the 3-bin row. The check is
written from the text only; program1/block5_arb.py and the sim/ scripts were not read. 

**VERDICT: CORRECT.**
- My own program certifies **beta_TSP(3) <= 0.9262604834** at the same parameters (a = 8/5, m = 4, bin edges
  (3/10, 1), period-5 blocks). That is below the NOTE's 0.9263826.
- The same program, with the 4 bins (1/5, 3/5, 3/2) from the NOTE's float table, also gives
  **beta_TSP(3) <= 0.9233659883** (6 min). This is a new, stronger bound; it is not in the NOTE.

## 1. Logic check

- **The 1c argument goes through with 5 in place of 4.**
  - Blocks of 6 points share only their fixed end points, and the interior is permuted, so the tour is valid.
  - ord is a fixed map of tau.
  - Each block's data is independent of S_{5j+1}, and {complete} is contained in {S_{5j+1} <= L}, with cost >= 0.
  - E ceil(N/5) <= lam L/5 + 1. The incomplete block has at most 4 edges in plain order.
  - So beta <= E[block cost]/5. The cost formula with m^-12 and the 5 path edges is right.
- **Edge lengths:** edges span k = 1..4 gaps, and p0 p5 is never used. The tail remark vol(u) <= u^3/6 holds for
  4 gaps.
- **The dihedral reduction is valid as stated.**
  - Define ord on the orbit of the representative r through a fixed g, and let G be the certified bound function.
  - Then sum_{c0 in orbit} G(g^-1 tau) bounds the true cost, because the law of the block, and hence the true cost
    of each tau-class, is invariant under the symmetries of the square.
  - Exact invariance of the computed bounds is therefore not needed.
  - In my program I still made the tables exactly D4-invariant (F(dx,dy) := max(F(dx,dy), F(dy,dx))), so the orbit
    sum is an identity.
  - Test: with 4 gaps, my reduced program reproduces my unreduced CHECK_1c value: 0.9320785070 against
    0.9320784957 (same grid). The last digits differ only because of the symmetrisation and grouping.

No gaps found.

## 2. My certificate (`tsp5_cert.c`)

This is the same method as CHECK_1c (`tsp3_cert.c`), generalised to blocks of NG+1 points.
- **F upper bound:** E[sqrt W | B] <= sqrt(mu) - Var(W|B)/(2 sqrt(mu)(sqrt(Wmax) + sqrt(mu))^2) on sets B.
  - Each B is a lateral piece times a group of gap-piece boxes. Boxes with the same lower end of U, in steps of BW,
    are merged.
  - Moments add over a union, and Wmax is the largest over the group, so grouping is exact.
  - All moments are closed forms (polynomials for the triangular law, e^{-v} p_k(v) for Exp(1) pieces), in
    interval arithmetic with directed rounding.
- **The sum** runs in FE_UPWARD, with ord(tau) = the argmin of the certified sums.
  - Write path cost = K(0,a) + M(a,d) + K(d,5), where M(a,d) is the cheaper of the 2 middle orders. Then
    min over the 24 orders = min over (a,d) of these sums.
  - c0 runs over the 3 orbit representatives, weighted by orbit sizes 4, 4 and 8.

**Runs** (cert1d_runs.log, 4 threads):

| bins | NS, NU, NL, BW | certified beta <= | plain order (= f(1.6) from above) | time |
|---|---|---|---|---|
| (3/10, 1) | 8, 6, 8, 0.02 | 0.9264139387 | 0.9874664 | 7 s |
| (3/10, 1) | 16, 8, 12, 0.01 | 0.9262883302 | 0.9873579 | 21 s |
| (3/10, 1) | **32, 12, 16, 0.005** | **0.9262604834** | 0.9873348 | 2 min |
| (1/5, 3/5, 3/2) | 16, 8, 12, 0.01 | 0.9233829849 | 0.9873359 | 1 min |
| (1/5, 3/5, 3/2) | **32, 12, 16, 0.005** | **0.9233659883** | 0.9873209 | 6 min |

As a reference, f(1.6) = 0.987302263 (mpmath, mc1d.log). The plain-order column lies above it and converges to it.

## 3. Cross-check

**Monte Carlo of the same rule** (`MC=` mode, mc1d.log), with the argmin taken by brute force over all 24 orders.
This is independent of the middle-path shortcut used in the certified sum.
- For the 3-bin 8/6/8 rule: 0.926234 +- 0.000063 and 0.926056 +- 0.000063 (2 x 1e7 blocks). Both are below the
  0.9264139 certified for that rule.
- The NOTE's float rule gives 0.92618 +- 0.00014, which is consistent.

## Reproduce

    cd program2/blocks
    gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -o tsp5_cert tsp5_cert.c -lm
    OMP_NUM_THREADS=4 ./tsp5_cert 5 8 5 4 32 12 16 0.005 "3/10,1"          # 0.9262604834
    OMP_NUM_THREADS=4 ./tsp5_cert 5 8 5 4 32 12 16 0.005 "1/5,3/5,3/2"     # 0.9233659883
    MC=10000000 SEED=1 OMP_NUM_THREADS=4 ./tsp5_cert 5 8 5 4 8 6 8 0.02 "3/10,1"   # MC of the same rule
