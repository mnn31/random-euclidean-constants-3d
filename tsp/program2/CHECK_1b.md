# Independent check of NOTE.md section 1b and the second program: beta_TSP(3) <= 0.9483034 (period-3 swaps)

**VERDICT: CORRECT.** The construction and its reduction to a finite sum of table entries are valid.

**Second program: beta_TSP(3) <= 0.9481983**. The exact certified value is
0.948198241405634431...
- It uses the same construction family: a = 1.52, m = 8 cells, the same 6 gap bins, period-3 swaps.
- The first program's 0.9483034 is therefore confirmed, with room to spare.
- This saving is about 1.0e-4 larger, because these cell sums lose less (section 3).

Written from the text of NOTE.md only, without reading the first program. Programs: `swap_cert.py` (saving) and
`upper_arb.py` (f(a); the same program as in CHECK.md).

## 1. Text check

- **Valid tour.**
  - A swap replaces p0 p1 p2 p3 by p0 p2 p1 p3. It permutes only the two interior points of a block.
  - Consecutive blocks share only the fixed endpoint P_{3j+4} = P_{3(j+1)+1}, and their edge sets are disjoint:
    (3j+1, 3j+2), (3j+2, 3j+3), (3j+3, 3j+4).
  - So every column remains a Hamiltonian path with the same two ends (its lowest and highest points). The section 1
    joins and the closing edge are unchanged, so the result is a tour, whichever direction a column is traversed in.
  - Empty and incomplete blocks are untouched.
- **Saving.**
  - Block j changes the length by -G_j, with G = |p0p1| + |p2p3| - |p0p2| - |p1p3|. The middle edge p1p2 is kept.
  - The changed edge sets are disjoint, so the column saving is the sum over complete blocks of G_j 1{tau_j in A}.
- **Decisions depend only on discretised data.** tau consists of the 4 cell indices and the 3 gap bins, and A is a
  fixed set chosen in advance. So E[G 1_A] is the sum over tau in A of E[G 1_tau], a finite sum.
- **The formula for E[G 1_tau] is right.** Re-derived from independence:
  - each lateral mark is in its cell with probability m^-2, and the gaps are iid;
  - |p0p1| uses (g1 in b1), times P(b2) P(b3); |p2p3| uses b3, times P(b1) P(b2);
  - |p0p2| has height g1 + g2, with density lam^2 e^{-lam z} len(z) on {g1 in b1, g2 in b2}, times P(b3);
    |p1p3| likewise, times P(b1);
  - the lateral difference of uniforms on two cells d cells apart is triangular on [dh - h, dh + h], independently
    per axis.
- **Independence of blocks.**
  - Blocks are *not* mutually independent: adjacent blocks share an endpoint mark. The argument does not need them
    to be.
  - It uses only linearity plus the fact that block j's data (its 4 marks and gaps g_{3j+1..3j+3}) is independent of
    S_{3j+1}, which is true for the renewal construction.
- **Boundary and completeness.** The indicator swap is right:
  - |1{S + U <= L} - 1{S <= L - K}| <= 1{S <= L}1{U > K} + 1{L - K < S <= L};
  - sum_j P(S_{3j+1} <= x) = E ceil(N(x)/3), which lies in [lam x/3, lam x/3 + 1];
  - |G| <= 4(sqrt2 a' + U).
  - Hence the per-column error is O(L eps_K + K) = o(L) with K = sqrt L, and the total over L^2/a'^2 columns is
    o(L^3).
  - **Result: beta <= f(a) - E[G 1_A]/3 for every fixed A.** The selection procedure is irrelevant to validity.
- **Exact integer aggregation, as described in the text** (integer multiplicities of each table entry, times arb
  entries and bin probabilities): sound. The second program does the same independently (section 2).

**Remarks (none affects the verdict; R1 is applied in NOTE.md).**
- **R1.** The text passes from a' = L/floor(L/a) to a for the saving without comment. Add one line, either:
  - take L in a·N, so a' = a (the BHH limit exists along any sequence); or
  - note that E[G 1_A] is continuous in a' (dominated convergence; the tau-boundaries are null).
- **R2.** The phrase "independence of blocks" in any summary should read "block data independent of its start
  height"; see above.

## 2. The second program (`swap_cert.py`; a different scheme from the first)

**Scheme.**
- The first program integrates z first (H(r)), then use 2D Jensen and the triangle rule in the lateral plane on an r-grid.
- It uses full **3D tensor cell sums** with phi(v) = |v| (jointly convex):
  - **F1 lower bound (Jensen):** each product cell contributes mass(cell) × phi(centroid), with exact 1D centroids.
  - **F2 upper bound:** phi is separately convex, so on every box it is at most its multilinear interpolant. So
    E phi <= sum over nodes of phi(node) Hx Hy Hz, with exact expected hat functions.
  - **The z tail beyond 30/lam:** dropped for the lower bound; bounded by E[(r_max + z); z > 30/lam] in closed form
    for the upper bound.
- **Grids.**
  - Lateral: NL = 64 pieces per half of each triangular density, all kinks on grid lines.
  - z: pieces of width 0.01/lam below 4/lam, 0.1/lam below 12/lam, 0.5/lam up to 30/lam, with the kinks of len(z)
    on the grid.

**Rigour.**
- The 1D masses and moments are exact: lateral in rationals, z in arb at 120 bits (ball radius < 1e-25 asserted).
- The 3D sums are in doubles. Every term is a product of nonnegative factors and one sqrt (correctly rounded).
  - Error: at most gamma_1500 (about 2e-13) relative per table entry, plus at most 1e-15 absolute from rounding the
    centroids (phi is 1-Lipschitz).
  - Applied safety factors: lower × (1 - 1e-9) - 1e-15, upper × (1 + 1e-9) + 1e-15.
- A is selected in floating point from these bound tables.
- The sum over A uses exact int64 multiplicities per (bins, offsets, term) (all partial sums < 2^53), then one arb
  sum with exact bin probabilities.

**Results (a = 38/25, m = 8, 6 bins).**

| lateral NL | tuples in A | certified E[G 1_A] |
|---|---|---|
| 4 | 897,200,736 | 0.0865220 |
| 8 | 898,621,552 | 0.0866830 |
| 16 | 898,948,552 | 0.0867236 |
| 32 | 899,030,760 | 0.0867338 |
| **64** | **899,055,072** | **0.0867363510** |

- The table runs over 3,623,878,656 tuples. The first program: 896,204,760 in A, with E[G 1_A] >= 0.0864214.
- The saving per point is therefore **>= 0.0289121170138**.
- **f(1.52) <= 0.9771103584** (`upper_arb.py 38/25 800 6000`, `upper_a152.log`); the first program gives 0.9771104960.
- **beta <= 0.9771103584194576 - 0.0289121170138232 = 0.9481982414 < 0.9481983.**

**Checks on this program.**
- **Deterministic quadrature** (scipy, tolerance 1e-11) of 6 entries (F1 and F2, several offsets and bins). In every
  case lo < quad < up, with gaps around 1e-7 (for example F1 (0,0), bin 5: 0.201222592 < 0.201222704 < 0.201222928).
- **Monte Carlo of the four terms of G on this A** (6e7 blocks). Each term agrees with the tables within 1.2σ:
  - |p0p1|: 0.248140 against 0.248144 ± 0.000064.
  - The all-tuples total of |p0p1| reproduces f(1.52) = 0.97711.
- **Monte Carlo of E[G 1_A] itself** (4e8 blocks in total): 0.086717 ± 0.000012. The midpoint-table value for the
  same A is 0.0867372.
  - That is 1.7σ, within noise; G is a difference of strongly correlated terms.
  - The term-level and quadrature checks above are the sharper tests, and both pass.

## 3. Why the first program's certified saving is lower (likely, from the text)

- For the same rule family, the true E[G 1_A] is about 0.08674. The first program's certified value is 0.0864214, a loss
  of about 3e-4, while this one loses about 1e-6.
- The first program's F1 lower bound takes phi(xbar_K) >= H(r_k) at **the r-grid point below |xbar_K|**. The grid has 1601 points
  on [0, 2.15], a step of 1.3e-3.
- That is a first-order loss, roughly H' × step/2 times the mass. It matches the size of the gap, and its own
  Monte Carlo checks: those certificates sit about 0.9 % below the truth at m = 4 and 5.
- That bound is still valid; it is just looser.
- Options: monotone interpolation of H, a finer r-grid, or tensor cells as here. Any of these would bring the first
  program to about 0.94820.

## Files
- `swap_cert.py`: certificate. Usage: `python3 swap_cert.py 38/25 8 64`. Log: `swap_cert_m8.log`.
- `upper_arb.py`: f(a). Log: `upper_a152.log`.
- `mc_swap.py`, `term_check.py`, `mc_tables.py`, `swap_float_check.py`: Monte Carlo and diagnostic checks.
- `swap_tables_m8_NL*.npz`: the bound tables (written by swap_cert.py when run; not shipped).
