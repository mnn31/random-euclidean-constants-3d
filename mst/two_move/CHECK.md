# Independent check of the two-move gain (NOTE.md section 4b)

24 Dec 2026. Written from the note text only: two_move.c and two_move_rel.c were not read.

## Verdict

**The claim holds.** With the same bound on |P2| (the union bound), my own program certifies a larger gain than
the NOTE's:

| program | bound on \|P2\| | certified gain | beta_3 <= |
|---|---|---|---|
| NOTE (two_move_rel.c, 192 grid) | union | 0.0044040 | 0.6677120 |
| this check, 128 / 64 / depth 2 | union | **0.0048594** | 0.6672566 |
| this check, 128 / 64 / depth 2 | union + P(q) (section 3) | **0.0058217** | 0.6662943 |
| this check, 128 / 128 / depth 2 | union + P(q) | **0.0060784** | **0.6660376** |

- No disagreement with the NOTE's sections 1 and 3: the formula, the disjointness and the monotonicity claims all
  check out (section 1 below).
- One small point on the float values: my union-bound ceiling is 0.00569 +- 0.00004, against the NOTE's 0.00583
  (the NOTE gives no error bar). The exact-|P2| value agrees: 0.00785 +- 0.00005 here, 0.00802 +- 0.00027 there.
- **A free improvement:** |P2| = cap - I0 - |B(q2) n P(q)|, and |B(q2) n P(q)| <= min(|P(q)|, Iq). Replacing Iq by
  this min costs nothing (|P(q)| is already tabulated) and raises the float ceiling from 0.00569 to 0.00664. The
  certified gain rises by 20% at the same grid.

## 1. Check of the formula (NOTE section 1)

- **The event:** H empty, the one-move search fails, and the second move succeeds.
  - In Mecke form this is: q in R; R_{<xq}, P(q) and S(q)_{<x2} empty; q2 in S(q); P2 nonempty.
  - The five regions are pairwise disjoint. P2 avoids B(0,1) and B(q,1), so it avoids H, R and P(q); P2 and P(q)
    lie in {p1 < 0}, while S(q) lies in {p1 >= 0} and outside B(0,1).
  - So the probability factorises as e^{-t(2pi/3 + V + |P| + |S_<|)} (1 - e^{-t|P2|}), with the factor t^2 from
    the two Mecke steps.
- **The r-integral:** with t = r^3, int_0^{5/2} e^{-tc} t^2 (1 - e^{-tL}) dr = G(c) - G(c+L), where
  G(c) = int_0^{5/2} r^6 e^{-c r^3} dr. This is decreasing in c and increasing in L, since G' < 0 and G' is
  increasing.
- **Success means v is not leftmost:** v - q - q2 - w is a path with steps <= 1, and w1 < 0.
- **The bound:** subtracting the gain from U(r) is valid, since the bound C argument only needs the failure
  probability.

## 2. The program (`check/tm_cert.c`, about 170 lines of C)

This uses a different discretisation from the NOTE's.
- **Coordinates:** q = (xq, rho_q, 0), with dq = 2 pi rho drho dx. q2 = (x2, y2, z2) is in absolute Cartesian
  coordinates, with z2 >= 0 doubled. The NOTE instead uses relative coordinates u = q2 - q.
- **Domain cells:**
  - q-cells that cross the sphere |q| = 1 are kept. Each is weighted by a rigorous lower bound of its 2 pi rho
    measure inside R (16 x-strips).
  - A q2-cell is used only if, for every (q, q2) in the pair of cells, |q2| > 1 and |q2 - q| <= 1.
  - Undecided q2-cells are split into 8, up to depth 2. The rest are dropped.
- **Slices:** every volume is a sum over slices of width 1/128 on a fixed grid s = k/128. Slice radii are bounded at
  the slice end with the larger (or smaller) radius.
  - All disc-lens areas come from one interval table lens(rad(a/128), rad(b/128), j/256), with interval acos.
    No case of the containment test was ambiguous.
  - The bounds:
    - |P(q)| <= sum pi a_max^2 - lens(a_max, b_min, rho_max);
    - |S(q)_{<x2}| <= the same sum over [0, x2_hi], with a_max over the q-cell;
    - I0 and Iq <= sums of lens(a_max, b_max, d_min).
  - The monotone directions are those stated in the NOTE, which I checked: lens is increasing in both radii and
    decreasing in the distance.
- **G:** computed at the nodes j/4096 from the series

      G(c) = (2.5^7/3) e^{-Uc} sum_k (Uc)^k / prod_{i<=k} (7/3 + i),   U = 125/8,

  with a geometric tail bound. The program uses G_lo at the node >= c and G_hi at the node <= c + L. Checked
  against mpmath quadrature to 10 digits.
- **Rounding:** interval arithmetic with FE_DOWNWARD plus negation (check/iv.h). exp comes from
  halving, a Taylor series with remainder, and squaring. iv_fail is collected from all parallel regions and is 0.
- **The bound on |P2|:**
  - MODE 0 (as in the NOTE): cap(x2_hi) - I0 - Iq.
  - MODE 1: cap(x2_hi) - I0 - min(|P(q)|_up, Iq).
- Every table was compared with mpmath values (`check/chk.log`, from `tm_cert 8 8 0 1 dbg` and `chk_tables.py`): all upper bounds lie above the exact values,
  by 1 to 3%.

## 3. Why MODE 1 is valid

P2 = B(q2) n {p1 < 0} \ (B(0,1) u B(q,1)), so

    |P2| = cap(x2) - |B(q2) n B(0,1) n {p1<0}| - |B(q2) n (B(q,1) n {p1<0} \ B(0,1))| = cap - I0 - |B(q2) n P(q)|,

because P(q) = B(q,1) n {p1 < 0} \ B(0,1), as H = B(0,1) n {p1 < 0}. The last term is at most |P(q)| and at most
Iq. The weight e^{-t|P(q)|} favours small |P(q)|, which is exactly where the union bound loses most.

## 4. Float values (`tm_float.c`, 4 x 40000 samples, `float.log`)

| \|P2\| used | gain |
|---|---|
| exact (3-ball slices) | 0.007845 |
| union (NOTE's certificate) | 0.005688 |
| min(\|P(q)\|, Iq) (MODE 1) | 0.006636 |
| per-slice min (not implemented in the certificate) | 0.006825 |

Each value has a standard error of about 0.00005 (0.0001 per seed).

## 5. Reproduce

    cd mst/two_move/check
    gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -o tm_cert tm_cert.c -lm
    OMP_NUM_THREADS=4 ./tm_cert 128 64 2 0     # 0.0048593773, 4 min
    OMP_NUM_THREADS=4 ./tm_cert 128 64 2 1     # 0.0058216629, 4 min
    OMP_NUM_THREADS=4 ./tm_cert 128 128 2 1    # 0.0060783864, 20 min
    gcc -O2 -o tm_float tm_float.c -lm && ./tm_float 40000 1
