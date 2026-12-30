# Second program for the 113b lower bound (3D minimum matching)

29 December 2026. Computer-assisted, not peer reviewed.

Written from `SPEC.md` (in this folder) alone, without the first program. The statement to certify, with a = 3/4, b0 = 8/25:

    beta >= (E r / 2) (1 + I1 - I2 + I3 + J).

**Result of level A: beta >= 0.2963137** (section 7). The page has 0.2945778054, the best public claim when it was run was 0.2950595577.

## 1. Files

| file | what |
|---|---|
| `cert2.c` | the program (all terms, the test values, the self check, the final sum) |
| `iv.h`, `ivexp.h`, `ball3.h` | interval arithmetic, exp(-x), volumes of two and three balls: unchanged copies of the files of our work on the constant 12b, sha256 d34e66c5..., c51b7982..., 6d0a7e44... |
| `run_cert2.sh` | runs the parts of one term that are not yet in its result file |
| `run_all_A.sh` | level A: all terms in a row, then the sum |
| `run/` | part lines (one line for each part) and the sums |
| `spec_values.py` | float check of the test values of SPEC.md (Monte Carlo volumes) |
| `GEOMETRY.md` | the closed forms of ball3.h and the derivatives (D2), with proofs |

Compile: `gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -o cert2 cert2.c -lm`

## 2. Arithmetic

- Rounding mode downward for the whole run; an upper end is computed as -((-a) op b). Every sum that is a lower
  bound is added downward, every sum that is an upper bound upward.
- pi: two neighbouring doubles (iv.h). atan: three halvings and a series with its remainder (iv.h). exp(-x):
  scaling and a series with its remainder (ivexp.h).
- Cube root of a double y: the library value is only a first guess; the lower end c is accepted when
  c * c * c (rounded up) <= y, the upper end when c * c * c (rounded down) >= y; otherwise it is moved and
  tested again. So no library function is trusted.
- y^(-4/3), y^(-7/3), y^(-10/3) = 1 / (y^n cbrt y), n = 1, 2, 3, from the two ends of the cube root.
- Gamma(4/3) from below: Gamma(s) >= gamma(s, X) = X^s e^(-X) sum_{n >= 0} X^n / (s (s+1) ... (s+n)) with
  X = 40, s = 4/3; all terms are positive, so the first 400 terms give a lower bound. E r = Gamma(4/3) K^(-1/3).
  The program prints E r / 2 >= 0.276980139181 (SPEC: 0.276980139183).
- b0 = 8/25 is not a double: it is the interval 8/25. The x cells are [j h, (j+1) h] with h a power of 1/2; the
  last cell ends at the lower end of 8/25 for lower bounds and at the upper end for the upper bound.

## 3. Geometry that is used

Three balls with radii r_i and sides d_ij (the distances of the centres). R_ij is the radius of the circle
where the spheres i and j meet, F_ij the flat face between the power cells of i and j inside the common part
(as in ball3.h). From GEOMETRY.md (sections 9.5 and 9.6, proved there):

    (D2)   d(union)/d(d_ij) = pi R_ij^2 - |F_ij| >= 0,      d(common part of three)/d(d_ij) = -|F_ij| <= 0,
           d(lens of i and j)/d(d_ij) = -pi R_ij^2,         at fixed radii and fixed other sides.

**(G1) Union.** The volume of the union of three balls does not fall when radii grow (set inclusion) or sides
grow ((D2); the triples of sides of triangles form a convex set, so one can go from the smaller sides to the
larger ones along a segment; flat triangles by continuity).

**(G2) A n B minus C.** P = |A n B minus C| = lens(A, B) - |A n B n C|. It does not fall when r_A or r_B grows or
r_C falls (set inclusion), when d_AB falls ((D2): the derivative is -pi R_AB^2 + |F_AB| <= 0, because the face is
a part of the disc), or when d_AC or d_BC grows ((D2): the derivative is |F_AC| >= 0, |F_BC| >= 0).

**(G3) Simple ones.** |B(z, c) minus B(0, 1)| grows with c and with |z|. |B(e_1, b) minus B(0, s)| grows with
b and falls with s. Bt(b) = b^3 (8 + 3b)/16 grows with b. b(x) falls with x; c(x, s) falls with x, grows with s.

Every volume in the program is evaluated at ONE corner (exact doubles), where ball3.h gives an enclosure of a
few units of rounding; (G1) to (G3) say which corner bounds the cell.

## 4. The terms

**I1 (from below).** The integrand 1 - (1 + Bt(b(x)))^(-4/3) falls in x: value at the right end of each of
1024 pieces of every x cell.

**I2 (from above) = I2(Vcut = 0) - C2.**
- I2(Vcut = 0), from above, cells in (x, s), the u integral is exact: (Ucap + 1). At from below at the corner
  (c smallest, s smallest), Bt from above at the left end of x, Ucap from above by interval evaluation, s^2 at
  the right end. All cells that meet the domain 1 <= s < m(x) are taken whole.
- C2 = integral of 2 s^2 (g(Y - Vcut) - g(Y)), Y = 1 + At + Bt, g(y) = y^(-7/3), from below. g is convex and
  falling, so g(y - v) - g(y) grows with v and falls with y: Y from above, Vcut from below by (G2) at the corner
  radii (b smallest, c smallest, 1), sides (|z - e_1| largest, 1, s smallest). Only cells inside the domain:
  s_1 <= 1 + 4 x_a, u <= Ucap for the whole cell.

**I3' (from below).** Outer box: x in [x0, x1], s_q in [q0, q1], s_z in [z0, z1], with s cells of width
h_s = 4 h_x / R on [1, 1 + 4 x0] (so s < m(x) on the whole box); boxes with the same s cell for q and z count
half (s_q <= s_z). Inner cells: u_q in N_u cells on [-1, Ucap_q], u_z likewise, where Ucap_q is a lower bound of
Ucap over the box (x = x0, s in 8 pieces); v = cos(phi) in N_v cells with the weights asin(v') - asin(v) from
below. For the box:
- the union from above as a table in D = |q - z|^2: radii (q1, c_q largest, c_z largest), sides (q1, z1, D)
  by (G1); the table entry for the cell is the first D that is at least the largest |q - z|^2 of the cell;
- the rest of D from below: b_lo^3 - lens(b_lo, q1; 1)/K by (G3);
- P_q from above by (G2): radii (b largest, c_q largest, q0), sides (|q - e_1| smallest, 1, q1); |q - e_1| is at
  least c_q on the domain, which makes the corner a real triangle; P_z likewise with sides (|z - e_1| smallest,
  1, z1);
- a cell is used only if |q - z|^2 >= c_z^2 on the whole cell (lower bound of |q - z|^2 against the largest c_z);
- the integrand F(U, V) = (1 + U)^(-10/3) - (1 + U + V)^(-10/3) falls in U and grows in V; s_q^2 s_z^2 at the
  lower ends.
Cells that are not inside the domain are left out (the integrand is >= 0).

**J (from below).** Cells in (sigma, u, tau); sigma in [1, 5] and tau in [0, 3] (the rest is left out), steps
finer near sigma = 1 and tau = 0; u in N_u cells on [-1, 1/(2 sigma_1)]. V3 from above by (G1): radii
rho_x, rho_z at (sigma_1, tau_1) (they do not fall in sigma and tau), sides (1, sigma_1, largest |z - e_1|).
Integrand 4 sigma_0^2 V3^(-7/3).

**The sum.** I2 must have every x cell (it is an upper bound; the program refuses to add otherwise); the other
terms may have gaps. Final line: (E r / 2)_lo * (1 + I1 - I2 + C2 + I3 + J), all rounded in the safe
direction. As SPEC.md allows, the bracket of one x cell, I1_j - I2_j + C2_j + I3_j, is replaced by 0 if it is
negative (all terms on the same x cells); the program prints both and uses the larger.

## 5. Checks built in

- `./cert2 test`: the test values of SPEC.md section 7 as enclosures. All agree with SPEC.md (its volumes come
  from a grid and its last digits are not safe): U = 3.57161 (SPEC 3.57207), P_q = 0.012836, P_z = 0.015037,
  Vcut = 0.002832, V3 = 12.7188 (SPEC 12.7207), integrands 0.164345, 0.005074, 0.004203, 0.016551.
- `./cert2 chk N <mode ...>`: in every N-th cell the true integrand is computed in floating point at a random
  point of the cell and compared with the bound of the cell; also that the point is in the domain. Runs so far:
  I3' 142017 points, I2 27165, C2 38184, J 7360: 0 violations, 0 points outside the domain.
- ball3.h counts enclosures of one number that do not meet; the count is printed in every part line and must be 0.
- `./cert2 mc N SEED [XA XB]`: a floating point Monte Carlo value of I3' (no certificate) to see the loss.

## 6. Loss of the box rule (measured)

The rule is first order in the outer box. On the slice 0.25 < x < 0.2578 (Monte Carlo value of I3': 0.000240):

| h_x | h_s | N_u | N_v | certified part of the Monte Carlo value | time for the slice |
|---|---|---|---|---|---|
| 2^-7 | 2^-5 | 16 | 16 | 55% | 0.5 s |
| 2^-7 | 2^-7 | 16 | 16 | 75% | 7 s |
| 2^-7 | 2^-7 | 32 | 32 | 80% | 33 s |
| 2^-7 | 2^-8 | 32 | 32 | 84% | 65 s |
| 2^-9 | 2^-7 | 32 | 32 | 84% | 66 s |

Halving h_s gives about 4 points, halving h_x about 2.7, doubling N_u about 2, doubling N_v about 0.7. Level A
(h_x = 2^-8, h_s = 2^-8, 32, 32) was expected to reach about 86% in about 50 minutes of one processor.
A rule of second order in the outer box (value at the middle and bounds of the derivatives) would do much
better and is the natural next step if the last 0.0002 matter.

## 7. Results

### Level A (29 December 2026, 21:47 to 22:06 UTC, 4 processors; 70 minutes of one processor in all)

    ./run_cert2.sh i1 8 1024        ./run_cert2.sh i2 8 128 14 0      ./run_cert2.sh c2 8 8 10 128
    ./run_cert2.sh i3 8 4 32 32 64  ./run_cert2.sh jj 9 12 16
    ./cert2 sum run/I1_k8_nsub1024.txt run/I2_k8_sx128_ks14_nu0.txt run/C2_k8_sx8_ks10_nu128.txt run/I3_k8_r4_nu32_nv32_M64.txt run/J_ks9_kt12_nu16.txt

| term | certified | direction | float value (SPEC.md or own Monte Carlo) | parts | time of one processor |
|---|---|---|---|---|---|
| E r / 2 | 0.276980139181 | below | 0.276980139183 | | |
| I1 | 0.0992596874 | below | 0.0992603887 | 82 | under 1 s |
| I2 with Vcut = 0 | 0.0394763812 | above | 0.0394573349 | 82 | 10 s |
| C2 (gain of Vcut) | 0.0011050948 | below | 0.0011508 (midpoint rule, two grids) | 82 | 1012 s |
| I3' (star) | 0.0050243617 | below | 0.005859 +- 0.000014 | 82 | 2789 s |
| J (blossoms) | 0.0038886970 | below | about 0.00394 | 1024 | 400 s |

    1 + I1 - (I2 - C2) + I3 + J >= 1.069801459752
    beta >= 0.2963137571        (hex 0x1.2f6cdfa26eccdp-2)

In beta units: first moment 0.2938450 (float 0.29386), star 0.0013916 (float 0.001622), blossoms 0.0010770
(float 0.00110). No layer is negative, so the cut at 0 changes nothing. The count of inconsistent enclosures is
0 in every part line. The output is in `run/SUM_A.txt`.

Where the 0.00027 between this and the float sum 0.29658 go: star 0.00023 (first order box rule, section 6),
first moment 0.00002 (mostly C2), blossoms 0.00002. Float values: the gain of Vcut is 0.0011508 by the midpoint rule on two grids; J on sigma < 5,
tau < 3 is 0.003959.
