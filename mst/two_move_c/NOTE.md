# beta_MST(3) <= 0.6659218: a sharper bound on |P2| in the two-move certificate

Manan Gupta, 25 December 2026. Status: computer-assisted, not peer reviewed. The value is certified by two
separately written programs (sections 6 to 8); we state the weaker of the two.

**Statement.** In the two-move bound (U') of section 4b of ../NOTE.md,

    beta_3 <= 0.6721159872 - Gain,

the certified gain rises from 0.0047456897 to **Gain >= 0.0061942472**, so

    beta_MST(3) <= 0.6659218      (before: 0.6673703).

**What changed against the published two-move certificate.** Only the lower bound of one volume, L = |P2|.
- The search, the formula for the gain, the cells, the bound on c, the G table and the interval arithmetic are
  those of section 4b of ../NOTE.md. Nothing in sections 1 to 4b changes.
- Section 4b used the union bound |P2| >= cap - I0 - Iq. It counts the part of B(q2) that lies in both B(0) and
  B(q) twice.
- Here that part, the triple overlap T3, is bounded from below and given back (Lemma 1), and the result is capped
  by |P(q)|. Lemmas 2 and 3 give a lower bound of T3 that holds on a whole box of parameters.

## 0. Setting (section 4b of ../NOTE.md; nothing here changes it)

Threshold 1, intensity t = r^3, v = origin. Points are p = (p1, p'), with p' in R^2. B(c) is the closed unit ball
about c. Write
- H = B(0) n {p1 < 0};  R = B(0) n {p1 >= 0};
- q in R, with x_q = q1 in [0,1] and rho_q = |q'|. By rotation about the p1-axis, q = (x_q, rho_q, 0);
- P(q) = B(q) n {p1 < 0} \ B(0);
- S(q) = B(q) n {p1 >= 0} \ B(0);  q2 = (x2, y2, z2) in S(q), with 0 <= x2 < 1; by the reflection z -> -z we may
  take z2 >= 0 and double;
- P2 = B(q2) n {p1 < 0} \ (B(0) u B(q)).

The gain is

    Gain = int_R dq int_{S(q)} dq2 [G(c) - G(c + L)],   G(c) = int_0^{5/2} r^6 e^{-c r^3} dr,
    c = 2pi/3 + V(x_q) + |P(q)| + |S(q)_{<x2}|,   L = |P2|.

G(c) - G(c + L) is decreasing in c and increasing in L. So a valid certificate may use any upper bound of c and
any lower bound of L, cell by cell, and may drop cells.

## 1. Lemma 1 (exact decomposition of |P2|)

Let
- cap(x2) = |B(q2) n {p1 < 0}| = pi h^2 (3 - h)/3, with h = 1 - x2;
- I0 = |B(q2) n B(0) n {p1 < 0}|;
- Iq = |B(q2) n B(q) n {p1 < 0}|;
- T3 = |B(q2) n B(q) n B(0) n {p1 < 0}|   (the triple overlap).

Then **|P2| = cap - I0 - Iq + T3**, and **0 <= Iq - T3 = |B(q2) n P(q)| <= |P(q)|**.

Proof. Inside W = B(q2) n {p1 < 0}, inclusion-exclusion for the two sets B(0) and B(q) gives
|W n (B(0) u B(q))| = I0 + Iq - T3, and |P2| = |W| - |W n (B(0) u B(q))|. Also
B(q2) n P(q) = (B(q2) n B(q) n {p1 < 0}) \ B(0), whose volume is Iq - T3. QED.

Consequences, from weakest to strongest (U denotes an upper bound, T_lo any lower bound of T3):

    (union)  |P2| >= cap - I0_U - Iq_U                         (uses T3 >= 0; section 4b of ../NOTE.md)
    (min)    |P2| >= cap - I0_U - min(P_U, Iq_U)               (uses Iq - T3 <= |P(q)|)
    (C)      |P2| >= cap - I0_U - min(P_U, Iq_U - T_lo)        (uses T3 >= T_lo; this note)

In (C), Iq_U - T_lo >= Iq - T3 >= 0 always, because Iq_U >= Iq and T_lo <= T3. Both programs count a negative
value of Iq_U - T_lo as an error and do not clamp it. It never occurred.

## 2. Slices

For s in (-1, 0) the slice {p1 = s} meets the three balls in the discs (in the p'-plane, coordinates (y, z)):

    D0(s) = disc about (0, 0)       of radius b(s)  = sqrt(1 - s^2),
    Dq(s) = disc about (rho_q, 0)   of radius aq(s) = sqrt(1 - (s - x_q)^2)   (empty if |s - x_q| >= 1),
    D2(s) = disc about (y2, z2)     of radius a(s)  = sqrt(1 - (s - x2)^2)    (empty if |s - x2| >= 1).

So T3 = int_{-1}^{0} area(D2(s) n Dq(s) n D0(s)) ds. Since s < 0 <= x_q and s < 0 <= x2, all three radii are
increasing in s on (-1, 0), and aq, a are decreasing in x_q, x2. (This uses x_q >= 0 and x2 >= 0. Both programs
integrate only over cells on which 0 <= x2 < 1, as section 4b of ../NOTE.md requires.)

## 3. Lemma 2 (a lower bound of T3 on a box of parameters)

Fix a box of parameters

    x_q in [xa, xb],  rho_q in [ra, rb],  0 <= x2 <= x2b,  (y2, z2) in [ya, yb] x [za, zb],

and a slice interval s in [s0, s1], with -1 <= s0 < s1 <= 0. Let (rm, 0) and (yc, zc) be any two chosen points
(in practice the midpoint of [ra, rb] and the centre of the rectangle), and let

    eq >= max(rm - ra, rb - rm),
    e2 >= the largest distance from (yc, zc) to a corner of the rectangle,
    b'  = sqrt(1 - s0^2),
    aq' = sqrt(1 - (s0 - xb)^2) - eq      (if |s0 - xb| >= 1 or aq' <= 0: the slice contributes 0),
    a'  = sqrt(1 - (s0 - x2b)^2) - e2     (if |s0 - x2b| >= 1 or a' <= 0: the slice contributes 0).

Then for every parameter point in the box and every s in [s0, s1],

    D0(s) n Dq(s) n D2(s)  contains  E := D((0,0), b') n D((rm,0), aq') n D((yc,zc), a').

Hence **T3 >= sum over slices of (s1 - s0) * area(E)**, for any partition of a subset of [-1, 0] into slices,
uniformly on the box.

Proof.
- b(s) >= b(s0) = b', because b is increasing on [-1, 0].
- |s - x_q| = x_q - s <= xb - s0, so aq(s) >= sqrt(1 - (s0 - xb)^2). The centre (rho_q, 0) is within eq of (rm, 0),
  so by the triangle inequality D((rho_q, 0), aq(s)) contains D((rm, 0), aq(s) - eq), which contains D((rm, 0), aq').
- In the same way |s - x2| = x2 - s <= x2b - s0, and (y2, z2) is within e2 of (yc, zc), so D2(s) contains
  D((yc, zc), a').
- The intersection of supersets contains the intersection. QED.

A program computes rm, yc, zc in floating point; eq and e2 must then be computed, rounded up, from the points
actually used, as in the statement above.

## 4. Lemma 3 (a lower Riemann sum for the area of an intersection of discs)

Let E be the intersection of n discs D(c_i, r_i), c_i = (cy_i, cz_i), and let [Y, Y + w] be a strip in y. Put
d_i = max(|Y - cy_i|, |Y + w - cy_i|). If d_i < r_i for all i, put w_i = sqrt(r_i^2 - d_i^2),
lo = max_i (cz_i - w_i) and hi = min_i (cz_i + w_i). Then

    area(E n {Y <= y <= Y + w}) >= w * max(0, hi - lo).

If some d_i >= r_i, use the bound 0 for that strip. Summing over disjoint strips gives a lower bound of area(E).

Proof. For y in the strip, |y - cy_i| <= d_i, so the line {y} meets D(c_i, r_i) in an interval that contains
[cz_i - w_i, cz_i + w_i]. The intersection of these n intervals contains [lo, hi] when lo <= hi. Integrate over y.
QED.

With rounding: d_i rounded up, each w_i rounded down, lo rounded up, hi rounded down, the products and sums rounded
down. Radii may be replaced by smaller numbers at any point (a smaller disc is contained in the larger one).

## 5. The bound used by the programs

For a pair (q-box, q2-box) as in section 3, with slices s in [-(k+1)/M, -k/M], k = 0, 1, ..., and strips of
width w = 1/NY:

    T_lo(q-box, q2-box) = sum_k (1/M) * sum_strips w * max(0, hi - lo)      (Lemmas 2 and 3),

and every pair (q, q2) of the box satisfies T3 >= T_lo. Then (C) of section 1 gives L.

- The boxes used for T_lo may be coarser than the integration cells: a cell that lies inside a box inherits the
  box's T_lo.
- Slice k is used only while (k+1)/M + xb < 1 and (k+1)/M + x2b < 1; later slices contribute 0.
- P_U, I0_U, Iq_U are the tables the programs already had. Only T_lo is new.
- One rounding mode: downward, with upper ends by negation (iv.h).

## 6. First program (program1/two_move_relC.c)

This is two_move_rel.c of ../two_move/ with bound (C) added; the new part was written from sections 1 to 5 only.
- Coordinates as before: q = (x_q, rho_q), q2 = q + u with u = (u_x, u_rho, psi).
- T_lo is a table on boxes of (x_q, rho_q, u_x, u_rho, psi), each TF fine cells per side. For a box: xb is the
  largest x_q, x2b the largest x_q + u_x (rounded up), and the rectangle is the interval hull of
  y2 = rho_q + u_rho cos psi and z2 = u_rho sin psi, with sin psi taken as sqrt(1 - cos^2 psi) on [0, pi].
- A box in which no fine cell can be kept (no cell inside R, x2 <= 0 or x2 >= 1 on all of it, or |u| > 1 on all of
  it) gets T_lo = 0 without computation. Fine cells with x2 < 0 somewhere are dropped, as before.
- The table is stored in single precision, rounded down.
- The program prints three sums from one run: with the union bound, with the min bound, and with (C). The union
  line reproduces the published two_move_rel.c values to all printed digits at every grid (0.0047456897 at
  grid 256).

Arguments: NQ NUX NUR NPSI NSL TF M NY.

| grid | TF, M, NY | union | min | **(C), certified** | beta_3 <= | time (4 cores) |
|---|---|---|---|---|---|---|
| 64 64 32 32 48 | 1, 64, 32 | 0.0029193049 | 0.0035151504 | 0.0039496750 | 0.6681663121 | about 6 min |
| 128 128 64 64 48 | 2, 64, 32 | 0.0040271272 | 0.0047674674 | 0.0053167298 | 0.6667992573 | 10 min |
| 256 256 128 128 64 | 4, 64, 32 | 0.0047456897 | 0.0055763405 | **0.0061942472** | **0.6659217399** | 47 min |

In every run: iv_fail = 0, no cell out of range, no negative Iq_U - T_lo (logs relC_64.log, relC_128.log,
relC_256.log). The wall times in the logs of grids 64 and 256 include other jobs on the same machine.

## 7. Second program (program2/tm_cert3.c)

This is tm_cert.c of ../two_move/check/ with bound (C) added as MODE 3; it was written from the same sections,
separately from the first program.
- Coordinates: q2 = (x2, y2, z2) absolute Cartesian, adaptive splitting of boundary cells, its own G series.
- T_lo on q-boxes of side 1/CQ and q2-boxes of side 1/C2, strips of width 1/NYS, slices of width 1/128. All disc
  centres have y-coordinates on the strip grid.
- MODE 0 is the union bound, MODE 1 the min bound, MODE 2 a weaker variant with one inscribed disc (a disc
  contained in D0(s) n Dq(s) on the whole box, so that the triple overlap contains a two-disc lens), MODE 3 is (C).

Arguments: NQ N2 DEPTH MODE, with CQ, C2, NYS from the environment.

| NQ / N2 / depth | bound on \|P2\| | boxes (q, q2), strips | gain >= | beta_3 <= | time (4 cores) | log |
|---|---|---|---|---|---|---|
| 64 / 32 / 2 | union | | 0.0041716834 | 0.6679443037 | 27 s | battery.log |
| 64 / 32 / 2 | min | | 0.0051242228 | 0.6669917643 | 29 s | battery.log |
| 64 / 32 / 2 | min + one inscribed disc | | 0.0055681452 | 0.6665478419 | 25 s | c2_64_32.log |
| 64 / 32 / 2 | (C) | 1/32, 1/32, 1/128 | 0.0058358905 | 0.6662800966 | 66 s | c3_64_32.log |
| 64 / 64 / 2 | min | | 0.0055840560 | 0.6665319311 | 75 s | battery.log |
| 64 / 64 / 2 | **(C)** | 1/32, 1/64, 1/128 | **0.0064479926** | **0.6656679945** | 10 min | c3_64_64.log |

In every run: iv_fail 0, no ambiguous lens case, negv 0.

Logs: program2/c3_64_32.log, c3_64_64.log (MODE 3), c2_64_32.log (MODE 2), battery.log (MODES 0 and 1 at several
meshes).

## 8. Result

| program | setting | gain >= | beta_3 <= |
|---|---|---|---|
| first (two_move_relC.c) | 256 256 128 128 64, TF 4, M 64, NY 32 | 0.0061942472 | 0.6659217399 |
| second (tm_cert3.c) | 64 / 64 / depth 2, boxes 1/32 and 1/64, strips 1/128 | 0.0064479926 | 0.6656679945 |

We state the weaker of the two, rounded up: **beta_MST(3) <= 0.6659218**.

Remark. The Steiner tree bound of ../../steiner/NOTE.md has the form gamma_3 <= beta_MST(3) - s*, with the
certified saving s* >= 0.0061142. With the value above it reads gamma_3 <= 0.6598076 (before: 0.6612561).

## 9. Float values (not part of the proof)

Monte Carlo limits of the gain as the mesh goes to 0 (standard error 0.0001, same samples for all rows):

| bound on \|P2\| | limit of the gain |
|---|---|
| union | 0.00570 |
| min | 0.00663 |
| one inscribed disc | 0.00742 |
| (C) with the exact T3 | 0.00785 |

So about 0.0016 of gain is still left to finer meshes and finer boxes with this bound.

Float checks of T_lo against the triple overlap computed by a fine midpoint sum:
- first program (TEST=n mode): about 4500 random points per setting, no violation; mean T_lo / T3 is 0.53 for
  boxes of side 1/32, 0.65 to 0.72 for side 1/64, and 0.80 for side 1/128;
- second program (program2/chkT.py, for its MODE 2 bound): 273 random cell pairs, no violation.
