STATUS (2026-12-25, 17:00Z): certified program for rule W of the 3D MST upper bound, written from the proof text only
(sections 2 to 7 of ../NOTE.md, with Lemma 4). **Best certified value: gain >= 0.0087082454,
beta_3 <= 0.6634077 (mesh 128/128/2).** All runs are finished. The program passes its
pointwise self-test, and the self-test catches four deliberate errors (section 3). This is one program: the value to publish is the weakest among the independent programs.

# tm_certW.c: certificate of beta_3 <= 0.6721159872 - Gain_W

Rule W: the second searched point is the leftmost point of W(q) = (R n {p1 > x_q}) u S(q). The program is the
certified program of the shipped rule (bound (C) with the triple overlap) with three changes, all from section 7
of the proof text:
1. cells of kinds (b) and (c) are kept (second point inside B(0), to the right of q), over all of the domain,
   also farther than 1 from q;
2. V(xb) becomes V(max(xb, min(x2b, 1)));
3. Lemma 4: L >= max(cap_lo - I0_U, F_lo) - min(P_U, Iq_U - T_lo), with F_lo from a table of lower sums of
   F = cap - I0 at grid points >= x2b and <= rho2. (P_U was already an upper sum of this kind.)

Without RULE=W in the environment the program is the shipped one and returns its values to all digits
(64/32/2: 0.0058358905 with bound (C), 0.0051242228 with the min bound).

## 1. Certified values by mesh

Mesh NQ/N2/DEPTH: q cells 1/NQ, q2 cells 1/N2, DEPTH levels of refinement. Boxes for T_lo: q boxes 1/CQ, q2 boxes
1/C2, strips 1/NYS. Slices 1/128.

| NQ/N2/DEPTH | bound | CQ, C2, NYS | rule W: gain >= | beta_3 <= | shipped rule, same mesh | time (4 threads) | log |
|---|---|---|---|---|---|---|---|
| 64/32/2 | min, no Lemma 4 | | 0.0057824899 | 0.6663335 | 0.0051242 | 6 min | logs/Wmin_64_32_2.log |
| 64/32/2 | (C), no Lemma 4 | 32, 32, 128 | 0.0069281508 | 0.6651878 | 0.0058359 | 30 min (2 threads) | logs/W_64_32_2.log |
| 64/32/2 | (C) with Lemma 4 | 32, 32, 128 | 0.0072456100 | 0.6648704 | | 13 min | logs/W4_64_32_2.log |
| 64/64/2 | (C) with Lemma 4 | 32, 64, 128 | 0.0080101335 | 0.6641059 | 0.0064480 | 52 min (machine partly shared) | logs/W4_64_64_2.log |
| 128/128/2 | (C) with Lemma 4 | 32, 64, 128 | **0.0087082454** | **0.6634077** | 0.0070050 | 77 min | logs/W4_128_128_2.log |

- All runs: 0 ambiguous lens cases, 0 interval failures, 0 negative values.
- The first two rows are from version r1 (before Lemma 4), the others from version r2 (sha256 in each log).
- Float value of Gain_W (Monte Carlo of the integral, volumes from the definitions, float_W.py, 40000 samples, logs/float_W_1.log):
  0.01012 +- 0.00024, of which 0.00309 from second points inside B(0). Shipped rule on the same samples:
  0.00796 +- 0.00022.

## 2. Rerun

    gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -o tm_certW tm_certW.c -lm
    RULE=W CQ=32 C2=32 NYS=128 ./tm_certW 64 32 2 3       # 13 min on 4 threads
    RULE=W CQ=32 C2=64 NYS=128 ./tm_certW 64 64 2 3       # about 45 min on 4 threads
    RULE=W CQ=32 C2=64 NYS=128 ./tm_certW 128 128 2 3     # 77 min on 4 threads
    CQ=32 C2=32 NYS=128 ./tm_certW 64 32 2 3              # the shipped rule: 0.0058358905

The log prints the version, the rule, whether Lemma 4 is on, and BUG. With BUG set the line does not say
CERTIFIED. The program needs NQ, N2 | 128, CQ | NQ, C2 | N2, 2 CQ | NYS, 2 C2 | NYS and NYS a power of two.

## 3. Pointwise self-test (float; not part of the certificate)

    python3 selftest_W.py gen 64 32 3000 5 pts.txt
    SELFPTS=pts.txt RULE=W CQ=32 C2=32 NYS=128 ./tm_certW 64 32 2 3 | grep -v MODE > res.txt
    python3 selftest_W.py chk 64 32 pts.txt res.txt 32 32

For 3000 random (q cell, q2 cell, point) the program prints, for the leaf cell that contains the point, its kind,
c_U, L_lo and every term. selftest_W.py computes the true values at the point from the definitions of the regions
(lengths of chords in each slice), not from the program's formulas. 1136 points fall in kept cells (577 of kind
(a), 494 of kind (b), 65 of kind (c)).

| check | failures | with deliberate error |
|---|---|---|
| kept cell, but the point is outside the domain D | 0 | error 2: 708 |
| c_U < c | 0 | error 1: 437 |
| L_lo > \|P2\| | 0 | error 4: 212 |
| cap_lo > cap, I0_U < I0, Iq_U < Iq, T_lo > T3, P_U < \|P(q)\|, S_U < \|S(q)_{<x2}\| | 0 each | |
| F_lo > cap - I0 (Lemma 4) | 0 | error 4: 743 |
| Lemma 1 (\|P2\| = cap - I0 - Iq + T3) off by more than 2e-4 | 0 (largest difference 1e-5) | |
| the box used for T_lo does not contain the point | 0 | error 3: 1136 |

Median of L_lo / \|P2\| where L_lo > 0: 0.756. Median of T_lo / T3: 0.796.

Deliberate errors (BUG=n; logs/selftest_W_errors.log):
1. the change of V applied only when \|q2\| <= 1 (the mistake of a withdrawn first variant of another program);
2. kind (b) kept without the condition x2 >= x_q;
3. the table of T_lo read one box off in y2;
4. the table of F_lo read at a grid point below x2 instead of above.

Error 3 is caught only by the exact box check: the value checks (L_lo, T_lo) have too much slack at this mesh to
see a shift of one box. What the self-test does not cover: the measure of the cells and the table of G. Those are
the same code as in the shipped rule, where the total is checked against the independent programs.

## Files

tm_certW.c, ugeo.h, iv.h (program); selftest_W.py, float_W.py (float checks); logs/; checksums in ../SHA256SUMS.
