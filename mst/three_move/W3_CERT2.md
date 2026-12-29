# Rule W3: the changes of the second version of the program (w3core2.h, w3cert2.c)

Manan Gupta, 27 December 2026. Not peer reviewed.

W3_CERT.md describes the program w3core.h / w3cert.c, which made the run at cell side 1/8. The files w3core2.h /
w3cert2.c differ from it in three places and are used for the run at cell side 3/32. Everything else is the same,
line for line.

## 1. Atom states are handed down (same results)

A box that is bisected hands the states of its nine atoms (yes, no, undecided) to its two parts. An atom that is
decided on a box is decided on every part of it, so only the undecided atoms are tested again. The same from a
cell to its half-cells. (classify4.)

## 2. Share bounds only when needed (same results)

In Lemma M3 the share bound f_j of an atom with a value is computed only if some assignment that gives membership
uses it. (frac_multi.)

Check of 1 and 2: with the third change switched off (CUTM=0) the new program gives the same digits as the old
one: two parts of the run at 1/8 (4.2678766298053308e-07 and 6.9384992097326805e-08) and the whole two-move run
at 1/8 (0.0086844571).

## 3. Cut leaves: Lemma F (larger results)

Setting as in W3_CERT.md, section 7: a leaf Q with centre p0, half-widths e_i and volume vol; on Q

    A3 <= C + a.D,    L3 >= Lam + b.D        (D = p - p0),

S = Q n Dom, and a number sig with |S| >= sig vol, 0 < sig <= 1. Put s = a + b, S1 = sum |s_i| e_i,

    g = G'(C) a - G'(C + Lam) s,    Sg = sum |g_i| e_i,    B = G(C) - G(C + Lam) - G''(C + Lam - S1) S1^2/2.

**Lemma F.** If Lam > 0, C >= 2, C + Lam - S1 > 2 and B - Sg (1 - 2 sig) >= 0, then

    Int_S rho f >= rho_min vol sig (B - Sg (1 - sig)).

Proof. As in Lemma R, for every p in Q: f >= G(C + a.D) - G(C + Lam + s.D) (if Lam + b.D < 0 the right side is
negative and f >= 0). G is convex, so G(C + a.D) >= G(C) + G'(C) a.D. By Taylor's formula
G(C + Lam + s.D) <= G(C + Lam) + G'(C + Lam) s.D + G''(xi)(s.D)^2/2 with xi >= C + Lam - S1 > 2; G'' decreases
and |s.D| <= S1. Hence

    f >= B + g.D      on Q.                                                                  (1)

f >= 0 on Dom and rho >= rho_min >= 0, so Int_S rho f >= rho_min Int_S f >= rho_min Int_S (B + g.D).
Let sig' = |S|/vol >= sig. For each coordinate, among all subsets of Q of volume sig' vol the integral of D_i is
smallest for the slab D_i <= -e_i (1 - 2 sig'), where the mean of D_i is -e_i (1 - sig') (bathtub principle; the
same with the opposite sign for the largest value). So |Int_S D_i| <= vol sig' (1 - sig') e_i and

    Int_S (B + g.D) >= vol h(sig'),      h(x) = x (B - Sg (1 - x)).

h is a convex parabola with h'(x) = B - Sg (1 - 2x). By the last condition h'(sig) >= 0, so h increases on
[sig, 1] and h(sig') >= h(sig). QED

The program takes the larger of this bound and of the bound with f_min of W3_CERT.md, section 7 (both are valid).
G' is used with its nominal value; its error (below 1e-10 for arguments >= 2) is covered by adding
1e-9 (|a_i| + |b_i|) e_i to Sg. (leaf_cut.)

Test (w3test2 cut): the value given to a cut leaf against a Monte Carlo value of Int_S rho f with float volumes:
630 leaves at cell side 1/8, 0 violations; the bound keeps 68 percent of the Monte Carlo value on these leaves.

Effect: two-move mode at 1/8: 0.0088304071 (was 0.0086844571); at 1/4: 0.0063068551 (was 0.0058874677).
