# Bound (C) of the 3D two-move gain: a second program (c2nd.c)

**With rule W (../NOTE.md): gain >= 0.0099518 at cell side 3/128, beta_3 <= 0.6621642, 43 minutes on 4 cores
(0.0098468 at cell side 1/32 in 15 minutes). With the rule of ../../two_move_c/: gain >= 0.0077816, 10 minutes.**

Versions. c2nd_v1.c made the runs at cell sides 1/32 and 3/128. c2nd.c is the current version: G at C + L is now taken
at an argument rounded down instead of up (an effect below 1e-15 relative, covered by the margins of v1), settings
MJ < 2 and MT < 2 are refused, and one comment is corrected. The runs at cell side 1/16 were repeated with it and give the
same printed values. Files named below are in logs/.

## 1. What this is

`c2nd.c` is an independent program for the lower bound of

    Gain = Int_R dq Int_{S(q)} dq2 [G(c) - G(c + L)],     beta_3 <= 0.6721159872 - Gain,

with |P2| = L bounded from below by bound (C). It was written from ../../two_move_c/NOTE.md (sections 0 and 1) and section 4b
of the note only; no other program for this bound was read. It does not use Lemmas 2 and 3 of ../../two_move_c/NOTE.md (the
shrunk discs); instead it bounds the triple intersection T3 and all other volumes through the concavity of
their cube roots. The facts it uses are stated and proved in ../PROOF_D.md:

* Lemma V: cube roots of the volumes J0, J2, Jq, T3 are concave in the parameters (Brunn-Minkowski);
* Lemma S: linear upper and lower bounds of a concave function on a cell from its values at the centre and at
  shifted nodes; cubes of them;
* Lemma I, D, T: integrals of slice areas, interpolation in the distance, T3 at a node;
* Lemma R: a second-order rule for the integral of rho (G(c) - G(c + L)) over a box when c has a linear upper
  bound and L a linear lower bound;
* Lemma B: the part of a boundary cell that the inscribed box leaves out.

## 2. Values

Build and run:

    gcc -O2 -fopenmp -ffp-contract=off -o c2nd c2nd.c -lm
    ./c2nd 16                      # cell side 1/16
    CK=ck32.txt ./c2nd 32          # cell side 1/32, with a checkpoint file (one line per row of x_q)

| cell side | cells | gain >= | beta_3 <= | time (4 cores) | files |
|---|---|---|---|---|---|
| 1/16 | 728,415 | 0.0074106719 | 0.6647053154 | 48 s | run16.txt |
| 1/32 | 19,048,113 | 0.0077816205 | 0.6643343668 | 623 s | run32b.txt, ck32b.txt |

Exact doubles: 0x1.e5aa713ee1b49p-8 and 0x1.fdf9edbadb0a1p-8. Settings in both runs: K = 3, DSUB = 8, MJ = 96,
MT = 20, NYT = 20, DEPTH = 2, SLIV = 1, QX = 3, ZX = 1 (the defaults). The cell side must be m/2^k (checked), so that all grid
points are exact binary numbers; a side that is not 1/N is set by `H=m/2^k` with N cells per axis, N h >= 1.

For comparison: the float value of the bound (C) with exact T3 is about 0.00785 (note, section 4b).

**Rule W** (second point = leftmost point of W(q) = (R to the right of q) u S(q); ../NOTE.md sections 2 to 7,
../PROOF_D.md section 9). Same program with `RULE=W`:

    RULE=W ./c2nd 16
    RULE=W CK=ckW32.txt ./c2nd 32

| cell side | cells | gain >= | beta_3 <= | time (4 cores) | files |
|---|---|---|---|---|---|
| 1/16 | 1,131,352 | 0.0092358022 | 0.6628801851 | 52 s | runW16.txt |
| 1/32 | 31,775,462 | 0.0098468882 | 0.6622690991 | 889 s | runW32.txt, ckW32.txt |
| 3/128 | 130,649,700 | 0.0099518730 | 0.6621641143 | 2596 s | runW43.txt, ckW43.txt |

The last row: `H=3/128 RULE=W CK=ckW43.txt ./c2nd 43` (43 cells of side 3/128 per axis; about 4 GB).
Exact doubles: 0x1.2ea3864cba456p-7, 0x1.42a9af6d7ce66p-7, 0x1.461a5c7867ac8p-7. Defaults as above and DX = 2. The float value of
rule W is 0.0102 (../NOTE.md section 8). The program keeps all three kinds of cells of ../NOTE.md section 7,
including second points of R farther than 1 from q. It does not use Lemma 4 of ../NOTE.md. Without `RULE=W` the
values of the first table are reproduced bit for bit by the same source.

What the pieces do (cell side 1/16, same settings unless said):

| variant | gain >= |
|---|---|
| inscribed boxes only (SLIV=0), DEPTH=1 | 0.0061685 |
| inscribed boxes only (SLIV=0), DEPTH=2 | 0.0068376 |
| inscribed boxes only (SLIV=0), DEPTH=3 | 0.0071815 |
| with Lemma B, DEPTH=2, QX=0, ZX=0 | 0.0071923 |
| the same with QX=3 (cells cut by the circle |q| = 1 are split three more times in q) | 0.0073803 |
| the same with QX=3, ZX=1 (default; leaves where a corner has no allowed z2 are split once more) | 0.0074107 |
| QX=5, ZX=1 | 0.0074307 |

(The first three were measured before the last two small changes of the fallback bounds, which do not move
these digits at DEPTH=2.) At cell side 1/32: 0.0076704615 with QX=0, ZX=0 (run32.txt, 334 s) and 0.0077816205
with the defaults. In the 1/32 run 7% of the cells used the first-order bound of Jq and 20% had no linear
bound of T3 (a secant node outside the certified support); these cells are near the edge of the support, where
the volumes are small.

## 3. Tests

All tests are modes of the program (plus one script). Outputs: `mut_out.txt` (cell side 1/16, includes the run
without errors), `tests32_out.txt` (cell side 1/32), `mc_formula_out.txt`.

    ./c2nd 16 p 150 12     # pointwise: 150 random cells, 12 points each (2 of them corners)
    ./c2nd 16 r 300        # cell rule against Gauss-Legendre quadrature
    ./c2nd 16 d 300        # domain: boxes inside the domain, left-out parts, fmin
    python3 mc_formula.py  # formulas for c and L against volumes counted by random points
    sh mut.sh 16           # all of the above with each deliberate error, then the same under rule W
    RULE=W python3 mc_formula.py 10    # formulas under rule W
    ./c2nd 16 m 4000000    # float Monte Carlo value of the gain (also with RULE=W)

**Pointwise.** The linear bounds of a cell are compared at random points of the cell with float values of c and
L computed by an independent quadrature (lens areas and chords, no tables). Violations: 0 of 1800 for the upper
bound of c and for each of the three lower bounds of L, at both cell sides. The lower bound of T3 at the cell
centre is below the float value in 150 of 150 cells.

**Cell rule.** 291 random boxes and linear forms (cell side 1/16; 299 at 1/32): the rule is never above the
quadrature value; the ratio rule/quadrature goes up to 0.99998.

**Domain.** 153,900 corners and random points of the boxes given to Lemma R: none outside the domain. Left-out
parts (18,634 leaves): the weight claimed by Lemma B is never above the directly computed weight (total
2.99e-6 against 3.38e-6). fmin against the float integrand at 328 points: never above. Covered weight of the
tested cells: 97.2% at cell side 1/16, 98.8% at 1/32.

**Formulas.** `mc_formula.py`: at 8 random points of the domain the values of c and L from the formulas of
../PROOF_D.md section 0 agree with volumes counted with 2e7 random points each; largest difference 0.0015, one
standard deviation is 0.0009.

**Deliberate errors.** Each of the 14 errors below is switched on with `MUT=k` (refused in a certificate run) and
is reported by the test named:

| MUT | error | reported by |
|---|---|---|
| 1 | lower bound of J0(q) multiplied by 1.03 | pointwise: c 793, L branch A 1266 violations |
| 2 | second-order term of the slab bound dropped | pointwise: c 3 violations |
| 3 | sign of the secant correction in the lower bounds (Lemma S, L) | pointwise: c 1584, L 168 and 60 |
| 4 | secant correction and cube remainder dropped in the upper bounds (Lemma S, U) | pointwise: L 3, 381, 1 |
| 5 | the two rho_q nodes of Jq exchanged | pointwise: L 151, 72 |
| 6 | sign of the x_q derivative of the slab | pointwise: c 341 |
| 7 | x2 derivative of cap(x2) set to 0 | pointwise: L 693, 651, 434 |
| 8 | second-order term of the cell rule dropped | cell rule: above quadrature 209 times |
| 9 | sign of the rho term of the cell rule | cell rule: above quadrature 48 times |
| 10 | inner radius of a box taken at the wrong corner | domain: 7599 points outside |
| 11 | ball B(0) ignored in the left-out part | domain: claim above the direct value in 4820 leaves |
| 12 | ball B(q) ignored in the T3 node value | pointwise: T3 101, L branch B 563 |
| 13 | upper interpolation in d replaced by the lower node value | pointwise: L 53, 122 |
| 14 | fmin taken at the wrong corner | domain: f below fmin at 177 of 295 points |

**Float value of the whole gain.** `./c2nd 16 m 4000000` (and with `RULE=W`) integrates the float integrand of the
program's formulas by Monte Carlo over the domain (`mc_gain_out.txt`): 0.007957 +- 0.000018 for the rule of the
note and 0.010175 +- 0.000019 for rule W. The simulations of the searches themselves give 0.00798 and 0.01019
(../NOTE.md section 8). The certified values are 97.8% and 96.8% of these.

**Rule W.** The same tests with `RULE=W` (end of `mut_out.txt`, `testsW32_out.txt`, `mc_formula_W_out.txt`):
pointwise 0 violations of 1800 for each bound at both cell sides (the bound of c is tested in the form for the
whole cell and in the form for a small box); domain: 129,084 box points at 1/16 and 88,120 at 1/32, none outside
D; left-out weight never above the direct value; fmin never above f; covered weight 97.9% and 99.0%. Formulas:
10 random points of D (5 of them with the second point inside B(0)), largest difference 0.0006.
Deliberate errors under rule W:

| MUT | error | reported by |
|---|---|---|
| 15 | the extra term max(0, V(x2) - V(x_q)) of c dropped | pointwise: c 1277 violations |
| 16 | for x2 >= x_q the largest instead of the smallest zA of the box | domain: 2917 points outside |
| 17 | boxes that cross x2 = x_q treated as x2 >= x_q | domain: 1171 points outside |
| 18 | the two lower bounds of the left-out length added instead of the larger one taken | domain: claim above the direct value in 2644 leaves |
| 10, 11, 14 | as above | domain: 3139 points outside; 4829 leaves; 119 of 177 points |

## 4. Where each step of ../PROOF_D.md is in c2nd.c (for a code reading)

| step | functions |
|---|---|
| lens area in interval arithmetic (section 3) | `iacos`, `ilens`, `irad`, `Agen` |
| Lemma I, integral of a slice area | `conv_int` (with `seg_up`, `sl_up`, `sl_dn`), cube roots `icbrt` |
| tables of Jg and J2 | `Jg`, `put`, `build_tables` |
| Lemma D, interpolation in d | `row_lo`, `row_up` |
| Lemma T, T3 at a node | `wlo`, `slice_lo`, `Tnode` (`yrange` only places the nodes) |
| Lemma S with cubes (U3), (L3) | `aff_up`, `aff_lo` |
| G, G', G'' (section 6) | `ipw`, `Glo`, `Ghi`, `Gp`, `Gpp_hi` |
| Lemma R, cell rule | `box_rule` |
| section 5 and the assembly of the linear bounds | `i0_aff`, `q_level`, `x2_level`, `cell_aff`, `halflens_up` |
| section 9, forms of E | end of `cell_aff`, `c_form` |
| choice of the branch of L | `emit` |
| Lemma B and its rule W version | `sliver` |
| sections 7 and 9, boxes and splitting | `rec` |
| which cells are visited (no proof needed) | `active` |
| the sum, checkpoint, output | `main` (after "the certificate") |
| tests only (float reference, no part of the certificate) | `lensf`, `Jf`, `chordf`, `T3f`, `cL_float`, `Gf`, `f_float`, `inside`, `zlen`, the `DT` and `MUT` branches |

`ivn.h` is the interval library (round to nearest, then one unit in the last place outward for every
operation).

## 5. Margins

* The margins of the plain double code (section 8 of ../PROOF_D.md) are fixed numbers, not interval arithmetic;
  the tables, G and all constants are in interval arithmetic. Margin test (`marg.py`, `marg_out.txt`): with all
  63 fixed margins multiplied by 1000 the gain at cell side 1/16 changes by 1e-10 (0.0074106719 to 0.0074106718;
  rule W: lower by 7e-11). So the values do not depend on the margins being tight.
