# SPEC: the certified run for the box rule with the look (planar matching, upper bound)

Manan Gupta, December 2026. Computer-assisted, not peer reviewed. Version 2.0.

Version 1.2 is the SPEC of the first note (13 rows, look of 3 x 3, bound 0.3659741549). This version has the same
formulas, with the number of rows H written as a free number where version 1.2 named 13; test values for the
look of 4 x 4 and for 15, 17 and 19 rows; and the limits of the two programs in section 10. No formula and no integer
of version 1.2 has changed: a program that passes the tests of version 1.2 and takes H, A, m, S as inputs needs
no change.

The box rule is Y. Y. Yang's (repository Paul4912/planar-matching-bound, PROOF.md, planar bound 0.3687359717).
The look is the one addition; why it is allowed is in PROOF.md. This file is complete: a program written from it
alone must print the same integers as the test values in section 9.

Everything is an integer. No floating point enters any printed integer. (A program may use it for a first guess
of an integer square root if the guess is then fixed by exact integer tests; program 1 does.)

## 1. Parameters

| name | meaning | long runs | small tests |
|---|---|---|---|
| H | boxes per column (rows of the strip) | 13, 15, 17, 19 | 4, 5, 13, 15, 17, 19 |
| A | columns remembered | 5 | 2, 3, 5 |
| D = H*A | places | 65, 75, 85, 95 | |
| m | most points that may wait | 6 | 2, 3, 4, 5 |
| S | sub-boxes per side for the look | 3, 4 | 1, 2, 3, 4 |
| n | grid cells per box side for the tables | 384 | 384 |

H >= 1, A >= 2, m >= 1, S >= 1 and S divides n. The box is always dx by dy with dx = 26/65 (= 2/5) and
dy = 23/65, whatever H is. The strip is H * 23/65 wide (23/5 for H = 13, 69/13 for H = 15, 391/65 for H = 17, 437/65 for H = 19).
The points are a Poisson process of intensity 1 in the strip.

Cost unit: u = 2^-26. Every cost below is a non-negative integer number of units.

## 2. Boxes

Boxes are numbered b = 0, 1, 2, ... Column c = floor(b / H), row r = b mod H. Box b is the rectangle
[c dx, (c+1) dx] x [r dy, (r+1) dy]. The boxes are opened in the order of their numbers.

Sub-box (i, j) of a box, 0 <= i, j < S: the part with x in [c dx + i dx/S, c dx + (i+1) dx/S] and
y in [r dy + j dy/S, r dy + (j+1) dy/S]. Its index is s = i*S + j (the index is only a label).

## 3. States

Just before box b is opened, a waiting point has an age a in 1..D: it lies (for the accounts) in box b - a.
A state G is a set of ages, at most one point per box, with at most m elements. The number of states is
sum of C(D, k) for k = 0..m (for m = 6: 91,581,634 with D = 65; 219,904,766 with D = 75; 472,282,288 with D = 85;
930,374,825 with D = 95).

G + 1 means: every age raised by one. How a program numbers the states is its own business; nothing in the tests
depends on it. (Program 1: ages sorted g_1 < ... < g_k, index = sum_{j<k} C(D, j) + sum_i C(g_i - 1, i).)

## 4. Constants

All divisions are exact integer operations; ceil and floor are meant exactly.

    VOLu  = ceil( 2^32 * 46/325 )                       (box area 46/325)
    POl   = floor( 2^32 * p ),  POu = POl + 1,          p = (1 - exp(-92/325)) / 2
    PEu   = 2^32 - POl
    CARRY = ceil( 2^26 * 2/5 )
    C00   = Ebox(0, 0)                                  (section 5)
    CSTu  = ceil( C00 * (VOLu - POl) / 2^33 )

p is the chance that a box holds an odd number of points. POl must be found with exact rational arithmetic: with
x = 92/325 the partial sums of sum (-x)^j / j! lie alternately above and below exp(-x); take enough terms that
floor(2^32 * (1 - upper)/2) = floor(2^32 * (1 - lower)/2). The values are in section 9.

## 5. Tables of mean distances

Let n = 384. For integers kx, ky >= 0 let

    T(kx, ky) = the least integer t >= 0 with (65 n t)^2 >= 2^52 * ( (26 kx)^2 + (23 ky)^2 ).

(So T = ceil of 2^26 times the length of the vector (kx dx/n, ky dy/n).) T(kx, ky) is used with absolute values:
T(kx, ky) = T(|kx|, |ky|).

Trapezoid weights for an interval of L cells: nodes 0..L, weight 1 at the two ends and 2 inside (sum 2L).

For box offsets dc (columns) and dr (rows), and a sub-box (i, j), with L = n/S:

    N_s(dc, dr) = sum over a = 0..L, e = 0..L, f = 0..n, g = 0..n of
                    w_L(a) * w_L(e) * w_n(f) * w_n(g) * T( dc*n + f - (i*L + a),  dr*n + g - (j*L + e) )
    E_s(dc, dr) = ceil( N_s(dc, dr) / ( (2L)^2 * (2n)^2 ) )

Here a, e run over the grid nodes of the sub-box of the first box (a along x, e along y) and f, g over the grid
nodes of the whole second box, which is the first box moved by (dc dx, dr dy). The sum N_s does not fit in
64 bits; use 128 bits or big integers. Needed range: -A <= dc <= A, -(H-1) <= dr <= H-1.

Ebox(dc, dr) is the same with S = 1 (the sub-box is the whole box, L = n). Only Ebox(0, 0) is used.

**Claim.** E_s(dc, dr) * u is at least the mean distance between a uniform point P of sub-box s of a box and an
independent uniform point Q of the box moved by (dc dx, dr dy).

*Proof.* The distance |Q - P| is a convex function of each of the four coordinates Px, Py, Qx, Qy when the other
three are fixed. For a convex function h on an interval cut into equal cells, the trapezoid sum is at least the
integral, because on each cell the chord lies above h. Each coordinate is uniform on an interval, and the four are
independent, so applying this to one coordinate after the other (Fubini; all weights are positive) gives

    mean |Q - P| <= sum of weights * |q - p| / (total weight),

the sum over the grid nodes p of the sub-box and q of the box. For such nodes q - p = (kx dx/n, ky dy/n) with
integers kx, ky, and dx/n = 26/(65 n), dy/n = 23/(65 n), so |q - p| <= T(kx, ky) * u. Rounding the quotient up
keeps the inequality. The same proof gives Ebox.

(Tightness, for information: with n = 384 the excess over the true mean is below 3e-6 on the entries compared
with midpoint sums.)

**Cost of a look at a given moment.** Let the box about to be opened have row r. For ages x, y in 0..D (age 0 is
the box being opened) put B = r + H*A, P-box = B - x, Q-box = B - y, and

    dc = floor((B - y)/H) - floor((B - x)/H),    dr = ((B - y) mod H) - ((B - x) mod H),
    c_s(x -> y; r) = E_s(dc, dr).

This is the bound for: the point of age x is looked at and found in its sub-box s, the partner is the point of
age y.

## 6. One box, played backwards

Given: the row r of the box, and an array V' giving a value for every state as it is just before the NEXT box is
opened. Wanted: the array V for the states just before THIS box is opened. All values are integers >= 0.

For a state G write k = |G|. "mean over s of f(s)" means ceil( (sum over the S^2 sub-boxes s of f(s)) / S^2 ).

**Step F (states without age D).**

    b0 = min of:
         (F1)  V'(G + 1)
         (F2)  if k >= 2: for each p in G:
               mean over s of  min over q in G, q != p of [ c_s(p -> q; r) + V'( (G - {p, q}) + 1 ) ]

    b1 = min of:
         (F3)  if k < m:  V'( (G + 1) with age 1 added )
         (F4)  if k >= 1: mean over s of  min over q in G of [ c_s(0 -> q; r) + V'( (G - {q}) + 1 ) ]
         (F5)  for each p in G:
               mean over s of  min of [ c_s(p -> 0; r) + V'( (G - {p}) + 1 ) ]
                               and, over q in G, q != p, of [ c_s(p -> q; r) + V'( ((G - {p, q}) + 1) with age 1 added ) ]

    V(G) = ceil( (PEu * b0 + POu * b1) / 2^32 ) + CSTu

b0 is the case "the box holds an even number of points" (no point is left), b1 the odd case (one point is left).
F1: nothing. F2: a waiting point p is named, looked at, and matched with a waiting point q. F3: the left point
waits. F4: the left point is named, looked at, matched with q. F5: a waiting point p is named and looked at; the
partner is the left point, or a waiting point q (then the left point waits). With m >= 1 at least one option
always exists in b1.

**Step A (states with age D).** Let G0 = G - {D}. V(G) is the least of:

    (A1)  carry:  if D - H is not in G0:  CARRY + V( G0 with age D - H added )
                  if D - H is in G0:      CARRY + C00 + V( G0 - {D - H} )
    (A2)  if k >= 2: mean over s of  min over q in G0 of [ c_s(D -> q; r) + V( G0 - {q} ) ]

Step A uses V itself, on states without age D, so do step F for all states first.

## 7. One sweep, and the whole run

One sweep maps an array phi (values >= 0, one per state) to W = T(phi):

    V_H = phi;   for r = H-1, H-2, ..., 0:  V_r = (one box of row r, backwards)(V_{r+1});   W = V_0.

The run: phi_0 = 0 for every state. For t = 1, 2, ...:

    W    = T(phi_{t-1})
    lo_t = min over states of ( W - phi_{t-1} )
    up_t = max over states of ( W - phi_{t-1} )
    mn_t = min over states of W
    phi_t = W - mn_t
    cs_t = ( sum over states of phi_t ) mod 2^64

Print one line per sweep: `sweep t lo_t up_t mn_t cs_t`. Since everything is exact, two correct programs print
the same four integers at every sweep.

Largest values. Every value V(G) of every array must be tested: if one is negative or above 2^31 - 1 the run
stops and is void (a checked condition, not an assumption; in practice the values are a few times 2^26). Under
this test PEu * b0 + POu * b1 + 2^32 - 1 stays below 2^64. In a "mean over s" a missing option must not be
represented by a number so large that the sum of S^2 of them overflows. A program may ask for more than this
test and stop earlier (section 10); it may never ask for less.

Ties in a minimum do not matter for the printed integers.

## 8. What the run proves

For every t, phi_{t-1} >= 0 and T(phi_{t-1}) <= phi_{t-1} + up_t at every state. T is, state by state, an upper
bound for (mean cost paid in one column, in units) + (phi at the state after the column) under the rule that takes
the minimising move everywhere: the tables are upper bounds (section 5), POu and PEu are upper bounds of the two
chances and b0, b1 >= 0, CSTu bounds the pairs inside a box (their mean number is (46/325 - p)/2 and each costs at
most C00 on average), and all roundings go up. Summing over the columns of a long strip, the mean cost per column
is at most up_t units. A column holds H * 46/325 points on average, so the rule's mean length per point is at
most

    up_t * 325 / (H * 46 * 2^26)        (for H = 13: up_t * 25 / (46 * 2^26)).

The paid cost is at least the true length (a carried point pays its shift, triangle inequality). The passage from
the long strip to the constant of the plane, with all end effects, is PROOF.md section 8 and does not depend on
the program. lo_t is NOT a bound of anything; it
only shows how far the run has converged.

## 9. Test values

Printed by program 1 (program1/cert113a_fast.c); program 2 prints the same. Constants:

    VOLu 607903064 POl 529436695 POu 529436696 PEu 3765530601 CARRY 26843546 C00 13201804 CSTu 120595

(the constants do not depend on H, A, m, S; C00 and CSTu depend on n only)

Table entries (n = 384). The first line is the sum of E_s(dc, dr) over all dc in -A..A, dr in -(H-1)..H-1 and
all s. Each line `E dc dr :` lists E_s(dc, dr) for s = 0, 1, ..., S^2 - 1 with s = i*S + j (i along x, j along
y); for S = 4 the 16 entries are printed here on two lines. An entry depends on dc, dr, s and S only, so the
four lines E for S = 4 are the same for every H and A and are given once; the sum depends on H and A.

    H 13, A 5, S 3:
      sum of all E_s(dc, dr), |dc| <= A, |dr| <= H-1: 435809274438
      E dc -2 dr 3 : 91270430 84494276 77932303 95968224 89547736 83383904 101240775 95176357 89401261
      E dc 0 dr -1 : 19955647 26671934 33909714 18030984 25187973 32732549 19955647 26671934 33909714
      E dc 0 dr 0 : 14686302 12702216 14686302 12283651 10099294 12283651 14686302 12702216 14686302
      E dc 1 dr 0 : 37395041 36543775 37395041 28973332 27870093 28973332 21033707 19528666 21033707

    H 5, A 3, S 1:
      sum of all E_s(dc, dr), |dc| <= A, |dr| <= H-1: 4876073086
      E dc -2 dr 3 : 89823918
      E dc 0 dr -1 : 26336233
      E dc 0 dr 0 : 13201804
      E dc 1 dr 0 : 28749632

    H 4, A 2, S 2:
      sum of all E_s(dc, dr), |dc| <= A, |dr| <= H-1: 8162769104
      E dc -2 dr 3 : 90739089 80875185 98350888 89330512
      E dc 0 dr -1 : 21003740 31668726 21003740 31668726
      E dc 0 dr 0 : 13201804 13201804 13201804 13201804
      E dc 1 dr 0 : 34973302 34973302 22525963 22525963

    H 4, A 2, S 4:
      sum of all E_s(dc, dr), |dc| <= A, |dr| <= H-1: 32651076384
      E dc -2 dr 3 : 91577769 86427923 81384892 76469731 94953720 89996946 85165191 80480924
          98671288 93910724 89290810 84834500 102693453 98128086 93716210 89480527
      E dc 0 dr -1 : 19607793 24425143 29645908 35091723 17382575 22599450 28129885 33807386
          17382575 22599450 28129885 33807386 19607793 24425143 29645908 35091723
      E dc 0 dr 0 : 15672413 13499482 13499482 15672413 13029885 10605437 10605437 13029885
          13029885 10605437 10605437 13029885 15672413 13499482 13499482 15672413
      E dc 1 dr 0 : 38650304 37723325 37723325 38650304 32316443 31203135 31203135 32316443
          26180949 24802398 24802398 26180949 20436572 18683933 18683933 20436572

    H 5, A 3, S 4:
      sum of all E_s(dc, dr), |dc| <= A, |dr| <= H-1: 78017169336

    H 13, A 5, S 4:
      sum of all E_s(dc, dr), |dc| <= A, |dr| <= H-1: 774772043440

    H 15, A 5, S 4:
      sum of all E_s(dc, dr), |dc| <= A, |dr| <= H-1: 1008273100668

    H 17, A 5, S 4:
      sum of all E_s(dc, dr), |dc| <= A, |dr| <= H-1: 1274245587812

    H 19, A 5, S 4:
      sum of all E_s(dc, dr), |dc| <= A, |dr| <= H-1: 1572897392460

Runs, lines `sweep t lo up mn cs`:

    H 4 A 2 D 8 m 2 S 2 n 384, states 37
      sweep 1 642716 67395612 642716 994369886 , bound 1.7738515512
      sweep 2 2153743 52053079 2153743 1547658865 , bound 1.3700363004
      sweep 3 12839729 25586465 13536220 1627963067 , bound 0.6734353956
      sweep 10 18481676 18575571 18522246 1661963969 , bound 0.4889087651
      sweep 20 18523895 18524502 18524156 1661976566 , bound 0.4875646297
      sweep 30 18524164 18524170 18524166 1661976789 , bound 0.4875558915

    H 5 A 3 D 15 m 2 S 1 n 384, states 121
      sweep 1 1042612 83137526 1042612 3652038955 , bound 1.7505428034
      sweep 2 3869177 59406079 3869177 5839511583 , bound 1.2508537248
      sweep 3 7648880 46927265 7648880 6637870260 , bound 0.9880999590
      sweep 10 20960492 21044436 20997809 6709320336 , bound 0.4431114055
      sweep 20 20998970 20999151 20999032 6709390220 , bound 0.4421578850
      sweep 30 20999035 20999037 20999036 6709390509 , bound 0.4421554846

    H 5 A 3 D 15 m 3 S 3 n 384, states 576
      sweep 1 626416 76622907 626416 17266173372 , bound 1.6133710597
      sweep 2 1253348 61295581 1253348 30113115310 , bound 1.2906390575
      sweep 3 2955289 54048731 2955289 44052911122 , bound 1.1380494662
      sweep 10 20590451 20698616 20638272 48259575830 , bound 0.4358298235
      sweep 20 20639747 20639977 20639816 48261594503 , bound 0.4345951214
      sweep 30 20639821 20639823 20639822 48261601105 , bound 0.4345918787

    H 4 A 2 D 8 m 2 S 4 n 384, states 37
      sweep 1 642716 67306899 642716 992749732 , bound 1.7715166263
      sweep 2 2143260 51946391 2143260 1547157183 , bound 1.3672282738
      sweep 3 12802847 25579061 13524422 1627463355 , bound 0.6732405225
      sweep 10 18474526 18568782 18515262 1661520782 , bound 0.4887300787
      sweep 20 18517065 18517678 18517330 1661534834 , bound 0.4873850221
      sweep 30 18517340 18517345 18517343 1661535071 , bound 0.4873762576

    H 5 A 3 D 15 m 3 S 4 n 384, states 576
      sweep 1 625914 76619032 625914 17237265200 , bound 1.6132894677
      sweep 2 1248942 61259159 1248942 30088896944 , bound 1.2898721563
      sweep 3 2942588 54035662 2942588 44034245056 , bound 1.1377742855
      sweep 10 20586035 20694915 20634304 48248509845 , bound 0.4357518953
      sweep 20 20635690 20635923 20635759 48250400149 , bound 0.4345097604
      sweep 30 20635763 20635764 20635763 48250407461 , bound 0.4345064125

    H 13 A 5 D 65 m 3 S 3 n 384, states 45826
      sweep 1 3775844 171783469 3775844 2809774382974 , bound 1.3911810664
      sweep 2 16668378 103358818 16668378 4398667925983 , bound 0.8370469608
      sweep 3 29126892 87789669 29126892 5405857697207 , bound 0.7109608745
      sweep 10 47515099 47676933 47521429 6292710405250 , bound 0.3861096000
      sweep 20 47559080 47559101 47559086 6292489962464 , bound 0.3851553426
      sweep 30 47559088 47559090 47559089 6292489941147 , bound 0.3851552535

    H 13 A 5 D 65 m 4 S 1 n 384, states 722866
      sweep 1 2019132 159416014 2019132 40944834262084 , bound 1.2910237617
      sweep 2 8557046 125367010 8557046 71337368570467 , bound 1.0152793611
      sweep 3 19963766 107616684 19963766 93031880031957 , bound 0.8715291063
      sweep 10 46489783 46914950 46503370 109634356058117 , bound 0.3799387133
      sweep 20 46620694 46620786 46620703 109616601540777 , bound 0.3775564387
      sweep 30 46620725 46620728 46620727 109616596820825 , bound 0.3775559690

    H 13 A 5 D 65 m 4 S 3 n 384, states 722866
      sweep 1 1989152 155915841 1989152 40460419792385 , bound 1.2626777606
      sweep 2 8285712 123292817 8285712 70761575284455 , bound 0.9984815980
      sweep 3 19435264 106184613 19435264 92477818782559 , bound 0.8599315406
      sweep 10 46160706 46600773 46173101 109257436357512 , bound 0.3773943643
      sweep 20 46296978 46297080 46296987 109238479478442 , bound 0.3749349196
      sweep 30 46297013 46297014 46297014 109238474467148 , bound 0.3749343851

    H 13 A 5 D 65 m 4 S 4 n 384, states 722866
      sweep 1 1985462 155677170 1985462 40428078454037 , bound 1.2607448937
      sweep 2 8264707 123106857 8264707 70728831967688 , bound 0.9969756089
      sweep 3 19398955 106092289 19398955 92451526565920 , bound 0.8591838586
      sweep 10 46140896 46581850 46153675 109235589603662 , bound 0.3772411172
      sweep 20 46277976 46278077 46277985 109216580291640 , bound 0.3747810246
      sweep 30 46278010 46278012 46278011 109216575208655 , bound 0.3747804982

    H 15 A 5 D 75 m 4 S 4 n 384, states 1285826
      sweep 1 2658235 176462165 2658235 81762120858782 , bound 1.2385284475
      sweep 2 12614638 133580064 12614638 140063616774081 , bound 0.9375534369
      sweep 3 26943241 111186257 26943241 178661864778060 , bound 0.7803788550
      sweep 10 53160516 53508198 53177959 206536754083238 , bound 0.3755560032
      sweep 20 53264305 53264360 53264314 206509092867591 , bound 0.3738445865
      sweep 30 53264324 53264326 53264325 206509088222467 , bound 0.3738443478

    H 17 A 5 D 85 m 4 S 4 n 384, states 2127211
      sweep 1 3578417 196329078 3578417 151953330745846 , bound 1.2158537756
      sweep 2 17991257 141026472 17991257 254212244172731 , bound 0.8733681744
      sweep 3 35044176 115763582 35044176 316908863379847 , bound 0.7169166671
      sweep 10 60267581 60533471 60289916 359677656039906 , bound 0.3748800230
      sweep 20 60350226 60350258 60350235 359643533090027 , bound 0.3737453962
      sweep 30 60350238 60350239 60350238 359643532197714 , bound 0.3737452786

    H 19 A 5 D 95 m 4 S 4 n 384, states 3326521
      sweep 1 4804131 219326362 4804131 264066946734958 , bound 1.2152982599
      sweep 2 24315816 148466318 24315816 430810664077621 , bound 0.8226592384
      sweep 3 43503004 120617447 43503004 525986157658513 , bound 0.6683472617
      sweep 10 67484426 67700449 67507132 587654918634351 , bound 0.3751315488
      sweep 20 67550076 67550101 67550086 587617864249925 , bound 0.3742984631
      sweep 30 67550086 67550087 67550086 587617864906697 , bound 0.3742983855

    H 13 A 5 D 65 m 5 S 3 n 384, states 8982754
      sweep 1 1635006 156812874 1635006 481533128247362 , bound 1.2699423439
      sweep 2 4211775 123533460 4211775 891458051149605 , bound 1.0004304350
      sweep 3 12169591 113340551 12169591 1209263614092088 , bound 0.9178835980
      sweep 10 45298716 46171864 45306307 1561136291472900 , bound 0.3739208631
      sweep 20 45593963 45594547 45593981 1560521628908311 , bound 0.3692454861
      sweep 30 45594173 45594176 45594174 1560521176668642 , bound 0.3692424816

    H 13 A 5 D 65 m 6 S 3 n 384, states 91581634
      sweep 1 1576312 156670719 1576312 4862206914809457 , bound 1.2687911078
      sweep 2 2470019 134822246 2470019 9220452140346880 , bound 1.0918521849
      sweep 3 7242088 126043602 7242088 12850040941923973 , bound 1.0207587125
      sweep 10 44720450 45997342 44721600 16988396258367692 , bound 0.3725075042
      sweep 20 45190053 45191482 45190060 16980352345387542 , bound 0.3659812815
      sweep 28 45190589 45190602 45190598 16980344630498360 , bound 0.3659741549

    H 15 A 5 D 75 m 6 S 4 n 384, states 219904766
      sweep 1 1835067 169739162 1835067 12970708270526925 , bound 1.1913419559
      sweep 2 3726571 142556121 3726571 24607274135686833 , bound 1.0005533550
      sweep 3 11668079 131555953 11668079 33865884783871951 , bound 0.9233468842
      sweep 10 51426253 52556197 51434352 43385968431257074 , bound 0.3688742291
      sweep 20 51831774 51832795 51831818 43363293126457905 , bound 0.3637969143
      sweep 30 51832151 51832156 51832153 43363269990021571 , bound 0.3637924294

    H 17 A 5 D 85 m 6 S 4 n 384, states 472282288
      sweep 1 2115831 190435029 2115831 30812562945930353 , bound 1.1793522965
      sweep 2 5591960 155877625 5591960 58163588748858744 , bound 0.9653404417
      sweep 3 17292018 144835230 17292019 78817426635204584 , bound 0.8969555759
      sweep 10 58206601 59247364 58236329 98274852343937799 , bound 0.3669152423
      sweep 20 58552397 58553107 58552494 98226060675096223 , bound 0.3626157518
      sweep 30 58552659 58552663 58552661 98226020466645440 , bound 0.3626130022

    H 19 A 5 D 95 m 6 S 4 n 384, states 930374825
      sweep 1 2433258 203120056 2433258 66781543764181337 , bound 1.1254983138
      sweep 2 8157988 168455802 8157988 124878624456392628 , bound 0.9334219616
      sweep 3 23869271 151667931 23869272 166398958935019849 , bound 0.8403995350
      sweep 10 65033149 65945232 65088433 202800836452051468 , bound 0.3654058043
      sweep 20 65332117 65332571 65332228 202713690796770711 , bound 0.3620110193
      sweep 27 65332294 65332301 65332299 202713638155561618 , bound 0.3620095232

The word `bound` is up * 325 / (H * 46 * 2^26), rounded up to 10 decimals. The complete outputs are in program1/out/
and program2/out/. S = 1 is Yang's rule itself (no look) with the tables of section 5: at H 13, A 5, m 4 it gives
0.37756, the look of 3 x 3 gives 0.37494 and the look of 4 x 4 gives 0.37479.

## 10. Limits of the two programs, time and memory

Three arrays of 4-byte integers, one entry per state: 1.1 GB for H = 13, 2.6 GB for H = 15, 5.7 GB for H = 17 and
11.2 GB for H = 19 (A = 5, m = 6). Times are in README.md.

| | program 1 (cert113a_fast.c) | program 2 (prog2.c) |
|---|---|---|
| H | 2 or more | 1 or more |
| A | 2 or more | 2 or more |
| D = H*A | at most 131 | at most 255 |
| m | 1 to 9 | 1 to 8 |
| S | S divides 384 and S <= 4 | S divides 384 and S <= 4 |
| states | numbered in 64 bits | fewer than 2^32 |
| table entries | each E_s below 2^30, else it stops | each T at most 2^30 and each E_s below 2^31, else it stops |
| values | each below 2^30, else the run is void | each below 2^31, also b0, b1 and every block minimum in use, else it stops |

Both stop on any other input. Why these limits are enough for exact integers is PROOF.md section 10.
