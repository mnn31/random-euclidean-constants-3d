# A and P, program 1 (ap.c): the first two terms for a table of shells, with proofs of the steps

Manan Gupta, 29 December 2026. Computer-assisted, not peer reviewed.
This is program 1 for the first two terms of PROOF.md (section 8). Sections 1 to 6 prove its steps; section 7 has
the numbers of the run, section 8 the files, section 9 the cross-checks.

Notation: radii 0 = rho_0 < rho_1 < ... < rho_K (multiples of 1/1000), shell k = (rho_(k-1), rho_k], shell K+1
beyond rho_K; f the table on sorted triples of shells, in thousandths; Pi the Poisson process of intensity 1;
N_o(i) = number of points of Pi in the ball B(o, rho_i), N_y(i) the same about y; d = |y|.

    A = 2 E[f(class of o in Pi + o)],      P = 2 pi int_0^(2F) d^2 e(d) dd,   e(d) = E[(f(C_o) + f(C_y) - d)_+],  F = max f.

(P is (1/2) int over y in R^3; the integrand depends on |y| only, and it is 0 for d >= 2F.)

## 1. A

The numbers of points of Pi in the shells 1 .. K about o are independent Poisson numbers with means
mu_k = (4 pi/3)(rho_k^3 - rho_(k-1)^3), and shell K+1 has infinitely many points. With V_k = (4 pi/3) rho_k^3:

    class (a, b, c), a < b < c:   exp(-V_(c-1)) mu_a mu_b P(N_c >= 1)
    class (a, a, c), a < c:       exp(-V_(c-1)) (mu_a^2 / 2) P(N_c >= 1)
    class (a, b, b), a < b:       exp(-V_(b-1)) mu_a P(N_b >= 2)
    class (a, a, a):              exp(-V_(a-1)) P(N_a >= 3)

(P(N_(K+1) >= m) = 1.) The program adds f times these and stops if the probabilities do not add up to 1.

## 2. The classes of a pair

Fix y at distance d in the cell (j/1000, (j+1)/1000], and let k be the shell of d. Because the radii are multiples
of 1/1000 the whole cell lies in shell k. Let T1 <= T2 <= T3 be the shells about o of the three nearest points of
Pi (always defined: missing points have shell K+1). The class of o in Pi + o + y is the three smallest of
{k, T1, T2, T3}, and that is sort(T1, T2, W) with W = min(T3, k):

- k >= T3: the three smallest are T1, T2, T3, and W = T3;
- k < T3: they are k, T1, T2 in some order, and W = k.

The same holds for y with U1 <= U2 <= U3 (shells about y) and W' = min(U3, k). So
e(d) = E[g(T1, T2, W, U1, U2, W')], g = (f(sort(T1,T2,W)) + f(sort(U1,U2,W')) - d)_+ .

## 3. The law of the six numbers

For shell numbers l: {T1 >= l} = {N_o(l-1) = 0}, {T2 >= l} = {N_o(l-1) <= 1}, and for l <= k:
{W >= l} = {T3 >= l} = {N_o(l-1) <= 2}; {W >= k+1} and {T >= K+2} are empty. Three conditions with radius numbers
i1, i2, i3 are the same as the conditions with i1, max(i1, i2), max(i1, i2, i3) (a ball with at most m points
contains the smaller balls). So every survival probability P(T1 >= l1, T2 >= l2, W >= l3, U1 >= ., U2 >= ., W' >= .)
is a value

    S(i1 <= i2 <= i3; j1 <= j2 <= j3) = P(N_o(i1) = 0, N_o(i2) <= 1, N_o(i3) <= 2, N_y(j1) = 0, N_y(j2) <= 1, N_y(j3) <= 2),

and the probability of one value of (T1, T2, W, U1, U2, W') is the difference over the 64 corners
sum over e in {0,1}^6 of (-1)^|e| P(all six >= value + e). The program adds g times these over all values that can
occur (t1 <= t2; w = k if t2 >= k, else t2 <= w <= k), which is e(d) rewritten as sum over level pairs L of
c(L) S(L), c(L) = sum of (+-) g over the corners that fall on L.

## 4. S in closed form

Let E0 = B(o, rho_i1) u B(y, rho_j1), rows 1, 2 = the shells (rho_i1, rho_i2], (rho_i2, rho_i3] about o, columns
1, 2 the same about y with the j. Outside E0 the union B(o, rho_i3) u B(y, rho_j3) is cut into 8 cells:
(p, q) = row p and column q; (p, 0) = row p outside B(y, rho_j3); (0, q) = column q outside B(o, rho_i3).
With U(i, j) = |B(o, rho_i) u B(y, rho_j)| (and i_1.. for the three numbers), by inclusion and exclusion

    |cell (p, q)| = U(i_(p+1), j_q) + U(i_p, j_(q+1)) - U(i_p, j_q) - U(i_(p+1), j_(q+1)),
    |cell (p, 0)| = U(i_(p+1), j_3) - U(i_p, j_3),      |cell (0, q)| = U(i_3, j_(q+1)) - U(i_3, j_q),

and the 8 cells together have volume U(i_3, j_3) - |E0|. The event of S says: no point in E0; at most 1 point in
row 1 and at most 2 in rows 1 and 2; the same for the columns. The numbers of points in the cells are independent
Poisson numbers, so

    S = exp(-U(i_3, j_3)) Q,     Q = sum over the allowed numbers n of points in the 8 cells of  prod |cell|^n / n! .

Q is summed by the number of points that lie in a row AND a column (cells a = (1,1), b = (1,2), d = (2,1),
e = (2,2)); the points in a row only (c = (1,0), f = (2,0)) and in a column only (g = (0,1), h = (0,2)) are then free
of each other. With

    R00 = 1 + f + f^2/2 + c + c f   (rows free),  R10 = 1 + f  (one point in row 1 used),  R01 = 1 + c + f  (one in row 2 used),

and C00, C10, C01 the same with g for c and h for f:

    Q = R00 C00 + a R10 C10 + b R10 C01 + d R01 C10 + e R01 C01 + a e + b d + (b + d) e + e^2/2 .

(Two such points must not both lie in row 1 nor both in column 1; then the rows and columns are full.) The program
tests this formula against the plain sum over all numbers of points (mode qtest).

U(i, j) = (4 pi/3)(r^3 + q^3) - lens, r = rho_i, q = rho_j, with lens = 0 for d >= r + q, lens = (4 pi/3) min(r,q)^3
for d <= |r - q|, and lens = pi (r + q - d)^2 (d^2 + 2 d (r + q) - 3 (r - q)^2) / (12 d) between (for r = q this is
pi (2r - d)^2 (d + 4r)/12, which is used so that no division by d occurs near 0). The three cases change at
multiples of 1/1000 only, so a cell lies in one case and S is analytic on the closed cell.

## 5. The rule for one cell

Table values and sums X = f + f are thousandths. On the cell (j/1000, (j+1)/1000]: X <= j/1000 gives
(X - d)_+ = 0 and X >= (j+1)/1000 gives X - d. So c(L; d) = (cX(L) - 1000 d cI(L))/1000 with integers cX, cI that do
not depend on d inside the cell (the sums of +- X and of +- 1 over the corners with X > j/1000).

For every L, with dm the middle and u = d - dm: S(L; d) = s0 + s1 u + s2(d) u^2, s0 = S(dm), s1 = S'(dm), and
s2(d) = S''(xi)/2 for some xi in the cell (Taylor). The program carries (value, derivative, half the second
derivative) through all formulas by interval arithmetic, once at the point dm (for s0, s1) and once over the whole
cell (which gives an interval S2 that contains S''(xi)/2 for every xi of the cell). Then

    1000 int_cell d^2 e(d) dd  is in   A0 m20 - 1000 B0 m30 + A1 m21 - 1000 B1 m31 + T m22,

    A0 = sum cX s0, B0 = sum cI s0, A1 = sum cX s1, B1 = sum cI s1,
    T = sum over L of [min, max of cX - t cI at t = j, j+1] * S2(L),
    m20 = int d^2 = dm^2 h + h^3/12,  m30 = int d^3 = dm^3 h + dm h^3/4,  m21 = int d^2 u = dm h^3/6,
    m31 = int d^3 u = dm^2 h^3/4 + h^5/80,  m22 = int d^2 u^2 = dm^2 h^3/12 + h^5/80        (h = 1/1000).

The last term is right because for every d the number sum over L of (cX - 1000 d cI) s2(d) lies in the interval T,
and d^2 u^2 >= 0. Every cell gives an interval; P is the sum, and the upper end is the bound that is used.
The signs of c(L) alternate, so plain intervals over a cell would lose much; with the Taylor form the loss is of
third order in h and the largest width of a cell is 4e-11.

## 6. Rounding

iv.h: rounding mode "down" in every thread, upper ends by negation; exp(-x) from ivexp.h; pi between two
neighbouring doubles. Integers (table values, radii, the coefficients cX and cI) are exact in doubles (the program
works in thousandths). The compiler flags of run_ap.sh are needed. An undefined interval operation stops the
program.

## 7. Result of the run (table table_K20_ov.txt)

| quantity | bound | hexadecimal | side |
|---|---|---|---|
| A | >= 0.846659019618 | 0x1.b17d4a803f35fp-1 | lower |
| P | <= 0.186137251320 | 0x1.7d3586f7e03ecp-3 | upper |
| **A - P** | **>= 0.660521768298** | 0x1.522fe8c247264p-1 | lower |

The program encloses both numbers from both sides: A in [0.8466590196181, 0.8466590196199],
P in [0.1861372323631, 0.1861372513195], so A - P <= 0.660521787257 as well; the width of the result is 1.9e-8.
Time: 11 seconds on 4 threads for the whole run (17 seconds on 1 thread).

## 8. Files

| file | sha256 |
|---|---|
| ap.c | f6ed2f610d109664ce137c1d8fa58512003a61331e7557d90f0bade8dc3d3b53 |
| iv.h | d34e66c517e52554904abf95c705d65613e62d52d312142f2a19e786465aeebf |
| ivexp.h | c51b79821eda00187dedb7734f8ac209d8a9af6a9514c5e0c6b817a8024b8aed |
| run_ap.sh | 6a8060b892efa5054bfc1bcd76653e73d2f7c7266f426c3096ce3a31505a23b9 |
| apmc.c | da7276176d0aafa1752744b30bee8be71d8433d2fc893bafda8583d7fe623d27 |
| table_K20_ov.txt | 135e066f13c7dabf58c3689afdc5aa33a6ba462a4616a87628834348f836b706 |
| run/prog_table_K20_ov.txt | 4d2428ae234788bdf31734c4225a0d8fc0bb460208796c2c15ff2847fb1357f8 |
| run/log_table_K20_ov.txt | 4b6e20ab5de9f910214d1a5131e6afb8bcd2824634b1069f8b44598812b30793 |

Source sum of the run (first 16 hexadecimal digits of the sha256 of ap.c, iv.h, ivexp.h in this order): 62397fab2d23b0cd.

Part lines: run/prog_table_K20_ov.txt, one line for each of the 1700 cells of the distance d (side 1/1000):
`PART j lower upper mid float sum checksum end` with the two ends of 2 pi int_cell d^2 e(d) dd in hexadecimal.
P is the sum of the 1700 lines in the order j = 0 .. 1699 (upper ends added with rounding up). The line of A and the
three RESULT lines are at the end of run/log_table_K20_ov.txt. A run with 1 thread gives the same 1700 lines and the
same three RESULT lines. ../readd.py adds the part lines again in exact arithmetic.

How to repeat: `./run_ap.sh` (gcc 13.3.0; about 11 seconds; a second start reads the progress file and only adds up).

## 9. Cross-checks (floats and simulations prove nothing; they guard against mistakes)

1. Simulation from the definition (apmc.c: Poisson points, true classes with the other point, no volumes and no
   laws; it shares no formula with ap.c), value of e(d) at the middle of a cell:

   | d | ap.c | simulation | samples |
   |---|---|---|---|
   | 0.1005 | 0.5978696 | 0.5978086 +- 0.0000407 | 2e7 |
   | 0.3505 | 0.3488409 | 0.3488736 +- 0.0000378 | 2e7 |
   | 0.5005 | 0.2117808 | 0.2117809 +- 0.0000105 | 2e8 |
   | 0.6505 | 0.1043949 | 0.1044138 +- 0.0000246 | 2e7 |
   | 0.8005 | 0.0409788 | 0.0409832 +- 0.0000048 | 2e8 |
   | 1.0005 | 0.0087559 | 0.0087432 +- 0.0000071 | 2e7 |
   | 1.2005 | 0.0011487 | 0.0011490 +- 0.0000009 | 2e8 |

   Differences in standard errors: -1.5, 0.9, 0.0, 0.8, 0.9, -1.8, 0.4. The same simulation gives
   A = 0.846669 +- 0.000014 (program: 0.846659).
2. The polynomial Q against a brute force sum over the numbers of points in the 8 cells (`ap TABLE qtest`,
   4000 random volume vectors, all four cases): largest relative difference 3.8e-15.
3. A by two ways: [0.8466590196181, 0.8466590196199] and [0.8466590188570, 0.8466590203809]; the class
   probabilities add up to 1 inside the program (it stops if not).
4. Largest width of a cell enclosure: 3.8e-11. The midpoint rule in floats over the same cells gives 0.1861374.
5. 1 thread and 4 threads: the same part lines and results.
6. A simulation with one million points on a torus gives A - P = 0.66039 (noise about 0.0003); the certified value
   is 0.00013 above it, inside that noise.

7. Program 2 (../AP_program2) gives A - P >= 0.6603209613, below the interval [0.660521768298, 0.660521787257] of
   this program, as expected from its coarser rule (about 0.0002). The header iv.h of that program is another version
   of the iv.h here (same basic operations); the rules, the main programs and the routines for exp(-x) are separate.
