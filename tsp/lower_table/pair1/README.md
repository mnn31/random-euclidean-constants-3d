# First pair of programs (paira.c, trib.c)

Lower bounds of the two parts of V(f) for a monotone table, by the rules of NOTE_LOW.md section 6.

| file | what |
|---|---|
| iv.h | interval arithmetic with one rounding mode (downward; upper ends by negation). The same file as in the programs for the 3D Steiner rule |
| ivx.h | enclosures of exp(-x) (Taylor sum with remainder after halving the argument, then squarings), of 4 pi/3 and of a cube |
| paira.c | program A (version paira-2): lower bound of 2 sum_c pi_c f_c - Pair(f) |
| trib.c | program B (version trib-4): lower bound of G(f), the term of the closed triples |
| go.sh | the build and run lines of the logs (there the two sources lie in folders progA1 and progB1 and the tables next to them) |
| checkA.py, checkB.py | tests in floats (numpy), not part of the proof |

Build: `gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp paira.c -o paira -lm`, the same for
trib.c. Both programs stop if the table is not monotone, not complete, or has no line of radii.

## paira.c

Run: `paira table.txt M`. Cells (j/M, (j+1)/M]; M must be a multiple of 20, so that every radius and every sum
and difference of radii is a cell end. `paira table.txt M SHOW j V` prints the bound of one cell and its lower
volumes.

1. pi_c: one pass over the K shells in intervals; sum pi_c f_c as an interval (the lower end is used).
2. For a cell: enclosures of the lens volumes I(a, b) at both ends and of h^2 (so of dI/ds = -pi h^2) over the
   cell; which of the three formulas of a lens holds in the cell is decided with whole numbers. Lower volume
   V^lo_ab by the rule of the note. The shell of the point y is the shell of the upper end of the cell.
3. One pass over the regions with the state (partial class of 0, partial class of y), all numbers rounded up,
   with upper bounds of the four Poisson probabilities of the mean V^lo_ab.
4. Cell value (2 pi/3)(s_1^3 - s_0^3) times the sum of state weight times (f + f' - s_0)_+, rounded up.

Tests (`checkA.py table_K2.txt paira 400`, log `../logs/checkA_K2_M400.log`): pi_c against a list of all
count vectors of the shells; 19 cells: the cell value equals, to 1e-9, the same sum computed by listing all
4^8 count vectors with the program's lower volumes, it is above Phi at both ends of the cell, and the lower
volumes are below V_ab at 41 points of the cell; the two cells that start at a radius use the shell of the
upper end (the value just below the radius, with the other shell, is 2 to 5 times smaller, so the wrong shell
would show). Pair by enumeration and a Gauss rule: 0.16979432; the program is 0.73 cell widths above it at
M = 200, 800, 3200 and 12800 (`../logs/paira_K2.log`).

## trib.c

Run: `trib table.txt LMIN LMAX TAU [checkpoint]`. Other modes (one triangle, one box) are listed at the head
of the source. Lengths inside the program are in units of 1/20: the radii are whole numbers and all box ends
are exact doubles.

1. Unit cells [i, i+1] x [j, j+1] x [k, k+1] (units of 1/20) with i <= j <= k, multiplicity 6, 3 or 1 over 6.
   Each is split in 8 down to depth LMIN; below that a box is split again if it is cut by the triangle
   inequalities, or if its mass times 2^-depth is above TAU, down to depth LMAX. Boxes that are still cut at
   LMAX are left out. Any splitting rule is valid: every leaf is a lower bound, and H >= 0.
2. First part, in a box: shells of the sides (of their upper ends), g_lo(t) with the upper ends of the sides
   (exact, in units of 1/1000), its third difference d(u); for d(u) > 0 an upper bound of the union volume at
   the upper corner (sides and radii at their upper ends), for d(u) < 0 a lower bound at the lower corner; exp
   enclosed.
3. Second part (the sides inside a box, NOTE_LOW.md section 6): the sets E_t as masks (array EM), the third
   differences of their indicators (dE), the seven sums Q_E (q2) with the same exponentials, and the weight
   8 pi^2 (mult/6) a_0 b_0 c_0 h^4 / 20^7 (w2). Printed separately. NOPART2=1 switches it off.
4. Union of three balls at a corner: balls and lenses in closed form; the triple intersection is a lens in
   closed form if one ball lies in another one, and otherwise comes from 24 slices with the Brunn-Minkowski
   bounds of the note (chords below, tangents above; the end value of a tangent uses the lower width of the
   slice when the slope is negative); arccos from a table of 262,145 enclosed cosines. Compile with -DNT=48
   for 48 slices. Two comments in the source say "as in corner_rej2w.c": that is a program of the 3D Steiner
   rule from which the lens and cosine routines were taken.
5. With the environment variable NOTHM=1 the union volume is bounded over a whole box without the quoted
   theorem on moving balls (interval sides in the same slice bounds): a comparison only.

Tests (`checkB.py table.txt trib n [cases [nodes]]`, logs `../logs/checkB_K2.log`, `../logs/checkB_K6.log`,
`../logs/checkB_K10.log`; the last one with 30 triangles, 5 box cases and 2 Gauss nodes per side):

- T and U of the program against a Gauss rule on the slices at random triangles with radii from the table;
  the cases with a ball inside another one also against the closed form.
- U at larger sides minus U at random pairs of triangles: never below -3e-8 (noise of the Gauss rule).
- H(a, b, c) of the program (lower and upper value at a box of width 0) against the law of the three shells by
  inclusion and exclusion, without the survival form.
- Boxes, with a side interval that starts at a radius and others: first part <= first and second part <= the
  integral of 8 pi^2 a b c H over the box by a Gauss rule.
- Small table (K = 2): `../logs/trib_K2.log`, with and without the second part, at three box sizes.

## Versions

- paira-1 to paira-2: tables with up to 10 radii; the program stops if the table has no line of radii; the
  printed upper bound of Pair has one unit of the twelfth decimal added (the print rounds down). No computed
  bound changed: the table with 6 radii gives the same A_lo.
- trib-2 to trib-3: the end value of a tangent uses the lower width of the slice when the slope is negative
  (before, the upper width was used, which is not an upper bound for a negative slope; no printed digit of
  the test runs changed).
- trib-3 to trib-4: tables with up to 10 radii; stop without a line of radii; a ball inside another one in
  closed form; the second part; the number of slices as a compile option; TAU and the sums in the checkpoint
  as hexadecimal numbers, with the version and the number of slices in every line.

The programs print lower bounds with the rounding mode downward, so the printed decimals are rounded down;
the checkpoint of trib.c has one line per unit cell with the two sums as hexadecimal doubles.
