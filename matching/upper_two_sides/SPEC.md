# Specification: the matching rule in space with columns that share boxes in both directions

Version 2c, 1 January 2027 (the version both programs were written for; 2a to 2c changed wording only).

This text is written so that a second program can be made from it separately. The rule inside a column, the
look, the moves with four points, the weights, the prices that cancel, the one-layer map and the integer
potential are those of the proof note of Yi Yuan Yang for the constant in space
(github.com/Paul4912/space-matching-bound, PROOF.md at f30ca758; below "the note"); the look is the one of our
request 1720 at teorth/optimizationproblems, which they credit. New here is only the second stream of shared boxes (between slabs). The proof
is in PROOF.md. No code of the note's repository is to be used.

## 1. Input

**Geometry file.** First line: `NB dz unit A`. Then NB lines, one box of a layer each, in the order of the scan:

    x0 y0 z0 wx wy kind group

All lengths are divided by `unit`. The rectangle is [x0, x0+wx] x [y0, y0+wy], its boxes are
[z0 + t dz, z0 + (t+1) dz]. `kind`: 0 own, 1 in-y, 2 out-y, 3 in-x, 4 out-x. `group`: 1, 2, ... in the order of
the scan for the shared boxes of each kind, 0 for own boxes. The file of version 2 is `space_v2.txt` (24 boxes,
A = 5, whole numbers in units of 1/400; every group is one box; two groups a layer in each stream; cell
p_x x p_y = 794 x 892, dz = 194, shift of the y stream (892, z -100), of the x stream (794, z -20);
sha256 of the file in `SHA256SUMS`). A program must check the geometry itself:
the in-y boxes moved by one vector (0, p_y, z_y) are the out-y boxes with the same group numbers, the in-x boxes
moved by one vector (p_x, 0, z_x) are the out-x boxes with the same group numbers, and the boxes that are not
in-boxes have the total area p_x p_y and tile the plane under the lattice of (p_x, 0) and (0, p_y)
(`geometry_check.py` does this test with whole numbers).

**Numbers.** Weight limit W; weights (w_1..w_A) = (4,5,6,7,8); prices: m^y for each group of the y stream and
m^x for each group of the x stream (version 2: as integers in units of 2^-24, m^y = 1008309 for both groups
of the y stream and m^x = 956301 for both groups of the x stream, about 0.0601 and 0.0570; M = 3929220); bits looked ahead: 3 for each stream; parts of the look: 4 x 4 x 2
(x, y, z); parts for the moves with four points: 2 x 2 x 2.

## 2. Ages, sets, states

A *step* is the turn of one box; the steps of a column are numbered layer by layer, in a layer in the order of
the file. The *age* of a waiting point is the number of steps since its accounted box was scanned,
1 <= age <= D = NB A. At the step for box number b (0 <= b < NB) a point of age g has its accounted box at file
position (b - g) mod NB, and k = ceil((g - b) / NB) layers back (k = 0 if g <= b). An age g has the weight
w_i with i = ceil(g / NB). A *set* G is a set of ages with weights adding up to at most W.
(Count of sets for NB = 24, A = 5: 14,205 for W = 13; 185,423 for W = 17; 3,867,753 for W = 22;
12,248,679 for W = 24, as in the note.)

A *state* before a step is (G, b^y, b^x): b^y = (b^y_0, b^y_1, b^y_2) are the records of the next three in-y
groups that are not finished yet, in the order of the scan (1 = the column below left the group), and b^x the
same for the in-x groups (1 = the column of the slab before left it). 64 patterns of bits.

## 3. The step for box Q (number b)

1. **Set with a point of age D** (its accounted box is Q's rectangle, A layers back). Either *carry*: pay dz,
   the age becomes D - NB; allowed if G has no age D - NB. Or *look at it*: the one look of point 4 with p this
   point and q another waiting point. Then go on with the set that is left, at the same box.
2. **Open or not.** Own: open. In-y, in-x: open if the first bit of its stream is 1, else do not open.
   Out-y, out-x: choose to open, or to leave and pay the price of the group.
3. **If opened**: with v = volume of the box and x = (1 - exp(-2v)) / 2 (the chance of an odd number of
   points), pay c(Q,Q) (v - x) / 2 for the pairs inside; with chance x one point is left and is at hand with
   the waiting points (as age 0).
4. **One move** with the points at hand (also if the box was not opened):
   - nothing;
   - *one look*: min over p of [ mean over the 32 parts s of p of min over q != p of ( c_s(p,q) + after(all but p, q) ) ];
   - *four*: min over four points of [ mean over their parts (8 each) of the smallest of the three sums of two
     distances d ] + after(all but these four);
   - *chain*: min over p of mean over s (8 parts) of min over q of mean over t (8 parts) of the smaller of
     d_st(p,q) + after(all but p, q) and min over r, u of ( h_s(p,r) + h_t(q,u) + after(all but p, q, r, u) ).
5. **after(S)**: all ages of S go up by one (the new point gets age 1). If the weights add up to at most W, it is
   the value of the next step at this set. If not, it is the minimum over pairs i, j of S of
   c(P_i, P_j) + after'(S without i, j), where after' is the same rule applied to the smaller set (so blind
   matches go on until the set is light enough; the boxes are those at this step).
6. **At the last box of an in-group** of a stream the bits of that stream move on, and this happens BEFORE the
   moves at that box are chosen (after the oldest point of point 1, if there is one): (b_0, b_1, b_2) becomes
   (b_1, b_2, e) with the new bit e, which is told to the rule, and (1 - e) times the price of the group that
   became visible is paid. Whether this box is opened is still decided by the old b_0. The group that becomes
   visible is the one three groups after the present group in the order of the scan of its stream (with two
   groups a layer this is the other group: of the next layer after the first group of a layer, of the layer
   after that after the second).

Costs (all for independent uniform points): c_s(P,Q): p in part s of box P (4 x 4 x 2 parts, numbered
s = (a 4 + b) 2 + c with a, b, c the part in x, y, z), q in Q; d_st(P,Q): p in part s and q in part t (2 x 2 x 2
parts, numbered 4 a + 2 b + c); h_s(P,Q) = mean over t of d_st(P,Q); c(P,Q) = mean over s of c_s(P,Q).

## 4. The one-layer map

Let phi >= 0 be a function of the state before a layer. V after the last box is phi. Going backwards, with
"best" = the smallest of the moves of point 4, even = best for the waiting points, odd = best with the new point,
open = (1 - x) even + x odd + c(Q,Q)(v - x)/2, stay = even, all with the values after this step:

- own: V = open.
- out-group g of a stream (one box): V = min( open, m_g + stay ).
- in-box, bits b of its stream with first bit b_0: Z = open if b_0 = 1, stay if b_0 = 0.
  V(G, b, other) = max over e in {0,1} of [ Z at the bits (b_1, b_2, e) + (1 - e) m_i ] (i as in point 6).
- then, for the sets with a point of age D, in any order that has the needed sets ready:
  V(G) = min( dz + V(G with D replaced by D - NB) if allowed, best look at the oldest point with V of the sets
  without it at the same box ).

R' = max over all states of (V before box 0) - phi. M = sum of the prices of all groups of one layer.
p_x, p_y from the geometry. **Bound: C <= (R' - M) / (p_x p_y dz).** Any phi >= 0 gives a valid bound; phi is
found by repeating the map and subtracting the smallest value (for speed: sweeps with the one look only first,
and tables lifted from a smaller weight limit, where a set that is too heavy takes the cheapest blind matches).

(If a later version has groups of more than one box: the choice for an out-group is made at its first box and
holds for all its boxes, so between them the state also says which; the bits of an in-stream move on after the
LAST box of the group, and Z is taken by b_0 at every box of the group.)

## 5. Rounding (for the two programs that are to prove a value)

As in section 6 of the note, which is theirs:

- potentials are integers in units of 2^-24; prices are integers in the same unit;
- every table entry (c_s, d_st, h_s, c, and c(Q,Q)(v - x)/2) is an upper bound of the true mean, rounded up.
  The two programs use different rules for the tables. Allowed: the distance is convex in each coordinate
  difference, and the density of the difference of two uniform coordinates is linear between its corners, so
  chord sums on a grid that contains the corners, and trapezoid sums of the positions, are upper bounds.
  Square roots are rounded up by exact integer tests;
- x and 1 - x are each replaced by an upper bound (from partial sums of the exponential series); since all
  values are >= 0 this keeps `open` an upper bound;
- means over parts: the sum divided by the number of parts, rounded up;
- a move may be left out (this can only raise a value), but the second program leaves nothing out;
- work may be skipped where this changes no value. Program 1 skips a partner, an option of the chain move or a
  point in one case only: when its least cost over the parts plus its value after is above the largest cost over
  the parts plus the value after of another one, for every pattern. Then it can never give the minimum. From its
  third build on it also leaves out a partner or an option at one part (or pair of parts) when another one is
  at least as good there for every pattern: cost_2 - cost_1 >= max over the patterns of (after_1 - after_2); if
  one is left, its term is cost + after, without a minimum. With the skipping switched off (NOPRUNE) program 1
  gives the same integers (`logs/build_tests.txt`);
- a minimum that starts at a large cap must never end at the cap: both programs stop if it does;
- the claim belongs to exactly the table phi that is saved (section 7): each program reports the largest rise R'
  of its own one-layer map on that table and the bound (R' - M) / (p_x p_y dz) in exact rational arithmetic,
  rounded up. The claim is the larger of the two bounds.

## 6. Test values (program 1, `space1.c`: integers, everything rounded up, chord sums with 80 cells an axis)

Geometry `space_v2.txt`, prices 1008309 (y) and 956301 (x), M = 3929220, three bits for each stream, look
4 x 4 x 2, weights (4,5,6,7,8). Bound = (R' - M) 400^3 / (2^24 794 892 194), rounded up.

| weight limit | sets | moves | sweeps | range of the rises in the last sweep (units of 2^-24) | bound from the largest rise | file |
|---|---|---|---|---|---|---|
| 13 | 14,205 | one look only | 14 | [18619242, 18619259] | 0.4078457492 | `logs/test13_look.txt` |
| 13 | 14,205 | all | 12 + 8 | [18609527, 18609536] | 0.4075758054 | `logs/test13_all.txt` |
| 17 | 185,423 | all | 12 + 7 | [18254046, 18254167] | 0.3977095460 | `logs/stage17.txt` |

The rise depends on the table phi it is taken for, so a second program gets these digits only from the same
table. What must agree without the table is the limit: after enough sweeps the range closes, and the ranges of
two right programs overlap up to the difference of their tables of distances (program 1 against a float program
with Gauss rules: 0.4078457 against 0.4078334 at limit 13, look only, so about 0.00001).

Checks of program 1 that anyone can repeat: (1) Yang's geometry (`space_yang.txt`, their price 922746, one
stream, 8 patterns): 185,423 sets at W = 17, and 0.4021615169 after 14 + 4 sweeps (`logs/yang17.txt`), against
their certified 0.4023130802 and their second program's 0.4023053934. (2) In the float study program the same
boxes named as the x stream give the same value to all digits (0.4155090 at W = 13, look only), and (3) Yang's
two groups split over the two streams with two bits each give the value of one stream with four bits to all
digits (0.4149641 at W = 13, look only).

## 7. The table, and what the second program has to do

The table phi of program 1 is a file: two 8-byte integers (number of sets n, number of patterns 64), then for
every set 64 values of 4 bytes (signed, little-endian, units of 2^-24, all >= 0).

- *Order of the sets.* A set is the increasing list of its ages g_1 < g_2 < ... (ages before box 0 of a layer,
  1 <= g <= 120). The sets come in the order of this recursion: write the present list; then for g = (last
  age) + 1, ..., 120 in this order, as long as the weights still add up to at most W, go on with the list
  extended by g. (So the empty set is first, then {1}, {1,2}, ...: lexicographic order, a list before its
  extensions.)
- *Number of a pattern.* p = b^y_0 + 2 b^y_1 + 4 b^y_2 + 8 b^x_0 + 16 b^x_1 + 32 b^x_2 (b_0 is the record of the
  next in-group of the stream that is not finished).

The second program reads this table as phi, does ONE application of the one-layer map of section 4 with all
moves and its own tables of distances, and reports the largest and the least rise of V_0 - phi over all
n x 64 states, and the bound (R' - M) 400^3 / (2^24 794 892 194) rounded up, in exact arithmetic. It must not
use the tables of distances, the order of work or the skipping of program 1. The claim is the larger of the
two bounds.

## 8. Memory and time (weight limit 24: 12,248,679 sets, 783,915,456 states)

- One table of 4 bytes a state is 3.14 GB. Program 1 holds three (phi, and two for the steps of a layer):
  9.4 GB, plus 0.9 GB for the index of the sets.
- A second program needs two tables only: the values after the present box and before it (6.3 GB). phi is
  needed at the start (read it into the first of them) and at the end (read the file again, set by set, while
  taking the largest rise). With the index of the sets: about 7.2 GB.
- One box needs the values after it for all sets, so the two tables cannot be cut down to one without writing
  to disk.
- Time of one application with all moves on 4 cores (`logs/stage24.txt`): 4 hours with the second build of
  program 1, about 1.6 hours with the third.

## 9. Not in this version

The two-step price of Yang's planar note (measured with a float program: worse in space); more than three bits;
finer parts for the look (4 x 4 x 4 or 6 x 6 x 2 parts give 0.00017 at limit 17 in Yang's geometry, 6 x 6 x 4
gives 0.00034, at two to four times the time).
