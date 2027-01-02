# An upper bound for the matching constant in space (constant 113b): columns that share boxes in two directions

Manan Gupta, 2 January 2027. Computer-assisted, not peer reviewed.

## 0. Statement and credits

Let L_n be the least total length of a matching of n independent uniform points of the unit cube (all points
matched, all but one if n is odd). L_n / n^(2/3) tends to a constant C (the constant 113b of the page); C is
also the least matching length per point of a Poisson process of intensity 1 in space.

**Statement.** C <= 0.3907596674. In detail: C <= (R' - M) / (p_x p_y dz), where p_x, p_y, dz, M are the
numbers of the layout and the prices of section 8, and R' is the largest rise of the one-layer map of section 6
on a stored table phi >= 0 (sections 1 to 7 prove this for every such table). Section 9 gives R' from two
programs, each on its own table; the number stated is the larger of their two bounds.

**Credits.** The method is that of the proof note of Yi Yuan Yang for this constant
(github.com/Paul4912/space-matching-bound, PROOF.md at f30ca758; "the note"). The rule inside a column (oldest
point first, carry or look), the moves with four points, the weights of the ages, the prices that cancel, the
one-layer map and the integer potential are theirs; their certified value is 0.3934001066. Ours are the look
(the one of request 1720 at teorth/optimizationproblems, which they credit) and the one new step of this
text: a column shares boxes with the column of the NEXT SLAB as well, with a second stream of bits and prices.
This text is self-contained: it states the whole rule and proves every step that it uses, also those that are
in the note.

Taken as known: the almost sure limit of L_n / n^(2/3), and that any N points in a cube of side L have a
matching (all but one if N is odd) of length at most K_0 L (N^(2/3) + 1), K_0 a constant.

## 1. Boxes, columns, slabs

A *cross-section* is a finite list of NB rectangles in the (x,y) plane, each with a z offset; over rectangle r
stand the boxes r x [z_r + t dz, z_r + (t+1) dz], t an integer. *Layer* t of a column is the set of its boxes
with index t. Each rectangle has one of five kinds: *own*, *in-y*, *out-y*, *in-x*, *out-x*. There are two
vectors T_y = (0, p_y, z_y) and T_x = (p_x, 0, z_x), p_x, p_y > 0, such that

- (G1) the in-y rectangles moved by T_y, with their offsets, are exactly the out-y rectangles, and the in-x
  rectangles moved by T_x are exactly the out-x rectangles;
- (G2) the rectangles of kind own, out-y and out-x, moved by all vectors (k p_x, j p_y), j and k integers, tile
  the plane: their interiors are disjoint and they cover it.

*Column (j,k)* is the cross-section moved by j T_y + k T_x; *slab k* is the set of the columns (j,k). By (G1)
the out-y boxes of column (j,k) are the in-y boxes of column (j+1,k), and the out-x boxes of column (j,k) are
the in-x boxes of column (j,k+1), layer by layer (T_y and T_x carry layer t to layer t). By (G2) every box of
space is an own box of exactly one column or an out-box of exactly one column; in the second case it is also
an in-box of exactly one other column (the neighbour just named) and of no third one, because an in-box of any
column is an out-box of its neighbour and the out-boxes are tiles. One layer of one column adds the volume

    v = p_x p_y dz                                                            (1.1)

(the area of a cell of the lattice of (G2) times dz; also the sum of the volumes of the boxes of one layer
that are not in-boxes).

Shared rectangles are collected in *groups*, numbered for each stream (y or x) in the order of the scan. In the
layout of section 8 every group is one box and each stream has two groups a layer.

## 2. Ages, weights, sets

The boxes of a column are scanned layer by layer, in a layer in the order of the list. A *step* is the turn of
one box. The rule keeps *waiting points*: a waiting point has an *accounted box*, a box of the column, and its
*age* is the number of steps since that box was scanned, 1 <= age <= D = NB A (A a fixed number of layers). At
the step for box number b a point of age g has its accounted box at list position (b - g) mod NB,
ceil((g - b) / NB) layers back. An age g has the *weight* w_i, i = ceil(g / NB), with fixed weights
w_1 <= ... <= w_A. A *set* G is a set of ages whose weights add up to at most the weight limit W (so a box
holds at most one waiting point, and the number of waiting points is at most W / w_1).

A *state* before a step is (G, b^y, b^x): b^y = (b^y_0, b^y_1, b^y_2) are the records of the next three in-y
groups of the column that are not finished, in the order of the scan (1 = the column (j-1,k) left the group,
0 = it opened it), and b^x the same for the in-x groups and the column (j,k-1).

## 3. The rule

**Order.** Slab 1 is worked off completely, then slab 2, and so on. In a slab, column 1 is worked off
completely, then column 2, and so on.

**Costs.** For boxes P, Q of the cross-section (Q possibly some layers above or below P) and independent
uniform points p in P, q in Q: c(P,Q) is the mean distance; c_s(P,Q) the mean distance given that p lies in
part s of P (P cut into 4 x 4 x 2 equal parts); d_st(P,Q) the mean distance given that p lies in part s and q
in part t (2 x 2 x 2 equal parts each); h_s(P,Q) the mean of d_st over t.

**The step for box Q.**

1. *Oldest point.* If G has a point of age D: either *carry* it (pay dz; its accounted box becomes the box one
   layer on, its age D - NB; allowed if G has no age D - NB), or *look at it*: the one look of point 4 with p
   this point. Then go on with the set that is left, at the same box. (One of the two is always possible: if
   the age D - NB is taken, G has two points, so the look has a partner.)
2. *Open or not.* Own box: open. In-y (in-x) box: open if the first bit of its stream is 1, that is if the
   earlier column left the group; else do not open. Out-y (out-x) box: at the first box of a group the rule
   chooses to open the group, or to leave it and add its price (section 5).
3. *If opened,* the rule is told the number N of points in Q. The points are numbered in an order that does not
   depend on their positions and matched 1-2, 3-4, ...; each pair is paid c(Q,Q) on average. With v the volume
   of Q the mean number of pairs is (v - x)/2, x = (1 - exp(-2v))/2 being the chance that N is odd. If N is
   odd the last point is at hand, with accounted box Q.
4. *One move* with the points at hand (the waiting points and, if there is one, the new point; also if Q was
   not opened):
   - *nothing*;
   - *one look*: choose p; be told the part s (of 32) of p; choose q; match p with q, cost c_s(P,Q) on average;
   - *four*: choose four points; be told the part (of 8) of each; match them in the best of the three ways,
     cost the sum of the two d;
   - *chain*: choose p; be told its part s (of 8); choose q; be told its part t (of 8); then either match p
     with q, cost d_st(P,Q), or choose two more points r, u that are not looked at and match p with r and q
     with u, cost h_s(P,R) + h_t(Q,U).
5. *After the move* all ages go up by one (a new point gets age 1). If the weights now add up to more than W,
   pairs of points are matched without a look (a *blind match*, cost c(P_i, P_j)) until they do not.
6. *Bits.* At the last box of an in-group of a stream the bits of that stream move on, after the step for the
   oldest point and BEFORE the moves at that box are chosen: (b_0, b_1, b_2) becomes (b_1, b_2, e), the new bit
   e is told to the rule. Whether this box is opened is still decided by the old b_0.

The rule is told the number of points of a box when it opens it, what the looks tell, and the records of the
earlier columns. It is never told a position. When a column ends, its waiting points are left unmatched.

All choices are taken so as to minimise the value of section 6.

## 4. The rule is a rule: Lemmas A and B, and the length

**Lemma A (both streams of bits are fixed).** When column (j,k) starts, the columns (j-1,k) and (j,k-1) are
finished. So the record of which in-y groups of column (j,k) were left by (j-1,k), and which in-x groups were
left by (j,k-1), is a function of what the rule was told before column (j,k) started.
*Proof.* (j-1,k) comes before (j,k) in slab k. (j,k-1) lies in slab k-1, and all of slab k-1 is finished
before slab k starts. Leaving or opening a group is a decision of the rule, and the rule decides from what it
was told. QED

**Lemma B (fresh boxes, uniform waiting points).** At every moment, given everything the rule has been told so
far (in all columns; the records of Lemma A are functions of this), the waiting points of the present column
are independent and uniform in their accounted boxes, and the contents of the boxes that no column has opened
are independent Poisson point sets of intensity 1, independent of all that was told and of the waiting points.
*Proof.* Induction over the steps of the whole run. At the start nothing is told and the boxes, which have
disjoint interiors by (G2), hold independent Poisson samples.
*A decision* (open or leave a group, which move, which point to look at) is a function of what was told.
*Opening a box.* The box was unopened, so its content is a fresh sample. Given N the points are independent
and uniform, and exchangeable; the pairs are formed by numbers, so the left point, if any, is uniform and
independent of the pairs and of everything else.
*Looks.* What is told depends only on positions of points that all leave in this move: in the one look p is
seen and leaves with q; in "four" all four are seen and leave; in the chain p and q are seen, and either p, q
leave or p, r, q, u leave. So no point that stays has ever been seen, and the points that stay are as before.
A point seen to lie in a part is uniform in that part, and the named points stay independent of each other.
*Carry.* A shift of the accounted box, decided from the past.
*Leaving a group* is decided at its first box from the past only, without opening it, and so tells nothing
about the content. *Skipping a group* is decided from the record of Lemma A.
*Each box is opened at most once.* An own box lies in one column only. A shared box lies in exactly two
columns, the earlier one as out-box and the later one as in-box: if the earlier one opened it, the later one
skips it; if the earlier one left it, it is still unopened and fresh when the later one reaches it, because no
third column contains it. QED

**Costs.** By Lemma B every cost of section 3 is the mean distance of independent points, each uniform in its
accounted box or in the part it was seen in: c_s for the look, d_st and h_s in "four" and the chain, c for a
blind match and for the pairs inside a box.

**Lemma L (true length).** The total length of the edges made is at most the total paid without the prices
(distances between accounted positions, plus dz for every carry).
*Proof.* The accounted position of a point is its true position moved by dz in z for each of its carries, all
in the same direction. For an edge between p and q the triangle inequality gives
|p - q| <= |p' - q'| + dz (number of carries of p) + dz (number of carries of q), with p', q' the accounted
positions at the moment the edge is made; each carry is paid dz. QED

## 5. Prices, and Lemma C

Fix prices m^y_g >= 0 for the groups g of the y stream and m^x_h >= 0 for the groups h of the x stream; let
M_y, M_x be the sums over the groups of one layer and M = M_y + M_x. In the accounts of a column we add

- m^y_g whenever the column leaves group g of its out-y boxes, and whenever group g of its in-y boxes was
  opened (not left) by column (j-1,k);
- m^x_h whenever the column leaves group h of its out-x boxes, and whenever group h of its in-x boxes was
  opened (not left) by column (j,k-1).

The prices are numbers in the accounts only; nobody pays a length for them.

**Lemma C (the prices cancel, face by face).** Let a region consist of the columns (j,k), 1 <= j <= J,
1 <= k <= K, each with its own window of layers, and let T be a number such that at least T layers lie in the
windows of both columns across every face between two columns of the region. Then

    (all prices added in the region) >= (J-1) K T M_y + J (K-1) T M_x >= M J K T - M (J + K) T'          (5.1)

for every T' >= T.
*Proof.* A shared group has the same layer number in both of its columns. For a y-group that is an out-group
of (j,k) and an in-group of (j+1,k), in a layer that lies in both windows, exactly one of two things happens:
(j,k) leaves it and adds its price; or (j,k) opens it, and (j+1,k) adds its price. So the two columns together
add exactly its price. The same holds for an x-group shared by (j,k) and (j,k+1). All other additions are
>= 0. There are (J-1) K faces in y and J (K-1) faces in x, each with at least T common layers. QED

## 6. One layer backwards, and Lemma D

Let phi >= 0 be any function of the state before a layer starts. Going backwards through the boxes of a layer
from V = phi, define V before each box from the values after it. For a box Q and the values after it, let
best(S) be the least, over the moves of point 4 for the points S at hand, of the mean cost of the move plus the
value after it (the value of the next step at the set that is left, with ages up by one; if that set is too
heavy, plus the cheapest blind matches), and

    even = best(waiting points),  odd = best(waiting points and the new point),
    stay = even,  open = (1 - x) even + x odd + c(Q,Q) (v - x)/2 .

- own box: V = open;
- out-group (one box): V = min(open, price of the group + stay);
- in-box, last box of its group, bits b of its stream: V(G, b, other stream) = max over e in {0,1} of
  [ Z at the bits (b_1, b_2, e) + (1 - e) m_i ], with Z = open if b_0 = 1 and Z = stay if b_0 = 0, and m_i the
  price of the group whose bit is e (the group three groups on in its stream);
- then, for a set with a point of age D: V = the cheaper of dz + V(the set with D replaced by D - NB), if
  allowed, and of the best look at the oldest point with the values V of the smaller sets at the same box.

Let V_0 be the value before the first box of a layer, and R' = max over all states of V_0 - phi.

**Lemma D (one column).** Whatever the columns (j-1,k) and (j,k-1) have left, a window of at most T' layers
of column (j,k) satisfies

    E[paid and priced in the window | the past] <= T' R' + phi(start) + 3 M .

*Proof.* Given the past the bits of both streams are fixed numbers (Lemma A). The rule takes the minimising
choices. By Lemma B and the costs of section 4 the mean of (paid and priced in a step) plus (value after) is
at most the value before: for an own box and an out-box this is the definition of V. At the last box of an
in-group V is the maximum over e of Z at the new bits plus (1 - e) m_i, and Z is a minimum over the moves taken
with the new bits; the rule knows the true e before it chooses its moves, and the true e is one of the two.
For a set with a point of age D the step for the oldest point is chosen before e is shown; V is then the
minimum over that step of the maximum over e, which is at least what the rule gets for the true e. Over a layer
the mean of (paid and priced) + phi(after) is at most V_0 <= phi + R'. Add up the layers and use phi >= 0.
The price for a bit is counted when the bit is shown, three groups of its stream before the group is reached.
So at the start of a window the first three groups of each stream are not counted by the map: at most
3 m^y + 3 m^x <= 3 M is added by hand. At the end of the window prices are counted for up to three groups of
each stream beyond it, which only raises the left side. QED

From (5.1) and Lemma D, for the region of Lemma C with windows of at most T' layers:

    E[total paid] <= J K T' (R' - M) + M J K (T' - T) + M (J + K) T' + J K (max phi + 3 M).      (6.1)

Put R = R' - M.

## 7. From columns to the constant

Take the cube [0,L]^3 and a Poisson process of intensity 1. A column *meets the cube in (x,y)* if one of its
boxes that are not in-boxes does. Let the slabs k = 1..K and the columns j = 1..J be those that meet the cube in
(x,y), and add the slab k = 0 and the columns j = 0, which lie before the cube: then every in-box of a column
that meets the cube is an out-box of a column of the region. K = L / p_x + O(1), J = L / p_y + O(1); with the
added columns J + 1 and K + 1 stand in place of J and K, which changes every term below by O(L^2) only.

Column (j,k) is moved in z by j z_y + k z_x against column (0,0), so the window of a column is chosen column by
column: the layers in which some box of the column, in-boxes included, meets 0 <= z <= L. A window has
L / dz + O(1) layers; let T' be the largest of these numbers. T_y and T_x carry layer t to layer t and
|z_y|, |z_x| are fixed, so the windows of two neighbours differ by O(1) layers, and T = T' - O(1) in Lemma C.
A group of an in-stream in a layer outside the window of the earlier column counts as opened by it and is
skipped: such a box lies outside the cube, because it is a box of a layer of the earlier column outside that
column's window. This changes the prices by O(1) groups a column, inside the last term of (6.1). So

    E[total paid] <= (L^3 / v) R + O(L^2),                                       (7.1)

since J K T' v = L^3 + O(L^2) by (1.1) and the three other terms of (6.1) are O(L^2).

Keep the edges with both ends in the cube; by Lemma L their total length is at most the total paid. The points
of the cube without a kept edge are:

- partners of points outside the cube, and points of boxes that stick out of the cube: the boxes used that are
  not inside the cube have a total volume O(L^2), in the x direction, in the y direction and in the z direction
  (first and last layers of every window);
- points waiting when a column ends: at most W / w_1 a column, and there are O(L^2) columns;
- points in boxes that nobody opened: the out-y groups left by the last column of each slab and the out-x groups
  left by the columns of the last slab, O(L^2) boxes together. The in-boxes of the first column of a slab and of
  the first slab, which were skipped, lie outside the cube (they are tiles of columns that do not meet it). An
  out-group that a column leaves in a layer outside the window of the next column is never opened, but lies
  outside the cube: it is a box of a layer of the next column outside that column's window.

So their mean number is O(L^2), and by the bound K_0 L (N^(2/3) + 1) and Jensen they can be matched among
themselves at a mean cost O(L^(7/3)). Hence the least matching of the Poisson sample in the cube has mean
length at most L^3 R / v + o(L^3).

*From the Poisson sample to n points.* Scale the cube to side 1 and put n = L^3; let N be Poisson with mean n.
For point sets A, B of the unit cube, L(A u B) <= L(A) + K_0 (|B|^(2/3) + 1) + 2 and
L(A) <= L(A u B) + K_0 ((|B| + 1)^(2/3) + 1). So |E L_N - E L_n| = O(E |N - n|^(2/3) + 1) = O(n^(1/3)), and
E L_n / n^(2/3) tends to C because L_n / n^(2/3) tends to C almost surely and is bounded. Hence

    C <= R / v = (R' - M) / (p_x p_y dz).                                        (7.2)

Any phi >= 0 gives a valid bound; the table phi only decides how good it is.

## 8. The layout, the numbers, the rounding

**Layout** (file `space_v2.txt`, whole numbers in units of 1/400). 24 boxes a layer: a row of two in-y boxes
(397 x 136 each) over 0 <= x <= 794; then four rows of four own boxes (widths 173, 157, 141, 173; heights 210,
189, 168, 189) between two side boxes that are each two rows high (150 wide; in-x at the left, out-x at the
right); then the row of the two out-y boxes. p_x = 794, p_y = 892, dz = 194, T_y = (0, 892, -100),
T_x = (794, 0, -20); v = 794 * 892 * 194 / 400^3 = 2.1469. Only 4 of the 24 boxes are in-boxes. (G1) and (G2)
are checked by the programs in whole numbers (the shifts; equal area; no overlap under the lattice).

**Numbers.** A = 5, D = 120; weights (4, 5, 6, 7, 8); weight limit W = 24: 12,248,679 sets, times 64 patterns
of bits. Prices in units of 2^-24: 1008309 for each of the two y groups, 956301 for each of the two x groups;
M = 3929220.

**Rounding.** Everything that enters the bound is an upper bound in whole numbers:

- potentials and prices are integers in units of 2^-24;
- every table of mean distances is rounded up. Program 1: the distance is convex in each coordinate difference
  and the density of the difference of two uniform coordinates is linear between its corners, so chord sums on a
  grid that contains the corners are upper bounds; weights exact integers, square roots rounded up by exact
  integer tests, every division rounded up;
- x and 1 - x are each replaced by an upper bound, and the pair cost c(Q,Q)(v - x)/2 by an upper bound; since
  even, odd >= 0 this keeps `open` an upper bound. Program 1 forms them in extended precision with a margin;
  the 24 values are printed (`logs/xu_values.txt`) and checked against exact enclosures from the exponential
  series (`xu_check.py`: all above the exact values);
- means over parts: the sum divided by the number of parts, rounded up; the carry dz 2^24 / 400 rounded up;
- a minimum that starts at a large cap must not end at the cap: the program stops if it does;
- work is skipped only where this cannot change a minimum: a partner or an option is left out at a part when
  another one is at least as good there for every pattern of bits. With every shortcut switched off the
  program prints the same integers (`logs/build_tests.txt`);
- the bound (R' - M) 400^3 / (2^24 * 794 * 892 * 194) is formed in exact integer arithmetic and rounded up.

The bound belongs to exactly one stored table phi (the table that the last sweep started from): R' is the
largest rise of one application of the map of section 6 on that table.

## 9. Results

Two programs were written. **Program 1** (`space1.c`, C, whole numbers, chord sums with 80 cells an axis, square
roots by exact integer tests) is described in section 8. **Program 2** (`program2/second_space.rs`, Rust) was written
from the specification alone, without sight of program 1; it computes one fine table of distances with its own
chord sums (24 cells on each piece of an axis) and builds all means from it, holds two tables in memory, and
skips nothing. Each program made its OWN table phi at weight limit 24 with the same schedule (tables of limits
17, 20, 22 lifted; at limit 24 four sweeps with the one look only, then five with all moves), and each reports
the largest rise of its last sweep on the table that sweep started from.

| weight limit 24, last sweep | least rise | largest rise R' | bound (R' - 3929220) 400^3 / (2^24 794 892 194), rounded up |
|---|---|---|---|
| program 1 on its own table | 17995685 | 18003809 | 0.3907587512 |
| program 2 on its own table | 17995726 | **18003842** | **0.3907596674** |

**The bound stated is the larger of the two: C <= 0.3907596674.** Each line of the table is a full certificate
if its program is right: a bound needs one table phi >= 0 and the largest rise on it, whatever the table. The
two programs made their tables separately. What supports the statement:

- *Sweep by sweep the two runs go in parallel.* Largest rises of the nine sweeps at limit 24, program 1 and
  program 2: 19625514 / 19625295, 18465650 / 18465477, 18116787 / 18116722, 18068239 / 18068170 (look only);
  18060706 / 18060652, 18046931 / 18046894, 18029282 / 18029284, 18013208 / 18013230, 18003809 / 18003842 (all
  moves). They differ by at most 219 units of 2^-24 in 18 million.
- *On the SAME table, at the small limits,* one application with all moves:

  | table | program 1: least, largest rise | program 2: least, largest rise |
  |---|---|---|
  | program 2's table, limit 13 | 18609265, 18609799 | 18609507, 18609515 |
  | program 2's table, limit 17 | 18253475, 18254467 | 18254068, 18254188 |
  | program 1's table, limit 13 | 18609530, 18609535 | 18609237, 18609768 |
  | program 1's table, limit 17 | 18254122, 18254158 | 18253829, 18254799 |

  So on the same table the largest rises of the two programs differ by 233 to 641 units (0.000006 to 0.000018
  in the bound), and the program that did not make the table gives the larger one. This is the size of the
  difference between their two tables of mean distances: both are upper bounds of the same means, formed in
  different ways, and a table that is flat for one program is not quite flat for the other.
- *On the SAME table at limit 24:* program 2 was applied once, with all moves, to the table of program 1 (the
  one its last sweep started from): least rise 17995520, largest rise **18004535**, bound 0.3907789074; program 1
  on this table: 17995685 and 18003809. The two largest rises differ by 726 units, 0.00002 in the bound, as at
  the small limits. Program 1 was not applied to the table of program 2. A reader who wants one single table
  on which both programs were run can take 0.3907789074.
- *The last sweep of program 1 once more with its earlier build* (without the shortcuts of the last build),
  from the same stored table: least rise 17995685, largest rise 18003809, the same integers (`logs/check24_second.txt`).

The tables: program 1's is the file with sha256 24156f3f18f7b4ada76331141046eff22651a459c395984dc2d99aee9ae4008f,
program 2's the file with sha256 f0e2e26a39f0b56d265a2324ba23c94d2d9db4c3567126159b7d0a9db63f1fa1 (3,135,661,840
bytes each; not in the repository, and made again by the run commands). The least rise of the last sweep gives
0.3905332: no table can give this rule, with these numbers, a bound below that.

Smaller limits (program 1, its own tables): limit 13 largest rise 18609536, bound 0.4075758054; limit 17
largest rise 18254167, bound 0.3977095460; limit 22 after 3 + 2 sweeps 18091368, bound 0.3931896887.

**Comparison.** Yang's certified value with one stream of shared boxes at the same weight limit is
0.3934001066. Check of program 1 on their geometry and price (one stream, 8 patterns, weight limit 17):
185,423 sets and 0.4021615169, against their certified 0.4023130802 and their second program's 0.4023053934.

## 10. What is and is not checked

- The text is not peer reviewed.
- The statement rests on the computation. It is the larger of two bounds, so it holds if at least one of the two
  programs is right for its own table. The two programs were written separately and agree as section 9 shows;
  on the one table of weight limit 24 that both were applied to, their bounds are 0.3907587512 and 0.3907789074.
- Program 1 leaves work out where it cannot change a minimum; with every shortcut off it prints the same
  integers at the small limits, and program 2 skips nothing.
- The chance x is formed in extended precision in program 1; the 24 values used are printed and checked
  against exact enclosures.
- The comparison of the rule with the note was made by reading the note; no code of its repository was used.
