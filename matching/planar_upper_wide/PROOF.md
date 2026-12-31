# An upper bound for the planar random Euclidean matching constant: the box rule with a look, on wider strips

Manan Gupta, December 2026. Computer-assisted, not peer reviewed.

**Claim.** C_113a <= 65332301 * 325 / (46 * 19 * 2^26) = 21232997825/58653147136 < 0.3620095232, with 19 rows
(both programs, the same integers on all 27 sweeps). With 17 rows: C_113a <= 58552663 * 325 / (46 * 17 * 2^26) = 19029615475/52479131648 < 0.3626130022.

**What this note is.** It improves my own bound C_113a < 0.3659741549 of the first note [Gup2026-113a-up] by wider
strips and a finer look, with no new idea beyond that. The first note used a strip of 13 rows and a look of
3 x 3. Here the strip has 15, 17 or 19 rows and the look is 4 x 4; the rule, the invariant and the certificate are
the same. The proof is written with the four numbers free (rows H, columns remembered A, waiting points m,
sub-boxes per side S), so that one text covers every run.

**Statement.** Let H >= 1, A >= 2, m >= 1 be integers and S >= 1 a divisor of 384, and let up_t be the integer of
sweep t of the run of section 9 with these four numbers, computed exactly (section 10 says when the two programs
do that), in a run in which no value left the range of 31 bits. Then

    C_113a <= up_t * 325 / (46 * H * 2^26)        for every t.

**Whose work this is.** The box rule, the pairs inside a box chosen without looking at positions, the carry, the
potential on these states, the integer iteration from zero, the bound of the table entries by convexity on a grid
(section 9) and the outline of the way from the strip to the constant (section 8)
are taken from Yi Yuan Yang's note [Yan2026-113a], which gives C_113a < 0.3687359717 with H = 13, A = 5, m = 6 and no
look. Certificates of strip rules by a potential on finitely many states are older: see the bounds of L. Eriksson
[Eri2026-oddcuts], [Eri2026-MM] on the page of the constant. The one addition to Yang's rule is the *look*, from
the first note. The whole argument is written out here so that the note can be read alone.

## 1. The constant

Let X_1, X_2, ... be independent uniform points of the unit square and L_n the least total length of a matching of
X_1, ..., X_n that covers all points (all but one if n is odd), each edge counted once. Then L_n / sqrt(n) tends to
a constant C = C_113a almost surely. This is the definition on the page of the constant, which gives for it
[Pap1977], [Ste1981, Theorem 3 and Section 4B] and, for complete convergence, [Rhe1993]; I rely on these as cited
there. C is a length per point: n points in a square of area n have matching length about C n.

## 2. Boxes, and what the rule is told

Fixed numbers: dx = 2/5, dy = 23/65. The box area is v = dx dy = 46/325. These do not depend on H, A, m, S.

Free numbers: H (rows), A (columns remembered), m (most points that may wait), S (sub-boxes per side).
Put D = H A. The conditions are H >= 1, A >= 2, m >= 1, S >= 1. (A >= 2 is used once, in the carry of Lemma 1.)

A strip is the set [0, infinity) x [0, H dy]; its width is H dy = 23 H / 65. It is cut into boxes dx by dy, H to
a column. Box number b = 0, 1, 2, ... has column floor(b/H) and row b mod H, and the boxes are opened in the order
of their numbers. The points are a Poisson process of intensity 1 in the strip.

A sub-box of a box is one of its S x S equal parts.

The rule is told two kinds of things and nothing else: the number of points of a box when the box is opened; and,
when the rule asks for it under move L below, the sub-box of one point. It is never told a position or a length.
Everything it has been told and has done so far is the *history*.

*Points at hand* are the points the rule may still match: the waiting points (at most m, at most one per box, in
boxes opened before) and, just after a box with an odd number of points has been opened, the one point left of
that box. A waiting point has an *age* a: before box b is opened it lies, for the accounts, in box b - a.

## 3. The rule

Before box b is opened:

- **Age D.** If a waiting point X has age D, then either it is matched by move L with p = X (X is the point looked
  at, the partner is another waiting point), or it is *carried*: X is replaced in the accounts by
  X' = X + (dx, 0), the length dx is paid, and X' waits in the next box of the row (age D - H). If that box already
  holds a waiting point Z, then X' and Z are matched at once, with no look.

Then box b is opened and its number N of points is told.

- **Pairs.** The points of the box are taken in a random order drawn apart from where they lie, and matched two
  by two. If N is odd one point is left.
- **Then one of:** nothing (only if N is even); the left point waits (only if N is odd and fewer than m points
  wait); or move L once. If N is odd and m points wait, move L must be used.
- **Move L, the look.** The rule names one point p at hand: this choice uses the history only. It is then told the
  sub-box s of p. It then chooses a partner q among the other points at hand, using the history and s only, and
  matches p with q. (If p is a waiting point and q another waiting point while a point is left in the box, the left
  point then waits.) After a look p is always matched in the same move, and within one move the rule never looks
  at a second point. (A look before the box is opened, at the point of age D, may be followed by another move L
  after the box is opened; each is a move of its own.)

Move L needs two points at hand. If N is odd and m points wait there are m + 1 >= 2 of them, so the rule can
always go on. With S = 1 the look tells nothing; with S = 1, H = 13, A = 5 the rule is Yang's rule.

At every moment at most m points wait, in different boxes among the last D: a point that waits is added only when
fewer than m wait; a look with two waiting points takes two away and adds at most one (after the box is opened:
the left point, if there is one; before the box is opened, at the point of age D: none); a carry moves one point
or takes two away; and the point of age D is always dealt with before the next box is opened, so no age passes D.

## 4. The invariant

**Lemma 1.** At every moment, given the history, the points at hand are independent, each is uniform in its box
(a carried point: in the box it was carried to), and they are independent of the boxes not yet opened.

*Proof.* By induction over the moves.

*Opening a box.* For a Poisson process, given N the points of the box are N independent uniform points of the box,
independent of everything outside the box. The pairs are made by the random order, so every pair is two
independent uniform points and, for odd N, the left point is uniform and independent of the pairs. The pairs are
never used again. The history before the opening is a function of the boxes opened so far (and of random orders
drawn apart), so N is independent of it; in particular N is odd with the same chance p whatever the history is.

*Look.* Before the look the points at hand are independent and uniform given the history. The choice of p is a
function of the history. The sub-box s is a function of the position of p alone. So given the history and s, p is
uniform in the sub-box s and the other points at hand are still independent and uniform in their boxes. The
partner q is a function of the history and s; naming it tells nothing about any position. So given the history,
s and the choice of q, the pair (p, q) is a uniform point of sub-box s and an independent uniform point of the box
of q, and the points that remain are independent and uniform given the new history. The one point whose law has
changed, p, is gone. This holds for every S: all that is used is that s is a function of the position of p.

*Carry.* The shift by (dx, 0) maps the box onto the next box of the row and keeps the uniform law, and X' depends
on X only. The decision to carry uses the history only. So the lemma holds with X' in place of X. If X' is looked
at later, the rule is told its sub-box in the box it was carried to, which is again a function of the position of
that one point, so the step *Look* applies to it as to any other point. If the box X' lands in holds a waiting
point Z, the two are matched at once without a look: two independent uniform points of one box. The box X' lands
in has age D - H = H (A - 1) >= H >= 1 because A >= 2, so it was opened before, and nothing about unopened boxes
is involved. (With A = 1 the carried point would land in the box about to be opened; that case is excluded.)

*Choices between moves* (nothing, wait, look at this or that point, carry) use the history only, so they tell
nothing. QED

What would break the lemma is a point that is looked at and then stays. The rule never does that.

## 5. Paid length and true length

For a matched pair the rule *pays* the distance between the accounted positions of its two points; for a carry it
pays dx.

**Lemma 2.** The true length of the matching made is at most the total paid.

*Proof.* A point X carried j times has the accounted position X' = X + (j dx, 0) and j dx was paid. For an edge
between true points X, Y with accounted positions X', Y': |X - Y| <= |X - X'| + |X' - Y'| + |Y' - Y|, and the
three terms are paid. QED

By Lemma 1 the mean paid lengths are mean distances between boxes. For two boxes P, Q write c(P, Q) for the mean
distance between independent uniform points of P and Q, and c_s(P, Q) for the same with the first point uniform in
sub-box s of P. They depend only on the offset of the boxes. Then:

- a pair inside a box costs c(P, P) = c_0 on average;
- a carry into an occupied box costs dx + c_0 on average;
- a look at p in box P, found in sub-box s, with the partner in box Q, costs c_s(P, Q) on average, given the
  history, s and the choice. Given the history, s is each of the S^2 sub-boxes with chance 1/S^2 (equal areas).

The number N of a box is odd with chance p = (1 - exp(-2v))/2 = (1 - exp(-92/325))/2, and the mean number of pairs
inside a box is (v - p)/2, because N = 2 floor(N/2) + (N mod 2). Neither depends on H, A, m, S.

## 6. One box backwards

A *state* is the set G of ages of the waiting points before a box is opened: a subset of {1, ..., D} with at most
m elements. There are

    sum over k = 0..m of C(D, k)        states, with D = H A.

G + 1 is G with all ages raised by one. Let r be the row of the box (0 <= r < H), and write c_s(x -> y) for
c_s(P, Q) with P the box of age x and Q the box of age y (age 0 is the box being opened). The offset: take any box
number b with row r and b >= D, for example b = r + D. The point of age x is in box b - x and the partner in box
b - y, so the partner's box is the looked-at point's box moved by

    dc = floor((b - y)/H) - floor((b - x)/H)   columns,     dr = ((b - y) mod H) - ((b - x) mod H)   rows,

with -A <= dc <= A and -(H - 1) <= dr <= H - 1 for all ages 0 <= x, y <= D.

Let V' be a function >= 0 on states (the state after the box). Define V = B_r(V') by:

*For G without the age D* (k = |G|):

    b0 = min of   V'(G + 1)
                  and, if k >= 2, for each p in G:
                    mean over s of  min over q in G, q != p, of  c_s(p -> q) + V'((G - {p, q}) + 1)

    b1 = min of   V'((G + 1) with age 1 added)                       (if k < m)
                  mean over s of  min over q in G of  c_s(0 -> q) + V'((G - {q}) + 1)       (if k >= 1)
                  and for each p in G:
                    mean over s of  min of  c_s(p -> 0) + V'((G - {p}) + 1)
                                    and over q in G, q != p, of  c_s(p -> q) + V'(((G - {p, q}) + 1) with age 1 added)

    V(G) = (1 - p) b0 + p b1 + c_0 (v - p)/2

*For G with the age D* (G0 = G without D):

    V(G) = min of   dx + V(G0 with age D - H added)        (if D - H is not in G0)
                    dx + c_0 + V(G0 - {D - H})              (if D - H is in G0)
                    and, if G0 is not empty:  mean over s of  min over q in G0 of  c_s(D -> q) + V(G0 - {q})

"Mean over s" is the mean over the S^2 sub-boxes. The second part uses V on states without the age D, which the
first part gives. All sets on the right are states: G + 1 has no age above D because G has no age D; a set with
age 1 added has at most m elements (k < m in the first place, k - 1 in the other).

The *upper version* of B_r replaces every c by an upper bound, 1 - p and p by upper bounds, and rounds up wherever
it likes. Section 9 fixes one such version in integers.

**Lemma 3.** Let V' >= 0 and let V be computed by an upper version of B_r. Let the rule take, in every state, the
moves that give the minima in the computation (ties by a fixed order). If the state before a box of row r is G,
then the mean of (paid at this box) + V'(state after the box), given the history, is at most V(G).

*Proof.* The age D first. The choice between carry and look is made before the look. For the carry the paid length
is dx, or dx plus a mean of c_0, and the new state is the one in the formula. For the look, given s the rule takes
the partner with the least value of (upper bound of c_s) + V, the true mean paid is at most that upper bound, and s
has chance 1/S^2 each. So the mean is at most the value in the formula, where V on states without age D is, by the
next paragraph, a bound for what follows.

Now the box is opened. The pairs inside cost c_0 each on average whatever happens later, since no later move uses
them; their mean number given the history is (v - p)/2, because N is independent of the history (Lemma 1, opening
a box). (The number of pairs is not independent of the parity of N, but only the sum of the means is used.)
Given that N is even, each option in b0 is the mean of (paid) + V'(new state) for one way to act, with
upper bounds for the costs; the rule takes the least. The same for odd N and b1. So the mean is at most
(1 - p) b0 + p b1 + c_0 (v - p)/2, and replacing 1 - p and p by upper bounds can only raise it because
b0, b1 >= 0. QED

## 7. A long strip

For a function phi >= 0 on states let T(phi) = B_0(B_1(... B_{H-1}(phi) ...)) in an upper version: one column
played backwards. Let R be the largest value of T(phi) - phi over all states.

**Lemma 4.** Start a strip with no waiting point and play n columns with the rule that takes the minimising moves
of the computation of T(phi), the same in every column. Then the mean total paid is at most n R + phi(empty).

*Proof.* By Lemma 3 applied to the H boxes of a column in turn (the values between boxes are >= 0), the mean of
(paid in a column) + phi(state after it), given the history at its start in state G, is at most T(phi)(G)
<= phi(G) + R. Taking means and adding over the n columns, the sum telescopes:
mean paid <= n R + phi(empty) - mean of phi(last state) <= n R + phi(empty). QED

## 8. From the strip to the constant

**(a) The square.** Let k >= 1 and

    M = (46 H / 5) k.

The square [0, M]^2 is exactly 26 k strips of width 23 H / 65, because 26 k * 23 H / 65 = 598 H k / 65 = M; and
each strip is exactly 23 H k columns of width 2/5, because 23 H k * 2/5 = M. Both counts are whole numbers for
every H. (For H = 13 this is the square of the first note with 13 k in place of its k.) Take a Poisson process
of intensity 1 in the square. In each strip it is a Poisson process of intensity 1, and the strips are
independent.

**(b) Start.** Each strip is played from the state with no waiting point, for n = 23 H k columns. By Lemma 4 the
mean total paid in one strip is at most 23 H k R + phi(empty). This total holds the edges made in the strip and
all carries, also the carries of points that still wait at the end.

**(c) Ends of the strips.** When a strip ends at most m points wait. Their accounted positions lie in the last
A columns of the strip, or anywhere in it if it has fewer (every age is at most D = H A), so their first
coordinates differ by at most A dx, and
every carry has been paid. List the waiting points of all strips, strip after strip, and match the first with the
second, the third with the fourth, and so on; at most one point stays alone. Two accounted positions in strips
j <= j' are at distance at most A dx + (j' - j + 1)(23 H / 65). The pairs take disjoint stretches of the list, so
the numbers j' - j add up to less than 26 k, and there are at most 26 k m / 2 = 13 m k pairs. So these edges cost,
between accounted positions, at most

    13 m k (2A/5 + 23H/65) + 26 k (23H/65)  =  E k,      E = (26 m A + 23 m H + 46 H) / 5.

(For H = 13, A = 5, m = 6: E = 3172/5 = 634.4, which is 13 times the 48.8 of the first note.) Now Lemma 2 is
applied once to the whole matching, the edges of (b) and of (c) together: its true length is at most the total
paid in all strips plus E k. Every carry belongs to one point and every point to one edge, so no carry is counted
twice.

**(d) Odd number of points.** Every move matches two points, so the matching made covers all points of the square
if their number is even and all but one if it is odd. That is the convention in the definition of L_n.

**(e) From Poisson to n points.** Let N be the number of points in the square, a Poisson variable with mean M^2,
and let W_M be the least length of a matching of the points (all but one if N is odd). By (b), (c), (d):

    mean of W_M  <=  26 k (23 H k R + phi(empty)) + E k  =  598 H k^2 R + O(k).

On the other side, given N = n the points are n independent uniform points of the square, so W_M has the law of
M L_n. A matching of any n points of the unit square of length at most 2 sqrt(n) + 3 exists: cut the square into
s = ceil(sqrt(n)) horizontal strips, match the points of each strip in the order of their first coordinate (two by
two), and match the points left over, one per strip at most, in the order of the strips. An edge is at most its
horizontal plus its vertical extent. Inside the strips the horizontal extents add up to at most 1 per strip, s in
all, and the vertical ones to at most (n/2)(1/s) <= sqrt(n)/2. For the left-over points there are at most s/2 edges
of horizontal extent at most 1, and their vertical extents add up to at most 3/2. Total at most
(3/2) s + sqrt(n)/2 + 3/2 <= 2 sqrt(n) + 3. So L_n <= 2 sqrt(n) + 3 always. Put g(n) = mean of L_n / sqrt(n) for
n >= 1 and g(0) = 0. Then g <= 5, and since L_n / sqrt(n) -> C almost surely, g(n) -> C by bounded convergence.
Given N = n >= 1, W_M has the law of M sqrt(n) (L_n / sqrt(n)), and W_M = 0 if N = 0. So

    mean of W_M / M^2  =  mean of ( (sqrt(N)/M) g(N) ),
    | mean of W_M / M^2  -  C |  <=  5 * mean of |sqrt(N)/M - 1|  +  mean of |g(N) - C|.

The first term is at most 5 * mean of |N/M^2 - 1| <= 5/M (because |sqrt(x) - 1| <= |x - 1| and the standard
deviation of N is M). The second tends to 0 because N tends to infinity in probability and g is bounded. So
mean of W_M = C M^2 (1 + o(1)). This step does not involve H, A, m, S.

Together, with M^2 = (2116 H^2 / 25) k^2: C (2116 H^2 / 25) k^2 (1 + o(1)) <= 598 H k^2 R + O(k), and
k -> infinity gives

    C <= 598 H R * 25 / (2116 H^2) = R * 325 / (46 H).

(598 = 13 * 46 and 2116 = 46^2.) R is a length per column, and a column of a strip holds
H v = 46 H / 325 points on average, so this is a length per point, the normalisation of section 1. For H = 13 the
divisor is 46/25.

## 9. The numbers

All numbers are integers in units of 2^-26, and every rounding goes up. The formulas are those of SPEC.md; they
are repeated here.

**Tables.** Let n = 384 and let S divide n; put L = n/S. For integers kx, ky let T(kx, ky) be the least integer
t >= 0 with (65 n t)^2 >= 2^52 ((26 kx)^2 + (23 ky)^2); it depends on |kx|, |ky| only. For box offsets
-A <= dc <= A, -(H - 1) <= dr <= H - 1 and the sub-box (i, j), 0 <= i, j < S, with trapezoid weights w_L, w_n
(1 at the two ends of an interval, 2 inside):

    N_s(dc, dr) = sum over a = 0..L, e = 0..L, f = 0..n, g = 0..n of
                    w_L(a) w_L(e) w_n(f) w_n(g) T( dc n + f - (i L + a),  dr n + g - (j L + e) )
    E_s(dc, dr) = ceil( N_s(dc, dr) / ((2L)^2 (2n)^2) ),        s = i S + j.

The same with S = 1 and offset (0, 0) gives the integer C00.

Why E_s is an upper bound of c_s in units: for a convex function on an interval cut into equal cells, the
trapezoid sum is at least the integral, because on each cell the chord lies above the function. The distance
|Q - P| is convex in each of the four coordinates of P and Q when the other three are fixed, and stays so after a
weighted sum over some of the others with positive weights. The four coordinates are independent and uniform on
intervals. Applying the trapezoid sum to one coordinate after the other gives

    mean of |Q - P|  <=  (sum over grid nodes p of the sub-box and q of the box of weights * |q - p|) / (sum of weights),

with nodes at the multiples of dx/n and dy/n. For nodes, q - p = (kx * 26/(65 n), ky * 23/(65 n)) with integers
kx, ky, and |q - p| in units is at most T(kx, ky). S enters only through L = n/S, the length in cells of the side
of a sub-box; the proof is the same for every S that divides n. In the same way C00 >= c_0 in units.

**Chances and constants.** None depends on H, A, m, S.

    VOLu  = ceil(2^32 * 46/325)                     = 607903064
    POl   = floor(2^32 p),  POu = POl + 1           (POl = 529436695)
    PEu   = 2^32 - POl                              = 3765530601
    CARRY = ceil(2^26 * 2/5)                        = 26843546
    C00                                             = 13201804     (n = 384)
    CSTu  = ceil(C00 (VOLu - POl) / 2^33)           = 120595

POl is found from partial sums of the series of exp(-92/325), which lie alternately above and below it. So
POl <= 2^32 p < POu, PEu >= 2^32 (1 - p), CSTu >= c_0 (v - p)/2 in units, CARRY >= dx in units. The box value is

    V(G) = ceil((PEu b0 + POu b1) / 2^32) + CSTu,

a mean over s is ceil((sum over the S^2 sub-boxes) / S^2), and the carry costs CARRY, or CARRY + C00 into an
occupied box.

**The run.** phi_0 = 0. For t = 1, 2, ...: W = T(phi_{t-1}); up_t is the largest value of W - phi_{t-1}; phi_t is
W minus its least value, so phi_t >= 0. Every value of every array is tested to lie in [0, 2^31); a run in which
one does not is void. For every t, Lemma 4 holds with phi = phi_{t-1} and R = up_t / 2^26, so by section 8

    C <= up_t * 325 / (46 H 2^26)     for every t.

Nothing else is used: not that the run converges, not that the minima are the best moves.

## 10. What the integers need

This section is about the two programs of this folder, program1/cert113a_fast.c and program2/prog2.c. Write
dmax = sqrt(((A + 1) dx)^2 + (H dy)^2): two points of boxes with offsets |dc| <= A, |dr| <= H - 1 are at most dmax
apart, so every T that is used and every E_s is at most 2^26 dmax + 1.

**(a) Checks that depend on S.**

- S must divide n = 384 (both programs test it). So S = 1, 2, 3, 4, 6, 8, ... pass this test; S = 5 and 7 do not.
- S^2 <= 16, so S <= 4, in both programs: both keep the S^2 sub-boxes of a pair of boxes as one block of 16
  numbers of 32 bits. S = 4 fills the block and is the largest look these programs take.
- A missing option inside a mean over s. Both programs start the minimum of a block from a number that no real
  option reaches (2^31 - 1 in program 1, 2^32 - 1 in program 2) and take a mean only where every sub-box has a
  real option: the look between two waiting points only if k >= 2, the look at the left point only if k >= 1, a
  look at a waiting point after an odd box always has the left point as a partner, the look at the age D only if
  another point waits. The places of a block beyond S^2 are masked out before the sum. Program 2 also stops if
  a place in use still holds 2^31 or more when the sum is taken. An option that is missing as a whole (the left
  point may not wait when m points wait) is held as 2^50 in program 1 and as 2^64 - 1 in program 2; it only
  enters a minimum, never a sum, and b1 always gets a real value because m >= 1. (The plain step code of
  program 1, used on a machine without AVX2, holds a missing partner as 2^50; at most 16 of them are added,
  2^54, and such a sum is never used as a value.)
- The sum of a block. The vector step code of program 1 adds place i and place i + 8 in 32 bits without sign
  (each is below 2^31) and then the eight sums in 64 bits; its plain step code adds only the S^2 places in use,
  in 64 bits; program 2 adds the 16 places in 64 bits. All are exact.
- Where the mean is rounded. The vector step code of program 1 rounds up once for b0 and once for b1, each time
  on the least of the sums over the points p that may be looked at (and once in step A); rounding up is
  monotone, so this is the least of the rounded means. Its plain step code and program 2 round every mean. The
  integers are the same.
- Program 2 tests the table for symmetry over all S^2 sub-boxes: E_s(dc, dr) must equal the entry mirrored in x
  (dc to -dc, i to S - 1 - i), the entry mirrored in y (dr to -dr, j to S - 1 - j), and the entry turned by a
  half turn (both).

Nothing else in the programs depends on S. In the proof, Lemmas 1 to 4 and section 8 need nothing of S beyond
S >= 1; the tables of section 9 need S to divide n.

**(b) The 128-bit sums.** With n = 384 the total weight (2L)^2 (2n)^2 is at most (2n)^4 = 768^4 < 2^38.4, so

    N_s <= 2^38.4 (2^26 dmax + 1).

For S = 1 the sums themselves pass 2^64: for the offset dc = 2, dr = 0 the mean of the node distances is at least
the mean difference of the first coordinates, 2 dx = 0.8, so N_s >= 768^4 * 2^26 * 0.8 = 2^64.02. So 128 bits are
needed there. For larger S the weight is smaller (2^36.3, 2^35.2, 2^34.3 for S = 2, 3, 4) and 64 bits without sign
would do while dmax is below 3.1, 7.1, 12.6; this is a remark only, the programs use 128 bits for every S, which
is safe in every case. N_s is below 2^128 for every dmax that can occur. The sums over one coordinate that the
programs hold in 64 bits are at most (2L)(2n)(2^26 dmax + 1) <= 2^19.2 (2^26 dmax + 1), below 2^64 while
dmax < 2^18. In the test for T the two sides are at most (65 n)^2 (2^26 dmax + 1)^2 and 2^52 (65 n)^2 dmax^2,
with (65 n)^2 < 2^29.3: below 2^128 while dmax < 2^23.

**(c) The size of table entries and of values.**

- Table entries are kept in 32 bits. Program 1 keeps T in 32 bits without sign; its own limits D <= 131, H >= 2,
  A >= 2 keep dmax below 32, so T < 2^31 (over the finite list of pairs (H, A) with H >= 2, A >= 2, H A <= 131
  the largest dmax is 26.4, at H = 2, A = 65; at the other end, H = 65, A = 2, it is 23.0). It then tests every
  E_s to be below 2^30 and stops otherwise (E_s is at most the largest T, below 2^31, so nothing is lost when
  it is put into 32 bits before the test). Program 2 stops if a T would be above 2^30, that is for dmax above
  about 16; its further test that every E_s is below 2^31 is then only a safeguard. For the strips of the table below dmax is at most 7.14 and every entry is below 2^29.
- Values. In its vector step code program 1 adds a table entry and a value in 32 bits with sign (the plain step
  code adds in 64 bits), so it asks for one bit more than SPEC.md: every table entry and every value V(G) of
  every array must be below 2^30, and then every such sum is below 2^31. The test is made on every value of
  every box, in both step codes. If a test fails, program 1 finishes the sweep, then prints on the standard
  output that the run is void and stops, without a sweep line and without saving the potential. The first
  value that fails is computed from numbers in range; sums formed later in that sweep may wrap, but nothing of
  them is printed, and values are never used as indices. Program 2 adds in 32 bits without sign (entry and
  value below 2^31, sum below 2^32) and tests every value, b0, b1 and every block minimum in use against 2^31;
  it stops at the end of the step (F or A) in which a test fails, with a message on the error stream, so its
  output just ends. These are tests at run time, not assumptions, so no wrong number can come out of them for
  any H, A, m, S. What can happen is only that a run stops.
- The box value: with all values and table entries below 2^31, b0 <= V'(G + 1) < 2^31 and b1 < 2^32, and
  PEu < 2^32, POu < 2^29, so PEu b0 + POu b1 + 2^32 - 1 < 2^63 + 2^61 + 2^32 < 2^64. This holds for every
  H, A, m, S.

**(d) The number of states.** The potential is three arrays of 4 bytes per state. Program 1 numbers states with
64-bit integers. Program 2 numbers them in 32 bits and stops if there are 2^32 = 4,294,967,296 states or more.
Further limits: m <= 9, D <= 131 and H >= 2 in program 1; m <= 8 and D <= 255 in program 2. The check sum cs is
the sum of the potential mod 2^64; it is below (states) * 2^31, under 2^64 for every row of the table below, and
a wrap would be the same in both programs anyway.

**(e) How large the values get.** This is seen only in a run. Program 1 prints the largest value of W of every
sweep, that is of the last array of the sweep (program 2 does not); the arrays between the boxes are tested
against 2^30 but their largest values are not printed. The largest over all sweeps, with A = 5 and m = 6: 390,463,073 for H = 13, S = 3
(28 sweeps); 429,974,161 for H = 15, S = 4 (30 sweeps); 467,034,547 for H = 17, S = 4 (30 sweeps); 500,891,586 for H = 19, S = 4 (27 sweeps, at sweep 6). The limit of program 1
is 2^30 = 1,073,741,824.

**Table.** States = sum of C(H A, k), k = 0..m. Memory = 12 bytes per state. Divisor = 46 H / 325, the mean
number of points per column: the bound is up_t / (2^26 * divisor). E is the end cost of section 8 (c).

| H | A | D | m | S | states | memory (GB) | strip width | divisor | dmax | E |
|---|---|---|---|---|---|---|---|---|---|---|
| 13 | 5 | 65 | 6 | 3 | 91,581,634 | 1.1 | 23/5 | 46/25 | 5.19 | 3172/5 |
| 15 | 5 | 75 | 6 | 4 | 219,904,766 | 2.6 | 69/13 | 138/65 | 5.83 | 708 |
| 17 | 5 | 85 | 6 | 4 | 472,282,288 | 5.7 | 391/65 | 782/325 | 6.48 | 3908/5 |
| 19 | 5 | 95 | 6 | 4 | 930,374,825 | 11.2 | 437/65 | 874/325 | 7.14 | 4276/5 |

All four are inside the limits of both programs (fewer than 2^32 states, D <= 131, tables below 2^29). With
7 waiting points and A = 5 only H = 13 (787,772,194 states) and H = 15 (2,204,734,616 states, 26.5 GB) stay
below 2^32 states; H = 17 and H = 19 do not.

## 11. Results

All runs have A = 5 and m = 6. "Both" means: the two programs of this folder print the same four integers at
every sweep (README.md); the bound is taken at the sweep with the smallest up.

| H | S | states | sweeps | smallest up | bound | programs |
|---|---|---|---|---|---|---|
| 13 | 3 | 91,581,634 | 28 | 45190602 | 564882525/1543503872 < 0.3659741549 | both (the value of the first note, run again) |
| 15 | 4 | 219,904,766 | 30 | 51832156 | 36620545/100663296 < 0.3637924294 | both |
| 17 | 4 | 472,282,288 | 30 | 58552663 (sweeps 29 and 30) | 19029615475/52479131648 < 0.3626130022 | both |
| 19 | 4 | 930,374,825 | 27 | 65332301 | 21232997825/58653147136 < 0.3620095232 | both |

The claim at the top is the row with 19 rows: 65332301 * 325 / (46 * 19 * 2^26) = 21232997825/58653147136 =
0.36200952313... For H = 17: 58552663 * 325 / (46 * 17 * 2^26) = 19029615475/52479131648 =
0.36261300210... For H = 15: 51832156 * 325 / (46 * 15 * 2^26) = 36620545/100663296 = 0.36379242936...

## 12. Remarks

1. What is new against the first note: nothing in the method. The rule, Lemma 1 and the certificate are those
   of the first note; the strip is wider and the look is 4 x 4 instead of 3 x 3. The proof had to be written
   with H free (section 8: the square, the end cost and the divisor 46 H / 325), and section 10 had to be
   checked for the larger tables and values.
2. What each change gains, at 4 waiting points, where both programs finish in seconds (the outputs are in the
   folder; A = 5): 13 rows with the look 3 x 3 give 0.3749343851; the look 4 x 4 gives 0.3747804982; 15 rows
   with the look 4 x 4 give 0.3738443478; 17 rows give 0.3737452786; 19 rows give 0.3742983855. So the finer
   look gains about 0.00015 and costs nothing (same states). A wider strip helps only with enough waiting
   points: with 4 of them the step from 13 to 15 rows gains 0.0009, the step to 17 rows 0.0001 more, and 19 rows
   are worse than 15. With 6 waiting points every step gains (table of section 11): 0.3659741549 with 13 rows
   and the look 3 x 3, then 0.3637924294, 0.3626130022 and 0.3620095232 with 15, 17 and 19 rows and the look
   4 x 4. A wider strip always has more states for the same number of waiting points.
3. A look finer than 4 x 4 is not possible with these programs (section 10 (a)). The step from 3 x 3 to 4 x 4
   gains little, so a still finer look was not tried.
4. The value is far from the constant itself, which published simulations put near 0.3104 [BdMM1997].

## References

- [Gup2026-113a-up] M. Gupta, *An upper bound for the planar random Euclidean matching constant: the box rule with a
  look*, December 2026, folder matching/planar_upper of https://github.com/mnn31/random-euclidean-constants-3d,
  commit 715514cb. C_113a < 0.3659741549.
- [Yan2026-113a] Yi Yuan Yang, *An upper bound for the planar random Euclidean matching constant*, repository
  Paul4912/planar-matching-bound, commit 6e85e43, December 2026. https://github.com/Paul4912/planar-matching-bound
- [Eri2026-oddcuts] L. Eriksson, *Odd cuts and the planar Euclidean matching constant*, AIRR.SCIENCE, 23 December
  2026, ARR-2026-08X5PJ5GBK975RMD.
- [Eri2026-MM] L. Eriksson, *Two bounds for Papadimitriou's matching constant and the cost of recursive
  straight-line partitions*, AIRR.SCIENCE, 23 December 2026, ARR-2026-1R91C8S60G8JX89C.
- [BdMM1997] J. H. Boutet de Monvel and O. C. Martin, *Mean field and corrections for the Euclidean minimum
  matching problem*, Phys. Rev. Lett. 79 (1997), 167-170.
- [Pap1977] C. H. Papadimitriou, *The probabilistic analysis of matching heuristics*, Proc. 15th Allerton
  Conference on Communication, Control and Computing (1977).
- [Ste1981] J. M. Steele, *Subadditive Euclidean functionals and nonlinear growth in geometric probability*,
  Annals of Probability 9 (1981), no. 3.
- [Rhe1993] W. T. Rhee, *A matching problem and subadditive Euclidean functionals*, Annals of Applied Probability 3
  (1993).
- The page of the constant: constants/113a of https://github.com/teorth/optimizationproblems
