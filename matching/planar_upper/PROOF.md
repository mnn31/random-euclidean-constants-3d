# An upper bound for the planar random Euclidean matching constant: the box rule with a look

Manan Gupta, December 2026. Computer-assisted, not peer reviewed.

**Claim.** C_113a <= 45190602 * 25 / (46 * 2^26) = 564882525/1543503872 < 0.3659741549.

**Whose work this is.** The box rule, the carry, the potential on these states and the integer iteration from zero
are taken from Y. Y. Yang's note [Yan2026-113a], which gives C_113a < 0.3687359717 with them. Certificates of strip
rules by a potential on finitely many states are older: see the bounds of L. Eriksson [Eri2026-oddcuts], [Eri2026-MM]
on the page of the constant. This note adds one move to Yang's rule, the *look*, and repeats the same kind of
certificate with it. Boxes, places and states are Yang's, unchanged. The whole argument is written out here in my own
words so that the note can be read alone.

## 1. The constant

Let X_1, X_2, ... be independent uniform points of the unit square and L_n the least total length of a matching of
X_1, ..., X_n that covers all points (all but one if n is odd), each edge counted once. Then L_n / sqrt(n) tends to
a constant C = C_113a almost surely. This is the definition on the page of the constant, which gives for it
[Pap1977], [Ste1981, Theorem 3 and Section 4B] and, for complete convergence, [Rhe1993]; I rely on these as cited
there. C is a length per point: n points in a square of area n have matching length about C n.

## 2. Boxes, and what the rule is told

Numbers: dx = 2/5, dy = 23/65, H = 13, A = 5, D = H A = 65, m = 6, S = 3. The box area is v = dx dy = 46/325.

A strip is the set [0, infinity) x [0, 23/5]. It is cut into boxes dx by dy, 13 to a column. Box number
b = 0, 1, 2, ... has column floor(b/13) and row b mod 13, and the boxes are opened in the order of their numbers.
The points are a Poisson process of intensity 1 in the strip.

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
  at, the partner is another waiting point), or it is *carried*: X is replaced
  in the accounts by X' = X + (dx, 0), the length dx is paid, and X' waits in the next box of the row (age D - H).
  If that box already holds a waiting point Z, then X' and Z are matched at once, with no look.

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

Moves without the look (match two points at hand blindly) are the case S = 1. With S = 1 the rule is Yang's rule.

At every moment at most m points wait, in different boxes among the last D.

## 4. The invariant

**Lemma 1.** At every moment, given the history, the points at hand are independent, each is uniform in its box
(a carried point: in the box it was carried to), and they are independent of the boxes not yet opened.

*Proof.* By induction over the moves.

*Opening a box.* For a Poisson process, given N the points of the box are N independent uniform points of the box,
independent of everything outside the box. The pairs are made by the random order, so every pair is two independent uniform
points and, for odd N, the left point is uniform and independent of the pairs. The pairs are never used again.
The history before the opening is a function of the boxes opened so far (and of random orders drawn apart), so N is
independent of it; in particular N is odd with the same chance p whatever the history is.

*Look.* Before the look the points at hand are independent and uniform given the history. The choice of p is a
function of the history. The sub-box s is a function of the position of p alone. So given the history and s, p is
uniform in the sub-box s and the other points at hand are still independent and uniform in their boxes. The
partner q is a function of the history and s; naming it tells nothing about any position. So given the history,
s and the choice of q, the pair (p, q) is a uniform point of sub-box s and an independent uniform point of the box
of q, and the points that remain are independent and uniform given the new history. The one point whose law has
changed, p, is gone.

*Carry.* The shift by (dx, 0) maps the box onto the next box of the row and keeps the uniform law, and X' depends
on X only. The decision to carry uses the history only. So the lemma holds with X' in place of X. The box X' lands
in was opened before (its age is D - H >= H), so nothing about unopened boxes is involved.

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

The number N of a box is odd with chance p = (1 - exp(-2v))/2, and the mean number of pairs inside a box is
(v - p)/2, because N = 2 floor(N/2) + (N mod 2).

## 6. One box backwards

A *state* is the set G of ages of the waiting points before a box is opened: a subset of {1, ..., D} with at most
m elements. G + 1 is G with all ages raised by one. Let r be the row of the box, and write c_s(x -> y) for
c_s(P, Q) with P the box of age x and Q the box of age y (age 0 is the box being opened; the offset depends on r).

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

The second part uses V on states without the age D, which the first part gives.

The *upper version* of B_r replaces every c by an upper bound, 1 - p and p by upper bounds, and rounds up wherever
it likes. Section 9 and SPEC.md fix one such version in integers.

**Lemma 3.** Let V' >= 0 and let V be computed by an upper version of B_r. Let the rule take, in every state, the
moves that give the minima in the computation (ties by a fixed order). If the state before a box of row r is G,
then the mean of (paid at this box) + V'(state after the box), given the history, is at most V(G).

*Proof.* The age D first. The choice between carry and look is made before the look. For the carry the paid length
is dx, or dx plus a mean of c_0, and the new state is the one in the formula. For the look, given s the rule takes
the partner with the least value of (upper bound of c_s) + V, the true mean paid is at most that upper bound, and s
has chance 1/S^2 each. So the mean is at most the value in the formula, where V on states without age D is, by the
next paragraph, a bound for what follows.

Now the box is opened. The pairs inside cost c_0 each on average whatever happens later, since no later move uses
them; their mean number is (v - p)/2 (it is not independent of the parity of N, but only the sum of the means is
used). Given that N is even, each option in b0 is the mean of (paid) + V'(new
state) for one way to act, with upper bounds for the costs; the rule takes the least. The same for odd N and b1.
So the mean is at most (1 - p) b0 + p b1 + c_0 (v - p)/2, and replacing 1 - p and p by upper bounds can only raise
it because b0, b1 >= 0. QED

## 7. A long strip

For a function phi >= 0 on states let T(phi) = B_0(B_1(... B_12(phi) ...)) in an upper version: one column played
backwards. Let R be the largest value of T(phi) - phi over all states.

**Lemma 4.** Start a strip with no waiting point and play n columns with the rule that takes the minimising moves
of the computation of T(phi), the same in every column. Then the mean total paid is at most n R + phi(empty).

*Proof.* By Lemma 3 applied to the 13 boxes of a column in turn (the values between boxes are >= 0), the mean of
(paid in a column) + phi(state after it), given the history at its start in state G, is at most T(phi)(G)
<= phi(G) + R. Taking means and adding over the n columns, the sum telescopes:
mean paid <= n R + phi(empty) - mean of phi(last state) <= n R + phi(empty). QED

## 8. From the strip to the constant

All five steps are standard; they are written out because the bound needs each of them.

**(a) The square.** Let k >= 1 and M = (46/5) k. The square [0, M]^2 is exactly 2k strips of width 23/5 and
length M, and each strip is exactly 23k columns of width 2/5. Take a Poisson process of intensity 1 in the square.
In each strip it is a Poisson process of intensity 1, and the strips are independent.

**(b) Start.** Each strip is played from the state with no waiting point, for n = 23k columns. By Lemma 4 the
mean total paid in one strip is at most 23k R + phi(empty). This total holds the edges made in the strip and all
carries, also the carries of points that still wait at the end.

**(c) Ends of the strips.** When a strip ends at most m points wait. Their accounted positions lie in the last
A columns of the strip (every age is at most D), and every carry has been paid. List the waiting points of all
strips, strip after strip, and match the first with the second, the third with the fourth, and so on; at most one
point stays alone. Two accounted positions in strips j <= j' are at distance at most A dx + (j' - j + 1)(23/5).
The pairs take disjoint stretches of the list, so the numbers j' - j add up to at most 2k, and there are at most
m k pairs. So these edges cost at most m k (A dx + 23/5) + 2k (23/5) between accounted positions; with the
numbers of this note that is 6k (2 + 23/5) + 2k (23/5) = 48.8 k <= 49 k. Now Lemma 2 is applied once to the whole
matching, the edges of (b) and of (c) together: its true length is at most the total paid in all strips plus 49 k.
Every carry belongs to one point and every point to one edge, so no carry is counted twice.

**(d) Odd number of points.** Every move matches two points, so the matching made covers all points of the square
if their number is even and all but one if it is odd. That is the convention in the definition of L_n.

**(e) From Poisson to n points.** Let N be the number of points in the square, a Poisson variable with mean M^2,
and let W_M be the least length of a matching of the points (all but one if N is odd). By (b), (c), (d):

    mean of W_M  <=  2k (23k R + phi(empty)) + 49 k  =  46 k^2 R + O(k).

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

The first term is at most 5 * mean of |N/M^2 - 1| <= 5/M. The second tends to 0 because N tends to infinity in
probability and g is bounded. So mean of W_M = C M^2 (1 + o(1)).

Together, with M^2 = (2116/25) k^2: C (2116/25) k^2 (1 + o(1)) <= 46 k^2 R + O(k), and k -> infinity gives

    C <= 46 R * 25/2116 = R * 25/46.

R is a length per column, and a column of a strip holds (23/5)(2/5) = 46/25 points on average, so this is a
length per point, the normalisation of section 1.

## 9. The numbers

All numbers are integers in units of 2^-26, and every rounding goes up. SPEC.md gives every formula; here is why
each is an upper bound.

**Tables.** Let n = 384. For a convex function on an interval cut into equal cells, the trapezoid sum is at
least the integral, because on each cell the chord lies above the function. The distance |Q - P| is convex in
each of the four coordinates of P and Q when the other three are fixed, and stays so after a weighted sum over
some of the others with positive weights. The four coordinates are independent and uniform on intervals. Applying
the trapezoid sum to one coordinate after the other gives

    mean of |Q - P|  <=  (sum over grid nodes p of the sub-box and q of the box of weights * |q - p|) / (sum of weights),

with nodes at the multiples of dx/n and dy/n, weight 1 at the two ends of an interval and 2 inside. For nodes,
q - p = (kx * 26/(65 n), ky * 23/(65 n)) with integers kx, ky, and |q - p| in units is at most the integer
T(kx, ky), the least t with (65 n t)^2 >= 2^52 ((26 kx)^2 + (23 ky)^2). The table entry E_s is the weighted sum of
the T divided by the total weight, rounded up. The same with the whole box in place of the sub-box gives the
integer C00 >= c_0 in units. (For information: on the entries I compared with midpoint sums, which are lower bounds, also by convexity, the
excess is below 3 * 10^-6.)

**Chances.** POl <= 2^32 p < POu = POl + 1, found from partial sums of the series of exp(-92/325), which lie
alternately above and below it. PEu = 2^32 - POl >= 2^32 (1 - p). The box value is
ceil((PEu b0 + POu b1) / 2^32) + CSTu with CSTu >= c_0 (v - p)/2 in units, from C00, an upper bound of v and POl.

**Carry.** CARRY = ceil(2^26 * 2/5).

**The run.** phi_0 = 0. For t = 1, 2, ...: W = T(phi_{t-1}); up_t is the largest value of W - phi_{t-1}; phi_t is
W minus its least value, so phi_t >= 0. Every value is tested to lie in [0, 2^31). For every t, Lemma 4 holds with
phi = phi_{t-1} and R = up_t / 2^26, so by section 8

    C <= up_t * 25 / (46 * 2^26)     for every t.

Nothing else is used: not that the run converges, not that the minima are the best moves.

**Result.** With 91,581,634 states, sweep 28 gives up_28 = 45190602, the smallest of the 28 values:

    C <= 45190602 * 25 / (46 * 2^26) = 564882525/1543503872 = 0.36597415480...  < 0.3659741549.

Two programs written separately from SPEC.md print the same four integers at every sweep (README.md).

## 10. Remarks

1. The gain of the look. At 6 waiting points Yang's certified value is 0.3687359717 and the look gives
   0.3659741549; these two use different tables of mean distances (Yang's and the ones of this note), so the
   difference is not the look alone. With the tables of this note, program 1 gives at 6 waiting points
   0.3687070602 without the look (S = 1, 26 sweeps, one program only) and 0.3659741549 with it: the look gains
   0.0027. At 4 waiting points the two programs give 0.3775559690 without the look and 0.3749343851 with it,
   at 5 waiting points 0.3692424816 with it (Yang's value there: 0.3719775574).
2. Why the look helps: a match is made between a point seen to one ninth of its box and a point not seen at all,
   and the partner is picked after the look. Since the mean over s of c_s is c, the mean of the minima is at most
   the minimum of the means; this is a statement about the exact means, the integer tables are only upper bounds.
3. Is the look known? The idea behind Lemma 1, that a random quantity may be left undrawn until the moment it is
   used, is the well-known principle of deferred decisions. I searched the page of the constant with its open
   proposals, Yang's repository as of 30 December 2026 (commit 6e85e43), and the literature on matching
   heuristics and on online matching of random points by general terms, and found no earlier use of a finer look
   at a point at the moment it is matched in a bound for a matching constant. This is a search, not a proof that
   there is none. The nearest rule I know of is that of [Eri2026-MM], which works with heights on 24 marks and a
   preview of the following batch of points, so a rule that sees positions coarsely is not new in itself. What is
   added here is a rule told only counts that asks for a finer place of one point at the moment it matches it.
4. The value is far from the constant itself, which published simulations put near 0.3104 [BdMM1997].

## References

- [Yan2026-113a] Y. Y. Yang, *An upper bound for the planar random Euclidean matching constant*, repository
  Paul4912/planar-matching-bound, commit 6e85e43, December 2026. https://github.com/Paul4912/planar-matching-bound
- [Eri2026-oddcuts] L. Eriksson, *Odd cuts and the planar Euclidean matching constant*, AIRR.SCIENCE, 23 December
  2026, ARR-2026-08X5PJ5GBK975RMD.
- [Eri2026-MM] L. Eriksson, *Two bounds for Papadimitriou's matching constant and the cost of recursive straight-line
  partitions*, AIRR.SCIENCE, 23 December 2026, ARR-2026-1R91C8S60G8JX89C.
- [BdMM1997] J. H. Boutet de Monvel and O. C. Martin, *Mean field and corrections for the Euclidean minimum matching
  problem*, Phys. Rev. Lett. 79 (1997), 167-170.
- [Pap1977] C. H. Papadimitriou, *The probabilistic analysis of matching heuristics*, Proc. 15th Allerton
  Conference on Communication, Control and Computing (1977).
- [Ste1981] J. M. Steele, *Subadditive Euclidean functionals and nonlinear growth in geometric probability*,
  Annals of Probability 9 (1981), no. 3.
- [Rhe1993] W. T. Rhee, *A matching problem and subadditive Euclidean functionals*, Annals of Applied Probability 3
  (1993).
- The page of the constant: constants/113a of https://github.com/teorth/optimizationproblems
