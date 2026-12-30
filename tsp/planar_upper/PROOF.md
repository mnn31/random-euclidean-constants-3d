# The certificate on a closed set: what is checked, and how

Manan Gupta, December 2026. Computer-assisted, not peer reviewed.

That the programs do what this text says is not proved here; it is tested by two separately written
programs against each other (`program1/ck.c`; `program2/tcert.c`, written separately from program 1 and
from the search program, with parts of an earlier check program of ours). In the comments of the programs
and in the logs this text is called `CERT.md`. Every value in this file that comes from a program is named
as such. The run that gives the bound of this folder is in section 10.

This file says exactly which finite inequality the check program `ck.c` evaluates, at which states, and how
every number in it is bounded from above. It is written so that a second program can be made from this file
alone. The rule, its theorems and its proofs are those of Ö. B. Kır and B. Çetin: [KC2026] Section 9 and
[KC2026b] Section 6, Appendix C and Section S7 of the supplement (the row 0.83034 of page 12a, see the
references). The additions of this text are only: the restriction to a closed set of states
(`LEMMA_restricted.md`); finer cells for the two leaving variables (leaving height 40 in place of their 20,
leaving spacing 24 in place of their 6), inside their Theorem 6.8 and Corollary 6.12; and the upper bound
for the mean length of an edge on these cells (Lemma M below). Lemma M is not a new idea either: its part
(a) is the classical chord inequality of Edmundson and Madansky, and its use on a mesh for the edges of a
strip rule, with the mesh numbers 32 and 32 and the cut at 20 used here, is that of W. Kirschenman
[Kir2026b] (D. O'Keefe [O2026] uses the same inequality on a mesh); here it is carried over to the cells of
[KC2026b]. The leaving height in 20 cells, the two halves of each of the 10 classes, is in the run of
[KC2026b] for 0.83034 already (proof of their Theorem 1.2, by Corollary 6.12); the run of this folder cuts
each half in two once more.

## 0. The statement

Fix the parameters of section 1. Let N be the number of stored classes (section 3), A a set of stored classes
and V' >= 0 a table on A, both read from files (section 7).

**Claim C.** If `ck.c` ends with the line `CHECKED: all ... classes of the set; ... BOUND g^`, then the
constant beta of the travelling salesman problem in two dimensions (the limit of L_n / sqrt(n) for n uniform
points in the unit square) satisfies beta <= g^.

The proof is section 4 (the inequality gives the bound), section 5 (the program computes upper bounds) and
the two texts it leans on: [KC2026b] Theorem 6.8 with Appendix C, and Propositions R and R' of
`LEMMA_restricted.md`. The proof assumes that the program evaluates what sections 2 to 5 describe; this is
tested by a second program, not proved here.

## 1. Parameters

- Window r = 5. Strip height h = sqrt(21/4) (h2 = 5.25 exactly; any h > 0 is allowed by the rule). Both
  programs enclose this exact square root; [KC2026b] Theorem 6.6 takes the double nearest to it, so the
  tables of the two works differ in their last digits. This has no effect on the bound: each h gives a
  valid rule.
- The points of the strip in the order of their first coordinate have the spacings D_n (independent,
  exponential with rate h) and the heights Y_n (independent, uniform on [0, h)) ([KC2026b] Lemma 6.3). We
  write U_n = h D_n, which is exponential with rate 1.
- **Height cells.** For an integer n, the partition H(n) of [0, h) into n intervals of equal length; cell b
  (0 <= b < n) is [b h/n, (b + 1) h/n).
- **Spacing cells.** For an integer n, the partition G(n) of [0, infinity) into n intervals of equal
  probability; in the variable U, cell a (0 <= a < n) is [q(a, n), q(a + 1, n)) with
  q(a, n) = -log(1 - a/n), and q(n, n) = infinity.
- **Schedule** (a revelation schedule in the sense of [KC2026b] Definition 6.7, with L^y = 1 and L^s = 0).
  It is given by integers ny_1 | ny_2 | ... | ny_5 | nyl and ng_1 | ng_2 | ng_3 | ng_4 | ngl (each divides
  the next), ny_1 even:
  - a height of age l is seen in H(ny_{l+1}) for 0 <= l <= 4 and in H(nyl) at the age 5 (the leaving point);
  - at the age -1 (the next point, not yet arrived) a height is seen in H(2), its half of the strip: the
    next-height bit of [KC2026b] Corollary 6.13;
  - a spacing of age l is seen in G(ng_{l+1}) for 0 <= l <= 3 and in G(ngl) at the age 4 (the spacing
    between the leaving point and the next one).
  Each partition refines the one of the age before, and the partitions depend on the age only, as
  [KC2026b] Definition 6.7 and Remark 6.11 ask. Runs: ny = 10,10,10,10,10, ng = 6,6,6,6, with
  (nyl, ngl) = (40, 24) in the run that gives the bound of this folder (stage 2) and (20, 12) in the run
  before it (stage 1); see section 10.
- **Spurs** ([KC2026b] Definition 6.1 (iv) and 6.7 (iv)): designated index alpha = 2, extension number
  e_max = 1, bands = the ke lowest and the ke highest cells of H(ny_3) (the partition of the age 2), ke = 2
  (in general 2 ke <= ny_3), thresholds theta_j = 1/10 + j/100 for j = 1..256.

## 2. Frontier states

As in [KC2026b] Definition 6.1 (ii), (iii), (v). A frontier state gives each window position 1 (newest) to 5
(oldest) one label: C (closed: the point has both its edges, or was spurred), I (isolated: no edge yet), M
(the end of the path that goes through the first point of the strip), or the position of the other end of
its path. The start state is I I I I M.

At an arrival the new point takes position 0 with the label I. The oldest point (position 5) is joined to
zero, one or two points at the positions j in {0..4} (an edge is named by j); an edge to a closed point, a
second edge to the same point and an edge to the other end of its own path are not allowed, and after its
edges the oldest point must be closed. The labels change as paths are joined: I-I makes a path with these two
ends; an end joined to an isolated point passes its role as an end to that point and is closed; two ends
joined are both closed, and their other ends become the two ends of one path. The label M behaves like an
end whose other end lies outside the window: joined to an isolated point it is closed and that point gets
the label M; joined to an end it is closed with it, and the other end of that path gets the label M. Then
every position moves up by one and the oldest point leaves. If position 5 is closed at the decision, the
only choice is the empty one, with cost 0; a spur is still possible.

The states of the rule are those that can be reached from the start state by allowed choices and spurs and
from which the rule can go on for ever (live); only choices that lead to such states are allowed. ("Can go
on for ever" alone would give more states: C C C C M is not reached.) In these states position 1 is never
closed. **Spur.** A state allows a spur if position 2 is isolated and the state with position 2 closed is
one of these states; that state is its spur state. (The program reaches its states by choices alone and
admits a spur only into a state it has reached; a separately written automaton with the definition above
gives the same list.)

For r = 5 this gives 159 live states, 587 allowed choices (the numbers of [KC2026b], supplement S7.1) and
41 states that allow a spur (the number of [KC2026], Section 9.6; the 41 of [KC2026b] is another count). The file `frontier5.txt` lists the states in the order used for the class numbers, with their
labels, their choices (edges and next state) and their spur state. A second program should build its own
states and only match them to this list by the labels.

## 3. Decision states and stored classes

A decision state ([KC2026b] Definition 6.7 (ii)) is a live frontier state f, the half beta in {0, 1} of the
height of the next point, a cell y_k in H(ny_k) for the height at each position k = 1..5 and a cell g_k in
G(ng_k) for the spacing between the positions k and k + 1, k = 1..4. (Position k has the age k at the next
arrival; its cells are those of the age k - 1.)

**Reflection.** The reflection of the strip maps beta to 1 - beta and y_k to ny_k - 1 - y_k and leaves f and
the spacings alone. A state with y_1 >= ny_1/2 is stored under its mirror image.

**Class number.** Let js(f) be the largest k >= 2 whose position is not closed, and 1 if there is none.
Position 1 is never closed. The class of a state with y_1 < ny_1/2 is the number

    OFF(f) + beta + 2 * R,

where R is the number with the following mixed-radix digits, lowest first: y_1 (radix ny_1/2); then for
k = 1, 2, 3, 4 in turn: g_k (radix ng_k) if k < js(f), and after it y_{k+1} (radix ny_{k+1}) if position k + 1
is not closed. OFF(f) is the sum of the numbers of classes of the states before f in the list. So a class
forgets the heights of closed positions and the spacings from js(f) on. N is the total; for the schedule
10,10,10,10,10 | 6,6,6,6 it is 7,163,086,810 (the number of table entries of [KC2026b] for the same grid).

A set A of classes stands for the set S' of all decision states whose class is in A.

## 4. The inequality

### 4.1 Outcomes of one arrival

Let s be a decision state with y_1 < ny_1/2. One arrival reveals (a decision configuration compatible with
s, [KC2026b] Definition 6.7 (iii)):

- the cell a in G(ng_1) of the new spacing and the cell b in H(ny_1) of the new height, inside the half beta;
- the half beta' of the height of the point after it;
- for every position k = 1..4 the finer cell of its height, in H(ny_{k+1}) (inside y_k), and for k = 1..3 the
  finer cell of the spacing g_k, in G(ng_{k+1});
- the cell of the leaving height in H(nyl) (inside y_5) and of the leaving spacing in G(ngl) (inside g_4).

All these cells are equally likely given s (equal lengths, or equal probabilities, inside the cell before),
and they are independent, so every outcome has the same weight. The decision cells are then: heights Y_0 = b
and Y_1..Y_5, spacings G_0 = a and G_1..G_4, where Y_j, G_j belong to the age j.

**What is summed out.** The program does not go through the finer cells of the heights at closed positions,
of the spacings from js(f) on, nor through the leaving cells when position 5 is closed. Nothing reads them:
an edge joins position 5 to a position that is not closed, and exists only if position 5 is not closed, in
which case js = 5; the row of a spur reads the heights of the ages 2 and 1 and the spacings of the ages 1
and 0, and a spur needs position 2 isolated, so js >= 2; closed positions stay closed, so the class of the
next state reads none of the dropped heights. For the spacings: if js(f') = k >= 3, position k - 1 of f is
not closed, so js(f) >= k - 1, and the next class reads only G_0 and G_i with i <= k - 2 < js(f); if
js(f') <= 2 it reads at most G_0. The same holds after a spur. Their weights sum to 1. This is the step of [KC2026b] Proposition
6.5 (b), with the addition of `LEMMA_restricted.md` (Proposition R') that the membership of the next state
in the set must not read them either.

### 4.2 Brackets

For an allowed choice sigma of f (a set of 0, 1 or 2 edges), with the next frontier state f':

- cost Xi(sigma) = sum over its edges j of Xi_j, where Xi_j is an upper bound (section 5.1) of the mean length
  of the edge between the ages j and 5 given the cells G_j..G_4, Y_j, Y_5. Here Y_j is a cell of H(ny_{j+1})
  for j <= 4 and Y_5 of H(nyl); G_l is a cell of G(ng_{l+1}) for l <= 3 and G_4 of G(ngl);
- next state Phi = (f', beta', the cells Y_0..Y_4 at the positions 1..5, G_0..G_3 at the positions 1..4),
  reflected if Y_0 >= ny_1/2, and V(Phi) = V' at its class.

A choice is **inside** if the class of Phi is in A. Let

    m0 = min over the choices sigma of f that are inside of  Xi(sigma) + V(Phi).

If f allows a spur and the cell Y_2 lies in a band (side delta), let e = 1 if the cell Y_1 (a cell of
H(ny_2)) does not meet that band and e = 0 otherwise, let rho be the row (delta, e, G_1, G_0, Y_2), and

    m1 = min over the choices sigma of the spur state of f that are inside of  Xi(sigma) + V(Phi)

(no m1 if none is inside). For a threshold index J in 1..256 the bracket (6.1) of [KC2026b] is

    B_J = (1 - F_rho(J)) m0 + F_rho(J) m1 + Theta_rho(J),

and without a spur it is m0. The program takes min(m0, B_J) for one J that it selects (section 5.4), or m0.
J >= 1 is used only if f allows a spur, Y_2 lies in a band and m1 exists; otherwise the bracket is m0. So both
next states of a selected spur are in S'.

### 4.3 What is checked

    (T1) every table entry is finite and >= 0;
    (T2) every class of the start frontier state (number 0 of the list) is in A;
    (T3) for every class of A and every outcome, at least one choice of f is inside;
    (T4) g^ = the largest value over the classes c of A of
             up( (sum over the outcomes of the selected bracket) / (number of outcomes) ) - V'(c),
         where up(.) means: computed from upper bounds of all inputs with every operation rounded upward.

The program stops with `NO BOUND` if (T1), (T2) or (T3) fails. It also counts the classes it has evaluated
and compares the count with the number of classes of A.

### 4.4 Why this gives beta <= g^

1. *The schedule is a legal rule.* The partitions of section 1 form a revelation schedule ([KC2026b]
   Definition 6.7 (i)): they are fixed in advance, depend on the age only and get finer with the age. The
   state keeps the cell of every variable that a later arrival reads and drops only the two leaving
   variables; so the cells of the ages 5 (heights) and 4 (spacings) may be as fine as one likes without any
   change of the states. This is Theorem 6.8 of [KC2026b] for this schedule, in the same way as in their
   Corollary 6.12 (finer cells of the leaving height and spacing; the condition on sub-cells there is used
   only for the comparison with (6.2)) and Corollary 6.13 (the half of the next height); the proof of their
   Theorem 1.2 uses the two together, with halves of the leaving height. The rows of the spurs read cells of
   the ages at most 2 (heights) and 1 (spacings), which are not the leaving ones because
   alpha = 2 <= r - 1. The bands are unions of cells of the partition of the age 2, as Definition 6.7 (iv)
   asks.
2. *Theorem 6.8 of [KC2026b]:* if (6.3) holds at every decision state for a rule with cost bounds, then
   beta <= g. *Proposition R of `LEMMA_restricted.md`:* it is enough that (6.3) holds at the states of a set
   S' that contains the start states and that the rule does not leave. *Proposition R' (b):* this holds with
   g = g^ if a program finds, at every state of S' and every outcome, an admissible pair (T3), and evaluates
   the brackets of the pairs it selects from upper bounds with upward rounding (T4); the start states are in
   S' by (T2); V' >= 0 is (T1), which is needed because upper bounds of the factors bound a product only
   for factors >= 0.
3. *Classes in place of states.* By 4.1 the value at a state depends on its class only, for the states with
   y_1 < ny_1/2. For the mirror image s* of such a state s: the weights, the exact mean lengths of the edges,
   F and Theta (equal bands on both sides) are the same for an outcome and its mirror image, the next states
   are mirror images, and V is the same at a state and its mirror image. So the mirror image of the selected
   rule at s satisfies (6.3) at s* with the same exact left side as at s, which is at most the computed one.
   (The cost bounds of the rule at s* are defined as those at s; they are bounds for the same exact means.)
   No state is its own mirror image, because ny_1 is even. Hence one state per class is enough; this
   replaces the pass over every full state of [KC2026b] Proposition 6.5 (b). The reference for this step is
   Proposition R, applied to the rule that is the selected rule at the evaluated states and its mirror image
   at their mirror images (not Proposition R' (b), which speaks of a pass over every full state): that rule
   satisfies (6.3) at every state of S', by the evaluated inequality at s and by the symmetry above at s*.

   *A warning of the source, and why it does not apply.* [KC2026b] certify by a pass over every full state,
   and their Proposition 6.5 with Example S7.2 of the supplement warns that a pass over one state per value
   of the storage map can miss the maximum. Here: inside a class,
   with y_1 in the lower half, the conditions of Proposition S7.1 of the supplement hold with R(f) = the
   digits of the class, because by 4.1 the costs, the spur row and the next classes read only these digits
   and the outcome. The mirror image is NOT covered by S7.1 (it excludes the reflection); for it the
   argument of this step is needed, and it is complete as it stands: the rule at s* is defined as the mirror
   image of the selected rule at s, S' is a union of classes and so contains the mirror images, and
   V = V' o zeta is the same at both. Two things are used silently: the reflection maps the half-open cells
   to half-open cells only up to their end points (a null set, no effect on any law), and it exchanges the
   two halves of the next height (both have the weight 1/2 and both are summed).
4. *Inputs.* Section 5: Xi_j is an upper bound of the mean length (Lemma M), the computed F0, F1, TH are upper
   bounds of 1 - F, F and Theta, the weights are equal and exact.

## 5. Upper bounds of the inputs

### 5.1 The length of an edge (Lemma M)

Given the decision cells, the variables U_j, ..., U_4 (each with the exponential law restricted to its cell)
and the two heights (each uniform on its cell) are independent ([KC2026b] Lemma 6.9, as used in the cost
bounds (E)). The length of the edge between the ages j and 5 is

    L = sqrt( ((U_j + ... + U_4)/h)^2 + (Y - Y')^2 ).

**Lemma M.** (a) Let X be a real random variable with values in [p, q] and X* the variable with the values
p and q and the same mean. Then E phi(X) <= E phi(X*) for every convex phi. (b) Let Z_1, ..., Z_m be
independent, and let phi be convex in each variable. If each Z_i is cut into pieces (its law conditioned on
the intervals of a partition) and every piece is replaced as in (a), the mean of phi does not decrease.
(c) L is convex in each of U_j, ..., U_4 and in D = Y - Y', nondecreasing in each U_l (all U >= 0), and
L(.., U_l + t, ..) <= L(.., U_l, ..) + t/h for t >= 0.

*Proof.* (a) On [p, q] a convex phi lies below its chord, phi(x) <= ((q - x) phi(p) + (x - p) phi(q))/(q - p);
take means. (b) One variable at a time, with the others fixed (Fubini), and one piece at a time. (c) L is the
Euclidean norm of a vector that is affine in the variables, and a norm is convex and 1-Lipschitz. QED

**The bound.** Mesh widths: du = 1/32 for the variables U, and st = h/(32 nyl) for D.

- *Spacing cell [q, q') that is not the last of its partition.* Cut it at the multiples of du. A piece
  [ua, ub] inside [x, x + du] (x a multiple of du) has, relative to the probability 1/n of the cell, the
  weights
      at the node x + du:  n ((ua - x + 1) e^{-ua} - (ub - x + 1) e^{-ub}) / du,
      at the node x:       n ((ub - x - du + 1) e^{-ub} - (ua - x - du + 1) e^{-ua}) / du
  (mass times (mean - x)/du and mass times (x + du - mean)/du). The sum over the pieces is the mesh law of
  the cell, a law on multiples of du.
- *Last cell [q, infinity).* U is first replaced by min(U, q + 20): by (c) this lowers L by at most
  (U - q - 20)^+ / h, whose mean given the cell is e^{-20}/h. The part [q, q + 20] is treated as above, and
  the atom of mass e^{-20} at q + 20 is moved to the next multiple of du (L is nondecreasing in U).
- *Height difference.* Let the cell of Y have the length R h/nyl (R = nyl / (number of cells of that age))
  and the cell of Y' the length h/nyl, with lower ends y0 and y0'. Then D = (y0 - y0') + S, where S is the
  difference of two independent uniform variables on [0, R h/nyl] and [0, h/nyl]. Its density is a trapezoid
  on [-h/nyl, R h/nyl]: it rises linearly on [-h/nyl, 0] to 1/(R h/nyl), stays there up to (R - 1) h/nyl and
  falls linearly to 0. Cut at the multiples of st; a piece between the nodes k and k + 1 with the density
  values t_k, t_{k+1} at its ends gives the weights st (2 t_k + t_{k+1})/6 at the node k and
  st (t_k + 2 t_{k+1})/6 at the node k + 1 (rational numbers).
- The bound is

      Xi_j = sum over the nodes of  P(x) Q(v) sqrt( (x/h)^2 + v^2 )  +  (number of last cells among G_j..G_4) e^{-20}/h,

  where P is the convolution of the mesh laws of the cells G_j, ..., G_4 (a law on multiples of du) and Q the
  mesh law of D.

By Lemma M (b) and (c), with the step for the last cells, Xi_j is at least the mean of L, that is, the
integral in (E) of [KC2026b] with the cells of the decision. So Xi_j is a cost bound in their sense. Any other upper
bound of the mean of L may be used by a second program (for example the bound of [KC2026b] Lemma 6.4); the
value of g^ then changes a little.

*In the program.* The ends q(a, n), the numbers e^{-u} and the weights are enclosed by ball arithmetic
(FLINT/Arb, 256 bits); each weight is replaced by the upper end of the ball of max(weight, 0), rounded upward
to a double. A cell is cut at all multiples of du from floor(lower bound of q / du) to ceil(upper bound of
q' / du), and a piece whose ends are in the wrong order gets max(formula, 0) >= 0, which is at least its
true weight 0. The constants 1/(32^2 h2), h2/(32 nyl)^2 and e^{-20}/h are upper ends of balls. The squares of
the node numbers are exact integers. Everything else (convolutions, the sums with the square roots) is
computed with upward rounding from numbers >= 0.

### 5.2 Spur tables

For a row rho = (delta, e, a1, a0, b) (a1 the cell of the spacing of age 1 in G(ng_2), a0 the cell of the new
spacing in G(ng_1), b the cell of the designated height in H(ny_3)), by [KC2026b] Definition 6.1 (iv) and
6.7 (iv):

    o    = distance of the midpoint of the cell b from the side delta of the strip,  vy = (h/ny_3)^2 / 12,
    w0   = q(a1, ng_2)/h  (lower end of the cell a1, as a length),
    mu, var = mean and variance of the spacing (as a length) given its cell a1,
    w1   = q(a0, ng_1)/h,
    area_0(theta) = area of { 0 <= x <= w0,  o <= y <= o + h,  x^2 + y^2 <= theta^2/4 - vy },
    area_1(theta) = area of { mu <= x <= mu + w1,  o <= y <= o + h,  x^2 + y^2 <= theta^2/4 - var - vy },
    F_rho(J) = 1 - exp( -(area_0(theta_J) + [e = 1] area_1(theta_J)) ),
    Theta_rho(J) = sum over j <= J of (F_rho(j) - F_rho(j - 1)) theta_j,   F_rho(0) = 0.

For a cell [q, q') that is not the last, with s = 1 - a/n, s' = 1 - (a + 1)/n and d = (q' - q)/h:
mu = q/h + 1/h - d s'/(s - s'), var = 1/h^2 - d^2 s s'/(s - s')^2; for the last cell mu = q/h + 1/h,
var = 1/h^2. The area of a disc cut by a rectangle in the first quadrant is, with r2 the squared radius,
um = clamp(sqrt(max(r2 - y2^2, 0))) and up = clamp(sqrt(max(r2 - y1^2, 0))) (clamped to [x1, x2]),

    (um - x1)(y2 - y1) + FF(up) - FF(um) - y1 (up - um),   FF(t) = (t sqrt(max(r2 - t^2, 0)) + r2 asin(min(t/sqrt(r2), 1)))/2,

and 0 if r2 <= 0. All of this is evaluated in ball arithmetic (256 bits) from the exact rationals; the table
entries are F1 = upper end of F, F0 = upper end of exp(-area) = 1 - F, TH = upper end of Theta, rounded
upward to doubles. (If a ball for r2 contained 0 the program would use the ball from 0 to a quarter of the
disc; this does not happen for the parameters above.)

### 5.3 Weights

All outcomes of a class have the same weight 1/(number of outcomes) exactly (4.1). The program adds the
brackets and divides once, both rounded upward.

### 5.4 Arithmetic

Before the tables of 5.1 are convolved, the rounding mode of every thread is set to "toward plus infinity"
(the program tests it again at the end of every block of work). From there on it uses only: sums, products
and square roots of doubles >= 0; minima; one division by the number of outcomes; and one subtraction of the
table entry V'(c) at the end. (The arithmetic that selects J is not part of the bound.) The table
entries are single-precision numbers and are read exactly. Compiler options that could change the meaning
are off (`-frounding-math -ffp-contract=off`, no fast-math).

The threshold index is selected by J = floor((m0 - m1 - 1/10)/(1/100)) in doubles, cut to at most 256, used
if J >= 1 and m1 < m0; the bracket is then min(m0, F0 m0 + F1 m1 + TH). Any selection is a rule ([KC2026b]
Proposition 6.5 (b)); only the bracket of the selected pair is bounded.

## 6. The program and its result line

`ck.c` (usage and build line at its head). It prints the parameters, the size of the set, the three tests,
one line per part (the classes are cut into `parts` ranges of class numbers; with `prog=FILE` each finished
part is written to FILE and a later call goes on after it), and at the end

    CHECKED: all <M> classes of the set; g(s) in [<least>, <largest>]; BOUND <g^> (<g^ in hexadecimal>)

The bound is the largest value over the parts. The least value is printed for information: g^ minus the
least value is the room that more sweeps of the engine could still gain.

**The progress file belongs to one set and one table.** Its first line holds every parameter, the number of
parts, the number of classes and of classes in the set, and two sums of 64 bits, one of the bitmap and one of
the table, computed from the arrays in memory after reading (whole-number arithmetic: the sum over the words
x_i, or over the 32 bits of the entries, of mix(x_i + c (i + 1)) for a fixed mixing function). A later call
takes the finished parts over only if the whole first line is equal to its own; otherwise it prints
`NO BOUND` and stops. A line that is not a part line of the run, or a part given twice, also stops it. So a
`CHECKED` line always belongs to one table and one set. (Before
this repair a call after the table had been written anew took over the parts of the old table. Test: on the
2 x 4 files, 41 of 64 parts done, then the table changed: `NO BOUND`; the changed table alone gives 1.3577;
`parts=6` on a file made with `parts=64`: `NO BOUND`; the first table again: the same BOUND
0.85770111861536514 as in one piece.)

**Input that is refused:** nyl, ngl, any ny or ng, K or
parts below 1; bit or spur other than 0 or 1; mstep or msub that is not a power of two (the mesh nodes are
then exact doubles); a list with too many numbers and a number that is not read to its end; a file with
bytes after the entries its header counts. A value that is not a number counts as infinity, and an
infinite value gives `NO BOUND`. The line before `CHECKED` repeats all parameters and the two sums. Exit
code: 0 after `CHECKED`, 2 after `NO BOUND`, 3 after `NOT FINISHED`, 1 for bad input or a failed write.

**For a final check:** a new name for the progress file; the two files are not written any more (the engine
has ended); their sha256 sums are written to the log before the start and after the end and must be equal.

## 7. Files

All integers little-endian.

- `P.set`: four 64-bit integers (0x53503031, the window r, N, W), then W = 8 ceil(N/512) words of 64 bits.
  Class i is in A if and only if bit (i mod 64) of the word number floor(i/64) is 1. No bit beyond N is set.
- `P.tab`: four 64-bit integers (0x53503031, r, N, M), then M single-precision numbers: the k-th is V' at the
  k-th class of A in increasing class number. M is the number of bits set in `P.set`.
- `frontier5.txt`: the frontier states in order (section 2), with OFF(f) for the schedule
  10,10,10,10,10 | 6,6,6,6 with the bit.

## 8. Tests of the program (floating-point engine against the check, same table)

Written by the programs; h2 = 5.25, spurs and bit. Grids are written (spacing cells) x (height cells); the
leaving cells are twice as fine as the stored ones (2 x 4: nyl = 8, ngl = 4; 4 x 4: nyl = 8, ngl = 8;
4 x 6: nyl = 12, ngl = 8).

| grid | set | classes | engine | check, BOUND |
|---|---|---|---|---|
| 2 x 4, bands 1 | all classes | 1,075,652 | 0.8577011186 (same table, one sweep) | 0.85770111861536514 |
| 4 x 4, bands 1 | all classes | 16,876,164 | 0.8443786932 (same table, one sweep) | 0.84437869321257609 |
| 4 x 4, bands 1 | restricted, 15.4 percent | 2,593,765 | 0.8443878681 to 0.8443891696 (sweep before) | 0.84438930918164346 |
| 4 x 6, bands 1 | restricted, 16.1 percent | 19,038,812 | 0.8369006192 to 0.8369025283 (sweep before) | 0.83690230481731831 |
| 4 x 6, bands 1 | all classes | 117,991,590 | 0.8368930231 to 0.8368947109 (sweep before) | 0.83689474143309717 |

In the rows "same table, one sweep" the engine evaluates the same table once more in ordinary rounding: the
two numbers agree to all printed digits. In the row "sweep before" the engine's interval belongs to the table
before the last sweep; the check of the written table can lie about 1e-7 outside it, because the table is
stored in single precision (entries up to about 8 in these tests and up to 10.317953 in the run of
section 10, 10.320288 in its stage 1; spacing 1e-6). So a bound from a single-precision table
is the engine's largest value plus a few 1e-7.

Leaving cells four times as fine as the stored ones, as in stage 2 of section 10 (2 x 4, bands 1, all
1,075,652 classes, nyl = 16, ngl = 8; run on 30 December 2026 with both programs, see `testfiles/README.md`):

| table | engine | `ck.c`, BOUND | `tcert.c`, BOUND |
|---|---|---|---|
| made by the engine for these leaving cells | 0.8569967891 to 0.8569987432 | 0.85699838399887085 | 0.856998383999 |
| the table of the first row above (made for nyl = 8, ngl = 4) | not run | 0.85770106315612793 | 0.857701063157 |

In both rows the two programs print the same hexadecimal value (0x1.b6c87ep-1 and 0x1.b72498p-1). The
bounds of Lemma M for nyl = 40, ngl = 24 were not compared with exact means one by one; the table below is
for the cells of stage 1.

Lemma M against exact means (6 spacing cells and 10 height cells, nyl = 20, ngl = 12; the exact means by numerical quadrature in
double precision, the bounds printed by `ck show=`):

| edge | cells | exact mean | bound of 5.1 |
|---|---|---|---|
| ages 4 and 5 | height 3 of 10, leaving height 7 of 20, spacing 2 of 12 | 0.134583563 | 0.134622192 |
| ages 4 and 5 | height 0 of 10, leaving height 19 of 20, spacing 11 of 12 (last cell) | 2.629525477 | 2.629529642 |
| ages 3 and 5 | height 9 of 10, leaving height 0 of 20, spacings 5 of 12 and 3 of 6 | 2.218485637 | 2.218498492 |

(Two edges over three and five spacings were compared with simulated means; they agree within the
statistical error of 0.00004.)

Tests that must fail or move, on the restricted 4 x 4 set (run by the program):

- a table with one negative entry: `NO BOUND: 1 table entries are negative or not finite`;
- the set without one start class: `NO BOUND: 1 classes of the start frontier state are not in the set`;
- the set without one other class (number 9,039,902): the check runs and the bound rises to 0.848428
  (the states before it must take another choice; if none were left it would say `NO BOUND`);
- one table entry raised by 0.01: the bound rises to 0.844701.

## 9. For a second program

It needs: section 1 to 5 and the files of section 7. It should have its own frontier states (matched by
labels), its own class numbers from section 3 (the values OFF(f) in `frontier5.txt` are a check), its own
upper bounds for 5.1 and 5.2 and its own selection of choices and threshold indices. Two correct programs
print bounds that differ only by their rounding and by choices that are tied within rounding; with the bound
of 5.1 the difference should be far below 1e-9.

## 10. The run at 6 spacing cells and 10 height cells

Parameters: window 5, h2 = 5.25, the bit, spurs with bands of 2 cells, stored cells 10,10,10,10,10 | 6,6,6,6,
thresholds 1/10 + j/100 (j <= 256). N = 7,163,086,810 stored classes; the set A has 1,331,060,056 of them.
The stored cells and the set are the same in both stages; only the leaving cells and the table differ.

**Stage 2 (the bound of this folder).** Leaving cells 40 and 24. Files `R2.set` (the same bytes as `R1.set`)
and `R2.tab`; sha256 in `logs/`, how to get them in `REBUILD.md`. The search program went on from the table
of stage 1 (sweeps 15 to 28) and ended with the floating-point interval [0.8300825622, 0.8300841165].
Result lines of the two programs on these two files (written by the programs):

    ck.c       CHECKED: all 1331060056 classes of the set; g(s) in [0.830082236084, 0.830084191858]; BOUND 0.83008419185766869 (0x1.a900cb91e91ap-1)
    tcert.c    CHECKED: all 1331060056 classes of the set; g(s) in [0.830082236122, 0.830084191858]; BOUND 0.830084191858 (0x1.a900cb91e935p-1)

By Claim C each line gives beta <= its bound; the weaker of the two is beta <= 0.830084191858 (rounded up:
0.830085). The two bounds differ by 4.8e-14, as section 9 expects.

How the two runs of stage 2 were made (30 December 2026, one machine). Both programs ran in one piece, 64
parts each: `ck.c` from 01:15 to 01:59 UTC (2678 s), `tcert.c` from 01:59 to 02:51 UTC. The first line of
each progress file ties it to the parameters and to sums of the two data files; the 64 part lines of each
log were compared with its progress file (each part once, same counts, same ends, 1,331,060,056 classes in
all; `readd.py` does it again). The sha256 of the two data files was taken before `ck.c`, between the two
programs and after `tcert.c` (equal), and once more on 30 December after 16:45 UTC (equal). The sha256 of
the two sources was not taken at the time of this run; on the machine of the run, new builds from
`program1/ck.c` and `program2/tcert.c` with the same compiler (gcc 13.3.0) have the sha256 of the two
binaries of the run (878c813e... and 8afc3b8e...). The two programs cut the classes into their 64 parts at different places (equal total), so
their part lines are not to be compared one by one.

**Stage 1 (27 December 2026, kept as the history of the table).** Leaving cells 20 and 12, files `R1.set`
and `R1.tab`:

    ck.c       CHECKED: all 1331060056 classes of the set; g(s) in [0.830212362593, 0.830216234395]; BOUND 0.83021623439441151 (0x1.a9121a2eaa1fp-1)
    tcert.c    CHECKED: all 1331060056 classes of the set; g(s) in [0.830212362594, 0.830216234411]; BOUND 0.830216234411 (0x1.a9121a2ece8cp-1)

`ck.c` ran in one piece. The run of `tcert.c` is from two starts: the machine stopped it after 63 of 64
parts, and the second start took these 63 parts from the progress file and computed part 63. The sha256 of
the two data files were equal before and after the run of `ck.c`, before the first start of `tcert.c` and
after its stop, and before and after its second start (six times in all); the sha256 of `tcert.c` was taken
before and after the second start. `python3 readd.py 1` re-adds this run.

## References

- [KC2026] Ö. B. Kır and B. Çetin, Bounds 0.6656 <= beta <= 0.8356 for the Euclidean traveling salesman
  constant, preprint, 28 November 2026, revised 30 November 2026 (upper bound 0.8356 of page 12a): Section 9.
- [KC2026b] Ö. B. Kır and B. Çetin, Local dual solutions and finite-state certificates for the Euclidean
  traveling salesman constant, preprint and supplement, 18 December 2026 (upper bound 0.83034 of page 12a):
  Section 6, Appendix C, and Section S7 of the supplement. https://github.com/ozgunbaris/bhh-tsp-bounds
- [Kir2026b] W. Kirschenman, A rigorous upper bound for the Beardwood-Halton-Hammersley Euclidean TSP
  constant via sliding-window Poisson MDP, 2026 (upper bound 0.845488771640 of page 12a; the edge bound on a
  mesh). https://github.com/willk30/optimization-certificates, folder c12a-upper
- [O2026] D. O'Keefe, An upper bound for the Euclidean travelling salesman constant, preprint, 2026 (upper
  bound 0.8618 of page 12a).
- "Page 12a" is the page 12a of the public collection of optimization constants, teorth.github.io/optimizationproblems.
- `LEMMA_restricted.md` in this folder: Propositions R and R', Lemma K.
