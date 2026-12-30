# A certificate on a closed set of states for the strip rule of [KC2026b]

Manan Gupta, December 2026. Computer-assisted, not peer reviewed.

What is to be checked: section 2 (Proposition R and R'), section 3 (the sets K and A), and that
section 5 is all a program needs. The places of [KC2026b] that the proof leans on are named at each step.

Everything here is a small addition to [KC2026b] (Ö. B. Kır, B. Çetin, the row 0.83034 of page 12a), whose
definitions, theorems and proofs are used as they stand: Definition 6.1 (strip rule with spurs), Definition 6.7
(revelation schedules, decision states, decision configurations), Theorem 6.8 (certificate), Proposition 6.5
(check over every state), and Appendix C (the statements C.1 to C.8, Proposition C.9, section C.4). The rule
and the certificate (U3) go back to [KC2026], Section 9.

## 1. Setting (all from [KC2026b])

A revelation schedule of window r, spur parameters, cost bounds (E). S is the set of decision states
s = (f, K): a live frontier state and a cell configuration. For s = (f, K) the outcomes of an arrival are the
decision configurations chi compatible with K, with the revelation weights w(chi | K) >= 0 that sum to 1. A
rule gives for every s and chi a threshold index nu(s, chi), an allowed choice sigma^0 and, if nu >= 1, an
allowed choice sigma^1 of the frontier state with the designated position closed; the next states are
Phi^i(s, chi) = (f^i, sh(chi)), i = 0, 1. B_V(s, chi) is the bracket (6.1). Theorem 6.8 of [KC2026b]: if
V : S -> R and g satisfy

    sum over chi compatible with K of w(chi | K) B_V(s, chi) <= V(s) + g        for every s = (f, K) in S,      (6.3)

then beta <= g.

The late-decision rule adds no edge at the arrivals n <= n_0 = r. The state s_{n_0} is (f_0, K) with f_0 the
start frontier state (the positions 1 to r - 1 isolated, position r the end of the path through P_1) and K the
cells revealed by the arrival of P_{n_0} (Appendix C of [KC2026b] names the start frontier state; its description
follows from Definition 6.1 and the proof of Proposition C.9). We call every (f_0, K), K any cell configuration,
a **start state**. (Below, K is also the name of a set of states in section 3; the context tells which.)

## 2. Statement

**Definition.** A set S' of decision states is **closed for a rule** if

- (R1) S' contains every start state (f_0, K);
- (R2) for every s = (f, K) in S' and every chi compatible with K with w(chi | K) > 0: Phi^0(s, chi) is in S',
  and Phi^1(s, chi) is in S' if nu(s, chi) >= 1.

**Proposition R.** Let S' be closed for a rule, and let V : S' -> R and g be such that (6.3) holds for every
s in S'. (By (R2) the brackets at the states of S' read V only at states of S'.) Then beta <= g, and the
statement of Theorem 6.8 on n uniform points holds with this g.

*Proof.* We go through Appendix C of [KC2026b] and say where the set of states is used.

(i) The statements C.1 to C.8 (C.5 is a definition) are statements about the strip variables, the pieces, the spur classes, the histories
and the cost of an arrival for a rule in the sense of Definition 6.7. They contain neither V nor (6.3). A rule
there is defined on all of S; outside S' we let our rule take any allowed choice with threshold index 0 (every
live frontier state has an allowed choice). This is a rule of Definition 6.7, so C.1 to C.8 hold for it.

(ii) For every n >= n_0 and every history h of the arrival of P_n with P(H_n = h) > 0, the state s_n on
{H_n = h} lies in S'. For n = n_0 it is a start state, which is in S' by (R1). Let n > n_0 and
P(H_n = h') > 0. By Lemma C.7, h' comes from a history h of the arrival of P_{n-1} with P(H_{n-1} = h) > 0,
a configuration chi compatible with the cells K of s = s(h), and a spur class j, with
P(H_n = h') = P(H_{n-1} = h) w(chi | K) p_rho(j); so w(chi | K) > 0. On {H_n = h'} the state is
s_n = Phi^i(s, chi) with i = 1 if j <= nu(s, chi) and i = 0 otherwise. By induction s is in S', and by (R2) so
is s_n (the case i = 1 needs nu(s, chi) >= 1, since j >= 1).

(iii) The chain in the proof of Proposition C.9. For n > n_0 and a history h with P(H_{n-1} = h) > 0 the proof
uses (6.3) at the one state s = s(h), which is in S' by (ii), and it reads V at s_{n-1} = s and at s_n, which
are in S' by (ii). So

    E l_n + E V(s_n) <= E V(s_{n-1}) + g          for n > n_0,

with finite terms because S' is finite, and the sum over n_0 < n <= nbar is at most
(nbar - n_0) g + max over S' of V - min over S' of V.

(iv) The two normalisations. Adding a constant to V on S' adds it to both sides of (6.3) at every state of S',
because the weights and the coefficients of V in a bracket sum to 1 and the brackets read V only on S'. So we
may assume min over S' of V = 0. Then g >= 0: at a state s of S' where V = 0, every bracket is at least 0
(cost bounds and Theta are >= 0, V >= 0 on S'), so the left side of (6.3) is >= 0 = V(s).

(v) The rest of the proof of Proposition C.9 (the completion of the path, the horizon nbar, the fourth moment)
and all of section C.4 do not use (6.3) or V outside S'. They go through with max over S' of V in the place of
max over S of V. QED

**Proposition R' (the check; after Proposition 6.5 of [KC2026b]).** Let S' be a set of decision states that
contains the start states, let zeta map S' into a finite set, V' >= 0 a table on its image and V = V' o zeta.
For s in S' and chi compatible with s call a pair (threshold index k, choices) **admissible** if it is allowed
by Definition 6.1 (threshold index 0 unless the frontier state allows a spur and the row is not empty; allowed
choices), Phi^0 is in S' and, in case k >= 1, Phi^1 is in S'. Suppose that every s in S' and every chi with positive weight has an
admissible pair, and let Bmin'(s, chi) be the minimum of the bracket over the admissible pairs and
g(s) = sum over chi of w(chi | K) Bmin'(s, chi) - V(s).

(a) The rule that takes the minimisers (and outside S' any allowed choice with threshold index 0, as in step (i)
of the proof of Proposition R) makes S' closed, and it satisfies (6.3) on S' with
g = max over s in S' of g(s). Hence beta <= g by Proposition R.

(b) The same holds for the maximum of the values that a program computes as in Proposition 6.5 (b) of
[KC2026b] (upper bounds of all inputs, every operation rounded upward, the threshold index and the choices
selected among the admissible pairs by any floating-point rule).

*Proof.* (a) (R1) is assumed, (R2) holds because the minimisers are admissible, and at s the left side of
(6.3) is g(s) + V(s). (b) is the proof of Proposition 6.5 (b): the selected rule is a rule whose pairs are
admissible, and its exact brackets are below the computed ones. One point is new. Proposition 6.5 (b) lets a
program sum out a coordinate of the outcome that no bracket at s reads. Here the test "next state in S'" reads
the outcome too. So a coordinate may be summed out only if neither the brackets nor the membership of the next
states reads it. With S' given as a bitmap over stored classes and membership read through the same storage
map this holds; it holds for the leaving cells, because the shift drops them. QED

## 3. From any list of classes to a closed set: K and A

This section says how a set that passes the test of Proposition R' is made from any list. It is not part of
the proof: Proposition R' asks only for two things that a check program tests itself at every state (the start
states are in S'; every state and outcome has an admissible pair). So the origin of a list, and any error in
making it, cannot make a wrong bound. They can only make g larger or the test fail.

Let zeta be the storage map and L any finite list of stored classes (points of the image of zeta).

- **A0** = all decision states s with zeta(s) in L.
- **K** = the largest subset X of A0 such that every s in X has, for every chi of positive weight, an allowed
  choice sigma^0 with Phi^0(s, chi) in X. (A union of two sets with this property has it, so the largest one
  exists. It is found by removing from A0 the states without such a choice until nothing changes.)
- **Condition (S).** Every start state (f_0, K) is in K. A program tests this and stops otherwise.
- **A** = the smallest subset Y of K that contains the start states and contains, with s, every Phi^0(s, chi)
  and Phi^1(s, chi) that lies in K, for every chi of positive weight and every allowed choice.

**Lemma K.** Under (S): (a) S' = K and S' = A both satisfy the assumptions of Proposition R'. (b) For s in A,
a pair is admissible for A if and only if it is admissible for K. So the rule, the brackets and g(s) at the
states of A are the same for S' = A and S' = K, and the maximum of g(s) over A is at most that over K.

*Proof.* (a) K contains the start states by (S), and every s in K and chi has a choice sigma^0 with Phi^0 in
K; with threshold index 0 this is an admissible pair for K. A contains the start states by definition, lies in
K, and for s in A the pair just named has Phi^0 in K, hence in A by the definition of A. (b) For s in A, a
next state of s lies in A if and only if it lies in K, by the definition of A and because A is a subset of K.
QED

So a program may store K and check all of it, or store only A (the part of K that the restricted rule can
reach from the start states with any admissible choices), which is smaller.

**Classes.** A program keeps K and A as sets of stored classes. This is right if two states with the same
image under zeta have next states with the same images, outcome by outcome and choice by choice, after the
relabelling of outcomes that the storage map uses (identity, or the reflection of the heights together with
the exchange of the two halves of the next height; the reflection also exchanges the cells of the leaving
point and needs equal bands on both sides). The removal of classes for K is repeated until nothing changes.
For the storage map of [KC2026b] (relevant digits and
reflection) this is the symmetry behind their stored table. A program that does not want to lean on it tests
every full state of a class, as the check of Proposition 6.5 (b) does anyway, and drops the class if one of
them fails; the set it ends with still passes the test of Proposition R' at every full state, which is all
that the proof uses.

**The start need not be forced.** Another route would be to show
that the start states may be left out of the set if the set can be reached from every state. We do not use
it: in our runs every start state is reached by the float rule anyway (remark 4), and with (R1) the proof
stays inside Appendix C of [KC2026b].

## 4. Remarks

1. How S' was found plays no part. A poor S' makes g larger or leaves a state without an admissible pair, and
   then there is no bound.
2. (R2) is over all outcomes with positive weight: the classes of the new spacing and height, the lookahead
   cells of the schedule (for the next-height bit of Corollary 6.13 the half of the next height), the finer
   cell of the leaving point if the schedule has one (Corollary 6.12), and both next states when a spur is
   offered.
3. The partitions of the schedule stay fixed and depend only on the age, as Remark 6.11 of [KC2026b] asks.
   Only the set of states and the rule are restricted, and a rule may depend on the state in any way.
4. The start states are (f_0, K) for all K. For r = 5 and the trivial schedule on the grid 3 x 4 these are
   1.54 percent of the stored classes (41,472 of 2,687,234), and the float rule visits all of them (62 percent of all visits). The
   exact set of the float rule from ONE start state contains all of them as well (grid 2 x 4 with spurs and
   the next-height bit: all 16,384 classes of the start frontier state are in the set of 80,469 classes that
   the second program reaches from one start class; the engine reaches 80,532 from all of them, taking all
   ties. An earlier count of 96,852 included targets of spurs of probability zero).
5. zeta may be the storage map of [KC2026b] (relevant digits and reflection) or any coarser map; S' need not
   be a union of its classes.
6. Proposition R uses (6.3) only at the states of S' and, through the rule of Proposition R', only for the
   pair that the rule takes there. No inequality is asked for any other choice, and none outside S'.

## 5. What a program has to do

The engine (makes the list and the table; nothing it does needs to be trusted):

1. From a list L: A0, then K by removal, test (S), then A (section 3).
2. Value iteration on A with the admissible pairs only, from any start table.

The check (a separately written program; the bound rests on it alone, that is on its own automaton with start
frontier state, allowed choices and transitions, its storage map, and its upper bounds for weights, cost bounds
and spur tables; it refuses table entries that are negative or not finite):

1. Read the list of S' (a bitmap over the stored classes with ranks) and the table V' >= 0 on it (any finite
   numbers >= 0).
2. Test (R1): every start state is in S'.
3. For every full state s of every listed class and every outcome of positive weight: minimise over the
   admissible pairs only; stop with
   "no bound" if there is none.
4. Evaluate g(s) with upward rounding at every state of S' (every full state, read through zeta, as in
   Proposition 6.5 (b)), and report the number of states of S' checked and the maximum.

## References

- [KC2026] Ö. B. Kır and B. Çetin, Bounds 0.6656 <= beta <= 0.8356 for the Euclidean traveling salesman
  constant, preprint, 28 November 2026, revised 30 November 2026 (upper bound 0.8356 of page 12a): Section 9.
- [KC2026b] Ö. B. Kır and B. Çetin, Local dual solutions and finite-state certificates for the Euclidean
  traveling salesman constant, preprint and supplement, 18 December 2026 (upper bound 0.83034 of page 12a):
  Section 6, Appendix C, and Section S7 of the supplement. https://github.com/ozgunbaris/bhh-tsp-bounds
- "Page 12a" is the page 12a of the public collection of optimization constants, teorth.github.io/optimizationproblems.
