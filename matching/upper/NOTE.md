# An upper bound for the 3D random matching constant (page 115a of the optimization constants repository): a buffer rule in hexagonal columns

Manan Gupta, 25 December 2026. Computer-assisted, not peer reviewed.

**Result.** beta_MM(3) <= **0.4043706**, where beta_MM(3) is the constant of the minimum matching of n random
points in the unit cube (limit of length / n^(2/3), each edge counted once).
The previous upper bound was 0.4188 (Bertsimas and van Ryzin 1990, equation (16)). The lower bound on the page is 0.2934.

- The bound is the output g* of a finite check (section 6) for one setting with four bins (section 1). Two
  programs, written separately, ran the check on all 2,129,152,606 discrete states: 0.4043705562 (program 1) and
  0.4043679678 (program 2). The larger value is the one stated.
- Two more settings, both with a = 19/10, were run by three separately written programs (section 9). Four bins:
  0.4049637444, 0.4049611461 and 0.4049625833. Three bins: 0.4062450892, 0.4062426128 and 0.4062440673.
  Program 3 has not run the main setting a = 2.
- Programs 2 and 3 were written from the text of this note, without use of program 1, and each builds its table in its own way.
- The files and run lines are in README.md.

Sections 2 to 8 are the proof that the output g* of a finite check is an upper bound: beta_MM(3) <= g*.
The method is the one of the notes for the 3D tour constant in this repository (tsp/buffer/NOTE.md and
tsp/hex/NOTE.md, below "the tour notes"):
columns, a rule that sees only discrete data, a table of expected lengths, a Markov decision problem.
What is new here: the decision is "match a pair" in place of "visit a point", the columns need no links, and the
cells are hexagons.

## 0. Normalisation

- For a finite set X in R^3, M(X) is the least total length of a matching that covers all points of X, except
  exactly one point when |X| is odd. Each edge is counted once.
- U_1, U_2, ... independent and uniform in [0,1]^3, X_n = {U_1, ..., U_n}. Then M(X_n) / n^{2/3} -> beta_MM(3)
  almost surely (Yukich 1998, Lecture Notes in Math. 1675; Steele 1981; Papadimitriou 1977), and in mean by
  Lemma 0.1 (M(X_n) / n^{2/3} <= 3, dominated convergence).
- Pi is a Poisson process of intensity 1 on R^3 and Q_L = [0, L]^3.

**Lemma 0.1 (worst case).** For every finite X in Q_L, M(X) <= 3 L |X|^{2/3}.

**Lemma 0.2.** E M(Pi n Q_L) / L^3 -> beta_MM(3) as L -> infinity along L = n^{1/3}, n = 1, 2, ...

Both are in the note for the lower bound 0.2934 of the same page (matching/NOTE.md in this repository): Lemma 0.1 is its Lemma 2 scaled by L, and Lemma 0.2
is steps 2 and 3 of the proof of its Proposition 1, which show |E M(X_n) - E M(Pi_n)| <= 3 (sqrt(n) + 1)^{2/3}
for a Poisson number of points Pi_n in the unit cube, and M(Pi_n) = M(Pi n Q_L) / L in law for L = n^{1/3}.
In one line: E M(Pi n Q_L) / L^3 = E M(Pi_n) / n^{2/3} = E M(X_n) / n^{2/3} + O(n^{-1/3}).

So it is enough to prove

    E M(Pi n Q_L) <= L^3 g* + o(L^3).                                                              (0.1)

## 1. Parameters

- a > 0, lam = a^2. C is 7, 19 or 37, and rho = 1, 2 or 3 is the matching radius (section 2).
- NB >= 1 bins for a height gap: 0 = E_0 < E_1 < ... < E_{NB-1} < E_NB = infinity. Bin b is [E_b, E_{b+1}).
  p_b = e^{-lam E_b} - e^{-lam E_{b+1}}.
- B >= 1 the buffer size, DM >= 1 the largest allowed lag.

Main setting: a = 2 (lam = 4), C = 37 (rho = 3), B = 4, DM = 5, NB = 4 with E_1 = 0.5/lam, E_2 = 1.2/lam,
E_3 = 2.2/lam. Two more settings have a = 19/10 (lam = 3.61): the same four bins, and NB = 3 with E_1 = 0.7/lam,
E_2 = 1.8/lam. (In section 9 the edges of program 1 appear in units of u with lam u = 1/80: u = 1/320 for a = 2
and u = 5/1444 for a = 19/10; 0.5, 1.2, 2.2 mean gaps are 40 u, 96 u, 176 u, and 0.7, 1.8 are 56 u, 144 u.)

## 2. Cells and the cross-section of a column

### 2.1 The cell lattice
- Unit vectors in the plane as in the tour notes: e_0 = (1, 0), e_1 = (-1/2, sqrt(3)/2), e_2 = (-1/2, -sqrt(3)/2).
  e_0 + e_1 + e_2 = 0 and e_m . e_n = -1/2 for m != n. Indices of e are taken mod 3.
- w > 0 is the side of a cell. f_0 = e_0 - e_2 = (3/2, sqrt(3)/2) and f_1 = e_1 - e_2 = (0, sqrt(3)).
  |f_0| = |f_1| = sqrt(3) and f_0 . f_1 = 3/2, so the angle between them is 60 degrees.
- For integers m = (m_0, m_1) the centre is z(m) = w (m_0 f_0 + m_1 f_1) = w (m_0 e_0 + m_1 e_1 - (m_0 + m_1) e_2).
  N(m) = m_0^2 + m_0 m_1 + m_1^2. Then |z(m)|^2 = 3 w^2 N(m), and z(m) - z(m') = z(m - m').
- The hexagon Hx has centre 0 and vertices w e_0, -w e_2, w e_1, -w e_0, w e_2, -w e_1. It is the union of the
  three rhombi R_k = { alpha e_k + beta e_{k+1} : 0 <= alpha, beta <= w }, k = 0, 1, 2, with disjoint interiors
  (tsp/hex/NOTE.md, section H1). Its area is (3 sqrt(3)/2) w^2, each rhombus has a third of it.
- The cells Hx + z(m), m in Z^2, tile the plane. (Hx is the set of points that are at least as near to 0 as to
  any other centre: the six nearest centres are +-w f_0, +-w f_1, +-w (f_0 - f_1), at distance sqrt(3) w in the
  directions 30, 90, 150, ... degrees, and the six lines halfway to them bound a regular hexagon with inradius
  sqrt(3) w / 2 and vertices in the directions 0, 60, ... degrees at distance w. Every other centre is at distance
  at least 3 w, so the line halfway to it is at distance at least 3 w / 2 > w from 0 and cuts nothing off.)

### 2.2 The cluster
- I = { m in Z^2 : N(m) <= rho^2 }. The values of N on Z^2 are 0, 1, 3, 4, 7, 9, 12, ..., taken by
  1, 6, 6, 6, 12, 6 pairs m for the values 0, 1, 3, 4, 7, 9. So |I| = 7, 19, 37 for rho = 1, 2, 3. C = |I|.
- The cross-section is K = union of the cells Hx + z(m), m in I. Its area is C (3 sqrt(3)/2) w^2. We fix w by

      C (3 sqrt(3)/2) w^2 = a^2,      that is  w^2 = 2 sqrt(3) a^2 / (9 C).

- Every point of K is within sqrt(3) w rho + w of 0, so diam K <= dK := 2 (sqrt(3) rho + 1) w.

**Lemma 2.1 (tiling).** There is a lattice T in the plane such that the sets K + t, t in T, cover the plane and
have disjoint interiors.

Proof. Identify m with the complex number m_0 + m_1 om, om = e^{i pi/3}; then N(m) = |m|^2, and Z^2 becomes the
ring Z[om] (om^2 = om - 1). Take al = (rho + 1) + rho om. N(al) = (rho+1)^2 + (rho+1) rho + rho^2 = 3 rho^2 + 3 rho + 1 = C.
The set al Z[om] is a subgroup of Z[om] of index N(al) = C (multiplication by al is a linear map of Z^2 with
determinant N(al)), and each of its nonzero elements al be has
N(al be) = C N(be) >= C. Two different m, m' in I have N(m - m') <= (2 rho)^2 < C (triangle inequality for the
absolute value, and 4 rho^2 < 3 rho^2 + 3 rho + 1 for rho <= 3), so m - m' is not in al Z[om]. So the C elements of I lie in C
different classes of Z[om] modulo al Z[om]; there are only C classes, so I has exactly one element in each.
Hence every m in Z^2 is m' + q for exactly one m' in I and one q in al Z[om]. Put T = { z(q) : q in al Z[om] }.
Then the cells Hx + z(m), m in Z^2, are exactly the cells Hx + z(m') + t with m' in I, t in T, each once. Since
the cells tile the plane, so do the sets K + t. QED

### 2.3 Symmetries
The rotation by 60 degrees about 0 and the reflection in the first axis map the set of centres z(m) onto itself,
keep |z(m)|, and map Hx onto itself. So they map cells of K onto cells of K. They generate a group of 12
isometries. This is used only for the choice of a table (section 7) and to save work in the table of section 5.

## 3. Columns in the cube

Let T be the lattice of Lemma 2.1. The columns are the sets (K + t) x [0, L] with t in T and K + t inside
[0, L]^2. Let nC be their number, and let Rest be the set of points of Q_L in no column.

- nC <= L^2 / a^2, because the sets K + t have area a^2 and disjoint interiors.
- A point x of [0, L]^2 lies in some K + t (Lemma 2.1). If K + t is not inside the square, it has a point
  outside, at distance at most dK from x. So x is within dK of the boundary of the square. Hence Rest lies in a
  set of volume at most 4 dK L^2, and E |Pi n Rest| <= 4 dK L^2.
- The points of Pi in one column, listed by height, are P_k = (v_k, S_k), k = 1, 2, ..., N, where
  S_k = g_1 + ... + g_k with independent Exp(lam) gaps g_k (lam = a^2 is the area of K), N is the number of k
  with S_k <= L, and the v_k are independent and uniform on K + t, independent of the gaps. We define the
  sequences g_k, v_k for all k >= 1; the points with S_k > L are virtual.

In each column the rule of section 4 produces a set of edges between points of that column (real ones), pairwise
without common end, and leaves at most B real points of the column unmatched (Lemma 4.1).

**Proposition 3.1.** There is a constant C', not depending on L, such that the expected total length of the
edges of the rule in one column is at most lam L g* + C' (1 + sqrt(L)).

**Proof of (0.1) from Proposition 3.1.** Let X be the set of the points of Pi n Q_L that are in Rest or are left
unmatched in their column. The edges of all columns together with an optimal matching of X form a matching of
Pi n Q_L that leaves at most one point free: by Lemma 4.1 every point of a column is matched inside its column
or is left unmatched there and so lies in X, and every other point lies in Rest (a point lies on the boundary of
a column with probability 0). Also |X| <= B nC + |Pi n Rest|. By Lemma 0.1 and Jensen (x -> x^{2/3} is concave),

    E M(X) <= 3 L E |X|^{2/3} <= 3 L (E |X|)^{2/3} <= 3 L (B nC + 4 dK L^2)^{2/3} = O(L^{7/3}).

So E M(Pi n Q_L) <= nC (lam L g* + C' (1 + sqrt(L))) + O(L^{7/3}) <= L^3 g* + O(L^{5/2}), because nC lam <= L^2. QED

No edge joins two columns, and no order of the columns is needed.

## 4. The rule in one column

We work with one column and move it so that t = 0.

- D_k = (cell of v_k, bin of g_k) for k >= 1. The cell is the m in I with v_k in Hx + z(m) (the boundaries of
  the cells have probability 0). The D_k are independent, and P(D_k = (m, b)) = p_b / C, because all cells have
  the same area.
- Time t = 0, 1, 2, ...: the ranks 1..t are known. U_t is the set of unmatched known ranks. U_0 is empty.
  The lag of a rank r at time t is t - r.
- **Invariant:** |U_t| <= B, and every rank of U_t has lag at most DM - 1 at time t.
- **Step t + 1.** Rank t + 1 becomes known. W = U_t u {t + 1}. By the invariant all lags (now t + 1 - r) are at
  most DM, and at most one rank of W has lag exactly DM, the smallest one. The rule chooses one of:
  - *wait*: allowed if |W| <= B and no rank of W has lag DM. Then U_{t+1} = W.
  - *match r < r'*, two ranks of W: if a rank of W has lag DM, then r must be that rank. The edge P_r P_{r'} is
    made, and U_{t+1} = W minus {r, r'}.
- A choice is always allowed: if wait is not allowed, then W has at least two ranks (either |W| = B + 1 >= 2, or
  W contains t + 1 and a rank of lag DM >= 1), and a pair that contains the smallest rank of W is allowed.
- The invariant holds again: after wait by its condition; after a match |U_{t+1}| = |W| - 2 <= B - 1, and the
  only rank that could have lag DM is the smallest of W, which is matched in that case.
- The step cost is c_{t+1} = |P_r P_{r'}| if a pair was matched, and 0 after wait.

**Discrete state.** s_t = ( the set of lags of U_t; the cell of each rank of U_t; the bins of the gaps
g_{t-mu+1}, ..., g_t ), where mu is the largest lag in U_t (no bins if U_t is empty or mu = 0). The rule is a
function: the choice at step t + 1 depends only on (s_t, D_{t+1}). Then s_{t+1} is a function of
(s_t, D_{t+1}) and of the choice. So s_t is a function of D_1, ..., D_t.
The bins of s_{t+1}: the bin of g_{t+1} followed by the bins of s_t, cut to the first mu' entries (newest gap
first), where mu' is the largest lag in U_{t+1}; no bins if U_{t+1} is empty or mu' = 0. So the bin of the new
gap is dropped when mu' = 0, and bins of older gaps are dropped when the oldest unmatched point is matched.

**Lemma 4.1 (what the rule leaves).** Stop after step N (the last real point). (i) All edges made at steps
t <= N join real points, and no two of them share an end. (ii) The unmatched real points are the ranks of U_N:
at most B. (iii) Every edge made at step t joins two ranks in [t - DM, t]; so its length is at most
dK + g_{t-DM+1} + ... + g_t (gaps with index < 1 are read as 0).

Proof. (i) At step t only ranks <= t are used, so an edge made at a step t <= N never has a virtual point as an
end, and a matched rank leaves U for good. (ii) By the invariant.
(iii) Both ranks are in W, so their lags are between 0 and DM. The two points are at lateral distance at most
dK and their heights differ by a sum of gaps with indices in (t - DM, t]. QED

**Lemma 4.2 (product structure).** Conditionally on the whole sequence (D_k), the points v_k and the gaps g_k
(k >= 1) are all independent; g_k has the law of an Exp(lam) variable conditioned on its bin; and v_k is uniform
on its cell. A uniform point of the cell Hx + z(m) can be written as

    v = w ( m_0 e_0 + m_1 e_1 - (m_0 + m_1) e_2 + sigma e_kap + tau e_{kap+1} ),

where kap is uniform on {0, 1, 2}, sigma and tau are uniform on [0, 1], and kap, sigma, tau are independent.

Proof. The pairs (v_k, g_k) are independent over k, and D_k is a function of the k-th pair alone; v_k and g_k are
independent, the cell is a function of v_k and the bin a function of g_k. This gives the first three claims. The
cell is z(m) + Hx, and Hx is the union of the rhombi R_0, R_1, R_2 of equal area with disjoint interiors, so a
uniform point of Hx is in R_kap with a uniform kap and is then uniform on R_kap. R_kap is the image of the square
[0, w]^2 under the linear map (alpha, beta) -> alpha e_kap + beta e_{kap+1}, which has a constant Jacobian, so
alpha / w and beta / w are independent and uniform on [0, 1]. QED

## 5. The expected cost of a step is a table entry

For two cells m, m' in I and bins b_1, ..., b_l (1 <= l <= DM) define

    F(m, m'; b_1, ..., b_l) = E sqrt( |Delta|^2 + Z^2 ),

where Delta = v - v' for two independent uniform points v of Hx + z(m) and v' of Hx + z(m'), Z = z_1 + ... + z_l
with z_n distributed as an Exp(lam) variable conditioned on bin b_n, and all are independent.

**Lemma 5.1.** Let r < r' <= t be two ranks that are functions of D_1, ..., D_t. Then
E[ |P_r P_{r'}| given (D_k) ] = F(cell of r, cell of r'; bins of g_{r+1}, ..., g_{r'}).

Proof. |P_r P_{r'}|^2 = |v_r - v_{r'}|^2 + (g_{r+1} + ... + g_{r'})^2, and Lemma 4.2 gives the joint law of the
variables on the right given (D_k). The ranks are functions of (D_k), so they are fixed under the condition. QED

So for the choice delta = (match r < r') made at step t + 1 (a function of D_1, ..., D_{t+1}),

    E[ c_{t+1} given D_1, ..., D_{t+1} ] = cost(delta) := F(cell of r, cell of r'; bins of g_{r+1}, ..., g_{r'}),      (5.1)

and cost(wait) = 0. The word has length r' - r <= DM by Lemma 4.1 (iii), and its bins are part of (s_t, D_{t+1}).
(First condition on all D_k, then use that the right side depends on D_1, ..., D_{t+1} only.)

**F as a mean of nine entries of the tour kind.** By Lemma 4.2, with kap, kap' uniform and independent,

    F(m, m'; word) = (1/9) sum over kap, kap' in {0, 1, 2} of Frh(m, kap; m', kap'; word),
    Frh = E sqrt( |Delta|^2 + Z^2 ),
    Delta = w [ (m_0 - m'_0) e_0 + (m_1 - m'_1) e_1 - (m_0 + m_1 - m'_0 - m'_1) e_2
                + sigma e_kap + tau e_{kap+1} - sigma' e_kap' - tau' e_{kap'+1} ],

with sigma, tau, sigma', tau' independent and uniform on [0, 1]. Write Delta = w (X_0 e_0 + X_1 e_1 + X_2 e_2):

| case | X_kap | X_{kap+1} | X_{kap+2} |
|---|---|---|---|
| kap' = kap | d_kap + (sigma - sigma') | d_{kap+1} + (tau - tau') | d_{kap+2} |
| kap' = kap + 1 | d_kap + sigma | d_{kap+1} + (tau - sigma') | d_{kap+2} - tau' |
| kap' = kap + 2 | d_kap + (sigma - tau') | d_{kap+1} + tau | d_{kap+2} - sigma' |

where d_0 = m_0 - m'_0, d_1 = m_1 - m'_1, d_2 = -(d_0 + d_1) are integers. (In the second case e_{kap'} = e_{kap+1}
and e_{kap'+1} = e_{kap+2}; in the third e_{kap'} = e_{kap+2} and e_{kap'+1} = e_kap.) This is the table of
section H4.2 of tsp/hex/NOTE.md with the integers d added; there the third entry of the first row was 0 and is now
the constant d_{kap+2}. X_0, X_1, X_2 are independent. As there,

    Delta = w (A e_0 + B' e_1),   A = X_0 - X_2,   B' = X_1 - X_2,   |Delta|^2 = w^2 (A^2 + B'^2 - A B').

Lemma H4.2 of tsp/hex/NOTE.md (in its section H4.3; sqrt(|Delta|^2 + Z^2) is a norm of an affine function of all the
variables, so it is convex in each of them) holds word for word. The steps of section H4.4 of tsp/hex/NOTE.md that
turn it into a certified upper bound carry over: the lattice for the heights, the two-point step on a grid for
each X that is not a constant, and the grid in r. The grid in r must reach dK. Radii are rounded up in a
program, so its grid must reach the largest rounded-up radius, and the program must stop without a bound if a
radius falls outside the grid (as in H4.4).

Besides convexity, H4.4 uses two more facts, which hold here unchanged: sqrt(r^2 + z^2) is 1-Lipschitz in z
(for the unbounded part of the last bin), and Hnu(r) is nondecreasing in r (for the grid in r).

What changes against H4.4:
- (a) w^2 = 2 sqrt(3) a^2 / (9 C) (section 2.2), not 2 sqrt(3) a^2 / (9 G^2): the cell is a hexagon, a rhombus has side w.
- (b) the grid in r goes up to dK, not 2 s;
- (c) an X that is a constant (the integer d_{kap+2} in the first row of the table) is one node of weight 1, also when it is not 0;
  an X of the form "integer minus a uniform variable" (second and third row) has the nodes d - q/NT, q = 0, ..., NT,
  with the same weights as "integer plus a uniform variable";
- (d) the result is the mean over the nine pairs of rhombi (a factor 1/9, rounded up in a program);
- (e) words have length l <= DM, not DM + 1.

The formula for Delta contains m and m' only through the integers d_0, d_1. So F(m, m'; word) depends on the two
cells only through the difference d = m - m', and a program may compute one entry for each difference that
occurs (127 differences for C = 37). This is an identity, not a use of symmetry.

Any numbers Fbar(m, m'; word) >= F(m, m'; word) may be used in section 6.

Symmetries of F: F(m, m'; .) = F(m', m; .); F does not depend on the order of the bins; and
F(g m, g m'; .) = F(m, m'; .) for the 12 isometries g of section 2.3. A program that computes one pair in each
class relies on this and should say so.
Reason for the last identity: g maps the cell Hx + z(m) onto the cell Hx + z(g m) (section 2.3), keeps the uniform
law on a cell and keeps distances; the heights are not touched.

## 6. The finite check

Let pbar_b >= p_b and qbar >= 1/C. Let Fbar >= F, and costbar(delta) = Fbar(...) as in (5.1), costbar(wait) = 0.
Let h >= 0 be any function with finite values on the discrete states. For a state s and data d = (m, b) of the new point let
A(s, d) be the set of allowed choices and s'(s, d, delta) the next state.

**Check.** For every discrete state s,

    sum over d = (m, b) of  qbar pbar_b  min over delta in A(s, d) of [ costbar(delta) + h(s'(s, d, delta)) ]  <=  h(s) + g*.      (6.1)

**Lemma 6.1.** If (6.1) holds for all s, then for the rule that takes at each step a delta that attains the
minimum in (6.1) (the first one in a fixed order), E (c_1 + ... + c_n) <= n g* + h(s_0) for every n >= 0.

Proof. The rule is a function of (s_t, D_{t+1}), as section 4 requires. By (5.1) and since s_{t+1} is a function
of D_1, ..., D_{t+1},

    E[ c_{t+1} + h(s_{t+1}) given D_1, ..., D_t ] = sum_d (p_b / C) [ cost(delta) + h(s'(s_t, d, delta)) ]
                                                  <= sum_d qbar pbar_b [ costbar(delta) + h(s'(s_t, d, delta)) ] <= h(s_t) + g*,

where delta is the choice of the rule for (s_t, d). The first equality uses that D_{t+1} is independent of
D_1, ..., D_t with P(D_{t+1} = (m, b)) = p_b / C; the inequality uses that every term is >= 0. Take expectations
and sum over t = 0, ..., n - 1: E (c_1 + ... + c_n) + E h(s_n) <= n g* + h(s_0). Drop E h(s_n) >= 0. QED

**g* >= 0.** If (6.1) holds for all s, then g* >= 0: by Lemma 6.1, 0 <= E (c_1 + ... + c_n) <= n g* + h(s_0) for
all n. This is used in the next proof and in section 3 (nC lam L g* <= L^3 g*).

**Proof of Proposition 3.1.** The edges of the rule in the column are those of the steps t <= N. Let
n0 = ceil(lam L). Since c_t >= 0,

    sum_{t <= N} c_t <= sum_{t <= n0} c_t + sum_{n0 < t <= N} c_t.

The first sum has expectation at most n0 g* + h(s_0) <= lam L g* + g* + h(s_0) by Lemma 6.1. For the second, by
Lemma 4.1 (iii), c_t <= dK + g_{t-DM+1} + ... + g_t, and each gap g_j occurs for at most DM values of t, so

    sum_{n0 < t <= N} c_t <= dK (N - n0)^+ + DM (S_N - S_{n0-DM})^+ <= dK (N - n0)^+ + DM (L - S_{n0-DM})^+

(S_j = 0 for j <= 0; S_N <= L). N is Poisson with mean lam L, so E (N - n0)^+ <= E |N - lam L| <= sqrt(lam L).
With j = max(n0 - DM, 0): S_j has mean j / lam and variance j / lam^2, so
E (L - S_j)^+ <= |L - j / lam| + sqrt(j) / lam <= (DM + 1) / lam + sqrt(lam L + 1) / lam.
Together: E sum_{t <= N} c_t <= lam L g* + C' (1 + sqrt(L)) with a constant C' that depends on lam, DM, dK, g*
and h(s_0) only. QED

**Number of states.** The discrete states are: a set Lam of lags in {0, ..., DM - 1} with at most B elements, a
cell for each of them, and mu = max Lam bins (mu = 0 for the empty set). Their number is the sum over Lam of
C^{|Lam|} NB^{mu}. For C = 37, B = 4, DM = 5, NB = 3 this is 687,594,311. The left side of (6.1) has C NB = 111
terms for each state, with at most 10 choices each (10 pairs when W has five ranks; 6 pairs or wait when it has four).

## 7. The table h and the symmetries

h may be any finite function >= 0. The intended one comes from float value iteration. Plain value iteration
does not converge here: the number of unmatched points changes by one at every step, so the chain has period 2.
Use the damped step h <- (h + left side of (6.1) with float tables) / 2 minus a constant, and at the end subtract
the minimum, so that min h = 0. Rounding of the stored numbers does not matter for the proof.

**Storage rule.** For a state s with nonempty U let g_s be the first of the 12 isometries (in a fixed order) that
brings the cell of the largest lag of s into a fixed set of cells that meets every orbit. Put h(s) = T[g_s . s],
where g_s is applied to all cells of s and T is a table on the states whose cell of largest lag lies in that set.
This is a choice of h and nothing else. The check (6.1) is made at every state s with this h. The proof does not
use that the maps are symmetries; the symmetry is the reason why the choice loses nothing.
A program may also store h for every state and use no storage rule; programs 1 and 2 do that, and use the
symmetries at most inside their float iteration.

## 8. What a program has to do

1. Fbar >= F(m, m'; b_1..b_l) for all ordered pairs of cells (or one pair in each class of section 5), all
   1 <= l <= DM and all multisets of bins.
2. pbar_b >= p_b; qbar >= 1/C.
3. Any table h >= 0 of finite numbers on the discrete states. The program must stop without a bound if an entry of
   h, an entry of the table that is used, or a residual is infinite or not a number.
4. g* = the maximum over all discrete states s of (left side of (6.1), rounded up) - h(s), rounded up.
   A minimum computed with upward rounding is at least the true minimum, so (6.1) then holds with the true left
   side and this g*; Lemma 6.1 is applied to the rule that takes the exact minimiser.
   h is the table as it is stored: the check must read the stored numbers (for example single precision values)
   exactly, and the upward rounding applies to the whole expression "left side minus h(s)".
5. Output g*. Then beta_MM(3) <= g*.

## 9. Numbers

Program 1 (program1/mcert.c, and mcert1a.c for the four-bin settings): run line
`mcert AN AD RHO B DM UN UD NT ZT sweeps E_1 ...` with a = AN/AD, u = UN/UD the lattice step for heights, bin
edges E_b u, NT nodes per rhombus side, ZT lattice cells above the last edge.
Program 2 (program2/cert2.c): run line `cert2 AN AD RHO B DM mesh sweeps x_1 ...` with bin edges x_b / lam.

| setting | states | program 1 | program 2 | program 3 |
|---|---|---|---|---|
| 7 cells, a = 9/5, B = 3, DM = 5, edges 0.4/lam, 1.2/lam | 219,290 | 0.4319205747 | 0.4319014258 | 0.4319202190 |
| 37 cells, a = 19/10, B = 4, DM = 5, edges 0.7/lam, 1.8/lam | 687,594,311 | 0.4062450892 | 0.4062426128 | 0.4062440673 |
| 37 cells, a = 19/10, B = 4, DM = 5, edges 0.5/lam, 1.2/lam, 2.2/lam | 2,129,152,606 | 0.4049637444 | 0.4049611461 | 0.4049625833 |
| **37 cells, a = 2, B = 4, DM = 5, edges 0.5/lam, 1.2/lam, 2.2/lam** | 2,129,152,606 | 0.4043705562 | 0.4043679678 | not run |

The programs use different tables Fbar (all are upper bounds of F), so their values of g* differ a little.

Table entries Fbar(d; one gap in bin b) of program 1, d = m - m':

| setting | d | bin | Fbar |
|---|---|---|---|
| 7 cells, a = 9/5, u = 5/1296, edges 32 u and 96 u, NT = 32 | (0, 0) | 0 | 0.357418795 |
| the same | (0, 0) | 2 | 0.786539896 |
| the same | (1, 0) | 0 | 0.787082493 |
| the same | (2, 0) | 0 | 1.489323254 |
| 37 cells, a = 19/10, u = 5/1444, edges 56 u and 144 u, NT = 64 | (0, 0) | 0 | 0.191728457 |
| the same | (0, 0) | 2 | 0.797100898 |
| the same | (1, 0) | 0 | 0.375428142 |
| the same | (6, 0) | 0 | 2.020378246 |

All entries with one or two gaps are in program1/table_small.txt and program1/table_main.txt (lines
"F l d_0 d_1 bins value"). The printed decimals in this table and in those files are cut off, not rounded up:
program 1 prints them in its downward rounding mode. The numbers used inside the program are the upper bounds.
Only its lines CERTIFIED and beta_MM are printed rounded up.

## 10. Remarks

- The proof is on paper (sections 0 to 8) plus the finite check by the programs. There is no formal proof.
- A direct simulation of the rule on random columns (float, not part of the proof) gives a cost per point of
  0.40432 for the main setting, just below its g*, as it should.
- The page value 0.4188 is from Bertsimas and van Ryzin (1990), equation (16). This note does not use it.
- A wider buffer (B = 5), other bin edges and other sides a gave larger values; see README.md.

## References

- D. Bertsimas, G. van Ryzin, An asymptotic determination of the minimum spanning tree and minimum matching
  constants in geometrical probability, Oper. Res. Lett. 9 (1990), 223-231.
- J. E. Yukich, Probability Theory of Classical Euclidean Optimization Problems, Lecture Notes in Math. 1675, 1998.
- J. M. Steele, Subadditive Euclidean functionals and nonlinear growth in geometric probability, Ann. Probab. 9 (1981), 365-376.
- C. H. Papadimitriou, The probabilistic analysis of matching heuristics, Proc. 15th Allerton Conf., 1977, 368-378.
