# beta_TSP(3) <= 0.8940129: a column tour with a buffer rule

Manan Gupta, 25 December 2026. Status: computer-assisted, not peer reviewed. The bound is certified by two programs;
the second was written separately from the first, from the proof text alone (sections 1 to 6).

beta = beta_TSP(3) is the three-dimensional travelling salesman constant: for a Poisson process of intensity 1 in
Q_L = [0, L]^3, with T_L the length of a shortest tour, E T_L / L^3 -> beta (the Poissonised form of the
Beardwood-Halton-Hammersley theorem; any sequence L -> infinity may be used; see ../NOTE.md for the notation).

**Result.** beta_TSP(3) <= **0.8940129** (buffer of four points and four gap bins; with three bins 0.8968119, with a buffer of three
points 0.9067011). The previous value of this repository was 0.9235058 (../NOTE.md, columns
with blocks of six points); the published one is 1.0699 [BHH1959]. Simulations put the constant near 0.698.

**Theorem.** Let the parameters a, G, B, DM and the bin edges be as in section 1, let the tables Fbar, pbar be as
in sections 4 and 5, let h >= 0 be any function on the finite state set, and let g* be a number such that
inequality (5.1) holds at every state. Then **beta <= g***.

The rule is a way to choose the visiting order inside each column. The number g* comes out of a finite check.

## 0. Prior work, and what is new here

The method is not new. It was developed in 2026 for the planar constant beta_2 (page 12a of the optimization
constants repository), in strips instead of columns:

- [DC2026] Dong and Cao: strips, fixed blocks of consecutive points, one visiting order for each cell of a grid of
  gap classes and height classes, segment lengths bounded through second moments.
- [O2026] O'Keefe: the same block construction with the expected length of a segment bounded by the
  Edmundson-Madansky inequality on a mesh (a variable on an interval is replaced by the two-point law on its ends
  with the same mean; this is "Way 1" of section 4 below). Later versions of that work use a finite automaton on a
  sliding frontier with a table found by value iteration.
- [Kir2026b] Kirschenman: a sliding-window Poisson Markov decision process in one strip. The path has one head, up
  to four unvisited points wait in a window of six, the state holds gap classes and height bins, edge
  expectations are bounded by Edmundson-Madansky, and the average cost is bounded by a Bellman inequality for an
  arbitrary nonnegative bounded potential, summed along the strip ("telescoping"). This is the scheme of sections
  3 to 5 below, in the plane.
- [KC2026], [KC2026b] Kir and Cetin, and [Du2026-12a] Du: sliding-window strip rules with richer states (the pieces
  of the path form a linear forest; edges to the neighbouring strip), one certificate inequality per state for any
  table V >= 0, checked with upward rounding on up to 4e10 states.

What is taken from these works: the sliding window of unvisited points with a bounded lag, the state made of
position classes and gap classes, the two-point (Edmundson-Madansky) bound of the edge expectations, and the
certificate inequality (5.1) with an arbitrary nonnegative potential.

What is new here, as far as we know: the use of such a rule in three dimensions. None of the works above treats
d = 3. Here the strips become columns of square cross-section, the height class becomes a cell of a G x G grid,
and the table entries are three-dimensional integrals. The rule itself is the simplest of its kind (one path
head, a buffer of B = 3 or 4 unvisited points, no side edges). Two path heads in one column were tried in a
simulation only and were worse than one head with the same buffer; side edges to the next column were not tried.
The proof below is written out in full for columns so that the note can be read alone.

References for this section:
- [BHH1959] J. Beardwood, J. H. Halton, J. M. Hammersley, The shortest path through many points, Proc. Cambridge
  Philos. Soc. 55 (1959), 299-327.
- [DC2026] Z. Dong, J. Cao, New bounds for the Euclidean TSP constant, arXiv:2610.02809.
- [O2026] D. O'Keefe, An upper bound for the Euclidean travelling salesman constant, preprint, 2026,
  https://github.com/devinokeefe/travelling-salesman-constant-bounds
- [Kir2026b] W. Kirschenman, A rigorous upper bound for the Beardwood-Halton-Hammersley Euclidean TSP constant via
  sliding-window Poisson MDP, 2026,
  https://github.com/willk30/optimization-certificates/tree/ab5bedb47f8814abfc041291aa6f8dc27ed3b259/c12a-upper
- [KC2026] O. B. Kir, B. Cetin, Bounds 0.6656 <= beta <= 0.8356 for the Euclidean traveling salesman constant,
  preprint, 2026; [KC2026b] the same authors, Local dual solutions and finite-state certificates for the Euclidean
  traveling salesman constant, preprint, 2026, https://github.com/ozgunbaris/bhh-tsp-bounds
- [Du2026-12a] G. Du, Window-6 strip-TSP Markov decision process upper bound for the
  Beardwood-Halton-Hammersley constant, 2026,
  https://github.com/math-optimization-problems/c12a-bhh-tsp-constant

## 1. Parameters

- a > 0: side of the square cross-section of a column. lam = a^2.
- G >= 1: the cross-section [0, a]^2 is cut into a G x G grid of square cells of side w = a/G.
- NB >= 1 bins for a height gap: 0 = e_0 < e_1 < ... < e_{NB-1} < e_NB = infinity. Bin b is [e_b, e_{b+1}).
- B >= 1: the buffer size. DM >= B: the largest allowed lag.

Values used: a = 1.6, G = 4 or 5, B = 3, DM = 5, and a = 1.7, G = 4, B = 4, DM = 6; always NB = 3 with
e_1 = 0.4/lam, e_2 = 1.2/lam. Nothing below depends
on these values.

## 2. Columns, and what must be proved inside one column

Let L be a multiple of a. Cut Q_L into (L/a)^2 columns [ia, (i+1)a] x [ja, (j+1)a] x [0, L]. Take the columns in
serpentine order over the grid of cross-sections, so consecutive columns are adjacent.

In each column we choose a path through all its points (section 3). The tour is: the path of the first column,
a join to an end of the path of the next column, that path, and so on; one closing edge at the end. The paths are
used alternately upwards and downwards (a path is the same set of edges in both directions), so that a join links
two path ends that lie near the same face of Q_L.

**Lemma 2.1 (joins).** Suppose every nonempty column path starts at the lowest point of the column and ends at one
of its DM + 1 highest points. Then the expected total length of all joins and of the closing edge is O(L^2).

Proof. A join between two adjacent nonempty columns links two path ends near the same face z = 0 or z = L. Its
length is at most 2 sqrt(2) a + d + d', where d, d' are the distances of the two ends from that face. At the bottom
d is the height of the lowest point, an Exp(lam) variable cut at L. At the top d is at most the distance from the
top face to the (DM+1)-th highest point, a sum of DM + 1 independent Exp(lam) variables cut at L (the points seen
from the top face are again a Poisson process of rate lam). A join at the top links two top ends, so E(join) <= 2 sqrt(2) a + 2 (DM + 1)/lam. Empty columns
are skipped: alternate the directions over the nonempty columns only; a join that passes k empty columns costs at
most (k + 2) 2 sqrt(2) a + d + d', a column is empty with probability e^{-lam L}, and the expected extra cost is at
most (L/a)^2 O(L) e^{-lam L} -> 0. The closing edge is at most sqrt(3) L. There are at most (L/a)^2 joins. QED.

So beta <= g* follows from:

**Proposition 2.2.** There is a constant C, not depending on L, such that the expected length of the path of one
column is at most lam L g* + C (1 + sqrt(L)).

Indeed the sum over (L/a)^2 columns is L^3 g* + O(L^{5/2}), since lam / a^2 = 1.

## 3. The path inside one column

### 3.1 The column as a sequence
Fix a column and use coordinates (x, y, z) with (x, y) in [0, a]^2. Let g_1, g_2, ... be independent Exp(lam)
variables, S_k = g_1 + ... + g_k, and let (x_k, y_k) be independent uniform points of [0, a]^2, independent of the
gaps. Put P_k = (x_k, y_k, S_k). The points P_k with S_k <= L are exactly a Poisson process of intensity 1 in the
column, listed by height. N = #{k : S_k <= L} is their number. We call k the rank of P_k. The points with rank
> N are virtual: they lie above the column and are used only to define the order.

### 3.2 Discrete data
For each rank k let D_k = (cell of (x_k, y_k) in the G x G grid, bin of g_k). (Points on cell borders have
probability 0; put them in either cell.) The D_k are independent and identically distributed:

    P(D_k = (cell, b)) = p_b / G^2,     p_b = e^{-lam e_b} - e^{-lam e_{b+1}}     (e^{-lam infinity} = 0).

**Lemma 3.1 (product structure).** Conditionally on the whole sequence (D_k), the variables x_k, y_k, g_k
(k >= 1) are independent; x_k and y_k are uniform on the sides of the cell of rank k, and g_k has the law of an
Exp(lam) variable conditioned to lie in its bin.

Proof. The triples (x_k, y_k, g_k) are independent over k, and D_k is a function of the k-th triple alone. Inside
one triple the three coordinates are independent and D_k is a triple of functions of single coordinates. QED.

### 3.3 The rule
A state of the rule consists of
- the newest known rank K,
- the current rank c < K (already visited),
- the buffer U: a set of exactly B unvisited ranks <= K, with K in U,
such that every rank <= K outside U is visited, and every rank in U has lag K - r <= DM.

Start: c = 1, K = B + 1, U = {2, ..., B + 1}; rank 1 is visited. (This is a state because B <= DM.)

Step t = 1, 2, ...: choose u in U; if the smallest rank of U has lag DM, u must be that rank. The path goes from
P_c to P_u. Then c := u, U := (U \ {u}) u {K + 1}, K := K + 1. The new triple is again a state: lags grow by one,
the only rank that could reach lag DM + 1 was visited, and K + 1 is unvisited.

The choice of u is made by a **policy**: a fixed function of the discrete state

    s = ( the lags K - r of the ranks r in U;  the lag f = K - c;
          the cells of P_c and of the points of U;
          the bins of the gaps g_{K-Lmax+1}, ..., g_K ),

where Lmax is the largest of the lags in s. The set of discrete states is finite. The discrete state is a function
of D_1, ..., D_K, and after a step the next discrete state is a function of the old one, of u, and of D_{K+1}
(the cells are kept, the bins g_{K+1}, g_K, ... are kept as far as the new largest lag needs them; it is at most
one more than the old largest lag of the kept ranks, so nothing is needed that was dropped).

Write sigma(0) = 1 and sigma(t) for the rank visited at step t, and K_t = B + t for the newest known rank at
step t.

**Lemma 3.2 (bounded displacement).** For every policy, sigma is a bijection from {0, 1, 2, ...} onto the ranks
{1, 2, ...}, and t + B - DM <= sigma(t) <= t + B for t >= 1. In particular rank r is visited at a step
t with r - B <= t <= r + DM - B.

Proof. At step t the chosen rank is in U, so it is <= K_t = t + B and has lag <= DM. No rank is visited twice
(visited ranks leave U and never return). A rank r is known from step max(1, r - B) on and has lag DM at step
r + DM - B at the latest; if still unvisited then, it is the smallest rank of U (all smaller ranks have larger lag,
hence were visited) and is chosen. QED.

### 3.4 The actual path and its length
If N = 0 the column has no path. If N >= 1, the path of the column visits P_1, ..., P_N in the order in which
sigma lists them (the virtual ranks are skipped).

- It starts at P_1, the lowest point.
- Its last point has rank >= N - DM: all ranks <= N are visited by step T = N + DM - B (Lemma 3.2; if T <= 0 the
  path is the single point P_1), rank N is visited at a step >= N - B, so the last of them is visited at a step
  t >= N - B, and its rank is >= t + B - DM >= N - DM. So Lemma 2.1 applies.
- By the triangle inequality, skipping the virtual ranks does not lengthen the path. So

      length of the column path <= sum_{t=1}^{T} c_t,     c_t = |P_{sigma(t-1)} P_{sigma(t)}|,     (3.1)

  where the sum is empty if T <= 0.

## 4. The expected cost of a step is a table entry

For cells with offsets (dx, dy) in {0, ..., G-1}^2 and bins b_1, ..., b_l (l >= 1) define

    F(dx, dy; b_1, ..., b_l) = E sqrt(X^2 + Y^2 + Z^2),

where X, Y, Z are independent, X = dx w + w (V - V'), Y = dy w + w (V'' - V''') with V, V', V'', V''' independent
uniform on [0, 1] (so X has the triangular density on [(dx-1) w, (dx+1) w]), and Z = z_1 + ... + z_l with z_i
independent, z_i distributed as an Exp(lam) variable conditioned on bin b_i (density lam e^{-lam z} / p_{b_i} on
the bin). F is symmetric in (dx, dy) and in the bins.

**Lemma 4.1.** Let r < r' be two ranks, both functions of D_1, ..., D_K for some K >= r'. Then

    E[ |P_r P_{r'}|  given (D_k)_{k>=1} ] = F(|i - i'|, |j - j'|; bins of g_{r+1}, ..., g_{r'}),

where (i, j) and (i', j') are the cell indices of P_r and P_{r'}.

Proof. |P_r P_{r'}|^2 = (x_r - x_{r'})^2 + (y_r - y_{r'})^2 + (g_{r+1} + ... + g_{r'})^2. By Lemma 3.1, given the
D_k the variables x_r, x_{r'}, y_r, y_{r'}, g_{r+1}, ..., g_{r'} are independent with the stated laws; the difference of two uniforms on
intervals of length w whose left ends differ by (i' - i) w is (i' - i) w + w (V - V'), and the sign of the offset
does not change the law of the square. The ranks r, r' are fixed once the D_k are given. QED.

At step t the two ranks are c = sigma(t-1) and u = sigma(t), both functions of D_1, ..., D_{K_t}, and their lags
are at most DM + 1 and DM. So the number of gaps between them is between 1 and DM + 1, and their bins are part
of the discrete state. Hence

    E[ c_t given D_1, ..., D_{K_t} ] = cost(s_t, u) := F(offsets of the cells of c and u; bins between them),   (4.1)

a function of the discrete state s_t and the chosen u. (Lemma 4.1 conditions on all D_k; the result depends only
on D_1, ..., D_{K_t}, so the same value is the conditional expectation given D_1, ..., D_{K_t}.) We write
Fbar(s, u) for the table value Fbar at the arguments of cost(s, u).

**Table.** Let Fbar be numbers with Fbar >= F for every argument that can occur (l <= DM + 1). Any certified upper
bound may be used. Two ways:

*Way 1 (two-point laws; used by the first program).*
- Write f(X, Y, z_1, ..., z_l) = sqrt(X^2 + Y^2 + (z_1 + ... + z_l)^2). It is convex in each variable separately
  and f >= 0.
- If g is convex on [p, q] and mu is a measure on [p, q] with mass m and first moment m_1, then
  int g dmu <= w_p g(p) + w_q g(q) with w_q = (m_1 - p m)/(q - p), w_p = m - w_q (g lies below its chord).
- The variables are independent. So replacing them one after the other, each on each interval of a grid, by these
  two-point laws can only raise the expectation: F <= sum over grid points of (product of weights) f.
- Lateral grid: T = V - V' has density 1 - |t| on [-1, 1]; the grid is t_i = -1 + i/NT, so the kink t = 0 is a grid
  point and the density is a polynomial on every interval (exact mass and moment). X = w (dx + T).
- Height grid: multiples of a step u, with every bin edge a multiple of u. On [ku, (k+1)u] the density
  lam e^{-lam z}/p_b has mass e^{-lam k u}(1 - e^{-x})/p_b and puts the weights
  e^{-lam k u} th_0 / p_b at ku and e^{-lam k u} th_1 / p_b at (k+1)u, where x = lam u,
  th_1 = (1 - e^{-x}(1 + x))/x and th_0 = (1 - e^{-x}) - th_1.
- Unbounded last bin: beyond z_c = e_{NB-1} + ZT u use f(.., z) <= f(.., z_c) + (z - z_c) (f is 1-Lipschitz in each
  z_i). This is an atom of weight e^{-lam z_c}/p_b at z_c plus the constant eps = e^{-lam z_c}/(lam p_b), once for
  every gap of the word that lies in the last bin.
- The law of the sum of the lattice gaps is the convolution of the lattice laws. All weights are >= 0 and are
  rounded up; f is rounded up.

*Way 2 (density of the sum).*
- H(r) = E sqrt(r^2 + Z^2) is increasing and convex in r, and phi(s, t) = H(sqrt(s^2 + t^2)) is convex in (s, t).
- The density of Z = z_1 + ... + z_l at z is lam^l e^{-lam z} v(z) / (p_{b_1} ... p_{b_l}), where v(z) is the
  Lebesgue measure of {(z_1, ..., z_{l-1}) : z_i in bin b_i for i < l, z - z_1 - ... - z_{l-1} in bin b_l} (the slice
  of the box of bins, projected on l - 1 coordinates; not its Euclidean area). With lo_i = e_{b_i} and
  len_i = e_{b_i + 1} - e_{b_i} (possibly infinite),

      v(z) = (1/(l-1)!) sum over subsets S of {1..l} with all len_i finite for i in S
                 (-1)^{|S|} ( z - sum_i lo_i - sum_{i in S} len_i )_+^{l-1}        (for l = 1: the indicator of the bin).

- The tail z > zmax is bounded with sqrt(r^2 + z^2) <= r + z and an explicit integral of the density there.
- Upper bound of the (X, Y) integral: phi is at most its linear interpolant on each triangle of a grid that contains
  the lines X = dx w and Y = dy w (the kinks of the triangular densities), and the weight times a linear function
  is integrated exactly.

## 5. The finite check and the proof of Proposition 2.2

Let pbar_b >= p_b be upper bounds of the bin probabilities, and qbar >= 1/G^2. Let h be ANY function on the set of
discrete states with h >= 0. For a discrete state s and an allowed choice u, write s'(s, u, d) for the next
discrete state when the new rank has data d = (cell, b). Suppose the number g* satisfies, for every discrete state
s,

    min over allowed u of [ Fbar(s, u) + sum over d = (cell, b) of qbar pbar_b h(s'(s, u, d)) ]  -  h(s)  <=  g*.   (5.1)

In a program: for each state s and allowed u compute a number V(s, u) >= Fbar(s, u) + sum_d qbar pbar_b h(s'(s, u, d))
(upward rounding), and let g* >= max_s [ min_u V(s, u) - h(s) ]. The **policy** is: in state s choose the u with the
smallest computed V(s, u) (ties broken in any fixed way). It is a fixed function of s, so sections 3 and 4 apply
to it, and for this u the bracket in (5.1) is at most V(s, u) = min_u V(s, u) <= g* + h(s). We assume g* >= 0.

Remarks on rounding.
- h is not required to solve anything. It is a table of machine numbers, used exactly as stored. A poor h only
  makes g* larger.
- No stationary distribution is used. The probabilities enter only through the upper bounds qbar pbar_b, and
  because h >= 0 the sum in (5.1) is an upper bound of the true expectation sum_d P(d) h(s'), whatever the
  rounding error in qbar pbar_b. (The upper bounds need not sum to 1.)
- The left side of (5.1) is to be evaluated with upward rounding (or in interval arithmetic), and "-h(s)" exactly
  or rounded up.
- It is enough that (5.1) holds on a set of discrete states that contains the start states (lags 0, ..., B - 1 in U,
  f = B, all cells and bins) and is closed under the steps s -> s'(s, u, d). The first program checks all states.

**Lemma 5.1 (policy evaluation).** For the policy above and every n >= 1,

    E sum_{t=1}^{n} c_t  <=  n g* + max h.

Proof. Let s_t be the discrete state before step t and F_t the sigma-field of D_1, ..., D_{K_t}. s_t is
F_t-measurable. By (4.1), E[c_t | F_t] = cost(s_t, u_t) <= Fbar(s_t, u_t). The new data D_{K_t + 1} is independent
of F_t with the law of section 3.2, so E[h(s_{t+1}) | F_t] = sum_d P(d) h(s'(s_t, u_t, d)) <=
sum_d qbar pbar_b h(s'(s_t, u_t, d)), using h >= 0. With (5.1) for s = s_t and the policy's choice u = u_t:

    E[ c_t + h(s_{t+1}) - h(s_t) | F_t ] <= g*.

Take expectations and sum over t = 1..n: E sum c_t <= n g* + E h(s_1) - E h(s_{n+1}) <= n g* + max h. QED.

**Proof of Proposition 2.2.** Let n1 = ceil(lam L) + DM. By (3.1), with T = N + DM - B,

    length <= sum_{t=1}^{n1} c_t + R,     R = sum_{t=n1+1}^{T} c_t   (R = 0 if T <= n1).

- First term: by Lemma 5.1 its expectation is at most n1 g* + max h <= lam L g* + (DM + 1) g* + max h.
- R: by Lemma 3.2 both ranks of step t lie in [t + B - DM - 1, t + B], so
  c_t <= sqrt(2) a + (S_{t+B} - S_{t+B-DM-1}), a sum of DM + 1 consecutive gaps. Each gap occurs in at most DM + 1
  of these sums. So

      R <= sqrt(2) a (T - n1)_+ + (DM + 1) (S_{T+B} - S_{n1+B-DM})_+ .

  - E (T - n1)_+ <= E (N - lam L)_+ <= sqrt(lam L), since N is Poisson with mean lam L.
  - T + B = N + DM, and N + DM is a stopping time for the gaps (N + 1 is the first k with S_k > L), so by Wald
    E S_{N+DM} = E(N + DM)/lam = L + DM/lam.
  - j := n1 + B - DM >= lam L, so E (L - S_j)_+ <= E |S_j - j/lam| <= sqrt(j)/lam.
  - Hence E (S_{T+B} - S_j)_+ <= E (S_{N+DM} - L) + E (L - S_j)_+ <= DM/lam + sqrt(lam L + B + 1)/lam.
  So E R <= C' (1 + sqrt(L)) with C' depending only on a, B, DM.
QED.

This proves the Theorem. The gaps need no truncation in the proof: the last bin is unbounded, and its tail enters
only through the tail bound inside the table entries Fbar (section 4).

## 6. What a program has to do

1. Fbar: upper bounds of F(dx, dy; b_1..b_l) for 0 <= dx <= dy < G, 1 <= l <= DM + 1 and all multisets of bins.
2. pbar_b: upper bounds of p_b; qbar >= 1/G^2.
3. h: any table of numbers >= 0 on the discrete states (in practice: float value iteration, then shifted so that
   min h = 0). It is not part of the proof.
4. g* = the maximum over all discrete states of the left side of (5.1), rounded up.
5. Output g*. Then beta <= g*.

The size of the state set: G^(2(B+1)) cell tuples times the gap-bin words; for B = 3, DM = 5: 817,496,064 states
(G = 4) and 4,872,656,250 (G = 5); for B = 4, DM = 6, G = 4: 80,857,792,512.

**Remark 6.1 (smaller storage; no change of the proof).** Lemma 5.1 uses (5.1) only at the policy's choice. So a
program may store, instead of h, a table e >= 0 on the post-decision states p (the state after the choice of u and
before the data d of the new point), put

    h(s) = min over allowed u of [ Fbar(s, u) + e(p(s, u)) ]      (rounded up, so h >= 0),

let the policy take a minimising u, and check for every post-decision state p

    sum_d qbar pbar_b h(p.d) - e(p) <= g*.

Then for every state s and the policy's u: Fbar(s, u) + sum_d qbar pbar_b h(s'(s, u, d))
<= Fbar(s, u) + e(p(s, u)) + g* <= h(s) + g*, which is (5.1) at the policy's choice. The table e may be any
nonnegative table. In particular it may be given on the post-decision states whose current cell (i, j) has
0 <= i <= j <= (G - 1)/2 and extended to all others by the eight symmetries of the square (reflections of the two
axes and their swap) applied to all cells of the state. That is a choice of e and uses no symmetry of the problem:
the inequality above is checked at every post-decision state, and h is defined at every state by the first
display. With B = 4, DM = 6, G = 4 the stored table has 315,850,752 entries for 1,684,537,344 post-decision states
and 80,857,792,512 states.

Checks that are not part of the proof: a direct simulation of the policy on a Poisson column (it must agree with
g* up to the table slack and the simulation error), and Monte Carlo values of single table entries.

## 7. The two programs

**First program (program1/buffer_cert.c).** C with OpenMP, one rounding mode (downward, upper ends by negation;
iv.h and ivexp.h are the interval headers of ../../mst/interval/).
- Table: Way 1 of section 4, with lateral grid NT = 64, height lattice u = 5/1024 (the bin edges are 32 u and 96 u)
  and the last bin cut ZT = 1600 lattice steps above its edge.
- h: single-precision table found by value iteration and shifted to min h = 0. It is stored for the states whose
  current cell (i, j) has 0 <= i <= j <= (G - 1)/2 and extended to all states by the symmetries of the square
  (reflections of the two axes and their swap, applied to all cells of the state). This is only a choice of h:
  inequality (5.1) is then checked at every state, with the same h on both sides.
- It checks that the start configuration is in the state set and stops if a step leads outside it.

**First program, post-decision form (program1/buffer_cert_pd.c).** The same table code as buffer_cert.c (height
lattice u = 5/1156 for a = 1.7, so that the bin edges are again 32 u and 96 u). The check is done as in
Remark 6.1, with a single-precision table on 3 of the 16 current cells. It reproduces buffer_cert.c within 3e-7 at
three small settings (the stopping points of the two value iterations differ). CKPT=file saves the table every 5
sweeps. The program refuses to print a bound unless the table is finite and >= 0 at the start of the final
sweep and every residual is a finite number (Lemma 5.1 needs h finite).

**Second program (program2/bufcert.c, write-up program2/PROGRAM2.md).** Written from sections 1 to 6 without
reading the first program. It differs in three ways:
- rounding mode upward, its own interval code and its own exponential;
- the table uses the two-point laws on the four uniform variables of the lateral differences separately
  (lattice 1/n) and its own height lattice tau/lam;
- the check is done in post-decision form. It stores a table e >= 0 on the states after the choice of u and before
  the new point, puts h(s) = min_u [Fbar(s, u) + e(p(s, u))] (computed with upward rounding) and certifies
  sum_d qbar pbar_b h(p.d) - e(p) <= g* for every post-decision state p. For the minimising u this gives
  Fbar(s, u) + sum_d qbar pbar_b h(s'(s, u, d)) <= h(s) + g*, which is the inequality used in the proof of
  Lemma 5.1 (the lemma needs it only at the policy's choice).

**Second program with the smaller storage (program2/bufcert2.c, PROGRAM2.md section 4a).** bufcert.c with the
table e kept on the same part of the post-decision states and extended by the symmetries; the last pass runs over
all post-decision states. It returns the values of bufcert.c to all printed digits at the two settings with
B = 3 (logs/sym_g4_b3.log, sym_g5_b3.log).

## 8. Results

Three gap bins with edges 0.4/lam and 1.2/lam in rows 1 to 3; four bins with edges 0.3/lam, 0.8/lam, 1.6/lam in
row 4 (lam = a^2).

| setting | states | first program, g* <= | second program, g* <= | simulation of the policy |
|---|---|---|---|---|
| a = 8/5, G = 4, B = 3, DM = 5 | 817,496,064 | 0.9093324900 | 0.9093262504 | 0.90921 |
| a = 8/5, G = 5, B = 3, DM = 5 | 4,872,656,250 | 0.9067010880 | 0.9066959991 | 0.90657 |
| a = 17/10, G = 4, B = 4, DM = 6 | 80,857,792,512 | 0.8968118921 | 0.8968055191 | 0.89670 |
| **a = 17/10, G = 4, B = 4, DM = 6, four bins** | 533,649,686,528 | **0.8940128994** | **0.8940062054** | 0.89390 |

- Programs: rows 1 and 2: buffer_cert.c and bufcert.c; rows 3 and 4: buffer_cert_pd.c and bufcert2.c (Remark 6.1).
- Logs: program1/cert_G4.log, cert_G5.log, cert_B4.log, cert_B4_4bins.log; program2/logs/plan_n128.log,
  g5_n128.log, b4_run1.log, b4_run2.log.
- In every run: no interval failure, no thread in a wrong rounding mode.
- The residual over all post-decision states lies in [0.8968104, 0.8968119] in row 3 (first program), so the
  table is near the fixed point and the bound is near the best this setting allows.
- Previous value 0.9235058: the gain is 0.0141733, 0.0168047, 0.0266939 and 0.0294929.
- Row 3: 21 minutes (first program) and 18 minutes (second program) on 4 threads; 2.4 GB and 5 GB.
- Row 4: the bin edges are 0.3, 0.8 and 1.6 over lam. First program 59 minutes, 11.7 GB; second program about 80 minutes
  for the value iteration and 19 minutes for the check, 9.2 GB (4 threads). 8,338,276,352 post-decision states.

We state the weaker of the two programs in row 4, rounded up: **beta_TSP(3) <= 0.8940129**.

Checks that are not part of the proof:
- direct simulation of the policy of the first program on 2e7 points of a Poisson column: 0.90921, 0.90657 and
  0.89670 in the three rows, just below the certified values as it should be;
- small setting (G = 2, B = 2, DM = 3): first program 0.9462846, second program 0.9462704, simulation 0.94619;
- table entries against Gauss quadrature: the first program's entries are above the true values by 1e-5 to 5e-5
  (four entries), the second program's by 1e-6 to 1.3e-5 (six entries);
- the second program's state machine against a separately written Python one on small settings (PROGRAM2.md,
  section 3).

Other settings (float value of the finite problem with Monte Carlo tables; not certified):

| G | B | DM | cost per point |
|---|---|---|---|
| 4 | 2 | 3 | 0.9336 |
| 4 | 3 | 3 | 0.9232 |
| 4 | 3 | 4 | 0.9121 |
| 3 | 3 | 4, 5, 6 | 0.9173, 0.9147, 0.9142 |
| 2 | 4 | 5, 6 | 0.9243, 0.9223 |
| 4 | 3 | 4, with a = 1.5, 1.75, 1.9 | 0.9181, 0.9168, 0.9326 |

With B = 3 a finer grid of cells helps more than a longer lag, and the limit of fine grids is near 0.901 (simulation
of a rule that sees exact coordinates). A larger buffer helps more: the same simulation gives about 0.883 for
B = 4 and 0.870 for B = 5.

Buffer of four, second program only (bufcert.c with lattice n = 64, so each value is certified by one program):

| a | G | DM | bins | g* <= |
|---|---|---|---|---|
| 1.6 | 3 | 5 | 3 | 0.9084262 |
| 1.6 | 3 | 5 | 4 (edges 0.3, 0.8, 1.6 over lam) | 0.9065700 |
| 1.6 | 3 | 6 | 3 | 0.9055120 |
| 1.7 | 3 | 6 | 3 | 0.9045971 |
| 1.6 | 4 | 5 | 3 | 0.9024045 |

## 9. Consequence for the matching constant (remark)

For an even number of points, the edges of a tour split into two perfect matchings, so the shorter one has at most
half the tour length. Hence the three-dimensional minimum matching constant is at most g*/2 <= 0.4484060 (one
point may be left out when the number of points is odd; the usual de-Poissonisation applies).
