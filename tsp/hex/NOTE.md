# The buffer rule in hexagonal columns: beta_TSP(3) <= 0.8822029

Manan Gupta, 26 December 2026. Computer-assisted, not peer reviewed.

- **Result: beta_TSP(3) <= 0.8822029.** The columns have a regular hexagon of area a^2 as cross-section, a = 17/10,
  cut into 27 rhombic cells; buffer B = 4, largest lag DM = 6, three bins for a height gap. Two programs, written
  separately (the second from this text), have run this setting: g* <= 0.8821992886 (program1/hexsym.c) and
  g* <= 0.8822028685 (program2/colsym.c). The weaker value is stated.
- **Further setting, 12 cells** (the earlier form of this text): four bins, the same a, B and DM:
  g* <= 0.8895530906 (program1/hexcert.c) and g* <= 0.8895612960 (program2/colcert.c), so 0.8895613.
  Square columns (../buffer/NOTE.md, below "the note"): 0.8940129.
- **What changes against the note:** the columns of the buffer rule get a regular hexagon of area a^2 as
  cross-section, cut into 3 G^2 rhombic cells (G = 3: 27 cells; G = 2: 12 cells).
- **What stays:** the rule, the discrete state, the inequality (5.1) and its proof. Only the cells, the linking of
  the columns, the table of expected step lengths and the storage rule change.
- **New for 27 cells:** nothing in the proof; sections H1 to H5 are written for every G. The table of the finite
  check is stored by a pair of cells (section H6), and only the configurations that can occur are kept
  (section H5). The runs are listed in README.md, small settings for comparison in section H8.
- **Names.** "The first program" means hexcert.c (12 cells) and hexsym.c (27 cells); they have the same code for
  the table of step lengths. "The second program" means colcert.c and colsym.c, in the same way.

Sections H1 to H7 can be read alone. They name the place of the note that each one replaces.

## H1. Parameters and cells (replaces section 1 of the note)

- a > 0, lam = a^2. The cross-section of a column is a regular hexagon H of area a^2. Its side s has

      s^2 = 2 sqrt(3) a^2 / 9          (the area of a regular hexagon of side s is (3 sqrt(3)/2) s^2).

- Three unit vectors in the plane: e_0 = (1, 0), e_1 = (-1/2, sqrt(3)/2), e_2 = (-1/2, -sqrt(3)/2).
  Indices are taken mod 3. e_0 + e_1 + e_2 = 0, and e_m . e_n = -1/2 for m != n.
- H has centre 0 and vertices s e_0, -s e_2, s e_1, -s e_0, s e_2, -s e_1 (in this order around H).
- **Three rhombi.** R_k = { alpha e_k + beta e_{k+1} : 0 <= alpha, beta <= s }, k = 0, 1, 2. R_k is the
  parallelogram with vertices 0, s e_k, s (e_k + e_{k+1}) = -s e_{k+2}, s e_{k+1}. The three segments from 0 to
  s e_0, s e_1, s e_2 cut H into exactly these three pieces. So H = R_0 u R_1 u R_2, with disjoint interiors.
- **Cells.** G >= 1, w = s/G. The cell c = (k, i, j), with k in {0, 1, 2} and 0 <= i, j < G, is

      cell(k, i, j) = { w ( (i + sigma) e_k + (j + tau) e_{k+1} ) : 0 <= sigma, tau <= 1 }.

  There are C = 3 G^2 cells. Index of a cell in programs: k G^2 + i G + j. Every cell is a rhombus of side w with
  area w^2 sqrt(3)/2 = a^2 / C. So a uniform point of H lies in each cell with probability exactly 1/C.
- NB >= 1 bins for a height gap, 0 = e_0 < e_1 < ... < e_{NB-1} < e_NB = infinity (these e_b are numbers, not the
  vectors above; the vectors always carry the index of a direction). Bin b is [e_b, e_{b+1}).
  p_b = e^{-lam e_b} - e^{-lam e_{b+1}}.
- B >= 1 the buffer size, DM >= B the largest allowed lag.

Values used for the result: a = 17/10 (lam = 2.89), G = 3 (27 cells), B = 4, DM = 6, NB = 3 with the bin edges
e_1 = 0.55/lam, e_2 = 1.5/lam (that is 44 u and 120 u with u = 5/1156, lam u = 1/80).
Further setting: G = 2 (12 cells), NB = 4 with the bin edges e_1 = 0.3/lam, e_2 = 0.8/lam, e_3 = 1.6/lam
(24 u, 64 u, 128 u), the other values the same.

## H2. Columns and their linking (replaces section 2 of the note)

**The points.** Let Pi be a Poisson process of intensity 1 on the slab R^2 x [0, L]. Its points in a translate
Q of the cube [0, L]^3 are a Poisson process of intensity 1 in a cube of side L. A closed tour through a finite
set that contains Pi n Q, with the other points skipped, is a closed tour through Pi n Q that is not longer
(triangle inequality). So it is enough to bound the expected length of a tour through all points of Pi that lie
in a family of columns whose union contains Q.

**The columns.** The hexagons H(m, r) = H + (3 s m / 2, sqrt(3) s (r + (m mod 2)/2)), m and r integers, tile the
plane (H has width 2 s in the first coordinate and height sqrt(3) s in the second). A point (x, y) of H(m, r)
has |x - 3 s m / 2| <= s and |y - sqrt(3) s (r + (m mod 2)/2)| <= sqrt(3) s / 2. Take the square
[s, s + L] x [sqrt(3) s, sqrt(3) s + L]. Every hexagon that meets it has 0 <= m <= M - 1 and 0 <= r <= R - 1,
where

    M = floor( (L + 2 s) / (3 s / 2) ) + 1,        R = floor( L / (sqrt(3) s) + 3/2 ) + 1.

The block of columns is H(m, r) x [0, L] for 0 <= m < M, 0 <= r < R. Their number is

    M R <= ( L / (3 s / 2) + 3 ) ( L / (sqrt(3) s) + 3 ) = L^2 / a^2 + O(L)        (since (3/2) sqrt(3) s^2 = a^2).

**The order (a snake).** Take m = 0, 1, ..., M - 1 in turn; for even m take r = 0, 1, ..., R - 1, for odd m take
r = R - 1, ..., 0. Two consecutive columns are H(m, r), H(m, r +- 1) or H(m, r), H(m + 1, r) with r = 0 or R - 1.
In both cases the centres are at distance sqrt(3) s (in the second case they differ by (3 s / 2, +- sqrt(3) s / 2)),
so the two hexagons share a side, and two points of them are at lateral distance at most sqrt(3) s + 2 s < 4 s.
More generally two points in columns that are n steps apart in the order are at lateral distance at most
(n sqrt(3) + 2) s.

The tour: the path of the first column (section H3), a join to an end of the path of the next column, and so on;
one closing edge. The paths are used alternately upwards and downwards.

**Lemma H2.1 (joins).** Suppose every nonempty column path starts at the lowest point of the column and ends at
one of its DM + 1 highest points. Then the expected total length of all joins and of the closing edge is O(L^2).

Proof. As Lemma 2.1 of the note, with 4 s in place of 2 sqrt(2) a: a join between two consecutive nonempty
columns is at most 4 s + d + d', where d, d' are the distances of the two path ends from the face z = 0 or z = L
near which both lie; E d <= 1/lam at the bottom and E d <= (DM + 1)/lam at the top. A join that passes n empty
columns is at most (n sqrt(3) + 4) s + d + d' with d, d' <= L (the two columns are n + 1 steps apart, so the
lateral part is at most ((n + 1) sqrt(3) + 2) s, and sqrt(3) + 2 < 4); a column is empty with probability e^{-lam L}, so
the expected extra cost of empty columns is at most M R O(L) e^{-lam L} -> 0. The closing edge is at most
sqrt(3) L + O(1) (the block has diameter at most that). There are at most M R = O(L^2) joins. QED.

**Proposition H2.2.** There is a constant C', not depending on L, such that the expected length of the path of
one column is at most lam L g* + C' (1 + sqrt(L)).

Then the tour has expected length at most M R (lam L g* + C' (1 + sqrt(L))) + O(L^2) = L^3 g* + O(L^{5/2}),
because M R lam = L^2 + O(L). Hence beta_TSP(3) <= g*.

## H3. The rule and the discrete state (section 3 of the note, with cells of H)

Nothing changes except the meaning of "cell". For reference:

- In one column the points are P_k = (v_k, S_k), k = 1, 2, ..., listed by height: S_k = g_1 + ... + g_k with
  independent Exp(lam) gaps g_k, and v_k independent uniform points of H, independent of the gaps. Points with
  S_k > L are virtual.
- D_k = (cell of v_k, bin of g_k). The D_k are independent, P(D_k = (c, b)) = p_b / C.
- State: the newest known rank K, the current rank c < K (visited), the buffer U of exactly B unvisited ranks
  <= K with K in U; every rank <= K outside U is visited; every rank of U has lag K - r <= DM.
  Start: c = 1, K = B + 1, U = {2, ..., B + 1}.
- Step: choose u in U; if the smallest rank of U has lag DM, u must be that rank. The path goes from P_c to P_u.
  Then c := u, U := (U minus {u}) u {K + 1}, K := K + 1.
- Discrete state s = (the lags of the ranks of U; the lag f = K - c; the cells of P_c and of the points of U; the
  bins of the gaps g_{K-Lmax+1}, ..., g_K), Lmax = the largest of these lags. The policy is a function of s.
- Lemma 3.2 of the note (rank r is visited at a step t with r - B <= t <= r + DM - B) and section 3.4 (the path
  starts at the lowest point, ends at one of the DM + 1 highest, and its length is at most the sum of the step
  costs c_t) do not involve the cells and hold as they are.

**Lemma H3.1 (product structure; replaces Lemma 3.1).** Conditionally on the whole sequence (D_k), the points
v_k and the gaps g_k (k >= 1) are all independent; g_k has the law of an Exp(lam) variable conditioned on its
bin; and if the cell of rank k is (k', i, j) then

    v_k = w ( (i + sigma_k) e_{k'} + (j + tau_k) e_{k'+1} )      with sigma_k, tau_k independent and uniform on [0, 1].

Proof. The pairs (v_k, g_k) are independent over k and D_k is a function of the k-th pair alone; v_k and g_k are
independent and the cell is a function of v_k, the bin a function of g_k. Given its cell, v_k is uniform on the
cell. The cell is the image of the unit square under the affine map (sigma, tau) -> w ((i + sigma) e_{k'} +
(j + tau) e_{k'+1}), which has a constant Jacobian. So (sigma_k, tau_k) is uniform on the unit square, which
means that sigma_k and tau_k are independent and uniform on [0, 1]. QED.

This is the only place where the shape of a cell enters the probability: **a cell must be a parallelogram**, so
that its uniform law is the image of two independent uniform coordinates under an affine map.

## H4. The expected cost of a step is a table entry (replaces section 4 of the note)

### H4.1 The entry
For two cells c = (k, i, j), c' = (k', i', j') and bins b_1, ..., b_l (l >= 1) define

    F(c, c'; b_1, ..., b_l) = E sqrt( |Delta|^2 + Z^2 ),
    Delta = w [ (i + sigma) e_k + (j + tau) e_{k+1} - (i' + sigma') e_{k'} - (j' + tau') e_{k'+1} ],

where sigma, tau, sigma', tau' are independent and uniform on [0, 1], Z = z_1 + ... + z_l with z_n distributed as
an Exp(lam) variable conditioned on bin b_n, and all are independent. This is the **lateral law in four
coordinates**.

**Lemma H4.1 (replaces Lemma 4.1).** Let r < r' be two ranks, both functions of D_1, ..., D_K for some K >= r'.
Then E[ |P_r P_{r'}| given (D_k) ] = F(cell of P_r, cell of P_{r'}; bins of g_{r+1}, ..., g_{r'}).

Proof. |P_r P_{r'}|^2 = |v_r - v_{r'}|^2 + (g_{r+1} + ... + g_{r'})^2, and Lemma H3.1 gives the joint law. QED.

So E[ c_t given D_1, ..., D_{K_t} ] = cost(s_t, u) := F(cell of c, cell of u; bins between them), as in (4.1).

Symmetries of F: F(c, c'; .) = F(c', c; .); F does not depend on the order of the bins; and
F(g c, g c'; .) = F(c, c'; .) for the six maps g of section H6 (they are isometries of the plane that map cells
onto cells). A program that computes only one pair of cells in each class relies on this, and should say so. The
first program does not use it: it computes all C^2 ordered pairs.

### H4.2 Three independent variables instead of four
Write Delta = w (X_0 e_0 + X_1 e_1 + X_2 e_2), where X_m collects the coefficients of e_m:

| case | X_k | X_{k+1} | X_{k+2} |
|---|---|---|---|
| k' = k (same rhombus) | i - i' + (sigma - sigma') | j - j' + (tau - tau') | 0 |
| k' = k + 1 | i + sigma | j - i' + (tau - sigma') | -(j' + tau') |
| k' = k + 2 | i - j' + (sigma - tau') | j + tau | -(i' + sigma') |

(In the second case the two cells share the direction e_{k+1}, in the third the direction e_k = e_{k'+1}.)
X_0, X_1, X_2 are independent. Each is 0, or an offset plus a uniform variable on [0, 1], or minus such a
variable, or an offset plus the difference of two independent uniform variables, which has the density 1 - |t|
on [-1, 1]. With e_2 = -e_0 - e_1 and e_0 . e_1 = -1/2:

    Delta = w (A e_0 + B e_1),   A = X_0 - X_2,   B = X_1 - X_2,   |Delta|^2 = w^2 (A^2 + B^2 - A B).        (H4.1)

### H4.3 Why the convexity step is still valid on a rhombus
**Lemma H4.2.** The function

    f(sigma, tau, sigma', tau', z_1, ..., z_l) = sqrt( |Delta|^2 + (z_1 + ... + z_l)^2 )

is convex on R^{4+l}. The same holds for f as a function of (X_0, X_1, X_2, z_1, ..., z_l).

Proof. f is the Euclidean norm of the vector (Delta, z_1 + ... + z_l) of R^3, and this vector is an affine
function of the variables. A norm is convex, and a convex function of an affine function is convex. QED.

Consequences.
- f is convex in each single variable when the others are fixed. This is all that the two-point step of the note
  uses: if g is convex on [p, q] and mu is a measure on [p, q] with mass m and first moment m_1, then
  int g dmu <= w_p g(p) + w_q g(q) with w_q = (m_1 - p m)/(q - p), w_p = m - w_q. The variables are independent,
  so they may be replaced one after the other, each on each interval of a grid, and the expectation can only grow.
- **Nothing in the step uses that the lateral coordinates are orthogonal.** It uses (i) that the cell is a
  parallelogram, so that the point is an affine image of independent variables (Lemma H3.1), and (ii) that the
  distance is a norm of an affine function of them. The angle of 120 degrees between the directions enters only
  in formula (H4.1) for the value of f at a node.
- Let nu be any measure >= 0 on [0, infinity) and Hnu(r) = int sqrt(r^2 + z^2) dnu(z) for r >= 0. Then Hnu is
  convex and nondecreasing in r, and the function Delta -> Hnu(|Delta|) is convex on R^2 (for each z it is the
  norm of (Delta, z)). So Hnu(|Delta|) is convex in each of X_0, X_1, X_2.

### H4.4 The table of the first program
Let Fbar be numbers with Fbar >= F for all arguments that can occur (l <= DM + 1). Any certified upper bound may
be used. The first program does this:

1. **Heights, as in the note (Way 1).** Lattice step u; every bin edge is a multiple of u. On [n u, (n+1) u]
   inside bin b the density lam e^{-lam z}/p_b is replaced by the weights e^{-lam n u} th_0 / p_b at n u and
   e^{-lam n u} th_1 / p_b at (n+1) u, where x = lam u, th_1 = (1 - e^{-x}(1 + x))/x, th_0 = (1 - e^{-x}) - th_1.
   Last bin: beyond z_c = e_{NB-1} + ZT u use f(.., z) <= f(.., z_c) + (z - z_c): an atom of weight
   e^{-lam z_c}/p_b at z_c and the constant eps = e^{-lam z_c}/(lam p_b), once for every gap of the word in the
   last bin. The law of the sum of the gaps of a word is the convolution of these lattice laws: a measure nu on
   the multiples of u. All weights are rounded up. By Lemma H4.2 (convexity in each z_n),

       F(c, c'; word) <= E Hnu(|Delta|) + eps (number of gaps of the word in the last bin).

2. **Lateral, three variables.** Each X_m that is not 0 gets the grid of step 1/NT:
   - offset plus uniform: nodes offset + q/NT, q = 0..NT; every sub-interval has mass 1/NT and gives half of it
     to each end (so the weights are 1/(2 NT), 1/NT, ..., 1/NT, 1/(2 NT));
   - offset plus difference: nodes offset - 1 + q/NT, q = 0..2 NT; on [p, q'] the mass and first moment of the
     density 1 - |t| are polynomials (the kink t = 0 is a node), and the weights are those of the two-point law.
   By the third consequence above, E Hnu(|Delta|) <= sum over the nodes of (product of the weights) Hnu(r_node),
   with r_node = w sqrt(A^2 + B^2 - A B) at the node. In units of 1/NT the numbers A, B are integers, so
   A^2 + B^2 - A B is computed exactly, and r_node is rounded up (w^2 = 2 sqrt(3) a^2 / (9 G^2) is enclosed).
3. **A grid in r.** r_n = n/1024, n = 0..NR, up to the diameter 2 s of H. If rup >= r_node lies in
   [r_n, r_{n+1}] and th = (rup - r_n) 1024, then

       Hnu(r_node) <= Hnu(rup) <= (1 - th) Hnu(r_n) + th Hnu(r_{n+1})

   (nondecreasing; convex, so below its chord). So with W(c, c')[n] = the sum over the nodes of
   (product of the weights) (1 - th) for the nodes with this n, plus (product of the weights) th for the nodes
   with n - 1:

       Fbar(c, c'; word) = sum_n W(c, c')[n] Hbar_word[n] + eps (number of last-bin gaps),
       Hbar_word[n] >= Hnu(r_n) = sum_z nu(z) sqrt(r_n^2 + z^2).

   The grid must reach the largest rounded-up radius (two opposite corners of H are nodes, at distance exactly
   2 s); a program must stop without a bound if a radius falls outside the grid. The first program does.
   th is computed exactly (a multiplication by 2^10 and the fractional part), 1 - th is rounded up, and all
   products and sums are rounded up; every term is >= 0. The W(c, c') do not depend on the word, and the
   Hbar_word do not depend on the cells.

A second program may bound F in any other way. Two that are close to its square version: (i) the direct sum over
the lateral nodes and the height lattice, without the grid in r; (ii) the density of Z (Way 2 of the note) for
H(r) = E sqrt(r^2 + Z^2), and for the lateral part the fact that (A, B) -> H(w sqrt(A^2 + B^2 - A B)) is convex,
so it lies below its linear interpolant on every triangle; for k' = k the variables A = X_k - 0 and B = X_{k+1}
(after a rotation to k = 0) have a product of two triangular densities, exactly as in the square case, and only
the norm differs. For k' != k there is one more variable, with a uniform density.

## H5. The finite check (section 5 of the note; nothing changes)

Let pbar_b >= p_b and qbar >= 1/C. Let h >= 0 be any function on the discrete states. If for every discrete state s

    min over allowed u of [ Fbar(s, u) + sum over d = (cell, b) of qbar pbar_b h(s'(s, u, d)) ] - h(s) <= g*,       (5.1)

then Lemma 5.1 of the note holds (E sum_{t <= n} c_t <= n g* + max h for the policy that takes a minimising u),
with the same proof: it uses (4.1), the independence of the new data D_{K+1} from the past, and h >= 0.

The proof of Proposition 2.2 in the note then gives Proposition H2.2. It uses the cross-section in one place
only: the bound c_t <= sqrt(2) a + (a sum of DM + 1 consecutive gaps) becomes c_t <= 2 s + (the same sum),
because two points of H are at distance at most 2 s. So "sqrt(2) a" is replaced by "2 s" in the constant.

Post-decision form (Remark 6.1 of the note, unchanged): store a table e >= 0 on the post-decision states p (the
state after the choice of u, before the data d of the new point), put h(s) = min over allowed u of
[ Fbar(s, u) + e(p(s, u)) ] rounded up, and check for every p

    sum_d qbar pbar_b h(p.d) - e(p) <= g*.

**Configurations that can occur.** Call configuration of a state the pair (lags of the ranks of U, lag f of the
current rank). The note remarks in section 5 that it is enough to have (5.1) on a set of discrete states that
contains the start states and is closed under the steps. Such a set is the set of the states in whose
configuration the lag 1 belongs to U or f = 1. Indeed, in a step the rank K is either chosen, and then it is
the current rank of the next state, with lag 1; or it stays in U, with lag 1 in the next state. So every state
after a step lies in the set. The start state (lags 0, ..., B - 1 in U, f = B) lies in it for B >= 2. For B = 4,
DM = 6 these are 50 of the 80 configurations (40 with lag 1 in U, 10 with f = 1 and lag 1 not in U). In the
post-decision form the check runs over the post-decision states p whose states p.d have such a configuration
(the configuration of p.d does not depend on d), and every p(s, u) that enters h(s) is again one of them.
hexsym.c keeps exactly these configurations and stops if a step leads to a configuration that it does not keep.
The second program lists its post-decision states in its own way and has the same number of them. hexcert.c
keeps all configurations; this is also correct and gives the same value, or one that is larger in the last
digits (section H8).

## H6. The symmetry group and the storage rule

Two maps of the set of cells:

    rho(k, i, j) = (k + 1 mod 3, i, j),          sig(k, i, j) = (-k mod 3, j, i).

- rho is the rotation of the plane by 120 degrees about 0 (it sends e_m to e_{m+1}).
- sig is the reflection of the plane that swaps e_0 and e_1 and fixes e_2 (it sends e_m to e_{1-m}). The cell
  (k, i, j) has i along e_k and j along e_{k+1}; its image has i along e_{1-k} and j along e_{-k}, which is the
  cell (-k, j, i).
- The group generated has **order 6**: rho^n and rho^n sig for n = 0, 1, 2. It is the symmetry group of the
  pattern of the three rhombi. (The hexagon has 12 symmetries; the other 6 do not map cells onto cells.)
- The set **k = 0, i <= j** has G(G+1)/2 cells and meets every orbit: rho^{-k} brings a cell into R_0, and sig
  maps (0, i, j) to (0, j, i). For G = 2 these are 3 cells of 12.

**Storage rule.** For a post-decision state p let g_p be the first map in the order
rho^0, rho^1, rho^2, sig, rho sig, rho^2 sig (rho^n sig means: first sig, then rho n times) that brings the cell of
the current point of p into the set k = 0, i <= j. Put e(p) = T[g_p . p], where g_p is applied to all cells of p
(the lags and bins stay) and T is a table on the post-decision states whose current cell lies in that set.

This is a choice of the table e and nothing else. The check of section H5 is made at every post-decision state p,
with this e. **The proof does not use that the maps are symmetries**; a wrong map would only give a poor e and a
larger g*. The symmetry is the reason why the choice loses nothing: the exact optimal e is invariant.

**Storage by a pair of cells (used for 27 cells).** The same with a pair of cells in place of one cell. Number
the cells by k G^2 + i G + j and a pair (c, c') by c C + c'. Take two of the cells of a post-decision state p in
a fixed way, say (c, c'); let g_p be the first of the six maps, in a fixed order, for which the pair
(g c, g c') has the smallest number; put e(p) = T[g_p . p], where T is a table on the post-decision states
whose pair is the smallest of its orbit. The six maps have (C^2 + 3 G^2)/6 orbits on the C^2 pairs (no
rotation fixes a pair; each of the three reflections fixes G cells, hence G^2 pairs): 126 of 729 for G = 3, 26
of 144 for G = 2. So the table is smaller by the factor 729/126 = 5.79, against 4.5 for the rule by one cell.
The two programs take different pairs. hexsym.c: the cell of the current point and the cell of the newest
unvisited point of p, with the six maps in the order above. colsym.c: the cells of the two oldest of the B
points of p (the current point and the B - 1 unvisited ones), with its own list of the six maps, which it finds
among the 12 symmetries of the hexagon as those that map every cell onto a cell. As before this is a choice of
the table e and nothing else: both programs make the check at every post-decision state.

**Sizes.** The number of discrete states is

    sum over the configurations (lags of U, f) of C^{B+1} NB^{Lmax},

where the configurations are: lag 0 and B - 1 distinct lags in 1..DM for U, and f in 1..DM+1 not among them. For
C = 12, B = 4, DM = 6, NB = 4 this is 1.27e11 states. The number of post-decision states and of stored numbers
depends on how a program describes a post-decision state: hexcert.c has 2.64e9 and stores 6.6e8 numbers
(a quarter); a description without repeated states has fewer. (The published square setting with 16 cells:
5.3e11 states, 1.56e9 stored numbers.)

For C = 27, B = 4, DM = 6, NB = 3 and the 50 configurations of section H5: 6.11e11 discrete states,
7,547,525,082 post-decision states and, with a pair rule, 1,304,510,508 stored numbers (5.22 GB for one table in
single precision). The two programs have the same three numbers.

## H7. What a program has to do (replaces section 6 of the note)

1. Fbar >= F(c, c'; b_1..b_l) for all ordered pairs of cells (or one pair in each class under the symmetries of
   section H4.1), 1 <= l <= DM + 1, and all multisets of bins.
2. pbar_b >= p_b; qbar >= 1/C with C = 3 G^2.
3. Any table e >= 0 on the post-decision states (float value iteration, shifted to min 0).
4. g* = the maximum over all post-decision states (of the configurations kept, section H5) of the left side of
   the check in section H5, rounded up.
5. Output g*. Then beta_TSP(3) <= g*.

## H8. Numbers for comparison (first program, hexcert.c)

Run lines: hexcert AN AD G B DM UN UD NT ZT sweeps E_1 ... (a = AN/AD, u = UN/UD, bin edges E_b u).

| setting | command | g* |
|---|---|---|
| 3 cells, B = 2, DM = 3, three bins | hexcert 8 5 1 2 3 5 1024 32 1600 40 32 96 | 0.9458992448 |
| 12 cells, B = 3, DM = 4, three bins | hexcert 8 5 2 3 4 5 1024 64 1600 60 32 96 | 0.9056950228 |

Table entries Fbar(c, c'; one gap in bin b) for a = 8/5, G = 2, u = 5/1024, edges 32 u and 96 u, NT = 64,
ZT = 1600 (cells by index k G^2 + i G + j):

| c | c' | bin | Fbar |
|---|---|---|---|
| 0 | 0 | 0 | 0.271786047 |
| 0 | 0 | 2 | 0.910537204 |
| 0 | 1 | 0 | 0.541854570 |
| 0 | 11 | 0 | 0.926579771 |
| 3 | 7 | 0 | 1.312168390 |

Float checks (not part of the proof):
- check_table.py draws pairs of points and gaps from the definition of section H4.1 and compares the sampled
  mean with the table: 347 entries, none below the mean by more than 4 standard errors, largest excess 0.002
  (most of it sampling error).
- A float solver with tables from sampling (not included here) gives 0.90568 for the second setting.
- The direct simulation of the certified policy (EVAL) gives 0.94563 and 0.90555 for the two settings.

### Settings with 27 cells, and the two programs side by side

Run lines of the new programs: hexsym has the arguments of hexcert; colsym GEOM LAMNUM LAMDEN B DM NLAT T ZT NB
E_1 ... [tol [maxsweeps]] (GEOM = h3 for 27 cells, lam = LAMNUM/LAMDEN = a^2, height step 1/(T lam); the
float iteration stops when the range of the residuals is below tol, and the printed digits depend on tol).
Three small settings, all with a = 17/10 and two bins with the edge 0.7 mean gaps (56 u):

| setting | hexcert.c | hexsym.c | hexsym.c, NOSYM=1 | colsym.c | post-decision states | stored |
|---|---|---|---|---|---|---|
| 12 cells, B = 3, DM = 4, NT = 32 | 0.9147715980 | 0.9147715980 | 0.9147715980 | 0.9148073474 | 186,624 | 33,696 |
| 27 cells, B = 3, DM = 4, NT = 32 | 0.9078316759 | 0.9078316677 | 0.9078316677 | 0.9078478549 | 2,125,764 | 367,416 |
| 27 cells, B = 4, DM = 5, NT = 64 | 0.8963131935 | 0.8963131935 | 0.8963131935 | 0.8963176061 | 221,079,456 | 38,211,264 |

    hexsym 17 10 2 3 4 5 1156 32 1600 80 56        colsym h2 289 100 3 4 32 80 1600 2 56 5e-6
    hexsym 17 10 3 3 4 5 1156 32 1600 80 56        colsym h3 289 100 3 4 32 80 1600 2 56 5e-6
    hexsym 17 10 3 4 5 5 1156 64 1600 80 56        colsym h3 289 100 4 5 64 80 1600 2 56 5e-6

- NOSYM=1 stores a number for every post-decision state (the identity is the only map). The storage rule
  changes no digit.
- hexsym.c with ALLCFG=1 keeps all configurations and prints the digits of hexcert.c. With the 50
  configurations of section H5 the maximum is over fewer states; this shows in the second line (8e-9).
- colsym.c lies above hexsym.c by 3.6e-5, 1.6e-5 and 4.4e-6: the two programs bound F in different ways
  (section H4.4), and NT = 32 is coarser than 64. The counts of post-decision states and of stored numbers are
  the same in both programs.

The main run (a = 17/10, 27 cells, B = 4, DM = 6, edges 44 u and 120 u):

| | hexsym.c | colsym.c |
|---|---|---|
| command | hexsym 17 10 3 4 6 5 1156 64 1600 36 44 120 | colsym h3 289 100 4 6 64 80 1600 3 44 120 2e-6 45 |
| post-decision states checked | 7,547,525,082 | 7,547,525,082 |
| stored numbers | 1,304,510,508 | 1,304,510,508 |
| left side of the check, over all states | in [0.882198232, 0.882199288] | in [0.8822010114, 0.8822028685] |
| **g*** | **0.8821992886** | **0.8822028685** |
| direct simulation of the policy, 2e7 points (float) | 0.88218 | |

The two values differ by 3.6e-6, as on the third small setting. Stated: beta_TSP(3) <= 0.8822029.

For comparison, colsym.c with 12 cells and the same B, DM and bin edges gives 0.8914702 (four bins, the further
setting: 0.8895613). So the finer cut into 27 cells is worth 0.0093 at equal bins.

## H9. What was not done
- No Lean.
- With 27 cells, a fourth bin or lag 7 needs about 50 GB for the two tables. Not run.
- The cells could also be the 24 equilateral triangles of side s/2 (a float solve gives a further -0.006 at B = 3).
  A triangle is not a parallelogram, so Lemma H3.1 and the table would need another form (a convex function on a
  triangle lies below the linear interpolant of its three corner values). Not used here.
