# The buffer rule in hexagonal columns: beta_TSP(3) <= 0.8778805

Manan Gupta, 26 December 2026. Computer-assisted, not peer reviewed.

- **Result: beta_TSP(3) <= 0.8778805.** The columns have a regular hexagon of area a^2 as cross-section, a = 17/10,
  cut into 27 rhombic cells; buffer B = 4, largest lag DM = 7, five bins for a height gap; the rule is restricted
  to a list of 32,156 classes of states (section H9). Two programs, written separately, have run this setting:
  g* <= 0.8778765895 (program1/hexlist.c) and g* <= 0.8778804252 (program2/colnext.c). The weaker value is stated.
- **Without a restriction of the rule** (the earlier form of this text): 27 cells, DM = 6, three bins:
  g* <= 0.8821992886 (program1/hexsym.c) and g* <= 0.8822028685 (program2/colsym.c), so 0.8822029.
- **Further setting, 12 cells** (the earlier form of this text): four bins, the same a, B and DM:
  g* <= 0.8895530906 (program1/hexcert.c) and g* <= 0.8895612960 (program2/colcert.c), so 0.8895613.
  Square columns (../buffer/NOTE.md, below "the note"): 0.8940129.
- **What changes against the note:** the columns of the buffer rule get a regular hexagon of area a^2 as
  cross-section, cut into 3 G^2 rhombic cells (G = 3: 27 cells; G = 2: 12 cells).
- **What stays:** the rule, the discrete state, the inequality (5.1) and its proof. Only the cells, the linking of
  the columns, the table of expected step lengths and the storage rule change.
- **New for the restricted rule (section H9):** the rule takes only choices that lead to a state of a fixed
  list. The remark of section 5 of the note is used in the form "closed under the steps of the policy, with
  (5.1) at the choice of the policy" (sections A3 and A4 of H9). Nothing else in the proof changes.
- **New for 27 cells:** nothing in the proof; sections H1 to H5 are written for every G. The table of the finite
  check is stored by a pair of cells (section H6), and only the configurations that can occur are kept
  (section H5). The runs are listed in README.md, small settings for comparison in section H8.
- **Names.** "The first program" means hexcert.c (12 cells), hexsym.c (27 cells) and hexlist.c (27 cells,
  restricted rule); they have the same code for the table of step lengths. "The second program" means
  colcert.c, colsym.c and colnext.c, in the same way.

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
contains the start states and is closed under the steps of the policy, with (5.1) at the choice of the policy
(section H9, A4). Such a set is the set of the states in whose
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

## H9. Restricted rules and storage by classes (27 cells, lag 7, five bins)

Notation of the note (sections 3.3, 5, 6) and of sections H3, H5, H6. Nothing in sections 1 to 4 of the note and
in H1 to H4 changes. The parts of this section are named A1 to A7; the sets A0, K, A of part A2 have the same
names in the two programs.

### A1. Patterns, words, classes

A post-decision state (Remark 6.1) is the state after the choice of u and before the data of the next point. Its
**members** are the current point and the B - 1 points of the buffer. It consists of

- the **pattern**: the set M of the lags of the members, and which of them is the lag of the current point. The
  newest rank is a member, so 0 is in M. A buffered point has lag at most DM - 1;
- the **word** w = (b_0, ..., b_{Lmax-1}), Lmax = max M, where b_j is the bin of the gap between the ranks of
  lag j + 1 and lag j;
- the cells of the members.

Write M = {0 = l_1 < l_2 < ... < l_B}. The **stretches** of the pattern are the sets of positions
{l_i, ..., l_{i+1} - 1}, i = 1, ..., B - 1. Two words of the same pattern are in the same **class** if in every
stretch they have the same bins up to order (the same multiset). A class is named by its sorted word (bins in
increasing order inside every stretch).

For a pattern-and-word x = (pattern, w), a bin b of the next gap and a choice u allowed by the step rule of
section 3.3, write x(b, u) for the pattern and word of the next post-decision state. It does not depend on the
cells: the members other than the old current point keep their order and get lag + 1, the new point gets lag 0,
u becomes the current point; the new word is (b, b_0, b_1, ...) cut to the new largest lag.

**Lemma A1 (classes are respected).** If x and y are in one class, then for every b and every u the next x(b, u)
and y(b, u) are in one class, and the step cost Fbar is the same for both.

Proof. The next pattern depends only on the old pattern and on u. The lags of the next members are 0 and l + 1
for the old member lags l other than the lag of the old current point. The first next stretch is the new
position 0 alone or, if the old current point had lag 0, the new position 0 together with the first old
stretch. Every other next stretch is, in the old positions, a union of whole old stretches (two old stretches
join where the old current point drops out). If the old current point had the largest lag, the old stretch
above the oldest buffered point is dropped as a whole. Hence the multisets in the next stretches are given by
the old multisets and b. For the cost: the move goes from the old current point to u; the gaps between the two
ranks are, in the old positions, the positions between two old member lags (a union of whole old stretches),
together with the new gap if u is the new point; and Fbar depends on the bins of these gaps only through their
multiset (it is a table indexed by cells and multisets). QED.

### A2. The allowed set

Input: a finite list of classes. The cells play no part in what follows.

- **A0** = all (pattern, word) whose class is in the list.
- **K** = the largest subset X of A0 with the property: for every x in X and every bin b there is a choice u,
  allowed by the step rule of section 3.3 (so the forced one, if a buffered point of x has lag DM - 1), with
  x(b, u) in X. (The union of two sets with this property has it, so the largest one exists. It is found by
  removing from A0 the members without such a choice until nothing changes.)
- **A** = the smallest subset Y of K that contains the start patterns-and-words (members with lags 0, ..., B - 1,
  the current point the oldest, every word), contains with a word its whole class, and contains x(b, u) whenever
  x is in Y, u is allowed and x(b, u) is in K.

**Condition (S).** Every start pattern-and-word is in K. (A program must test this and stop otherwise.)

**Lemma A2.** K is a union of classes. Under (S), A is well defined, is a union of classes, and every x in A has
for every bin b an allowed choice u with x(b, u) in A; moreover for x in A, x(b, u) is in A if and only if it is
in K.

Proof. A0 is a union of classes. If X is a union of classes, so is the set X' of the members of X that have,
for every b, an allowed u with x(b, u) in X: by Lemma A1 two words of one class have their next
patterns-and-words in one class, for every b and u. K is reached from A0 by repeating X -> X', so K is a union
of classes. Hence the classes of the start words lie in K, and so do the classes of all x(b, u) in K; A is the
set of everything reachable in this way and lies in K. For x in A: x is in K, so for every b some allowed u has
x(b, u) in K, and this x(b, u) is in A by the definition of A. QED.

A post-decision state is called **allowed** if its pattern and word are in A (with any cells).

### A3. The restricted rule, the check, and why Lemma 5.1 holds

Let e >= 0 be a table on the allowed post-decision states. Let S be the set of the discrete states s = p.d
(an allowed post-decision state p followed by the data d of the next point). For s in S put

    h(s) = min over the allowed u with p(s, u) allowed of [ Fbar(s, u) + e(p(s, u)) ]      (rounded up),

and let the **restricted rule** take a minimising u. By Lemma A2 the minimum is over a non-empty set, so h is
finite and h >= 0; S is finite, so max_S h is finite. As in section 5 we assume g* >= 0. **Check:** for every
allowed post-decision state p,

    sum over d = (cell, b) of qbar pbar_b h(p.d)  -  e(p)  <=  g*.                                          (A3)

**Proposition A3.** Under (S) and (A3), Lemma 5.1 of the note holds for the restricted rule, with max h
taken over S: E sum_{t <= n} c_t <= n g* + max_S h. Hence Proposition 2.2 (and H2.2) hold with this g*.

Proof. (i) The restricted rule is a policy in the sense of section 3.3: a fixed function of the discrete state
(defined on S; outside S, where it is never used, take any allowed choice), and it only takes choices that the
step rule allows. So Lemma 3.2 and section 3.4, which are stated for every policy, and section 4 apply.
(ii) The start states are in S: they are p0.d with p0 the post-decision state "current rank 1, buffer
{2, ..., B}, newest rank B", which is allowed by (S) and the definition of A. If s is in S and u is the rule's
choice, then p(s, u) is allowed, so the next state s'(s, u, d) = p(s, u).d is in S for every d. By induction
all states s_t of the rule are in S.
(iii) For s in S and the rule's choice u, (A3) at p = p(s, u) gives

    Fbar(s, u) + sum_d qbar pbar_b h(s'(s, u, d)) <= Fbar(s, u) + e(p(s, u)) + g* <= h(s) + g*,

where the last step holds because h(s) is the rounded-up value of Fbar(s, u) + e(p(s, u)) for the minimising u.
This is (5.1) at the state s for the choice of the policy.
(iv) The proof of Lemma 5.1 uses (5.1) only at the states s_t and only for the choice u_t of the policy, and it
uses h >= 0 and the independence of the new data from the past. By (ii) and (iii) it applies word for word,
and E h(s_1) - E h(s_{n+1}) <= max_S h. QED.

How the list was found plays no part. A poor list only makes g* larger, or makes (S) fail.

### A4. The remark in section 5 of the note

Section 5 of the note says: "It is enough that (5.1) holds on a set of discrete states that contains the start
states (lags 0, ..., B - 1 in U, f = B, all cells and bins) and is closed under the steps s -> s'(s, u, d)."
Here it is used in the form: **closed under the steps of the policy, with (5.1) at the choice of the policy.**
In full:

> It is enough to have a set S of discrete states that contains the start states (lags 0, ..., B - 1 in U,
> f = B, all cells and bins), a function h >= 0 on S, and a policy, such that for every s in S the choice
> u = u(s) of the policy is allowed, S is closed under the steps of the policy (s'(s, u(s), d) is in S for
> every d), and (5.1) holds at the choice of the policy:
> Fbar(s, u(s)) + sum_d qbar pbar_b h(s'(s, u(s), d)) - h(s) <= g*.
> Lemma 5.1 then holds with max h taken over S: its proof uses (5.1) only at the states s_t, which lie in S by
> induction, and only for u_t = u(s_t).

(Read as "closed under the steps for every allowed u", the sentence of the note asks for more than the proof
needs: S would have to contain every state that some sequence of allowed choices reaches. Proposition A3 above
is the proof of the form used here. The set of section H5 is closed under the steps for every allowed u, so it
fits both readings.)

### A5. Storage by classes

The table e holds one number for each class of words: e(p) is read at the sorted word of p. For the cells each
program keeps a storage rule of the kind of H6: hexlist.c the pair rule of hexsym.c; colnext.c brings the pair
(cell of the oldest member, cell of the second oldest member) to the smallest pair that the six maps reach and
applies the first such map to all cells of p. Both are choices of e and need no proof: (A3) is checked for
every allowed state p with the table as stored. Storage by classes loses nothing: by Lemma A1, if e is the same
on the words of a class, so is the left side of (A3).

### A6. What a program has to do (in addition to H7)

1. Read the list; build A0, K and A as in A2; stop if (S) fails.
2. In h(s) take the minimum only over the allowed choices whose next post-decision state is allowed. If for some
   allowed state and some new point there is none, give no bound.
3. Check (A3) for **every** allowed post-decision state: every pattern and word of A with every choice of the
   cells (no symmetry and no classes are used to skip states), with directed rounding, and count the states
   against the size of A times C^B.
4. Read e only at allowed states; test that every stored entry is finite and >= 0.
5. If the pass is cut into parts and the finished parts are kept in a file: the first line of the file (or an
   identity in every line) fixes the setting, the allowed set, the table and the cut into parts; a file of
   another run is refused. Each further line holds one part: its range, the number of states checked, the
   number of bad entries and its largest residual. The stated value is the largest value over the parts. In
   colnext.c the values of the file are hexadecimal floats, so the stated value is an exact binary number, and
   the decimal number given with it is rounded up.

A program does not have to build the same three sets. It needs a set of patterns-and-words with the two
properties used in Proposition A3: the start patterns-and-words are inside, and every member has for every bin
an allowed choice that stays inside. Both programs build A0, K and A from the list by themselves.

### A7. The run

**Setting.** 27 rhombic cells, a = 17/10 (area a^2 = 289/100), buffer B = 4, largest lag DM = 7, five bins with
edges 20, 48, 88, 144 in units of 1/80 mean gap (0.25, 0.6, 1.1, 1.8 mean gaps); table Fbar of each program as
in its run with lag 6 (lateral lattice 64, height step 1/80 mean gap, cut at 1600 steps).

**The list** (program2/list27/allow_L7b5_200.txt, 32,156 classes, sha256
27074fa3c948490cfe8d1a95cbd76e4de2646e7272efe222a0ba6fafe7f9f28c). It was made at 12 cells with the same B, DM
and bins: value iteration without restriction, then 10^9 simulated steps of the resulting rule, and the classes
that occurred at least 200 times were kept (program2/list27/LIST.md). This is no step of the proof. At 27 cells
both programs build from it the set A: 210,468 words in 27,989 classes (the first program also prints 242,930
words in A0 and 232,609 in K), that is 111,851,324,388 allowed post-decision states (210,468 x 27^4) and
2,570,901,606 stored numbers.

**Second program** (program2/colnext.c; logs in program2/list27/).

- Arguments `h3 289 100 4 7 64 80 1600 5 20 48 88 144`. Source sha256
  90ee1f758f08f95113569bd273241ed5acd2df5e5ff6a482b45a87a66ef5a713, built with
  `gcc -O2 -fopenmp -frounding-math -D_GNU_SOURCE`, 4 threads.
- The table e was made by a float value iteration on the allowed set (table_e.log): 26 sweeps, last residual
  interval [0.877879029, 0.877880469], 8,250 s. It is a file of 10,283,606,424 bytes, sha256
  804c8674a72f8ce0c395c38b70aaf9a156caeb657e7287bffbea49d9820367a5, and is not in the folder (too large). This
  is no step of the proof: any table e >= 0 may be used, the pass checks (A3) with the table as it is.
- The pass (run.sh, cert27.log, ckpt.txt): no sweeps, table read from the file, 168 blocks of at most 10^9
  states. Start 2026-12-26 11:04:00 UTC, end 14:20:32 UTC, 11,792 s. First line of the file of finished blocks:
  `H h3 289 100 4 7 64 80 1600 5 20 48 88 144 LUMP=1 BUG=0 states=111851324388 places=2570901606 set=f4d517b0fb06f86b table=d4e4cd5aeec785be block=1000000000 blocks=168`
- Index test before the pass: 2,015,806 places read for next states, 0 errors.
- 168 of 168 blocks; 111,851,324,388 states checked = the number of allowed states; bad entries 0; threads in a
  wrong rounding mode 0; exit 0.
- Left side of (A3) over all allowed states: in [0.8778792037, 0.8778804252].
- **Largest value, exact: 0x1.c1798b0761518p-1 = 0.877880425120255658...; so g* <= 0.8778804252** (decimal
  rounded up by hand). It occurs in the first block (pattern 0).
- The file of finished blocks was read again by a separate script (168 lines, every count equal to the length
  of its block, sum of the counts as above, largest value as above) and by the program itself (all 168 blocks
  taken from the file, same last lines, file unchanged; reread.log).

**First program** (program1/hexlist.c, sha256
a988a89851c3a850ce84f84270f91c1569b23be739d848cca3261a5474bae7a6; arguments `17 10 3 4 7 5 1156 64 1600 ... 20 48 88 144`
with the same list). It makes its own table e by its own iteration and checks (A3) at the same 111,851,324,388
states. Its log prints the same numbers of allowed states and of stored numbers. Logs in program1/list27/.

- The table e is the one after 23 sweeps of its iteration (10,283,606,424 bytes, sha256 in T_final.sha256, not in
  the folder). It was read from the file for the check: 0 entries that are not finite numbers >= 0.
- The check started 2026-12-26 16:16:38 UTC and took 16,116 s on 4 threads, in 2,511 parts (final_main.txt), in one
  start without a break: 111,851,324,388 of 111,851,324,388 states, interval failures 0, wrong rounding mode 0,
  exit 0. An earlier start of the check was lost when the machine was restarted; nothing of it was used.
- Left side of (A3) over all allowed states: in [0.877874925, 0.877876590].
- **Largest value, exact: 0x1.c1790a53206f0p-1 = 0.87787658943872...; so g* <= 0.8778765895.**
- The file of finished parts was read again by a separate script (check_final_main.log) and by the program itself
  (remerge_final.log): same counts, same largest value.

**Stated:** the weaker of the two values, beta_TSP(3) <= 0.8778805.

For comparison: lag 6, three bins, no restriction gave 0.8822029 (7,547,525,082 states).

**Limits.** One run of each program. The table Fbar of each program is the one of its earlier runs and was not
checked again. The head comment and the banner of colnext.c are those of its float stage (program2/CHECK.md,
section 4, lists this and the other points of the reading of the source; the source of the run was not changed
afterwards). Whether a new value iteration gives the same table e bit for bit was not tested; with another
table the pass gives another valid value.

## H10. What was not done
- No Lean.
- With 27 cells and no restriction of the rule, a fourth bin or lag 7 needs about 50 GB for the two tables.
  Not run; section H9 restricts the rule instead.
- The list of section H9 was chosen by a simulation at 12 cells and one threshold. Other lists were not tried at
  27 cells.
- The cells could also be the 24 equilateral triangles of side s/2 (a float solve gives a further -0.006 at B = 3).
  A triangle is not a parallelogram, so Lemma H3.1 and the table would need another form (a convex function on a
  triangle lies below the linear interpolant of its three corner values). Not used here.
