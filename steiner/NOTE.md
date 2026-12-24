# Bounds for the three-dimensional random Euclidean Steiner tree constant

Manan Gupta, 24 December 2026. Status: computer-assisted, not peer reviewed.

## 1. Statement
Let S_n be the length of a Euclidean Steiner minimal tree (SMT) of n independent uniform points in [0,1]^3. Then
S_n / n^{2/3} converges almost surely and in mean to a constant gamma_3 [Ste1981]. It equals the SMT length per
point of a Poisson process of intensity 1 in R^3 (Poissonisation, as for the MST). With beta_3 the MST constant
(../mst/NOTE.md):

    gamma_3 <= beta_3 - s*,   s* >= 0.0061142,   so   gamma_3 <= 0.6673703 - 0.0061142 <= 0.6613.
    gamma_3 >= rho_3 beta_3 >= 0.62 * 0.6418428 >= 0.3979,

where rho_3 is the Steiner ratio of R^3 (section 5).

## 2. Replacement lemma (any dimension)
Let T be a spanning tree of a finite set P, and let F be a family of pairs {xy, xz} of edges of T with a common
endpoint x, such that no edge of T lies in two pairs of F. Replace the pairs one at a time: delete xy and xz and add
an SMT of {x, y, z}.
- At each step xy and xz are still present. Deleting them splits the network into three parts, containing x, y
  and z, and the 3-point SMT joins them again.
- The result is a connected network through P of length L(T) - sum over F of s(x; y, z), where
  s(x; y, z) = |xy| + |xz| - SMT(x, y, z) >= 0.
- Any connected network through P has length at least SMT(P).

## 3. Rule R1 (any dimension)
For a point x let y1 and y2 be its nearest and second-nearest neighbours, with d1 = |x y1| < d2 = |x y2|.
- **Proposal.** x proposes if no point other than x lies in the open ball B(y1, d2). Then x y1 is an MST edge
  (nearest neighbour), and so is x y2:
  - every point other than x and y1 is at distance >= d2 from x and from y1, so {x, y1} is a component of the graph
    of edges shorter than d2;
  - x y2 is the shortest edge leaving that component (cut property).
- **Priority.** Smaller d2 wins; if d2 ties, larger d1 wins.
- **Acceptance.** x's proposal is accepted unless some p in {y1, y2}, with x one of the two nearest neighbours of p,
  also proposes and has priority over x.
- **Saving.** An accepted proposal gives the pair {x y1, x y2} with saving s(x) = d1 + d2 - SMT(x, y1, y2).

**Edge-disjointness.** Two proposals share an edge only if the edge is {x, p} where p is a partner of x and x is a
partner of p. Priorities differ almost surely, so the one with lower priority is rejected.

**Who can reject x.**
- p = y1 never has priority: its nearest neighbour is x, its second neighbour is farther than d2, so its d2 is larger.
- p = y2 rejects x only if:
  - exactly one point z lies in B(y2, d2);
  - d1 < |y2 z| < d2;
  - |x z| >= d2 and |y1 z| >= d2 (z lies outside B(x, d2) u B(y1, d2));
  - and y2 proposes, which means B(z, d2) holds no point other than y2.
- So when x proposes, a rejection requires a point z in
  Z = { d1 < |y2 z| < d2, |x z| >= d2, |y1 z| >= d2 }
  with no point other than z, y1, y2 in U4 = B(x, d2) u B(y1, d2) u B(y2, d2) u B(z, d2).

None of this uses the dimension. A triangle is planar, so SMT(x, y1, y2) is the planar 3-point Steiner tree. The angle
at x is the largest, since |y1 y2| >= d2 > d1. With t = d1/d2 and theta the angle at x, s = d2 sigma(t, theta):
- sigma = 1 + t - sqrt(1 + t^2 - 2 t cos(theta + pi/3)) if theta < 2 pi/3 (Fermat point);
- sigma = 0 otherwise.
sigma is nondecreasing in t (d/dt = 1 - (t - c')/sqrt(...) >= 0, c' = cos(theta + pi/3)) and nonincreasing in theta.

## 4. Limit and the integral
**Limit.** In a cube [0, L]^3, keep the accepted pairs of the infinite process whose three points lie in the cube.
- Each such certificate stays valid in the cube (it only asks some regions to be empty).
- A sub-family of an edge-disjoint family is edge-disjoint.
- Pairs that meet the boundary cost O(L^2), since s(x) <= d1 + d2 and d2 has a tail like e^{-c r^3}.
- Then E[SMT of the cube] <= E[MST of the cube] - E[sum of the kept savings]. Divide by L^3 and use the cube MST
  constant beta_3 (the torus and cube constants agree [Jai1993]). This gives gamma_3 <= beta_3 - s, with
  s = E_Palm[ s(0) 1{0 proposes and is accepted} ] >= P - Rej, where:
  - P = E_Palm[s(0) 1{0 proposes}];
  - Rej = the expected number of (z, rejection) configurations, weighted by s(0).

**Coordinates.** Put x = 0, y2 = R e, y1 = R t (c e + sqrt(1 - c^2) f), where R = d2 and c = cos theta. By symmetry
dy1 dy2 = 8 pi^2 R^5 t^2 dR dt dc (the directions of e and of f around e give 4 pi * 2 pi). The proposal
condition (y2 is not in B(y1, d2), that is |y1 y2| >= R) is c <= t/2, and sigma > 0 needs c > -1/2.
- "0 proposes" has probability e^{-a(t) R^3}, with a(t) = |B(0,1) u B(t,1)| = 2 omega - J(t), where
  J(d) = pi (4 + d)(2 - d)^2/12 is the volume of the intersection of two unit balls at distance d (d <= 2; J = 0 for d >= 2, which matters inside Ez since |zeta - y1| can reach 3) and
  omega = 4 pi/3.
- Integrating R^6 e^{-a R^3} dR = Gamma(7/3)/(3 a^{7/3}) gives
      P = (8 pi^2 Gamma(7/3)/3) int_0^1 dt int_{-1/2}^{t/2} dc  t^2 sigma(t, c) a(t)^{-7/3}.
- For the rejection, use the Mecke formula for z, with z = R zeta, and bound U4 from below by Bonferroni:
      |U4|/R^3 >= a + E2 + Ez,
      E2 = max(0, omega - J(1) - J(|y1 y2|/R)) <= |B(y2) \ (B(0) u B(y1))|/R^3,
      Ez = max(0, omega - J(|zeta|) - J(|zeta - y1/R|) - J(|zeta - y2/R|)) <= |B(z) \ (B(0) u B(y1) u B(y2))|/R^3.
  Integrating R^9 e^{-U R^3} dR = Gamma(10/3)/(3 U^{10/3}) gives
      Rej <= (8 pi^2 Gamma(10/3)/3) int dt dc t^2 sigma int_{Z_1} (a + E2 + Ez)^{-10/3} dzeta,
  where Z_1 is the unit-scale Z. It lies in the box [0,2] x [-1,1] x [-1,1], and we use the reflection
  zeta_3 -> -zeta_3.

## 5. Certified evaluation (interval/r1cert3.c) and results
Interval arithmetic with directed rounding (../mst/interval/iv.h).
- Cube roots: a float guess, widened until cubing proves the enclosure.
- Gamma(4/3) is enclosed in [0.8929795115692491, 0.8929795115692493]; arb gives 0.892979511569249211...
- **P.** Cells of size 1/4096 in t and in c over [-1/2, 1/2]. We keep only cells with c_1 <= t_0/2 and use
  t_0^2 sigma(t_0, c_0) a(t_1)^{-7/3}, since a is increasing in t and sigma is nondecreasing in t and in c.
- **Rej.** Cells 1/64 in t and in c. On each cell:
  - use t_1^2 and sigma(t_1, c_1);
  - a(t_0), and lower ends of the interval enclosures of E2 and Ez (J is decreasing);
  - z-cells of side 1/64 over the box, kept when the interval distances allow membership in Z_1.

Results (interval/r1cert3_64.log; 5.5 min on 2 cores):
- P >= 0.00704494;
- Rej <= 0.00093072;
- s* >= 0.00611421.

A second program, written separately from sections 1 to 4 of this note only (ball/, python-flint for P and a C
program with upward rounding for Rej, different coordinates and cell bounds), gives P >= 0.0070540579,
Rej <= 0.00070962 and s* >= 0.0063444 (ball/CHECK.md). We use the weaker value 0.0061142.

Float checks (not part of the proof):
- P = 0.0070544 (sim/r1_float.py).
- The simulated saving of all proposals is 0.0071; accepted proposals give 0.0067 (sim/sim_r1_3d.py, two runs of
  64,000 points).

**Upper bound.** With the MST bound of ../mst/NOTE.md section 4b, gamma_3 <= 0.6673702975 - 0.00611421 = 0.66125609
<= **0.6613**. (With the one-move bound (U) alone it would be 0.6721159872 - 0.00611421 <= 0.6661.) The saving s* is
a property of the MST itself, so it combines with any upper bound on beta_3.

**Lower bound.** gamma_3 >= rho_3 * 0.6418428 (../mst/NOTE.md section 3b).
- rho_3 >= 1/2 holds trivially: doubling an SMT gives a closed walk, so MST <= 2 SMT. This gives gamma_3 >= 0.3192.
- The direct bound SMT >= (1/2) sum of nearest-neighbour distances gives 0.2769 (balls of radius d1(x)/2 about the points are disjoint).
- Published bounds only: rho_3 > 0.62 (below) and beta_3 >= 0.553960 (formula (16) of [AB1992], isolated points)
  give gamma_3 >= 0.62 * 0.553960 = 0.34345 >= 0.3434.
- Published dimension-free bounds on the Steiner ratio of R^n:
  - rho >= 1/sqrt3 (Graham and Hwang 1976);
  - rho > 0.615 (Du 1991);
  - rho > 0.62 for every n >= 2 (Du, Wu, Lu and Xu 2011, main result as stated in the abstract; full text not seen).
  With 0.62 this gives gamma_3 >= 0.62 * 0.6418428 = 0.39794 >= 0.3979.
- With the working paper ARR-2026-535Q6TCG2V8ECV34 (rho >= sqrt3/(4 - sqrt2) = 0.66984 in every Hilbert space;
  not refereed): gamma_3 >= 0.669835 * 0.6418428 = 0.42992 >= 0.4299*.
- Simulated truth for comparison: not computed (a 3D SMT heuristic would be needed).

## 6. References
- [AB1992] F. Avram and D. Bertsimas, The minimum spanning tree constant in geometrical probability and under the
  independent model: a unified approach, Ann. Appl. Probab. 2 (1992), 113-130.
- [Ste1981] J. M. Steele, Subadditive Euclidean functionals and nonlinear growth in geometric probability, Ann.
  Probab. 9 (1981), 365-376.
- [Jai1993] P. Jaillet, Cube versus torus models and the Euclidean minimum spanning tree constant, Ann. Appl. Probab.
  3 (1993), 582-592.
- D.-Z. Du, On Steiner ratio conjectures, Ann. Oper. Res. 33 (1991), 437-449.
- H. Du, W. Wu, Z. Lu and Y. Xu, On the Steiner ratio in R_n, Discrete Math. Algorithms Appl. 3 (2011), 473-489.
- R. L. Graham and F. K. Hwang, A remark on Steiner minimal trees, Bull. Inst. Math. Acad. Sinica 4 (1976), 177-182.
