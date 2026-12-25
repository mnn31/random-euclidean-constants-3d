# The dominant corner rule in three dimensions: proof note

This note is meant to be enough to write a checking program without any other file.

## 0. Statement and notation

Let gamma_3 be the Steiner tree constant and beta_3 the minimum spanning tree (MST) constant of R^3 (lengths per
point of a Poisson process of intensity 1). We prove

    gamma_3 <= beta_3 - s,     s >= sum over cells of max(0, main - rej)      (sections 5 to 7),

where main and rej are explicit integrals. The rule replaces the rule R1 of the released 3D Steiner note. It is not
added to it.

Notation.
- P is the point process. For a point p: NN(p) is its nearest neighbour, y1(p) = NN(p) and y2(p) its first two
  neighbours, d1(p) < d2(p) their distances.
- B(c, r) is the open ball. omega = 4 pi/3.
- J(r1, r2, D) is the volume of the intersection of two balls of radii r1, r2 with centres at distance D:
  - J = 0 if D >= r1 + r2;
  - J = omega min(r1, r2)^3 if D <= |r1 - r2|;
  - J = pi (r1 + r2 - D)^2 (D^2 + 2 D (r1 + r2) - 3 (r1 - r2)^2) / (12 D) otherwise.
- SMT3(p, q, r) is the length of the Steiner minimal tree of three points. The Simpson length is
  S(p, q, r) = sqrt((|pq|^2 + |pr|^2 + |qr|^2)/2 + 2 sqrt(3) Area(p, q, r)).
  - SMT3 = S if all angles are below 120 degrees. Otherwise SMT3 is the sum of the two sides at the wide angle.
  - SMT3 >= S always. Proof: for any point X, put the apex A' of the equilateral triangle on qr away from p.
    Ptolemy's inequality gives |Xq| + |Xr| >= |XA'|, so |Xp| + |Xq| + |Xr| >= |pA'| = S. The trees without a
    Steiner point are the case X = a vertex.
- We work in general position (no two equal distances), which holds almost surely.

## 1. The rule

**Certified edges.**
- **(N)** {p, q} with NN(p) = q or NN(q) = p.
- **(C)** {x, y2(x)} for a proposing x. A point x **proposes** iff NN(y1(x)) = x and B(y1(x), d2(x)) holds no point
  other than x.

**Corners.** A corner (v; a, b) is an apex v with an unordered pair {a, b} of other points. Its gain is
g(v; a, b) = |va| + |vb| - SMT3(v, a, b) >= 0.

**Family F.** A corner (v; a, b) is in F iff g > 0 and one of:
- **(T_NN)** both va and vb are of kind (N);
- **(T_R1)** v proposes and {a, b} = {y1(v), y2(v)}.

**Rule.** A corner c in F is **accepted** iff g(c) > g(c') for every other corner c' in F that shares an edge with c.
Every accepted corner is replaced by the Steiner minimal tree of its three points.

## 2. Admissibility

**Both kinds of edge are MST edges.**
- (N): add the edge p NN(p) to the MST. The cycle it closes has another edge at p, which is longer. Swapping the
  two gives a shorter spanning tree. So p NN(p) was in the MST.
- (C): let x propose, y1 = y1(x), d2 = d2(x). Every point other than x and y1 is at distance >= d2 from x (definition
  of d2) and from y1 (the ball condition). So x y2(x), of length d2, is the shortest edge leaving {x, y1}, and the
  cut property puts it in the MST.

So each corner of F is a subtree of the MST with 3 vertices and 2 edges.

**Accepted corners are pairwise edge-disjoint.** If accepted c and c' shared an edge, the rule would give
g(c) > g(c') and g(c') > g(c).

**Replacement lemma.** Let T be a spanning tree of a finite point set and let C_1, ..., C_k be corners of T, no two
sharing an edge. Replace them one at a time. Before step i both edges of C_i are still present. Deleting them
leaves three components, one per vertex of C_i, and the Steiner tree of the three vertices joins them again. The
result is a connected network through all points of length L(T) - sum g(C_i). So SMT <= L(T) - sum g(C_i).

**Limit.** In a cube [0, L]^3 keep the corners that are accepted in the whole-space process and have their three
points in the cube.
- Their edges are still certified for the points in the cube: the statements "NN(p) = q", "x proposes" and
  "y2(x) = b" only ask balls to be empty, and removing points keeps them true as long as the named points stay.
- A sub-family of an edge-disjoint family is edge-disjoint.
- So SMT(cube) <= MST(cube) - (sum of the gains of the kept corners). Corners near the boundary cost O(L^2),
  because all the lengths involved have tails like e^{-c r^3}.
- Divide by L^3. The cube MST constant is beta_3. By the Mecke formula the kept gain per unit volume tends to

      s = E_Palm[ sum over corners (0; a, b) in F that are accepted, of g ].

So gamma_3 <= beta_3 - s.

## 3. The three classes

Fix a corner (v; a, b) with v = 0 and |a| < |b|. Write A_p for "NN(p) = v" (p = a, b) and O_a for "NN(v) = a". "NN(v) =
b" is impossible, as a is nearer.

F is the disjoint union of three classes.

| class | definition | void region U (no point other than v, a, b) | extra condition |
|---|---|---|---|
| E1 | A_a and A_b | B(a, \|a\|) u B(b, \|b\|) | none |
| E2 | O_a and A_b and not A_a | B(0, \|a\|) u B(b, \|b\|) | N = B(a, \|a\|) holds a point |
| E3 | v proposes, a = y1(v), b = y2(v), not A_b | B(0, \|b\|) u B(a, \|b\|) | N = B(b, \|b\|) holds a point |

- T_NN is "A_b and (A_a or O_a)", which is E1 u E2. T_R1 forces O_a and A_a, so it lies in E1 if A_b holds and is E3
  otherwise.
- In every class |a - b| >= |b|: from A_b in E1 and E2 (a is outside B(b, |b|)), and from "B(a, |b|) holds only v" in
  E3. So ab is the longest side, the angle at v is the largest, and g > 0 iff that angle is below 120 degrees.
  Then SMT3 = S.
- Given v, a, b with |a - b| >= |b| > |a|, the class probabilities are:
  - E1: e^{-|U1|};
  - E2: e^{-|U2|} - e^{-|U2 u N2|};
  - E3: e^{-|U3|} - e^{-|U3 u N3|}.

## 4. Conflicts

Let c = (v; a, b) be in F and let c' in F be another corner sharing an edge with c.
- Two different corners share at most one edge. Let q be the apex of c', p the other end of the shared edge and z
  the third vertex: c' = (q; p, z), and (q, p) is one of (v, a), (a, v), (v, b), (b, v).
- **z is not v, a or b.** If q = v this would give c' = c. If (q, p) = (a, v) and z = b, or (q, p) = (b, v) and z = a,
  the new edge is ab. It is not of kind (N), since |a - b| > |b| > |a|. And c' is not T_R1: at a this needs
  B(v, |a - b|) to hold only a, but it holds b; at b it needs NN(v) = b.
- The new edge qz is of one of three kinds:
  - **IN**: NN(z) = q;
  - **OUT**: NN(q) = z;
  - **CUT**: q proposes, p = y1(q), z = y2(q).
  (T_NN gives IN or OUT. T_R1 gives OUT if z = y1(q), and CUT if z = y2(q).)

**Which cases occur.** Facts: in E1, NN(a) = NN(b) = v. In E2, NN(v) = a, NN(a) is not v, NN(b) = v. In E3, NN(v) =
a, NN(a) = v, y2(v) = b, NN(b) is not v.

| (q, p) | kind | E1 | E2 | E3 | why not |
|---|---|---|---|---|---|
| (v, a) | IN | yes | yes | yes | |
| (v, a) | OUT | yes | no | no | NN(v) = a in E2, E3 |
| (v, a) | CUT | yes | no | no | E2: v does not propose. E3: y2(v) = b |
| (v, b) | IN | yes | yes | no | E3: vb is not (N), and the T_R1 corner at v is c |
| (v, b) | OUT | yes | no | no | NN(v) = a in E2, E3 |
| (v, b) | CUT | no | no | no | b is never y1(v) |
| (a, v) | IN | yes | yes | yes | |
| (a, v) | OUT | no | yes | no | NN(a) = v in E1, E3 |
| (a, v) | CUT | yes | no | no | E2: NN(a) is not v. E3: needs \|z - a\| < \|b\|, but B(a, \|b\|) is void |
| (b, v) | IN | yes | yes | no | E3: bv is not (N); a T_R1 corner at b has new edge OUT or CUT |
| (b, v) | OUT | no | no | yes | NN(b) = v in E1, E2 |
| (b, v) | CUT | no | no | no | needs NN(v) = b |

That is 8 cases for E1, 5 for E2 and 3 for E3.

**Counting each c' once.** A corner c' whose new edge is both IN and OUT (q and z are mutual nearest neighbours)
is counted in its IN row. So the OUT rows of E1 and E2 are read as **"OUT and not IN"**: NN(q) = z and NN(z) is not
q. This is complete, because every such row has an IN row with the same (q, p) in the same class. The OUT row of E3
is different: there c' is the T_R1 corner at b, and its exact event is used.
- A T_R1 corner c' with z = y1(q) has NN(z) = q (q proposes). So it is counted in an IN row (in E1 and E2), or in the
  OUT row of E3.
- In the same way a corner c' whose new edge is both IN and CUT is counted in its IN row, and the two CUT rows (both
  in E1, each with an IN row for the same (q, p)) are read as **"CUT and not IN"**.
- So every c' in F sharing an edge with c is counted in at least one row.

**Events and void regions.** Put r = |z - q|. In each case z lies outside U (it is a point of the process). D is
the new region that must hold no point other than v, a, b, z.

| kind | event | D | conditions on the given points |
|---|---|---|---|
| IN at q | NN(z) = q | B(z, r) | the two given points other than q are at distance >= r from z |
| OUT and not IN at q | NN(q) = z, NN(z) is not q | B(q, r) | the two given points other than q are at distance >= r from q; and B(z, r) holds a point other than q |
| CUT and not IN at q, p = y1(q) | q proposes, y2(q) = z, NN(z) is not q | B(q, r) u B(p, r) | r > \|p - q\|; \|z - p\| >= r; the third given point is at distance >= r from q and from p; and B(z, r) holds a point other than q |
| OUT at b in E3 | b proposes, y1(b) = z, y2(b) = v | B(b, \|b\|) u B(z, \|b\|) | r < \|b\|; v and a are at distance >= \|b\| from z |

In detail (lengths in the units of section 5, where |b| = 1 and t = |a|):
- E1, OUT at v (both rows): r = |z| < t.
- E2, OUT at a: r = |z - a| < t. Here z lies in N.
- E1, CUT (v, a): t < |z| < 1 and |z - a| >= |z|.
- E1, CUT (a, v): t < |z - a| < 1 and |z| >= |z - a|.
- E3, OUT at b: |z - b| < 1. Here N is part of D and z lies in N.

**Probabilities.** Let W = |U u D|. Given v, a, b, z with the conditions above, the probability of "c is in its
class, and the case event holds" is at most

    e^{-W}                                                            always,
    e^{-W} - e^{-(W + X_N)}       if the class has N and z is not in N,       X_N >= |N minus (U u D)|,
    e^{-W} - e^{-(W + X_Z)}       in an "OUT and not IN" or "CUT and not IN" row, if no given point lies in
                                  B(z, r),                            X_Z >= |B(z, r) minus (U u D)|.

- When two of these apply, the smaller one may be used.
- Valid choices: X_N = |N minus U| (the same quantity as in the main term), and X_Z = |B(z, r) minus B(q, r)| =
  (11/16) omega r^3.
- In a CUT row p is outside B(z, r) by the condition |z - p| >= r, so only the third given point has to be checked.
- These are upper bounds because e^{-W} - e^{-(W + X)} decreases in W and increases in X. The same holds for
  W^{-k} - (W + X)^{-k}, which is what remains after the scale integral.

**Union bound.** 1{c accepted} >= 1 - (number of c' in F sharing an edge with c with g(c') > g(c)). Each such c' is
counted in at least one row above.

**The gain test.** g(c') = |qp| + |qz| - SMT3(q, p, z). The bound g(c') <= |qp| + |qz| - S(q, p, z) is valid but
loses a lot when the triangle has a wide angle (float: rejection 0.0060 instead of 0.0041). So the test uses SMT3:
- angle at p >= 120 degrees: SMT3 = |qp| + |pz|, so g(c') = |qz| - |pz|;
- angle at z >= 120 degrees: SMT3 = |qz| + |pz|, so g(c') = |qp| - |pz|;
- angle at q >= 120 degrees: g(c') = 0 and c' is not in F;
- otherwise SMT3 = S.
A program uses the wide-angle form only when the angle is wide for sure, and S otherwise (S <= SMT3 always).

## 5. The integrals

**Scaling.** Put v = 0, b = R e with |e| = 1, a = R a' with |a'| < 1, and z = R zeta. Then da db dz = R^8 dR de da'
dzeta, g = R g1, and all volumes scale by R^3. By rotation we may take e = e1 = (1, 0, 0) and
a' = (x, rho, 0) with rho >= 0; then da' = 2 pi rho dx drho. Write t = |a'| = sqrt(x^2 + rho^2).

- Domain: **Dom = { t < 1, rho > 0, -t/2 < x <= t^2/2 }** (angle at v below 120 degrees, and |a - b| >= |b|).
- |a' - e1| = sqrt(t^2 - 2x + 1) =: sig >= 1.
- **g1(x, rho) = t + 1 - sqrt(t^2 - x + 1 + sqrt(3) rho)** (the Simpson length, with Area = rho/2).

**Main term.** With int_0^inf R^6 e^{-V R^3} dR = Gamma(7/3)/(3 V^{7/3}) and K1 = 8 pi^2 Gamma(7/3)/3:

    main = K1 int_Dom rho g1 [ V1^{-7/3} + (V2^{-7/3} - V2'^{-7/3}) + (V3^{-7/3} - V3'^{-7/3}) ] dx drho,

    V1  = |B(a', t) u B(e1, 1)|             = omega (t^3 + 1) - J(t, 1, sig),
    V2  = |B(0, t) u B(e1, 1)|              = omega (t^3 + 1) - J(t, 1, 1),
    V2' = |B(0, t) u B(e1, 1) u B(a', t)|,
    V3  = |B(0, 1) u B(a', 1)|              = 2 omega - J(1, 1, t),
    V3' = |B(0, 1) u B(a', 1) u B(e1, 1)|.

**Rejection.** With int_0^inf R^9 e^{-W R^3} dR = Gamma(10/3)/(3 W^{10/3}) and K2 = 8 pi^2 Gamma(10/3)/3, for class j
and case k:

    rej_{j,k} = K2 int_Dom rho g1 int_{R^3} 1{conditions of the case} 1{g(c') > g(c)} Pi_{j,k} dzeta dx drho,

    Pi = W^{-10/3},  or  W^{-10/3} - (W + X)^{-10/3}  as in section 4,   W = |U_j u D_k| in the scaled picture.

- The configuration is symmetric under zeta_3 -> -zeta_3, so one may integrate over zeta_3 >= 0 and double.
- g(c') and g(c) are both scaled by R, so the test g(c') > g(c) is scale-free.

**Result.** s >= main - sum_{j,k} rej_{j,k}. More precisely, for each class j and each region A of Dom,

    int over A of [exact contribution of class j] >= max(0, main_j(A) - sum_k rej_{j,k}(A)),

since the exact contribution rho g1 P(class j and accepted) is >= 0.

## 6. Bounds on cells

### 6.1 Main term

A cell is C = [x0, x1] x [rho0, rho1]. It is used only if every point of it lies in Dom (checked with interval
arithmetic: t_hi < 1, rho0 > 0, x0 > -t_lo/2, x1 <= t_lo^2/2). Other cells contribute 0.

**Main term, lower bound.** main_j(C) >= K1 rho0 g1_lo P_j,lo |C|, with:
- g1_lo: the lower end of the interval evaluation of g1 on C.
- E1: P_lo = V1_hi^{-7/3}.
- E2: P_lo = V2_hi^{-7/3} - V2'_lo^{-7/3}. E3: P_lo = V3_hi^{-7/3} - V3'_lo^{-7/3}. If P_lo <= 0 the class gets 0.
- V1, V2, V3 are closed forms. Their upper ends come from interval evaluation. (V1 increases in t and in sig, V2
  and V3 increase in t.)
- **Three balls.** Let a* be the centre of C and delta the half-diagonal. For every a' in C, B(a', r) contains
  B(a*, r - delta) and lies in B(a*, r + delta). So
  - V2' >= |B(0, t_lo) u B(e1, 1) u B(a*, t_lo - delta)| and V2' <= |B(0, t_hi) u B(e1, 1) u B(a*, t_hi + delta)|;
  - V3' >= |B(0, 1) u B(e1, 1) u B(a*, 1 - delta)| and V3' <= |B(0, 1) u B(e1, 1) u B(a*, 1 + delta)|.
- **Volume of three fixed balls by slices.** The three centres lie in the plane zeta_3 = 0. The slice at height h
  is a union of discs with the same centres and radii sqrt(r_i^2 - h^2) (a ball with r_i <= h is absent). Its area
  A(h) is nonincreasing in h >= 0. With h_k = k r_max / n,

      2 (r_max/n) sum_{k=1}^{n} A(h_k)  <=  volume  <=  2 (r_max/n) sum_{k=0}^{n-1} A(h_k).

  The areas of unions of at most three discs are computed exactly up to rounding (arcs and polygon), with
  rigorous enclosures.

**Blocks.** The (x, rho) plane is cut into blocks C of side 1/nb. main_j(C)_lo is the sum of the cell bounds above
over the fine cells of C (side 1/n, n a multiple of nb). A fine cell with g1_lo <= 0 or not wholly in Dom counts 0.

### 6.2 Frames

The rejection bound of a block does not use boxes in zeta. A box test of g(c') > g(c) has an error of the size of
g itself, and the boundary of the conflict set is 4-dimensional; a first program of that kind certified only
0.0005. Instead, for each ordered pair (q, p) of the four **frames** below, zeta is written in spherical coordinates
around q with axis qp, in units of L = |qp|:

    zeta = q + L r (cos th e + sin th cos ph f1 + sin th sin ph e3),      r >= 0, 0 <= th <= pi, -pi < ph <= pi,

with e = (p - q)/L, f1 a unit vector of the plane zeta_3 = 0 orthogonal to e, and e3 = (0, 0, 1). So
dzeta = L^3 r^2 sin th dr dth dph. The map ph -> -ph is the reflection zeta_3 -> -zeta_3, so one integrates over
0 <= ph <= pi and doubles. Let o be the third given point. Then

    |zeta - q| = L r,
    |zeta - p|^2 = L^2 (r^2 - 2 r cos th + 1),
    |zeta - o|^2 = L^2 r^2 - 2 L r (o_u cos th + o_w sin th cos ph) + |o - q|^2,

where (o_u, o_w) are the coordinates of o - q along e and f1:

| frame | q | p | L | f1 | o | o_u | o_w | \|o - q\|^2 | rows |
|---|---|---|---|---|---|---|---|---|---|
| 0 | v | a | t | (-rho, x, 0)/t | e1 | x/t | -rho/t | 1 | E1: IN, OUT, CUT. E2: IN. E3: IN |
| 1 | a | v | t | (-rho, x, 0)/t | e1 | t - x/t | -rho/t | sig^2 | E1: IN, CUT. E2: IN, OUT. E3: IN |
| 2 | v | e1 | 1 | (0, 1, 0) | a | x | rho | t^2 | E1: IN, OUT. E2: IN |
| 3 | e1 | v | 1 | (0, 1, 0) | a | 1 - x | rho | sig^2 | E1: IN. E2: IN. E3: OUT |

(OUT means "OUT and not IN" except in E3; CUT means "CUT and not IN".) Each of the 16 rows of section 4 sits in
exactly one frame.

Conditions in a frame:
- |zeta - p| >= |zeta - q| iff 2 r cos th <= 1.
- |zeta - o| >= |zeta - q| iff |o - q|^2 - 2 L r (o_u cos th + o_w sin th cos ph) >= 0.
- IN at q: both hold.
- OUT at v (E1): L r < t, that is r < 1 in frame 0 and r < t in frame 2. OUT at a (E2, frame 1): r < 1.
  OUT at e1 (E3, frame 3): r < 1.
- CUT (frames 0 and 1): 1 < r <= 1/t and 2 r cos th <= 1.
- zeta outside U_j: from the three distances. When the ball is centred at q with radius L this is just r >= 1.
  When it is centred at p with radius L (frame 0, the ball B(a', t) of E2) it is r >= 2 cos th. Both forms do not
  depend on the block. In the other cases the test uses the o-distance and must hold on the whole block and box.

### 6.3 The gain in a frame

In a frame g(c') = L G(r, th), where G(r, th) = 1 + r - SMT3 of the plane triangle q = (0, 0), p = (1, 0),
z = r (cos th, sin th). So the test g(c') > g(c) reads **G(r, th) > g1/L**.

- G = 0 for th >= 2 pi/3 (angle at q). So only 0 <= th <= 2 pi/3 is integrated.
- **G is nondecreasing in r.** SMT3 is a minimum of functions |Xq| + |Xp| + |Xz| that are 1-Lipschitz in z, so it
  is 1-Lipschitz in z. Moving z along its ray by dr changes SMT3 by at most dr.
- **G is nonincreasing in th** on [0, pi]. Let th < th' and let z, z' be the two points at radius r. Let l be the
  line through q that bisects the angle between them. The reflection in l swaps z and z', and p lies on the side of
  z (the direction of l is (th + th')/2 < pi). Take a shortest tree for (q, p, z') and reflect the part that lies on
  the side of z' into the other side. The result is connected, not longer, and contains q, p and z. So
  SMT3(q, p, z) <= SMT3(q, p, z').
- So on a box [r_lo, r_hi] x [th_lo, th_hi], G <= G(r_hi, th_lo).
- Upper bound of G at a point, with |pz| = sqrt(r^2 - 2 r cos th + 1):
  - G <= 1 + r - sqrt(r^2 + 1 - r cos th + sqrt(3) r sin th) always (this is S);
  - G = r - |pz| if 1 - r cos th + |pz|/2 <= 0 (angle at p is at least 120 degrees);
  - G = 1 - |pz| if r - cos th + |pz|/2 <= 0 (angle at z is at least 120 degrees).

### 6.4 The block enters the test through one number

Cut the block C into subcells k of side 1/nf. Drop a subcell that misses Dom for sure. For the others let

    frames 0, 1 (L = t):   gam_k = lower bound of g1/t on k,     w_k = upper bound of |k| rho g1 t^3 on k,
    frames 2, 3 (L = 1):   gam_k = lower bound of g1 on k,       w_k = upper bound of |k| rho g1 on k,

(with g1 replaced by 0 where its lower end is negative) and Omega(gam) = sum of w_k over the subcells with
gam_k < gam. Let B = [r] x [th] x [ph] be a box of a frame and let a row of class j in that frame be given. Then

    the part of rej of this row with a' in C and zeta in B  <=  2 K2 m(B) Omega(G(r_hi, th_lo)) Pi_hi(C, B),

    m(B) = (r_hi^3 - r_lo^3)/3 (cos th_lo - cos th_hi) (ph_hi - ph_lo),

if the row cannot be excluded on C x B, and 0 otherwise. Here Pi_hi(C, B) is an upper bound of Pi over all a' in C
and all (r, th, ph) in B.

Proof. Change variables from zeta to (r, th, ph) for each a' (the frame moves with a'). For a' in subcell k the
integrand rho g1 L^3 1{conditions} 1{G > g1/L} Pi is at most w_k/|k| times 1{G(r_hi, th_lo) > gam_k} Pi_hi. Integrate
over k and B and sum over k.

So the fine resolution of g1/L costs one table per block, and the boxes see the block only through smooth
quantities.

### 6.5 Volumes by inclusion

Let a* be the centre of C, delta its half-diagonal, t_lo the lower end of t on C, t* = |a*|, sig* = |a* - e1|.

**Shrunk void regions.** For every a' in C: B(a', t) contains B(a*, t_lo - delta), B(0, t) contains B(0, t_lo), and
B(a', 1) contains B(a*, 1 - delta). Put

    U1* = B(a*, t_lo - delta) u B(e1, 1),    U2* = B(0, t_lo) u B(e1, 1),    U3* = B(0, 1) u B(a*, 1 - delta).

Their volumes are closed forms (two balls).

**IN rows.** Let d(th, ph) be the unit vector of the direction, d* its value at the centre of [th] x [ph], and
eps = (th_hi - th_lo)/2 + sin(th*) (ph_hi - ph_lo)/2, so that |d - d*| <= eps on the box. Let z** be the point with
a' = a*, r = r_lo and direction d*. Then for all a' in C and all points of B,

    B(zeta, |zeta - q|)  contains  B(z**, rr),     rr = L_lo r_lo (1 - eps) - c_z r_lo delta - c_q delta,

with c_z = 1 in frames 0 and 1 and 0 in frames 2 and 3, and c_q = 1 in frame 1 and 0 otherwise. Proof, in three
steps:
- along the ray from q the balls B(q + s d, s) are nested, so r may be replaced by r_lo;
- changing d to d* moves the centre by at most L r_lo eps, so the radius L r_lo (1 - eps) is safe;
- changing a' to a* moves the point q + L r_lo d: in frames 0 and 1, L e = +-a' and L f1 = (-rho, x, 0), so the point
  is linear in (a', t) and moves by at most r_lo |a' - a*| (and q itself moves by at most delta in frame 1); in
  frames 2 and 3 nothing moves.
So W >= |Uj* u B(z**, rr)|. The distances from z** to 0, a* and e1 are given by the formulas of 6.2 at a*.
Also W >= |U_j| (closed form at t_lo and sig_lo, both monotone) and W >= omega (L_lo r_lo)^3.

**OUT rows.** D = B(q, L r) contains B(0, L_lo r_lo) for q = v, and B(a*, L_lo r_lo - delta) for q = a.

**CUT rows.** U u D = B(0, R) u B(a', R) u B(e1, 1) with R = L r, which contains
B(0, R_lo) u B(a*, R_lo - delta) u B(e1, 1), R_lo = max(t_lo r_lo, t_lo).

**OUT at e1 in E3.** U u D contains B(0, 1) u B(e1, 1) u B(a*, 1 - delta) u B(z**, 1 - (r_hi - r_lo) - r_hi eps). The
volume of the first three is bounded below by slices as in 6.1.

**One more ball.** For a set A of known volume made of balls A_i, and a ball D:
|A u D| >= |A| + max(0, |D| - sum of |D n A_i|), and |A u D| >= |A_i u D| for each i. All terms are lens volumes with
known centre distances.

**The triple term (optional, sharper).** For a set A = A_1 u A_2 of two balls and a ball D,

    |A u D| = |A| + |D| - |D n A_1| - |D n A_2| + |D n A_1 n A_2|,

so any lower bound T_lo of the triple intersection may be added to the first bound above. One such bound: cut the
three balls by planes orthogonal to the axis through the centres of A_1 and A_2. In the plane at position s the
slice of A_1 n A_2 is a disc on the axis and the slice of D is a disc at a fixed distance from the axis. Both
squared radii are concave functions of s, so on an interval of s each is at least its smaller end value. The area
of the intersection of two discs is nondecreasing in both radii, which gives a lower Riemann sum. The values of
acos needed for the disc areas may be taken from a table of lower bounds on a grid, since acos is decreasing.

**Factors.** X_N: upper bound V'_hi - V_lo of the class on C (three balls with radii enlarged by delta around a*,
minus the closed form at t_lo). X_Z = (11/16) omega (L_hi r_hi)^3, with r_hi cut at the limit of the row.
Pi_hi is then as in section 4, with W_lo.

### 6.6 Far zeta

A frame is integrated over r <= R_M with L_lo R_M >= 7. OUT and CUT rows have L r <= 1. In an IN row
W >= omega |zeta - q|^3, and the part with |zeta - q| >= 7 is at most (in the original variable zeta, for each a')

    int_{|zeta - q| >= 7} (omega |zeta - q|^3)^{-10/3} dzeta = 4 pi omega^{-10/3} 7^{-7}/7.

So each IN row of a block gets the extra term K2 (sum of |k| (rho g1)_hi over the subcells) 4 pi omega^{-10/3} 7^{-8}.
(The radius is measured from the true apex q, also when q = a'.)

### 6.7 Boxes

Any partition of [0, R_M] x [0, 2 pi/3] x [0, pi] into boxes gives a valid bound. A program may choose the boxes
adaptively and may use unproved float estimates to decide where to split; only the sums themselves must be
rigorous. Angles are multiples of 2 pi/(3 N) and pi/N with N a power of two; their cosines and sines are enclosed by
the Taylor series (alternating, terms decreasing since the angle squared is below 12).

### 6.8 Certified saving

    rej_j(C) = K2 [ 2 sum over frames, rows of class j and boxes of m(B) Omega Pi_hi  +  (number of IN rows of j) far term ],

    s >= sum over blocks C and classes j of max(0, main_j(C)_lo - rej_j(C)).

A block where something cannot be evaluated counts 0.

## 7. Constants and rounding

- K1 = 8 pi^2 Gamma(7/3)/3 and K2 = 8 pi^2 Gamma(10/3)/3. Gamma(7/3) = (4/3) Gamma(4/3) and
  Gamma(10/3) = (7/3)(4/3) Gamma(4/3), with Gamma(4/3) in [0.8929795115692491, 0.8929795115692493]
  (the true value is 0.892979511569249211...).
- Powers x^{-7/3} and x^{-10/3} are 1/(x^2 cbrt(x)) and 1/(x^3 cbrt(x)), with cbrt enclosed by a float guess widened
  until cubing proves the enclosure.
- All arithmetic uses intervals with one rounding mode (downward; upper ends by negation), as in the programs for
  the earlier rules.

## 8. Values

**Float (not part of the proof).** Simulation: main 0.0162, accepted 0.0131. Formulas of section 5 by Monte Carlo:
main 0.0162 (E1 0.0089, E2 0.0034, E3 0.0038); rejection 0.0041 with exact volumes and about 0.0052 with the
bounds of 6.5 without the triple term.

**Certified by program 1** (program1/main3.c and program1/rej3s.c, one rounding mode). A second program, written
separately, gives a larger value at the same block size (0.0096458 at blocks 1/64, 0.0108702 at blocks 1/128); the smaller value is the stated
one. The certified saving of the released 3D note is 0.0061142.

| blocks | main cells | subcells | main >= | rejection <= | s >= |
|---|---|---|---|---|---|
| 1/32 | 1/128 | 1/512 | 0.0126534 | 0.0085527 | 0.0059892 |
| 1/64 | 1/512 | 1/1024 | 0.0151589 | 0.0073149 | 0.0086256 |
| 1/64 | 1/1024 | 1/1024 | 0.0156256 | 0.0073149 | 0.0089651 |
| 1/64, triple term | 1/512 | 1/1024 | 0.0151589 | 0.0068686 | 0.0089845 |
| 1/64, triple term | 1/1024 | 1/1024 | 0.0156256 | 0.0068686 | 0.0093317 |
| 1/64, triple term | 1/2048 | 1/1024 | 0.0158655 | 0.0068686 | 0.0095080 |
| 1/128, triple term | 1/1024 | 1/4096 | 0.0156256 | 0.0058671 | 0.0100629 |
| 1/128, triple term | 1/2048 | 1/4096 | 0.0158655 | 0.0058671 | **0.0102514** |

The first three rows were computed without the triple term, the last two with it. Rows 3 and 5 use the rejection
bounds of the row before them with a finer main term: the main-term bound of a block is the sum over its cells, so the two files are combined block
by block (program1/combine.py, exact sums). Main term alone: 0.0058712 (cells 1/32), 0.0099973 (1/64), 0.0126534
(1/128), 0.0142789 (1/256), 0.0151590 (1/512), 0.0156256 (1/1024).

The last three rows use the steering 1e-8 0.01 0.015 0.001 and rej3f.c, which is rej3s.c with a checkpoint file and a diagnostic block selection added (no change in the arithmetic). With blocks 1/128 the second program gives 0.0108702; the smaller value 0.0102514 is the stated one. Taking for every block of side 1/64 and every class the better of the fine and the coarse file (program1/combine2.py) gives 0.0102515.

With s >= 0.0102514 the 3D Steiner bound improves by 0.0041372 over the released one. Logs: program1/logs/.

The rejection program was compared with a simulation of the point process, per frame and class and point by
point, and with 16 deliberately wrong versions: program1/CHECK.md. No error found.
