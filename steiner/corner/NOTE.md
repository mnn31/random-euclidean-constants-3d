# The dominant corner rule in three dimensions: proof note

Manan Gupta, December 2026. Computer-assisted, not peer reviewed.

This note is meant to be enough to write a checking program without any other file.

## 0. Statement and notation

Let gamma_3 be the Steiner tree constant and beta_3 the minimum spanning tree (MST) constant of R^3 (lengths per
point of a Poisson process of intensity 1). We prove

    gamma_3 <= beta_3 - s,     s >= sum over cells of max(0, main - rej)      (sections 5 to 7),

where main and rej are explicit integrals. The rule replaces the rule R1 of the released 3D Steiner note. It is not
added to it.

Section 9, added in the second release, gives sharper bounds of the rejection term on a box and the values that
follow from them (9.8). The rule and sections 1 to 5 are those of the first release.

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

This section has the values of the first release (bounds of 6.5). The values of the second release are in 9.8.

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

## 9. Sharper bounds of the rejection term on a box (second release)

Nothing in sections 1 to 5 changes: the rule, the proof that it is admissible, the classes, the 16 rows and the
integrals are the same. In section 6 the main term (6.1), the frames (6.2), the gain (6.3), the table Omega of a
block (6.4), the far term (6.6) and the final sum (6.8) are unchanged, and so is section 7. What changes is the
bound of one row on block x box. Sections 6.5 and 6.7 stay valid. A program may use the bound of 6.5, the bounds
of this section, or on each box the larger of the lower bounds of W (any lower bound of W is valid, since the
density decreases in W).

Where 6.5 loses. It bounds W = |U u D| from below by the volume of U* u D**, where U* is a fixed pair of balls
inside U and D** is one fixed ball inside D for all points of the block and of the box. The radius of D** is
reduced by the angular size of the box, and the triple intersection is dropped or taken for the reduced balls.
Here the lens terms are taken for a ball of full radius at the lower radius of the box, whose centre moves with
the point, and the triple intersection is kept (9.3, 9.5). In addition the growth of W along the radius of the box
may be used (9.4).

Two programs use this section.
- Program 1 (program1/rej3h.c) uses the bounds A, B, C, D of 9.3 and 9.4.
- Program 2 (program2/corner_rej2w.c) uses the bounds (W1), (W2), (W3) of 9.5 with the triple term of 9.6, and
  the box bound of 6.4 as it is.
Both rest on the lemmas of 9.2. Section 9.5 and program 2 were written without reading the source of program 1.

### 9.1 Setting

Lengths are in units of |b|, as in section 5: v = 0, b = e1 = (1, 0, 0), a' = (x, rho, 0), t = |a'| < 1,
sig = |a' - e1| >= 1, omega = 4 pi/3. A block C is a square of side h in the (x, rho) plane, with centre a* and
half-diagonal delta. On C: t in [t_lo, t_hi] and sig >= sig_lo.

A frame (q, p) has L = |p - q| and coordinates (r, th, ph): zeta = q + L r d(th, ph), with the unit vector
d = cos th e + sin th cos ph f1 + sin th sin ph e3 (6.2). The frames are 0: (v, a'), 1: (a', v), 2: (v, e1),
3: (e1, v). L = t in frames 0 and 1 and L = 1 in frames 2 and 3. On C: L in [L_lo, L_hi].
A box is B = [r_lo, r_hi] x [th_lo, th_hi] x [ph_lo, ph_hi]. "On the box" means: for all a' in C and all
(r, th, ph) in B.

Rows. U is the void region of the class, D the new void region of the row, W = |U u D|. The 16 rows of section 4,
grouped by their regions:

| row | class | frames | U | D | conditions (4 and 6.2) | extra void X, and when it may be used |
|---|---|---|---|---|---|---|
| 0 | E1 | 0, 1, 2, 3 | B(a', t) u B(e1, 1) | B(zeta, L r) | zeta outside U; IN | none |
| 1 | E1 | 0, 2 | same | B(v, L r) | zeta outside U; L r < t | X_Z, if IN holds |
| 2 | E1 | 0, 1 | same | B(v, L r) u B(a', L r) | zeta outside U; t < L r <= 1; \|zeta - p\| >= L r | X_Z, if \|zeta - e1\| >= L r |
| 3 | E2 | 0, 1, 2, 3 | B(v, t) u B(e1, 1) | B(zeta, L r) | zeta outside U; IN | X_N, if \|zeta - a'\| >= t |
| 4 | E2 | 1 | same | B(a', L r) | zeta outside U; L r < t | X_Z, if IN holds |
| 5 | E3 | 0, 1 | B(v, 1) u B(a', 1) | B(zeta, L r) | zeta outside U; IN | X_N, if \|zeta - e1\| >= 1 |
| 6 | E3 | 3 | same | B(e1, 1) u B(zeta, 1) | zeta outside U; L r < 1 | none |

IN means |zeta - p| >= |zeta - q| and |zeta - o| >= |zeta - q|, with o the third given point.
X_Z = (11/16) omega (L r)^3. X_N = |N minus U|, with N = B(a', t) in E2 and N = B(e1, 1) in E3. Rows 0, 3, 5 are
the IN rows, rows 1 and 4 the OUT rows of E1 and E2, row 2 the CUT rows, row 6 the OUT row of E3.

Densities. phi(W) = W^(-10/3) and psi_X(W) = W^(-10/3) - (W + X)^(-10/3). The density Pi of a row at a point is
phi(W), or psi_X(W) where the extra void may be used (section 4).

**Fact 0.** phi and psi_X (X > 0) are positive, decreasing and convex in W > 0, and psi_X increases in X.
Proof. phi' < 0 < phi'', phi' is increasing and phi'' is decreasing. So psi_X' = phi'(W) - phi'(W + X) < 0 and
psi_X'' = phi''(W) - phi''(W + X) > 0.

What a program has to bound (6.4): for a block C, a frame, a box B and a row,

    I(C, B, row) = sum over subcells k of w_k  int_B  1{G(r, th) > gam_k} 1{row holds at (a', zeta)} Pi  r^2 sin th dr dth dph

(with the supremum over a' in the subcell inside). Section 6.4 bounds it by m(B) Omega(G(r_hi, th_lo)) Pi_hi(C, B).

### 9.2 Lemmas

**Lemma 1 (identity).** For measurable sets U1, U2, D0 of finite volume, with U = U1 u U2:

    |U u D0| = |U| + |D0| - |D0 n U1| - |D0 n U2| + |D0 n U1 n U2|.

So for any T with 0 <= T <= |D0 n U1 n U2|:

    |U u D0| >= |U| + max(0, |D0| - |D0 n U1| - |D0 n U2| + T),
    |U u D0| >= |Ui| + |D0| - |D0 n Ui|   (i = 1, 2),        |U u D0| >= |D0|.

Proof. |U u D0| = |U| + |D0| - |D0 n U|, and D0 n U = (D0 n U1) u (D0 n U2), whose volume is the sum of the two
volumes minus the volume of the intersection D0 n U1 n U2. This is the identity. In the first inequality the
bracket of the identity is |D0 minus U| >= 0 and it only gets smaller when the triple term is replaced by T. The
other lines hold because U u D0 contains Ui u D0 and D0.

**Lemma 2 (lenses are monotone).** J(r1, r2, d), the volume of the intersection of two balls of radii r1, r2 with
centres at distance d, is nondecreasing in r1 and in r2 and nonincreasing in d. The same holds for the area of
the intersection of two discs.
Proof. Radii: the sets grow. Distance: cut by planes orthogonal to the line of centres. With
f(x) = max(0, r1^2 - x^2) and g(x) = max(0, r2^2 - x^2) the volume is

    pi int min(f(x), g(x - d)) dx = pi int_0^inf |{f > u} n ({g > u} + d)| du.

The sets {f > u} and {g > u} are intervals centred at 0, and the length of the intersection of two intervals does
not increase when the distance of their centres grows. Discs: the same with chords in place of discs.

**Lemma 3 (balls nested along a ray).** For a point q, a unit vector d and 0 <= s <= s': B(q + s d, s) is
contained in B(q + s' d, s'). Proof: if |y - q - s d| < s then |y - q - s' d| <= |y - q - s d| + (s' - s) < s'.
In particular B(a', t), which is B(t u, t) for the unit vector u = a'/t, is contained in B(t_hi u, t_hi).

**Lemma 4 (growth along a ray).** Let B1, B2 be balls with centres y1, y2 and radii R1, R2, q a point, d a unit
vector, D_s = B(q + s d, s) and V(s) = |B1 u B2 u D_s|. For s > 0 put h_i = |q + s d - y_i| (the distance of the
centre of D_s from y_i) and, if h_i > 0,

    c_i = clip((s^2 + h_i^2 - R_i^2)/(2 s h_i)),    m_i = clip((|y_i - q|^2 - s^2 - h_i^2)/(2 s h_i)),
    f(c, m) = (1 - c)(1 + (1 + c) m/2),      F_i = f(c_i, m_i),

with clip(u) = min(1, max(-1, u)). If h_i = 0 the quotients are not defined; then put F_i = 2, the largest value
of f. Then for 0 < s <= s':

    V(s') - V(s) >= int_s^{s'} sigma^2 2 pi max(0, 2 - F_1 - F_2) dsigma     (h_i, c_i, m_i taken at sigma).

f is nonincreasing in c and nondecreasing in m on [-1, 1]^2, and 0 <= f <= 2 there. If the centre does not move,
D_s = B(q, s), the same holds with m_i = 0.

Proof. By Lemma 3 the balls D_s are nested, so V(s') - V(s) = |D_s' minus (D_s u B1 u B2)|. Every point y other
than q of the shell D_s' minus D_s lies on exactly one sphere of the family: y = q + sigma (d + n) with a unit
vector n and s <= sigma < s' (namely sigma = |y - q|^2 / (2 (y - q).d)). The volume element is
sigma^2 (1 + n.d) dsigma dn: the velocity of the point in sigma is d + n and its normal part is 1 + n.d >= 0. So

    V(s') - V(s) = int_s^{s'} sigma^2 int over unit vectors n of 1{q + sigma (d + n) outside B1 u B2} (1 + n.d) dn dsigma.

The integral of 1 + n.d over all n is 4 pi. The inner integral is at least 4 pi minus the two integrals of
1 + n.d over the caps {n: q + sigma (d + n) in B_i}, and it is >= 0. The integral over a cap is at most the
integral over the whole sphere, 4 pi = 2 pi * 2; this is used when h_i = 0. For h_i > 0 the cap of B_i is
{n: n.u_i > c_i}, with u_i the unit vector from the centre of the sphere to y_i, by the cosine rule (empty if the
quotient is >= 1, the whole sphere if it is <= -1; this is the clipping). Over a cap {n.u > c} the area is
2 pi (1 - c) and the integral of n is pi (1 - c^2) u. So the integral of 1 + n.d is
2 pi (1 - c) + pi (1 - c^2) (u.d) = 2 pi f(c, u.d). Finally u_i.d = ((y_i - q).d - sigma)/h_i and
h_i^2 = |y_i - q|^2 - 2 sigma (y_i - q).d + sigma^2 give the formula for m_i. Monotonicity: df/dm = (1 - c^2)/2 >= 0
and df/dc = -1 - c m <= 0. For a fixed centre the shell is {q + sigma n} with volume element sigma^2 dsigma dn, so
the factor 1 + n.d is replaced by 1.

**Lemma 5 (average along the radius).** Let 0 <= r_lo < r_hi and let g be nonincreasing and convex on
[r_lo, r_hi], with g(r_lo) <= g0 and g(r_hi) <= g1 <= g0. Then for r_lo <= ra < rb <= r_hi

    int_ra^rb r^2 g(r) dr  <=  (rb^3 - ra^3)/3 * (g0 - (g0 - g1) f),      f = ((ra + rb)/2 - r_lo)/(r_hi - r_lo).

Proof. On [ra, rb] the function r^2 is nondecreasing (r >= 0) and g is nonincreasing, so by Chebyshev's integral
inequality the mean of r^2 g is at most the mean of r^2 times the mean of g. The mean of a convex function over an
interval is at most the mean of its two end values (Hermite and Hadamard). g lies below its chord on
[r_lo, r_hi], the mean of the chord values at ra and rb is the chord value at (ra + rb)/2, and the chord through
(r_lo, g0) and (r_hi, g1) lies above the chord of g. The weights 1 - f and f are in [0, 1].
(If r_hi = r_lo there is nothing to average: a program takes f = 0, that is the value g0.)

### 9.3 Bounds A and B: the volume at the lower radius (program 1)

Fix a block C, a frame, a box B and a row. Interval evaluation of the distance formulas of 6.2 over C x B gives
enclosures of |zeta - v|, |zeta - a'|, |zeta - e1|. The same formulas at r = r_lo (with the angles of B and all
a' in C) give lower bounds D_v, D_a, D_b of the distances from the point zeta0 = q + L r_lo d to v, a', e1.

**A. Closed form at the lower radius.**

Rows 0, 3, 5 (D = B(zeta, L r)). Let B1, B2 be the two balls of U, with radii R1, R2 (each is t or 1), and let
D1, D2 be the lower bounds above for their centres. Let rho0_lo = L_lo r_lo and rho0_hi = L_hi r_lo. Then on the
box

    W >= W_A := max( U_lo + max(0, omega rho0_lo^3 - J(rho0_hi, R1_hi, D1) - J(rho0_hi, R2_hi, D2) + T),
                     omega Ri_lo^3 + omega rho0_lo^3 - J(rho0_hi, Ri_hi, Di)  (i = 1, 2),      omega rho0_lo^3 ),

where U_lo is a lower bound of |U| on C (the closed form at t_lo and sig_lo, 6.5) and T is any number with
0 <= T <= |B1 n B2 n B(zeta0, L r_lo)| on the box (T = 0 is allowed; see B).

Proof. For fixed a' and direction, B(zeta, L r) contains B(zeta0, L r_lo) (Lemma 3). Apply Lemma 1 with
D0 = B(zeta0, rho0), rho0 = L r_lo in [rho0_lo, rho0_hi], and Lemma 2 for each lens: the radii are at most
rho0_hi and Ri_hi and the distance is at least Di.

Row 1 (D = B(v, L r)). L r >= rho_lo := L_lo r_lo, so D contains D0 = B(v, rho_lo).
- |D0 n B(a', t)| = J(rho_lo, t, t) <= J(rho_lo, t_hi, t_hi) by Lemma 3: the ball B(a', t) passes through v and
  grows with t.
- |D0 n B(e1, 1)| = J(rho_lo, 1, 1).
So W >= W_A with these two lenses, |D0| = omega rho_lo^3 and 0 <= T <= |B(a', t) n B(e1, 1) n B(v, rho_lo)|.

Row 4 (D = B(a', L r)). The same with D0 = B(a', rho_lo): |D0 n B(v, t)| <= J(rho_lo, t_hi, t_hi) (shift by -a':
a ball of radius t through the centre of D0), and |D0 n B(e1, 1)| <= J(rho_lo, 1, sig_lo).

Row 2 (U u D = B(v, R) u B(a', R) u B(e1, 1), R = L r > t). R >= R_lo := max(L_lo r_lo, t_lo) and the union grows
with R. |B(v, R_lo) u B(a', R_lo)| >= 2 omega R_lo^3 - J(R_lo, R_lo, t_lo). Lemma 1 with D0 = B(e1, 1):

    W >= 2 omega R_lo^3 - J(R_lo, R_lo, t_lo) + max(0, omega - J(1, R_lo, 1) - J(1, R_lo, sig_lo) + T),

0 <= T <= |B(v, R_lo) n B(a', R_lo) n B(e1, 1)|. Also W >= |B(v, R_lo) u B(e1, 1)| and W >= U_lo.

Row 6: unchanged (6.5).

In every row this is a bound of the void volume at the lower radius of the ray, for every a' in C and every
direction of B. Compared with 6.5, the ball is no longer shrunk by the angular half width eps of the box and by
the block: the direction and a' enter only through the two distances D1, D2.

**B. The triple term may come from an enclosing box.** Let B' be a box of the same block and frame that contains
B, that is r'_lo <= r_lo <= r'_hi and the angles of B lie in those of B'. Let T' be the lower bound of the triple
term that 6.5 computes for B': the triple intersection of the two shrunk balls of U* with the shrunk ball
B(z**', rr') (rows 0, 3, 5), with B(0, L_lo r'_lo) (row 1) or with B(a*, L_lo r'_lo - delta) (row 4), or of
B(0, R'_lo), B(a*, R'_lo - delta), B(e1, 1) (row 2). Then T = T' is valid in A for the box B.

Proof. The three shrunk balls of B' are contained, for every a' in C, in the three balls whose intersection is
bounded in A. For the two balls of U this is 6.5. For the third ball in rows 0, 3, 5: zeta0 = q + L r_lo d is a
point of B' (r_lo lies in [r'_lo, r'_hi] and the direction lies in the angular box of B'), and 6.5 shows that
B(zeta', |zeta' - q|) contains B(z**', rr') for every point zeta' of B' and every a' in C. For rows 1, 4, 2 the
third ball of B has the same centre as the one of B' (in row 4 it contains it by the shift delta) and a radius
that is not smaller, since r_lo >= r'_lo.

So a program may compute the triple term only in boxes above some size and pass it down. A smaller T only weakens
the bound. The condition is needed: B' must contain B. The triple term of a box that lies above B in radius is
not a lower bound for B.

**The bound at the lower radius.** W_lo of 6.5, computed for B itself, holds at all points of B, so also at
r = r_lo. Put W_0 = max(W_A, W_lo) where W_lo is computed, and W_0 = W_A elsewhere. Then W_0 is a lower bound of
W(a'; r_lo) for all a' in C and all directions of B.

### 9.4 Bounds C and D: growth along the ray and sub-boxes (program 1)

**C. Growth and chord.** Rows 0, 3, 5. Use Lemma 4 for U = B1 u B2, the apex q and s = L r. Let c_i^lo be a lower
bound of c_i and m_i^hi an upper bound of m_i over C x B (interval evaluation with s in [L_lo r_lo, L_hi r_hi],
the distance enclosures over the whole box, and |y_i - q|^2 from the table below), both clipped to [-1, 1], with
F_i = 2 where the enclosure of s h_i reaches 0. Put

    kappa = max(0, 2 pi (2 - f(c_1^lo, m_1^hi) - f(c_2^lo, m_2^hi))) (L_lo r_lo)^2.

Then for every a' in C, every direction of B and r_lo <= r <= r_hi:

    W(a'; r) >= W(a'; r_lo) + kappa L (r - r_lo) >= W_0 + kappa L_lo (r - r_lo).

Proof. For a fixed a' and direction, every sigma in [L r_lo, L r] belongs to a point of the box, so the enclosures
cover c_i and m_i at sigma, f(c_i, m_i) <= f(c_i^lo, m_i^hi) by the two monotonicities, and
sigma^2 >= (L_lo r_lo)^2. Lemma 4 gives the first inequality; the second holds because kappa >= 0 and L >= L_lo.

| \|y - q\|^2 for the centre y = | frames 0, 2 (q = v) | frame 1 (q = a') | frame 3 (q = e1) |
|---|---|---|---|
| v | 0 | t^2 | 1 |
| a' | t^2 | 0 | sig^2 |
| e1 | 1 | sig^2 | 0 |

Rows 1 and 4 (the centre of D is fixed): the same with m_i = 0, and c_i from (h_i, R_i) = (t, t) and (1, 1) in
row 1, (t, t) and (sig, 1) in row 4. Rows 2 and 6: kappa = 0.

Consequence. Let Phi be phi or psi_X and W1 = W_0 + kappa L_lo (r_hi - r_lo). For fixed a' and direction the
density is at most g(r) = Phi(W_0 + kappa L_lo (r - r_lo)), which is nonincreasing and convex in r (Fact 0; the
argument is affine and nondecreasing in r). So Lemma 5 applies with g0 = Phi(W_0) and g1 = Phi(W1), both rounded
up. If r_hi = r_lo, take g1 = g0.

**D. Sub-boxes.** Cut B into sub-boxes S = [ra, rb] x [angles of S] in any way. For a row let
- poss(S) = 0 if the conditions of the row fail on all of C x S for sure, else 1;
- Phi_S = psi_X if the condition for the extra void holds on all of C x S for sure, else phi;
- X: the value of the box B (X_Z with r_hi of B cut at the limit of the row; X_N of the block). psi_X increases
  in X, so the larger X of B is valid on S.

With g0 = Phi_S(W_0) and g1 = Phi_S(W1) of the box B (rounded up),

    I(C, B, row) <= sum over S of  m(S) Omega(G(rb, th_lo(S))) poss(S) (g0 - max(0, g0 - g1) f_S),
    f_S = ((ra + rb)/2 - r_lo)/(r_hi - r_lo)   (rounded down, clipped to [0, 1]; f_S = 0 if r_hi = r_lo).

Proof. On C x S the integrand of I is at most w_k/|k| 1{G(rb, th_lo(S)) > gam_k} poss(S) g(r) r^2 sin th (6.3, 6.4
and C). Integrate over r by Lemma 5, then over the angles, and sum over k.

W_0, T, kappa and X are computed once for B. A sub-box costs the distance enclosures (for the conditions), one
value of G and one table look-up. Any choice of the sub-boxes is valid, also an adaptive one steered by float
tests. The values poss and "for sure" of a box that contains S are statements about all points of the larger box,
so they are valid for S and may be reused.

With one sub-box (S = B), kappa = 0 and T from B itself, this is the bound of 6.4 with W_lo replaced by
W_0 = max(W_lo, W_A).

### 9.5 Bounds (W1), (W2), (W3) (program 2)

The same idea as A, with one choice made differently: the ball D0 has the same radius for all a' of the block.
Notation as in 9.1; the box is B = [r0, r1] x [th] x [ph].

**IN rows: bound (W1).** Put **s = L_lo r0** (any number 0 <= s <= L_lo r0 will do; the program uses the product
rounded down) and

    D0 = D0(a', th, ph) = B(q + s d, s),      z0 = q + s d.

Step 1. s <= L r for every a' in C and r >= r0, so D0 is inside D = B(zeta, L r) by Lemma 3, and W >= |U u D0|.

Step 2. By Lemma 1, with U = U1 u U2 the two balls of the class (centres c1, c2, radii p1, p2):

    W >= |U| + omega s^3 - J(s, p1, |z0 - c1|) - J(s, p2, |z0 - c2|) + |D0 n U1 n U2|.

Step 3. Each term is bounded separately on C x B (a sum of lower bounds is a lower bound):
- |U| >= U_lo, the closed form at (t_lo, sig_lo) of 6.5;
- omega s^3 is a number;
- by Lemma 2, J(s, p_i, |z0 - c_i|) <= J(s, p_i,hi, d_i,lo), where p_i,hi is the upper end of the radius on the
  block (t_hi or 1) and d_i,lo is a lower bound of |z0 - c_i| over all a' in C and all (th, ph) of the box;
- |D0 n U1 n U2| >= T_lo, see step 5.

So

    (W1)    W >= U_lo + max(0, omega s^3 - J(s, p_1,hi, d_1,lo) - J(s, p_2,hi, d_2,lo) + T_lo).

Step 4, the distances. The centres c_i are two of the three given points v = 0, a', e1, which have the roles
q, p, o in the frame (table of 6.2). For z0 = q + s d:
- role q: |z0 - q| = s.
- role p (p = q + L e): |z0 - p|^2 = s^2 - 2 s L cos th + L^2 = (L - s cos th)^2 + s^2 (1 - cos^2 th). It decreases
  in cos th for every L, so on the box it is at least its value at c = the upper end of cos th. For that c the
  minimum over L in [L_lo, L_hi] is gap^2 + s^2 (1 - c^2), gap = max(0, L_lo - s c, s c - L_hi).
- role o: with (o_u, o_w) the coordinates of o - q along e and f1 (table of 6.2),
  |z0 - o|^2 = (s cos th - o_u)^2 + (s sin th cos ph - o_w)^2 + (s sin th sin ph)^2.
  The lower end is the sum of the lower ends of the three squares, with intervals for cos th, sin th, cos ph on
  the box and for (o_u, o_w) on the block. On a block that does not cross x = 0, x/t and rho/t are monotone in x
  and in rho (d(x/t)/dx = rho^2/t^3, d(x/t)/drho = -x rho/t^3, d(rho/t)/drho = x^2/t^3, d(rho/t)/dx = -x rho/t^3),
  so their ranges are taken at two corners of the block.

Step 5, the triple term. Let d* be the direction at the centre of [th] x [ph], eps as in 6.5 (|d - d*| <= eps on
the box), and z* = q* + s d*(a*) the point for the block centre a* (q* = a* in frame 1, q* = q otherwise). Then
for all a' in C and all (th, ph) of the box

    D0 contains B(z*, rr),      rr = s (1 - eps) - c_z r0 delta - c_q delta,

with c_z = 1 in frames 0 and 1 and 0 otherwise, c_q = 1 in frame 1 and 0 otherwise (the number rr of 6.5).
Proof: the centre q + s d moves by at most
- s eps when d(a', th, ph) is replaced by d(a', th*, ph*);
- s |a'/t - a*/t*| <= s delta / t_lo <= r0 delta in frames 0 and 1, where the frame turns with a' (it is turned
  about e3 by the angle between a' and a*; for two vectors u, w one has |u/|u| - w/|w|| <= |u - w| / min(|u|, |w|),
  because the projection onto a ball is a contraction); nothing in frames 2 and 3;
- delta in frame 1, where q = a'.
Also U1 and U2 contain the shrunk balls U1*, U2* of 6.5. So

    |D0 n U1 n U2| >= |B(z*, rr) n U1* n U2*| >= T_lo,

and T_lo is computed as in 9.6 from the three radii and the three distances between z*, c1*, c2*.

The triple term of an enclosing box. Let B' be a box that contains B in all three coordinates; in particular
r0' <= r0. Then T_lo(B') may be used for B. Proof: s' = L_lo r0' <= s, so D0'(a', th, ph) = B(q + s' d, s') is
inside D0(a', th, ph) by Lemma 3, for every direction of B (which is a direction of B'). Hence
|D0 n U1 n U2| >= |D0' n U1 n U2| >= T_lo(B'). The condition r0' <= r0 is needed: the triple term of a box with a
larger lower radius, or of the ball D itself, is not a lower bound of |D0 n U1 n U2|. (Program 2 computes T_lo for
the box itself, or takes it from the parent box.)

**OUT and CUT rows.** The same identity with all three centres at given points, so no direction enters.

(W2), OUT at v (E1, frames 0 and 2). D = B(0, L r) contains D0 = B(0, s). U = B(a', t) u B(e1, 1). So

    W >= U_lo + max(0, omega s^3 - J(s, t_hi, t_lo) - J(s, 1, 1) + T_lo),   T_lo <= |B(0, s) n B(a*, t_lo - delta) n B(e1, 1)|.

(The lens of B(0, s) and B(a', t) has centre distance t.)

(W2), OUT at a (E2, frame 1). D = B(a', L r) contains D0 = B(a', s). U = B(0, t) u B(e1, 1). So

    W >= U_lo + max(0, omega s^3 - J(s, t_hi, t_lo) - J(s, 1, sig_lo) + T_lo),   T_lo <= |B(a*, s - delta) n B(0, t_lo) n B(e1, 1)|.

(W3), CUT (E1, frames 0 and 1). U u D = B(0, R) u B(a', R) u B(e1, 1) with R = L r >= R_lo. With
A = B(0, R_lo) u B(e1, 1) (closed form) and D0 = B(a', R_lo):

    W >= |A| + max(0, omega R_lo^3 - J(R_lo, R_lo, t_lo) - J(R_lo, 1, sig_lo) + T_lo),   T_lo <= |B(a*, R_lo - delta) n B(0, R_lo) n B(e1, 1)|.

OUT at e1 in E3. Here the new ball is B(zeta, 1): its radius is fixed and its centre moves, so the balls are not
nested along the ray, and four balls are involved. This row keeps the bound of 6.5.

In every row the bounds of 6.5 are also computed and the largest value is used.

Three points that the proof depends on.
- All four terms of Lemma 1 are for the same ball D0. The triple term is the only term that is added, so it must
  be a lower bound for D0 or for a smaller ball.
- In frames 0 and 1, L = t depends on a'. The ball B(q + L r0 d, L r0) is also inside D, but its radius varies on
  the block, and then the lens terms need the upper radius while |D0| has the lower one (this is the form of A).
  Taking s = L_lo r0 for all a' avoids two radii; it is allowed by Lemma 3.
- U_lo, the lenses and the triple term are bounded separately on the block and the box. This is valid. It loses
  when the block is large.

### 9.6 Lower bound of a triple intersection of balls (program 2)

Given balls B(c1, p1), B(c2, p2), B(cD, rD) and enclosures of the distances d12 = |c1 c2|, dD1 = |cD c1|,
dD2 = |cD c2|. Take the axis from c1 to c2 with coordinate x (x = 0 at c1). The point cD has coordinate
x_D = (dD1^2 - dD2^2 + d12^2)/(2 d12) and distance h = sqrt(dD1^2 - x_D^2) from the axis.
- The plane at x cuts B(c1, p1) n B(c2, p2) in a disc centred on the axis with squared radius
  A(x) = min(p1^2 - x^2, p2^2 - (x - d12)^2), and B(cD, rD) in a disc with squared radius B(x) = rD^2 - (x - x_D)^2
  whose centre is at distance h from the axis.
- A and B are concave in x. So on an interval [x_k, x_k+1] each is at least the smaller of its two end values.
- The area of the intersection of two discs is nondecreasing in both radii and nonincreasing in the distance of
  the centres (Lemma 2). So the triple volume is at least

      sum over k of (x_k+1 - x_k) Area(min(A_k, A_k+1), min(B_k, B_k+1), h_hi),

  with lower bounds of A and B at the nodes, an upper bound h_hi of h, and nodes inside the range where both
  discs exist for every admissible value of d12 and x_D. The program uses 16 equal intervals.
- Area of the intersection of two discs of radii a, b at distance h, for |a - b| < h < a + b:
  a^2 acos((h^2 + a^2 - b^2)/(2 h a)) + b^2 acos((h^2 + b^2 - a^2)/(2 h b)) - sqrt((a+b+h)(a+b-h)(h+a-b)(h-a+b))/2.
  A lower bound of acos(u) comes from a table: with COSLO[i] <= cos(pi i/M) (alternating series with remainder,
  M = 32768), any i with COSLO[i] >= u gives acos(u) >= pi i/M, because cos decreases on [0, pi]. The index is
  found from a start index of a second table or by bisection, and the inequality COSLO[i] >= u holds for the
  index that is returned. In the cases
  h <= |a - b| and h >= a + b the program returns pi min(a, b)^2 (rounded down) and 0.

(Program 1 uses the lower bound of the triple term described in 6.5.)

### 9.7 What a program does

For a block and a frame, any partition into boxes (6.7). For a box B:

1. Enclosures of the three distances over C x B; which rows are possible.
2. For each possible row, a lower bound of W on the box: W_lo of 6.5; W_A of A (program 1) or (W1), (W2), (W3)
   (program 2), with a triple term of the box or of an enclosing box; the largest of these. Program 1 computes
   W_lo of 6.5 only in the boxes where it computes a triple term, and uses W_A alone in the others (end of 9.3).
3. Program 1 only: kappa of C; g0 and g1 for phi, and for psi_X where the row has an extra void.
4. The bound of the row: program 1 adds the sum of D over sub-boxes; program 2 adds m(B) Omega Pi_hi as in 6.4.
   The class of the row gets 2 K2 times it (the factor 2 is the symmetry in ph, 6.2).

Rounding: W, kappa, f_S and triple terms down; lenses, g0, g1, X, m(S) and Omega up. Steering (which boxes to
split, where the triple term is computed, how deep the sub-boxes go) may use floats.

### 9.8 Values of the second release

The rule, the main term and the block size are those of section 8. Only the bound of the rejection term on a box
changes. The column "rejection" is the sum of the rejection bounds of the blocks; s is not the difference of the
two sums, because each block and class enters with max(0, main - rejection) (6.8).
(For program 2 the two rejection sums are the exact sums of the block bounds, 0.0053211015 and 0.0047262609,
rounded up; its logs print the floating point sums 0.0053211 and 0.0047262. For program 1 of the second release
the rejection sum is over the 15,880 class entries that were computed, exact sum 0.0042075818 rounded up. It is
not a sum over all entries, so it cannot be set against 0.0047263 of program 2; see below.)

| program | bound on a box | blocks | main cells | subcells | main >= | rejection <= | s >= |
|---|---|---|---|---|---|---|---|
| program 1, first release (rej3f.c) | 6.5 | 1/128 | 1/2048 | 1/4096 | 0.0158655 | 0.0058671 | 0.0102514 |
| program 2, first release (corner_rej2.c) | 6.5 | 1/128 | 1/4096 | 1/4096 | 0.0159784 | 0.0053212 | 0.0108702 |
| program 1 (rej3h.c) | 9.3, 9.4 | 1/128 | 1/2048 | 1/4096 | 0.0158655 | 0.0042076 (computed entries, see below) | 0.0113499 |
| program 2 (corner_rej2w.c) | 6.5, 9.5, 9.6 | 1/128 | 1/4096 | 1/4096 | 0.0159784 | 0.0047263 | 0.0113726 |

**Stated value: s >= 0.0113499**, the smaller of the last two rows. With beta_3 <= 0.6621691 this gives
gamma_3 <= 0.6621691 - 0.0113499 = 0.6508192.

Program 2 (program2/CHECK_W.md, program2/logs/):
- One run: 6,976 blocks, 12,549,092,109 box evaluations, box tolerance 2.5e-14, 16 slices in the triple term, no block
  with a failed enclosure. By class: E1 0.0058831, E2 0.0022345, E3 0.0032549.
- An exact rational re-sum of its block lines gives 0.0113726227 (program2/resum_w.py).
- The main terms of its blocks are equal bit for bit to those of corner_rej2.c in the first release. The sum of
  the rejection bounds is 0.888 times the earlier one.
- The value is 4.6 percent above 0.0108702.

Program 1 (program1/CHECK_H.md, program1/h/):
- Version rej3h-3, built with -DNTS=64. One run without a restart, 26 December 2026, 05:49:31 to 10:20:45 UTC,
  4 threads. The main term is the block file of the first release (cells 1/2048, blocks 1/128, 6,817 blocks with a
  positive main term, main >= 0.0158655). Subcells 1/4096, stopping tolerance 1e-9 (relative 0.01), box size
  0.015 below which a box is split only for the gain test, smallest radial width 0.001, triple terms computed in
  boxes above the size 0.05 with 64 slices and inherited below (B), sub-box depth 2 (D). 7,797,122,596 boxes.
  By class: E1 0.0059364, E2 0.0021982, E3 0.0032151.
- A block and a class together are a class entry. Of the 20,451 class entries with a positive main term, 15,880
  were computed and 4,571 were left out and count 0. The list of the entries to compute was fixed before the run
  from the rejection file of the first release: an entry is left out where that file has a rejection bound of at
  least 1.3 times the main term. Leaving an entry out is valid for any list: by 6.8 every block and class enters
  the sum with max(0, main - rejection) >= 0, so an entry that counts 0 can only lower the sum. The list only
  steers the work. The entries left out have main terms of 0.0003125 in all, and they count 0 in the first
  release as well.
- An exact rational sum of main - rejection over the computed entries gives 0.0113499414 (program1/combine.py,
  and again program1/h/rerun/count_entries.py).
- Every computed entry is below the entry of the first release (ratio 0.066 to 0.972, median 0.788). On the
  15,880 computed entries the sum of the rejection bounds is 0.0042076; the first release has 0.0053745 on these
  entries and program 2 has 0.0042836 (program1/h/rerun/p1p2.log).
- The value is 10.7 percent above 0.0102514.

The two programs differ in the main cells, in the boxes and in the bounds they use (9.3 and 9.4 against 9.5 and
9.6), so their values are not equal. The stated value is the smaller one.
