# A lower bound for the 3D tour constant from a table of ball counts and closed triples

Manan Gupta, December 2026. Computer-assisted, not peer reviewed.

**Result.** For the constant beta_TSP(3) of the shortest tour through random points in the unit cube
(E T(n) / n^(2/3) -> beta_TSP(3); page 12b of the table of optimization constants),

    beta_TSP(3) >= 0.6670.

The earlier bound is our own 0.6599094 (pair penalty with a potential that is linear in the distance to the
second nearest point). Simulations give about 0.6979, so the gap closes from 0.0380 to 0.0309. This is
a step of 0.007 in the third decimal, not a new method: see "Earlier work".

**How.** Every point gets a number f_c that depends only on the shells (10 radii, 0.50 to 1.20) of its three
nearest points, 286 classes, file tables/table_K10.txt. A tour is at least twice the sum of these numbers,
minus a penalty for every pair of points whose two numbers add up to more than their distance, plus a gain for
every closed triple (three points that are each other's two nearest), because a tour must leave out one edge
of such a triangle. The three expectations are finite sums of Poisson probabilities of unions of two and
three balls (NOTE_LOW.md sections 1 to 4), and for a monotone table they can be bounded from the right side
on cells with interval arithmetic (sections 5 and 6).

**Two pairs of programs, two tables.** The second pair was written separately, from the note and the table
files alone. The table with 6 radii (84 classes, tables/table_K6.txt) was the first one that was run and is
kept as a second row.

| table | | 2 sum pi f - Pair | G (closed triples) | total |
|---|---|---|---|---|
| 10 radii | pair 1 (pair1/paira.c, pair1/trib.c) | >= 0.6613396718 | >= 0.0056886342 | >= 0.6670283060 |
| 10 radii | pair 2 (pair2/k10/A2k.c, pair2/k10/B2k.c) | >= 0.6613422968 | >= 0.0056845135 | >= 0.6670268103 |
| 10 radii | float value (no proof) | 0.661343 | 0.005715 | 0.667057 |
| 10 radii | stated (the smaller total, rounded down) | | | **0.6670** |
| 6 radii | pair 1 | >= 0.6606178001 | >= 0.0054627782 | >= 0.6660805783 |
| 6 radii | pair 2 (pair2/A2.c, pair2/B2.c) | >= 0.6606204133 | >= 0.0054558254 | >= 0.6660762387 |
| 6 radii | float value (no proof) | 0.660621 | 0.005493 | 0.666114 |
| 6 radii | the smaller total, rounded down | | | 0.6660 |

The two pairs use different cells, different interval arithmetic and different upper bounds of the
intersection of three balls. One step of the bound of G (the position of the sides inside a box, NOTE_LOW.md
section 6, "second part") was found for pair 2 and then also built into pair 1. Pair 2 has one more step
that pair 1 does not have (boxes cut by the triangle inequality, + 0.0000104, total 0.6670372335); the stated
value does not use it.

**Unions of three balls.** Program B uses that the volume of the union of three balls does not decrease when the
distances between the centres grow. This is proved in UNION3.md, with all degenerate cases. The statement is known
(B. Csikos, Discrete Comput. Geom. 20 (1998), 449-461; for three balls in R^3 also a case of a theorem of Bezdek
and Connelly); those papers were not read for this work. Without this fact, at boxes down to 1/320, G drops from
0.0056242 to 0.0052441 (logs/trib_K10_nothm_3_4_1e-9.log), so the value 0.6670 needs it; without it the total
stays above 0.6665.

## Earlier work

All ingredients come from work on the planar constant (page 12a of the table of optimization constants):

- the Lagrangian bound with a penalty for every pair and the Mecke formula: W. Kirschenman;
- the extra term for the edge that a tour must omit from each of a family of disjoint triangles: D. O'Keefe;
- closed triples as that family, with potentials that depend on the third neighbour: O. B. Kir and B. Cetin;
- a potential that is a step function of a neighbour distance: the Lean proof of the planar bound by
  D. O'Keefe.

What is done here: the same scheme in three dimensions, with a table over the shells of three neighbours, the
monotone-table argument that makes the cell bounds valid, and the interval programs for unions of three
balls. Full references: NOTE_LOW.md, section 0 and the list at its end.

## Files

- NOTE_LOW.md: statement, proof, the rules for the programs, tests, runs, comparison of the two pairs.
- UNION3.md: the proof about unions of three balls (float check: pair1/union3_check.py, logs/union3_check.log).
- tables/table_K10.txt: the table (sha256 74ca8474...). tables/table_K6.txt: the coarser table (sha256
  f9f4b43d...). tables/table_K2.txt: a small table (2 radii, 10 classes) for the tests by direct enumeration.
- pair1/: first pair of programs with its tests (README.md there).
- pair2/: second pair of programs with its own note NOTE_A2B2.md, tests and logs (README.md there); pair2/k10/:
  its programs and logs for the table with 10 radii.
- logs/: runs and tests of pair 1, all made with the sources of this folder.
- rerun/rerun.log: both pairs built and run again from this folder (CHECK.md).
- float/: the float programs that found the tables and estimate V(f) (formula.py, fitformula.py, mkfrozen.py,
  torus_eval.py), with their logs. Not part of the proof: the proof only reads the table.
- CHECK.md: the commands. SHA256SUMS: sha256 of every file of this folder.

## What is not claimed

- Not peer reviewed.
- Float values (marked as such) prove nothing.
- The table is not optimal. Float fits of tables of the same kind with 10 radii reach 0.66707, and a free
  function of the three distances in place of a table is estimated at 0.6677 with a noise of 0.0003 (float):
  what is left in this scheme is in the fourth decimal.
