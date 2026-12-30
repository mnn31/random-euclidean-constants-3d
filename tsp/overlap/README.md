# Lower bound for the 3D Euclidean travelling salesman constant: beta_TSP(3) >= 0.6694

Manan Gupta, 30 December 2026. Computer-assisted, not peer reviewed.

    beta_TSP(3) >= A - P + G >= 0.6603209613 + 0.0091585788 = 0.6694795401,     stated: beta_TSP(3) >= 0.6694.

Each of the two numbers A - P and G is bounded by two separately written programs; the weaker value of each pair is
used. (Three of the four programs use versions of one header for the basic interval operations; program 1 for G has
its own.) All four programs, their logs and their part lines are in this folder, and one script adds all part lines
again in exact fractions.

Normalisation: L_n is the length of the shortest tour through n independent uniform points of [0,1]^3, and
L_n / n^(2/3) -> beta_TSP(3).

## Where this stands

- Lower bounds with a public proof before this one: 0.646287 (Beardwood, Halton, Hammersley 1959), 0.6599 and 0.6670
  (our earlier bounds; the second uses ideas of O. B. Kir and B. Cetin and of D. O'Keefe), 0.6671 (T. Coleman 2026),
  and the preprint of L. Eriksson (next item), whose number we did not check.
- The page of the constant (constant 12b in the repository of optimisation constants, read on 30 December 2026 at
  its commit fb28f7f) has 0.6671 (T. Coleman) as its largest lower bound.
- L. Eriksson claims 0.6686233 in a preprint of 27 December 2026 (triangles that may overlap; with its proof, not
  peer reviewed, not on the page of the constant). The bound here is above it by about 0.0008 **and rests on his
  lemma** (see Credit).
- **A larger claim exists: 0.6739688, announced by O. B. Kir and B. Cetin on 29 December 2026. Its proof and
  programs are not public** (the authors write that they expect to publish them in January 2027). The pull request
  that proposed the announced numbers for the page of the constant (number 1687) was closed on 30 December 2026
  without being merged: the page takes a bound only with a public proof or certificate. The bound here is below
  that claim. As far as we know on 30 December 2026 it is the largest lower bound whose proof and programs are
  public.
- Simulated value of the constant: about 0.698.

## Credit

Most of the method is not ours (PROOF.md, first section and section 13, with the references):

- the pair penalty: W. Kirschenman;
- **the deletion lemma for cycles with different greatest edges, triangles that may overlap, a family with one
  triangle for each longest side, and the step from forests to tours: L. Eriksson**;
- anchored triangles: T. Coleman; closed triangles and potentials on the three nearest points: O. B. Kir and
  B. Cetin; the argument for triangles without common edges: D. O'Keefe.

Ours: the potential as a table over the shells of the three nearest points; the lens rule for the apex of a
triangle; the class rule with the exact joint law of the three corners; the programs.

## What we read and what we did not

- Read by us (25 to 30 December 2026): the preprint of L. Eriksson (version 1; his statements and
  proofs that are used here; his numerical evaluation was not checked); the announcement of Kir and Cetin (its
  public text: statements and fingerprints, nothing else is public); the pages of the constants 12a and 12b in the
  repository of optimisation constants and its pull requests 1588 (Coleman) and 1687 (the announcement).
- Not opened for this note: the works of W. Kirschenman, of Kir and Cetin (November 2026), of D. O'Keefe and the
  certificate of T. Coleman. We know them through their entries on those pages and through our earlier note, and
  every statement taken from them is proved again in PROOF.md (sections 1 to 4), so nothing here rests on them
  unread. Their numbers and programs were not checked by us.
- Not read: Csikos 1998 and Capoyleas-Pach 1991 (the monotone volume of unions of balls); of Bezdek-Connelly 2002
  we saw only extracts of the introduction. They enter one rule, (R1) of PROOF.md section 9, which only program 1
  for G uses; the stated bound takes G from program 2, which does not use that rule. The classical papers
  (Beardwood-Halton-Hammersley, Bertsimas-van Ryzin, Percus-Martin) are cited for their numbers and were not
  opened.

## The bound in one paragraph

Every point p gets a number phi_p = f(shells of its three nearest points), from one table f of 1771 values. For
every tour, length >= 2 sum phi - (sum over pairs of (phi_p + phi_q - |pq|)_+) + (credits of triangles) - 2 max f.
The credit of a triangle is the least of its three pair terms; Eriksson's lemma allows all triangles of a family in
which no two have the same longest side. The family used here: for every pair y, z the point x with the least
longer arm, if both of its distances to y and z are below |yz|. In the limit: beta_TSP(3) >= A - P + G with three
numbers that are integrals over a Poisson process; each is bounded by programs with interval arithmetic.

## The numbers

| number | program 1 | program 2 | weaker value |
|---|---|---|---|
| A - P | >= 0.660521768298 (AP_program1) | >= 0.6603209613 (AP_program2) | 0.6603209613 |
| G | >= 0.0091742190 (G_program1, box side 1/320) | >= 0.0091585788 (G_program2) | 0.0091585788 |
| A - P + G | >= 0.6696959873 | >= 0.6694795401 | **0.6694795401** |

## Files

| file or folder | what |
|---|---|
| PROOF.md | the whole argument, self-contained: sections 0 to 7 mathematics, 8 and 9 the rules of the programs, 10 the numbers, 13 prior work and larger claims |
| SPEC.md | what the two programs for G compute (written before the programs; program 2 was written from it alone) |
| table_K20_ov.txt | the table f: 20 radii, 1771 values in thousandths (sha256 135e066f13c7dabf58c3689afdc5aa33a6ba462a4616a87628834348f836b706) |
| G_program1/ | program 1 for G (O1.c): sources, log and part lines, float tests |
| G_program2/ | program 2 for G (ovl2.c): sources, the note with its box rule (NOTE2.md), output and part lines, tests |
| AP_program1/ | program 1 for A and P (ap.c): sources, proofs of its steps, log and part lines |
| AP_program2/ | program 2 for A and P (paira.c): sources, method, log and part lines |
| readd.py | adds the part lines of all four programs again in exact fractions, compares with the printed results, and tests the stated bound |
| STATED_BOUND.txt | the stated bound, read by readd.py |
| sim/ | float simulation (not part of the proof) |
| LICENSE | MIT |
| SHA256SUMS | sha256 of every file of this folder |

## How to check

1. Read PROOF.md.
2. `sha256sum -c SHA256SUMS`
3. `python3 readd.py` (Python standard library only; a few seconds). Last line: "ALL TESTS HOLD".
4. Run the programs again (gcc 13.3.0 with OpenMP): AP_program1/run_ap.sh (11 seconds), G_program1/run_o1.sh
   table_K20_ov.txt 16 (4 hours 39 minutes on 4 cores; with 8 in place of 16 the coarser run, 44 minutes), AP_program2 (about 2 hours, see its README), G_program2/run2.sh (about
   2.9 hours). Work in a copy of the folder and delete the old logs and part files first; otherwise the programs go
   on from the finished runs. The part lines of a new run are the same bytes (their order in a file can differ).
5. Short tests (each a few seconds to a minute): AP_program1/run_ap.sh in a copy without its run folder gives the same
   part lines and the same result; the point values of H of program 1 (G_program1/tests/TESTS.md, first table) and the
   intervals of program 2 at the same triangles (G_program2/tests2.txt, first part) come out again as listed.

## What is not done

- No formal verification (for example in Lean).
- Not peer reviewed.
- The table file and seven source files carry, in comments, names of earlier working files that are not in this
  folder (SPEC.md is here; "N1b.c", "A2 and B2", "W3", "NOTE_LOW.md" and a path before "SPEC.md" are not). The files are
  left as they ran, because their check sums are in the logs.
