# Hexagonal columns for the 3D tour bound: check of the text, and the second program

**STATUS (25 Dec, 23:50Z).**
- **Added 26 Dec: the restricted rule at 27 cells (colnext.c), section 4 below: CERTIFIED g* <= 0.8778804252**
  (buffer 4, lag 7, five bins, list of 32,156 classes; 111,851,324,388 allowed post-decision states, all
  checked; 2,570,901,606 stored numbers). The value of the first program for this setting: 0.8778765895. The
  rest of this status block is the record of 25 December for 12 cells and is unchanged.
- **Text (../NOTE.md in its 12-cell version of 25 December; the parts added later for 27 cells are not covered
  here): VERDICT CORRECT.** Read line by line; four small notes
  below, none touches the proof.
- **Second program (colcert.c), full run of the main setting: CERTIFIED g* <= 0.8895612960**, so
  beta_TSP(3) <= 0.8895613 by this program (12 cells, a = 17/10, B = 4, lag 6, bin edges 0.3, 0.8, 1.6 mean
  gaps). The first program gives 0.8895530906 for the same setting. Difference 8.2e-6; it comes from the two
  different upward roundings of the table, see below. **The weaker of the two is 0.8895613** (published with
  square columns 0.8940129; -0.0044516). The second program also agrees with the comparison numbers of the text
  (section H8) to 1e-5 on the small settings.
- **Run plan (20:00Z).** The parameters of the main run are now named in the first program's result file (read
  for the parameters only, values not opened): a = 17/10, 12 cells, B = 4, lag 6, bin edges 0.3, 0.8, 1.6 mean
  gaps. My command: `colcert h2 289 100 4 6 64 80 1600 4 24 64 128 3e-7`. It is queued and starts by itself when
  the corner run ends (expected about 21:25Z); then the three-bin case (edges 0.4, 1.2) at the same width.
  Said openly: I have already seen the first program's three-bin values (0.8938609 at a = 8/5, 0.8920746 at
  a = 17/10) in a status note. I had not seen its four-bin value when my run started.
  At 21:23Z, 16 minutes after the start of my run, a status note of the first program gave me its
  four-bin float bracket [0.8895513, 0.8895530]. My program and command were fixed before that (sha256
  e64ca4f7...3042e, started 21:07:10Z) and are unchanged, so the run is still a separate computation; but my value
  is no longer formed without knowing theirs.
  At 21:38Z a second note gave me its certified value 0.8895530906. My run was at sweep 20 then, float
  bracket [0.889545281, 0.889576495] (log time 1747 s).
- **Main run, result (23:46Z).** `colcert h2 289 100 4 6 64 80 1600 4 24 64 128 2e-6 40`, 4 threads, program
  sha256 e64ca4f7...3042e, started 23:09:38Z, 2,215 s. Log: logs/main_4bins_a17.log. Last lines:

      sweep 27: residual in [0.889559421, 0.889561391]  (2119 s)
      final pass: residual in [0.8895596317, 0.8895612960], bad entries 0, threads in a wrong rounding mode 0, sweeps 27
      CERTIFIED  g* <= 0.8895612960

  - 1,427,963,904 post-decision states in 50 patterns (5.72 GB per table, two tables), 329 multisets, 11,610
    lattice radii. Bin weights 0.2591818, 0.2914893, 0.2474324, 0.2018965 (sum 1).
  - **Comparison with the first program** (its RESULT.md and notes, opened only after the line above existed
    in my log, except for what is said under "Run plan"): 0.8895530906 against my 0.8895612960, mine higher by
    8.2e-6. The same sign and size as on the 12-cell test of section 0a (+7.8e-6 at n = 64).
  - Where the difference sits: single table entries at the main setting (one gap; first program's values from
    its notes, mine from `DUMPF`):

    | cells, bin | first program | colcert | colcert higher by |
    |---|---|---|---|
    | 0, 0, bin 0 | 0.278412721 | 0.278443039 | 3.0e-5 |
    | 0, 0, bin 3 | 0.953031173 | 0.953043141 | 1.2e-5 |
    | 0, 1, bin 0 | 0.570596951 | 0.570608315 | 1.1e-5 |
    | 0, 11, bin 0 | 0.981874541 | 0.981879812 | 5.3e-6 |
    | 3, 7, bin 0 | 1.392368995 | 1.392373010 | 4.0e-6 |

    Both are upper bounds of the same integrals on a lattice of 64; colcert rounds the four edge variables one
    by one and loses a little more. Same picture as at a = 8/5 in section 0a.
  - So the two programs do not print the same number, and they should not; each is a valid upper bound if its
    program is right. A statement should use the larger one, 0.8895613.
- **First attempt, no result (my mistake).** Started 21:07:10Z with tolerance 3e-7, stopped by me at 23:09Z
  after 80 sweeps without a certified line. The float bracket stops narrowing at about sweep 30 (width 1.5e-6),
  so that tolerance is never reached and the program never came to its certifying pass. The rerun above uses
  tolerance 2e-6; the certifying pass is valid for any table, so the stopping rule does not matter for the
  bound. Log: logs/main_4bins_a17_tol3e-7_stopped.log.
- Three-bin run at the same width (edges 0.4, 1.2): started 23:46:32Z, result to follow here.

## 0. Check of the text

Read against the published buffer note (sections 1 to 6), which it changes in four places.

| part | what I checked | result |
|---|---|---|
| H1 cells | s^2 = 2 sqrt(3) a^2/9; the six vertices; R_k has vertices 0, s e_k, -s e_{k+2}, s e_{k+1}; the three rhombi have their 120 degree corner at the centre and fill H; a cell has area w^2 sqrt(3)/2 = a^2/C | correct |
| H2 tiling | a point of H(m, r) has the stated coordinates; every hexagon that meets the square has 0 <= m < M and 0 <= r < R (both ends, both parities of m); M <= L/(3s/2) + 7/3 and R <= L/(sqrt(3) s) + 5/2, so M R = L^2/a^2 + O(L) | correct |
| H2 snake | consecutive columns have centres at distance sqrt(3) s in both cases (the step to the next m is (3s/2, +-sqrt(3) s/2)); lateral distance of two points at most sqrt(3) s + 2 s < 4 s; n steps apart: (n sqrt(3) + 2) s | correct |
| H2 slab | a tour through a larger finite set, with the other points skipped, is not longer; the columns hold independent Poisson processes with uniform lateral law on H | correct |
| Lemma H2.1, Prop. H2.2 | joins at most 4 s + d + d'; empty columns; closing edge; M R lam = L^2 + O(L) | correct |
| Lemma H3.1 | a parallelogram is the affine image of the unit square with constant Jacobian, so the two coordinates are independent and uniform | correct |
| H4.2 table of X_0, X_1, X_2 | all three cases recomputed from the definition of the cells; the three variables use disjoint sets of sigma, tau, sigma', tau', so they are independent; (H4.1) follows from e_0 . e_1 = -1/2 | correct |
| **Lemma H4.2 (convexity)** | f is the norm of a vector that is affine in all variables. The two-point step needs only convexity in each variable separately and independence. The 120 degree angle enters only in the value at a node | correct |
| H4.3, third consequence | Hnu(\|Delta\|) is convex in Delta (an integral of norms of (Delta, z)) and nondecreasing in r | correct |
| H4.4 heights | weights th_0, th_1 recomputed from mass and first moment; tail atom and eps | correct |
| H4.4 lateral, grid in r | two-point laws for a uniform and for the density 1 - \|t\| with the kink at a node; Hnu(r_node) <= Hnu(rup) <= chord | correct (note N2) |
| H5 | 2 s in place of sqrt(2) a; the rest is the note | correct |
| **H6 (order 6)** | rho is the rotation by 120 degrees (e_m -> e_{m+1}), cell (k,i,j) -> (k+1,i,j). sig is the reflection in the line of e_2 (e_m -> e_{1-m}), cell (k,i,j) -> (-k,j,i). They generate a group of order 6; k = 0, i <= j meets every orbit (for G = 2 the orbits are {0,4,8}, {3,7,11} and the other six cells) | correct |
| H6 storage rule | it is a choice of e; the check runs over all post-decision states | correct |

Numerical checks of my own:
- **The six maps on my table.** colcert computes all 144 ordered pairs of cells without any symmetry. In that table
  F(g c, g c'; word) = F(c, c'; word) for the six maps, all pairs and all words up to 5e-14 (47,520 comparisons),
  and F(c, c') = F(c', c) up to 4e-14. For the map (k,i,j) -> (k,j,i), which is not one of the six, the largest
  difference is 0.82. So the claim "isometries that map cells onto cells" in H4.1 holds, and the test can tell.
- **Cells.** The cells of colcert are those of H1 with the same index (written before the text was posted, then
  compared: same three rhombi, same order of i and j).

Notes (none is an error of the proof):
- **N1.** H1 gives G, B, DM and NB of the result, but not a and not the bin edges. They belong in H1 (or the status
  lines), since the result depends on them.
- **N2.** H4.4, step 3: the grid in r must reach the largest rounded-up radius. Two opposite corners of H are nodes,
  at distance exactly 2 s, and r_node is rounded up. A program must stop if a radius falls outside the grid.
- **N3.** H6, sizes: the numbers depend on how a post-decision state is stored. With the smallest description (the
  set of lags of the current point and the B - 1 buffered points, which of them is current, their cells, the bins
  above the oldest of them) there are 1.43e9 post-decision states for C = 12, B = 4, DM = 6, NB = 4, and a quarter
  of that under the storage rule.
- **N4.** H4.1 says a program may compute one pair of cells in each class. That is the one place where a program
  would rely on the maps being symmetries (the storage rule does not). It is correct (see the check above), but a
  program that uses it should say so.

## 0a. Second program against the numbers of the text (H8)

| setting | first program (text) | colcert, n = 32 | colcert, n = 64 |
|---|---|---|---|
| 3 cells, B = 2, DM = 3, three bins | 0.9458992 (NT = 32) | 0.9460222 | 0.9458046 |
| 12 cells, B = 3, DM = 4, three bins | 0.9056950 (NT = 64) | 0.9057606 | 0.9057028 |

| table entry (a = 8/5, 12 cells, one gap) | text, NT = 64 | colcert, n = 64 |
|---|---|---|
| cells 0, 0, bin 0 | 0.271786047 | 0.271813764 |
| cells 0, 0, bin 2 | 0.910537204 | 0.910548595 |
| cells 0, 1, bin 0 | 0.541854570 | 0.541865339 |
| cells 0, 11, bin 0 | 0.926579771 | 0.926584720 |
| cells 3, 7, bin 0 | 1.312168390 | 1.312172163 |

- Both are upper bounds of the same numbers, so they need not be equal. colcert replaces the four edge variables
  one by one; the first program replaces three combined variables, which loses a little less at the same lattice.
  The differences fall by 4 when the lattice is halved (0.9460222 -> 0.9458046; 0.9057606 -> 0.9057028), and the
  extrapolated values are 0.94573 and 0.90568, below both programs. The text gives 0.90568 for a float solver and
  0.94563, 0.90555 for the simulation of the policy.

## 1. What exists

- `colcert.c`: the second program. Written from sections 1 to 6 of the published buffer note (tsp/buffer/NOTE.md of
  the 3D repository) alone. I have not read any existing buffer program (neither of the two published ones, nor
  the ones of the hexagon study).
- `ref.py`: a separate small solver (plain form of inequality (5.1), states before the decision, only the states
  that can be reached from the start states) and a simulation of the resulting rule on a Poisson column with the
  true geometry and true distances. Float, small settings only.
- `fcheck.py`: single table entries against a direct numerical integration over the true cells.

The core (states, check, tables for parallelogram cells) was written before the text was posted, from the
published note and one line of the stage A report ("3 rhombi, each cut in 4"). After reading the text I added the
general number of cells 3 G^2 and compared the cells: they are the same, with the same index.

## 2. How the program works (differences from a program that follows the note literally)

- Rounding mode upward everywhere; own interval code; own exponential (alternating Taylor sums, then squaring).
- **Cells are parallelograms**: a uniform point of a cell is corner + s e1 + t e2 with s, t independent and uniform
  on [0, 1]. The edge length sqrt(X^2 + Y^2 + Z^2) is the norm of a vector that is affine in each of the four
  variables s, t, s', t' of the two cells, so it is convex in each of them separately, and they are independent.
  This is all that Way 1 of section 4 of the note uses. So each of the four variables is replaced by its two-point
  laws on a lattice of n intervals (weights 1/(2n), 1/n, ..., 1/n, 1/(2n), exact in binary for n a power of two).
- All corners and edges are lattice vectors, so the lateral difference lives on a lattice and its squared length
  is (i^2 + q i j + j^2) delta^2 with integers i, j (q = 0 for squares, q = 1 for the hexagon). The program first
  bounds H(m) = E sqrt(m delta^2 + Z^2) for every needed integer m and every multiset of bins, then sums over the
  lattice.
- Heights as in Way 1 of the note (two-point laws on a lattice of step 1/(T lam), last bin cut and bounded by the
  Lipschitz property).
- **No symmetry is used anywhere**: the table is computed for all ordered pairs of cells, and the table e is
  stored for all post-decision states (so neither H4.1's classes nor the storage rule of H6 is used).
- The lateral part differs from the first program: four edge variables (first consequence of Lemma H4.2) instead
  of three combined ones, and no grid in r (the lateral nodes lie on a lattice, so H is computed at the exact
  lattice radii).
- The value iteration uses two tables (new = T(old) - constant). A first version updated one table in place; it
  did not converge on two small settings (it still printed a valid but poor bound), so it was replaced.
- The check is done in post-decision form (Remark 6.1 of the note). A post-decision state is: the set of lags of
  the current point and the B - 1 buffered points (lag 0 is among them), which of them is current, their cells, and
  the bins of the gaps above the oldest of them. Buffered points have lag at most DM - 1, so the set is closed
  under the steps, and it contains the post-decision states of the start states.
- The final pass runs with the table fixed and refuses to print a bound if an entry of e is negative or not
  finite, if a value is not finite, or if a thread is not in rounding mode upward.

## 3. Tests on small settings (logs/)

| setting | colcert | reference (ref.py, same table) | simulation of the rule |
|---|---|---|---|
| square 2 x 2, lam = 2.56, B = 2, DM = 3, bins 0.4, 1.2, n = 64 | 0.9463079 | 0.9463077 | 0.9466 (4e5 steps, +-0.0007) |
| square 2 x 2, B = 3, DM = 4, bins 0.8, n = 32 | 0.9338625 | 0.9338623 | 0.93370 (2.4e7 steps, +-0.0001) |
| hexagon 12 cells, B = 2, DM = 3, bins 0.4, 1.2, n = 32 | 0.9252289 | 0.9252287 | 0.92519 (1.6e7 steps, +-0.0001) |
| hexagon 12 cells, same, n = 64 | 0.9251729 | | |
| hexagon 12 cells, B = 3, DM = 3, one bin, n = 32 | 0.9478560 | 0.9478558 | 0.94761 (3e6 steps, +-0.0002) |

- The published values for the square 2 x 2 setting are 0.9462846 and 0.9462704 (two programs) and 0.94619
  (simulation). colcert gives 0.9470192, 0.9464501, 0.9463078 for n = 16, 32, 64: the differences fall by 4 and
  point to 0.94626.
- Table entries against direct integration (midpoint rule on the four edge variables, extrapolated; Gauss rules
  for the heights), 14 entries: the table is above by 3e-5 to 2.3e-4 for n = 32 and by 9e-6 to 6e-5 for n = 64.
  Never below.
- The simulation uses its own description of the hexagon and its cells in Cartesian coordinates; all its states
  were in the reached set.

**Deliberate errors** (env BUG; the program then prints "NOT A CERTIFICATE"; logs/deliberate_errors.log):

| error | seen by | value |
|---|---|---|
| 1: bins of a step read in reversed order | reference: 0.9531 against 0.9339 (square, B = 3). **Not seen with B = 2**, where the two orders give the same multiset; this is why the tests include B = 3 | caught |
| 2: bin probabilities in the wrong order | reference: 0.9756 against 0.9339 | caught |
| 3: lateral weights too small | table entries below direct integration by 0.25 to 2.0 | caught |
| 4: wrong edge vector in the third rhombus | table entries above direct integration by up to 0.175 (normal: up to 2.3e-4) | caught |
| 5: all mass of a height interval at its lower end | table entries below direct integration by 1e-4 to 4e-3 | caught |

Not done yet: the full run.

## 4. The restricted rule at 27 cells: colnext.c (26 December)

colnext.c is colsym.c with two additions: a set of allowed states built from a list of classes (NOTE.md, section
H9, parts A1 to A3) and storage of the table e by classes of words (part A5). The table of step lengths and the
interval code are the text of colcert.c. Not peer reviewed.

| | |
|---|---|
| setting | 27 cells, a = 17/10, buffer 4, lag 7, five bins with edges 20, 48, 88, 144 (units of 1/80 mean gap), lateral lattice 64, heights cut at 1600 steps |
| list | list27/allow_L7b5_200.txt, 32,156 classes, sha256 27074fa3...f9f28c (list27/LIST.md) |
| allowed set | 210,468 words in 27,989 classes; 95 patterns, 93 not empty |
| **allowed post-decision states** | **111,851,324,388** (= 210,468 x 27^4) |
| **stored numbers** | **2,570,901,606** (one per class of words and smallest pair of cells; 6 maps, 126 smallest pairs) |
| table e | float value iteration on the allowed set, 26 sweeps, 8,250 s, last interval [0.877879029, 0.877880469]; file of 10,283,606,424 bytes, sha256 804c8674...0367a5, not in the folder (list27/table_e.sh, table_e.log) |
| check at every state | `LUMP=1 ALLOW=allow_L7b5_200.txt LOADE=e_big27.bin CKPT=ckpt.txt BLOCK=1000000000 colnext h3 289 100 4 7 64 80 1600 5 20 48 88 144 0 0` (list27/run.sh) |
| time | 26 Dec 2026, 11:04:00 to 14:20:32 UTC; 11,792 s on 4 threads (table of step lengths 60 s; 168 blocks) |
| memory | one table of 10.28 GB read from the file; a second table of the same size is allocated and never touched (machine with 15 GB) |
| index test before the check | 2,015,806 places read for next states a second way, 0 errors |
| states checked | 111,851,324,388 of 111,851,324,388; bad entries 0; threads in a wrong rounding mode 0; exit 0 |
| left side of (A3) | in [0.8778792037, 0.8778804252] |
| **value** | largest block value 0x1.c1798b0761518p-1 = 0.877880425120255658...; **g* <= 0.8778804252** |
| source | colnext.c, sha256 90ee1f75...ef5a713, built with `gcc -O2 -fopenmp -frounding-math -D_GNU_SOURCE` |
| logs | list27/cert27.log, list27/ckpt.txt (the 168 blocks), list27/reread.log |
| first program, same setting | g* <= 0.8778765895 (program1/hexlist.c, logs in program1/list27/), 3.8e-6 lower |

**Tests of the additions.**

- Without a list colnext.c prints the digits of colsym.c (27 cells, buffer 3, lag 4, two bins: 0.9078478549,
  with and without storage by classes).
- The simple rules of colnext.c (options WT, SB, SEC: a limit on the bins below the oldest buffered point)
  against refnext.py, a slow reference with states as tuples, one number per state and no symmetry: 14 small
  cases, with and without storage by classes; same numbers of states, every reference value inside the interval
  of the program (list27/reference_simple_rules.log).
- The option ALLOW against the simple rules: a list written by mklist.py for a simple rule gives the same
  states and the same digits as the rule itself (for example 708,588 states and 0.9156342305 for the quick test
  of ../README.md). refnext.py does not read lists, so ALLOW is covered through this comparison.
- Deliberate index errors (BUG=6, 7) are caught by the index test; with any BUG no bound is printed.
- The file of finished blocks, read again by a separate script: 168 lines, every count equal to the length of
  its block, sum 111,851,324,388, largest value as above. Read again by the program: all 168 blocks taken from
  the file, same last lines (list27/reread.log).

**Options of colnext.c.** Arguments: `GEOM LAMNUM LAMDEN B DM NLAT T ZT NB E_1 .. E_{NB-1} [tol [maxsweeps]]`.
Environment:

- used by the check: `LUMP=1` (storage by classes), `ALLOW=file` (list of classes), `LOADE=file` (table read
  from a file; with maxsweeps 0 the run is the check only), `CKPT=file` (finished blocks), `BLOCK=n` (states in
  a block, default 1e9), `ITEST=n` (size of the index test, default 1e6);
- float stage only (no bound is printed with them, or they do not enter the check): `NOFINAL`, `DUMPE=file`,
  `SIM=n`, `SIMOUT=file`, `DISK=file`, `INPLACE=1`, `QSTEP=x`, `COUNT=1`, `WT`, `SB`, `SEC` (simple rules),
  `BASE=l`, `DUMPF`, `TABLEONLY`;
- tests: `BUG=1..7` (deliberate errors; then no bound is printed).

**Points of a reading of the source that were not worked in** (the source was not changed after the run, so
that the logs belong to exactly this file; none is an error of the bound):

1. The head comment still calls the program a tool of the float stage, the usage line and the banner of the log
   name colcert, and the options are not listed in the source (they are listed above).
2. Build line: the run used `-O2 -fopenmp -frounding-math -D_GNU_SOURCE`. With gcc 13.3.0 the full line of
   ../README.md gives the same binary file.
3. File of finished blocks: no version of the program in its first line; the lines are taken as written (the
   file is kept with the log); after a cut-off last line the next line is written onto the fragment, and one
   more start then refuses the file (safe; the fragment has to be cut away by hand); the count of a line is not
   tested against the length of its block when the file is read (the total is tested against the number of
   allowed states at the end); the 64-bit sum of the table uses (place << 32) in its key, which is one to one
   only below 2^32 places (the run has 2,570,901,606).
4. The value is printed with %.10f. This is rounded up only because the C library follows the rounding mode
   (upward at that point). The exact value is the largest hexadecimal float of ckpt.txt, given above with a
   decimal rounded up by hand.
5. With maxsweeps 0 the second table is still allocated.
6. The list is read up to the first line that is not three integers; the rest would be ignored without a
   message. (The list of the run has 32,156 lines and the program reports 32,156.)
7. With maxsweeps 0 the test "places decoded to another place" has nothing to test; the check does not use that
   decoding.

**Not done.** The table e was not made a second time, so it is not known whether a new value iteration gives
the same table bit for bit (any table gives a valid value). The table of step lengths is the one of the earlier
runs and was not checked again. No simulation of the certified rule with true distances at 27 cells (the float
stage gives a mean table cost of 0.877889 per step on 10^9 simulated steps, list27/table_e.log).
