# Bounds for four three-dimensional random Euclidean optimization constants

Manan Gupta, 24 December 2026, bounds improved 25, 26, 27 and 29 December 2026 and 2 January 2027. Computer-assisted proofs, not peer reviewed.

Let n points be independent and uniform in the unit cube [0,1]^3. For each of four problems, the optimal length
divided by n^{2/3} tends almost surely to a constant. Equivalently, the constant is the length per point for a
Poisson process of intensity 1 in R^3. This folder proves new bounds for all four.

| constant | best bounds we found before | new bounds | simulation |
|---|---|---|---|
| minimum spanning tree, beta_MST(3) | 0.553960 <= . <= 0.697946 [AB1992, (16)] | **0.6418 <= . <= 0.6585** | 0.6451 (ours) |
| Steiner minimal tree, gamma_3 | 0.3434 <= . <= 0.697946 (from [DWLX2011], [AB1992]) | **0.3979 <= . <= 0.6472** | none |
| minimum matching, beta_MM(3) | 0.276980 <= . <= 0.418768 [BvR1990, (5), (16)] | **0.2963 <= . <= 0.3908** | 0.3172 [HBM1998] |
| travelling salesman, beta_TSP(3) | 0.646287 <= . <= 1.069913 [BHH1959] | **0.6694 <= . <= 0.8779** | 0.6979 [PM1996] |

Notes on the table:
- The Steiner lower bound 0.3979 is the published Steiner ratio bound 0.62 [DWLX2011] times our 0.6418428. With
  published results only (0.62 times 0.553960) it would be 0.3434.
- For matching, each edge is counted once and, for odd n, one point stays unmatched.
- For the travelling salesman constant some sources divide by sqrt 3 (then 1.069913 reads 0.61772).

Every new bound is certified by two separately written programs. The second program for each was written from the
proof text alone. We state the weaker of the two values.

| bound | first program | second program |
|---|---|---|
| MST lower, first version (L) | 0.6384944802 (C, interval) | 0.6385042 (python-flint) |
| MST lower, 3- and 4-edge searches (L') | 0.6418428 (C, interval) | 0.6418441 (C, interval) |
| MST upper, one move (U) | 0.6721159872 (C, interval) | 0.6719262 (python-flint) |
| MST upper, two moves (U') | 0.6673703 (C, interval) | 0.6672566 (C, interval) |
| MST upper, two moves with the triple-overlap bound (C) | 0.6659218 (C, interval) | 0.6656680 (C, interval) |
| MST upper, two moves with a better second point (rule W) | 0.6634078 (C, interval) | 0.6642987 (C, interval, coarser grid) |
| the same with second-order cells | 0.6621642 (C, second-order cells) | 0.6621691 (C, second-order cells) |
| MST upper, a third move after rule W | 0.6584416 (C, explicit error margins) | 0.6584736 (C, interval) |
| Steiner saving s* (upper = MST upper - s*) | 0.0061142 (C, interval) | 0.0063444 (python-flint and C) |
| Steiner saving, dominant corner rule (upper = MST upper - s) | 0.0113499 (C, interval) | 0.0113726 (C, interval) |
| matching lower | 0.2934452 (python-flint) | 0.2936088 (C, interval) |
| matching lower, capped rule with disjoint triples and a second-order term | 0.2963180 (C, interval) | 0.2963137 (C, interval) |
| matching upper, buffer rule in hexagonal columns, restricted set of states | 0.3989238 (C, interval; its table h was computed by the second program) | 0.3989131 (C, triangle mesh) |
| matching upper, box rule of Y. Y. Yang with boxes shared in two directions | 0.3907587512 (C, whole numbers) | 0.3907596674 (Rust, whole numbers) |
| TSP lower, pair penalty | 0.6599094 (python-flint) | 0.6601682 (python-flint, exact-point cells) |
| TSP lower, table of ball counts with closed triples, 6 radii | 0.6660805 (C, interval) | 0.6660762 (C, interval) |
| the same, 10 radii | 0.6670283 (C, interval) | 0.6670268 (C, interval) |
| TSP upper, plain columns | 0.9742543 (python-flint) | 0.9742527 (python, emulated upward rounding) |
| TSP upper, columns with period-3 swaps | 0.9483034 (python-flint) | 0.9481983 (python, exact moments and bounded float sums) |
| TSP upper, columns with period-4 blocks | 0.9320836 (python-flint) | 0.9320089 (C, interval, no integrals) |
| TSP upper, columns with period-5 blocks | 0.9235058 (python-flint) | 0.9233660 (C, interval, no integrals) |
| TSP upper, columns with a buffer of three points | 0.9067011 (C, interval) | 0.9066960 (C, convex order on a lattice) |
| TSP upper, columns with a buffer of four points | 0.8968119 (C, interval) | 0.8968056 (C, convex order on a lattice) |
| the same with four classes of height gaps | 0.8940129 (C, interval) | 0.8940063 (C, convex order on a lattice) |
| the same in hexagonal columns, 12 cells | 0.8895531 (C, interval) | 0.8895613 (C, interval) |
| the same in hexagonal columns, 27 cells | 0.8821993 (C, interval) | 0.8822029 (C, interval) |
| the same, 27 cells, five classes of height gaps, restricted set of states | 0.8778766 (C, interval) | 0.8778805 (C, interval) |

## Methods in one line each
- **MST lower** (mst/NOTE.md, sections 3 and 3b): components per point of the r-graph, integrated over r. Below
  r = 7/8, an MST edge needs an empty lune and no 3- or 4-edge path of shorter edges found by a fixed search; above it,
  components of 1, 2 or 3 points are counted. This is the planar method of [Eri2026-109a] in three dimensions.
- **MST upper** (mst/NOTE.md, sections 4 and 4b): a point is the left end of its component only if a search to the
  left fails; the search makes one move and, if that fails, a second move into fresh space.
  The first version (section 3 and 4 alone) gives 0.6384 and 0.6722. mst/two_move_c/NOTE.md sharpens one volume
  bound in the two-move certificate (0.6674 becomes 0.6660). mst/two_move_w/NOTE.md lets the second point also lie in
  the first ball, to the right of the first point (0.6635), and mst/two_move_w/PROOF_D.md bounds the same integral
  with second-order cells (0.6622). mst/three_move/ adds a third move when the second one fails too (0.6585).
- **Steiner upper** (steiner/NOTE.md): gamma_3 <= beta_MST(3) - s*, where s* is the expected saving per point of a
  local rule that replaces pairs of MST edges by 3-point Steiner trees (0.6659218 - 0.0061142 = 0.6598076). steiner/corner/NOTE.md replaces that
  rule by a better one: a pair of MST edges at a common point is replaced iff its gain beats that of every
  conflicting pair (with the current MST bound: 0.6584736 - 0.0113499 = 0.6471237).
- **Matching lower** (matching/NOTE.md): L. Eriksson's planar "charge at the other endpoint" [Eri2026-MM],
  transposed to three dimensions: a dual-feasible charge, evaluated by a first-moment exclusion over two balls (0.2934).
  matching/star/PROOF.md adds the cap and the disjoint triples ("blossoms") of N. Tiruviluamala, whose own bound is
  0.2950595577 (29 December 2026, github.com/theslyprofessor/c113b-3d-matching-blossom-2026), and a second-order
  term at the second nearest point (0.2963). Tiruviluamala's planar proof (c113a-2d-matching-blossom-2026) corrects the first
  moment in another way; J. Gast published nearly the same second-order term for both
  constants first (30 December 2026, 0.2961535686, github.com/jg-codes/random-euclidean-matching); it was found here
  separately.
- **Matching in the plane, lower** (matching/planar/PROOF.md): beta_MM(2) >= 0.2774. The method is that of L. Eriksson and
  N. Tiruviluamala; only the evaluation of the integrals is sharper here.
- **Matching in the plane, lower, with an ordered term** (matching/planar_ordered/PROOF.md): beta_MM(2) >= 0.2816. The
  method is that of L. Eriksson, N. Tiruviluamala and J. Gast; only the evaluation is ours (see the attribution there).
- **Matching in the plane, upper** (matching/planar_upper/PROOF.md): beta_MM(2) <= 0.3659741549. The box rule and its
  certificate are Y. Y. Yang's (0.3687359717); one move is added, see the attribution there.
- **Matching in the plane, upper, wider strips** (matching/planar_upper_wide/PROOF.md): beta_MM(2) <= 0.3620095232. The
  same rule and proof with 19 rows and a finer look; only the parameters change.
- **Matching upper** (matching/upper/NOTE.md): the buffer rule of tsp/buffer and tsp/hex with "match a pair" in place of "visit a
  point". The columns have a cluster of 37 regular hexagons as cross-section; up to five unmatched points are kept, and a
  point is matched at the latest seven points after it appears. The rule never enters states with many old waiting
  points, so the check runs over 12.9e9 allowed states (0.3989238). Without that restriction: 0.4043706.
- **Matching upper, boxes shared in two directions** (matching/upper_two_sides/PROOF.md): beta_MM(3) <= 0.3907596674.
  The rule inside a column, the moves with four points, the prices and the potential are Y. Y. Yang's (0.3934001066,
  31 December 2026, github.com/Paul4912/space-matching-bound); the one new step is that a column also shares boxes with
  the next slab. See the credits there.
- **TSP upper** (tsp/NOTE.md, sections 1 to 1d): the column construction of [BHH1959], evaluated without Jensen's
  inequality (0.9743); then, inside each column, blocks of consecutive points whose interior points are reordered
  by a fixed rule on the block's discretised data, as in the planar blocks of [DC2026]: period 3 (0.9484), period 4
  (0.9321) and period 5 (0.9236). tsp/buffer/NOTE.md replaces the blocks by a rule that always knows the next
  unvisited points of the column, three (0.9068) or four (0.8969, and 0.8941 with a finer gap grid) of them, and picks one. Such sliding-window decision rules were used before
  in the plane; see the references in that note. tsp/hex/NOTE.md keeps the rule and gives the columns a regular
  hexagon as cross-section, cut into 12 rhombic cells (0.8896) or 27 (0.8823). With a rule that never enters
  states outside a fixed list, five classes of height gaps fit into the check: 111,851,324,388 states (0.8779).
- **TSP lower** (tsp/NOTE.md, section 2): the pair-penalty Lagrangian bound of [Kir2026] with potentials
  0.5978 d2 - 0.0465, evaluated through a bivariate Mecke formula over two balls and their lens (0.6599).
  tsp/lower_table/NOTE_LOW.md takes a potential that depends only on the shells (10 radii) of the three nearest
  points and adds a gain for every closed triple, as in the planar work [KC2026], [O2026b] (0.6670). The fact on
  unions of three balls that it uses is known [Csi1998] and is proved in tsp/lower_table/UNION3.md.
- **TSP lower, with overlapping triangles** (tsp/overlap/PROOF.md): beta_TSP(3) >= 0.6694. The lemma that lets triangles
  share edges is L. Eriksson's (AIRR.SCIENCE, 27 December 2026); see the attribution there.
- **Planar TSP upper** (tsp/planar_upper/PROOF.md): in two dimensions, beta_TSP(2) <= 0.830085. The rule, the certificate
  and its theorems are those of O. B. Kir and B. Cetin (0.83034); see the attribution there.

## Contents
- **LICENSE**: MIT.
- **mst/**: NOTE.md; interval/ (C: iv.h, ivexp.h, test_exp.c, d3cert.c, logs); ball/ (python-flint: lcert.py,
  ucert.py, pclosed.py, check_p.py, logs, CHECK.md); lower2/ (lower3.c, s2.c, logs, and check/ with the second programs
  l3chk.c and s2chk.c, CHECK.md); two_move/ (two_move_rel.c, its log, and check/ with the second program tm_cert.c, CHECK.md);
  two_move_c/ (the sharper bound: NOTE.md, README.md, program1/, program2/); two_move_w/ (rule W: NOTE.md, PROOF_D.md,
  README.md, program1/, program2/, program3/, program4/); three_move/ (the third move: README.md, W3_LEMMA.md with the
  proof, W3_CERT.md, W3_CERT2.md, program1/, program2/);
  sim/ (float and simulation, not part of the proof).
- **steiner/**: NOTE.md; interval/ (C: r1cert3.c, which uses ../../mst/interval/iv.h, and its log); ball/
  (p_cells.py, rej_final.c, finish.py, logs, CHECK.md, Monte Carlo checks); sim/; corner/ (the dominant corner
  rule: NOTE.md, README.md, program1/, program2/).
- **matching/**: NOTE.md; program1/ (cert_e3.py and log); program2/ (mm3cert.c, iv.h, logs, CHECK.md); sim/;
  star/ (the lower bound 0.2963: PROOF.md, README.md, program1/, program2/, readd.py, sim/);
  planar/ (the planar lower bound 0.2774: PROOF.md, README.md, SPEC.md, program1/, program2/, readd.py, sim/);
  planar_ordered/ (the planar lower bound 0.2816: PROOF.md, README.md, SPEC.md, four programs, their lines packed, sim/);
  planar_upper/ (the planar upper bound 0.3659741549: PROOF.md, README.md, SPEC.md, two programs, outputs, compare.py);
  planar_upper_wide/ (the planar upper bound 0.3620095232: PROOF.md, README.md, SPEC.md, two programs, outputs, compare.py);
  upper/ (the upper bound 0.3990: NOTE.md, README.md, program1/, program2/, program3/, program4/, program5/, CHECK.md);
  upper_two_sides/ (the upper bound 0.3907596674: PROOF.md, README.md, SPEC.md, program 1, program2/, logs).
- **tsp/**: NOTE.md; program1/ (column_cells_arb.py, swap_arb.py, block4_arb.py, block5_arb.py, pair_lower_arb.py,
  logs); program2/ (upper_arb.py, swap_cert.py, lower_arb.py, logs, CHECK.md, CHECK_1b.md, CHECK_1c.md, CHECK_1d.md,
  and blocks/ with tsp3_cert.c, tsp5_cert.c and logs); sim/; buffer/ (the buffer rule: NOTE.md, README.md,
  program1/, program2/); hex/ (hexagonal columns: NOTE.md, README.md, program1/, program2/);
  lower_table/ (the lower bound from a table: NOTE_LOW.md, UNION3.md, README.md, CHECK.md, tables/, pair1/, pair2/, logs/).
  overlap/ (the lower bound 0.6694: PROOF.md, README.md, SPEC.md, four programs, their part lines, readd.py, sim/).
  planar_upper/ (two dimensions, the upper bound 0.830085: PROOF.md, README.md, two check programs, the search
  program, logs, REBUILD.md, readd.py; the two input files, 6.2 GB, are not stored).

Each CHECK.md is the write-up of a second program: a re-derivation of every step of the NOTE it checks.

ROUNDING_AUDIT.md checks the C programs against a known GCC issue with rounding-mode switches (tools in audit/).

SHA256SUMS lists a checksum for every other file in this folder (check with `sha256sum -c SHA256SUMS`).

## Rerun

Requirements: gcc with OpenMP, Python 3 with python-flint (0.9.0 used), numpy and scipy (float scripts only),
networkx (matching/sim/sim_mm3.py only). Times are on 2 cores of a cloud machine.

### MST, interval (first program)

    cd mst/interval
    gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -o test_exp test_exp.c -lm
    ./test_exp
    gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -o d3cert d3cert.c -lm
    OMP_NUM_THREADS=2 ./d3cert lower 16 1024
    OMP_NUM_THREADS=2 ./d3cert upper 14 512 1024 16

- `test_exp` should end with `bad 0  max rel width 1.7e-11`.
- The lower run takes about 40 s. Expected output:

      lower: NR=163840 (h=2^-16) NU=1024  cells using lune bound 56488, cluster bound 107352
        CERTIFIED beta_MST(3) >= 0.6384944802   (iv_fail=0)

- The upper run takes about 20 min. Expected output:

      upper: NR=40960 (h=2^-14) NQ=512 (cells used 206379) NS=1024 A-bin 2^-16
        integral part <= 0.6721159817, tail <= 5.497e-09
        CERTIFIED beta_MST(3) <= 0.6721159872   (iv_fail=0)

### MST, ball arithmetic (second program)

Needs Python 3 and python-flint.

    cd mst/ball
    python3 lcert.py check
    python3 check_p.py 1000 2026
    python3 ucert.py 4096 2048 2

Expected results:
- `lcert.py`: `CERTIFIED: (L) >= 0.638504` (under a second); its cross-check lines end with `overlap: True` and
  `contains I3: True`.
- `check_p.py`: `points 1000  mismatches 0` (about 12 s).
- `ucert.py`: `CERTIFIED: (U) <= 0.671927` (about 3.5 min wall).

### MST, stronger bounds (sections 3b and 4b; times on 4 threads)

    cd mst/lower2
    gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -I../interval -o lower3 lower3.c -lm
    OMP_NUM_THREADS=4 ./lower3 800 800 1024 140 140 0.875
    gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -I../interval -o s2 s2.c -lm
    OMP_NUM_THREADS=4 ./s2 60 60 170 96 44 112
    cd ../two_move
    gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -I../interval -o two_move_rel two_move_rel.c -lm
    OMP_NUM_THREADS=4 ./two_move_rel 256 256 128 128 64

Expected output (about 30 min on 2 threads, 35 min and 37 min on 4 threads):

      C3 (second evaluation, slices) >= 0.0006431447
    lower3 NX=800 NR=800 NS=1024 NA=140 NZ=140 R=0.875  cells 220142
      I0 <= 0.2434422347  search sum >= 0.0004025923  I <= 0.2409126724
      C1 >= 0.0052800284  C2 >= 0.0015646064  C3 >= 0.0006431447
      CERTIFIED beta_3 >= 0.6415751071   (iv_fail=0)

    s2 NX=60 NR=60 NBX=170 NBR=96 NPHI=44 NS=112 R=0.875  pairs 11688888  skipped rows 0
      search-2 sum SS2 >= 0.0000504892   2 pi SS2 >= 0.0003172333   (iv_fail=0)

    two-move gain (relative coordinates): NQ=256 NUX=256 NUR=128 NPSI=128 NSL=64, pairs 12673423352, out of range 0
      CERTIFIED gain >= 0.0047456897   (iv_fail=0)
      beta_MST(3) <= 0.6721159872 - gain <= 0.6673702974

The lower bound is the lower3 value plus the s2 value: 0.6418428 with the first reported lower3 value 0.6415255961
(mst/NOTE.md, section 3b), or 0.6418923404 with the value printed above. The second programs give
0.6416283182 + 0.0002158587 = 0.6418441769.

Second programs (about 14 min, 20 min and 4 min):

    cd mst/lower2/check
    gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -o l3chk l3chk.c -lm
    OMP_NUM_THREADS=4 ./l3chk 800 800 1024 96 96 192 65536
    gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -o s2chk s2chk.c -lm
    OMP_NUM_THREADS=4 ./s2chk 160 160 320 320 128 384
    cd ../../two_move/check
    gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -o tm_cert tm_cert.c -lm
    OMP_NUM_THREADS=4 ./tm_cert 128 64 2 0

Expected last lines:

      CERTIFIED beta_3 >= 0.6416283182    (ambiguous lens decisions 0, iv_fail 0)
    N1D=160 N1Z=160 NBD=320 NBZ=320 NT=128 MS=384  pairs 2802854217  CERTIFIED 2 pi SS2 >= 0.0002158587  (ambiguous lens 0, iv_fail 0)
    NQ=128 N2=64 DEPTH=2 MODE=0 (union bound)  M=128  CERTIFIED gain >= 0.0048593773   beta_3 <= 0.6672566098   ambiguous lens 0  iv_fail 0

### Steiner saving, interval (first program)

    cd steiner/interval
    gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -o r1cert3 r1cert3.c -lm
    OMP_NUM_THREADS=2 ./r1cert3 64 64 64

It takes about 5.5 min. Expected output:

    R1 3D: P cells 4096x4096, Rej cells 64x64x(128^2 x 64), z-cells used 892641979
      proposals saving >= 0.00704494
      rejected saving <= 0.00093072
      CERTIFIED saving s* >= 0.00611421  (iv_fail=0)

### Steiner saving, second program

Needs Python 3, python-flint and gcc.

    cd steiner/ball
    python3 p_cells.py 1024 > p_cells_1024.log
    gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -o rej_final rej_final.c -lm
    ./rej_final 128 64 0.0500001 5 0 16 0 2 > rej_final_part0.log
    ./rej_final 128 64 0.0500001 5 0 16 1 2 > rej_final_part1.log
    python3 finish.py p_cells_1024.log rej_final_part0.log rej_final_part1.log

The two rej_final parts take about 3 min each and can run in parallel. Expected last lines of finish.py:

    certified Rej_bound <= 0.0007096136254
    certified P >= 0.007054057981
    certified net P - Rej_bound >= 0.006344444356

### Matching, first program (about 2 to 3 min)

    cd matching/program1
    python3 cert_e3.py 3000 2000

Expected output:

    a = 3/4, NX = 3000, NS = 2000, prec = 80 bits
    ER/2 = [0.27698013918254510235056 +/- 2.72e-24]
    int_0^a Lambda >= [0.032930158916389092568654 +/- 4.57e-25]
    boxes using the crude fallback: 7
    CERTIFIED: beta_MM(3) >= [0.29344521864073964863488 +/- 4.79e-24]   (ball [0.2934452186407396486349 +/- 2.28e-23])
      bound > 1467/5000 : True
      bound > 293/1000 : True
      bound > 29/100 : True

### Matching, second program (about 2.5 min)

    cd matching/program2
    gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -o mm3cert mm3cert.c -lm
    OMP_NUM_THREADS=2 ./mm3cert 15 16000

Expected output:

    a = 3/4, NX = 2^15, NS = 16000, fallback boxes 0
    E R/2 in [0.276980139182544, 0.276980139182545]
    int_0^a Lambda >= 0.033257327175
    CERTIFIED beta_MM(3) >= 0.2936088027   (iv_fail=0)

### TSP, first program

    cd tsp/program1
    python3 column_cells_arb.py 1.455 320
    python3 pair_lower_arb.py 0.5978 -0.0465 12800 6400 3.5

Expected output (about 35 s and 12 min):

    a=1.455 N=320  beta_TSP(3) <= 0.9742542795  (35s)
    lam=0.5978 c=-0.0465 NS=12800 NW=6400 SMAX=3.5 | P1=[0.01884701005 +/- 9.37e-13] P2<=[0.2415072496 +/- 2.47e-11] tail<=6.12e-22 | beta_TSP(3) >= 0.6599094153  (725s)

### TSP, period-3 swaps (section 1b)

The swap programs write cache files (tab_*.json, swap_tables_*.npz) into the working directory.

    cd tsp/program1
    python3 swap_arb.py 1.52 8 0.12,0.3,0.6,1,1.8 1600 16
    python3 column_cells_arb.py 1.52 640

Expected output (about 6 min and 3 min); then beta <= 0.9771104960 - 0.02880713874 = 0.9483033573:

    F1 table done (2s)
    F2 table done (36s)
    a=1.52 m=8 edges=0.12,0.3,0.6,1,1.8 NR=1600 NL=16 | tuples kept 896204760 of 3623878656 | E[G 1_A] >= 0.08642141622 | saving per point >= 0.02880713874  (355s)
    a=1.52 N=640  beta_TSP(3) <= 0.9771104960  (172s)

Second program:

    cd tsp/program2
    python3 swap_cert.py 38/25 8 64
    python3 upper_arb.py 38/25 800 6000

Expected output (under a minute and about 3 min); then beta <= 0.9771103584 - 0.0289121170 = 0.9481982414:

    tables done 11s; max rel gap F1 3.82e-04, F2 2.67e-04
    axis keys 788 sum 4096
    tuples in A: 899055072 of 3623878656
    E[G 1_A] >=  [0.086736351041469481658640737803158481 +/- 3.91e-37]   saving per point >=  [0.028912117013823160552880245934386160 +/- 1.72e-37]
    a = 38/25 = 1.52, NX = 800, z points = 12000, ZM = 16
    tail <= 1.640e-15;  sum of z-weights (arb) = [1.00000000000000 +/- 6.16e-16]
    CERTIFIED: f(a) <= 0.9771103584194576   (so beta_TSP(3) <= this)
      <= 0.9742543 : False

(The last line only compares with the plain-column value at a = 1.455.)

### TSP, period-4 and period-5 blocks (sections 1c and 1d)

    cd tsp/program1
    python3 block4_arb.py 1.55 5 3/20,2/5,4/5,8/5 1600 24
    python3 block5_arb.py 1.6 4 1/5,3/5,3/2 1600 24 1

Expected last lines (about 72 min and 61 min; the orders-used lists are shortened here):

    a=1.55 m=5 edges=3/20,2/5,4/5,8/5 NR=1600 NL=24 | orders used [...] | beta_TSP(3) <= 0.9320835259  (4332s)
    a=1.6 m=4 edges=1/5,3/5,3/2 NR=1600 NL=24 SYM=1 | tuples 17179869184 | beta_TSP(3) <= 0.9235057670  (3660s)

A quick check (about 2 min): `python3 block5_arb.py 1.6 3 3/10,1 800 16 1` gives beta_TSP(3) <= 0.9312843662.

Second program (about 11 min and 6 min on 4 threads):

    cd tsp/program2/blocks
    gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -o tsp3_cert tsp3_cert.c -lm
    gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -o tsp5_cert tsp5_cert.c -lm
    OMP_NUM_THREADS=4 ./tsp3_cert 155 100 5 32 12 16 "3/20,2/5,4/5,8/5"
    OMP_NUM_THREADS=4 ./tsp5_cert 5 8 5 4 32 12 16 0.005 "1/5,3/5,3/2"

Expected output:

    a=155/100 m=5 edges=3/20,2/5,4/5,8/5 NS=32 NU=12 NL=16  CERTIFIED beta_TSP(3) <= 0.9320088991   (plain order, = f(a) from above: 0.9801649606)  iv_fail=0
    NG=5 a=8/5 m=4 edges=1/5,3/5,3/2 NS=32 NU=12 NL=16 BW=0.005  orbits=3  CERTIFIED beta_TSP(3) <= 0.9233659883   (plain order: 0.9873208514)  iv_fail=0

### TSP, second program

    cd tsp/program2
    python3 upper_arb.py 291/200 600 3000
    python3 lower_arb.py 4000 2

Expected output (about 1 min and 3 min):

    a = 291/200 = 1.455, NX = 600, z points = 6000, ZM = 16
    tail <= 3.608e-14;  sum of z-weights (arb) = [1.00000000000000 +/- 1.77e-16]
    CERTIFIED: f(a) <= 0.9742526702229534   (so beta_TSP(3) <= this)
      <= 0.9742543 : True
    lam = 5978/10000, c = -465/10000, h = 1/4000, R = 2.00000000000000000, N = 8000; crossing cells 623, jump evaluations 16003; 167s
    E d2 = [0.738613704486786940 +/- 8.77e-19]
    P1 = [0.018847010050936438 +/- 3.01e-19]
    P2 <= [0.240985719718372923 +/- 4.96e-20]
    tail <= [3.89944935875113185e-6 +/- 3.22e-24]
    CERTIFIED: beta_TSP(3) >= [0.660168230475068408 +/- 1.26e-19]
      > 0.6599094: True
      > 0.6599: True
      > 0.659: True

## References
- [AB1992] F. Avram and D. Bertsimas, The minimum spanning tree constant in geometrical probability and under the
  independent model: a unified approach, Ann. Appl. Probab. 2 (1992), 113-130.
- [BHH1959] J. Beardwood, J. H. Halton and J. M. Hammersley, The shortest path through many points, Proc.
  Cambridge Philos. Soc. 55 (1959), 299-327.
- [BvR1990] D. Bertsimas and G. van Ryzin, An asymptotic determination of the minimum spanning tree and minimum
  matching constants in geometrical probability, Oper. Res. Lett. 9 (1990), 223-231.
- [Csi1998] B. Csikos, On the volume of the union of balls, Discrete Comput. Geom. 20 (1998), 449-461.
- [DC2026] Z. Dong and J. Cao, New bounds for the Euclidean TSP constant, preprint (2026), arXiv:2610.02809.
- [DWLX2011] H. Du, W. Wu, Z. Lu and Y. Xu, On the Steiner ratio in R_n, Discrete Math. Algorithms Appl. 3 (2011),
  473-489.
- [Eri2026-109a] L. Eriksson, Two-sided bounds for the planar Euclidean minimum spanning tree constant,
  AIRR.SCIENCE ARR-2026-136SKJ4K1M8V7AMG (22 December 2026).
- [Eri2026-MM] L. Eriksson, Two bounds for Papadimitriou's matching constant and the cost of recursive
  straight-line partitions, AIRR.SCIENCE ARR-2026-1R91C8S60G8JX89C (2026).
- [Eri2026-ST] L. Eriksson, The sharp dimension-free Euclidean Steiner ratio, AIRR.SCIENCE working paper
  ARR-2026-535Q6TCG2V8ECV34 (2026).
- [HBM1998] J. Houdayer, J. H. Boutet de Monvel and O. C. Martin, Comparing mean field and Euclidean matching
  problems, Eur. Phys. J. B 6 (1998), 383-393.
- [Jai1993] P. Jaillet, Cube versus torus models and the Euclidean minimum spanning tree constant, Ann. Appl.
  Probab. 3 (1993), 582-592.
- [KC2026] O. B. Kir and B. Cetin, Bounds 0.6656 <= beta <= 0.8356 for the Euclidean traveling salesman constant,
  preprint (2026), https://github.com/ozgunbaris/bhh-tsp-bounds/releases/tag/v1.2
- [Kir2026] W. Kirschenman, A lower bound beta_2 >= 0.643016 for the Beardwood-Halton-Hammersley constant (2026),
  https://github.com/willk30/optimization-certificates/tree/050834834ebc5da7ddb43a9ee3a8710278706793/c12a-lower
- [O2026b] D. O'Keefe, Certified bounds on the planar Euclidean travelling salesman constant (2026),
  https://github.com/devinokeefe/travelling-salesman-constant-bounds/releases/tag/bhh-2026-11-23
- [PM1996] A. G. Percus and O. C. Martin, Finite size and dimensional dependence in the Euclidean traveling
  salesman problem, Phys. Rev. Lett. 76 (1996), 1188-1191.
- [Ste1988] J. M. Steele, Growth rates of Euclidean minimal spanning trees with power weighted edges, Ann. Probab.
  16 (1988), 1767-1787.
- [Yuk1998] J. E. Yukich, Probability Theory of Classical Euclidean Optimization Problems, Lecture Notes in Math.
  1675, Springer, 1998.

## License
MIT, see LICENSE.
