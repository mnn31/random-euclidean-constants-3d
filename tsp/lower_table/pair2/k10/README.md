# The finer table (10 radii, 286 classes)

Runs of 26 Dec 2026 on the table with 10 radii: third term G >= 0.0056574817 (main rule) + 0.0000270318
(second part) + 0.0000104231 (main rule on the cut boxes), boxes of side 1/800. With the first term
0.6613422968 (cells 1/200000): main rule 0.6669997785; main rule with the cut boxes 0.6670102017; with the
second part 0.6670268103; all 0.6670372335. Computer-assisted, not peer reviewed.

## 1. What is here

| file | what it is |
|---|---|
| in/table_K10.txt | the table (10 radii 0.50 0.60 0.65 0.70 0.75 0.80 0.85 0.95 1.05 1.20, 286 classes), sha256 74ca8474508fbba05f2867f351479f773b70af6b8921a0c6f213371124a3847c |
| tab.h | tab.h of the parent folder with two changed lines: KMAX 8 -> 10, NCMAX 165 -> 286 |
| ivl.h, A2.c, B2.c | byte for byte the files of the parent folder (SHA256.txt) |
| A2k.c | A2.c with a checkpoint |
| B2k.c | B2.c with a checkpoint, a fixed order of the additions, and the boxes cut by c = a + b (section 3) |
| cut_check.py, resum.py | the test of the cut boxes against direct values (it calls direct.py of the parent folder under the path ../w/direct.py; set the path to ../direct.py) and the exact sum of the checkpoint |
| logs/ | all outputs named below |

Build as in the parent folder:
`gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -o A2k A2k.c -lm` (the same for B2k).
Runs: `./A2k in/table_K10.txt 10000 CKPT` (23 min, 4 threads), `./B2k in/table_K10.txt 40 CKPT` (4 threads).

## 2. The limits, and the earlier outputs unchanged (logs/unchanged.log, logs/sanitize.log)

All arrays of A2.c, B2.c and tab.h have sizes written with KMAX and NCMAX; no other number depends on the
number of radii. With the old limits (binaries of the parent folder) and the new ones the complete outputs
are identical files (`cmp`):

| program | table | m | result with both limits |
|---|---|---|---|
| A2 | table_K6 | 1000 | 0x1.523b236fa75dfp-1 |
| A2 | table_K2 | 80 | 0x1.4e1befad90727p-1 |
| B2, one thread | table_K6 | 5 | 0x1.573be0512c105p-8 |
| B2, one thread | table_K2 | 5 | 0x1.3851780185a1bp-8 |

(B2 with several threads adds the boxes in an order that is not fixed, so its last digits can differ from
run to run; with one thread the order is fixed.) The runs at full size of the parent folder were not
repeated: the binaries differ only by the sizes of the arrays.

On table_K10 both new programs were also run after a build with the compiler's checks of addresses and of
undefined behaviour (-fsanitize=address,undefined): no report, the same values as A2 and B2.

## 3. The two programs with checkpoints

**A2k.c.** The cells are done in blocks of 1000. After a block its cell values go to CKPT.bin and a line
`block b sum` to CKPT.txt. At a restart a block is taken from the file only if its line is complete and the
sum of its stored values is again the stored sum; the head line holds K, M, the number of cells and a hash of
the table, and a file of another run stops the program. The final sum is the sum over all cells in the order
of A2.c, so A2k gives the same double as A2 (tested on table_K6, m = 1000: the last four output lines are
identical; restart from a file cut after 14 blocks with a broken line: the same; one stored value damaged:
the block is found and done again).

**B2k.c.** Three changes against B2.c, none in the bound for a box inside the region.

1. Checkpoint: the boxes (i, j, k) are grouped by j - i; after a group a line with the three partial sums
   (hexadecimal), the numbers of boxes and of union volumes and the word `end`. At a restart only complete
   lines count; a group that is missing at the end stops the program with NO BOUND.
2. The sums are added per group and then over the groups in the order of the groups, so the result does not
   depend on the threads (tested: 1 and 3 threads give the same double). First part + second part is B2's
   value up to the order of the additions (table_K6, m = 2: 0x1.375e86beab337p-8 against
   0x1.375e86beaaf96p-8 from B2 with 4 threads; m = 5: 0x1.573be05140003p-8 against 0x1.573be0512c105p-8).
3. **Third part: the boxes with k = i + j, i >= 1,** which B2.c leaves out because the plane c = a + b cuts
   them. Claim: for all triangles (a, b, c) of such a box (a in (i/M, (i+1)/M], b in (j/M, (j+1)/M],
   c in (k/M, (k+1)/M], c <= a + b) the bound of H of the note holds with U^hi taken at the corner
   (i+1, j+1, k+1)/M and U^lo at the corner (i, j, k-1)/M.
   - (i+1, j+1, k+1) is a triangle that is not flat (k + 1 < i + j + 2), its sides are at least the sides of
     (a, b, c), and its radii (the table radii, or j+1 and k+1 for the lowest shells) are at least the radii
     of (a, b, c). So the union at (a, b, c) has at most the volume of the union at that corner (the quoted
     theorem for the distances, then larger radii).
   - (i, j, k-1) is a triangle that is not flat (k - 1 = i + j - 1 < i + j, and k - 1 >= j because i >= 1),
     its sides are below the sides of (a, b, c), and its radii (the table radii, or j and k-1) are at most
     those of (a, b, c), whose longer sides are above j/M and k/M. So the union there is not larger.
   - The shells of the three sides and so the classes, g_lo and the signs d(u) are those of the box, as for
     every box. H >= 0 always, so a negative bound is replaced by 0.
   - Weight. With a = (i+x)/M, b = (j+y)/M, c = (k+z)/M the triangles of the box are the points with
     z <= x + y, and for whole numbers p, q, r >= 0

         integral over {0 < x, y, z <= 1, z <= x + y} of x^p y^q z^r
             = 1/((p+1)(q+1)(r+1)) - p! q! / ((p+q+2)! (p+q+r+3))

     (the second term is the integral over z > x + y: z^r over (x+y, 1] gives (1 - (x+y)^{r+1})/(r+1), and
     the integral of x^p y^q (1 - (x+y)^{r+1}) over x + y < 1 is p! q!/(p+q+2)! times (r+1)/(p+q+r+3)).
     The eight values times 720: 600 (1), 330 (x), 330 (y), 270 (z), 174 (xy), 156 (xz), 156 (yz), 85 (xyz).
     So the integral of a b c over the triangles of the box is
     [600 ijk + 330 (jk + ik) + 270 ij + 174 k + 156 (i + j) + 85] / (720 M^6), a whole number over 720 M^6,
     and the part of G is at least 8 pi^2 (mult/6) times this times the bound of H (mult = 3 for i = j,
     else 6; the part z <= x + y is symmetric in x and y). A simulation of the eight moments (2,000,000
     points) agrees to three digits.
   - No second part is taken in a cut box.
   Left out as before: the boxes with k = i + j + 1 (a sixth of such a box is triangles, but its upper corner
   is flat) and i = 0.
   Tests (logs/cut_check_K10.log): for cut boxes of table_K10 the bound against
   direct values of H (the direct program of the parent folder) at points of the triangle part next to the
   upper corner, next to the lower end and at a random point: the bound is below the direct value at every
   point, and next to the upper corner the two meet to 0.1 to 0.3 percent.

## 4. Runs on table_K10 (26 Dec 2026, 4 threads)

| program | setting | result | time | log |
|---|---|---|---|---|
| A2k | cells of width 1/200000 (m = 10000) | 2 sum pi f >= 0.8334558305, Pair <= 0.1721135338, **2 sum pi f - Pair >= 0.6613422968** (0x1.529b7520c5308p-1) | 16:50:29 to 17:12:57 UTC | logs/A2k_K10_m10000.log |
| B2k | boxes of side 1/800 (m = 40), 48 slices; 153,849,720 boxes inside the region, 362,551 cut boxes, 1,357,518,631 union volumes | first part >= 0.0056574817 (0x1.72c4caedb586dp-8); second part >= 0.0000270318 (0x1.c584e8bcd5d9bp-16); third part >= 0.0000104231 (0x1.5dbe7735bc96p-17) | 17:16:31 to 19:57:39 UTC | logs/B2k_K10_m40.log, .ckpt |

Totals (logs/resum_K10_m40.log; exact arithmetic on the doubles of the two programs, rounded down):

| what is added to the first term 0.6613422968 | G | total |
|---|---|---|
| first part: the main rule on the boxes inside the region | 0.0056574817 | 0.6669997785 |
| first + third: the main rule, cut boxes too | 0.0056679048 | 0.6670102017 |
| first + second | 0.0056845135 | **0.6670268103** |
| all three | 0.0056949367 | **0.6670372335** |

Checks of the run:
- a second pass of B2k from the finished checkpoint prints the same six lines (logs/B2k_K10_m40_reread.log);
- resum.py adds the 1282 group lines of the checkpoint with exact rational numbers: the three values of the
  program are below the exact sums by 6e-14 to 8e-14 relative (rounding down), and all groups are present;
- the sources had the same sha256 at the start and at the end of the run (logs/SHA_at_start_of_run.txt).

Float values (no bounds): G about 0.005717 (one point per box of side 1/200: 0.0057170; side 1/100:
0.0057176; simulated points on 40 tori: 0.005721 +- 0.000005); 2 sum pi f - Pair about 0.661344; V about
0.667061. Every certified part is below its float value. The loss of G is 0.000060 for the main rule alone,
0.000033 with the second part and 0.000022 with all three parts.

Coarser runs of B2k on table_K10 (logs/B2k_K10_m5.ckpt, B2k_K10_m10.ckpt):

| box side | first | second | third | all |
|---|---|---|---|---|
| 1/100 | 0.0052746619 | 0.0001636998 | 0.0000821383 | 0.0055205001 |
| 1/200 | 0.0054910871 | 0.0000967726 | 0.0000414488 | 0.0056293086 |
| 1/800 | 0.0056574817 | 0.0000270318 | 0.0000104231 | 0.0056949367 |

Slices against boxes (measured at box side 1/100 before the run): 48, 96, 200 slices give first + second =
0.005438362, 0.005441578, 0.005442385, a gain of 0.0000032 and 0.0000008, while the loss falls like 1/m
(0.00028 at 1/100, 0.00013 at 1/200). So the time of the run went into smaller boxes. (Single boxes show
that the second part alone would still gain up to 6 percent from more slices, about 0.0000015 here.)

## 5. Not done

- The third part (cut boxes) exists only in B2k.c: its proof is section 3, its tests are the point tests
  named there, and the other pair of programs has no counterpart. The stated value 0.6670 does not use it.
- Boxes with k = i + j + 1 and with i = 0 are still left out.
- Not peer reviewed.
