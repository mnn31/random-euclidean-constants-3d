STATUS (2026-12-25, 21:10Z): second certifying program for the 3D dominant corner rule, written from the proof note
only (sections 4 to 7), without reading the first program. **Totals: s >= 0.0108702 at blocks 1/128 (new, 21:07Z),
s >= 0.0096458 at blocks 1/64 and s >= 0.0078802 at blocks 1/32.** All runs are finished. The run at blocks 1/128
was made once, by this program only; no other program has checked that value. An earlier version had a bug; its two totals are withdrawn
and its logs are removed (section 1). The program passes its self-tests (section 3). The code was read a second time,
line by line (before the last 17 log and checkpoint lines of version r2, see section 4).

# corner_rej2.c: independent certificate of the saving s

The program bounds s >= sum over blocks C and classes j of max(0, main_j(C)_lo - rej_j(C)), with interval arithmetic
in one rounding mode (downward; upper ends by negation, iv.h).

## 1. The bug of the first version (withdrawn numbers)

- **What it was.** The program keeps a table that says, for each of the four frames of section 6.2, which given
  point is q (apex of the other corner), p (other end of the shared edge) and o (third point). In frame 3 the
  correct roles are q = e1, p = v, o = a. The table had p = a and o = v. So in frame 3 the void tests "zeta outside
  the balls of U_j", the test "zeta outside N", and the distances from the ball centre z** to v and a were taken
  for the wrong points. Frames 0, 1 and 2 were correct.
- **Which numbers.** The two totals of the first version, 0.0078690 (blocks 1/32) and 0.0096316 (blocks 1/64). Both
  are withdrawn, and their logs have been removed from logs/. They were never valid certificates, whatever their
  size.
- **Direction.** At blocks 1/32 the fixed program gives 0.0078802. By class (withdrawn -> fixed):
  E1 0.0039648 -> 0.0039961, E2 0.0014392 -> 0.0014204, E3 0.0024648 -> 0.0024635. So the bug made the E2 and E3
  parts too high (by 0.0000188 and 0.0000013) and the E1 part too low. At blocks 1/64: total 0.0096316 -> 0.0096458,
  E1 0.0049147 -> 0.0049480, E2 0.0018494 -> 0.0018310 (too high by 0.0000184), E3 0.0028674 -> 0.0028667 (too high
  by 0.0000007).
- **Why the first checks missed it.** They compared certified sums with float values per class and per row. The
  bounds are loose enough (factor 1.5 to 4) for a wrong frame 3 to stay above the float values. Section 3 has tests
  that do catch it.

## 2. Totals by mesh (fixed program)

| blocks | main cells | subcells | box tolerance | main (blocks used) | certified s >= | E1 | E2 | E3 | boxes | time (4 threads, shared machine) |
|---|---|---|---|---|---|---|---|---|---|---|
| 1/32 | 1/256 | 1/256 | 1e-12 | 0.0142730 | **0.0078802** | 0.0039961 | 0.0014204 | 0.0024635 | 5.0e8 | 8 min |
| 1/64 | 1/512 | 1/512 | 1e-13 | 0.0151513 | **0.0096458** | 0.0049480 | 0.0018310 | 0.0028667 | 3.7e9 | 52 min |
| 1/128 | 1/4096 | 1/4096 | 2.5e-14 | 0.0159784 | **0.0108702** | 0.0056042 | 0.0021120 | 0.0031540 | 1.3e10 | 3 h 24 min |

- 0 ambiguous lens cases and 0 interval failures in all three runs.
- Each of the totals at blocks 1/32 and 1/64 was obtained twice with the fixed code: by the build before version
  r2 and by version r2. The values agree to all printed digits.
- The total at blocks 1/128 was obtained once (version r2, unchanged file, same sha256; started 17:42:59Z, ended
  21:06:55Z, 12,236 s on 4 threads). Checks made on it (resum.py, logs/resum_nb128_vs_nb64.log):
  - the 6,976 block lines of logs/blocks_nb128_checkpoint.txt, added in exact rational arithmetic, give
    0.010870265; the program prints the sum rounded down;
  - every one of the 1,616 blocks of the 1/64 run is covered, and in none of them is the sum over its child
    blocks lower than its value at 1/64; no value is negative;
  - 189 parent blocks that were below the cut at 1/64 now contribute 0.0000029 in all.
- logs/blocks_nb64_checkpoint.txt and logs/blocks_nb128_checkpoint.txt have main, rejection and net value of every
  block and class (hexadecimal floats), for a block-by-block comparison with another program.
- Main term alone (corner_main2.c, cells 1/256 and 1/512): 0.0142796 and 0.0151583 (logs/main_only.log).

## 3. Tests of the program (float; not part of the certificate)

**3.1 Against the point process.** process_sim.py runs the rule itself on a Poisson process on a torus
(3 x 400000 points) and counts, from the process and not from any formula, the main term per class and the
rejection sum (sum of g(c) over pairs c, c' with g(c') > g(c)) per frame and class. Corners in the two blocks at
a' = 0, which the program drops, are left out. Certified value / simulated value, blocks 1/32:

| | E1 | E2 | E3 |
|---|---|---|---|
| main (certified lower bound / simulation) | 0.0079195 / 0.008860 | 0.0029761 / 0.003416 | 0.0033772 / 0.003818 |
| rejection, frame 0 (q = v, p = a) | 0.0016480 / 0.000729 | 0.0003452 / 0.000115 | 0.0003266 / 0.000092 |
| rejection, frame 1 (q = a, p = v) | 0.0014618 / 0.000543 | 0.0011693 / 0.000476 | 0.0004085 / 0.000106 |
| rejection, frame 2 (q = v, p = e1) | 0.0014401 / 0.000806 | 0.0004315 / 0.000190 | no row / 0 |
| rejection, frame 3 (q = e1, p = v) | 0.0007624 / 0.000402 | 0.0002810 / 0.000121 | 0.0003520 / 0.000148 |

All 14 comparisons are on the safe side. Main: ratio 0.87 to 0.89. Rejection: ratio 1.8 to 3.9 at this coarse
mesh (the far term, about 1e-7 in total, is not in the frame columns).

The same at blocks 1/64 (logs/run_nb64_allblk_table_by_frame.log; the simulation is the same one, so it leaves
out slightly more corners near a' = 0 than the program does, which is negligible):

| | E1 | E2 | E3 |
|---|---|---|---|
| main (certified lower bound / simulation) | 0.0083845 / 0.008860 | 0.0031858 / 0.003416 | 0.0035809 / 0.003818 |
| rejection, frame 0 | 0.0012111 / 0.000729 | 0.0002386 / 0.000115 | 0.0002179 / 0.000092 |
| rejection, frame 1 | 0.0009989 / 0.000543 | 0.0008452 / 0.000476 | 0.0002570 / 0.000106 |
| rejection, frame 2 | 0.0011564 / 0.000806 | 0.0003300 / 0.000190 | no row / 0 |
| rejection, frame 3 | 0.0006114 / 0.000402 | 0.0002153 / 0.000121 | 0.0002859 / 0.000148 |

All on the safe side. Main: ratio 0.93 to 0.95. Rejection: ratio 1.4 to 2.4.

**3.2 Self-test "frames"** (SELFTEST=1). For 190000 random (a', frame, r, theta, phi) the squared distances of zeta
to v, a, b from the formulas of 6.2, and the distances of z** to v, a, b, are compared with explicit 3D
coordinates. Fixed program: 0 bad of 571773.

**3.3 Self-test "rows"** (SELFTEST=1). For a random block, a random small box of a frame and a random point of
both: every row whose conditions hold at the point must be kept by the program, with Pi_hi >= Pi (Pi computed with
exact volumes by quadrature) and with the gain bound >= G (exact Steiner length). Fixed program: 0 bad of 22710,
smallest Pi_hi/Pi = 1.0003.

**3.4 Deliberate errors** (BUG=f swaps the roles of v and a in frame f; logs/selftest_deliberate_errors.log).

| swapped frame | frames test (bad of 571773) | rows test (bad of 3484) | caught |
|---|---|---|---|
| 0 | 190744 | 244 | by both |
| 1 | 190524 | 278 | by both |
| 2 | 190408 | 134 | by both |
| 3 | 190688 | 0 | by the frames test only |

A swap in frame 3 is exactly the bug of section 1. The rows test does not see it (the bounds stay valid at all
sampled points), and neither does the comparison of 3.1. The frames test sees it in every frame.

## 4. Rerun, and how the logged runs were started

    gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -o corner_rej2 corner_rej2.c -lm
    SELFTEST=1 ./corner_rej2 64 512 512 1e-13           # self-tests, 5 min, 1 thread
    BUG=3 SELFTEST=1 SELFN=6000 ./corner_rej2 64 512 512 1e-13    # deliberate error in frame 3, 1 min
    ALLBLK=1 ./corner_rej2 32 256 256 1e-12             # 8 min on 4 threads; prints the table by frame
    CKPT=ck.txt ./corner_rej2 64 512 512 1e-13          # 52 min on 4 threads; resumes from ck.txt if interrupted
    python3 process_sim.py 400000 11 32                 # the simulation, 4 min

    gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -o corner_main2 corner_main2.c -lm
    ./corner_main2 512 256 1024                         # 12 min on 2 threads

- ALLBLK=1 also evaluates blocks whose main term is 0. Their net value is max(0, -rej) = 0, so the certified total
  is the same with and without it.
- **Version r2** (this source) differs from the code that was read a second time in 17 lines, none in the
  mathematics: a version tag is printed in the log and written at the start of every checkpoint line (a line
  with another tag or setting stops the program); the log prints FMASK, KMASK, BUG, ALLBLK, single-block mode and
  whether a checkpoint file is used; the word CERTIFIED is printed only with FMASK = KMASK = 15, no BUG and all
  blocks, and the line reads "NOT A CERTIFICATE" otherwise.
- **The two logged runs.** Both were made by version r2 (sha256 of the source in the first line of each log),
  with FMASK, KMASK, BUG and SELFTEST unset (see the "options" line of each log).
  - 1/32: started 2026-12-25T11:16:11Z, no checkpoint file.
  - 1/64: started 2026-12-25T11:24:13Z with a checkpoint file that the start script deleted and found absent just
    before the start ("0 existing" in the first log line); ended 12:16:14Z. The checkpoint file is in logs/.
- The table by frame at blocks 1/64 comes from a run of the fixed code just before version r2 (ALLBLK=1, no
  checkpoint file, no masks; started 10:18:49Z). Its total is the same 0.0096458.

## 5. What the program does (own choices, all valid bounds)

- Main term per fine cell as in section 6.1 of the note. Volumes of three balls by inclusion-exclusion,
  |B1 u B2 u B3| = sum |Bi| - J12 - J13 - J23 + |B1 n B2 n B3|. The pair terms are closed forms. The triple
  intersection is bounded by slices parallel to the plane of the centres (its slice area is nonincreasing in the
  height, so right-end sums are lower bounds and left-end sums are upper bounds) and, in each slice, by strips:
  on a strip [Y, Y + w], a disc of radius R about (c1, c2) contains the segment |z - c2| <= sqrt(R^2 - d^2) for every
  y of the strip, where d is the largest distance from the strip to c1 (lower sum), and is contained in the same
  segment with d the smallest distance (upper sum).
- Frames, gain test and the table Omega as in 6.2 to 6.4. Angles are theta = (2 pi/3) i/2048 and phi = pi j/2048; their
  cosines and sines come from the alternating series with a remainder term.
- Boxes: r is cut at 0, 1, 2, 4, ... up to R_M. A box is split in 8 while its bound (summed over the rows of its
  frame) exceeds the tolerance. Any partition is valid (6.7).
- W_lo: the largest of |U_j| at (t_lo, sig_lo), the volume of the ball D, and "one more ball" on the shrunk
  region of 6.5. For OUT at e1 in E3 the first three balls are bounded once per block by the three-ball bound.
- X_N: the smaller of the bound of 6.5 and a direct one: N minus U lies in B(a*, t_hi + delta) minus
  (B(0, t_lo) u B(e1, 1)) in E2, and in B(e1, 1) minus (B(0, 1) u B(a*, 1 - delta)) in E3.
- Blocks with t_lo = 0 count 0.

## Files

corner_rej2.c, corner_main2.c, iv.h, process_sim.py, resum.py, logs/. Checksums: ../SHA256SUMS.
