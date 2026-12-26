# Upper bound for the 3D random matching constant (113b): release files

The statement and the proof are in NOTE.md. The result is computer-assisted and not peer reviewed.

**Stated bound:** beta_MM(3) <= 0.3989238 (buffer 5, lags up to 6, four bins, a = 2, with a restricted set of
states; program 4: 0.3989237847, program 5: 0.3989130165). Rounded up to four digits: 0.3990. Without a restricted set of states: 0.4043706 (four
bins, a = 2; program 1: 0.4043705562, program 2: 0.4043679678). Previous upper bound: 0.4188 [BvR1990].

## What the programs do

All programs make the finite check of NOTE.md, section 8: a table Fbar of upper bounds for expected distances,
then inequality (6.1) at every discrete state, with all rounding upward. The output g* is the bound.
Programs 1, 2 and 3 were written separately: programs 2 and 3 from the text of NOTE.md, without use of program 1. (The text already
stated the value of program 1 for the three-bin setting.) The table compares programs 1 and 2; program 3 is below,
and has not run the settings with a = 2. Programs 4 and 5 are for the settings with a restricted set of states
and come after it.

| | program 1 | program 2 |
|---|---|---|
| lateral part of the table | three rhombi per hexagon, two-point steps on a grid, interval arithmetic | each hexagon cut into 6 n^2 triangles (n = 128), corner values, exact integer counts |
| heights | lattice law of each gap, convolution | closed form for the law of the sum (128-bit floats with an error allowance), chord bound |
| symmetry of the table | not needed (one entry per difference of cells) | not used |
| table h | float iteration with a half step, single precision, every state stored | odd and even states updated in turn, single precision, every state stored |
| final check | every state, upward rounding | every state, upward rounding |

## program1/

```bash
gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o mcert mcert.c -lm
```

```bash
gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o mcert1a mcert1a.c -lm
```

(gcc 13.3.0 on x86_64 was used.) Usage: `mcert AN AD RHO B DM UN UD NT ZT sweeps E_1 ...`, see the head of mcert.c.
mcert1a.c is mcert.c with the float iteration done in one array (less memory); the table, the final sweep over
all states and the guards are the same text.

| run | command | g* | log | memory, time |
|---|---|---|---|---|
| 7 cells | `./mcert 9 5 1 3 5 5 1296 32 1600 80 32 96` | 0.4319205747 | cert_small_7.log | seconds |
| 37 cells, three bins, a = 19/10 | `OMP_NUM_THREADS=4 ./mcert 19 10 3 4 5 5 1444 64 1600 70 56 144` | 0.4062450892 | cert_37_B4_3bins.log | 6 GB, 27 minutes on 4 cores |
| 37 cells, four bins, a = 19/10 | `OMP_NUM_THREADS=4 ./mcert1a 19 10 3 4 5 5 1444 64 1600 55 40 96 176` | 0.4049637444 | cert_37_B4_4bins.log | 10.4 GB, 73 minutes on 4 cores |
| **37 cells, four bins, a = 2** | `OMP_NUM_THREADS=4 ./mcert1a 2 1 3 4 5 1 320 64 1600 55 40 96 176` | 0.4043705562 | cert_37_B4_4bins_a2.log | 10.4 GB, 67 minutes on 4 cores |

- A run is valid if it ends with the line `CERTIFIED: g* <= ...` and exit code 0.
- `SELFTEST_INF=1 ./mcert 9 5 1 3 5 5 1296 32 1600 80 32 96` puts an infinite entry into the table and must end
  with FAILED and exit code 1 (selftest_inf.log).
- `EVAL=n` adds a direct simulation of the rule on n points (float, not part of the proof). The logs have it.
- `TABLEONLY=1` prints table entries; table_small.txt and table_main.txt are such outputs. check_table.py compares
  them with plain sampling (check_table.log): no entry is below the sampled mean by more than 4 standard errors.

## program2/

```bash
gcc -O3 -march=native -fopenmp -std=gnu11 -frounding-math -ffp-contract=off -fno-fast-math -o cert2 cert2.c -lm
```

Usage: `cert2 AN AD RHO B DM mesh sweeps x_1 ...` (bin edges x_b / lam). Build on the machine that runs it.

| run | command | g* | log | memory, time |
|---|---|---|---|---|
| 7 cells | `./cert2 9 5 1 3 5 128 80 0.4 1.2` | 0.4319014258 | small_7.log | seconds |
| 37 cells, three bins, a = 19/10 | `OMP_NUM_THREADS=4 ./cert2 19 10 3 4 5 128 80 0.7 1.8` | 0.4062426128 | main_37_B4_3bins.log | 2.9 GB, 2 minutes |
| 37 cells, four bins, a = 19/10 | `OMP_NUM_THREADS=4 ./cert2 19 10 3 4 5 128 80 0.5 1.2 2.2` | 0.4049611461 | main_37_B4_4bins.log | 8.5 GB, 4 minutes |
| **37 cells, four bins, a = 2** | `OMP_NUM_THREADS=4 ./cert2 2 1 3 4 5 128 80 0.5 1.2 2.2` | 0.4043679678 | main_37_B4_4bins_a2.log | 8.5 GB, 4 minutes |

- A run is valid if it prints `CHECK: N states visited, LHS-h in [x, y]` with N the number of states and a finite
  x, then `g* <= ...`, and ends with exit code 0. (A finite x shows that every entry of h was finite.)
- sim2.c is a float simulation of the rule and a sampling check of the table (not part of the proof).

Other settings, run with program 2 only (for comparison; none is better than the main setting):

| setting (a = 19/10 unless said, DM = 5, edges in mean gaps) | states | g* | command | log |
|---|---|---|---|---|
| 19 cells, B = 5, edges 0.7, 1.8 | 250,413,560 | 0.4079292425 | `./cert2 19 10 2 5 5 128 80 0.7 1.8` | other/c19_B5_3bins.log |
| 19 cells, B = 5, edges 0.5, 1.2, 2.2 | 788,091,140 | 0.4066780853 | `./cert2 19 10 2 5 5 128 80 0.5 1.2 2.2` | other/c19_B5_4bins.log |
| 19 cells, B = 5, edges 0.4, 0.9, 1.5, 2.4 | 1,919,191,920 | 0.4061166407 | `./cert2 19 10 2 5 5 128 80 0.4 0.9 1.5 2.4` | other/c19_B5_5bins.log |
| 37 cells, B = 5, edge 1.0 | 1,250,859,186 | 0.4074058100 | `./cert2 19 10 3 5 5 128 80 1.0` | other/c37_B5_2bins.log |
| 37 cells, B = 4, edges 0.4, 1.0, 2.0 | 2,129,152,606 | 0.4051194247 | `./cert2 19 10 3 4 5 128 80 0.4 1.0 2.0` | other/c37_B4_4bins_b.log |
| 37 cells, B = 4, edges 0.6, 1.4, 2.4 | 2,129,152,606 | 0.4049816149 | `./cert2 19 10 3 4 5 128 80 0.6 1.4 2.4` | other/c37_B4_4bins_c.log |
| 37 cells, a = 39/20, B = 4, edges 0.5, 1.2, 2.2 | 2,129,152,606 | 0.4044846895 | `./cert2 39 20 3 4 5 128 80 0.5 1.2 2.2` | other/c37_B4_4bins_a195.log |
| 37 cells, a = 41/20, B = 4, edges 0.5, 1.2, 2.2 | 2,129,152,606 | 0.4045763846 | `./cert2 41 20 3 4 5 128 80 0.5 1.2 2.2` | other/c37_B4_4bins_a205.log |

## program3/

```bash
gcc -O2 -fopenmp -frounding-math -o mcheck mcheck.c -lm
```

| run | command | g* | log | memory, time |
|---|---|---|---|---|
| 7 cells | `./mcheck 9 5 1 3 5 32 80 1600 3 32 96` | 0.4319202190 | | seconds |
| 37 cells, three bins, a = 19/10 | `THETA=0.7 OMP_NUM_THREADS=4 ./mcheck 19 10 3 4 5 64 80 1600 3 56 144 1e-10 300` | 0.4062440673 | main_log.txt | 1.8 GB, 25 minutes |
| 37 cells, four bins, a = 19/10 | `THETA=0.7 ./mcheck 19 10 3 4 5 64 80 1600 4 40 96 176 1e-10 300` | 0.4049625833 | main4_log.txt | 5.6 GB, 109 minutes |

- Lateral part of the table: two-point steps on a grid 1/64 for the variables X_0, X_1, X_2 of NOTE.md, section 5; heights on a
  lattice; no grid in r (the square root is taken at every lattice radius that occurs). The table h is stored with the
  storage rule of NOTE.md, section 7.
- ref.py is a slow reference (states as tuples, a dictionary, no symmetry). On five tiny settings it agrees with mcheck in all
  ten printed digits (refs.sh, ref_out.txt). It also runs the rule on random points and samples table entries.
- tests_out.txt: variants and deliberate errors on the small setting. tablecheck.sh, tablecheck_out.txt: the main table
  on finer lattices; every entry goes down, as upper bounds must.

## Programs 4 and 5: a restricted set of states (NOTE.md, section 4a)

Both make the check (6.1) at every allowed state, with the storage rule of NOTE.md, section 7 for the table h.

| | program 4 | program 5 |
|---|---|---|
| made from | program 1: the part for the table Fbar is the same text | program 2: the same table code |
| arithmetic of the check | interval arithmetic in one rounding mode | double precision, every operation rounded upward |
| allowed states, decisions, storage rule | own code (not made from program 5) | own code (not made from program 4) |
| table h | read from the file that program 5 wrote (it can also compute its own) | odd and even states updated in turn, single precision |
| final check | every allowed state | every allowed state |

The sets of allowed states are called A65 (main setting) and A55 as in NOTE.md, section 1.

**The table h of program 4 comes from program 5.** For the two settings with 37 cells program 4 ran with `HFILE` and
sweeps = 0: it read the table that program 5 had written with `HOUT` and ran only its certified final sweep.
This is allowed because the check (6.1) may use any table h >= 0 of finite numbers (NOTE.md, Lemma 6.1 and
section 7): the bound g* is computed from h by the final sweep itself, and with a poor or wrong table the result
is still a valid bound, usually a larger one. Program 4 builds its own table Fbar, tests the allowed set, and reads every h through its own storage
rule. What it shares with program 5 is the file and the order of the numbers in it.

The table files are not in this folder. The run lines of program 5 below write them.

| setting | file | bytes | sha256 of the file that was used |
|---|---|---|---|
| A65 (main) | c6.h4 | 8,341,462,276 | 2db9e647d515758faf97b00f7f36af2b4f1ace994e9091e5e3610078bc1ff53b |
| A55 | c5.h4 | 5,387,379,316 | 9c3266d7999a3a06fc5983810dd75470a04a91d1021c249b6ce2e816f20ac81c |

Each checksum was tested again after the run of program 4. A new run on another machine or compiler may give a
file that differs in late digits; that does not matter, since any table is allowed.

### program4/

```bash
gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o mcertr2 mcertr2.c -lm
```

```bash
gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o mcertr mcertr.c -lm
```

mcertr2.c is the program. mcertr.c is its first version and made the run of A55; mcertr2.c differs from it in
18 lines, all before the sweeps or in messages: stricter checks of KMAX and WCAP, a stop (in place of a
replacement by 0) if an entry of the table file is not a finite number >= 0, and a test of the sizes of the
number types.

Usage: `[KMAX=k_0,...,k_{DM-1}] [WCAP=k:mu:b,...] [HFILE=file] mcertr2 AN AD RHO B DM UN UD NT ZT sweeps E_1 ...`,
see the head of mcertr2.c. KMAX is condition (K) and WCAP is the list of triples of condition (W).

| run | command | g* | log | memory, time |
|---|---|---|---|---|
| **37 cells, B = 5, DM = 7, four bins, a = 2, set A65** | `KMAX=1,2,3,4,5,4,2 WCAP=5:4:2,4:5:2 HFILE=c6.h4 EVAL=20000000 OMP_NUM_THREADS=4 ./mcertr2 2 1 3 5 7 1 320 64 1600 0 40 96 176` | 0.3989237847 | cert_A65.log (and .err, its progress lines) | table 8.3 GB, 225 minutes on 4 cores |
| the same with the set A55 | `KMAX=1,2,3,4,5,3,2 WCAP=5:4:2 HFILE=c5.h4 EVAL=20000000 OMP_NUM_THREADS=4 ./mcertr 2 1 3 5 7 1 320 64 1600 0 40 96 176` | 0.4000142928 | cert_A55.log (and .err) | table 5.4 GB, 84 minutes on 4 cores |
| A55 with 7 cells, own table h | `KMAX=1,2,3,4,5,3,2 WCAP=5:4:2 PATHCHECK=1 ./mcertr 2 1 1 5 7 1 320 64 1600 40 40 96 176` | 0.4230580457 | pathcheck_A55_7cells.log | seconds |

- A run is valid if it prints the intended line `allowed states: KMAX = ...; WCAP = ...`, the line
  `final sweep: ... states checked N of N` with N the number of allowed states, ends with `CERTIFIED: g* <= ...`
  and has exit code 0. The last line of cert_A65.log, `c6.h4: OK`, is the checksum test of the table file after
  the run.
- With HFILE, mcertr2 stops if an entry of the file is not a finite number >= 0. mcertr replaces such entries by
  0 (which is again a valid table) and prints how many: `table read from HFILE (entries set to 0: 0)` in
  cert_A55.log.
- The program stops without a bound if an allowed state has no allowed decision (condition (E) of the note).
- `PATHCHECK=1` computes every table index a second time by a slow general function (for small runs).
- tests.sh, tests.log: with the restrictions off, the same digits as program 1 on four settings; with
  restrictions, six settings with 7 cells against ref_restrict.py (a slow float reference: states as tuples, no
  symmetry, no index arithmetic), each with a direct simulation of the rule; a table read back from a file; the
  guards. With 4 x 10^6 points the simulated cost scatters by about 0.0001 around g*; in tests.log it is a little
  above g* in all six rows. sim_long.log has the same six settings with 2 x 10^8 points: there it is below g* in
  all six. selftest_inf.log: an infinite table entry ends with FAILED. These are tests of mcertr.
- tests_v2.log: mcertr2 on bad inputs (all stop with exit code 1), on a table file with a NaN (stops), and on
  good inputs.
- hlist_example.txt: the order of the table file, written as text for a small setting.

### program5/

```bash
gcc -O3 -march=native -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o mnext mnext.c -lquadmath -lm
```

Usage: `[KMAX=..] [WCAP=..] [TOL=x] [FULL=1] [HOUT=file] mnext AN AD RHO B DM mesh sweeps x_1 ...` (bin edges
x_b / lam), see the head of mnext.c. Build on the machine that runs it.

| run | command | g* | log | memory, time |
|---|---|---|---|---|
| **37 cells, B = 5, DM = 7, four bins, a = 2, set A65** | `KMAX=1,2,3,4,5,4,2 WCAP=5:4:2,4:5:2 TOL=1.5e-6 VERB=1 FULL=1 HOUT=c6.h4 OMP_NUM_THREADS=4 ./mnext 2 1 3 5 7 128 80 0.5 1.2 2.2` | 0.3989130165 | main_A65.log | table 8.3 GB, 135 minutes on 4 cores |
| the same with the set A55 | `KMAX=1,2,3,4,5,3,2 WCAP=5:4:2 TOL=1.5e-6 VERB=1 FULL=1 HOUT=c5.h4 OMP_NUM_THREADS=4 ./mnext 2 1 3 5 7 128 80 0.5 1.2 2.2` | 0.4000034618 | main_A55.log | table 5.4 GB, 56 to 84 minutes on 4 cores |

- Only a run with `FULL=1` gives a bound. It is valid if it prints the intended line `KMAX: ... WCAP: ...`, then
  `ALL N allowed states: LHS-h in [x, y]` with N the number of allowed states and a finite x, then `g* <= y`,
  and has exit code 0. The bound is y. Without FULL=1 the program prints the range over the stored states only (the line
  `FLOAT STAGE`), which is not a bound.
- The program stops if an allowed state has no allowed decision, if a stored h is not a finite number >= 0, or
  if the number of states of the final pass is not the number of allowed states. (The scan of the whole table for
  non-finite numbers is in the build above; a build with the two-byte table option H16 has that test only in the
  final pass.)
- `TOL=1.5e-6` ends the float sweeps when both ranges are below it (in single precision they stop shrinking
  near 1e-6 at this size).
- main_A55.log is from a second run of that setting. The first run was made with mnext.c before three small
  changes (the head comment, an explicit stop if a stored h is not finite, the line `g* <= ...`); it gave the
  same lines and the same table file, bit for bit, and its table file is the one that program 4 read.
- pairs.sh, pairs_small.log, pairs_19cells.log: programs 4 and 5 on the same settings (four with 7 cells, A55
  and A65 with 7 cells in place of 37, and A55 with 19 cells). Program 5 writes its table, program 4 reads it
  and runs its final sweep with PATHCHECK. The numbers of allowed and stored states agree, there are 0 index
  mismatches, and the value of program 4 is a little above that of program 5. The 19-cell pair was run with
  mcertr, the others with mcertr2.
- check_kmax.py: a slow reference for program 5 on tiny settings (states as tuples, no symmetry), with a direct
  run of the rule on random points.
- count_states.py: the numbers of allowed and stored states from the formula of NOTE.md, section 6:
  `python3 count_states.py 3 4 5 7 1,2,3,4,5,4,2 5:4:2,4:5:2` prints 65 lag sets, 12,859,754,337 allowed states
  and 2,085,365,569 stored; with `1,2,3,4,5,3,2 5:4:2` it prints 55, 8,305,543,107 and 1,346,844,829.

Machine of the runs with 37 cells: 4 cores with AVX-512, 16 GB of memory, gcc 13.3.0 on x86_64. The work of a
final sweep grows with the number of terms of (6.1) times the number of allowed decisions, summed over the
states; for A65 that is 2.2 times the work for A55.

## Files

CHECK.md is the record of the four runs with 37 cells and a restricted set of states (run lines, key output
lines, times, memory, checksums of the table files).

SHA256SUMS lists the checksums of all other files of this folder.
