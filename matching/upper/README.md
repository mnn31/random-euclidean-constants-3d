# Upper bound for the 3D random matching constant (115a): release files

The statement and the proof are in NOTE.md. The result is computer-assisted and not peer reviewed.

**Stated bound:** beta_MM(3) <= 0.4043706 (four bins, a = 2; program 1: 0.4043705562, program 2: 0.4043679678). Previous upper bound: 0.4188 [BvR1990].

## What the programs do

All three programs make the finite check of NOTE.md, section 8: a table Fbar of upper bounds for expected distances,
then inequality (6.1) at every discrete state, with all rounding upward. The output g* is the bound.
They were written separately: programs 2 and 3 from the text of NOTE.md, without use of program 1. (The text already
stated the value of program 1 for the three-bin setting.) The table compares programs 1 and 2; program 3 is below,
and has not run the main setting a = 2.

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

## Files

SHA256SUMS lists the checksums of all other files of this folder.
