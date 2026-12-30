# Lower bound for the 3D random matching constant (113b): release files

The statement and the proof are in PROOF.md. The result is computer-assisted and not peer reviewed.

**Stated bound:** beta_MM(3) >= 0.2963 (program 1: 0.2963180825, program 2: 0.2963137571; the weaker one, rounded down).
Earlier lower bounds: 0.2769 [BvR1990], 0.2934 (folder matching/ of this repository), 0.2945778054 [Ye2026-MM],
0.2950595577 [Tir2026-113b], 0.296153568564 [Gast2026-MM].

**Credits.** The vertex rule is L. Eriksson's. The cap, the single-linkage triples and the blossom term are
N. Tiruviluamala's. Isolated triples were used first for this constant by Z.-N. Ye. The star
term (PROOF.md, section 6) was found here separately, but J. Gast published nearly the same correction first
(30 December 2026). Our addition is the two programs, and exact unions of three balls in the star and blossom
integrals. Full references are in PROOF.md.

## What is certified

With a = 3/4, b0 = 8/25 (PROOF.md, Proposition 8.1):

    beta >= (E r/2) ( 1 + I1 - I2 + I3' + J ),      I2 = I20 - I2c.

| term | meaning | float value | program 1 | program 2 |
|---|---|---|---|---|
| E r/2 | half the mean nearest-neighbour distance | 0.276980139183 | >= 0.276980126753 | >= 0.276980139181 |
| I1 | nearest point not bad | 0.0992603887 | >= 0.0992603740 | >= 0.0992596874 |
| I20 | first moment of the bad points, no cut volume | 0.0394573349 | <= 0.0394698812 | <= 0.0394763812 |
| I2c | gain of the cut volume | 0.0011508 | >= 0.0010829769 | >= 0.0011050948 |
| I3' | star term | 0.00586 +- 0.00003 | >= 0.0051038499 | >= 0.0050243617 |
| J | blossoms | about 0.00396 | >= 0.0038398038 | >= 0.0038886970 |
| beta | | 0.29658 | >= 0.2963180825 | >= 0.2963137571 |

Both programs use boxes and bounds of first order, so they stay below the float value. The two programs were
written separately: program 2 from program2/SPEC.md alone, without the first program.

| | program 1 | program 2 |
|---|---|---|
| rounding | upward, lower bounds as negated upper bounds | downward, upper bounds as negated lower bounds |
| volume of three balls | slices across an axis through two centres, sums of exact lenses of two discs | closed formula (ball3.h), enclosure at one corner |
| bound on a box | nested balls in the radial variables, a moved ball costs (3/4) R^2 rho | monotonicity of the union in radii and distances (GEOMETRY.md) |
| star variables | x, s_q, s_z, u_q, w, psi | x, s_q, s_z, u_q, u_z, cos(phi) |
| E r/2 | series of the integral of exp(-K r^3) on [0, 3/2] | incomplete gamma series |

## program1/

```bash
for p in star term1 bloss total; do gcc -O2 -march=native -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o $p $p.c -lm; done
```

(gcc 13.3.0 on x86_64 was used; the machine needs a fused multiply-add.) The head of each file says what it
bounds and how. Runs (4 threads where no other number is given):

| term | command | value | log, part lines | time |
|---|---|---|---|---|
| I1, I20 | `./term1 4000000 12800 2` | I1 - I20 >= 0.0597904928 | logs/t1_12800.log | 20 s |
| I2c | `./term1 cut 256 2 2048 0.005` | >= 0.0010829769 | logs/cut_256.log | 30 min on 2 threads |
| I3' | `./star 128 2 128 32 128 0.02 p.prog` | >= 0.0051038499 | logs/s_128_2.log, logs/s_128_2.prog | 73 min |
| J | `./bloss 400 200 128 0.01 p.prog` | >= 0.0038398038 | logs/b_400_200.log, logs/b_400_200.prog | 20 min on 2 threads |
| E r/2 and beta | `./total 0x1.e9cdc070ce02bp-5 0x1.1be55a9aa1bdcp-10 0x1.4e7c64b3869b3p-8 0x1.f74a700b4d056p-9` | beta >= 0.2963180825 | logs/total.log | under 1 s |

- star.c is the file that made the star log (tag star-3 in the progress file). ball.h got three range checks
  after that run was started (the stop "too many slices"); no arithmetic was changed. Parts 0 to 12 and part 40 of the star
  run of the table above (`128 2 128 32 128 0.02`) were made again with the two files of this folder: the same
  lines as in its progress file.
- The hexadecimal part lines of `star`, `bloss` and of I20 and I2c do not depend on the number of threads. The
  sum I1 of `term1` is added thread by thread, so its last digits do (every such value is a valid lower bound);
  the log was made with 4 threads.
- `star` and `bloss` write one line `PART number value ... .` for each part to a progress file as soon as the
  part is done; a second start with the same parameters reads the file and goes on. `term1` prints its part
  lines to its log. The values are hexadecimal doubles.
- A run is valid if its log ends with a line `RESULT ...` (for `total`: the line `beta_MM(3) >= ...`).
- `./star test` prints enclosures to compare with the test values of program2/SPEC.md, section 7.


## program2/

```bash
gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -o cert2 cert2.c -lm
```

This is the frozen version of program 2 (level A). Its own README.md has the rules, the commands and the table of results; GEOMETRY.md has the proofs of the
closed forms and of the monotonicity it uses; SPEC.md is the text it was written from. The part lines are in
run/, the sums in run/SUM_A.txt.

## readd.py

```bash
python3 readd.py
```

Adds all part lines of both programs again in exact rational arithmetic, compares with the printed sums (in the
right direction), repeats the two final lines and checks that the stated bound is not above the weaker one.
The names of the logs it reads are in program1/logs/RUNS.txt. It must end with `ALL TESTS HOLD`.

## sim/ (not part of the proof)

sim.py and sim2.py simulate the rule on uniform points on a torus (ana.py adds the runs; RESULTS.txt is the
output for a = 0.6 to 0.8). istar3.py is a Monte Carlo value of the star integral. testvals.py makes the test
values of program2/SPEC.md.

## Files

SHA256SUMS lists every file of this folder. LICENSE: MIT.
