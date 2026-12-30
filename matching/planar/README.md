# Lower bound for the planar random matching constant (113a): release files

The statement and the proof are in PROOF.md. The result is computer-assisted and not peer reviewed.

**Stated bound:** beta_MM(2) >= 0.2774 (program 1: 0.2774105699, program 2: 0.2774838894; the weaker one, rounded down).
Earlier lower bounds: 1/4 [Pap1977], 0.2735 [Eri2026-OC], 0.27357 [Eri2026-MM], 0.2740588764 [Ye2026-MM],
0.2764107204 [Tir2026-113a], 0.277078809465 [Gast2026-MM].

**Credits.** The method is not ours. The vertex rule is L. Eriksson's. The cap, the three-disc cut, the
single-linkage triples with the blossom term and the correction of third order for this rule are
N. Tiruviluamala's; the inequality behind the correction is the Bonferroni inequality of order three in the form
of Boros and Prekopa. Odd cuts were used first for this constant by L. Eriksson, isolated triples by Z.-N. Ye and
in an earlier certificate. Ours is only the sharper evaluation of the same integrals: exact areas of unions of
discs, box bounds with the mean of the empty area, and no packing cap (PROOF.md, section 9). The claim
0.277078809465 of J. Gast appeared while this was computed; nothing of it is used (PROOF.md, attribution).
Full references are in PROOF.md.

## What is certified

With a = 17/20, b0 = 1/2 and slices of the level of length 1/128 (PROOF.md, Proposition 8.1):

    beta >= 1/4 + sum over the slices of [ W_j - A_j + max( 0 , max over i of ( c2(i) B_j - c3(i) C_j ) ) ] + J_lo.

| term | meaning | float value | program 1 | program 2 |
|---|---|---|---|---|
| sum of W_j | nearest point not bad | 0.039433 | >= 0.0394329184 | >= 0.0394331946 |
| sum of A_j | first moment of the bad points, with the three-disc cut | 0.01514 | <= 0.0151947176 | <= 0.0152035925 |
| sum of B_j | pairs of bad points | 0.00289 | >= 0.0027506065 | >= 0.0028091437 |
| sum of C_j | triples of bad points | 0.00030 | <= 0.0004027880 | <= 0.0003791716 |
| J_lo | blossoms | 0.00084 | >= 0.0008245492 | >= 0.0008243150 |
| beta | | 0.2777 | >= 0.2774105699 | >= 0.2774838894 |

Both programs use boxes, so they stay below the float value; most of the distance is in the triples. The two
programs were written separately: program 2 from SPEC.md alone, without the first program.

| | program 1 | program 2 |
|---|---|---|
| rounding | downward, upper ends as negated lower ends | downward, upper ends by negation; its own interval file |
| areas | union of up to 5 discs by the arc formula with intervals | intersections and unions of up to 6 discs, two methods |
| empty area of three discs | area of the union | sums of single areas and lenses, the triple overlap bounded |
| cells | rings with an even number of sectors per ring | rings with the same number of sectors, one table per slice |
| output | decimals with 17 digits, read on the safe side | hexadecimal doubles |

## The two runs of each program

Each program has a first run of all 64 slices and a finer run that goes through the slices from x = 1/2
downward. Every part line is a proved bound of the integral of its slice, so for each slice and each quantity the
better line is taken (the largest W and B, the smallest A and C).
At the time of this text the finer run has reached 32 of 64 slices in program 1 and 31 of 64 in
program 2; the other slices use the first run.

| | program 1 | program 2 |
|---|---|---|
| first run | run/medium.txt | run_coarse/out.txt |
| finer run | run/full.txt | run_full/out.txt |
| slices with A, B, C from the finer run | A: 31, B: 31, C: 32 | A: 32, B: 32, C: 31 |
| sum by the program's own script | run/sum.txt | sum.txt |

SLICES.txt lists, slice by slice, the value, the run and the grid of every line taken.

## program1/

```bash
gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -o c113a c113a.c -lm
```

```bash
./run.sh medium 20 40 8 320
```

```bash
./run_full.sh ./c113a run/full 36 80 32 1280
```

```bash
./c113a j 1000 16 8 > run/J.txt
```

```bash
python3 sum.py run/medium.txt run/full.txt run/J.txt
```

Its README.md has the rules and all commands. The first run and run/J.txt were made with exactly the source
files of this folder (run/BUILD.txt); the finer run with the same files (run/SOURCES.sha256). The sums are added
thread by thread, so a second run can differ in the 12th digit of a value; every such value is a valid bound.

## program2/

```bash
gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math m113.c -o m113 -lm
```

```bash
python3 sum113.py run_coarse/out.txt run_coarse/J.txt run_full/out.txt run_full/J.txt
```

Its README.md has the rules and the tests, COMMANDS.md the commands of both runs, RESULT.md the sums. The
specification it names is SPEC.md, one folder up. The first run was made with exactly the source files of this
folder (gcc (Ubuntu 13.3.0-6ubuntu2~24.04.2) 13.3.0, 4 threads, start 2026-12-30T04:16:53Z, end 2026-12-30T04:24:21Z); the finer run with the same files (run_full/sha256.txt).

## readd.py

```bash
python3 readd.py
```

Adds all part lines of both programs again in exact rational arithmetic with code of its own, takes the better
line of the two runs for each slice and quantity, checks that all 64 slices are there, repeats the two final
lines, compares them with the lines of the programs' own scripts, and checks that the stated bound is not above
the weaker one. It must end with `ALL TESTS HOLD`. With `-v` it prints the list SLICES.txt.

## SPEC.md

The statement and the five integrals as they were given to the writer of program 2, with test values. PROOF.md
is the full text; the head of SPEC.md says which names differ.

## sim/ (not part of the proof)

areas.py is a float routine for areas of unions of discs. t_values.py makes the test values of SPEC.md, section
9, again. sim2d.py simulates the rule on uniform points on a torus from the definitions alone (ana.py adds the
runs). mc_int.py is a Monte Carlo value of the moment integrals, j_int.py a midpoint value of the blossom
integral. t_box.py tests the box bounds of PROOF.md, section 9, on random boxes; t_lemmas.py tests Lemmas 2.1,
3.1, 3.2, 3.3 and 7.1 on random planar sets. The outputs are next to the scripts; RESULTS.txt collects them.

## Files

SHA256SUMS lists every file of this folder. LICENSE: MIT.
