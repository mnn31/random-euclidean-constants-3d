# Second pair of programs (A2, B2)

Written from NOTE_LOW.md and the two table files alone, separately from the first pair (`../pair1`): own
interval arithmetic, own cell and box rules within the rules of the note, own tests.

| file | what |
|---|---|
| ivl.h | intervals with outward rounding; exp, atan, acos enclosed by series (no library function) |
| tab.h | reads a table, tests that it is complete and monotone |
| A2.c | lower bound of 2 sum pi_c f_c - Pair(f) |
| B2.c | lower bound of G(f) |
| NOTE_A2B2.md | what the two programs compute, the proofs of their two added steps, tests, results |
| k10/ | the same programs for the table with 10 radii (A2k.c, B2k.c: with checkpoints, and with the boxes cut by c = a + b as a third part), its runs and tests; README.md there |
| t_ivl.c | test of ivl.h against quad precision (logs/t_ivl.log: 14,000,000 tests, 0 not enclosed) |
| t_union.py | union volumes of B2 against a grid count that uses none of its formulas (logs/t_union.log) |
| direct.py | direct enumeration for the small table (float): pi_c, Phi(s) by all 4^8 count vectors, Pair; H at a triangle by inclusion and exclusion |
| sim.c | the three terms from simulated points on a torus (float; uses only the points and the table) |
| SHA256.txt | sha256 of the sources, tables and the two main logs, as written after the runs |
| logs/ | outputs |

Build: `gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -o A2 A2.c -lm` (the same for B2).

Runs: `./A2 ../tables/table_K6.txt 10000` (41 s) and `./B2 ../tables/table_K6.txt 30` (41 minutes on 4
threads). In the logs the folder of the tables is called `in/`; the files are the same (SHA256.txt).

The last line of each program gives the bound also as an exact hexadecimal double. Printed decimals of lower
bounds can be one unit too large in the last digit (the programs run with upward rounding, and the C library
then rounds printed decimals upward), so take the hexadecimal value. NOTE_A2B2.md section 6 has the exact
values.

The head comments of A2.c and B2.c say "second writer": that means this second pair. The head comment of B2.c
says "R_2 = R_3 in (k/M, (k+1)/M]"; read: R_2 = max(a, c) and R_3 = max(b, c) both lie in that interval. The
sources are left as they were run.
