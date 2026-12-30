# G, program 1 (O1.c): lower bound of the triangle term

Manan Gupta, 30 December 2026. Computer-assisted, not peer reviewed.

What is computed: G of PROOF.md (section 5) with the class rule of section 6, by the finite sum of section 7 and the
box rule of section 9. The same in the words of a specification: ../SPEC.md (the comments of O1.c cite its sections).

## Result

| box side | G >= | hexadecimal | boxes | union volumes | time, 4 threads |
|---|---|---|---|---|---|
| 1/160 | 0.0088263278 | 0x1.21389ac5218d2p-7 | 1,545,152 | 290,540,382 | 43 min 40 s |
| **1/320** | **0.0091742190** | 0x1.2c9eed5a800ecp-7 | 12,371,991 | 2,198,975,839 | 4 h 39 min 6 s |

At side 1/160: first part >= 0.0086923057 (0x1.1cd458624e858p-7), second part >= 0.0001340221
(0x1.191098b4c1e94p-13). At side 1/320: first part >= 0.0090928696 (0x1.29f484e852a12p-7), second part >=
0.0000813493 (0x1.55343916b6d05p-14). Float value of G: about 0.00955 (tests/TESTS.md section 4).

## Files

| file | what |
|---|---|
| O1.c | the program (329 lines) |
| ivl.h | interval arithmetic with rounding upward; exp, arc cosine, arc tangent by series |
| tab.h | reads the table and tests (T2) |
| run_o1.sh | build and run; a stopped run goes on from its part file |
| table_K20_ov.txt | the table (the same file as ../table_K20_ov.txt) |
| logs/RUNS.txt | the list of finished runs, read by ../readd.py |
| logs/O1_table_K20_ov_M_m8.log, .ckpt | run at box side 1/160: log and part lines |
| logs/O1_table_K20_ov_M_m16.log, .ckpt | run at box side 1/320: log and part lines (274 and 546 groups) |
| tests/TESTS.md, tests/mc_point.py, tests/box_check.py | float tests (not part of the proof) |

sha256 of every file: ../SHA256SUMS. Source sum of the runs (first 16 hexadecimal digits of the sha256 of O1.c, ivl.h,
tab.h in this order): fd89953078da46e0; it is in the head line of every part file and in every log.

## How to repeat

    ./run_o1.sh table_K20_ov.txt 8          # box side 1/(20*8) = 1/160
    ./run_o1.sh table_K20_ov.txt 16         # box side 1/320 (4 hours 39 minutes on 4 cores)

gcc 13.3.0 with OpenMP; the flags of run_o1.sh are needed (-frounding-math -ffp-contract=off -fno-fast-math). The log
ends with the three lines "first part >=", "second part >=", "O1: G >= ...". The program stops with "NO BOUND" if a
rounding test fails, if a group is missing or if a group is twice in the part file.

## Part lines

logs/*.ckpt: a head line

    O1-2 src=<source sum> fam=M K=20 M=<1/box side> N=<slices> groups=<number> second=1 damage=0 table=<sum of the table values>

and one line for each group of boxes (a group is all boxes with the same j - i):

    group <g> <X> <Y> <boxes> <union volumes> sum <check sum of the line> end

X and Y are hexadecimal doubles, rounded down, and contain a lower bound of pi^2:

    first part = (sum of X) / (6000 M^7),      second part = (sum of Y) / (3 M^7),      G >= first part + second part.

(X adds pi^2 mult (2i+1)(2j+1)(2k+1) Hb with Hb in units of 1/(1000 M); Y adds pi^2 mult i j k Qb; mult = 6, 3, 1 is six
times the share of the box, PROOF.md (R4).) The check sum is FNV-1a over the line, started from the FNV-1a sum of the
head line. A line with a wrong check sum is not used and its group is computed again. ../readd.py tests the check
sums and adds the lines in exact arithmetic.

## Modes of the program other than the bound (floats; used by the tests)

`O1 H TABLE m i j k` box bound of one box; `O1 P TABLE m i j k` point value at the midpoint; `O1 F TABLE m` midpoint
rule; `O1 S TABLE m n` every n-th box. Environment: FAM=E the family E; DAMAGE=1, 2, 3 copies that are wrong on
purpose (they print "NOT A BOUND"); NOSECOND=1 without the second part.

## Cross-checks

tests/TESTS.md: the formula against a simulation from the definition at eight triangles, at one of them also for the family E (all nine
within 1.2 standard errors); the lens, the products of cells and the type at x each tested apart with the damaged copies; the box bound
against point values inside ten boxes; stop and restart give the same bits; sanitizers clean.

Program 2 (../G_program2) gives G >= 0.0091585788 with another box rule; the eight test values of H of this program
lie inside its intervals at the same triangles (../G_program2/tests2.txt).
