# beta_TSP(3) <= 0.8778805: the buffer rule in hexagonal columns

Manan Gupta, 26 December 2026. Computer-assisted, not peer reviewed. The text is NOTE.md. It improves the upper
bound of ../buffer/NOTE.md (0.8940129, square columns).

The buffer rule of ../buffer/ is kept as it is: the same rule, the same discrete state, the same inequality (5.1)
and its proof. Only the columns change. Their cross-section is a regular hexagon of area a^2, cut into rhombic
cells (27, or 12 in the earlier setting) instead of 16 squares, and the columns are linked by a snake through the
hexagonal tiling. A point of a hexagonal column is on average closer to the other points of its column than a
point of a square column of the same area, and a finer cut into cells tells the rule more about where the
points are.

In the newest setting the rule is also restricted: it takes only choices that lead to a state of a fixed list
(NOTE.md, section H9). A restricted rule is still a rule of the kind of the note, so the proof stays; the list
makes the table of the finite check small enough for lag 7 and five gap bins.

| setting (a = 17/10, buffer of 4) | first program | second program | stated |
|---|---|---|---|
| **27 cells, lag 7, five gap bins (edges 0.25, 0.6, 1.1, 1.8 mean gaps), rule restricted to a list of 32,156 classes of states** | 0.8778765895 (hexlist.c) | 0.8778804252 (colnext.c) | **0.8778805** |
| 27 cells, lag 6, three gap bins (edges 0.55, 1.5 mean gaps) | 0.8821992886 (hexsym.c) | 0.8822028685 (colsym.c) | 0.8822029 |
| 12 cells, lag 6, four gap bins (edges 0.3, 0.8, 1.6 mean gaps) | 0.8895530906 (hexcert.c) | 0.8895612960 (colcert.c) | 0.8895613 |
| 12 cells, lag 6, three gap bins (edges 0.4, 1.2 mean gaps) | 0.8920746348 (hexcert.c) | | |

The two programs were written separately; the second from the proof text. The weaker value is stated:
**beta_TSP(3) <= 0.8778805** (27 cells without a list: 0.8822029; 12 cells: 0.8895613; square columns:
0.8940129). The two values of a line differ by a few 1e-6 because the programs bound the table of step lengths
in different ways (NOTE.md, sections H4.4 and H8).

Page row (3D tour, upper bound): 0.8779, previous 0.8823.

## What is new for the restricted rule (27 cells, lag 7, five bins)

- In the proof: the remark of section 5 of the note is used in the form "closed under the steps of the policy,
  with (5.1) at the choice of the policy" (NOTE.md, section H9, parts A3 and A4). Nothing else.
- The rule may use only the states of a list of 32,156 classes (program2/list27/allow_L7b5_200.txt). How the
  list was found plays no part in the proof (program2/list27/LIST.md). Each program builds the allowed set from
  the list by itself and stops if a start state is not allowed.
- The table of the finite check has 111,851,324,388 allowed post-decision states. It is stored by classes of
  words and by a pair of cells: 2,570,901,606 numbers. The check is made at every one of the 111,851,324,388
  states.

| | first program (hexlist.c) | second program (colnext.c) |
|---|---|---|
| allowed post-decision states | 111,851,324,388 | 111,851,324,388 |
| stored numbers | 2,570,901,606 | 2,570,901,606 |
| table of the check | own value iteration, table after 23 sweeps | own value iteration, 26 sweeps, 8,250 s |
| check at every state | 16,116 s on 4 threads (2,511 parts), 26 Dec 2026, 16:16 to 20:46 UTC | 11,792 s on 4 threads (168 blocks of at most 10^9 states), 26 Dec 2026, 11:04:00 to 14:20:32 UTC |
| memory | one table of 10.28 GB; the second table of the iteration in a file | one table of 10.28 GB in use in the check (the program allocates a second one of the same size and does not touch it); two tables in the iteration, one of them in a file |
| states checked | 111,851,324,388, interval failures 0 | 111,851,324,388, bad entries 0 |
| **g*** | **0.8778765895** (exact largest value: 0x1.c1790a53206f0p-1) | **0.8778804252** (exact: 0x1.c1798b0761518p-1) |

## What is new for 27 cells

- Nothing in the proof: NOTE.md, sections H1 to H5, is written for a cut into 3 G^2 cells.
- With 27 cells, lag 6 and three bins the table of the finite check has 7,547,525,082 entries. Both programs
  store it by a pair of cells under the six maps of the cell pattern (NOTE.md, section H6): 1,304,510,508
  numbers. The check itself is made at every one of the 7,547,525,082 post-decision states. The two programs use
  different pairs.
- hexsym.c is hexcert.c with this storage rule and with the 50 configurations that can occur (section H5).
  colsym.c is colcert.c with its storage rule. In both, the part that computes the table of step lengths is
  the text of the earlier program.

## Files

| file | what it is |
|---|---|
| NOTE.md | the changes to the buffer note (sections H1 to H10: cells, tiling, table, finite check, storage rule, results, the restricted rule in H9) |
| program1/hexlist.c | first program for the restricted rule (C, OpenMP); iv.h, ivexp.h as for hexsym.c |
| program1/list27/ | the run of hexlist.c for the restricted rule: scripts, logs, the file of the 2,511 finished parts, and its check |
| program2/colnext.c | second program for the restricted rule (C, OpenMP, no other files needed) |
| program2/list27/ | allow_L7b5_200.txt (the list) and LIST.md (how it was made); run.sh, cert27.log (the check at every state), ckpt.txt (the 168 finished blocks), reread.log (the block file read again by the program); table_e.sh, table_e.log (the value iteration that made the table of the check); sel.py, mklist.py, refnext.py, reference_simple_rules.log (tools and tests, not part of the proof) |
| program1/hexsym.c | first program for 27 cells without a list (C, OpenMP); iv.h, ivexp.h are the interval headers of ../../mst/interval/ |
| program1/logs27/ | main_27_B4_lag6_3bins.log (the main run; the .err file holds the progress lines), small_tests.log, the three runs of the test setting with 27 cells and B = 4, selftest_inf.log (a deliberate failure must end with FAILED) |
| program2/colsym.c | second program for 27 cells without a list (C, OpenMP, no other files needed) |
| program2/logs27/ | main_27_B4_lag6_3bins.log (the main run), small_settings.log (colcert.c and colsym.c side by side), scan_width.log, tune_edges_12cells.log (choice of a and of the two bin edges, 12 cells) |
| program1/hexcert.c, program1/RESULT.md and the other files of program1/ | first program for 12 cells, its runs and logs |
| program1/check_table.py, table_small.txt | a float check of the table against sampling (not part of the proof) |
| program2/colcert.c, program2/CHECK.md, program2/logs/ | second program for 12 cells, its write-up and logs; section 4 of CHECK.md is the write-up of colnext.c |
| program2/ref.py, fcheck.py | float reference values for small settings (not part of the proof) |
| SHA256SUMS | sha256 of every other file of this folder |

## Rerun, restricted rule (27 cells, lag 7, five bins)

Second program:

    cd program2
    gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -D_GNU_SOURCE -o colnext colnext.c -lm
    # 1. the table of the check (float value iteration; no bound is printed)
    NOFINAL=1 LUMP=1 DISK=e2.tmp DUMPE=e.bin ALLOW=list27/allow_L7b5_200.txt \
        OMP_NUM_THREADS=4 ./colnext h3 289 100 4 7 64 80 1600 5 20 48 88 144 2e-6 45
    # 2. the check at every allowed state, with the table as it is (no sweeps)
    LUMP=1 ALLOW=list27/allow_L7b5_200.txt LOADE=e.bin CKPT=ckpt.txt BLOCK=1000000000 \
        OMP_NUM_THREADS=4 ./colnext h3 289 100 4 7 64 80 1600 5 20 48 88 144 0 0

Step 1 took 8,250 s and step 2 11,792 s on 4 threads. Step 1 needs one table of 10.28 GB in memory and two
files of 10.28 GB (e2.tmp, e.bin); step 2 reads e.bin (10.28 GB in memory; a second table of the same size is
allocated and not touched). Last line of the run: `CERTIFIED  g* <= 0.8778804252`. A new step 1 was not tested
to give the same table bit for bit; with another table step 2 prints another valid value near this one. With
`CKPT=file` a stopped step 2 goes on from its finished blocks, but only with the same table.

The run in the logs was built with `gcc -O2 -fopenmp -frounding-math -D_GNU_SOURCE`; with gcc 13.3.0 the full
line above gives the same binary file. Its table was made by an earlier build of the program with the same
options of step 1 (and with a simulation switched on, see table_e.sh). The first line of the logs names the
program "colcert" and the head comment of colnext.c calls it a tool of the float stage (neither was changed
after the run; the options are listed in program2/CHECK.md, section 4).

A quick test (a few seconds each): without a list colnext.c prints the digits of colsym.c, and a list gives
the digits of the simple rule that it describes:

    ./colnext h3 289 100 3 4 32 80 1600 2 56 5e-6                      expected: CERTIFIED  g* <= 0.9078478549
    python3 list27/mklist.py 3 4 2 "0,1" "3:0" > small_list.txt        (47 classes)
    LUMP=1 ALLOW=small_list.txt ./colnext h3 289 100 3 4 32 80 1600 2 56 5e-6
                                                                       expected: CERTIFIED  g* <= 0.9156342305
    LUMP=1 WT=0,1 SB=3:0 ./colnext h3 289 100 3 4 32 80 1600 2 56 5e-6    the same value (708,588 states)

First program:

    cd program1
    gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o hexlist hexlist.c -lm

    cp ../program2/list27/allow_L7b5_200.txt .
    ALLOW=allow_L7b5_200.txt DISK=e_disk.bin CKPT=ckpt.bin CKEVERY=2 TOL=2e-6 ./hexlist 17 10 3 4 7 5 1156 64 1600 40 20 48 88 144
    tail -c +257 ckpt.bin > T_final.h4
    ALLOW=allow_L7b5_200.txt HFILE=T_final.h4 FINALLOG=final_main.txt ./hexlist 17 10 3 4 7 5 1156 64 1600 0 20 48 88 144

The scripts of the run are list27/main.sh and list27/final.sh. The first call makes the table (sweeps of about
7 minutes, one table of 10.28 GB in memory, the second in a file), the last call checks every state (16,116 s on
4 threads) and can go on from its progress file. Expected last lines: 111,851,324,388 states checked and
`CERTIFIED: g* <= 0.8778765895`. The table itself (10,283,606,424 bytes, sha256 in list27/T_final.sha256) is not
in the folder; with another table the last call prints another valid value near this one.

A quick test with the small list made above (708,588 states):

    ALLOW=../program2/small_list.txt ./hexlist 17 10 3 3 4 5 1156 32 1600 80 56     expected: CERTIFIED: g* <= 0.9156184622

## Rerun, 27 cells without a list

    cd program1
    gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o hexsym hexsym.c -lm
    OMP_NUM_THREADS=4 ./hexsym 17 10 3 4 6 5 1156 64 1600 36 44 120

Expected: `CERTIFIED: g* <= 0.8821992886`. 92 minutes on 4 threads (36 sweeps of about 130 s, then the check at
every state, 13 minutes); two tables of 5.22 GB, 10.4 GB in all. With `CKPT=file` the table is saved every 5 sweeps.

    cd program2
    gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o colsym colsym.c -lm
    OMP_NUM_THREADS=4 ./colsym h3 289 100 4 6 64 80 1600 3 44 120 2e-6 45

The run in the log was built with `gcc -O2 -fopenmp -frounding-math`; a repeat with the full line above gave the
same output. The first line of its log names the program "colcert" (the banner was not changed). Both programs need
a system with 64-bit `long` (they were run on x86-64 Linux).

Expected last line: `CERTIFIED  g* <= 0.8822028685`. 62 minutes on 4 threads (31 sweeps of about 100 s, then the
check at every state, 10 minutes); two tables of 5.22 GB, 10.5 GB in all.

A small setting for a quick test (27 cells, buffer 3, lag 4, two bins; a few seconds each):

    ./hexsym 17 10 3 3 4 5 1156 32 1600 80 56          expected: CERTIFIED: g* <= 0.9078316677
    ./colsym h3 289 100 3 4 32 80 1600 2 56 5e-6       expected: CERTIFIED  g* <= 0.9078478549

## Rerun, 12 cells

    cd program1
    gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o hexcert hexcert.c -lm
    OMP_NUM_THREADS=4 ./hexcert 17 10 2 4 6 5 1156 64 1600 36 24 64 128

Expected last line: `CERTIFIED: g* <= 0.8895530906`. About 2 hours on 4 threads, two tables of 2.64 GB.

    cd program2
    gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o colcert colcert.c -lm
    OMP_NUM_THREADS=4 ./colcert h2 289 100 4 6 64 80 1600 4 24 64 128 2e-6 40

Expected last line: `CERTIFIED  g* <= 0.8895612960`. About 40 minutes on 4 threads, two tables of 5.7 GB.

## Checks made on the new programs (not part of the proof)

Restricted rule:

- colnext.c without a list against colsym.c: the same digits (quick test above). colnext.c with lists made by
  mklist.py against its own simple rules: the same states and the same digits. Its simple rules against a slow
  reference with one number per state (refnext.py): 14 small cases, every reference value inside the interval of
  the program (program2/list27/reference_simple_rules.log).
- Before the check colnext.c reads 2,015,806 places of next states a second way: 0 errors.
- The file of the 168 finished blocks was read again by a separate script and by the program itself: the same
  counts and the same largest value.
- The two programs report the same number of allowed states and of stored numbers for the list of the run.
- hexlist.c: the file of the 2,511 finished parts was read again by a separate script and by the program itself:
  the same counts and the same largest value (program1/list27/check_final_main.log, remerge_final.log). With the
  same list and only 3 cells, 1,635,748,668 table addresses were computed a second time from the definitions:
  0 mismatches (path_3cells_L7b5_200.log); this test was too slow for 27 cells.
- A direct simulation of the certified policy of hexlist.c on 2e7 points: 0.87783 per point.
- The two values differ by 3.8e-6. On the quick test (coarse lattice) they differ by 1.6e-5.

27 cells without a list:

- hexsym.c against hexcert.c on three settings: the same digits (on one of them only when all configurations
  are kept, otherwise 8e-9 lower); with the storage rule on and off the same digits (NOTE.md, section H8;
  program1/logs27/).
- colsym.c against colcert.c on six settings, three of them with 27 cells: the same digits
  (program2/logs27/small_settings.log, with stop tolerance 5e-6, and scan_width.log).
- The two new programs against each other: same counts of states and of stored numbers on every setting, values
  within 4e-5 (small settings, coarse lattice) and 3.6e-6 (main run).
- A direct simulation of the certified policy of hexsym.c on 2e7 points: 0.88218 per point.
- A wrong table address would not be seen by the guards inside hexsym.c. That its addresses are right rests on
  the comparison with hexcert.c above (which has no pair rule), on NOSYM=1 for the pair rule itself, and on the
  simulation.
