# Record of the runs with 37 cells and a restricted set of states

Computer-assisted, not peer reviewed. All four runs: a = 2, 37 cells (RHO = 3), B = 5, DM = 7, four bins with
edges 0.5, 1.2, 2.2 mean gaps (40, 96, 176 in units u = 1/320). Machine: 4 cores with AVX-512, 16 GB of memory,
gcc 13.3.0 on x86_64, OMP_NUM_THREADS=4. Dates: 26 December 2026. The sets A65 and A55 are those of NOTE.md,
section 1.

In each setting program 5 (program5/mnext.c) ran first: float sweeps, then its check at every allowed state, and
it wrote its table h to a file. Then program 4 read that file and ran its own certified final sweep over every
allowed state (sweeps = 0). Program 4 therefore starts from the table of program 5. This is allowed because the
check (6.1) may use any table h >= 0 of finite numbers (NOTE.md, Lemma 6.1 and section 7); with a poor or wrong
table the result is still a valid bound, usually a larger one.

## A65 (main setting): beta_MM(3) <= 0.3989238

Set: KMAX = 1,2,3,4,5,4,2; WCAP = 5:4:2,4:5:2. 65 lag sets, 12,859,754,337 allowed states, 2,085,365,569 stored.

Program 5 (mnext.c, sha256 in SHA256SUMS), log program5/main_A65.log:

    KMAX=1,2,3,4,5,4,2 WCAP=5:4:2,4:5:2 TOL=1.5e-6 VERB=1 FULL=1 HOUT=c6.h4 ./mnext 2 1 3 5 7 128 80 0.5 1.2 2.2

    lag sets 65, allowed discrete states 12859754337, stored 2085365569 (6 of 37 oldest cells), table h 8.34 GB
    ALL 12859754337 allowed states: LHS-h in [0.3989119995, 0.3989130165]   8108s
    g* <= 0.3989130165  (0x1.987ca75e84eep-2)

18 float sweeps; 8108 s in all (135 minutes), of which 1728 s for the check at all states. Memory: the table,
8.34 GB.

Table file c6.h4: 8,341,462,276 bytes (2,085,365,569 single-precision numbers), sha256
2db9e647d515758faf97b00f7f36af2b4f1ace994e9091e5e3610078bc1ff53b, tested again after the run of program 4. The
file is not published.

Program 4 (mcertr2.c), logs program4/cert_A65.log and cert_A65.err:

    KMAX=1,2,3,4,5,4,2 WCAP=5:4:2,4:5:2 HFILE=c6.h4 EVAL=20000000 ./mcertr2 2 1 3 5 7 1 320 64 1600 0 40 96 176

    allowed states: KMAX = 1 2 3 4 5 4 2; WCAP = 5:4:2 4:5:2
    table read from HFILE (entries that are not finite numbers >= 0: 0)
    final sweep: residual in [0.398912303, 0.398923784], states checked 12859754337 of 12859754337  (13471 s)
    CERTIFIED: g* <= 0.3989237847   (interval failures: 0, wrong rounding mode seen: 0, final sweep done: 1)
    beta_MM(3) <= 0.3989238
    exit code 0

13,471 s (225 minutes). Memory: the table, 8.34 GB. Its direct simulation of the rule on 2 x 10^7 points (float,
not part of the proof): 0.39884 per point, largest buffer 5.

## A55: beta_MM(3) <= 0.4000143

Set: KMAX = 1,2,3,4,5,3,2; WCAP = 5:4:2. 55 lag sets, 8,305,543,107 allowed states, 1,346,844,829 stored.

Program 5 (mnext.c), log program5/main_A55.log:

    KMAX=1,2,3,4,5,3,2 WCAP=5:4:2 TOL=1.5e-6 VERB=1 FULL=1 HOUT=c5.h4 ./mnext 2 1 3 5 7 128 80 0.5 1.2 2.2

    lag sets 55, allowed discrete states 8305543107, stored 1346844829 (6 of 37 oldest cells), table h 5.39 GB
    ALL 8305543107 allowed states: LHS-h in [0.4000026444, 0.4000034618]
    g* <= 0.4000034618  (0x1.999a81eade74p-2)

17 float sweeps. This setting was run twice: first with mnext.c before three small changes (head comment, an
explicit stop if a stored h is not finite, the line `g* <=`), 3386 s (56 minutes); then with the mnext.c of this
folder on a machine that ran other jobs, 5051 s (84 minutes). Both runs gave the same lines and the same table
file bit for bit. The log in the folder is that of the second run. Memory: the table, 5.39 GB.

Table file c5.h4: 5,387,379,316 bytes (1,346,844,829 single-precision numbers), sha256
9c3266d7999a3a06fc5983810dd75470a04a91d1021c249b6ce2e816f20ac81c, tested again after the run of program 4. The
file is not published.

Program 4 (mcertr.c, the first version of mcertr2.c), logs program4/cert_A55.log and cert_A55.err:

    KMAX=1,2,3,4,5,3,2 WCAP=5:4:2 HFILE=c5.h4 EVAL=20000000 ./mcertr 2 1 3 5 7 1 320 64 1600 0 40 96 176

    allowed states: KMAX = 1 2 3 4 5 3 2; WCAP = 5:4:2
    table read from HFILE (entries set to 0: 0)
    final sweep: residual in [0.400002889, 0.400014292], states checked 8305543107 of 8305543107  (5057 s)
    CERTIFIED: g* <= 0.4000142928   (interval failures: 0, wrong rounding mode seen: 0, final sweep done: 1)
    beta_MM(3) <= 0.4000143
    exit code 0

5057 s (84 minutes). Memory: the table, 5.38 GB. Its direct simulation on 2 x 10^7 points: 0.39992 per point,
largest buffer 5.

## Before the large runs

Both programs ran the same B, DM, bins and set A with 7 cells in place of 37 (program5/pairs_small.log), program 4
with every table index computed twice (PATHCHECK): the same numbers of allowed and stored states, 0 index
mismatches, and no allowed state without an allowed decision. That last test does not involve the cells.
