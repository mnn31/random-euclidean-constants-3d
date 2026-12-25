# beta_TSP(3) <= 0.9067011: columns with a buffer rule

Computer-assisted, not peer reviewed. The text is NOTE.md. It improves the upper bound of ../NOTE.md
(0.9235058, columns with blocks of six points).

The points of a column of square cross-section are visited by a rule that keeps a buffer of three unvisited
points and decides from coarse data (4 x 4 or 5 x 5 cells, three classes of height gaps) which one comes next. The
average step length of the rule is bounded by a finite check over all states. Rules of this kind were introduced
for the planar constant in 2026; section 0 of NOTE.md says what is taken from that work and what is new here.

| setting | first program | second program |
|---|---|---|
| G = 4 | 0.9093325 | 0.9093263 |
| G = 5 | **0.9067011** | 0.9066960 |

The two programs were written separately; the second from the proof text alone. The weaker value is stated.

## Files

| file | what it is |
|---|---|
| NOTE.md | statement, prior work, proof (sections 1 to 6), the two programs, results |
| program1/buffer_cert.c | first program (C, OpenMP); iv.h, ivexp.h are the interval headers of ../../mst/interval/ |
| program1/cert_G4.log, cert_G5.log | its logs at the two settings |
| program1/cert_small.log | its log at a small setting (G = 2, B = 2, DM = 3) |
| program2/bufcert.c | second program (C, OpenMP, no other files needed) |
| program2/PROGRAM2.md | its write-up |
| program2/logs/ | its logs: small_n64, small_n128 (small setting), plan_n64, plan_n128 (G = 4), g5_n128 (G = 5), and float checks |
| program2/small.py, quad_entry.py, mc_table.py | float checks of the second program (not part of the proof) |
| SHA256SUMS | checksums of all files above |

## Rerun

Requirements: gcc with OpenMP. Python 3 with numpy only for the float checks.

First program (arguments: a as a fraction, G, B, DM, lattice step u as a fraction, NT, ZT, sweeps, bin edges in
units of u):

    cd program1
    gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o bcert buffer_cert.c -lm
    OMP_NUM_THREADS=2 EVAL=20000000 ./bcert 8 5 2 2 3 5 1024 64 2400 40 32 96     # small setting, 10 s
    OMP_NUM_THREADS=4 EVAL=20000000 ./bcert 8 5 4 3 5 5 1024 64 1600 60 32 96     # G = 4: about 2.5 min, 1 GB
    OMP_NUM_THREADS=4 EVAL=20000000 ./bcert 8 5 5 3 5 5 1024 64 1600 60 32 96     # G = 5: about 20 min next to other jobs, 6 GB

EVAL=n adds a direct simulation of the policy on n points (float; not part of the proof). Expected lines:

    CERTIFIED: g* <= 0.9462845248   (interval failures: 0, wrong rounding mode seen: 0, final sweep done: 1)
    CERTIFIED: g* <= 0.9093324900   (interval failures: 0, wrong rounding mode seen: 0, final sweep done: 1)
    CERTIFIED: g* <= 0.9067010880   (interval failures: 0, wrong rounding mode seen: 0, final sweep done: 1)

Second program (arguments are explained in PROGRAM2.md):

    cd program2
    gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o bufcert bufcert.c -lm
    ./bufcert 8 5 2 2 3 1 160 4800 128 60 2 64 192        # small setting, about 10 s
    ./bufcert 8 5 4 3 5 1 160 3840 128 60 2 64 192        # G = 4, about 3 min on 2 threads, 0.3 GB
    ./bufcert 8 5 5 3 5 1 160 3840 128 60 2 64 192        # G = 5, about 8 min on 2 threads

Expected last lines of the last two runs:

    CERTIFIED: g* <= 0.9093262504
    CERTIFIED: g* <= 0.9066959991

## Check the files

    sha256sum -c SHA256SUMS

A run counts only if its CERTIFIED line shows no interval failure and no thread in a wrong rounding mode.
