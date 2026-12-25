**STATUS (25 Dec 2026): computer-assisted, not peer reviewed.**
- **beta_TSP(3) <= 0.8895613** (hexagonal columns, 12 cells, buffer 4, lag 6, four bins, a = 17/10): the weaker of
  two programs. First program (hexcert.c, here): g* <= 0.8895530906. Second program, written separately from the
  text of ../NOTE.md, same setting: g* <= 0.8895612960.
- Published with square columns: 0.8940129. Difference -0.0044516.
- Two separate line-by-line checks of the text (../NOTE.md) found it correct.
- The two programs differ by 8.2e-6 here and by 7.8e-6 on the 12-cell test setting; the second rounds its table
  a little more coarsely (its table entries are 4e-6 to 3e-5 above the first program's).

# Hexagonal columns: results of the first program (hexcert.c)

Build: gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o hexcert hexcert.c -lm

All runs: 12 rhombic cells (G = 2), u with lam u = 1/80, NT = 64, ZT = 1600.

| a | B | lag | bin edges (mean gaps) | command | result | log |
|---|---|---|---|---|---|---|
| 8/5 | 4 | 6 | 0.4, 1.2 | hexcert 8 5 2 4 6 5 1024 64 1600 40 32 96 | g* <= 0.8938609342 | scan_a16.log |
| 17/10 | 4 | 6 | 0.4, 1.2 | hexcert 17 10 2 4 6 5 1156 64 1600 40 32 96 | g* <= 0.8920746348 | scan_a17.log |
| 9/5 | 4 | 6 | 0.4, 1.2 | hexcert 9 5 2 4 6 5 1296 64 1600 40 32 96 | stopped at sweep 17 near 0.8956, no certificate | scan_a18_stopped.txt |
| 17/10 | 5 | 6 | 0.7 | hexcert 17 10 2 5 6 5 1156 64 1600 40 56 | g* <= 0.8991174694 | test_B5_2bins.log |
| 17/10 | 4 | 6 | 0.3, 0.8, 1.6 | hexcert 17 10 2 4 6 5 1156 64 1600 36 24 64 128 | **g* <= 0.8895530906** | cert_B4_4bins.log |

For comparison, square columns with 16 cells (published): three bins 0.8968119, four bins 0.8940129.

- The width a = 17/10 is the best of the three (a parabola through the three values has its minimum at 1.68,
  0.0001 lower).
- A buffer of five with lag 6 and two bins is worse than a buffer of four with three bins. A buffer of five with
  lag 7 and three bins does not fit in memory here (68 GB).

Main run: 126,637,572,096 states, 2,638,282,752 post-decision states, 659,570,688 stored numbers; 7142 s on
4 threads next to other jobs; two single-precision tables of 2.64 GB each. Last lines of the log:

    final sweep: residual in [0.889551318, 0.889553090]
    CERTIFIED: g* <= 0.8895530906   (interval failures: 0, wrong rounding mode seen: 0, final sweep done: 1)
    direct simulation of the policy on 20000000 points (float, not part of the proof): cost per point 0.88950

Guard test: selftest_inf.log (SELFTEST_INF=1 on the smallest setting ends with FAILED and exit code 1).

Small settings and float checks: ../NOTE.md, section H8 (logs cert_small_3.log, cert_small_12.log).
