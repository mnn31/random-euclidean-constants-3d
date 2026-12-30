# Second program: the sums

Manan Gupta, 30 December 2026. Computer-assisted, not peer reviewed.

    python3 sum113.py run_coarse/out.txt run_coarse/J.txt run_full/out.txt run_full/J.txt > sum.txt

For each slice and quantity the better line of the two runs is taken (the largest W and B, the smallest A and C);
J_lo is the larger of the two J lines. The finer run goes through the slices from x = 1/2 downward and has 127 of
256 lines so far.

| quantity | sum | slices with the line of the finer run |
|---|---|---|
| W (lower) | 0.0394331946 | |
| A (upper) | 0.0152035925 | 32 |
| B (lower) | 0.0028091437 | 32 |
| C (upper) | 0.0003791716 | 31 |
| J_lo | 0.0008243150 | |

**beta >= 0.2774838894** (i = 2 in every slice; no fail flag).

The first run (run_coarse/) was made with exactly the source files of this folder; the finer run with the same
files (run_full/sha256.txt).
