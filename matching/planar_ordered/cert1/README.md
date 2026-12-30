# Program 1 for the planar minimum matching constant (lower bound)

Manan Gupta. Computer-assisted, not peer reviewed. The statement that is computed is in `../SPEC.md`; its proof is
in `../PROOF.md`.

## What is computed

For n uniform points in a square of area n, let beta be the limit of E(length of the minimum matching)/n.
With a = 17/20 and b0 = 1/2 the statement of `../SPEC.md`, section 6 (Proposition 8.1 of `../PROOF.md`), is

    beta >= 1/4 + sum over level slices j of [ W_j - A_j + max(0, c2 B_j - c3 C_j) ] + J_lo.

The rule (the weights p_v) is due to L. Eriksson. The cap, the three disc cut, the blossoms on triples and the
correction of third order for this rule are due to N. Tiruviluamala; the inequality behind the correction is of
Boros and Prekopa. This program only evaluates the same integrals more sharply.

The program gives, for each level slice [j/128, (j+1)/128], j = 0..63:

| line | meaning | direction |
|---|---|---|
| W_lo | integral of w(x) over the slice (g(x) in `../PROOF.md`) | lower bound |
| A_hi | integral of the first moment m_1 | upper bound |
| B_lo | integral of the pair moment m_2 | lower bound |
| C_hi | integral of the triple moment m_3 | upper bound |
| J_lo | the blossom term (once) | lower bound |

## Rules of the program

- All numbers that enter a bound are intervals of doubles with the rounding mode set downward for the whole run
  (`iv.h`): lower ends are computed directly, upper ends as -((-a) op b). pi, the square root, the arctangent,
  sine and cosine are enclosed by the program itself (series with explicit remainders). From the library only the
  IEEE square root, ceil, nextafter, fmin, fmax and fabs are used in the bounds, and printf for the output (see the
  last rule).
- The area of a union of at most 5 discs is computed by the exact arc formula (`ugeo.h`): for each circle the
  arcs that lie in no other disc, then Green's formula. Every comparison is decided with intervals; where it is
  not decided, all radii are moved up (for the upper end) and down (for the lower end) by a small amount and the
  area, which grows with every radius, is computed again (`geo.h`, function UA).
- Cells are ring sectors in polar coordinates, s0 -> s0 + h (1 + 3 (s0 - 1)), each ring cut into an even number
  of equal sectors. Level slices have end points k/2^n, exact doubles. The centres of the discs are doubles with a
  proved bound eps of their distance from the true points; eps is taken off the inner radii and added to the
  outer radii.
- Box bounds: `../SPEC.md`, section 7 (`../PROOF.md`, section 9). Inner and outer discs (B1); the chord in the
  empty area with the means of the single areas and of the lens areas (Lemma 9) for the upper bounds; Jensen
  (Lemma 10) for the lower bound; shares of a box inside the domain from 8 x 8 sub-cells per cell (Lemma 11). All
  means and shares use the weight s ds dt dx.
- For the triple moment the program stops if a cell is not smaller than the least distance of two points of the
  domain, so that the sum over triples of different cells is complete.
- B(0,1) and D are symmetric in the x axis. The cells come in mirror couples and one box of each mirror couple of
  boxes is computed and counted twice.
- The final sum (`sum.py`) reads the printed doubles (17 digits; the upper bounds are moved one double up after
  reading, because the decimals are printed rounded down) and adds them as fractions.

## Files

| file | content |
|---|---|
| `c113a.c` | the program |
| `geo.h` | c(x,s), b(x), m(x); sine and cosine; enclosure of the area of a union; the functions F_k and psi_k |
| `iv.h` | interval arithmetic (the arctangent uses a table of atan(k/64) made with the series at the start) |
| `ugeo.h` | area of a union of discs with intervals |
| `selftest.h` | a test only: random boxes against sampling of the integrand |
| `run.sh`, `sum.py` | all slices on one grid, and the exact sum (of one run or of several: the better line per slice and term) |
| `run_full.sh` | a finer run: C on the slices [j/128, (j+1)/128], B on their two halves, A and W on the slices |
| `run/` | part lines of the first run `medium.txt` and of the finer run `full.txt`, the blossom term `J.txt`, the test points `pt.txt`, the sum `sum.txt`, compiler and times of the first run `BUILD.txt`, checksums of the sources of the finer run `SOURCES.sha256` |

## Build and commands

    gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -o c113a c113a.c -lm

    ./c113a pt                              test points of ../SPEC.md, section 9
    ./c113a w   X0 X1 XDEN N                W_lo on [X0/XDEN, X1/XDEN], N sub-slices
    ./c113a up1 X0 X1 XDEN N HDEN 3         A_hi, N sub-slices, cells with h = 1/HDEN
    ./c113a lo2 X0 X1 XDEN HDEN 3 M MX      B_lo
    ./c113a up3 X0 X1 XDEN HDEN 3 M MX      C_hi
    ./c113a j   N SMAX TMAX                 J_lo, N^3 cells, sigma < SMAX, tau < TMAX
    ./run.sh TAG HDEN3 HDEN2 N1 HDEN1       all 64 slices into run/TAG.txt (can be restarted)
    ./run_full.sh BIN run/full 36 80 32 1280    the finer run (can be restarted)
    python3 sum.py FILE [FILE ...] J_FILE   the lower bound of beta

The runs of this folder:

    ./run.sh medium 20 40 8 320
    ./run_full.sh ./c113a run/full 36 80 32 1280
    ./c113a j 1000 16 8 > run/J.txt
    python3 sum.py run/medium.txt run/full.txt run/J.txt > run/sum.txt

Test build: add `-DSELFTEST`; then `CHK=300 ./c113a up3 39 40 128 10 3 2 4` (or `lo2 ...`) compares 300 random
boxes with sampled means. XDEN, N and MX must be powers of two.

## The runs (4 threads)

| run | grid (C, B, A) | lines | seconds |
|---|---|---|---|
| first (`run/medium.txt`) | h = 1/20; 1/40; 1/320 with 8 sub-slices | 256 of 256 | 608 |
| finer (`run/full.txt`) | h = 1/36; 1/80 on half slices; 1/1280 with 32 sub-slices | 320 of 320 | 14729 |
| J_lo (`run/J.txt`) | 1000^3 cells, sigma < 16, tau < 8 | 1 | 120 |

With the better line per slice and term (`run/sum.txt`): W >= 0.0394329184, A <= 0.0151579770, B >= 0.0027815920, C <= 0.0003927851, J_lo >= 0.0008245492;
slices with lines of the finer run: A: 64, B: 64, C: 64.

    lower bound of beta: 0.2774882978

All lines in `run/` were made with the source files of `run/SOURCES.sha256` (`run/BUILD.txt`). These are the files of this
folder, except that `iv.h` got a test at the start of the program after the runs (the header of the runs is
`run/iv_of_the_runs.h`), and that `sum.py` and the run scripts now take whole lines only (`test_sum.py`). The files as
they stand now: `run/SOURCES_NOW.sha256`.

The sums are added thread by thread, so the last digits of a value depend on the run (two runs of the same
command can differ in the 12th digit); every such value is a valid bound.

Known small points of the source, none of which touches a printed number: the function psi_up returns 0 for a
NaN (not reachable, because the area routine rejects NaN); the area routine stops the program if two discs touch
from inside or are identical (no number is printed then, and `sum.py` refuses a missing line); `run_full.sh`
writes its last line also after a failed command (`sum.py` refuses incomplete data).
