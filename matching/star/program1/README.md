# Program 1

Computer-assisted, not peer reviewed. The mathematics is in ../PROOF.md; section 8.1 there has the rules.

| file | what it bounds |
|---|---|
| `ball.h` | interval arithmetic (rounding mode upward; a lower bound x is kept as an upper bound of -x); enclosures for sqrt (checked with a fused multiply-add), atan, acos, cos, cube root; area of the intersection of two discs; volume of the intersection of two balls; three balls by slices: `U_hi` (union, from above), `P_hi` and `P_lo` (B(e_1, b) n B(z, R) minus B(0, s), from above and below); `arc_ball` (a ball round an arc) |
| `star.c` | I3' from below (PROOF.md, section 6) |
| `term1.c` | I1 from below and I20 from above; with `cut`: I2c from below (section 5) |
| `bloss.c` | J from below (section 7) |
| `total.c` | E r/2 from below and the final line |

Build (gcc 13.3.0, x86_64 with a fused multiply-add):

```bash
for p in star term1 bloss total; do gcc -O2 -march=native -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o $p $p.c -lm; done
```

Usage:

```bash
./star N RS NU NPSI NW DT progressfile [i_from i_to]
```

```bash
./term1 N1 N RS
```

```bash
./term1 cut N RS NU DT
```

```bash
./bloss NS NT NU DT progressfile
```

```bash
./total d c s j
```

- N: number of x cells on [0, 8/25]; RS: s cells for each step of m(x), so the s cells have width 32/(25 N RS);
  NU, NW: number of cells on [-1, 1] for the cosines (powers of two); NPSI: cells for the angle psi on [0, pi];
  DT: width of the slices; N1: cells for I1; NS, NT: cells for sigma and tau in each of their ranges.
- `total` takes the four sums I1 - I20, I2c, I3', J as hexadecimal doubles (decimal input is rounded down).
- Part lines: `PART i value boxes .` (star), `PART j value .` (bloss), `PART I1 t value .`, `PART I20 i value .`,
  `PART I2c i value .` (term1). The sum of the parts of a term is its bound. The last character `.` marks a
  complete line.
- A progress file is tied to its parameters by its first line, which is compared as a prefix. Use a new file
  for new parameters (two values of DT of which one prints as the beginning of the other would be mixed up).
- With `i_from i_to` star does only these x cells (both ends counted, 0 <= i_from, i_to <= N - 1; star.c does
  not test this range).
- The part lines of `star`, `bloss`, I20 and I2c do not depend on the number of threads; the sum I1 does in its
  last digits (it is added thread by thread; every such value is a valid lower bound).
- Every program stops with `FATAL: ...` and exit code 3 if a parameter is out of range, if the rounding mode
  is not upward, or if an argument leaves the range of an enclosure.

Loss of the star run (float value of I3' times E r/2: 0.00162): the bound is of first order in the cells,
about 0.00146 - 0.0096 hx - 0.012 hs with hx = 0.32/N, hs = 1.28/(N RS), at 128, 32, 128 cells for the angles.
The time grows like N^3 RS^2.

| N | RS | value times E r/2 | time (4 threads) |
|---|---|---|---|
| 32 | 1 | 0.000898 | 15 s |
| 64 | 1 | 0.001174 | 2 min |
| 32 | 2 | 0.001124 | 1 min |
| 64 | 2 | 0.001310 | 8 min |
