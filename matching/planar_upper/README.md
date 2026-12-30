# Planar random Euclidean matching constant: C_113a < 0.3659741549

Manan Gupta, December 2026. Computer-assisted, not peer reviewed.

## What is claimed

    C_113a <= 45190602 * 25 / (46 * 2^26) = 564882525/1543503872 < 0.3659741549

C_113a is the limit of L_n / sqrt(n), L_n the least length of a matching of n uniform random points of the unit
square (constants/113a of https://github.com/teorth/optimizationproblems). The best upper bound listed there on 30 December 2026 is
0.3687359717, by Y. Y. Yang.

## Whose work this is

The method is Y. Y. Yang's (repository Paul4912/planar-matching-bound, commit 6e85e43): a strip 23/5 wide cut into
boxes 2/5 by 23/65; a matching rule that is told only how many points each box holds; at most 6 waiting points
among the last 65 boxes; the carry of a point that has become too old; the certificate by a potential on
91,581,634 states; the iteration from zero in integers. All of that is taken from Yang's note. (Certificates of strip
rules by a potential on finitely many states are older, see L. Eriksson's bounds on the page of the constant.)

This note adds one move, the **look**: when the rule has decided to match a point now, it is told in which of the
3 x 3 parts of its box that point lies, and picks the partner after that. A point that has been looked at is always
matched in the same move, so every point that goes on waiting is still uniform in its box. Boxes, places and
states are unchanged. No line of Yang's programs was copied or run; the programs here were written from Yang's text and
from SPEC.md.

## Files

| file | what |
|---|---|
| PROOF.md | the proof, complete: rule, invariant, recursion, from the strip to the constant, why every number is an upper bound |
| SPEC.md | the computation, exactly: boxes, states, constants, tables, one box backwards, the run, test values |
| program1/cert113a.c | first program (C, integers, OpenMP) |
| program2/prog2.c | second program, written from SPEC.md alone without sight of the first (C, integers, OpenMP) |
| program1/out/, program2/out/ | the outputs, whole |
| compare.py | compares two outputs line by line and prints the bound as an exact fraction |
| LICENSE, SHA256SUMS | MIT licence; checksums of all files |

The two programs differ in more than style: the first keeps waiting points by age and numbers states by sorted
ages; the second keeps them by place (box number mod 65), numbers states by a depth-first walk and never moves the
array of the potential; they build the tables in different ways.

## How to check

    sha256sum -c SHA256SUMS
    gcc -O2 -fopenmp -o cert113a program1/cert113a.c -lm
    gcc -O2 -fopenmp -o prog2 program2/prog2.c
    ./cert113a 13 5 4 3 30 > a.txt        # H A m S sweeps: a test with 4 waiting points, seconds
    ./prog2    13 5 4 3 30 > b.txt
    python3 compare.py a.txt b.txt
    ./cert113a 13 5 6 3 28 > a6.txt       # the run of the claim
    ./prog2    13 5 6 3 28 > b6.txt
    python3 compare.py a6.txt b6.txt

Each program prints the constants, some table entries, and one line `sweep t lo up mn cs` per sweep. Because the
whole computation is in integers, the four integers of every sweep are the same on every machine and for any
number of threads. Every sweep gives a valid bound up * 25 / (46 * 2^26); the claim uses sweep 28.

`compare.py program1/out/p1_13_5_6_3.txt program2/out/p2_13_5_6_3.txt` must print ALL EQUAL and

    bound = up * 325 / (H * 46 * 2^26) = 564882525/1543503872 < 0.3659741549

## The outputs here

| H | A | m | S | states | sweeps | bound at the last sweep |
|---|---|---|---|---|---|---|
| 4 | 2 | 2 | 2 | 37 | 30 | 0.4875558915 |
| 5 | 3 | 2 | 1 | 121 | 30 | 0.4421554846 |
| 5 | 3 | 3 | 3 | 576 | 30 | 0.4345918787 |
| 13 | 5 | 3 | 3 | 45,826 | 30 | 0.3851552535 |
| 13 | 5 | 4 | 1 | 722,866 | 30 | 0.3775559690 (no look: Yang's rule with the tables of SPEC.md) |
| 13 | 5 | 4 | 3 | 722,866 | 30 | 0.3749343851 |
| 13 | 5 | 5 | 3 | 8,982,754 | 30 | 0.3692424816 |
| 13 | 5 | 6 | 1 | 91,581,634 | 26 | 0.3687070602 (no look; program 1 only) |
| 13 | 5 | 6 | 3 | 91,581,634 | 28 | **0.3659741549** |
| 13 | 6 | 5 | 3 | 22,616,673 | 26 | 0.3678635249 (program 1 only; one more column remembered) |

The first three are small cases with other H and A; they are tests of the programs, not bounds for the constant
of any interest.

## Time and memory

Three arrays of 4 bytes per state: 1.1 GB for the run of the claim. On 4 cores each program needs about
3 minutes a sweep for that run (program 1: 75 minutes for its 28 sweeps on a machine that was doing other work at
the same time; program 2: 174 seconds a sweep), so about an hour and a half each. The run with 5 waiting points
takes about 11 seconds a sweep on 4 cores, the run with 4 waiting points a second or two a sweep.

## What the result rests on

- The limit theorem behind the constant ([Pap1977], [Ste1981], [Rhe1993], as given on its page).
- PROOF.md, in particular Lemma 1 (waiting points stay uniform and independent) and section 8 (from the strip to
  the constant).
- That SPEC.md computes what PROOF.md section 6 and 9 describe.
- The two programs, the C compiler and 128-bit integer arithmetic (used for the tables). Both programs stop if a
  value leaves the range of 31 bits. No floating point is used, except in program 1 for a first guess of an integer
  square root that is then fixed by exact tests.
