# Planar random Euclidean matching constant: C_113a < 0.3620095232

Manan Gupta, December 2026. Computer-assisted, not peer reviewed.

## What is claimed

    C_113a <= 65332301 * 325 / (46 * 19 * 2^26) = 21232997825/58653147136 < 0.3620095232

and, with 17 rows,

    C_113a <= 58552663 * 325 / (46 * 17 * 2^26) = 19029615475/52479131648 < 0.3626130022

C_113a is the limit of L_n / sqrt(n), L_n the least length of a matching of n uniform random points of the unit
square (constants/113a of https://github.com/teorth/optimizationproblems). The best upper bound listed there on
31 December 2026 is 0.3659741549, from my first note (folder matching/planar_upper of
https://github.com/mnn31/random-euclidean-constants-3d, commit 715514cb); before it stood 0.3687359717, by
Y. Y. Yang.

## What is new, and what is not

This improves my own bound 0.3659741549 by wider strips and a finer look. There is no new idea beyond that.

- The first note used Yang's strip of 13 rows and a look of 3 x 3. Here the strip has 15, 17 or 19 rows and the look
  is 4 x 4. The rule, the invariant and the certificate are the same.
- PROOF.md is written with the four numbers free: rows H, columns remembered A, waiting points m, sub-boxes per
  side S. One text covers every run of this folder and the run of the first note.
- Both programs are faster than those of the first note and print the same integers as those on every run that
  was made with both versions.

## Whose work this is

The method is Yi Yuan Yang's (repository Paul4912/planar-matching-bound, commit 6e85e43): a strip cut into boxes
2/5 by 23/65; a matching rule that is told only how many points each box holds; at most 6 waiting points among
the boxes of the last 5 columns; the carry of a point that has become too old; the certificate by a potential on
the states; the iteration from zero in integers; the pairs inside a box chosen without looking at positions; the
upper bounds of the table entries by convexity on a grid; and the outline of the way from the strip to the
constant. All of that is taken from Yang's note, where the strip has 13 rows. (Certificates of strip rules by a potential on finitely many states are older, see L. Eriksson's bounds on
the page of the constant.)

The first note added one move, the **look**: when the rule has decided to match a point now, it is told in which
of the S x S parts of its box that point lies, and picks the partner after that. A point that has been looked at
is always matched in the same move, so every point that goes on waiting is still uniform in its box. No line of
Yang's programs was copied or run; the programs here were written from Yang's text and from SPEC.md.

## Files

| file | what |
|---|---|
| PROOF.md | the proof, complete, for any H, A, m, S: rule, invariant, recursion, from the strip to the constant, why every number is an upper bound, what the integers need |
| SPEC.md | the computation, exactly: boxes, states, constants, tables, one box backwards, the run, test values |
| program1/cert113a_fast.c | first program (C, integers, OpenMP) |
| program2/prog2.c | second program, written from the SPEC alone without sight of the first (C, integers, OpenMP) |
| program1/out/, program2/out/ | the outputs, whole |
| compare.py | compares two outputs line by line and prints the bound as an exact fraction, for any H; says DIFFERENT NUMBER OF SWEEPS (exit code 2) if the two files do not hold the same sweeps |
| LICENSE, SHA256SUMS | MIT licence; checksums of all files |

The two programs differ in more than style: the first keeps waiting points by age and numbers states by sorted
ages; the second keeps them by place (box number mod D), numbers states by the lists of their places and never
moves the array of the potential; they build the tables in different ways.

## How to check

    sha256sum -c SHA256SUMS
    gcc -O3 -march=native -fopenmp -o cert113a_fast program1/cert113a_fast.c -lm
    gcc -O3 -march=native -fopenmp -o prog2 program2/prog2.c
    ./cert113a_fast 13 5 4 4 30 > a.txt   # H A m S sweeps: a test with 4 waiting points, seconds
    ./prog2         13 5 4 4 30 > b.txt
    python3 compare.py a.txt b.txt
    ./cert113a_fast 17 5 6 4 30 > a17.txt # the run with 17 rows (5.7 GB each)
    ./prog2         17 5 6 4 30 > b17.txt
    python3 compare.py a17.txt b17.txt
    ./cert113a_fast 19 5 6 4 27 > a19.txt # the run of the claim (11.2 GB each)
    ./prog2         19 5 6 4 27 > b19.txt
    python3 compare.py a19.txt b19.txt

Each program prints the constants, some table entries, and one line `sweep t lo up mn cs` per sweep. Because the
whole computation is in integers, the four integers of every sweep are the same on every machine, with every
compiler flag and for any number of threads. Every sweep gives a valid bound up * 325 / (H * 46 * 2^26); the
claim uses the sweep with the smallest up.

The stored run of program 1 with 19 rows has 27 sweeps: it was stopped by hand when the bound moved by less than
1e-8 from one sweep to the next, and program 2 was then run to the same sweep.
`compare.py program1/out/p1_19_5_6_4.txt program2/out/p2_19_5_6_4.txt` must print ALL EQUAL and

    bound = up * 325 / (H * 46 * 2^26) = 21232997825/58653147136 < 0.3620095232

and with the two files for 17 rows

    bound = up * 325 / (H * 46 * 2^26) = 19029615475/52479131648 < 0.3626130022

A long run can be stopped and taken up again: give a file name as a sixth argument (`./cert113a_fast 17 5 6 4
30 pot1.bin`, `./prog2 17 5 6 4 30 pot2.bin`). The potential is saved there after every sweep and a later run
with the same arguments goes on after the last saved sweep, up to the number of sweeps given, which is a total.
The file is checked when it is read (parameters, length, range of the values and a check sum, which in program 1 is only the plain sum of the values); it is not part
of the arithmetic. The file needs no trust: the bound of a sweep holds for whatever potential >= 0 in range the
sweep starts from (PROOF.md, Lemma 4). That the stored lines are those of the run from zero is shown by the
equality of the two programs. (In program 1 the word `tables` as sixth argument is not a file name: it prints all table
entries.)

## A machine without AVX2 or AVX-512

Nothing changes in the integers; only the time changes.

- Program 1 chooses its step code when it is compiled and prints the choice on the error stream. With AVX-512
  the 16 sub-boxes of a pair of boxes are one vector; with AVX2 they are two vectors of 8; with neither (or
  without `-march=native`, when the compiler may not use them) a plain step code is compiled, which is the step
  code of the program of the first note. Measured on one thread, two sweeps of 13 5 5 3: 18.8 seconds with
  AVX-512 and 69.2 seconds plain on a free machine (a factor 3.7); side by side on a busy machine 88 seconds
  with AVX-512, 89 seconds with AVX2 and 160 seconds plain. So AVX2 is as good as AVX-512 here, and the plain
  code is 2 to 4 times slower.
- Program 2 uses the compiler's own vector type of 16 numbers; on a machine without wide registers the compiler
  splits it into smaller pieces. Measured on two threads of a busy machine, 13 5 5 3: 14 seconds a sweep with
  `-O3 -march=native` and 49 seconds a sweep with `-O2` alone (a factor 3.5).
- Both programs need a compiler with vector types and 128-bit integers (GCC or Clang on a 64-bit machine). The
  vector step code of program 1 uses `__builtin_shufflevector` and `__builtin_convertvector`, which need a
  recent GCC (12 or later, as far as I know) or Clang. Only GCC 13.3 was tried. Program 1 has to be linked with -fopenmp. Without
  -march=native the compiler may print a warning about vectors of 64 bytes for program 2; the integers are the same.

## The outputs here

| H | A | m | S | states | sweeps | bound at the sweep with the smallest up | programs |
|---|---|---|---|---|---|---|---|
| 4 | 2 | 2 | 2 | 37 | 30 | 0.4875558915 | both |
| 5 | 3 | 2 | 1 | 121 | 30 | 0.4421554846 | both |
| 5 | 3 | 3 | 3 | 576 | 30 | 0.4345918787 | both |
| 4 | 2 | 2 | 4 | 37 | 30 | 0.4873762576 | both |
| 5 | 3 | 3 | 4 | 576 | 30 | 0.4345064125 | both |
| 13 | 5 | 3 | 3 | 45,826 | 30 | 0.3851552535 | both |
| 13 | 5 | 4 | 1 | 722,866 | 30 | 0.3775559690 (no look: Yang's rule with the tables of SPEC.md) | both |
| 13 | 5 | 4 | 3 | 722,866 | 30 | 0.3749343851 | both |
| 13 | 5 | 4 | 4 | 722,866 | 30 | 0.3747804982 | both |
| 15 | 5 | 4 | 4 | 1,285,826 | 30 | 0.3738443478 | both |
| 17 | 5 | 4 | 4 | 2,127,211 | 30 | 0.3737452786 | both |
| 19 | 5 | 4 | 4 | 3,326,521 | 30 | 0.3742983855 (worse than 15 and 17 rows: a wider strip needs more waiting points) | both |
| 13 | 5 | 5 | 3 | 8,982,754 | 30 | 0.3692424816 | both |
| 13 | 5 | 6 | 3 | 91,581,634 | 28 | 0.3659741549 (the value of the first note, run again with these programs) | both |
| 15 | 5 | 6 | 4 | 219,904,766 | 30 | 0.3637924294 | both |
| 17 | 5 | 6 | 4 | 472,282,288 | 30 | 0.3626130022 | both |
| 19 | 5 | 6 | 4 | 930,374,825 | 27 | **0.3620095232** | both |

The cases with 4 or 5 rows are tests of the programs, not bounds for the constant of any interest.

Which source made which file. The outputs with at most 5 waiting points were made by the two sources as they
stand here, and so was the output of program 1 for 13 5 6 3. The outputs of program 1 for 15, 17 and 19 rows with
6 waiting points were made by the same program before its head comment and the reading of the sixth argument
were tidied; the step code is the same line for line. The file for 19 rows has two more lines at the top (start
time, step code; the name cert113a_fast_ck there is that earlier state of program 1) and a note at the end,
which compare.py skips. The outputs of program 2 for 13, 15, 17 and 19 rows
with 6 waiting points were made before two edits of its source that change no arithmetic: the head comment, and
`omp atomic` where the error flag is set. The file of program 2 for 19 rows has a line on the build at the top,
a line "taken up after sweep ..." wherever a piece of the run starts, and a line of times at the end (for 26 of the 27 sweeps); two lines
that named the place of the source on the machine of the run were taken out, nothing else was changed.

## Time and memory

Three arrays of 4 bytes per state: 1.1 GB for 13 rows, 2.6 GB for 15 rows, 5.7 GB for 17 rows and 11.2 GB for
19 rows (A = 5, m = 6).
On 4 free cores (2.1 GHz, AVX-512) program 1 needs about 46 seconds a sweep for 13 rows, 130 seconds for 15 rows
and about 320 seconds for 17 rows. The stored runs were slower, because the machine did other work at the same
time; the times printed in the output files are those of the stored runs (the 30 sweeps with 17 rows took 3
hours 7 minutes). Program 2 needs about 180 seconds a sweep for 15 rows on the same machine (123 seconds for 13
rows on two threads while the machine was busy); its run with 17 rows was made on another machine, at about 7
minutes a sweep. The run of program 1 with 19 rows was made on another machine (4 cores, 2.3 GHz, AVX-512): about
550 seconds a sweep, 4 hours 9 minutes for 27 sweeps. Program 2 with 19 rows ran on a third machine (4 threads),
in pieces of 2 sweeps from its saved potential, at about 17 minutes a sweep. The runs
with 4 waiting points take a second or two a sweep.

## What the result rests on

- The limit theorem behind the constant ([Pap1977], [Ste1981], [Rhe1993], as given on its page).
- PROOF.md, in particular Lemma 1 (waiting points stay uniform and independent), section 8 (from the strip to
  the constant, for any H) and section 10 (what the integers need).
- That SPEC.md computes what PROOF.md sections 6 and 9 describe.
- The two programs, the C compiler and 128-bit integer arithmetic (used for the constants, the tables and the
  printed bound). Both programs stop if a value leaves its range (2^30 in program 1, 2^31 in program 2). No
  floating point enters a result: it is used only for the printed times and, in program 1, for a first guess
  of an integer square root that is then fixed by exact tests.
- Three statements here are the author's word and cannot be checked from the folder: that program 2 was written
  from the SPEC alone without sight of program 1; that no line of Yang's programs was copied or run; and the
  times measured on other machines.
