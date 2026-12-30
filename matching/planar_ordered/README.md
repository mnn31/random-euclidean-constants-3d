# Lower bound for the planar random matching constant (113a): release files

The statement and the proof are in PROOF.md. The result is computer-assisted and not peer reviewed.

**Stated bound:** beta_MM(2) >= 0.2816 (program 1: 0.2817837540, program 2: 0.2816834554; the weaker one, rounded down).
Earlier lower bounds: 1/4 [Pap1977], 0.2735 [Eri2026-OC], 0.27357 [Eri2026-MM], 0.2740588764 [Ye2026-MM],
0.2764107204 [Tir2026-113a], 0.277078809465 [Gast2026-MM], 0.281515289158 [Gast2026-OP].

**Credits.** The method is not ours. The vertex rule is L. Eriksson's. The cap, the three-disc cut, the
single-linkage triples with the blossom term and the correction of third order for this rule are
N. Tiruviluamala's; the inequality behind the correction is the Bonferroni inequality of order three in the form
of Boros and Prekopa. Odd cuts were used first for this constant by L. Eriksson, isolated triples by Z.-N. Ye and
in an earlier certificate. The ideas of the term K (to raise the charge of a triple, to use the slack of the
inner edges, the ordered bound) are J. Gast's: they are taken from the public texts of [Gast2026-OP], which
were read during this work. Ours is the evaluation: exact areas of unions of discs, box bounds with the mean of the
empty area, no packing cap, and the statements, proofs and programs of the term K as they stand here, which were written
for this work.
The full attribution and the references are in PROOF.md.

## What is certified

With a = 17/20, b0 = 1/2 and slices of the level of length 1/128 (PROOF.md, Proposition 8.1):

    beta >= 1/4 + sum over the slices of [ W_j - A_j + max( 0 , max over i of ( c2(i) B_j - c3(i) C_j ) ) ] + J_lo + K_lo.

The first five terms are the base value, K_lo is the ordered term (PROOF.md, sections 7A, 7B, 9A, 9B). Each
of the two is certified by two programs that were written separately. The four programs:

| | folder | written from | sum script |
|---|---|---|---|
| base value, program 1 | cert1/ | follows SPEC.md | cert1/sum.py |
| base value, program 2 | cert2/ | SPEC.md alone | cert2/sum113.py |
| K_lo, program 1 | ord1/ (with cut1/area4.h and the headers of cert1/) | PROOF_ORD and SPEC_CUT (see "Names in the programs") | ord1/sumord.py |
| K_lo, program 2 | ord2/ (with the headers of cert2/) | SPEC_ORD and SPEC_CUT alone | ord2/ordsum.py |

| term | meaning | program 1 | program 2 |
|---|---|---|---|
| sum of W_j | nearest point not bad | >= 0.0394329184 | >= 0.0394331946 |
| sum of A_j | first moment of the bad points, with the three-disc cut | <= 0.0151579770 | <= 0.0151821303 |
| sum of B_j | pairs of bad points | >= 0.0027815920 | >= 0.0028266712 |
| sum of C_j | triples of bad points | <= 0.0003927851 | <= 0.0003729039 |
| J_lo | blossoms | >= 0.0008245492 | >= 0.0008243150 |
| K_lo | ordered term | >= 0.0042954562 | >= 0.0041543086 |
| beta | | >= 0.2817837540 | >= 0.2816834554 |

All four programs work with intervals of doubles and directed rounding. The compiler options
`-frounding-math -ffp-contract=off -fno-fast-math` are part of the method: without them a compiler may move
or join operations across a change of the rounding mode.

## Build

```bash
(cd cert1 && gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -o c113a c113a.c -lm)
```

```bash
(cd cert2 && gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math m113.c -o m113 -lm)
```

```bash
(cd ord1 && gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -I../cert1 -o cord cord.c -lm)
```

```bash
(cd ord2 && gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math ord2.c -o ord2 -lm)
```

Made with gcc 13.3.0 and glibc 2.39 on x86-64, 4 threads. Python 3 is needed for the sums; the tests of cert2/
and of sim/ also need numpy and scipy.

## Quick check (a few minutes)

```bash
./quick.sh
```

It builds the four programs, compares the test points of both base programs with the kept outputs, runs the
short tests of the two programs for K (random cells against sampled points; every count of faults must be 0),
and adds all lines of this folder again with readd.py, ksum.py and final.py. Any step that fails stops it. It
must end with `QUICK CHECK: all steps ran`, readd.py must end with `ALL TESTS HOLD`.

The lines of the two programs for K are packed, one archive per program: `lines_K1.tar.xz` holds
`ord1/run/ord_lines*.txt`, `lines_K2.tar.xz` holds `ord2/out*/r_*.txt`. quick.sh unpacks them into their folders
first (`unpack.sh`, which needs tar with xz) and checks every unpacked file against `LINES.sha256`. `SHA256SUMS`
holds the archives, `LINES.sha256` and all other files of the folder as it is before unpacking.

```bash
./unpack.sh
```

## The full runs

```bash
./full.sh base1
```

```bash
./full.sh base2
```

```bash
./full.sh k1
```

```bash
./full.sh k2
```

```bash
./full.sh sums
```

Each part can be stopped and started again: a line that is finished is kept, a line that was cut by the stop is
made again. All parts are independent, so they can run on several machines; the files of lines are then put
into the folders named below. The runs must be made with none of the variables CORD_... and ORD_... set (they
are test switches; quick.sh and full.sh unset them).

| part | lines | cost on 4 threads |
|---|---|---|
| base program 1 | cert1/run/medium.txt, full.txt, J.txt | 4.3 h |
| base program 2 | cert2/run_coarse/, cert2/run_full/ | 2.5 h |
| K_lo, program 1 | ord1/run/ord_lines*.txt | 31.2 h (times of single boxes, all widths) |
| K_lo, program 2 | ord2/out045/, ord2/out030/ (and out030_b to out030_e: further machines of the same run) | 69.6 h (times of single boxes, all widths) |

For the base value every part line is a proved bound of the integral of its slice, so for each slice and each
quantity the better line of the two runs is taken. For K_lo every line is a bound for one box; where a region
was computed at two widths, one of the two results counts (the larger).
The sums are added thread by thread in the base programs, so a second run can differ in the 12th digit of a
value; every such value is a valid bound.

## The sums, twice

Each program has its own sum script (table above). Two more scripts of this folder add the same lines again,
with code of their own and in exact fractions (for K after `./unpack.sh`):

```bash
python3 readd.py
```

```bash
python3 ksum.py ord1/run/ord_lines*.txt ord2/out*/r_*.txt
```

```bash
python3 final.py ord1/run/ord_lines*.txt ord2/out*/r_*.txt
```

readd.py gives the base value of both programs and compares it with the final lines of their own scripts; it
takes whole lines only.
ksum.py gives K_lo of both programs; it takes whole records only (a line that is cut, joined or changed stops
it), and it checks from the lines alone that every box that is counted lies in the domain of Lemma 9A.1 and
that no two boxes that are counted overlap. The stated bound is

    min( base value of program 1 + K_lo of program 1 , base value of program 2 + K_lo of program 2 ),   rounded down.

final.py runs both scripts, adds program by program and gives this number; with a stated bound as its first
argument it also tests that the stated bound is not above it. quick.sh gives it the stated bound of this folder (STATED.txt).

On the lines of this folder (KSUM.txt, FINAL.txt): program 1 98,768 boxes counted, K_lo >= 0.0042954562; program 2 100,250 boxes counted,
K_lo >= 0.0041543086; no box outside the domain, no overlap.

## Names in the programs

The comments of the programs name the working texts from which they were written. SPEC.md is in this folder.
SPEC_CUT, PROOF_CUT, SPEC_ORD and PROOF_ORD are earlier forms of sections 7A, 7B and 9A of PROOF.md, and
ORD2.md is the earlier form of section 9B.2; these texts are not part of this folder, and PROOF.md is the
text that counts. sim/NAMES.md lists the names that the programs use for the objects of PROOF.md.

## sim/ (not part of the proof)

Float and sampling checks of the lemmas and of the integrals (PROOF.md, section 11). The outputs are next to
the scripts; RESULTS.txt collects those of the base value.

## Files

SHA256SUMS lists every file of this folder. LICENSE: MIT.
