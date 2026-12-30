# An upper bound 0.830085 for the Euclidean travelling salesman constant in two dimensions

Manan Gupta, December 2026. Computer-assisted, not peer reviewed.

Let beta be the limit of L_n / sqrt(n), where L_n is the length of the shortest tour through n independent
uniform points of the unit square (Beardwood, Halton and Hammersley). This folder holds a proof note, two
separately written check programs, the search program, logs and file fingerprints for

**beta <= 0.830084191858** (rounded up: 0.830085).

The best row of page 12a of the public collection of optimization constants
(teorth.github.io/optimizationproblems) on 30 December 2026 is 0.83034 (certified 0.8303360210786971) of
Ö. B. Kır and B. Çetin [KC2026b], a preprint, since that day with a proof in Lean 4. The bound of this
folder is 0.000252 below it.

An announcement of the same authors of 29 December 2026 ([KC2026c], pull request 1687 of the collection)
states beta <= 0.8165241. Its proofs and programs are not public, and on 30 December 2026 the page does
not list the value. If it is made public and stands, it is far below
the bound of this folder, which would then be of interest only as a check of the rule of [KC2026b] on finer
leaving cells.

## Whose work this is

The rule (the strip rule with a window of five points, spurs and the bit for the half of the strip of the
next point), the finite-state certificate, its theorems and their proofs are those of **Ö. B. Kır and
B. Çetin**: [KC2026] Section 9, and [KC2026b] Section 6 with Appendix C and Section S7 of the supplement
(Definition 6.1, Lemma 6.4, Proposition 6.5, Definition 6.7, Theorem 6.8, Corollaries 6.12 and 6.13). Their
grid (h^2 = 5.25, 6 spacing cells, 10 height cells), their 159 frontier states and 587 choices, the 41 spur
states of [KC2026], and the leaving height in 20 cells (the two halves of each class, which their run for
0.83034 already has) are used as they stand. No code of theirs is copied. Their Lean 4 proof (release v2.2
of their repository, on the page since pull request 1702 of 30 December 2026) states their bound 0.83034;
it does not cover the additions of this folder.

The rule stands in a line of strip rules, which page 12a lists: the strip tour of Beardwood, Halton and
Hammersley [BHH1959]; blocks of consecutive points with a finite computation, Z. Dong and J. Cao [DC2026]
and D. O'Keefe [O2026], [O2026b]; the sliding window as a decision process with a potential as certificate,
**W. Kirschenman** [Kir2026b]; path patterns with side edges, G. Du [Du2026-12a]; and the edge to the
neighbouring strip that is traversed twice, which the page credits to Gaudio and Guan (row [KC2026]).

The upper bound for the mean length of an edge used here (Lemma M, `PROOF.md` section 5.1) is the edge
bound of W. Kirschenman [Kir2026b], the chord inequality of Edmundson and Madansky on a mesh with the same
mesh numbers (32 and 32) and the same cut (20), carried over to the cells of [KC2026b]; O'Keefe [O2026]
uses the same inequality on a mesh.

The additions of this folder are three, all small:

1. the certificate inequality is asked only on a closed set of states, 18.6 percent of all classes
   (`LEMMA_restricted.md`: Propositions R and R', Lemma K);
2. finer cells for the two leaving variables (leaving height 40 in place of their 20, leaving spacing 24 in
   place of their 6), inside their Theorem 6.8 and Corollary 6.12;
3. the edge bound of [Kir2026b] in place of the cost bound of [KC2026b] (Jensen's inequality on
   sub-classes), on these cells.

Whether these additions are new in the literature has not been searched beyond the texts named here.

## What is in the folder

    PROOF.md               the proof note: which finite inequality is checked, where, and how every number is bounded
    LEMMA_restricted.md    the certificate on a closed set of states
    program1/ck.c          check program 1 (interval arithmetic of FLINT/Arb, upward rounding)
    program2/tcert.c       check program 2, written separately from program 1 and from the search program, with
                           parts of an earlier check program of ours (own interval arithmetic iv.h, ivexp.h)
    */frontier5.txt        the 159 frontier states with their choices, written by program 1 (option fl=FILE);
                           program 1 does not read it, program 2 reads it and stops if it differs from its own
    engine/sp.c            the search program in floating point that makes the set and the table (not trusted)
    logs/                  the lines of the search, both check runs with their progress files, sha256 values;
                           R2_* is stage 2 (the bound of this folder), R1_* is stage 1 (the run before it)
    testfiles/             a small set and table (2 x 4 cells) with the result lines of both programs
    REBUILD.md             how to make the two large files again, how long it takes and what it needs
    readd.py               re-adds the part lines of both runs from logs/ and compares them with the result lines
    SHA256SUMS             sha256 of every file of this folder
    LICENSE                MIT

The folder has 2.4 MB. The two large files (6.2 GB together) are not in it.

Names in the sources and logs. The comments of the programs and some logs speak of `CERT.md`: that is
`PROOF.md` of this folder. `tspchk.c` (named in tcert.c) and `fvi.c` (named in sp.c) are earlier programs of
ours; they are not part of this folder and are not needed. Program 1 and the search program have common
parts (about a fifth of the longer lines of ck.c, the automaton of the frontier states among them);
program 2 shares none of them with program 1. In the logs of the search, `./sp17` is the build of
`engine/sp.c` of this folder and `./sp14` an earlier build of the same program (see `REBUILD.md`).

## The statement that is checked

A set A of 1,331,060,056 stored classes and a table V' >= 0 on A are read from two files (`R2.set`, 0.9 GB,
and `R2.tab`, 5.3 GB). A check program ends with a line `CHECKED ... BOUND g` only if every table entry is
finite and not negative, every class of the start frontier state is in A, at every class of A every outcome
has an allowed choice that stays in A, and g is at least the mean one-step cost minus V'(c) plus the mean of
V' after the step at every class c of A, with every input an upper bound and every operation rounded upward.
By `PROOF.md` (Claim C) this gives beta <= g.

Result lines on the same two files (stage 2: leaving height in 40 cells, leaving spacing in 24):

    program 1   CHECKED: all 1331060056 classes of the set; g(s) in [0.830082236084, 0.830084191858]; BOUND 0.83008419185766869 (0x1.a900cb91e91ap-1)
    program 2   CHECKED: all 1331060056 classes of the set; g(s) in [0.830082236122, 0.830084191858]; BOUND 0.830084191858 (0x1.a900cb91e935p-1)

The stated bound is the weaker of the two. The search program had ended with the floating-point interval
[0.8300825622, 0.8300841165].

The run before it (stage 1: the same set, leaving cells 20 and 12, files `R1.set` and `R1.tab`) gave
0.83021623439441151 (program 1) and 0.830216234411 (program 2). Its logs are kept in `logs/` because the
table of stage 2 was made from the table of stage 1; nothing in the bound of stage 2 rests on it.

## What can be checked without the two large files

The two large files `R2.set` and `R2.tab` are not included (`REBUILD.md`). Without them:

- The proof note can be gone through: `PROOF.md` and `LEMMA_restricted.md` do not need any file.
- Both programs can be built, and the small tests of `testfiles/` can be run (below one minute; three
  tables, six result lines). They test that the two programs agree with each other on small grids, also
  with leaving cells four times as fine as the stored ones, as in stage 2.
- `python3 readd.py` re-adds the logs of stage 2 (`python3 readd.py 1`: stage 1). It tests the bookkeeping
  of the logs, not the inequality.
- `sha256sum -c SHA256SUMS` tests the files of the folder.

What cannot be checked without them: the result lines themselves, that is, that the inequality holds at
every one of the 1,331,060,056 classes with the value 0.830084191858. For that the two files with the sha256
values of `logs/R2_sha256_before.txt` are needed, or a table made again by `REBUILD.md` (about 17 hours on 4
cores, 15 GB of memory, 26 GB of disk), which has its own sha256 values and its own bound; then each check
takes 45 to 55 minutes on 4 cores and 6.2 to 7 GB of memory.

## How to check it

1. Put `R2.set` and `R2.tab` into the top folder; for the files of this run their sha256 must be those of
   `logs/R2_sha256_before.txt`.
2. Program 1 (needs FLINT 3; 45 minutes on 4 cores, 6.2 GB of memory), in the top folder:

       gcc -O2 -frounding-math -ffp-contract=off -fno-math-errno -fopenmp -o ck program1/ck.c -lflint -lm
       ./ck 5 5.25 ny=10 ng=6 bit=1 spur=1 ke=2 nyl=40 ngl=24 in=R2 parts=64 prog=my_ck.prog

   The progress file must be a NEW name. Do not copy `logs/R2_ck.prog` there: a progress file that is
   already complete is taken as it is, and the result line is printed without any computation.
3. Program 2 (no library; 52 minutes on 4 cores, 7 GB of memory), inside `program2/` (it reads
   `frontier5.txt` from the current directory; another place can be given with `FRONT=file`):

       gcc -O2 -march=native -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o tcert tcert.c -lm
       ./tcert mode=count
       ./tcert mode=selftest SELFCHK=1 HOLE=4000000
       ./tcert mode=check NG=6 NY=10 LY=4 LG=4 KE=2 COST=M SET=../R2.set TABLE=../R2.tab PARTS=64 PROG=my_M.prog THREADS=4

   Again a new name for the progress file (the one of the run is `logs/R2_tcert_M.prog`). The options: NG
   and NY are the stored spacing and height cells, LY and LG the factors of the leaving cells (leaving
   height NY x LY = 40, leaving spacing NG x LG = 24), KE the cells of a band, COST=M the cost bound of
   `PROOF.md` 5.1; `mode=count` prints the numbers of states and classes; `mode=selftest` tests HOLE =
   4,000,000 random classes, and with SELFCHK=1 it forms every next class a second time from its definition.
4. The small tests in `testfiles/` run in a minute and should print the lines given there.
5. Without the large files: `python3 readd.py` takes the progress files and logs of both runs of stage 2,
   tests that every part occurs once, that the classes add up to 1,331,060,056 and that the largest part
   value is the printed bound, that the first line of each progress file is the parameter line of its log,
   and that each run ended with exit code 0 and without a `NO BOUND` line; it prints the weaker of the two
   bounds.

## What has been checked, and what has not

- The work is computer-assisted and has not been peer reviewed.
- The two check programs are separately written: program 2 was made from `PROOF.md` and from parts of an
  earlier check program of ours, without the sources of program 1 and of the search program. On the test
  files with leaving cells twice as fine they agree to 1.3e-11 (8.4e-13 on the first test, 1.28e-11 on the
  second), with leaving cells four times as fine to the last printed digit (two tests, 30 December 2026),
  on the two large files of stage 2 to 4.8e-14 (0.83008419185766869 and 0.830084191858) and on those of
  stage 1 to 1.7e-11. They cut the classes into their 64 parts at different places (equal total), so their
  part lines are not to be compared one by one.
- A plain evaluation of the whole inequality in double arithmetic, written anew from `PROOF.md`, agrees with
  both programs on the test files with leaving cells twice as fine (to 4e-14 and 2e-12; both programs lie
  above it, as upper bounds must). It was not run with leaving cells four times as fine.
- Both programs refused every one of 13 damaged sets (60, 200 or 3000 classes removed at random outside the
  start classes): `NO BOUND` in 26 of 26 runs (leaving cells twice as fine).
- The run of stage 2 at full size was made once, on one machine, both programs in one piece (30 December
  2026, 01:15 to 02:51 UTC). All 64 part lines of each log agree with its progress file (`readd.py`). The
  sha256 of the two large files was taken before program 1, between the programs and after program 2, and
  once more on the same day after 16:45 UTC: the same each time (`logs/`). The sha256 of the two sources was
  not taken at the time of the run; on the machine of the run, new builds from `program1/ck.c` and
  `program2/tcert.c` with the same compiler (gcc 13.3.0) have the sha256 of the two binaries of the run.
  On another machine a build has other bytes (`-march=native`, other libraries).
- The run of stage 1: program 1 in one piece; program 2 in two starts (stopped by the machine after 63 of 64
  parts, the last part in a second start from its progress file). `PROOF.md` section 10.
- Program 1 prints the lower end of g(s) rounded up in the last digit and the share of the set as 0.1859
  (it is 0.18582). Only the upper end enters the bound.
- The edge bound of Lemma M was compared with exact means for the cells of stage 1 only (`PROOF.md`
  section 8), not for those of stage 2.
- Not done: a formal proof (the Lean proof of [KC2026b] is for their bound, not for the additions here);
  the two other cost bounds of program 2 (`COST=MIN`, `COST=J`); a run on a second machine; a second run of
  stage 2.
- Trusted: the compiler (no reordering: `-frounding-math -ffp-contract=off`, no fast-math), the rounding
  mode and the square root of the processor, FLINT (program 1), and the texts above.
- The build lines must be used as they stand. Program 2 built WITHOUT `-frounding-math` still prints a
  `CHECKED` line, but the compiler may then evaluate products and quotients in the wrong rounding
  direction: on test A of `testfiles/` such a build prints 0x1.b72499dc6577p-1, below the 0x1.b72499dc66p-1
  of the right build. Program 2 has no test of its own for this at its start. (Program 1 prints the same
  value with and without the option on that test. That is one test only: program 1 takes its tables from
  FLINT and then uses plain operations on doubles in the upward rounding mode of the processor, so the
  option belongs to its build line as well.)
- A progress file is trusted input: a complete progress file is taken as it is, so a file in which a value
  was lowered gives a lower printed bound. A check must start with a new name for the progress file, and
  `readd.py` compares the logs of the run with its progress files but cannot tell whether both were changed.
- The strip height is the exact square root of 21/4, enclosed by both programs; [KC2026b] take the double
  nearest to it, so tables of the two works differ in their last digits. Any height gives a valid rule.

## References

- [BHH1959] Beardwood, J.; Halton, J. H.; Hammersley, J. M. (1959). The shortest path through many points.
  Proc. Cambridge Philos. Soc. 55, 299-327.
- [DC2026] Dong, Z.; Cao, J. (2026). New bounds for the Euclidean TSP constant. Preprint. arXiv:2610.02809.
- [O2026] O'Keefe, D. (2026). An upper bound for the Euclidean travelling salesman constant. Preprint.
  https://github.com/devinokeefe/travelling-salesman-constant-bounds
- [O2026b] O'Keefe, D. (2026). Certified bounds on the planar Euclidean travelling salesman constant.
  Same repository, release bhh-2026-11-23.
- [Kir2026b] Kirschenman, W. (2026). A rigorous upper bound for the Beardwood-Halton-Hammersley Euclidean
  TSP constant via sliding-window Poisson MDP.
  https://github.com/willk30/optimization-certificates (folder c12a-upper)
- [Du2026-12a] Du, G. (2026). Window-6 strip-TSP Markov decision process upper bound (0.8342236) for the
  Beardwood-Halton-Hammersley constant. https://github.com/math-optimization-problems/c12a-bhh-tsp-constant
- [KC2026] Kır, Ö. B.; Çetin, B. (2026). Bounds 0.6656 <= beta <= 0.8356 for the Euclidean traveling salesman
  constant. Preprint, draft of 28 November 2026, revised 30 November 2026.
- [KC2026b] Kır, Ö. B.; Çetin, B. (2026). Local dual solutions and finite-state certificates for the Euclidean
  traveling salesman constant. Preprint and supplement, 18 December 2026; Lean 4 proofs in release v2.2.
  https://github.com/ozgunbaris/bhh-tsp-bounds
- [KC2026c] Kır, Ö. B.; Çetin, B. Announcement of 29 December 2026 (release page v2.1 of the same repository
  and pull request 1687 of the collection). Proofs and programs not public.
- Page 12a: https://teorth.github.io/optimizationproblems/constants/12a.html (the references of the rows
  named above are given there in full).
