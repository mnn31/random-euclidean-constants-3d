# The two large files: what they are and how to make them again

    R2.set      895,385,888 bytes   sha256 1915b1adf053c58d87a62b7b2c5cafda8fce59682d17f9b3e694f067a0b67e45
    R2.tab    5,324,240,256 bytes   sha256 51aa29a9aa6ddf11c695f97780a243d5df7dc1a181aafbf85bc3e21070302ebf

`R2.set` is the set A (one bit per stored class), `R2.tab` the table V' on A in single precision; the formats
are in `PROOF.md`, section 7. They are not included: they are too large for this folder. The bound
0.830084191858 belongs to the two files with these sha256 values.

The files of the run before it (stage 1, bound 0.830216234411):

    R1.set      895,385,888 bytes   sha256 1915b1adf053c58d87a62b7b2c5cafda8fce59682d17f9b3e694f067a0b67e45   (the same bytes as R2.set)
    R1.tab    5,324,240,256 bytes   sha256 4357ac53e7698b393c73dee9ea48a6f3d4369e344d314c762dc91b2fab89cba7

Nothing about the way the files were made needs to be trusted: the check programs test the set and the table
themselves. A table made again is a valid input as well, with its own bound.

## What it needs

4 cores, 15 GB of memory (the search program holds 6.3 GB, each check program 6.2 to 7 GB), 26 GB of free
disk if every file is kept (20 GB for stage 1 alone: the saved table exists twice, 5.3 GB each). About 17 hours for the two files (stage 1 about 10.5 hours, stage 2 about 6.5 hours), then 45 minutes
for check program 1 and 52 minutes for check program 2: about 19 hours in all. The times are those measured
on one machine with 4 cores between 26 and 30 December 2026.

## Making them again

Build of the search program:

    gcc -O3 -march=native -fopenmp -o sp engine/sp.c -lm

Stage 1, chain on 4 cores; times as measured on 26 and 27 December 2026:

    C="5 5.25 bit=1 spur=1"
    ./sp $C ny=4  ng=2 ke=1 nyl=8  ngl=4 out=L24                                                    #  9 s
    ./sp $C ny=4  ng=4 ke=1 nyl=8  ngl=8 from=L24 cny=4 cng=2 lift=2 out=L44                        #  2 min
    ./sp $C ny=6  ng=4 ke=1 nyl=12 ngl=8 from=L44 cny=4 cng=4 lift=2 out=L46                        # 25 min
    ./sp $C ny=8  ng=4 ke=2 nyl=16 ngl=8 from=L46 cny=6 cng=4 lift=0 eps=0 rounds=1 outw=M48        # 19 min
    ./sp $C ny=10 ng=6 ke=2 nyl=20 ngl=12 from=M48 cny=8 cng=4 lift=0 eps=0.02 rounds=1 two=2 ckpt=R1c out=R1 tol=1e-5
                                  # search of the set 4.5 to 5 hours, then 14 sweeps of 18 minutes: about 9.5 hours

Together about 10.5 hours. The last command saves its work: during the search of the set its two bitmaps
every 10 minutes (started again with the same arguments it goes on from them); once `R1c.set` and `R1c.ck`
exist, the table after every sweep, and then it is started again as

    ./sp $C ny=10 ng=6 ke=2 nyl=20 ngl=12 resume=R1c two=2 out=R1 tol=1e-5

Stage 2 goes on from the saved table of stage 1 (`R1c.set` with `R1c.ck` or `R1c.ck2`), with the leaving
cells 40 and 24, on the same set:

    ./sp $C ny=10 ng=6 ke=2 nyl=40 ngl=24 resume=R1c two=2 out=R2 tol=2e-6
                                  # 14 sweeps (15 to 28) of about 26 minutes; in the run 4087 s and 20147 s in two starts

It saves the table after every sweep; started again with the same arguments it goes on. It ends with a line
`RESULT g in [..., ...]` and writes `R2.set` and `R2.tab`. Stage 2 writes into the saved files `R1c.ck` and
`R1c.ck2`; `R1.set` and `R1.tab` are not touched.

## Will the same bytes come out?

The set should (compare the sha256 of `R1.set`); the table not for certain. The sweeps run on 4 threads and
update the table in place, so the last digits of a table depend on the order in which the threads work; the
set is made from the table of the step before and can differ in classes that lie at the edge of the 0.02
margin. In the run of this folder the first four steps and the first part of the search of the set in the
fifth step were made with earlier builds of the search program, with the same options (`./sp13`, `./sp14`;
`logs/R1_engine.log` shows the fifth step starting with `./sp14`); the rest of the search and all sweeps of
both stages were made with `./sp17`, which is the build of `engine/sp.c` of this folder (sha256 in
`SHA256SUMS`). As far as we know the later builds added only options and the saving of the work; this was
not tested build against build at full size, and nothing rests on it, because the check programs test the
set and the table themselves. So a second run gives a set and a table of its own, with a bound that should
agree with 0.830084 to about 1e-6 (the search stops when its interval is below 2e-6, and the table is stored
in single precision). On one thread and without machine-specific options the small test files do come out
byte for byte (`testfiles/README.md`; tried again on 30 December 2026).

A check of exactly the bound of this folder needs the two files with the sha256 values above. They are not
included here.
