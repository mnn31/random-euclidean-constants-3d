# Small tests of the two check programs

Three tables on the grid of 2 spacing cells and 4 height cells (spurs with bands of 1 cell, the bit, all
1,075,652 classes), six result lines. Everything runs in less than a minute on one core. Run on 30 December
2026 in a new copy of this folder; the lines below are those printed then.

Builds (in the top folder; program 1 needs FLINT 3):

    gcc -O2 -frounding-math -ffp-contract=off -fno-math-errno -fopenmp -o ck program1/ck.c -lflint -lm
    (cd program2 && gcc -O2 -march=native -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o tcert tcert.c -lm)
    gcc -O2 -ffp-contract=off -fopenmp -o spp engine/sp.c -lm        # search program WITHOUT machine-specific options
    export OMP_NUM_THREADS=1
    cp testfiles/P24.set . && xz -dc testfiles/P24.tab.xz > P24.tab

    sha256  P24.set  f0c63bf33d34ad2cac2cf60b14d27eab7543e4e97f5faf5753c5f0627cefe923
    sha256  P24.tab  6459e3cd30d108d0fde41ab50c9dbc4b6b614d65dd0306a4f973357ae2fb84eb

**A. The stored table, leaving cells twice as fine (8 and 4), as in stage 1.**

    ./ck 5 5.25 ny=4 ng=2 bit=1 spur=1 ke=1 nyl=8 ngl=4 in=P24
    (cd program2 && ./tcert mode=check NG=2 NY=4 LY=2 LG=2 KE=1 COST=M SET=../P24.set TABLE=../P24.tab PARTS=4 PROG=tA.prog THREADS=4)

    program 1   CHECKED: all 1075652 classes of the set; g(s) in [0.857699768901, 0.857701118616]; BOUND 0.85770111861536514 (0x1.b72499dc6427p-1)
    program 2   CHECKED: all 1075652 classes of the set; g(s) in [0.857699768910, 0.857701118617]; BOUND 0.857701118617 (0x1.b72499dc66p-1)

**B. The same table, leaving cells four times as fine (16 and 8), as in stage 2.** The table was made for
other leaving cells; any table is a valid input.

    ./ck 5 5.25 ny=4 ng=2 bit=1 spur=1 ke=1 nyl=16 ngl=8 in=P24
    (cd program2 && ./tcert mode=check NG=2 NY=4 LY=4 LG=4 KE=1 COST=M SET=../P24.set TABLE=../P24.tab PARTS=4 PROG=tB.prog THREADS=4)

    program 1   CHECKED: all 1075652 classes of the set; g(s) in [0.803697547823, 0.857701063157]; BOUND 0.85770106315612793 (0x1.b72498p-1)
    program 2   CHECKED: all 1075652 classes of the set; g(s) in [0.803697547826, 0.857701063157]; BOUND 0.857701063157 (0x1.b72498p-1)

**C. A table made by the search program for leaving cells four times as fine** (26 s; not stored here):

    ./spp 5 5.25 ny=4 ng=2 bit=1 spur=1 ke=1 nyl=16 ngl=8 out=Q24
    ./ck 5 5.25 ny=4 ng=2 bit=1 spur=1 ke=1 nyl=16 ngl=8 in=Q24
    (cd program2 && ./tcert mode=check NG=2 NY=4 LY=4 LG=4 KE=1 COST=M SET=../Q24.set TABLE=../Q24.tab PARTS=4 PROG=tC.prog THREADS=4)

    search      RESULT g in [0.8569967891, 0.8569987432], 22 sweeps, classes 1075652 of 1075652 (1.0000)
    sha256  Q24.set  f0c63bf33d34ad2cac2cf60b14d27eab7543e4e97f5faf5753c5f0627cefe923
    sha256  Q24.tab  eba820ac7f65d36bd8d9e9e85cf93a6ef4df8f4ca3590b2d6f3da18fde1c92c7
    program 1   CHECKED: all 1075652 classes of the set; g(s) in [0.856996609716, 0.856998383999]; BOUND 0.85699838399887085 (0x1.b6c87ep-1)
    program 2   CHECKED: all 1075652 classes of the set; g(s) in [0.856996609735, 0.856998383999]; BOUND 0.856998383999 (0x1.b6c87ep-1)

The line of program 2 goes on with its parameters (left out above). A progress file of program 2 must be a
new name in each run.

**The stored table can be made again** (12 s), byte for byte on the machine of the run:

    ./spp 5 5.25 ny=4 ng=2 bit=1 spur=1 ke=1 nyl=8 ngl=4 out=P24b
    search      RESULT g in [0.8576995691, 0.8577015358], 23 sweeps, classes 1075652 of 1075652 (1.0000)

`P24b.set` and `P24b.tab` then have the sha256 values of `P24.set` and `P24.tab` above. With another
compiler or mathematical library the last digits of a table may differ; then it is a table of its own, and
the two programs should still agree with each other on it.

In C the bound is the value at class 532085 (`./tcert mode=one ... HOLE=532085`): its step has no cost
(position 5 is closed) and 8 outcomes of equal weight, so the value is a mean of eight table entries minus
one entry and is exact in few bits. That is why both programs print the same short hexadecimal number; the
number of B has the same form.
