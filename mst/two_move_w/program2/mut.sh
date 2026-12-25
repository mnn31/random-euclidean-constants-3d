#!/bin/sh
# deliberate-error test: each numbered error is switched on by MUT and the test named next to it must report it
# usage: sh mut.sh N    (N = 16 takes about four minutes)
N=${1:-16}
echo "== no error (MUT=0)"
./c2nd $N p 150 12 2>/dev/null
./c2nd $N r 300
./c2nd $N d 300 2>/dev/null
for m in 1 2 3 4 5 6 7 12 13; do echo "== MUT=$m (pointwise test)"; MUT=$m ./c2nd $N p 150 12 2>/dev/null | grep -v fallbacks; done
for m in 8 9; do echo "== MUT=$m (cell rule test)"; MUT=$m ./c2nd $N r 300; done
for m in 10 11 14; do echo "== MUT=$m (domain test)"; MUT=$m ./c2nd $N d 300 2>/dev/null; done
# rule W: the same tests, and the errors that concern only rule W
echo "== rule W, no error"
RULE=W ./c2nd $N p 150 12 2>/dev/null
RULE=W ./c2nd $N d 300 2>/dev/null
echo "== rule W, MUT=15 (pointwise test)"; RULE=W MUT=15 ./c2nd $N p 150 12 2>/dev/null | grep -v fallbacks
for m in 10 11 14 16 17 18; do echo "== rule W, MUT=$m (domain test)"; RULE=W MUT=$m ./c2nd $N d 300 2>/dev/null; done
