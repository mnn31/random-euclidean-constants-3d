# The list allow_L7b5_200.txt

32,156 lines, sha256 27074fa3c948490cfe8d1a95cbd76e4de2646e7272efe222a0ba6fafe7f9f28c. A line `mask cur cw`
names one class of states: mask = the sum of 2^lag over the members of the post-decision state (the current point
and the buffered points), cur = the lag of the current point, cw = the sorted word of the class as the number
sum_i b_i NB^i with NB = 5 bins (NOTE.md, section H9, part A1).

**How the list was found plays no part in the proof** (NOTE.md, section H9, end of part A3): each program
builds its allowed set from the list by itself, stops if a start state is not allowed, and checks the
inequality at every allowed state. A poor list only gives a larger value.

How it was made:

1. Setting with 12 cells and the other parameters of the run (a = 17/10, buffer 4, lag 7, five bins with the
   edges 20, 48, 88, 144): float value iteration without a restriction, then a simulation of the resulting rule,
   10^9 steps (2.5e8 in each of 4 threads, fixed seed), which counts how often each class occurs:

       NOFINAL=1 LUMP=1 SIM=250000000 SIMOUT=sim_L7b5.txt ./colnext h2 289 100 4 7 64 80 1600 5 20 48 88 144 2e-6 60

   (run with an earlier build of the program that had the same options).
2. The classes that occurred at least 200 times were kept:

       python3 sel.py sim_L7b5.txt 4 7 5 200 allow_L7b5_200.txt

The file of the counts (sim_L7b5.txt) is not in the folder. The steps were not repeated with the final source,
so it was not tested that they give the same file again.

At 27 cells the programs build from the list the allowed set A of NOTE.md (section H9, part A2): 210,468 words
in 27,989 classes, 111,851,324,388 allowed post-decision states, 2,570,901,606 stored numbers.
