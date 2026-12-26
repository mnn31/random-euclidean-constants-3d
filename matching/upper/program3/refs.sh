#!/bin/bash
cd .
R=ref.py
# needs ./mcheck (gcc -O2 -fopenmp -frounding-math -o mcheck mcheck.c -lm)
echo "== setting 1: 7 cells, a = 9/5, B = 2, DM = 3, two bins (edge 0.7)"
DUMPF=Ft1.txt ./mcheck 9 5 1 2 3 32 80 1600 2 56 1e-11 400 | tail -1
python3 $R Ft1.txt 2 3 1.8 0.7 --n 3000000
echo "== setting 2: 7 cells, a = 9/5, B = 3, DM = 4, two bins (edge 0.7)"
DUMPF=Ft2.txt ./mcheck 9 5 1 3 4 32 80 1600 2 56 1e-11 400 | tail -1
python3 $R Ft2.txt 3 4 1.8 0.7 --n 200000
echo "== setting 3: 19 cells, a = 19/10, B = 2, DM = 2, three bins (edges 0.7, 1.8)"
DUMPF=Ft3.txt ./mcheck 19 10 2 2 2 32 80 1600 3 56 144 1e-11 400 | tail -1
python3 $R Ft3.txt 2 2 1.9 0.7 1.8 --n 200000
echo "== setting 4: 7 cells, a = 2, B = 1, DM = 4, three bins (edges 0.5, 1.5): buffer of one"
DUMPF=Ft4.txt ./mcheck 2 1 1 1 4 32 80 1600 3 40 120 1e-11 400 | tail -1
python3 $R Ft4.txt 1 4 2.0 0.5 1.5 --n 200000
echo "== setting 5: 7 cells, a = 9/5, B = 4, DM = 4, two bins (edge 0.7): full buffer"
DUMPF=Ft5.txt ./mcheck 9 5 1 4 4 32 80 1600 2 56 1e-11 400 | tail -1
python3 ref.py Ft5.txt 4 4 1.8 0.7 --n 200000
echo done
