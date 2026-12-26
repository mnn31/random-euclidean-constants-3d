# List of the classes worth computing, from a main file and an earlier rejection file (for example the published one).
# Class j of a block is left out when the earlier rejection bound is at least FAC times its main term: the new bound
# is not expected to get below the main term there. Steering only: a class left out counts 0.
# usage: python3 mkskip.py mainfile old_rejection_file(.gz) FAC > skip.txt
import sys, gzip
op = gzip.open if sys.argv[2].endswith('.gz') else open
O = {}
for l in op(sys.argv[2], 'rt'):
    if l[0] == '#': continue
    f = l.split(); O[(int(f[0]), int(f[1]))] = [float(u) for u in f[5:8]]
FAC = float(sys.argv[3])
for l in open(sys.argv[1]):
    if l[0] == '#': continue
    f = l.split(); k = (int(f[0]), int(f[1])); m = [float(u) for u in f[2:5]]
    if sum(m) <= 0 or k not in O: continue
    mask = 0
    for j in range(3):
        if m[j] > 0 and not (O[k][j] >= FAC * m[j]): mask |= 1 << j      # inf or nan in the old file: left out
    if mask != 7: print(k[0], k[1], mask)
