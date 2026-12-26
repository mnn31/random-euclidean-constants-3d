#!/usr/bin/env python3
"""Two rejection files on the same main file, entry by entry (block and class).
usage: entrycmp.py mainfile rejfile_new rejfile_old      (.gz allowed)
Prints how many entries are finite in both, how many new ones are above the old ones, quantiles of new / old, the
sum of max(0, main - rejection) for each file and for the smaller of the two entries, and the net that the old
file has on entries that the new file leaves out (inf)."""
import sys, gzip
from fractions import Fraction as Fr
def op(fn): return gzip.open(fn, 'rt') if fn.endswith('.gz') else open(fn)
M = {}
for l in op(sys.argv[1]):
    if l[0] == '#': continue
    f = l.split(); M[(int(f[0]), int(f[1]))] = [float(u) for u in f[2:5]]
def rd(fn):
    R = {}
    for l in op(fn):
        if l[0] == '#': continue
        f = l.split(); R[(int(f[0]), int(f[1]))] = [float(u) for u in f[5:8]]
    return R
N, O = rd(sys.argv[2]), rd(sys.argv[3]); inf = float('inf')
nf = worse = 0; sn = so = sm = lost = Fr(0); rn = ro = 0.0; ratio = []
for k in M:
    for j in range(3):
        m = M[k][j]; a = N.get(k, [inf] * 3)[j]; b = O.get(k, [inf] * 3)[j]
        if a < inf: sn += max(Fr(0), Fr(m) - Fr(a))
        if b < inf: so += max(Fr(0), Fr(m) - Fr(b))
        if min(a, b) < inf: sm += max(Fr(0), Fr(m) - Fr(min(a, b)))
        if a < inf and b < inf:
            nf += 1; worse += a > b; rn += a; ro += b
            if b > 0: ratio.append(a / b)
        if a == inf and b < inf and m > b: lost += Fr(m) - Fr(b)
ratio.sort(); q = lambda p: ratio[min(len(ratio) - 1, int(p * len(ratio)))]
print('entries finite in both: %d; new above old: %d' % (nf, worse))
print('new / old: min %.3f, 10 %% %.3f, median %.3f, 90 %% %.3f, max %.3f' % (q(0), q(0.1), q(0.5), q(0.9), q(1)))
print('rejection on these entries: new %.7f, old %.7f (ratio %.4f)' % (rn, ro, rn / ro))
print('s: new %.7f, old %.7f, smaller entry of the two %.7f' % (int(sn * 10**7) / 1e7, int(so * 10**7) / 1e7, int(sm * 10**7) / 1e7))
print('net of the old file on entries left out by the new file: %.3g' % float(lost))
