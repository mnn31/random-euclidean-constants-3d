#!/usr/bin/env python3
# compare.py: compare the outputs of the two programs line by line and print the bound as an exact fraction.
# Manan Gupta, December 2026. Computer-assisted, not peer reviewed. See README.md.
# usage: python3 compare.py FILE1 FILE2
# Compared: the line of parameters, the line of constants, the sum of the table, the table lines, the number of
# states, and the four integers (lo, up, mn, cs) of every sweep. Times and other words after them are ignored.
# If the two files do not hold the same sweeps, this is said (DIFFERENT NUMBER OF SWEEPS), only the sweeps that both
# hold are compared and used for the bound, and the exit code is 2. Exit code 0: all equal. Exit code 1: a difference.
import sys
from fractions import Fraction

def read(name):
    head, sweeps = [], {}
    for line in open(name):
        w = line.split()
        if not w:
            continue
        if w[0] == 'sweep':
            sweeps[int(w[1])] = tuple(int(x) for x in w[2:6])
        elif w[0] == 'states':
            head.append('states ' + w[1].rstrip(','))
        elif w[0] in ('H', 'VOLu', 'sum', 'E'):
            head.append(' '.join(w))
    return head, sweeps

h1, s1 = read(sys.argv[1])
h2, s2 = read(sys.argv[2])
if not h1 or not h2:
    print('NO HEAD LINE: one of the files holds no run')
    sys.exit(1)
ok = True
if h1 != h2:
    ok = False
    for a, b in zip(h1, h2):
        if a != b:
            print('DIFFERENT HEAD LINE:\n  ' + a + '\n  ' + b)
    if len(h1) != len(h2):
        print('DIFFERENT NUMBER OF HEAD LINES')
common = sorted(set(s1) & set(s2))
for t in common:
    if s1[t] != s2[t]:
        ok = False
        print('DIFFERENT AT SWEEP', t, s1[t], s2[t])
if not common:
    ok = False
    print('NO COMMON SWEEP')
same = set(s1) == set(s2)
if not same:
    print('DIFFERENT NUMBER OF SWEEPS: %d and %d; only the sweeps that both files hold are compared' % (len(s1), len(s2)))
par = dict(zip(h1[0].split()[0::2], h1[0].split()[1::2]))
H = int(par['H'])
print('head lines: %d and %d; sweeps: %d and %d; compared sweeps %d to %d'
      % (len(h1), len(h2), len(s1), len(s2), common[0] if common else 0, common[-1] if common else 0))
if ok:
    best = min(common, key=lambda t: (s1[t][1], t))
    up = s1[best][1]
    b = Fraction(up * 325, H * 46 * 2 ** 26)
    k = 10 ** 10
    dec = -((-b.numerator * k) // b.denominator)          # rounded up to 10 decimals
    print('ALL EQUAL' if same else 'EQUAL ON THE SWEEPS THAT BOTH FILES HOLD (%d to %d)' % (common[0], common[-1]))
    print('smallest up: %d at sweep %d' % (up, best))
    print('bound = up * 325 / (H * 46 * 2^26) = %d/%d < %d.%010d' % (b.numerator, b.denominator, dec // k, dec % k)
          if Fraction(dec, k) > b else 'bound = %d/%d = %d.%010d' % (b.numerator, b.denominator, dec // k, dec % k))
sys.exit((0 if same else 2) if ok else 1)
