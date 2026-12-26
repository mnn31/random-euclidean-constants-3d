#!/usr/bin/env python3
"""Whole blocks of a rejection file against the Monte Carlo value of the formula (mcf.py, exact volumes, float).
usage: blockcmp.py rejfile nblocks samples seed
Takes at random blocks of side 1/64 whose four parts of side 1/128 are in the file with all three classes computed
and a positive main term, and prints for each class the bound of the file (sum of the four parts), the value of
the formula and their ratio. The ratio should be above 1 up to the noise of the Monte Carlo value."""
import sys, os, re, random, subprocess, tempfile
here = os.path.dirname(os.path.abspath(__file__)); top = os.path.dirname(here)
rf, nb, ns, seed = sys.argv[1], int(sys.argv[2]), sys.argv[3], int(sys.argv[4])
N = {}
for l in open(rf):
    if l[0] == '#': continue
    f = l.split(); N[(int(f[0]), int(f[1]))] = [float(u) for u in f[2:8]]
inf = float('inf'); random.seed(seed); cand = []
for bx in range(64):
    for br in range(1, 64):
        ks = [(2 * bx + a, 2 * br + b) for a in (0, 1) for b in (0, 1)]
        if all(k in N and max(N[k][3:6]) < inf and min(N[k][0:3]) > 0 for k in ks): cand.append((bx, br))
random.shuffle(cand); print('blocks of side 1/64 with all four parts and all classes computed:', len(cand))
tmp = tempfile.mkdtemp()                       # mcf.py with more digits in its output
open(os.path.join(tmp, 'mcfe.py'), 'w').write(open(os.path.join(top, 'mcf.py')).read().replace('%.7f', '%.3e'))
open(os.path.join(tmp, 'vol.py'), 'w').write(open(os.path.join(top, 'vol.py')).read())
worst = 99.0
for (bx, br) in cand[:nb]:
    out = subprocess.check_output([sys.executable, os.path.join(tmp, 'mcfe.py'), ns, str(bx * 64 + br), '%d,-%d' % (bx, br)]).decode()
    m = re.search(r'rejection: E1 (\S+) E2 (\S+) E3 (\S+)', out); f = [float(m.group(i)) for i in (1, 2, 3)]
    o = [sum(N[(2 * bx + a, 2 * br + b)][3 + j] for a in (0, 1) for b in (0, 1)) for j in range(3)]
    r = [o[j] / f[j] if f[j] > 0 else 99.0 for j in range(3)]; worst = min(worst, min(r))
    print((bx, br), 'bound %.3e %.3e %.3e formula %.3e %.3e %.3e ratio %.2f %.2f %.2f' % tuple(o + f + r)); sys.stdout.flush()
print('smallest ratio bound / formula: %.3f' % worst)
