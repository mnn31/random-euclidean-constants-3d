#!/usr/bin/env python3
"""final.py [STATED] FILES_OF_LINES_FOR_K...: the base value and K_lo of each program, their sum, and the stated bound.

    python3 final.py ord1/run/ord_lines*.txt ord2/out*/r_*.txt
    python3 final.py 0.2812 ord1/run/ord_lines*.txt ord2/out*/r_*.txt      (also tests a stated bound)

It runs readd.py (base value of both programs; must end with ALL TESTS HOLD) and ksum.py (K_lo of both programs;
must not stop), reads their final lines and adds, program by program:

    beta >= base value of program p + K_lo of program p            (p = 1, 2),

and gives the smaller of the two sums, rounded down. The two numbers of a program are each rounded down to ten
places before they are added, so the sum is on the safe side. Any failure of readd.py or ksum.py stops this script.
It ends with FINAL: ... or with FAILED."""
import re, subprocess, sys
from fractions import Fraction as Fr
args = sys.argv[1:]; stated = None
if args and re.fullmatch(r'0\.\d+', args[0]): stated = Fr(args[0]); args = args[1:]
if not args: sys.exit(__doc__)
def fail(msg): print('FAILED: ' + msg); sys.exit(1)
r = subprocess.run([sys.executable, 'readd.py'], capture_output=True, text=True)
if r.returncode != 0 or not r.stdout.strip().endswith('ALL TESTS HOLD'): fail('readd.py did not end with ALL TESTS HOLD')
m = re.findall(r'^program 1: beta >= (\d\.\d{10})      program 2: beta >= (\d\.\d{10})$', r.stdout, re.M)
if len(m) != 1: fail('readd.py: no final line')
base = [Fr(x) for x in m[0]]
k = subprocess.run([sys.executable, 'ksum.py'] + args, capture_output=True, text=True)
if k.returncode != 0 or 'STOP' in k.stdout + k.stderr: fail('ksum.py stopped: ' + (k.stderr.strip() or k.stdout.strip())[-200:])
print('\n'.join(l for l in k.stdout.splitlines() if 'with the number' not in l))          # the lines of ksum.py, as they are
K = []
for p in (1, 2):
    m = re.findall(r'^program %d: sum = \d\.\d+,  K_lo >= \(3/\(2 pi\)\) sum >= (\d\.\d{10})$' % p, k.stdout, re.M)
    if len(m) != 1: fail('ksum.py: no final line of program %d (no lines of this program?)' % p)
    K.append(Fr(m[0]))
    out = re.findall(r'^program %d: (\d+) boxes are not surely inside the domain' % p, k.stdout, re.M)
    if out: print('note: program %d: %s boxes are not surely inside the domain and are not counted' % (p, out[0]))
def down(x, d): n = x.numerator*10**d//x.denominator; return '%d.%0*d' % (n//10**d, d, n % 10**d)
tot = [base[i] + K[i] for i in (0, 1)]
for i in (0, 1): print('program %d: base value >= %s, K_lo >= %s, beta >= %s' % (i + 1, down(base[i], 10), down(K[i], 10), down(tot[i], 10)))
w = min(tot); print('the weaker of the two: beta >= %s; rounded down to four places: %s' % (down(w, 10), down(w, 4)))
if stated is not None and stated > w: fail('the stated bound %s is above the weaker value %s' % (args and sys.argv[1], down(w, 10)))
print('FINAL: beta >= %s%s' % (down(w, 4) if stated is None else sys.argv[1], '' if stated is None else ' (stated; not above the weaker value)'))
