#!/usr/bin/env python3
"""test_sumord.py: sumord.py must refuse damaged files (cut, joined, changed lines; wrong check sums; boxes that overlap). The three lines below are examples of the FORMAT only (numbers of an early run)."""
import subprocess, sys, os, tempfile
L = ["B 5052 12 4 0 0.044999999999999998 5 0 9 0x1.8492492492492p+2 0x1.9249249249249p+2 0x1.e7b3e04df0bdfp+0 0x1.f379f64616df8p+0 0x1.47ae147ae147bp-3 0x1p-2 0x1.c5610de7176bep-26 0x1.c5610de7176bep-26 0x1.c64033e40fdf3p-26 0x1.cbffeb4a14656p-26 0x1.1e3fb77c7ec35p-29 o1=1 sizes=39 j0=-56 cells=10754 time=0.60\n",
     "B 5052 12 4 0 0.044999999999999998 5 0 10 0x1.8492492492492p+2 0x1.9249249249249p+2 0x1.f379f64616df8p+0 0x1.ff400c3e3d012p+0 0x1.47ae147ae147bp-3 0x1p-2 0x1.c3f3b58b271dfp-26 0x1.c3f3b58b271dfp-26 0x1.c4d172fd88d28p-26 0x1.ca8a1b2f01952p-26 0x1.1e3fb77c7ec51p-29 o1=1 sizes=39 j0=-56 cells=10775 time=0.62\n"]
def fnv32(t):
    h = 2166136261
    for c in t.encode(): h = ((h ^ c) * 16777619) & 0xffffffff
    return h
def mark(l): return l[:-1] + ' end=%08x\n' % fnv32(l[:-1])       # the line with its end mark
RAW = L; L = [mark(l) for l in L]
here = os.path.dirname(os.path.abspath(__file__))
def run(text):
    with tempfile.NamedTemporaryFile('w', suffix='.txt', delete=False, newline='') as f: f.write(text); name = f.name
    r = subprocess.run([sys.executable, os.path.join(here, 'sumord.py'), name], capture_output=True, text=True); os.unlink(name)
    return r.returncode, (r.stdout + r.stderr)
cases = [('two good lines', L[0] + L[1], True),
         ('a comment and an empty line between', '# note\n' + L[0] + '\n' + L[1], True),
         ('first line cut in a number and joined with the next', L[0][:150] + L[1], False),
         ('first line cut between two fields and joined', L[0][:L[0].index(' 0x1.c5610')] + ' ' + L[1], False),
         ('first line cut after the bounds, tail missing, joined', L[0][:L[0].index(' o1=')] + ' ' + L[1], False),
         ('first line cut inside its end mark and joined', L[0][:-5] + L[1], False),
         ('last line without its end', L[0] + L[1][:-1], False),
         ('last line cut in the last bound', L[0] + L[1][:L[1].index('p-29') + 3] + '\n', False),
         ('last line cut in the exponent of the last bound, rest lost', L[0] + L[1][:L[1].index('p-29 o1') + 3] + '\n', False),
         ('a number replaced by nan (check sum made anew)', mark(RAW[0].replace('0x1.c5610de7176bep-26', 'nan', 1)) + L[1], False),
         ('a number replaced by inf (check sum made anew)', mark(RAW[0].replace('0x1.cbffeb4a14656p-26', 'inf')) + L[1], False),
         ('a decimal number in place of a hex number (sum anew)', mark(RAW[0].replace('0x1.cbffeb4a14656p-26', '1.5')) + L[1], False),
         ('one field too many (check sum made anew)', mark(RAW[0].replace(' o1=1', ' 0x1p-1 o1=1')) + L[1], False),
         ('carriage returns', L[0].replace('\n', '\r\n') + L[1], False),
         ('a line of other text', 'hello\n' + L[0], False),
         ('the same box twice with different corners (sum anew)', L[0] + mark(RAW[0].replace('0x1.9249249249249p+2', '0x1.9249249249248p+2')), False),
         ('two boxes that overlap (check sum made anew)', L[0] + mark(RAW[1].replace('0x1.f379f64616df8p+0 0x1.ff4', '0x1.f379f64616df7p+0 0x1.ff4')), False),
         ('a box outside its coarse box (check sum made anew)', mark(RAW[0].replace('0x1.8492492492492p+2 0x1.9249249249249p+2', '0x1.8492492492492p+2 0x1.a249249249249p+2')), False),
         ('one digit of a bound changed, old check sum', L[0].replace('0x1.c5610de7176bep-26', '0x1.c5610de7176bep-25', 1) + L[1], False),
         ('one digit of the box changed, old check sum', L[0].replace('0x1.e7b3e04df0bdfp+0', '0x1.e7b3e04df0bdep+0') + L[1], False),
         ('a line without its end mark', RAW[0] + L[1], False),
         ('a wrong check sum', L[0][:-9] + '00000000\n' + L[1], False)]
bad = 0
for name, text, good in cases:
    rc, out = run(text); ok = (rc == 0 and 'proved G_ord' in out) if good else (rc != 0 and 'proved G_ord' not in out)
    print('%-62s %s%s' % (name, 'accepted' if rc == 0 else 'refused', '' if ok else '   <-- WRONG')); bad += not ok
print('test_sumord: %d cases, %d wrong' % (len(cases), bad)); sys.exit(1 if bad else 0)
