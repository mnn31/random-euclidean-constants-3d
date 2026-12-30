#!/usr/bin/env python3
"""Re-adds the part lines of the two check runs (no other file of the folder is needed than logs/).

Without an argument: the run of stage 2 (files logs/R2_*), which gives the bound of this folder. With the
argument 1: the run of stage 1 (files logs/R1_*).

For each program: reads the progress file and the log, tests that the parts 0..63 occur exactly once in
each, that the class counts of the two agree part by part and add up to the size of the set, that the ends
printed in the log are the values of the progress file, that the largest value over the parts is the
BOUND of the CHECKED line, that the first line of the progress file (parameters and the two sums of the data
files) is the parameter line of the log, and that the log ends with exit code 0 and has no NO BOUND line. Exact arithmetic on the hexadecimal values (float.fromhex, comparisons only).
Prints the two bounds and the weaker one. Exit code 0 only if every test holds."""
import re, sys, os
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR

def up12(x): return str(Decimal(x).quantize(Decimal('1e-12'), rounding=ROUND_CEILING))   # exact, rounded up
def dn12(x): return str(Decimal(x).quantize(Decimal('1e-12'), rounding=ROUND_FLOOR))     # exact, rounded down

D = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'logs')
SET, PARTS = 1331060056, 64
bad = []
def need(c, msg):
    if not c: bad.append(msg); print('FAIL:', msg)

def checked(log):
    L = [l for l in log if l.startswith('CHECKED')]
    need(len(L) == 1, 'exactly one CHECKED line')
    m = re.match(r'CHECKED: all (\d+) classes of the set; g\(s\) in \[([0-9.]+), ([0-9.]+)\]; BOUND ([0-9.]+) \((0x[0-9a-f.]+p[-+]?\d+)\)', L[0])
    need(m is not None, 'form of the CHECKED line')
    return int(m.group(1)), float(m.group(2)), float(m.group(3)), m.group(4), float.fromhex(m.group(5)), m.group(5)

def run(name, progfile, logfile, progre, logre, tagtests, tagline):
    P = open(os.path.join(D, progfile)).read().split('\n')
    log = open(os.path.join(D, logfile)).read().split('\n')
    for t in tagtests: need(t in P[0], '%s: first line of the progress file holds "%s"' % (name, t))
    need(any(l == tagline % P[0] or l.endswith(tagline % P[0]) for l in log), '%s: the first line of the progress file is the parameter line of the log' % name)
    ex = [l for l in log if l.startswith('exit ')]
    need(len(ex) >= 1 and all(l.startswith('exit 0 ') for l in ex), '%s: the log ends with exit 0' % name)
    need(not any(('NO BOUND' in l) or ('NOT FINISHED' in l) for l in log), '%s: no NO BOUND or NOT FINISHED line in the log' % name)
    part = {}
    for l in P[1:]:
        if l == '': continue
        m = re.fullmatch(progre, l)
        need(m is not None, '%s: progress line: %s' % (name, l[:40]))
        if not m: continue
        k = int(m.group('k')); need(k not in part, '%s: part %d once in the progress file' % (name, k))
        part[k] = (int(m.group('n')), float.fromhex(m.group('lo')), float.fromhex(m.group('hi')))
    need(sorted(part) == list(range(PARTS)), '%s: parts 0..%d in the progress file' % (name, PARTS - 1))
    seen = {}
    for l in log:
        m = re.match(logre, l)
        if not m: continue
        k = int(m.group('k')); need(k not in seen, '%s: part %d once in the log' % (name, k)); seen[k] = 1
        if k not in part: need(False, '%s: part %d of the log is in the progress file' % (name, k)); continue
        need(int(m.group('n')) == part[k][0], '%s: classes of part %d' % (name, k))
        need(abs(float(m.group('hi')) - part[k][2]) < 1e-12, '%s: largest value of part %d' % (name, k))
        if m.groupdict().get('lo'): need(abs(float(m.group('lo')) - part[k][1]) < 1e-12, '%s: least value of part %d' % (name, k))
    need(sorted(seen) == list(range(PARTS)), '%s: parts 0..%d in the log' % (name, PARTS - 1))
    total = sum(v[0] for v in part.values()); need(total == SET, '%s: classes add up to %d' % (name, SET))
    hi = max(v[2] for v in part.values()); lo = min(v[1] for v in part.values())
    n, clo, chi, btxt, bhex, hx = checked(log)
    need(n == SET, '%s: CHECKED line names all classes' % name)
    need(hi == bhex, '%s: largest part value equals the BOUND (%s)' % (name, hx))
    need(abs(float(btxt) - bhex) < 1e-12 and float(btxt) >= bhex - 1e-17, '%s: decimal and hexadecimal BOUND agree' % name)
    need(abs(lo - clo) < 2e-12 and abs(hi - chi) < 2e-12, '%s: ends of the CHECKED line' % name)
    print('%-9s %d parts, %d classes, g(s) in [%s, %s] (rounded outward), BOUND %s = %s' % (name, len(part), total, dn12(lo), up12(hi), hi.hex(), Decimal(hi)))
    return hi

H = r'(?:0x[0-9a-f.]+p[-+]?\d+)'
# stage 2 (the bound of this folder) by default; "python3 readd.py 1" re-adds the run of stage 1
STAGE = sys.argv[1] if len(sys.argv) > 1 else '2'
need(STAGE in ('1', '2'), 'the argument is 1 or 2')
if bad: sys.exit(1)
R = 'R' + STAGE
NYL, NGL, STATED, EARLIER = (('20', '12', 0.8302163, 0.8303360210786971) if STAGE == '1' else
                             ('40', '24', 0.830085, 0.830216234411))
b1 = run('program 1', R + '_ck.prog', R + '_ck.log',
         r'part (?P<k>\d+) classes (?P<n>\d+) max (?P<hi>' + H + r') min (?P<lo>' + H + r') \([0-9.]+\)',
         r'part (?P<k>\d+) of 64: (?P<n>\d+) classes, largest g\(s\) (?P<hi>[0-9.]+),',
         ['set=1331060056', 'parts=64', 'ny=10', 'nyl=' + NYL, 'ng=6', 'ngl=' + NGL], 'for: %s')
b2 = run('program 2', R + '_tcert_M.prog', R + '_tcert_M.log',
         r'part (?P<k>\d+) classes (?P<n>\d+) least (?P<lo>' + H + r') largest (?P<hi>' + H + r') end',
         r'part (?P<k>\d+) of 64: classes (?P<n>\d+), g\(s\) in \[(?P<lo>[0-9.]+), (?P<hi>[0-9.]+)\]',
         ['in the set 1331060056', 'parts 64', '6 x 10', 'leaving ' + NGL + ' x ' + NYL], '; parameters: %s')
w = max(b1, b2)
need(w < STATED < EARLIER, 'the weaker bound is below %s, which is below the earlier %s' % (STATED, EARLIER))
print('difference of the two bounds: %.2e' % abs(b1 - b2))
if not bad: print('stage %s, weaker bound: beta <= %s (%s, rounded up), rounded up further %s' % (STAGE, up12(w), w.hex(), STATED))
print('ALL TESTS HOLD' if not bad else '%d TESTS FAIL' % len(bad))
sys.exit(1 if bad else 0)
