#!/usr/bin/env python3
"""Adds the part lines of both programs again in exact rational arithmetic, compares the sums with the
sums the programs printed, and repeats the final line.  Uses only the Python standard library.
Run in this folder:  python3 readd.py        (exit code 0 and the last line "ALL TESTS HOLD" if everything fits)"""
import sys, glob, re
from fractions import Fraction as F

ok = True
def hx(s): return F(float.fromhex(s))
def test(name, cond):
    global ok
    print(("ok    " if cond else "FAIL  ") + name)
    if not cond: ok = False
TOL = F(1, 10**11)

def parts(path, key, col):
    """sum of the part lines 'PART <key...>' of a file; every part number must occur once"""
    seen = {}
    for line in open(path):
        w = line.split()
        if len(w) > col and w[0] == 'PART' and (key is None or w[1] == key):
            idx = w[col - 1]
            if idx in seen: return None, 0
            seen[idx] = hx(w[col])
    return sum(seen.values(), F(0)), len(seen)

# ---------------- program 1 ----------------
print("program 1")
cfg = dict(l.split() for l in open('program1/logs/RUNS.txt') if l.strip() and not l.startswith('#'))
# star: progress file with lines "PART i value boxes ."; the log ends with the line RESULT ... (hex)
def star_like(prog, log, n_expected, name):
    lines = [l.split() for l in open(prog) if l.startswith('PART')]
    idx = [int(w[1]) for w in lines]
    test("%s: every part once (%d parts)" % (name, len(idx)), sorted(idx) == list(range(n_expected)))
    s = sum((hx(w[2]) for w in lines), F(0))
    res = [l for l in open(log) if l.startswith('RESULT')]
    test("%s: the log has one RESULT line" % name, len(res) == 1)
    printed = hx(re.search(r'\((0x[0-9a-fp.+-]+)\)', res[0]).group(1))
    test("%s: printed sum <= exact sum of the parts, difference below 1e-11" % name, printed <= s and s - printed < TOL)
    return printed
head = open(cfg['star_prog']).readline()
N = int(re.search(r'N=(\d+)', head).group(1))
I3 = star_like(cfg['star_prog'], cfg['star_log'], N, "I3' (star)")
head = open(cfg['bloss_prog']).readline()
m = re.search(r'NS=(\d+)', head)
nparts_J = int(cfg.get('bloss_parts', 2 * int(m.group(1))))
J = star_like(cfg['bloss_prog'], cfg['bloss_log'], nparts_J, "J (blossoms)")
# term1: part lines "PART I1 t value .", "PART I20 i value ." and the RESULT line
log = cfg['term1_log']
s1, n1 = parts(log, 'I1', 3); s20, n20 = parts(log, 'I20', 3)
res = [l for l in open(log) if l.startswith('RESULT')][0]
h = re.findall(r'\((0x[0-9a-fp.+-]+)\)', res)
pI1, pI20, pD = hx(h[0]), hx(h[1]), hx(h[2])
test("I1: printed <= exact sum of %d parts" % n1, s1 is not None and pI1 <= s1 and s1 - pI1 < TOL)
test("I20: printed >= exact sum of %d parts" % n20, s20 is not None and pI20 >= s20 and pI20 - s20 < TOL)
test("I1 - I20: printed <= I1 - I20", pD <= pI1 - pI20 and pI1 - pI20 - pD < TOL)
log = cfg['cut_log']
sc, nc = parts(log, 'I2c', 3)
res = [l for l in open(log) if l.startswith('RESULT')][0]
pC = hx(re.search(r'\((0x[0-9a-fp.+-]+)\)', res).group(1))
test("I2c: printed <= exact sum of %d parts" % nc, sc is not None and pC <= sc and sc - pC < TOL)
tl = open(cfg['total_log']).read()
erh1 = hx(re.search(r'E r / 2 >= [0-9.]+ \((0x[0-9a-fp.+-]+)\)', tl).group(1))
b1 = hx(re.search(r'beta_MM\(3\) >= [0-9.]+ \((0x[0-9a-fp.+-]+)\)', tl).group(1))
args = [hx(a) for a in re.search(r'^# ./total (.*)$', tl, re.M).group(1).split()]
test("total: its four arguments are the printed sums of the four runs", args == [pD, pC, I3, J])
exact1 = erh1 * (1 + pD + pC + I3 + J)
test("total: printed beta <= (E r/2)(1 + (I1 - I20) + I2c + I3' + J), difference below 1e-11", b1 <= exact1 and exact1 - b1 < TOL)
test("E r/2 of program 1 is below 0.2769801392", erh1 < F(2769801392, 10**10))
print("      program 1: beta >= %.10f" % (int(b1 * 10**10) / 10**10))

# ---------------- program 2 ----------------
print("program 2")
sm = open('program2/run/' + cfg['p2_sum']).read()
def sumline(tag): return hx(re.search(r'^SUM ' + re.escape(tag) + r'\s+[<>]= [0-9.]+\s+(0x[0-9a-fp.+-]+)', sm, re.M).group(1))
vals = {}
for tag, fn, up in (('I1', cfg['p2_I1'], 0), ('I2', cfg['p2_I2'], 1), ('C2', cfg['p2_C2'], 0), ('I3', cfg['p2_I3'], 0), ('J', cfg['p2_J'], 0)):
    s, n = parts('program2/run/' + fn, tag, 5)
    p = sumline(tag); vals[tag] = p
    if up: test("%s: printed >= exact sum of %d parts" % (tag, n), s is not None and p >= s and p - s < TOL)
    else:  test("%s: printed <= exact sum of %d parts" % (tag, n), s is not None and p <= s and s - p < TOL)
n2 = len([l for l in open('program2/run/' + cfg['p2_I2']) if l.startswith('PART')])
test("I2 (upper bound) has all %s x cells" % cfg['p2_xcells'], n2 == int(cfg['p2_xcells']))
erh2 = hx(re.search(r'^SUM E r / 2 >= [0-9.]+\s+(0x[0-9a-fp.+-]+)', sm, re.M).group(1))
b2 = hx(re.search(r'^SUM beta >= [0-9.]+\s+\(hex (0x[0-9a-fp.+-]+)\)', sm, re.M).group(1))
exact2 = erh2 * (1 + vals['I1'] - vals['I2'] + vals['C2'] + vals['I3'] + vals['J'])
test("printed beta <= (E r/2)(1 + I1 - I2 + C2 + I3 + J), difference below 1e-11", b2 <= exact2 and exact2 - b2 < TOL)
test("E r/2 of program 2 is below 0.2769801392", erh2 < F(2769801392, 10**10))
print("      program 2: beta >= %.10f" % (int(b2 * 10**10) / 10**10))

w = min(b1, b2)
print("weaker of the two: beta >= %.7f" % (int(w * 10**7) / 10**7))
stated = F(cfg['stated'])
test("the stated bound %s is not above the weaker value" % cfg['stated'], stated <= w)
print("ALL TESTS HOLD" if ok else "SOME TEST FAILED")
sys.exit(0 if ok else 1)
