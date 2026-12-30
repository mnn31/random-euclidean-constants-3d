#!/usr/bin/env python3
"""Adds the part lines of the programs again in exact rational arithmetic, tests every check sum of a part line,
compares the sums with the sums the programs printed (in the safe direction), and repeats the final line.
Uses only the Python standard library.  It runs no program and does not test the mathematics.

Run in this folder:   python3 readd.py
Exit code 0 and the last line "ALL TESTS HOLD" if everything fits.  A run that is listed in G_program1/logs/RUNS.txt
but whose files are not here is reported as GAP and makes the last line "ALL TESTS HOLD (WITH GAPS)".
The stated bound is read from STATED_BOUND.txt and must not be above the sum of the weaker values.

Not tested here: that the number of groups of program 1 for G is the one that M needs; that the plan of program 2
for G has every unit cell (a missing cell only lowers the bound); the table sums in the head line of program 1 for
A and P and in the tag of program 2 for G (they are written by those programs; the sha256 of the table is in their
logs or lists of sums); the value of A (one closed form without parts); a changed value in a part line of the two
programs 2, whose lines have no check sum of their own (it would show only in the total and, for G, in the number of
boxes)."""
import sys, os, re, hashlib
from fractions import Fraction as F

ok = True
gaps = []
TOL = F(1, 10**12)
TABLE_SHA = "135e066f13c7dabf58c3689afdc5aa33a6ba462a4616a87628834348f836b706"
MASK = (1 << 64) - 1

def hx(s): return F(float.fromhex(s))
def dec(x, n=10):                                                       # decimal string rounded down, x >= 0, exact
    q = int(x * 10**n); return "%d.%0*d" % (q // 10**n, n, q % 10**n)
def decup(x, n=10):                                                     # rounded up
    q = -int(-x * 10**n // 1); return "%d.%0*d" % (q // 10**n, n, q % 10**n)
def test(name, cond):
    global ok
    print(("ok    " if cond else "FAIL  ") + name)
    if not cond: ok = False
    return cond
def gap(name):
    gaps.append(name); print("GAP   " + name)
def fnv(h, s):
    for ch in s.encode():
        h = ((h ^ ch) * 1099511628211) & MASK
    return h
FNV0 = 1469598103934665603
def cfg(path):
    d = {}
    if os.path.exists(path):
        for l in open(path):
            if l.strip() and not l.startswith('#'):
                k, v = l.split(None, 1); d[k] = v.strip()
    return d
def sha_in_log(path): return TABLE_SHA in open(path).read()

# the table: K, radii in twentieths, values in thousandths in the class order a <= b <= c
def read_table(path):
    K = None; rad = None; val = {}
    for l in open(path):
        if l.startswith('#') or not l.strip(): continue
        w = l.split()
        if w[0] == 'K': K = int(w[1])
        elif w[0] == 'RHO20': rad = [int(x) for x in w[1:]]
        else: val[(int(w[0]), int(w[1]), int(w[2]))] = int(w[3])
    order = [(a, b, c) for a in range(1, K + 2) for b in range(a, K + 2) for c in range(b, K + 2)]
    assert len(rad) == K and sorted(val) == sorted(order)
    return K, rad, [val[c] for c in order]
TK, TRAD, TVAL = read_table('table_K20_ov.txt')
FMAX = max(TVAL)                                            # in thousandths
def mix(h, x): return ((h ^ x) * 1099511628211) & MASK
def tsum_radii_values(first):                               # sum of the table values as programs put it in their tags
    h = FNV0
    for x in first + TVAL: h = mix(h, x)
    return "%016x" % h
TSUM_O1 = tsum_radii_values([0] + TRAD)                     # O1: radii rho_0 .. rho_K, then the values
TSUM_PAIRA = tsum_radii_values([TK] + TRAD)                 # paira: K, radii rho_1 .. rho_K, then the values

# ------------------------------------------------------------------ G, program 1
# checkpoint: head line "O1-2 src=.. fam=M K=20 M=.. N=.. groups=.. second=1 damage=0 table=..", then lines
# "group g X Y boxes volumes sum CHECK end".  X, Y already contain a lower bound of pi^2.
#   first part  = (sum of X) / (6000 M^7),      second part = (sum of Y) / (3 M^7),      G >= first + second.
def g1_run(ckpt, log, name):
    lines = open(ckpt).read().split('\n')
    head = lines[0]
    m = re.match(r'O1-2 src=([0-9a-f]{16}) fam=(\w) K=(\d+) M=(\d+) N=(\d+) groups=(\d+) second=(\d) damage=(\d) table=([0-9a-f]{16})$', head)
    if not test("%s: head line of the part file" % name, m is not None): return None
    src, fam, K, M, N, NG, second, damage, tab = m.groups(); M = int(M); NG = int(NG)
    test("%s: family M, table of 20 radii, second part on, no damaged copy" % name, fam == 'M' and K == '20' and second == '1' and damage == '0')
    test("%s: the table sum of the head line is that of the table file" % name, tab == TSUM_O1)
    seed = fnv(FNV0, head)
    X = {}; bad = 0; boxes = 0
    for l in lines[1:]:
        if not l.strip(): continue
        w = l.split()
        p = l.find(' sum ')
        if len(w) != 9 or w[0] != 'group' or w[6] != 'sum' or w[8] != 'end' or p < 0 or int(w[7], 16) != fnv(seed, l[:p]):
            bad += 1; continue                       # the program does not use such a line either
        g = int(w[1])
        if g in X: bad += 10**6
        X[g] = (hx(w[2]), hx(w[3])); boxes += int(w[4])
    test("%s: every group once (%d groups), every check sum right, no other line" % (name, NG), sorted(X) == list(range(NG)) and bad == 0)
    s1 = sum((v[0] for v in X.values()), F(0)) / (6000 * M**7)
    s2 = sum((v[1] for v in X.values()), F(0)) / (3 * M**7)
    t = open(log).read()
    test("%s: the log names the source sum of the part file and the sha256 of the table" % name, ('source sum ' + src) in t and sha_in_log(log))
    r = re.findall(r'^O1: G >= ([0-9.]+)\s+\((0x[0-9a-fp.+-]+)\)', t, re.M)
    r1 = re.findall(r'^first part\s+>= [0-9.]+\s+\((0x[0-9a-fp.+-]+)\)', t, re.M)
    r2 = re.findall(r'^second part\s+>= [0-9.]+\s+\((0x[0-9a-fp.+-]+)\)', t, re.M)
    if not test("%s: the log has one result line" % name, len(r) == 1 and len(r1) == 1 and len(r2) == 1 and 'NO BOUND' not in t and 'DAMAGED' not in t): return None
    pg, p1, p2 = hx(r[0][1]), hx(r1[0]), hx(r2[0])
    test("%s: printed first part <= exact sum of the parts, difference below 1e-12" % name, p1 <= s1 and s1 - p1 < TOL)
    test("%s: printed second part <= exact sum of the parts, difference below 1e-12" % name, p2 <= s2 and s2 - p2 < TOL)
    test("%s: printed G <= first part + second part" % name, pg <= p1 + p2 and p1 + p2 - pg < TOL)
    test("%s: the decimal number of the log is not above the hexadecimal one" % name, F(r[0][0]) <= pg)
    bx = re.search(r'gt > 0 somewhere: (\d+);', t)
    test("%s: number of boxes of the log = sum over the part lines (%d)" % (name, boxes), bx is not None and int(bx.group(1)) == boxes)
    print("      %s: box side 1/%d, G >= %s" % (name, M, dec(pg)))
    return M, pg

print("G, program 1")
G1 = {}
c = cfg('G_program1/logs/RUNS.txt')
for key in sorted(k for k in c if k.startswith('run_')):
    ck, lg = c[key].split()
    if not (os.path.exists('G_program1/' + ck) and os.path.exists('G_program1/' + lg)):
        gap("G, program 1, %s: run not finished, files not here" % key); continue
    r = g1_run('G_program1/' + ck, 'G_program1/' + lg, "G program 1 " + key)
    if r: G1[r[0]] = r[1]
if not G1: gap("G, program 1: no finished run")

# ------------------------------------------------------------------ G, program 2
# run_A/progress.txt: one line per unit cell of side 1/20:  tag id i j k depth VALUE boxes left-out volumes
# (no check sum of its own); G >= sum of the VALUES.  The cells and depths must be those of the plan.
def g2_run(d, name):
    plan = [tuple(int(x) for x in l.split()[:4]) for l in open(d + 'plan_A2.txt') if l.strip() and not l.startswith('#')]
    test("%s: no unit cell twice in the plan" % name, len(set(q[:3] for q in plan)) == len(plan))
    t = open(d + 'out.txt').read()
    r = re.findall(r'^RESULT (ovl2-\d+): G >= ([0-9.]+)\s+\((0x[0-9a-fp.+-]+)\)', t, re.M)
    if not test("%s: the output has one RESULT line and no failure" % name, len(r) == 1 and 'FAILED' not in t): return None
    V = {}; bad = 0; tags = set(); boxes = 0
    for l in open(d + 'progress.txt'):
        w = l.split()
        if len(w) != 10: bad += 1; continue
        i = int(w[1]); tags.add(w[0])
        if i in V or not (0 <= i < len(plan)) or tuple(int(x) for x in w[2:6]) != plan[i]: bad += 1; continue
        V[i] = hx(w[6]); boxes += int(w[7])
        if V[i] < 0: bad += 1
    test("%s: every unit cell of the plan once (%d cells), cell and depth as in the plan, one tag" % (name, len(plan)),
         bad == 0 and sorted(V) == list(range(len(plan))) and len(tags) == 1)
    tag = next(iter(tags)) if tags else ''
    test("%s: the tag has the program version of the RESULT line and the table sum of the output" % name,
         tag.startswith(r[0][0] + '/') and ('(FNV-1a ' + tag.split('/T')[-1] + ')') in t)
    test("%s: the output names the sha256 of the table and of the plan" % name,
         sha_in_log(d + 'out.txt') and hashlib.sha256(open(d + 'plan_A2.txt', 'rb').read()).hexdigest() in t)
    s = sum(V.values(), F(0)); pg = hx(r[0][2])
    test("%s: printed G <= exact sum of the parts, difference below 1e-12" % name, pg <= s and s - pg < TOL)
    test("%s: the decimal number is not above the hexadecimal one" % name, F(r[0][1]) <= pg)
    bx = re.search(r'; (\d+) boxes,', t)
    test("%s: number of boxes of the output = sum over the part lines (%d)" % (name, boxes), bx is not None and int(bx.group(1)) == boxes)
    print("      %s: G >= %s" % (name, dec(pg)))
    return pg

print("G, program 2")
G2 = None
if os.path.exists('G_program2/run_A/progress.txt'): G2 = g2_run('G_program2/run_A/', "G program 2")
else: gap("G, program 2: place empty (G_program2)")

# ------------------------------------------------------------------ A and P, program 1
# part file: head line, then "PART j LOWER UPPER mid E sum CHECK end" for the 1700 cells of the distance;
# P <= sum of the UPPER ends.  A has no parts (one closed form).  RESULT lines: A >=, P <=, A - P >=.
def ap1(prog, log, name):
    lines = open(prog).read().split('\n'); head = lines[0]
    m = re.match(r'ap-1 source ([0-9a-f]{16}) table ([0-9a-f]{16}) K (\d+) cells (\d+)$', head)
    if not test("%s: head line of the part file" % name, m is not None): return None
    src, tab, K, NC = m.groups(); NC = int(NC); seed = fnv(FNV0, head)
    lo = {}; up = {}; bad = 0
    for l in lines[1:]:
        if not l.strip(): continue
        w = l.split(); p = l.find(' sum ')
        if len(w) != 9 or w[0] != 'PART' or w[4] != 'mid' or w[6] != 'sum' or w[8] != 'end' or int(w[7], 16) != fnv(seed, l[:p]):
            bad += 1; continue
        j = int(w[1])
        if j in lo: bad += 10**6
        lo[j] = hx(w[2]); up[j] = hx(w[3])
        if lo[j] > up[j]: bad += 1
    test("%s: every cell once (%d cells), every check sum right, lower end <= upper end" % (name, NC), sorted(lo) == list(range(NC)) and bad == 0)
    test("%s: the cells cover (0, 2 max f] with side 1/1000: %d = 2 max f" % (name, NC), NC == 2 * FMAX)
    sup = sum(up.values(), F(0)); slo = sum(lo.values(), F(0))
    t = open(log).read()
    test("%s: the log names the source sum and the table sum of the part file" % name, ('source ' + src) in t and ('table fnv ' + tab) in t)
    def res(pat):
        r = re.findall(r'^RESULT ap-1: ' + pat + r' ([0-9.]+) \((0x[0-9a-fp.+-]+)\)', t, re.M)
        return (F(r[0][0]), hx(r[0][1])) if len(r) == 1 else None
    a, p, d = res(r'A >='), res(r'P <='), res(r'A - P >=')
    if not test("%s: the log has the three RESULT lines once" % name, None not in (a, p, d)): return None
    test("%s: printed P >= exact sum of the upper ends, difference below 1e-12" % name, p[1] >= sup and p[1] - sup < TOL)
    test("%s: printed A - P <= printed A - printed P" % name, d[1] <= a[1] - p[1] and a[1] - p[1] - d[1] < TOL)
    test("%s: decimal numbers on the safe side of the hexadecimal ones" % name, a[0] <= a[1] and p[0] >= p[1] and d[0] <= d[1])
    al = re.search(r'^A \(direct\)\s+in \[[0-9.]+, [0-9.]+\]\s+lower end (0x[0-9a-fp.+-]+)', t, re.M)
    test("%s: A of the RESULT line is the lower end of the line of A" % name, al is not None and hx(al.group(1)) == a[1])
    print("      %s: A >= %s, P <= %s (sum of the lower ends %s), A - P >= %s" % (name, dec(a[1], 12), decup(p[1], 12), dec(slo, 12), dec(d[1], 12)))
    return d[1]

print("A and P, program 1")
AP1 = None
if os.path.exists('AP_program1/run/prog_table_K20_ov.txt'):
    AP1 = ap1('AP_program1/run/prog_table_K20_ov.txt', 'AP_program1/run/log_table_K20_ov.txt', "A, P program 1")
    test("A, P program 1: its list of sums has the sha256 of the table", sha_in_log('AP_program1/run/hashes_table_K20_ov.txt'))
else: gap("A and P, program 1: place empty")

# ------------------------------------------------------------------ A and P, program 2
# logs/paira_5000.prog: one line per cell of the distance:  tag cell UPPER end   (no check sum of its own);
# P <= sum of the UPPER values.  The lower bound of A is printed in decimals only (rounded down by the program).
def ap2(prog, log, name):
    S = {}; bad = 0; tags = set()
    for l in open(prog):
        w = l.split()
        if len(w) != 4 or w[3] != 'end': bad += 1; continue
        j = int(w[1]); tags.add(w[0])
        if j in S: bad += 1; continue
        S[j] = hx(w[2])
        if S[j] < 0: bad += 1
    t = open(log).read()
    r = re.findall(r'^RESULT (paira-\w+): 2 sum pi f >= ([0-9.]+), Pair <= ([0-9.]+), A_lo = ([0-9.]+)\s+\(M (\d+), (\d+) cells', t, re.M)
    if not test("%s: the log has one RESULT line" % name, len(r) == 1): return None
    ver, two, pair, alo, M, NC = r[0]; two, pair, alo, NC = F(two), F(pair), F(alo), int(NC)
    test("%s: every cell once (%d cells), one tag" % (name, NC), bad == 0 and sorted(S) == list(range(NC)) and len(tags) == 1)
    test("%s: the cells cover (0, 2 max f]: %d = 2 max f * M" % (name, NC), NC * 1000 == 2 * FMAX * int(M))
    tag = next(iter(tags)) if tags else ''
    test("%s: the tag has the program version, K = 20, M of the RESULT line, and the table sum of the table file" % name,
         tag == '%s/K20/M%s/T%s' % (ver, M, TSUM_PAIRA))
    s = sum(S.values(), F(0))
    test("%s: printed P >= exact sum of the parts, difference below 1e-11" % name, pair >= s and pair - s < F(1, 10**11))
    test("%s: printed A - P <= printed A - exact sum of the parts, difference below 1e-9" % name, alo <= two - s and two - s - alo < F(1, 10**9))
    print("      %s: A >= %s, P <= %s, A - P >= %s" % (name, dec(two, 12), decup(pair, 12), dec(alo)))
    return alo

print("A and P, program 2")
AP2 = None
if os.path.exists('AP_program2/logs/paira_5000.prog'): AP2 = ap2('AP_program2/logs/paira_5000.prog', 'AP_program2/logs/paira_5000.log', "A, P program 2")
else: gap("A and P, program 2: place empty (AP_program2)")

# ------------------------------------------------------------------ the table and the total
for p in ('table_K20_ov.txt', 'G_program1/table_K20_ov.txt', 'AP_program1/table_K20_ov.txt'):
    if os.path.exists(p): test("table %s has the sha256 of the runs" % p, hashlib.sha256(open(p, 'rb').read()).hexdigest() == TABLE_SHA)

print("total")
if G1 and AP1 is not None:
    for M in sorted(G1):
        print("      program 1 of each term, G at box side 1/%d:  A - P + G >= %s" % (M, dec(AP1 + G1[M])))
if G2 is not None and AP2 is not None:
    print("      program 2 of each term:  A - P + G >= %s" % dec(AP2 + G2))
if G1 and G2 is not None and AP1 is not None and AP2 is not None:
    g = min(max(G1.values()), G2); a = min(AP1, AP2)
    print("      the weaker values: A - P >= %s (programs: %s, %s), G >= %s (programs: %s, %s)" % (dec(a), dec(AP1, 12), dec(AP2), dec(g), dec(max(G1.values())), dec(G2)))
    total = a + g
    print("      SUM OF THE WEAKER VALUES:  A - P + G >= %s + %s = %s" % (dec(a), dec(g), dec(total)))
    STATED = F(open('STATED_BOUND.txt').read().split()[0])
    test("the stated bound %s is not above the sum of the weaker values" % dec(STATED, 4), STATED <= total)
    print("      beta_TSP(3) >= %s" % dec(STATED, 4))
else:
    print("      NO STATED BOUND: a program is missing")
print(("ALL TESTS HOLD" + (" (WITH GAPS)" if gaps else "")) if ok else "A TEST FAILED")
sys.exit(0 if ok else 1)
