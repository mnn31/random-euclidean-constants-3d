#!/usr/bin/env python3
"""Adds the part lines of both programs again, in exact fractions, with code of its own (the sum scripts of the
programs are not used), and compares with the final lines that the programs' own scripts printed.

    base value = 1/4 + sum over the slices of [ W - A + max(0, max over i of (c2(i) B - c3(i) C)) ] + J_lo,
    c2(i) = 2 (2i - 1)/(i (i + 1)),  c3(i) = 6/(i (i + 1)),  i = 2, 3, ...

The slices are (j/128, (j+1)/128], j = 0 .. 63.  Each program has part lines of two runs on different grids.  Every
line is a proved bound of the same integral, so for each slice and each quantity the better line is taken: the
largest W and B, the smallest A and C.  A quantity of a slice is taken from one run only (its lines of that run
must tile the slice).  J_lo is the largest of the J lines of the program.

Whole lines only: every line must have exactly the form that its program prints, from its first sign to its line
end.  A line that is cut, joined with another line or changed in its form is reported and makes the script end
with FAILED.  K_lo is not added here: ksum.py gives it, and final.py adds the two.

usage: python3 readd.py [-v]      (in this folder; -v prints the lines taken slice by slice;
                                   ends with ALL TESTS HOLD or with FAILED)"""
import math, re, sys
from fractions import Fraction as Fr
I_SET = range(2, 9)
NS = 64
VERB = '-v' in sys.argv
ok = True
def check(cond, text):
    global ok
    if VERB and cond: return
    print(('  ok      ' if cond else '  FAILED  ') + text)
    if not cond: ok = False
def down(x, d=10): return '%d.%0*d' % (math.floor(x), d, math.floor((x - math.floor(x))*10**d))
def up(x, d=10): return '%d.%0*d' % (math.floor(x), d, math.ceil((x - math.floor(x))*10**d))

D = r'\d+(?:\.\d+)?(?:e-?\d+)?'; H = r'0x1(?:\.[0-9a-f]+)?p-\d+'
P1 = {'W': re.compile(r'W_lo slice \d+ \d+ \d+ N=\d+ value=(' + D + ') time=' + D + r'\n'),
      'A': re.compile(r'A_hi slice \d+ \d+ \d+ N=\d+ HDEN=\d+ GROW=\d+ boxes=\d+ retries=\d+ value=(' + D + ') time=' + D + r'\n'),
      'B': re.compile(r'B_lo slice \d+ \d+ \d+ HDEN=\d+ GROW=\d+ M=\d+ MX=\d+ cells=\d+ boxes=\d+ retries=\d+ value=(' + D + ') time=' + D + r'\n'),
      'C': re.compile(r'C_hi slice \d+ \d+ \d+ HDEN=\d+ GROW=\d+ M=\d+ MX=\d+ cells=\d+ boxes=\d+ unions=\d+ retries=\d+ value=(' + D + ') time=' + D + r' \(cells ' + D + ', pairs ' + D + r'\)\n')}
P1J = re.compile(r'J_lo N=\d+ SMAX=\d+ TMAX=\d+ boxes=\d+ retries=\d+ value=(' + D + ') time=' + D + r'\n')
P2 = re.compile(r'SLICE (\d+)/(\d+) (\d+)/(\d+) ([WABC]) h \S+ g \S+ N \d+ nsub \d+ nx \d+ nl \d+ rings \d+ boxes \d+ fails (\d+) value (' + D + ') (' + H + r')  \(' + D + ' s, tables ' + D + r' s\)\n')
P2J = re.compile(r'J hs \S+ gs \S+ smax \S+ ht \S+ gt \S+ tmax \S+ nphi \d+ cells \d+ fails (\d+)  J_lo (' + D + ') (' + H + r')  \(' + D + r' s\)\n')
P2DONE = re.compile(r'DONE \d\d:\d\d:\d\dZ\n')
def load1(fn):
    """program 1: decimals with 17 digits, printed while the rounding mode is downward.  The decimal is never above
    the double, and the double read back is the printed double or the one before it.  Lower bounds: taken as read.
    Upper bounds (A, C): one double up."""
    rows = dict(W={}, A={}, B={}, C={}); dup = 0
    for l in open(fn, newline=''):
        w = l.split(); m = P1[l[0]].fullmatch(l) if l[:1] in P1 else None
        if not m:
            check(False, '%s: a line that is no whole part line: %s' % (fn, l.strip()[:60])); continue
        t = w[0][0]; a, b, d = int(w[2]), int(w[3]), int(w[4])
        if not (0 <= a < b <= d): check(False, '%s: a slice that is empty or outside (0, 1]' % fn); continue
        key = (Fr(a, d), Fr(b, d))
        v = float(m.group(1))
        if not (v == v and 0 <= v < 1) or (t in 'AC' and not v > 0): check(False, '%s: value out of range' % fn); continue
        if t in 'AC': v = math.nextafter(v, math.inf)
        if key in rows[t]: dup += 1
        rows[t][key] = (Fr(v), ' '.join(x for x in w if x.split('=')[0] in ('N', 'HDEN')))
    check(dup == 0, '%s: no term and slice twice (%d lines)' % (fn, sum(len(rows[t]) for t in rows)))
    return rows
def load2(fn):
    """program 2: hexadecimal values, exact"""
    rows = dict(W={}, A={}, B={}, C={}); dup = 0; fails = 0
    for l in open(fn, newline=''):
        w = l.split()
        if P2DONE.fullmatch(l): continue
        m = P2.fullmatch(l)
        if not m:
            check(False, '%s: a line that is no whole part line: %s' % (fn, l.strip()[:60])); continue
        key = (Fr(w[1]), Fr(w[2])); t = w[3]; v = float.fromhex(w[w.index('value') + 2]); fails += int(w[w.index('fails') + 1])
        if not (0 <= key[0] < key[1] <= 1): check(False, '%s: a slice that is empty or outside (0, 1]' % fn); continue
        if not (v == v and 0 <= v < 1) or (t in 'AC' and not v > 0): check(False, '%s: value out of range' % fn); continue
        if abs(float(w[w.index('value') + 1]) - v) > 1e-11*v: check(False, '%s: decimal and hexadecimal value differ' % fn)
        if key in rows[t]: dup += 1
        rows[t][key] = (Fr(v), ' '.join(w[4:16]) if t != 'W' else 'nx ' + w[w.index('nx') + 1])
    check(dup == 0, '%s: no term and slice twice (%d lines)' % (fn, sum(len(rows[t]) for t in rows)))
    check(fails == 0, '%s: no fail flag' % fn)
    return rows

def total(files, J, name):
    """files: [(file name, rows)].  Returns the total, or None if a slice has no complete set of lines."""
    tot = Fr(1, 4) + J; sums = dict(W=Fr(0), A=Fr(0), B=Fr(0), C=Fr(0)); picks = {}; used = {}
    for j in range(NS):
        lo, hi = Fr(j, 2*NS), Fr(j + 1, 2*NS); best = {}
        for t in 'WABC':
            for fn, rows in files:
                its = sorted(k for k in rows[t] if lo <= k[0] and k[1] <= hi); p = lo; s = Fr(0)
                for k in its:                               # the lines of this run inside the slice must tile it
                    if k[0] != p: break
                    p = k[1]; s += rows[t][k][0]
                if p != hi or not its: continue
                if t not in best or (s > best[t][0] if t in 'WB' else s < best[t][0]):
                    best[t] = (s, fn, '; '.join(sorted(set(rows[t][k][1] for k in its))) + (' (%d lines)' % len(its) if len(its) > 1 else ''))
        if len(best) < 4: check(False, '%s: the slice (%s, %s] has no complete set of lines' % (name, lo, hi)); return None
        bc = Fr(0); bi = 0
        for i in I_SET:
            v = Fr(2*(2*i - 1), i*(i + 1))*best['B'][0] - Fr(6, i*(i + 1))*best['C'][0]
            if v > bc: bc, bi = v, i
        picks[bi] = picks.get(bi, 0) + 1; tot += best['W'][0] - best['A'][0] + bc
        for t in 'WABC': sums[t] += best[t][0]; used[(t, best[t][1])] = used.get((t, best[t][1]), 0) + 1
        if VERB:
            print('%s (%d/128, %d/128]  i = %d  term %s' % (name, j, j + 1, bi, down(best['W'][0] - best['A'][0] + bc, 12)))
            for t in 'WABC': print('    %s %s %s   %s [%s]' % (t, '>=' if t in 'WB' else '<=', down(best[t][0], 14) if t in 'WB' else up(best[t][0], 14), best[t][1], best[t][2]))
    check(True, '%s: all %d slices of (0, 1/2] have their four quantities' % (name, NS))
    print('          %s: W >= %s  A <= %s  B >= %s  C <= %s  J >= %s  chosen i (0: none): %s' % (name, down(sums['W']), up(sums['A']), down(sums['B']), up(sums['C']), down(J), dict(sorted(picks.items()))))
    for t in 'ABC': print('          %s: %s taken from: %s' % (name, t, ', '.join('%s on %d slices' % (f, n) for (tt, f), n in sorted(used.items()) if tt == t)))
    return tot

# ---- program 1
F1 = ['cert1/run/medium.txt', 'cert1/run/full.txt']
jl = [P1J.fullmatch(l) for l in open('cert1/run/J.txt', newline='')]
check(len(jl) == 1 and jl[0] is not None, 'program 1: one whole J line')
J1 = Fr(float(jl[0].group(1))) if len(jl) == 1 and jl[0] else Fr(0)
check(0 <= J1 < Fr(1, 1000), 'program 1: J_lo in its range (below 0.001; the float value of J is 0.00084)')
if not J1 < Fr(1, 1000): J1 = Fr(0)
T1 = total([(f, load1(f)) for f in F1], J1, 'program 1')
# ---- program 2
F2 = ['cert2/run_coarse/out.txt', 'cert2/run_full/out.txt']; J2 = Fr(0); nj = 0
for f in ('cert2/run_coarse/J.txt', 'cert2/run_full/J.txt'):
    for l in open(f, newline=''):
        m = P2J.fullmatch(l)
        if not m: check(False, '%s: a line that is no whole J line: %s' % (f, l.strip()[:60])); continue
        x = float.fromhex(m.group(3)); good = int(m.group(1)) == 0 and abs(float(m.group(2)) - x) <= 1e-10 and 0 <= x < 1e-3
        nj += 1; check(good, '%s: no fail flag, the decimal copy agrees, J_lo in its range (below 0.001)' % f)
        if good: J2 = max(J2, Fr(x))
check(nj == 2, 'program 2: two J lines')
T2 = total([(f, load2(f)) for f in F2], J2, 'program 2')
# ---- the final lines
if T1 is not None and T2 is not None:
    print('program 1: beta >= %s      program 2: beta >= %s' % (down(T1), down(T2)))
    s1 = re.search(r'lower bound of beta: (\S+)', open('cert1/run/sum.txt').read())
    s2 = re.search(r'LOWER BOUND\s+beta >= (\S+)', open('cert2/sum.txt').read())
    check(s1 is not None and s1.group(1) == down(T1), "program 1: the same final line as its own script (%s)" % (s1.group(1) if s1 else 'none'))
    check(s2 is not None and s2.group(1) == down(T2), "program 2: the same final line as its own script (%s)" % (s2.group(1) if s2 else 'none'))
else: ok = False
print('ALL TESTS HOLD' if ok else 'FAILED')
sys.exit(0 if ok else 1)
