#!/usr/bin/env python3
"""sumord.py FILE [FILE ...] [-v] [-t PLAN_ORD.txt]: the proved gain G_ord from the lines of cord.c (exact rational arithmetic).

A line is:  B step i l k eta r j p  s0 s1 f0 f1 t0 t1  I3a I3b I3c I3d I0  o1= sizes= j0= cells= time= end=CHECKSUM
  (the eleven numbers after p are hex doubles; the end mark holds the FNV-1a sum, 32 bits, of the text before it)
  the box b = [s0, s1] x [f0, f1] x [t0, t1] of (sigma, phi, tau); I3a .. I3d four lower bounds of the integral over b of sigma Phi^
  (SPEC_ORD 2.2), I0 an upper bound of the integral over b of sigma F0(|E0|):
    a: bound (iii) alone, Lemma V with K = 4 (the simple form of the SPEC);
    b: with the option O1 (the larger of (ii) and (iii) on every part), K = 4;
    c: as b with K = 128 (option O4);
    d: as b with the geometric chord between the sizes (ln Q is convex in v), 256 parts (option O5 of the SPEC, the form with the left value).
  G_ord >= (3/(2 pi)) * sum over pairwise disjoint boxes inside the domain of max(0, I3 - I0), for each of the four columns.
The boxes of one coarse box (i, l, k) at one width eta are taken together; per coarse box the width with the largest sum counts
(for each column on its own). Checked here, exactly: every box lies in the domain (sigma >= 1, tau >= 0, cos(f0) <= 1/(2 s1), f1 <= pi)
and in its coarse box; the three thirds of the angles of one i are separated; the boxes of one coarse box at one width are pairwise
disjoint; no box is counted twice. pi is replaced by rational bounds on the safe side.
Every line that is not a comment (#) must be a complete line of the run, field by field and with its line end; a line that was cut,
joined with the next one or changed stops the sum with an error (test_sumord.py).
With -t: the gain per coarse box at the width 0.045 next to the float estimate of the lines T of the plan."""
import sys, re
from fractions import Fraction as Fr
PI_LO = Fr(float.fromhex('0x1.921fb54442d18p+1')); PI_HI = Fr(float.fromhex('0x1.921fb54442d19p+1'))      # two neighbouring doubles, PI_LO < pi < PI_HI
assert Fr(314159265358979323, 10**17) > PI_LO and Fr(314159265358979324, 10**17) < PI_HI
SG = [1, 1.05, 1.1, 1.2, 1.3, 1.45, 1.6, 1.8, 2, 2.4, 3, 4, 5, 6.5, 9, 12]; TG = [0, 0.02, 0.05, 0.1, 0.16, 0.25, 0.38, 0.55, 0.75, 1, 1.4, 2, 2.8, 4, 6]
HEX = r'-?0x[01](?:\.[0-9a-f]+)?p[+-][0-9]+'
# a complete line, exactly as cord.c prints it: 9 fields, 11 hex doubles, 5 fields, the end mark, the line end. Anything else that is not a comment is refused.
LINE = re.compile(r'B [0-9]+ [0-9]+ [0-9]+ [012] [0-9]+\.[0-9]+(?:e-[0-9]+)? [0-9]+ [0-9]+ [0-9]+(?: ' + HEX + r'){11} o1=[01] sizes=[0-9]+ j0=-?[0-9]+ cells=[0-9]+ time=[0-9]+\.[0-9][0-9] end=[0-9a-f]{8}\n\Z')
def fnv32(t):
    """FNV-1a, 32 bits: the check sum in the end mark ' end=xxxxxxxx' of a line, over the text before the mark"""
    h = 2166136261
    for c in t: h = ((h ^ c) * 16777619) & 0xffffffff
    return h
def cos_up(x):
    """an upper bound of cos x for a rational 0 <= x <= 4 (alternating series, 30 terms, plus the next term)"""
    s = Fr(0); t = Fr(1); x2 = x * x
    for n in range(30):
        s += t if n % 2 == 0 else -t
        t = t * x2 / ((2 * n + 1) * (2 * n + 2))
    return s + t
def main():
    args = sys.argv[1:]; plan = None
    if '-t' in args: plan = args[args.index('-t') + 1]; del args[args.index('-t'):args.index('-t') + 2]
    files = [a for a in args if not a.startswith('-')]; verbose = '-v' in args
    sets = {}; nlines = 0
    for fn in files:
        for ln, line in enumerate(open(fn, newline=''), 1):
            if line.startswith('#') or line.strip() == '': continue
            if not LINE.match(line): sys.exit('refused, not a complete line of the run (cut, joined or changed): %s line %d: %r' % (fn, ln, line[:120]))
            if int(line[-9:-1], 16) != fnv32(line[:-14].encode()): sys.exit('refused, the check sum of the end mark is wrong: %s line %d: %r' % (fn, ln, line[:120]))
            p = line.split()
            i, l, k = int(p[2]), int(p[3]), int(p[4]); eta = p[5]; r, j, q = int(p[6]), int(p[7]), int(p[8])
            v = [float.fromhex(x) for x in p[9:20]]
            for x in v:
                if x != x or abs(x) == float('inf'): sys.exit('not a number in: ' + line)
            sets.setdefault((i, l, k), {}).setdefault(eta, {}).setdefault((r, j, q), []).append(v); nlines += 1
    best = [dict() for c in range(4)]; b1 = {}; per045 = {}
    for key in sorted(sets):
        i, l, k = key
        if not (0 <= i < len(SG) - 1 and 0 <= l < len(TG) - 1 and 0 <= k <= 2): sys.exit('no such coarse box %s' % (key,))
        for eta, boxes in sets[key].items():
            tot = [Fr(0)] * 4; rows = {}
            for kk, vs in boxes.items():
                v0 = vs[0]
                for v in vs[1:]:
                    if v[:6] != v0[:6]: sys.exit('two different boxes with one index: %s %s %s' % (key, eta, kk))
                s0, s1, f0, f1, t0, t1 = [Fr(x) for x in v0[:6]]
                if not (s0 < s1 and f0 < f1 and t0 < t1): sys.exit('empty box %s %s %s' % (key, eta, kk))
                if not (s0 >= 1 and t0 >= 0 and f1 <= PI_LO and f0 >= 0): sys.exit('box outside the domain %s %s %s' % (key, eta, kk))
                if not (2 * s1 * cos_up(f0) <= 1): sys.exit('box below arccos(1/(2 sigma)) %s %s %s' % (key, eta, kk))
                if not (Fr(SG[i]) <= s0 and s1 <= Fr(SG[i + 1]) and Fr(TG[l]) <= t0 and t1 <= Fr(TG[l + 1])): sys.exit('box outside its coarse box %s %s %s' % (key, eta, kk))
                for c in range(4):
                    g = max(Fr(v[6 + c]) - Fr(v[10]) for v in vs)
                    if g > 0: tot[c] = tot[c] + g
                rows.setdefault((s0, s1), {}).setdefault((t0, t1), []).append((f0, f1))
                b1.setdefault((i, k), [None, None]); m = b1[(i, k)]
                m[0] = f0 if m[0] is None else min(m[0], f0); m[1] = f1 if m[1] is None else max(m[1], f1)
            sr = sorted(rows)
            for a, b in zip(sr, sr[1:]):
                if a[1] > b[0]: sys.exit('rows of sigma overlap in %s %s' % (key, eta))
            for srow in sr:
                tr = sorted(rows[srow])
                for a, b in zip(tr, tr[1:]):
                    if a[1] > b[0]: sys.exit('rows of tau overlap in %s %s' % (key, eta))
                for trow in tr:
                    fr = sorted(rows[srow][trow])
                    for a, b in zip(fr, fr[1:]):
                        if a[1] > b[0]: sys.exit('boxes of phi overlap in %s %s' % (key, eta))
            for c in range(4):
                if key not in best[c] or tot[c] > best[c][key][0]: best[c][key] = (tot[c], eta, len(boxes))
            if abs(float(eta) - 0.045) < 1e-9: per045[key] = [float(t * 3 / (2 * PI_HI)) for t in tot]
    for i in range(len(SG) - 1):                # the thirds of one i do not overlap, at any width
        for k, k2 in ((0, 1), (1, 2), (0, 2)):
            if (i, k) in b1 and (i, k2) in b1 and b1[(i, k)][1] > b1[(i, k2)][0]: sys.exit('thirds %d and %d of i = %d overlap' % (k, k2, i))
    print('lines read: %d; coarse boxes with lines: %d (363 near, 267 far)' % (nlines, len(sets)))
    names = ['a: (iii) alone, K = 4 (the simple form)', 'b: with O1, K = 4', 'c: with O1, K = 128', 'd: with O1, geometric chord (O5)']
    for c in range(4):
        total = Fr(0); byeta = {}; near = Fr(0)
        for key in sorted(best[c]):
            tot, eta, n = best[c][key]; total += tot; e = '%.4g' % float(eta); byeta.setdefault(e, [0, Fr(0)]); byeta[e][0] += 1; byeta[e][1] += tot
            if key[0] < 11 and key[1] < 11: near += tot
            if verbose and c == 0: print('coarse box %d %d %d: width %s, %d boxes, part %.6e' % (key[0], key[1], key[2], e, n, float(tot * 3 / (2 * PI_HI))))
        G = total * 3 / (2 * PI_HI)            # <= (3/(2 pi)) total
        d = G.numerator * 10**12 // G.denominator
        print('column %s: proved G_ord >= 0.%012d   (near boxes %.6f, far boxes %.6f; by width: %s)' % (names[c], d, float(near * 3 / (2 * PI_HI)), float((total - near) * 3 / (2 * PI_HI)),
              ', '.join('%s: %d boxes %.6f' % (e, byeta[e][0], float(byeta[e][1] * 3 / (2 * PI_HI))) for e in sorted(byeta))))
    if plan:
        T = {}
        for line in open(plan):
            if line.startswith('T '):
                p = line.split('|'); T[tuple(int(x) for x in p[0].split()[1:4])] = (float(p[3]), float(p[4]), float(p[5]), float(p[6]), float(p[7].split()[2]))
        sa = se = sf = sb = 0.0; n = 0; worst = []
        for key, g in sorted(per045.items()):
            if key not in T: continue
            old, iii, dif, w2, est = T[key]; n += 1; sa += g[0]; se += est; sf += dif; sb += g[2]; worst.append((g[0] - est, key, g[0], est, dif))
        worst.sort()
        print('lines T of the plan, width 0.045, %d coarse boxes with all lines read: float (iii) - old %.6f; estimated certified gain %.6f; certified here: column a %.6f, column c %.6f' % (n, sf, se, sa, sb))
        for w in worst[:5]: print('  furthest below the estimate: box %s certified %.3e, estimated %.3e, float %.3e' % (w[1], w[2], w[3], w[4]))
        for w in worst[-3:]: print('  furthest above the estimate: box %s certified %.3e, estimated %.3e, float %.3e' % (w[1], w[2], w[3], w[4]))
main()
