#!/usr/bin/env python3
"""Exact sum of the run files of ord2:  (3/(2 pi)) * sum over the boxes of max(0, I3 - I0), rounded down.

usage: ordsum.py [--best] [--partial] [--whole] FILE...
Every FILE is the output of `ord2 run` for one rectangle of (sigma, tau). I3 and I0 are read as the exact binary
fractions that the program printed (hex floats) and are summed as fractions.

Every line must be whole: a fixed number of fields, the key words in their places, every number of the right shape,
and (files of form 5) the end mark, the FNV-1a sum of the text before it. Any other line stops the script.
The ends of the boxes in sigma and tau must be the ends of the grid that the head line fixes (the grid is found again
here, with the program's rounding downwards done in exact fractions). The parts of phi of a row must follow one
another without a gap, end at the program's lower bound of pi, and start at or just above arccos(1/(2 sigma_1)).
No box may come twice; the rectangles of different files must have disjoint interiors.
--best: of several files for the same rectangle the one with the largest sum counts.
--whole: only files of whole rectangles count (no box missing, none refused); the others are named and left out.
--partial: a file whose last line has no line end (a run in work) is read up to its last whole line.
What the numbers prove is said in ORD2.md, not here."""
import sys, math, re
from fractions import Fraction as F
PI_UP = F(math.nextafter(math.pi, 4.0))          # 3.1415926535897936 > pi
PI_LO = F(math.pi)                               # the double below pi, the program's upper end of phi
HEX = re.compile(r'^0x[01](\.[0-9a-f]+)?p[+-]\d+$'); INT = re.compile(r'^-?\d+$'); DEC = re.compile(r'^\d+\.\d+(e[+-]\d+)?$')
def hx(s):
    if not HEX.match(s): raise ValueError('not a hex float: ' + s[:30])
    return F(float.fromhex(s))
def dn(x):
    """the largest double <= the fraction x (the program rounds downwards)"""
    f = float(x)
    if F(f) > x: f = math.nextafter(f, -math.inf)
    return F(f)
def fnv(b):
    h = 2166136261
    for c in b: h = ((h ^ c) * 16777619) & 0xffffffff
    return h
def grid(sa, sb, ta, tb, eta):
    hs = dn(eta * dn(sa + 2 * ta)); e9 = F(1e-9)
    ns = max(1, math.ceil(dn(dn(dn(sb - sa) / hs) - e9))); nt = max(1, math.ceil(dn(dn(dn(tb - ta) / (hs / 2)) - e9)))
    def end(a, b, i, n): return a if i <= 0 else b if i >= n else dn(a + dn(dn(b - a) * dn(F(i, n))))
    return ns, nt, [end(sa, sb, i, ns) for i in range(ns + 1)], [end(ta, tb, i, nt) for i in range(nt + 1)]
def read(path):
    with open(path, 'rb') as f: raw = f.read()
    if not raw.endswith(b'\n'):
        if not PARTIAL: sys.exit(f'{path}: the last line is not whole')
        raw = raw[:raw.rfind(b'\n') + 1]             # a file in work: the piece after the last line end is not read at all
    if PARTIAL and not raw: return None              # a file in work without a whole line: nothing is read
    lines = raw[:-1].split(b'\n'); h = lines[0].decode('ascii').split()
    if h[:3] != ['ORD2', 'run', 'form'] or h[3] not in ('4', '5') or h[4] != 'sigma' or h[7] != 'tau' or h[10] != 'eta': sys.exit(f'{path}: no head line')
    marked = h[3] == '5'
    sa, sb, ta, tb, eta = (hx(h[k]) for k in (5, 6, 8, 9, 11)); rect = (sa, sb, ta, tb)
    ns, nt, SE, TE = grid(sa, sb, ta, tb, eta)
    seen = {}; refused = 0
    for no, bl in enumerate(lines[1:], 2):
        try:
            if marked:
                if len(bl) < 12 or bl[-10:-8] != b' #' or not re.match(rb'^[0-9a-f]{8}$', bl[-8:]): raise ValueError('no end mark')
                if int(bl[-8:], 16) != fnv(bl[:-10]): raise ValueError('wrong end mark')
                bl = bl[:-10]
            w = bl.decode('ascii').split()
            if w[0] == 'X':
                if len(w) != 6 or w[4] != 'refused' or not all(INT.match(x) for x in w[1:4] + w[5:6]): raise ValueError('bad X line')
                refused += 1; continue
            if len(w) != 26 or w[0] != 'B' or (w[12], w[15], w[18], w[20], w[22], w[24]) != ('j', 'cells', 't', 'A', 'I3', 'I0'): raise ValueError('fields')
            if not all(INT.match(w[k]) for k in (1, 2, 3, 13, 14, 16, 17)) or not all(DEC.match(w[k]) for k in (19, 21, 23, 25)): raise ValueError('numbers')
            i_s, i_p, i_t = (int(x) for x in w[1:4]); b = tuple(hx(x) for x in w[4:12])     # s0 s1 p0 p1 t0 t1 I3 I0
            if not (0 <= i_s < ns and 0 <= i_t < nt and i_p >= 0): raise ValueError('index')
            if (b[0], b[1]) != (SE[i_s], SE[i_s + 1]) or (b[4], b[5]) != (TE[i_t], TE[i_t + 1]): raise ValueError('ends not on the grid')
            if not (0 < b[2] < b[3] <= PI_LO and b[6] >= 0 and b[7] >= 0): raise ValueError('values')
            if (i_s, i_p, i_t) in seen: raise ValueError('box twice')
            seen[(i_s, i_p, i_t)] = b
        except (ValueError, IndexError, UnicodeDecodeError) as e: sys.exit(f'{path}: line {no}: {e}')
    missing = 0
    for i_s in range(ns):
        thr = math.acos(1 / (2 * float(SE[i_s + 1]))); first = None; npp = None
        for i_t in range(nt):
            ps = sorted((k[1], seen[k][2:4]) for k in seen if k[0] == i_s and k[2] == i_t)
            if not ps: missing += 1; continue
            byi = dict(ps); top = max(byi)
            for a in byi:
                if a + 1 in byi and byi[a][1] != byi[a + 1][0]: sys.exit(f'{path}: row {i_s} {i_t}: parts of phi do not follow one another')
            if 0 in byi:
                if first is None: first = byi[0][0]
                if byi[0][0] != first or not (thr - 1e-12 <= float(first) <= thr + 1e-9): sys.exit(f'{path}: row {i_s} {i_t}: first end of phi')
            if byi[top][1] == PI_LO:
                if npp is None: npp = top + 1
                if npp != top + 1: sys.exit(f'{path}: row {i_s}: number of parts of phi')
            elif any(byi[a][1] == PI_LO for a in byi): sys.exit(f'{path}: row {i_s} {i_t}: a part beyond the last')
        if npp is None and any(k[0] == i_s for k in seen): missing += 1          # the last part of phi is not there
        if npp is not None:
            for i_t in range(nt): missing += npp - sum(1 for k in seen if k[0] == i_s and k[2] == i_t) if any(k[0] == i_s and k[2] == i_t for k in seen) else 0
            if any(k[0] == i_s and k[1] >= npp for k in seen): sys.exit(f'{path}: row {i_s}: a part beyond the last')
    tot = sum((max(F(0), b[6] - b[7]) for b in seen.values()), F(0))
    return rect, tot, len(seen), refused, missing
PARTIAL = False; WHOLE = False
def main():
    global PARTIAL, WHOLE
    args = sys.argv[1:]; best = '--best' in args; PARTIAL = '--partial' in args; WHOLE = '--whole' in args; files = [a for a in args if a not in ('--best', '--partial', '--whole')]
    if not files: sys.exit(__doc__)
    got = {}
    for p in files:
        r = read(p)
        if r is None: print(f'{p}: no whole line yet, left out'); continue
        rect, tot, n, ref, mis = r
        if WHOLE and (mis or ref): print(f'{p}: not whole ({mis} rows or boxes missing, {ref} refused), left out'); continue
        if rect in got:
            if not best: sys.exit(f'{p}: the rectangle of {got[rect][3]} again (use --best)')
            if tot <= got[rect][0]: continue
        got[rect] = (tot, n, ref, p, mis)
    rs = sorted(got)
    for a in rs:
        for b in rs:
            if a < b and a[0] < b[1] and b[0] < a[1] and a[2] < b[3] and b[2] < a[3]: sys.exit(f'rectangles overlap: {got[a][3]} and {got[b][3]}')
    total = sum((v[0] for v in got.values()), F(0)); c = F(3) / (2 * PI_UP)
    for r in rs:
        v = got[r]; print(f'{v[3]}: sigma {float(r[0]):.6g} {float(r[1]):.6g} tau {float(r[2]):.6g} {float(r[3]):.6g}  boxes {v[1]} refused {v[2]} missing {v[4]}  {float(v[0]*c):.10f}')
    g = total * c; lo = math.floor(g * 10**10) / 10**10
    print(f'rectangles {len(rs)}, boxes {sum(v[1] for v in got.values())}, refused lines {sum(v[2] for v in got.values())}, rows or boxes missing {sum(v[4] for v in got.values())}')
    print(f'G_ord >= (3/(2 pi)) * sum >= {lo:.10f}   (exact sum of the printed numbers, rounded down)')
main()
