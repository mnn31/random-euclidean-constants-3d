#!/usr/bin/env python3
"""ksum.py: K_lo from the output lines of the two programs for the ordered term, by exact addition.

Written separately from the sum scripts of the two programs (ord1/sumord.py, ord2/ordsum.py), from the form
of the lines and from Lemma 9A.1 of PROOF.md alone. Computer-assisted, not peer reviewed.

usage: python3 ksum.py FILE...          (files of program 1 and of program 2, in any order)

What a line is.
  Program 1:  B step i l k eta r j p  s0 s1 f0 f1 t0 t1  a b c d old  o1=. sizes=. j0=. cells=. time=. end=XXXXXXXX
     the box [s0, s1] x [f0, f1] x [t0, t1] of (sigma, phi, tau); a, b, c, d are four lower bounds of the same
     integral I3 over the box, old is the upper bound old_b; XXXXXXXX is the FNV-1a sum (32 bits) of the text
     before " end=". The coarse box is (i, l, k), eta is the width it was cut with.
  Program 2:  a head line  ORD2 run form F sigma A B tau C D eta E ...  (the rectangle [A, B] x [C, D] of
     (sigma, tau) and the width E), then lines
     B is ip it  s0 s1 f0 f1 t0 t1  I3 old  j . . cells . . t .  A . I3 . I0 .      (form 5: then " #XXXXXXXX")
     X is ip it refused n                                                           (a box that counts 0)
  All ends and bounds are hexadecimal doubles, so they are exact binary fractions.

What is checked, from the lines alone.
  1. Whole records only: every line must have exactly the form above, with its line end, and the right check
     sum where the form has one. Lines that begin with # are comments. Any other line stops the script.
  2. A box of program 2 lies in the rectangle of its head line, and the head line has the settings of the runs
     (qd 0, dold 3, K 4, the window, the lens numbers, O5 256); a file with other settings stops the script.
  3. One result per region. A region is a coarse box of program 1 or a rectangle of program 2. If a region
     was computed at several widths, the result with the largest sum is taken, the others are left out.
     Two lines for the same box in one result: the larger value is taken.
  4. Every box that is counted lies in the domain of Lemma 9A.1: sigma_0 >= 1, tau_0 >= 0,
     phi_1 <= pi and phi_0 >= arccos(1/(2 sigma_1)), that is cos(phi_0) <= 1/(2 sigma_1). The cosine is
     enclosed by its series in exact fractions. A box that is not surely inside is reported; with the
     option --strict-domain it stops the script, without it such a box is left out of the sum.
  5. The boxes that are counted have pairwise disjoint interiors (every pair that could meet is compared with
     exact numbers). An overlap stops the script.
  K_lo = (3/(2 pi)) * sum over the counted boxes of max(0, I3 - old), with pi from above, rounded down."""
import sys, re
from fractions import Fraction

HEX = r'-?0x[01](?:\.[0-9a-f]+)?p[+-][0-9]+'
P1 = re.compile(r'^B (\d+) (\d+) (\d+) (\d+) ([0-9.]+) (\d+) (\d+) (\d+)' + (' (' + HEX + ')') * 11 +
                r' o1=([01]) sizes=(\d+) j0=(-?\d+) cells=(\d+) time=([0-9.]+) end=([0-9a-f]{8})\n$')
P2H = re.compile(r'^ORD2 run form ([45]) sigma (' + HEX + ') (' + HEX + ') tau (' + HEX + ') (' + HEX + ') eta (' + HEX + r')((?: \S+)*)\n$')
P2B = re.compile(r'^B (\d+) (\d+) (\d+) ' + (' (' + HEX + ')') * 6 + '  (' + HEX + ') (' + HEX + ')' +
                 r'  j (-?\d+) (\d+) cells (\d+) (\d+) t ([0-9.]+)  A ([0-9.]+) I3 ([0-9.e+-]+) I0 ([0-9.e+-]+)( #[0-9a-f]{8})?\n$')
P2X = re.compile(r'^X (\d+) (\d+) (\d+) refused (-?\d+)( #[0-9a-f]{8})?\n$')
# the settings of the runs of program 2 (section 10). Other settings are for tests; the option O5 with a number of
# parts that is not a power of two gives no bound at all.
SETTINGS = ' qd 0 dold 3 K 4 win 0x1.999999999999ap-5 0x1p+4 lens 0x1.8p-1 0x1.999999999999ap-5 O5 256'
PI_LOW = Fraction(314159265358979323846, 10 ** 20)      # below pi = 3.14159265358979323846264...
PI_UP = Fraction(314159265358979323847, 10 ** 20)       # above pi


def fnv(text):
    h = 2166136261
    for c in text.encode():
        h = ((h ^ c) * 16777619) & 0xffffffff
    return h


def stop(msg):
    sys.exit('ksum.py: STOP: ' + msg)


def cos_bounds(x):
    """lower and upper bound of cos(x) for a fraction 0 <= x <= 4, by the alternating series"""
    x2 = x * x; term = Fraction(1); s = Fraction(1); n = 0; lo = None; up = None
    while True:
        n += 1; term = term * x2 / ((2 * n - 1) * (2 * n)); s += term if n % 2 == 0 else -term
        if x2 < (2 * n + 1) * (2 * n + 2):               # from here on the terms fall: partial sums enclose
            if n % 2 == 0: up = s
            else: lo = s
            if lo is not None and up is not None and up - lo < Fraction(1, 10 ** 40): return lo, up


class Box:
    __slots__ = ('e', 'val', 'old', 'cols', 'src')


def read(path, groups, counts):
    """groups: (program, region) -> {result key: {box ends: Box}}"""
    data = open(path, newline='').read()
    lines = data.split('\n')
    if lines and lines[-1] == '': lines.pop()
    elif lines: stop('%s: the last line has no line end' % path)
    head = None; prog = None
    for no, ln in enumerate(lines, 1):
        ln += '\n'; where = '%s line %d' % (path, no)
        if ln.startswith('#'): continue
        m = P2H.match(ln)
        if m:
            if prog == 1: stop(where + ': a head line of program 2 in a file of program 1')
            prog = 2; A, B_, C, D, E = (float.fromhex(v) for v in m.groups()[1:6])
            if not (A < B_ and C < D and E > 0): stop(where + ': head line with an empty rectangle')
            if m.group(7) != SETTINGS: stop(where + ': the settings of the head line are not those of the runs (%s)' % SETTINGS.strip())
            head = (int(m.group(1)), A, B_, C, D, E, m.group(7)); continue
        m = P1.match(ln)
        if m and prog != 2:
            prog = 1; g = m.groups()
            if fnv(ln[:ln.rindex(' end=')]) != int(g[24], 16): stop(where + ': wrong check sum')
            e = tuple(float.fromhex(v) for v in g[8:14]); cols = [float.fromhex(v) for v in g[14:18]]; old = float.fromhex(g[18])
            region = (1, int(g[1]), int(g[2]), int(g[3])); res = (g[4],)
        else:
            if prog != 2 or head is None: stop(where + ': not a whole record')
            mx = P2X.match(ln); m = P2B.match(ln)
            if not (m or mx): stop(where + ': not a whole record')
            mark = (mx or m).groups()[-1]
            if head[0] == 5:
                if mark is None: stop(where + ': no end mark in a file of form 5')
                if fnv(ln[:ln.rindex(' #')]) != int(mark[2:], 16): stop(where + ': wrong check sum')
            elif mark is not None: stop(where + ': an end mark in a file of form 4')
            if mx: counts['refused'] += 1; continue
            g = m.groups(); e = tuple(float.fromhex(v) for v in g[3:9]); i3 = float.fromhex(g[9]); old = float.fromhex(g[10]); cols = [i3]
            for dec, hx in ((g[17], i3), (g[18], old)):          # the decimal copies at the end of the line
                if abs(float(dec) - hx) > 2e-6 * abs(hx) + 1e-300: stop(where + ': decimal copy differs from the bound')
            if not (head[1] <= e[0] and e[1] <= head[2] and head[3] <= e[4] and e[5] <= head[4]): stop(where + ': box outside the rectangle of its head line')
            region = (2, head[1], head[2], head[3], head[4]); res = (head[5], head[0], head[6])
        if not (e[0] < e[1] and e[2] < e[3] and e[4] < e[5]): stop(where + ': empty box')
        if not all(c == c and 0 <= c < 1.0 for c in cols) or not 0 < old < 1.0: stop(where + ': a bound that is not a number, negative or not below 1, or an old term that is not positive')
        b = Box(); b.e = e; b.old = old; b.cols = cols; b.src = where
        d = groups.setdefault((prog, region), {}).setdefault(res, {})
        if e in d:
            counts['twice'] += 1
            if max(d[e].cols) - d[e].old >= max(cols) - old: continue
        d[e] = b
        counts['lines%d' % prog] += 1


def value(b, col=None):
    """max(0, I3 - old) as an exact fraction; col: one of the four numbers of program 1, None: the largest"""
    i3 = max(b.cols) if col is None else b.cols[col]
    return max(Fraction(0), Fraction(i3) - Fraction(b.old))


def in_domain(b):
    s0, s1, f0, f1, t0, t1 = b.e
    if not (s0 >= 1.0 and t0 >= 0.0): return False               # exact: comparisons of doubles
    if Fraction(f1) > PI_LOW: return False                       # not surely <= pi
    if f0 < 0: return False
    lo, up = cos_bounds(Fraction(f0))
    return up <= Fraction(1) / (2 * Fraction(s1))                # surely cos(phi_0) <= 1/(2 sigma_1)


def overlaps(boxes):
    """pairs of boxes whose interiors meet. Buckets in (sigma, tau), a sweep in phi inside a bucket; the test of a
    pair is exact (comparisons of doubles), the buckets only decide which pairs are tested."""
    if not boxes: return []
    ws = sorted(b.e[1] - b.e[0] for b in boxes); wt = sorted(b.e[5] - b.e[4] for b in boxes)
    gs = ws[len(ws) // 2]; gt = wt[len(wt) // 2]; buckets = {}
    for b in boxes:
        for i in range(int(b.e[0] / gs) - 1, int(b.e[1] / gs) + 2):
            for k in range(int(b.e[4] / gt) - 1, int(b.e[5] / gt) + 2):
                buckets.setdefault((i, k), []).append(b)
    bad = set()
    for lst in buckets.values():
        lst.sort(key=lambda b: b.e[2]); act = []
        for b in lst:
            act = [a for a in act if a.e[3] > b.e[2]]
            for a in act:
                if max(a.e[0], b.e[0]) < min(a.e[1], b.e[1]) and max(a.e[2], b.e[2]) < min(a.e[3], b.e[3]) and max(a.e[4], b.e[4]) < min(a.e[5], b.e[5]):
                    bad.add((a.src, b.src))
            act.append(b)
    return sorted(bad)


def down(x, digits=10):
    n = x.numerator * 10 ** digits // x.denominator
    return '%d.%0*d' % (n // 10 ** digits, digits, n % 10 ** digits)


def main():
    strict = '--strict-domain' in sys.argv; files = [a for a in sys.argv[1:] if not a.startswith('--')]
    if not files: sys.exit(__doc__)
    groups = {}; counts = dict(lines1=0, lines2=0, refused=0, twice=0)
    for f in files: read(f, groups, counts)
    print('whole records: program 1 %d, program 2 %d (and %d refused boxes); lines for a box that was there already: %d'
          % (counts['lines1'], counts['lines2'], counts['refused'], counts['twice']))
    for prog in (1, 2):
        chosen = []; nreg = 0; nmore = 0; widths = {}
        for (p, region), results in sorted(groups.items()):
            if p != prog: continue
            nreg += 1; nmore += len(results) > 1
            best = max(results.items(), key=lambda kv: sum(value(b) for b in kv[1].values()))
            widths[best[0][0]] = widths.get(best[0][0], 0) + 1
            chosen += list(best[1].values())
        if not chosen: print('program %d: no lines' % prog); continue
        out = [b for b in chosen if not in_domain(b)]
        if out:
            print('program %d: %d boxes are not surely inside the domain, the first: %s  box %s' % (prog, len(out), out[0].src, ' '.join(x.hex() for x in out[0].e)))
            if strict: stop('boxes outside the domain')
            chosen = [b for b in chosen if in_domain(b)]
        bad = overlaps(chosen)
        if bad: stop('program %d: %d pairs of counted boxes overlap, the first: %s and %s' % (prog, len(bad), bad[0][0], bad[0][1]))
        wtxt = ', '.join('%g: %d' % (float(w), n) for w, n in sorted(widths.items(), key=lambda kv: float(kv[0])))
        print('program %d: regions %d (%d of them computed at more than one width), width taken: %s; boxes counted %d, left out as not surely in the domain %d, overlaps 0'
              % (prog, nreg, nmore, wtxt, len(chosen), len(out)))
        c = Fraction(3) / (2 * PI_UP)
        if prog == 1:
            for col, name in enumerate('abcd'):
                print('   with the number %s of every line: K_lo >= %s' % (name, down(c * sum(value(b, col) for b in chosen))))
        tot = sum(value(b) for b in chosen)
        print('program %d: sum = %s,  K_lo >= (3/(2 pi)) sum >= %s' % (prog, down(tot, 12), down(c * tot)))


main()
