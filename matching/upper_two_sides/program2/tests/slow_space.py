#!/usr/bin/env python3
"""slow_space.py: a slow and plain version of the one-layer map of SPEC_SPACE.md (version 2), to test second_space.rs.

It is written straight from sections 2 to 4 of the SPEC with dictionaries and recursion: no rank formula, no masks, no
tables by slots.  It reads the fine table of distances that second_space.rs saved (TABFILE), makes c_s, d_st, h_s and c
from it by the means of the SPEC, and uses the constants of the boxes that second_space.rs prints (CONST lines), after
testing with exact fractions that they are upper bounds.  The rule is due to Yi Yuan Yang.

  slow_space.py GEOM W TAB CONSTS layer PHI            one application to PHI; prints the range of the rises
  slow_space.py GEOM W TAB CONSTS onebox PHI B OUT N   one step for box B with PHI as the values after it; compares N
                                                       random sets (and all sets they need) with the table OUT
Author: Manan Gupta.  Computer-assisted, not peer reviewed.
"""
import sys, struct, random
from fractions import Fraction
import numpy as np

geom, W, tabf, constf, mode = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4], sys.argv[5]
MY, MX = 1008309, 956301
WEIGHTS = (4, 5, 6, 7, 8)
nums = [int(x) for x in open(geom).read().split()]
NB, DZ, UNIT, A = nums[:4]
boxes = [tuple(nums[4 + 7 * i: 11 + 7 * i]) for i in range(NB)]
D = NB * A
NA = 2 * A + 1
CAP = 1 << 30

def wt(g):
    return WEIGHTS[(g - 1) // NB]

# ---- tables
raw = open(tabf, 'rb').read()
fine = np.frombuffer(raw[16:], dtype='<i4').astype(np.int64).reshape(NB, NB, NA, 32, 8)

def cdiv(x, d):
    return -((-x) // d)

tabs = {}
def tab(pp, kp, pq, kq):
    key = (pp, pq, kp - kq + A)
    if key not in tabs:
        f = fine[pp, pq, kp - kq + A]
        cs = [cdiv(int(f[s].sum()), 8) for s in range(32)]
        cc = cdiv(sum(cs), 32)
        d8 = [[0] * 8 for _ in range(8)]
        h = [0] * 8
        for s in range(8):
            a, b, c = s >> 2, (s >> 1) & 1, s & 1
            for u in range(8):
                tot = 0
                for i in range(2):
                    for j in range(2):
                        tot += int(f[((2 * a + i) * 4 + (2 * b + j)) * 2 + c][u])
                d8[s][u] = cdiv(tot, 4)
            h[s] = cdiv(sum(d8[s]), 8)
        tabs[key] = (cs, d8, h, cc)
    return tabs[key]

# ---- constants of the boxes, tested with exact fractions
consts = {}
for line in open(constf):
    if line.startswith('CONST'):
        _, b, xhi, omx, kq = line.split()
        consts[int(b)] = (int(xhi), int(omx), int(kq))
assert len(consts) == NB
for b, (x0, y0, z0, wx, wy, kind, grp) in enumerate(boxes):
    v = Fraction(wx * wy * DZ, UNIT ** 3)
    t = 2 * v
    # exp(-t) between two partial sums of its series (alternating, falling terms since t < 1)
    term, part, sums = Fraction(1), Fraction(1), []
    for n in range(1, 40):
        term = -term * t / n
        part += term
        sums.append(part)
    elo, ehi = min(sums[-2:]), max(sums[-2:])
    xlo, xhi_true = (1 - ehi) / 2, (1 - elo) / 2
    xhi, omx, kq = consts[b]
    assert Fraction(xhi, 2 ** 32) >= xhi_true and Fraction(xhi, 2 ** 32) - xhi_true < Fraction(1, 10 ** 9)
    assert Fraction(omx, 2 ** 32) >= 1 - xlo and Fraction(omx, 2 ** 32) - (1 - xlo) < Fraction(1, 10 ** 9)
    cqq = tab(b, 0, b, 0)[3]
    need = cqq * (v - xlo) / 2
    assert kq >= need and kq - need < 2, (kq, float(need))
print('constants of the %d boxes: upper bounds, tested with exact fractions' % NB)

# ---- sets
sets = []
def rec(cur, r):
    sets.append(tuple(cur))
    start = cur[-1] + 1 if cur else 1
    for g in range(start, D + 1):
        if wt(g) > r:
            break
        cur.append(g)
        rec(cur, r - wt(g))
        cur.pop()
rec([], W)
index = {s: i for i, s in enumerate(sets)}
n = len(sets)
print('W = %d: %d sets' % (W, n))

def read_table(path):
    rawt = open(path, 'rb').read()
    nn, npat = struct.unpack('<QQ', rawt[:16])
    assert nn == n and npat == 64
    return np.frombuffer(rawt[16:], dtype='<i4').astype(np.int64).reshape(n, 64)

def slot(b, g):
    return ((b - g) % NB, 0 if g <= b else -((-(g - b)) // NB))

def make_step(b, Vn):
    """returns a function value(G) = the 64 values before box b, from the values Vn after it"""
    x0, y0, z0, wx, wy, kind, grp = boxes[b]
    xhi, omx, kq = consts[b]
    memo = {}

    def after(pts):
        # pts: tuple of (age after the step, pos, k)
        if sum(wt(p[0]) for p in pts) <= W:
            return Vn[index[tuple(sorted(p[0] for p in pts))]]
        best_ = None
        for i in range(len(pts)):
            for j in range(i + 1, len(pts)):
                c = min(tab(pts[i][1], pts[i][2], pts[j][1], pts[j][2])[3], tab(pts[j][1], pts[j][2], pts[i][1], pts[i][2])[3])
                rest = tuple(p for l, p in enumerate(pts) if l != i and l != j)
                v = after(rest) + c
                best_ = v if best_ is None else np.minimum(best_, v)
        return best_

    def without(pts, *drop):
        return tuple(p for p in pts if p not in drop)

    def best(pts):
        res = after(pts)
        m = len(pts)
        if m < 2:
            return res
        # one look
        for p in pts:
            tot = np.zeros(64, dtype=np.int64)
            for s in range(32):
                cur = None
                for q in pts:
                    if q is p:
                        continue
                    v = after(without(pts, p, q)) + tab(p[1], p[2], q[1], q[2])[0][s]
                    cur = v if cur is None else np.minimum(cur, v)
                tot += cur
            res = np.minimum(res, -((-tot) // 32))
        # four
        if m >= 4:
            import itertools
            for four in itertools.combinations(pts, 4):
                # the program orders the four points by layer (oldest first) and place in the file
                kmax = max(p[2] for p in four)
                q = sorted(four, key=lambda p: (kmax - p[2]) * NB + p[1])
                d = {(i, j): np.array(tab(q[i][1], q[i][2], q[j][1], q[j][2])[1], dtype=np.int64) for i in range(4) for j in range(i + 1, 4)}
                a = d[(0, 1)][:, :, None, None] + d[(2, 3)][None, None, :, :]
                bb = d[(0, 2)][:, None, :, None] + d[(1, 3)][None, :, None, :]
                c = d[(0, 3)][:, None, None, :] + d[(1, 2)][None, :, :, None]
                cost = cdiv(int(np.minimum(np.minimum(a, bb), c).sum()), 4096)
                res = np.minimum(res, after(without(pts, *four)) + cost)
        # chain
        for p in pts:
            tot_s = np.zeros(64, dtype=np.int64)
            for s in range(8):
                cur_q = None
                for q in pts:
                    if q is p:
                        continue
                    others = without(pts, p, q)
                    tot_t = np.zeros(64, dtype=np.int64)
                    for t in range(8):
                        v = after(others) + tab(p[1], p[2], q[1], q[2])[1][s][t]
                        for r in others:
                            for u in others:
                                if r is u:
                                    continue
                                c = tab(p[1], p[2], r[1], r[2])[2][s] + tab(q[1], q[2], u[1], u[2])[2][t]
                                v = np.minimum(v, after(without(others, r, u)) + c)
                        tot_t += v
                    mean_t = -((-tot_t) // 8)
                    cur_q = mean_t if cur_q is None else np.minimum(cur_q, mean_t)
                tot_s += cur_q
            res = np.minimum(res, -((-tot_s) // 8))
        return res

    def value(G):
        if G in memo:
            return memo[G]
        if G and G[-1] == D:
            res = None
            if (D - NB) not in G:
                res = value(tuple(sorted(G[:-1] + (D - NB,)))) + cdiv(DZ * (1 << 24), UNIT)
            if len(G) >= 2:
                pp, pk = slot(b, D)
                tot = np.zeros(64, dtype=np.int64)
                for s in range(32):
                    cur = None
                    for g in G[:-1]:
                        qp, qk = slot(b, g)
                        v = value(tuple(x for x in G[:-1] if x != g)) + tab(pp, pk, qp, qk)[0][s]
                        cur = v if cur is None else np.minimum(cur, v)
                    tot += cur
                look = -((-tot) // 32)
                res = look if res is None else np.minimum(res, look)
        else:
            wait = tuple((g + 1,) + slot(b, g) for g in G)
            new = (1, b, 0)
            even = best(wait)
            odd = best((new,) + wait)
            open_ = ((omx * even + xhi * odd + (1 << 32) - 1) >> 32) + kq
            if kind == 0:
                res = open_
            elif kind in (2, 4):
                res = np.minimum(open_, even + (MY if kind == 2 else MX))
            else:
                sh, price = (0, MY) if kind == 1 else (3, MX)
                res = np.zeros(64, dtype=np.int64)
                for p in range(64):
                    bits = (p >> sh) & 7
                    z = open_ if bits & 1 else even
                    keep = p & ~(7 << sh)
                    e0 = keep | ((bits >> 1) << sh)
                    e1 = keep | (((bits >> 1) | 4) << sh)
                    res[p] = max(z[e0] + price, z[e1])
        assert res.min() >= 0 and res.max() < CAP
        memo[G] = res
        return res
    return value

if mode == 'layer':
    phi = read_table(sys.argv[6])
    V = phi
    for b in range(NB - 1, -1, -1):
        f = make_step(b, V)
        V = np.array([f(G) for G in sets])
    rise = V - phi
    print('ONE APPLICATION (slow program): rise in [%d, %d]' % (rise.min(), rise.max()))
    if len(sys.argv) > 7:
        other = read_table(sys.argv[7])
        print('table after the layer against the one of the fast program: %d different values of %d' % (int((other != V).sum()), V.size))
elif mode == 'onebox':
    Vn = read_table(sys.argv[6])
    b = int(sys.argv[7])
    out = read_table(sys.argv[8])
    N = int(sys.argv[9])
    random.seed(1000 + b)
    f = make_step(b, Vn)
    heavy = [G for G in sets if len(G) >= max(1, W // 4 - 1)]
    olds = [G for G in sets if G and G[-1] == D]
    pick = random.sample(sets, N // 3) + random.sample(heavy, N // 3) + random.sample(olds, min(len(olds), N - 2 * (N // 3)))
    bad = 0
    for G in pick:
        if not np.array_equal(f(G), out[index[G]]):
            bad += 1
            print('DIFFERENT at box', b, 'set', G)
    print('box %2d (kind %d): %d sets compared (with the sets they need), %d different' % (b, boxes[b][5], len(pick), bad))
