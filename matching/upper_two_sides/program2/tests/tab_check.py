#!/usr/bin/env python3
"""tab_check.py: tests of the fine table of distances of second_space.rs (rule of Yi Yuan Yang, SPEC_SPACE version 2).

 1. every entry with 24 cells a piece is at most the entry with 8 cells (24 refines 8, chords of a convex function);
 2. for random entries: a lower bound by Jensen's inequality on cells (distance of the centres of mass of the cells
    of the three densities) and a Gauss-Legendre value; the table must be above the lower bound, and close to it.
usage: tab_check.py GEOM TAB24 TAB8 N
Author: Manan Gupta.  Computer-assisted, not peer reviewed."""
import sys, random
import numpy as np
geom, t24, t8, N = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
nums = [int(x) for x in open(geom).read().split()]
NB, DZ, UNIT, A = nums[:4]
boxes = [tuple(nums[4 + 7 * i: 11 + 7 * i]) for i in range(NB)]
NA = 2 * A + 1
f24 = np.frombuffer(open(t24, 'rb').read()[16:], dtype='<i4').reshape(NB, NB, NA, 32, 8)
f8 = np.frombuffer(open(t8, 'rb').read()[16:], dtype='<i4').reshape(NB, NB, NA, 32, 8)
d = f8.astype(np.int64) - f24.astype(np.int64)
print('entries: %d; table of 8 cells minus table of 24 cells: least %d, largest %d units of 2^-24 (must be >= 0)' % (f24.size, d.min(), d.max()))
assert d.min() >= 0

def pieces(p0, a, q0, b):
    """density of (second - first): list of (left, right, density at left, density at right)"""
    m, mm = min(a, b), max(a, b)
    l = q0 - p0 - a
    h = 1.0 / mm
    out = [(l, l + m, 0.0, h)]
    if mm > m:
        out.append((l + m, l + mm, h, h))
    out.append((l + mm, l + mm + m, h, 0.0))
    return out

def cells_jensen(pcs, n):
    """cells with mass and centre of mass"""
    mass, cen = [], []
    for (l, r, d0, d1) in pcs:
        for j in range(n):
            a = l + (r - l) * j / n
            b = l + (r - l) * (j + 1) / n
            da = d0 + (d1 - d0) * j / n
            db = d0 + (d1 - d0) * (j + 1) / n
            mcell = (b - a) * (da + db) / 2
            if mcell <= 0:
                continue
            c = a + (b - a) * (da + 2 * db) / (3 * (da + db))
            mass.append(mcell); cen.append(c)
    return np.array(mass), np.array(cen)

gx, gw = np.polynomial.legendre.leggauss(16)
def nodes_gauss(pcs, sub):
    w, x = [], []
    for (l, r, d0, d1) in pcs:
        for j in range(sub):
            a = l + (r - l) * j / sub
            b = l + (r - l) * (j + 1) / sub
            xs = (a + b) / 2 + (b - a) / 2 * gx
            dens = d0 + (d1 - d0) * (xs - l) / (r - l)
            w.extend((b - a) / 2 * gw * dens); x.extend(xs)
    return np.array(w), np.array(x)

def mean(ax, ay, az):
    (wx, x), (wy, y), (wz, z) = ax, ay, az
    r = np.sqrt(x[:, None, None] ** 2 + y[None, :, None] ** 2 + z[None, None, :] ** 2)
    return float(np.einsum('i,j,k,ijk->', wx, wy, wz, r))

random.seed(5)
worst_low, worst_gap, worst_g = 1e9, 0.0, 1e9
for it in range(N):
    pp, pq = random.randrange(NB), random.randrange(NB)
    dl = random.randrange(NA) if it % 3 else A       # a third of the cases in the same layer
    if it % 6 == 0:
        pq = pp                                      # and some with the same box (distance can be 0)
    s, t = random.randrange(32), random.randrange(8)
    P, Q = boxes[pp], boxes[pq]
    sa, sb, sc = s >> 3, (s >> 1) & 3, s & 1
    ta, tb, tc = t >> 2, (t >> 1) & 1, t & 1
    px = pieces(4 * P[0] + sa * P[3], P[3], 4 * Q[0] + ta * 2 * Q[3], 2 * Q[3])
    py = pieces(4 * P[1] + sb * P[4], P[4], 4 * Q[1] + tb * 2 * Q[4], 2 * Q[4])
    pz = pieces(4 * P[2] + sc * 2 * DZ, 2 * DZ, 4 * (Q[2] + (dl - A) * DZ) + tc * 2 * DZ, 2 * DZ)
    scale = 4.0 * UNIT
    low = mean(cells_jensen(px, 40), cells_jensen(py, 40), cells_jensen(pz, 40)) / scale
    gauss = mean(nodes_gauss(px, 2), nodes_gauss(py, 2), nodes_gauss(pz, 2)) / scale
    tv = int(f24[pp, pq, dl, s, t]) / 2.0 ** 24
    assert tv >= low, (pp, pq, dl, s, t, tv, low)
    worst_low = min(worst_low, tv - low)
    worst_gap = max(worst_gap, (tv - low) / tv)
    worst_g = min(worst_g, tv - gauss)
    if it < 6:
        print('boxes %2d, %2d, layers %+d, parts %2d, %d: lower bound %.8f  Gauss %.8f  table %.8f' % (pp, pq, dl - A, s, t, low, gauss, tv))
print('%d random entries: table minus lower bound (Jensen, 120 cells an axis) at least %.3g, at most %.3g of the value; table minus Gauss value at least %.3g' % (N, worst_low, worst_gap, worst_g))
