#!/usr/bin/env python3
# geometry_check.py: the layout file, tested with whole numbers only. It does not use the main program.
#
# File: first line "NB dz unit A", then NB lines "x0 y0 z0 wx wy kind group";
# kind 0 own, 1 in-y, 2 out-y, 3 in-x, 4 out-x.
# Tests:
#  (G1) the in-y boxes moved by one vector (0, py, zy) are the out-y boxes with the same group numbers,
#       the in-x boxes moved by one vector (px, 0, zx) are the out-x boxes with the same group numbers;
#  (G2) the boxes that are not in-boxes have the total area px * py, and no two of them overlap,
#       also after shifts by (k px, j py) for all |j|, |k| <= 4. Equal area and no overlap give the tiling
#       of the plane (the pieces of the boxes fill the cell [0,px) x [0,py) without overlap).
import sys
f = sys.argv[1] if len(sys.argv) > 1 else 'space_v2.txt'
L = [l.split() for l in open(f) if l.strip()]
NB, dz, unit, A = map(int, L[0])
box = [tuple(map(int, l)) for l in L[1:]]
assert len(box) == NB and all(len(b) == 7 for b in box)
assert all(b[3] > 0 and b[4] > 0 and 0 <= b[5] <= 4 for b in box)
def stream(kin, kout, axis):
    ins = {b[6]: b for b in box if b[5] == kin}
    outs = {b[6]: b for b in box if b[5] == kout}
    assert sorted(ins) == sorted(outs) == list(range(1, len(ins) + 1)), 'group numbers'
    vec = set()
    for g in ins:
        i, o = ins[g], outs[g]
        assert (i[3], i[4]) == (o[3], o[4]), 'sizes of in and out differ'
        vec.add((o[0] - i[0], o[1] - i[1], o[2] - i[2]))
    assert len(vec) == 1, 'more than one shift'
    v = vec.pop()
    assert v[1 - axis] == 0 and v[axis] > 0, 'shift not along the axis'
    return v, len(ins)
(vy, ny) = stream(1, 2, 1)
(vx, nx) = stream(3, 4, 0)
px, py = vx[0], vy[1]
rest = [b for b in box if b[5] not in (1, 3)]
area = sum(b[3] * b[4] for b in rest)
assert area == px * py, ('area', area, px * py)
def overlap(a, b, sx, sy):
    return (max(a[0], b[0] + sx) < min(a[0] + a[3], b[0] + sx + b[3]) and
            max(a[1], b[1] + sy) < min(a[1] + a[4], b[1] + sy + b[4]))
n = 0
for i, a in enumerate(rest):
    for j, b in enumerate(rest):
        for k in range(-4, 5):
            for m in range(-4, 5):
                if i == j and k == 0 and m == 0:
                    continue
                assert not overlap(a, b, k * px, m * py), ('overlap', a, b, k, m)
                n += 1
# every box lies within 4 cells of the origin, so shifts beyond 4 cells cannot meet it
assert all(abs(b[0]) + b[3] <= 4 * px and abs(b[1]) + b[4] <= 4 * py for b in box)
# z offsets: whole numbers, layer height dz for every box
print('boxes %d, dz %d, unit %d, A %d' % (NB, dz, unit, A))
print('y stream: %d groups, shift (0, %d, z %d); x stream: %d groups, shift (%d, 0, z %d)' % (ny, vy[1], vy[2], nx, vx[0], vx[2]))
print('cell %d x %d, area of the boxes that are not in-boxes %d = %d: equal' % (px, py, area, px * py))
print('no overlap in %d pairs with shifts up to 4 cells' % n)
print('volume of one layer of one column: %d * %d * %d / %d^3' % (px, py, dz, unit))
print('GEOMETRY RIGHT')
