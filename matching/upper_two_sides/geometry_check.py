#!/usr/bin/env python3
# geometry_check.py : exact check of the layout file (whole numbers only).
# usage: python3 geometry_check.py space_v2.txt
# Checks (G1): the in-y boxes moved by one vector (0, p_y, z_y) are the out-y boxes, group by group, and the in-x
# boxes moved by one vector (p_x, 0, z_x) are the out-x boxes; (G2): every unit square of one cell p_x x p_y is
# covered exactly once by the boxes that are not in-boxes, moved by the lattice of (p_x, 0) and (0, p_y).
import sys
lines = [l.split() for l in open(sys.argv[1]) if l.strip()]
NB, dz, unit, A = map(int, lines[0]); B = [tuple(map(int, l)) for l in lines[1:1+NB]]
assert len(B) == NB
def groups(kind): return {b[6]: b for b in B if b[5] == kind}
def shift(kin, kout):
    gi, go = groups(kin), groups(kout); assert sorted(gi) == sorted(go) and gi
    vs = set()
    for g in gi:
        a, b = gi[g], go[g]; assert a[3:5] == b[3:5], "sizes differ"
        vs.add((b[0]-a[0], b[1]-a[1], b[2]-a[2]))
    assert len(vs) == 1, "not one vector"; return vs.pop()
ty, tx = shift(1, 2), shift(3, 4)
assert ty[0] == 0 and ty[1] > 0 and tx[1] == 0 and tx[0] > 0
px, py = tx[0], ty[1]
cover = [[0]*py for _ in range(px)]
tiles = [b for b in B if b[5] in (0, 2, 4)]
for (x0, y0, z0, wx, wy, kind, grp) in tiles:
    for x in range(x0, x0+wx):
        col = cover[x % px]
        for y in range(y0, y0+wy): col[y % py] += 1
bad = sum(1 for c in cover for v in c if v != 1)
area = sum(b[3]*b[4] for b in tiles)
print("boxes %d, of these in-boxes %d; dz %d, unit %d, A %d" % (NB, NB-len(tiles), dz, unit, A))
print("(G1) y stream: in-y + (0, %d, z %+d) = out-y;  x stream: in-x + (%d, 0, z %+d) = out-x" % (py, ty[2], px, tx[2]))
print("(G2) cell %d x %d = %d unit squares; area of the boxes that are not in-boxes %d; squares not covered exactly once: %d" % (px, py, px*py, area, bad))
print("volume of one layer of one column: v = %d * %d * %d / %d^3 = %.10f" % (px, py, dz, unit, px*py*dz/unit**3))
print("order of the scan: " + " ".join("%d:%s%s" % (i, ["own","in-y","out-y","in-x","out-x"][b[5]], b[6] if b[5] else "") for i, b in enumerate(B)))
print("OK" if bad == 0 and area == px*py else "FAILED")
