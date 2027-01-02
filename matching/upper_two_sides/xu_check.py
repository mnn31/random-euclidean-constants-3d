#!/usr/bin/env python3
# xu_check.py : checks the numbers of logs/xu_values.txt with exact fractions.
# For a box of volume v: x = (1 - exp(-2v))/2 is the chance of an odd number of points.
# exp(-t) is enclosed by partial sums of its series (alternating, terms falling for t < 1: here t = 2v < 1 is checked).
# Checked: XU >= x 2^30, YU >= (1 - x) 2^30, pair cost >= c(Q,Q) (v - x)/2 (the mean number of pairs is (v - x)/2).
import re, sys
from fractions import Fraction as F
bad = 0; n = 0
for line in open(sys.argv[1]):
    m = re.match(r"box +(\d+): volume (\d+) x (\d+) x (\d+) / (\d+)\^3; XU (\d+), YU (\d+) .*; c\(Q,Q\) (\d+), pair cost (\d+)", line)
    if not m: continue
    b, wx, wy, dz, u, XU, YU, cqq, pc = map(int, m.groups())
    v = F(wx*wy*dz, u**3); t = 2*v
    assert 0 < t < 1
    term = F(1); s = F(1); sums = [s]
    for k in range(1, 40):
        term = -term*t/k; s += term; sums.append(s)
    elo, ehi = sums[39], sums[38]            # odd number of terms below, even above
    assert elo <= ehi and ehi-elo < F(1, 10**40)
    xlo, xhi = (1-ehi)/2, (1-elo)/2
    ok = XU >= xhi*2**30 and YU >= (1-xlo)*2**30 and pc >= cqq*(v-xlo)/2
    n += 1; bad += not ok
    print("box %2d: x in 2^-30 units %.3f (XU - x = %.3f), 1 - x: YU - (1-x) = %.3f, pair cost - exact = %.3f  %s" % (
        b, float(xhi*2**30), float(XU-xhi*2**30), float(YU-(1-xlo)*2**30), float(pc-cqq*(v-xlo)/2), "ok" if ok else "BAD"))
print("boxes %d, bad %d" % (n, bad))
