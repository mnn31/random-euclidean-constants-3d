#!/usr/bin/env python3
"""Number of allowed discrete states (NOTE.md, sections 4a and 6) and of stored states (section 7).
usage: count_states.py RHO NB B DM [k_0,...,k_{DM-1} or -] [k:mu:b,...]
example (main setting): count_states.py 3 4 5 7 1,2,3,4,5,3,2 5:4:2
A lag set Lam (largest lag mu) is allowed if |Lam| <= k_mu. Its words of bins have mu digits; under a triple
(k, mu0, b) with |Lam| >= k and mu >= mu0 the digits are 0..b. Stored: one oldest cell per orbit of the 12 maps."""
import sys
from itertools import combinations
RHO, NB, B, DM = map(int, sys.argv[1:5])
kmax = [B] * DM
if len(sys.argv) > 5 and sys.argv[5] != '-':
    for i, x in enumerate(sys.argv[5].split(',')): kmax[i] = int(x)
trip = [tuple(map(int, t.split(':'))) for t in sys.argv[6].split(',')] if len(sys.argv) > 6 else []
cells = [(m0, m1) for m0 in range(-RHO, RHO + 1) for m1 in range(-RHO, RHO + 1) if m0 * m0 + m0 * m1 + m1 * m1 <= RHO * RHO]
C = len(cells)
rot = lambda m: (-m[1], m[0] + m[1])            # rotation by 60 degrees: e_0 - e_2 -> e_1 - e_2 and so on
ref = lambda m: (m[0] + m[1], -m[1])            # reflection in the first axis
def orbit(m):
    o = set()
    for s in (m, ref(m)):
        for _ in range(6): o.add(s); s = rot(s)
    return o
assert all(orbit(m) <= set(cells) for m in cells)
reps = sum(1 for m in cells if m == min(orbit(m)))
sets = full = stored = 0
for k in range(0, B + 1):
    for Lam in combinations(range(DM), k):
        if k == 0: sets += 1; full += 1; stored += 1; continue
        mu = max(Lam)
        if k > kmax[mu]: continue
        W = min([NB] + [b + 1 for (kk, m0, b) in trip if k >= kk and mu >= m0])
        sets += 1; full += C ** k * W ** mu; stored += reps * C ** (k - 1) * W ** mu
print(f"cells {C}, orbits of cells {reps}, allowed lag sets {sets}, allowed states {full:,}, stored {stored:,} ({stored*4e-9:.2f} GB in single precision)")
