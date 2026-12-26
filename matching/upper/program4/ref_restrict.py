#!/usr/bin/env python3
"""Slow float reference for the restricted rule: states as tuples, no symmetry, no index arithmetic.
usage: ref_restrict.py table.txt a RHO KMAX WCAP x_1 ...     (KMAX like 1,2,3,2; WCAP like 3:2:0 or none;
       x_b = bin edges in mean gaps; table.txt = output of TABLEONLY=1 TABLELEN=DM ./mcertr ... )
Prints the interval [min, max] over all allowed states of (left side of (6.1)) - h for its own float h.
The best gain of the decision problem lies in this interval."""
import sys, math, itertools
import numpy as np
tab, a, RHO, kmaxs, wcaps = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5]
edges = [0.0] + [float(x) for x in sys.argv[6:]]
NB = len(edges); lam = a * a
kmax = [int(x) for x in kmaxs.split(',')]; DM = len(kmax)
wcap = [] if wcaps == 'none' else [tuple(int(y) for y in x.split(':')) for x in wcaps.split(',')]
p = [math.exp(-edges[b]) - (math.exp(-edges[b + 1]) if b + 1 < NB else 0.0) for b in range(NB)]
cells = [(m0, m1) for m0 in range(-RHO, RHO + 1) for m1 in range(-RHO, RHO + 1) if m0 * m0 + m0 * m1 + m1 * m1 <= RHO * RHO]
C = len(cells)
F = {}
for line in open(tab):
    t = line.split()
    if t and t[0] == 'F':
        l = int(t[1]); F[(int(t[2]), int(t[3]), tuple(int(x) for x in t[4:4 + l]))] = float(t[4 + l])
def allowed(lags, word):
    if not lags: return True
    top = lags[-1]
    if top >= DM or len(lags) > kmax[top]: return False
    for k, mu, b in wcap:
        if len(lags) >= k and top >= mu and any(x > b for x in word): return False
    return True
# all allowed states: (lags, cells, word)
states = [((), (), ())]
for r in range(1, DM + 1):
    for lags in itertools.combinations(range(DM), r):
        top = lags[-1]
        for word in itertools.product(range(NB), repeat=top):
            if not allowed(lags, word): continue
            for cl in itertools.product(range(C), repeat=r): states.append((lags, cl, word))
index = {s: i for i, s in enumerate(states)}
S = len(states); D = C * NB; QM = 1 + (max(kmax) + 1) * max(kmax) // 2
cost = np.full((S, D, QM), np.inf); nxt = np.zeros((S, D, QM), dtype=np.int64)
for si, (lags, cl, word) in enumerate(states):
    for c in range(C):
        for b in range(NB):
            L = (0,) + tuple(l + 1 for l in lags); cc = (c,) + cl; w = (b,) + word if lags else (b,)
            n = len(L); q = 0
            for dec in [None] + list(itertools.combinations(range(n), 2)):
                keep = [k for k in range(n) if dec is None or k not in dec]
                l2 = tuple(L[k] for k in keep); c2 = tuple(cc[k] for k in keep); top2 = l2[-1] if l2 else 0
                w2 = tuple(w[:top2])
                if not allowed(l2, w2): continue
                f = 0.0
                if dec is not None:
                    i, j = dec; ms = tuple(sorted(w[L[i]:L[j]]))
                    f = F[(cells[cc[j]][0] - cells[cc[i]][0], cells[cc[j]][1] - cells[cc[i]][1], ms)]
                cost[si, c * NB + b, q] = f; nxt[si, c * NB + b, q] = index[(l2, c2, w2)]; q += 1
            if q == 0: sys.exit("an allowed state has no allowed decision: %r" % ((lags, cl, word, c, b),))
wd = np.array([p[b] / C for c in range(C) for b in range(NB)])
h = np.zeros(S)
for it in range(2000):
    Th = ((cost + h[nxt]).min(axis=2) * wd).sum(axis=1)
    r = Th - h
    if r.max() - r.min() < 1e-11: break
    h = 0.5 * h + 0.5 * Th; h -= h.min()
print("states %d, sweeps %d, gain in [%.10f, %.10f]" % (S, it, r.min(), r.max()))
