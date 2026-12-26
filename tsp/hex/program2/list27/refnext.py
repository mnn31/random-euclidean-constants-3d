# Slow reference for colnext.c: allowed sets of states. States are tuples; no symmetry, no index arithmetic.
# usage: python3 refnext.py F.txt B DM "WT" "SB" "SEC"     (F.txt = table written by DUMPF; "-" = option not set)
import sys, itertools
F = sys.argv[1]; B = int(sys.argv[2]); DM = int(sys.argv[3])
L = open(F).read().split('\n')
NC, NB, DMf, MSB, NMS = map(int, L[0].split()); assert DMf == DM
PBAR = list(map(float, L[1].split()))
FT = {}
for l in L[2:]:
    if l.strip():
        a, c, v = l.split(); FT[(int(a), int(c))] = float(v)
WT = [0]*NB if sys.argv[4] == '-' else list(map(int, sys.argv[4].split(',')))
def opt(s):
    d = {}
    if s != '-':
        for q in s.split(','):
            l, v = q.split(':'); d[int(l)] = int(v)
    return d
SB = opt(sys.argv[5]); SEC = opt(sys.argv[6])
def code(bins):
    cnt = [0]*NB
    for b in bins: cnt[b] += 1
    c = 0
    for b in range(NB-1, -1, -1): c = c*MSB + cnt[b]
    return c
# configuration: (lags of the buffered points, decreasing; lag of the current point; word = bins of the gaps, newest first)
def a0(buf, cur, word):
    lo = buf[0]
    if sum(WT[b] for b in word[:lo]) > SB.get(lo, 10**9): return False
    if len(buf) > 1 and buf[1] > SEC.get(lo, 10**9): return False
    return True
def configs():
    out = []
    for lags in itertools.combinations(range(DM+1), B):
        if 0 not in lags: continue
        for cur in lags:
            buf = tuple(sorted((l for l in lags if l != cur), reverse=True))
            if buf[0] > DM-1: continue
            Lmax = max(lags)
            for word in itertools.product(range(NB), repeat=Lmax):
                out.append((buf, cur, word))
    return out
def nexts(buf, cur, word, bn):
    # members after the new point: old buffered points one step older, and the new point at lag 0
    mem = [l+1 for l in buf] + [0]
    res = []
    for u in mem:
        nb = tuple(sorted((l for l in mem if l != u), reverse=True))
        if nb[0] > DM-1: continue
        Lmax = max(mem)
        w2 = ((bn,) + word)[:Lmax]
        res.append((u, (nb, u, w2)))
    return res
allc = configs()
K = set(c for c in allc if a0(*c))
while True:
    bad = [c for c in K if any(not any(n in K for (u, n) in nexts(c[0], c[1], c[2], bn)) for bn in range(NB))]
    if not bad: break
    for c in bad: K.discard(c)
# start (H3): current rank 1, buffer {2..B}, newest rank B
start = [(tuple(range(B-2, -1, -1)), B-1, word) for word in itertools.product(range(NB), repeat=B-1)]
for c in start: assert c in K, 'a start state is not allowed'
LUMPC = len(sys.argv) > 7 and sys.argv[7] == '1'
def mates(c):
    # all configurations whose word has the same bins, as multisets, between neighbouring lags of the members
    if not LUMPC: return [c]
    buf, cur, word = c; lags = sorted(set(buf) | {cur}); parts = []
    for i in range(len(lags)-1):
        seg = word[lags[i]:lags[i+1]]; parts.append(sorted(set(itertools.permutations(seg))))
    return [(buf, cur, tuple(x for seg in comb for x in seg)) for comb in itertools.product(*parts)]
A = set(); stack = []
def add(c):
    for m in mates(c):
        assert m in K, 'class mate outside K'
        if m not in A: A.add(m); stack.append(m)
for c in start: add(c)
while stack:
    c = stack.pop()
    for bn in range(NB):
        for (u, n) in nexts(c[0], c[1], c[2], bn):
            if n in K and n not in A: add(n)
nstates = len(A) * NC**B
print('configurations: all %d, A0 %d, K %d, A %d; states %d' % (len(allc), sum(1 for c in allc if a0(*c)), len(K), len(A), nstates))
# value iteration on A x cells.  cells: dict lag -> cell for the members (buffered and current)
A = sorted(A)
states = []
for (buf, cur, word) in A:
    lags = sorted(set(buf) | {cur}, reverse=True)
    for cells in itertools.product(range(NC), repeat=B):
        states.append((buf, cur, word, tuple(zip(lags, cells))))
e = {s: 0.0 for s in states}
def Tval(s, e):
    buf, cur, word, lc = s; cell = dict(lc); acc = 0.0
    for bn in range(NB):
        nx = [(u, n) for (u, n) in nexts(buf, cur, word, bn) if n in Aset]
        full = (bn,) + word
        for cn in range(NC):
            best = 1e300
            for (u, (nb, u2, w2)) in nx:
                cu = cn if u == 0 else cell[u-1]
                lo, hi = min(u, cur+1), max(u, cur+1)
                cost = FT[(cell[cur]*NC + cu, code(full[lo:hi]))]
                lags2 = sorted(set(nb) | {u}, reverse=True)
                lc2 = tuple((l, cn if l == 0 else cell[l-1]) for l in lags2)
                v = cost + e[(nb, u, w2, lc2)]
                if v < best: best = v
            acc += PBAR[bn]/NC*best
    return acc
Aset = set(A)
for it in range(1, 3000):
    new = {}; lo = 1e300; hi = -1e300
    for s in states:
        t = Tval(s, e); r = t - e[s]; lo = min(lo, r); hi = max(hi, r); new[s] = t
    m = min(new.values()); e = {s: 0.5*(new[s]-m) + 0.5*e[s] for s in states}
    if hi - lo < 2e-9: break
print('value in [%.9f, %.9f] after %d sweeps' % (lo, hi, it))
