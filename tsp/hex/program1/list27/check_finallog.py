#!/usr/bin/env python3
"""Check of a progress file of the final sweep in parts (option FINALLOG of hexlist.c).

usage: check_finallog.py G B DM NB LIST FINALLOG PATTERNS [BOUND]
  LIST      the list of classes ("mask cur cw"), or "-" for no list
  FINALLOG  the progress file: lines "part q c0 count vis max min badmode nonfin badpath noopt npath baddec identity"
  PATTERNS  a file with the patterns in the order of the program, one line "mask cur" per pattern that has
            allowed words (made from the text listing HLIST of a run with 3 cells: first appearance of each
            pair in columns 2 and 3)
  BOUND     the printed value of g* (optional)

The set A is computed here from the list by this script alone (states as tuples).  Then:
  1. all part lines have the same identity; other lines are empty;
  2. every pattern with allowed words has each cell c0 = 0..C-1 exactly once, and no other part exists;
  3. count of a part = (words of A of the pattern) * C^(B-1);
  4. visit sum of a part = (N(N+1)/2 + c0 N^2) * (sum over the words of A of the pattern of (word number + 1))
     modulo 2^64, with N = C^(B-1);
  5. all guard counts are 0; max and min are finite, min <= max;
  6. the total count is (words of A) * C^B; the largest max is printed and compared with BOUND.
"""
import sys, itertools

G, B, DM, NB = (int(x) for x in sys.argv[1:5])
LIST, FLOG, PATS = sys.argv[5], sys.argv[6], sys.argv[7]
BOUND = float(sys.argv[8]) if len(sys.argv) > 8 else None
C = 3 * G * G
M64 = 1 << 64

def stretches(lags, word):
    return tuple(tuple(sorted(word[lags[i]:lags[i + 1]])) for i in range(len(lags) - 1))

def cw_of(lags, word):
    n = 0; p = 1
    for s in stretches(lags, word):
        for x in s: n += x * p; p *= NB
    return n

def num(word):
    n = 0
    for x in reversed(word): n = n * NB + x
    return n

patterns = []
for rest in itertools.combinations(range(1, DM + 1), B - 1):
    lags = (0,) + rest
    for cur in lags:
        if all(l <= DM - 1 for l in lags if l != cur): patterns.append((lags, cur))

def steps(lags, cur, word, t):
    pre = (t,) + word
    unv = [0] + [l + 1 for l in lags if l != cur]
    out = []
    nl = tuple(unv)
    for lu in unv:
        if unv[-1] == DM and lu != DM: continue
        out.append((nl, lu, pre[:nl[-1]]))
    return out

listed = None
if LIST != '-':
    listed = set(tuple(map(int, l.split())) for l in open(LIST) if l.strip())
K = set()
for lags, cur in patterns:
    m = sum(1 << l for l in lags)
    for w in itertools.product(range(NB), repeat=lags[-1]):
        if listed is None or (m, cur, cw_of(lags, w)) in listed: K.add((lags, cur, w))
nA0 = len(K)
while True:
    bad = [s for s in K if any(not any(x in K for x in steps(s[0], s[1], s[2], t)) for t in range(NB))]
    if not bad: break
    K.difference_update(bad)
start = (tuple(range(B)), B - 1)
byclass = {}
for s in K: byclass.setdefault((s[0], s[1], stretches(s[0], s[2])), []).append(s)
A = set(); todo = []
def add(s):
    for x in byclass[(s[0], s[1], stretches(s[0], s[2]))]:
        if x not in A: A.add(x); todo.append(x)
for w in itertools.product(range(NB), repeat=B - 1):
    s = (start[0], start[1], w)
    if s not in K: print('STOP: a start state is not in K'); sys.exit(1)
    add(s)
while todo:
    s = todo.pop()
    for t in range(NB):
        for x in steps(s[0], s[1], s[2], t):
            if x in K: add(x)
print('own computation: words in A0 %d, in K %d, in A %d; allowed post-decision states %d' % (nA0, len(K), len(A), len(A) * C ** B))
nw = {}; sw = {}
for lags, cur, w in A:
    k = (sum(1 << l for l in lags), cur)
    nw[k] = nw.get(k, 0) + 1; sw[k] = sw.get(k, 0) + num(w) + 1

order = [tuple(map(int, l.split())) for l in open(PATS) if l.strip()]
ok = True
def fail(msg):
    global ok
    ok = False; print('FAIL:', msg)
if sorted(order) != sorted(nw): fail('the patterns of the program are not the patterns with words of A')

parts = {}; ids = set(); other = 0
for line in open(FLOG):
    p = line.split()
    if not p: continue
    if p[0] != 'part' or len(p) != 14: other += 1; continue
    q, c0, cnt, vis = int(p[1]), int(p[2]), int(p[3]), int(p[4])
    mx, mn = float.fromhex(p[5]), float.fromhex(p[6])
    flags = [int(x) for x in p[7:13]]
    ids.add(p[13])
    if (q, c0) in parts: fail('part %d %d twice' % (q, c0))
    parts[(q, c0)] = (cnt, vis, mx, mn, flags)
if other: fail('%d lines that are neither empty nor a part' % other)
if len(ids) != 1: fail('%d identities' % len(ids))
qs = sorted(set(q for q, _ in parts))
if len(qs) != len(order): fail('%d patterns in the file, %d expected' % (len(qs), len(order)))
N = C ** (B - 1)
tot = 0; gmx = float('-inf'); gmn = float('inf')
for i, q in enumerate(qs):
    k = order[i] if i < len(order) else None
    for c0 in range(C):
        if (q, c0) not in parts: fail('part %d %d missing' % (q, c0)); continue
        cnt, vis, mx, mn, flags = parts[(q, c0)]
        if k is None or k not in nw: continue
        if cnt != nw[k] * N: fail('count of part %d %d' % (q, c0))
        if vis != ((N * (N + 1) // 2 + c0 * N * N) * sw[k]) % M64: fail('visit sum of part %d %d' % (q, c0))
        if any(flags): fail('a guard count of part %d %d is not 0' % (q, c0))
        if not (mn == mn and mx == mx and abs(mx) < 1e300 and abs(mn) < 1e300 and mn <= mx): fail('max or min of part %d %d' % (q, c0))
        tot += cnt; gmx = max(gmx, mx); gmn = min(gmn, mn)
if any(c0 < 0 or c0 >= C for _, c0 in parts): fail('a cell out of range')
if len(parts) != len(order) * C: fail('%d parts, %d expected' % (len(parts), len(order) * C))
if tot != len(A) * C ** B: fail('total count %d, expected %d' % (tot, len(A) * C ** B))
print('parts %d, patterns %d, identity %s, states %d' % (len(parts), len(qs), ','.join(sorted(ids)), tot))
print('largest max %.12f (%s), smallest min %.12f' % (gmx, gmx.hex(), gmn))
if BOUND is not None:
    if not (gmx <= BOUND and BOUND - gmx < 2e-10): fail('the printed bound %.10f is not the largest max rounded up' % BOUND)
print('RESULT:', 'all checks passed' if ok else 'FAILED')
sys.exit(0 if ok else 1)
