#!/usr/bin/env python3
"""make_steps2.py PLAN_ORD.txt ETA OUT FIRSTSTEP LINES [LINES ...]: the steps at the width ETA for the 363 near coarse boxes, by the
expected gain per cell over what the lines already give at any width (column a, the best width per coarse box).
The expected value of a coarse box at ETA is the estimate of its line T in the plan, times a scale: the ratio (certified)/(estimate)
at the finest width that the box already has, or the overall ratio at 0.045 if it has no finer width. The cells are those counted
at 0.045 times (0.045/ETA)^5. The option O1 is on where, at 0.045, column c is at least 1.03 times column a, or there is no gain.
Floats; this only chooses what is computed and in which order, nothing here enters a bound."""
import sys
plan, eta, out, first = sys.argv[1], float(sys.argv[2]), sys.argv[3], int(sys.argv[4]); files = sys.argv[5:]
k32 = 3 / (2 * 3.141592653589793); COL = {0.045: 7, 0.03: 8, 0.02: 9, 0.014: 10}
def rnd(e): return min(COL, key=lambda w: abs(w - e))
ga = {}; gc = {}; cells = {}
for fn in files:
    for l in open(fn):
        p = l.split()
        if len(p) < 26 or p[0] != 'B': continue
        key = (int(p[2]), int(p[3]), int(p[4])); w = rnd(float(p[5])); v = [float.fromhex(x) for x in p[15:20]]
        ga.setdefault(key, {}); ga[key][w] = ga[key].get(w, 0.0) + max(0.0, v[0] - v[4]) * k32
        if w == 0.045:
            gc[key] = gc.get(key, 0.0) + max(0.0, v[2] - v[4]) * k32; cells[key] = cells.get(key, 0) + int([x for x in p if x.startswith('cells=')][0][6:])
T = {}
for l in open(plan):
    if l.startswith('T '):
        p = l.split('|'); T[tuple(int(x) for x in p[0].split()[1:4])] = {w: float(p[c].split()[2]) for w, c in COL.items()}
s045 = sum(ga.get(k, {}).get(0.045, 0.0) for k in T) / sum(T[k][0.045] for k in T)
rows = []
for key in T:
    have = ga.get(key, {}); a045 = have.get(0.045, 0.0); c045 = gc.get(key, 0.0); best = max(have.values()) if have else 0.0
    finest = min(have) if have else 0.045
    scale = have[finest] / T[key][finest] if have and T[key][finest] > 0 and have[finest] > 0 else s045
    o1 = 1 if (a045 <= 0 or c045 >= 1.03 * a045) else 0
    inc = max(0.0, T[key][eta] * scale - best); cost = cells.get(key, 1e5) * (0.045 / eta) ** 5 * (1.55 if o1 else 1.0)
    rows.append((inc / cost, key, o1, inc, cost))
rows.sort(reverse=True); n = on = 0; ti = tc = 0.0
with open(out, 'w') as f:
    f.write('# the near coarse boxes at the width %g, by the expected gain per cell over the lines so far (column a, best width per coarse box); last number: 1 = with the option O1\n' % eta)
    for r in rows:
        n += 1; on += r[2]; ti += r[3]; tc += r[4]
        f.write('S %d | %d %d %d | %g | %d | expected +%.2e, so far +%.6f after %.2e cells\n' % (first + n - 1, r[1][0], r[1][1], r[1][2], eta, r[2], r[3], ti, tc))
print('%d steps at the width %g, %d of them with O1; expected gain over the lines so far: +%.6f after %.2e cells' % (n, eta, on, ti, tc))
