#!/usr/bin/env python3
"""make_steps.py PLAN_ORD.txt LINES ETA OUT [RATIO]: the steps at the width ETA for the 363 near coarse boxes.
Order: by the expected gain over what the lines at the width 0.045 already give, per cell. The expected value of a coarse box at ETA is
the estimate of its line T in the plan, times (certified at 0.045)/(estimate at 0.045) summed over all boxes; the cells are those counted
at 0.045 times (0.045/ETA)^5.
The option O1 is switched on for a coarse box if, in the lines at 0.045, its gain with O1 (column c) is at least RATIO (default 1.03)
times its gain without (column a), or if it has no gain there at all. (O1 costs about half as much time again.)
Floats; this only chooses what is computed and in which order, nothing here enters a bound."""
import sys
plan, lines, eta, out = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4]; ratio = float(sys.argv[5]) if len(sys.argv) > 5 else 1.03
ga = {}; gc = {}; cells = {}
for l in open(lines):
    p = l.split()
    if len(p) < 20 or p[0] != 'B' or abs(float(p[5]) - 0.045) > 1e-9: continue
    key = (int(p[2]), int(p[3]), int(p[4])); v = [float.fromhex(x) for x in p[15:20]]
    ga[key] = ga.get(key, 0.0) + max(0.0, v[0] - v[4]); gc[key] = gc.get(key, 0.0) + max(0.0, v[2] - v[4])
    cells[key] = cells.get(key, 0) + int([x for x in p if x.startswith('cells=')][0][6:])
k32 = 3 / (2 * 3.141592653589793); col = {0.045: 7, 0.03: 8, 0.02: 9, 0.014: 10}[eta]
T = {}
for l in open(plan):
    if l.startswith('T '):
        p = l.split('|'); T[tuple(int(x) for x in p[0].split()[1:4])] = (float(p[7].split()[2]), float(p[col].split()[2]))
sa = sum(ga.get(k, 0.0) for k in T) * k32; se = sum(T[k][0] for k in T); scale = sa / se if se > 0 else 1.0
rows = []
for key in T:
    a = ga.get(key, 0.0) * k32; c = gc.get(key, 0.0) * k32
    o1 = 1 if (a <= 0 or c >= ratio * a) else 0
    f = (c / a if a > 0 else 1.5) if o1 else 1.0
    inc = max(0.0, T[key][1] * scale * f - (c if o1 else a)); cost = cells.get(key, 1e5) * (0.045 / eta) ** 5 * (1.55 if o1 else 1.0)
    rows.append((inc / cost, key, o1, inc, cost))
rows.sort(reverse=True); n = on = 0; ti = tc = 0.0
with open(out, 'w') as f:
    f.write('# the near coarse boxes at the width %g, by the expected gain per cell over the lines at 0.045 (scale of the estimates %.3f); last number: 1 = with the option O1\n' % (eta, scale))
    for r in rows:
        n += 1; on += r[2]; ti += r[3]; tc += r[4]
        f.write('S %d | %d %d %d | %g | %d | expected +%.2e, so far +%.6f after %.2e cells\n' % (int(round(eta * 1e6)) * 0 + (30000 if eta < 0.04 else 0) + (20000 if eta < 0.025 else 0) + n, r[1][0], r[1][1], r[1][2], eta, r[2], r[3], ti, tc))
print('%d steps at the width %g, %d of them with O1; expected gain over the lines at 0.045: +%.6f after %.2e cells' % (n, eta, on, ti, tc))
