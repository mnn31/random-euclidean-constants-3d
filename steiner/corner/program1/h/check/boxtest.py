"""Soundness test of the box routines of rej3h.c (float, not a proof). For random cells, frames and boxes, and random
points (a, zeta) of cell x box, with exact volumes at the point:
  (1) every row whose conditions hold at the point is possible on the box;
  (2) if the box says "extra void for sure" for a row, the condition for the extra void holds at the point;
  (3) the void volume at the point is at least W + KL (r - r_lo), in both forms (own and inherited triple terms);
  (4) the extra void X of the box is at least the extra void at the point.
Row 6 (four balls) is tested for (1) only.
  python3 boxtest.py make NB seed n > boxes.txt            (NB = cells per unit length of the main file)
  python3 boxtest.py cmp NB boxes.txt probe.out seed k     (k points per box)"""
import sys, math
import numpy as np
sys.path.insert(0, sys.path[0] + '/..')
from vol import lens3, union3, OM
NT = 16384; NB = int(sys.argv[2])
def point(x, rho, fr, r_, th, ph):
    """rows at one point: dict k -> (W, cutcondition, X); r_ in units of L"""
    t = math.hypot(x, rho); v = np.zeros(3); a = np.array([x, rho, 0.0]); b = np.array([1.0, 0, 0])
    q, p, o = ((v, a, b), (a, v, b), (v, b, a), (b, v, a))[fr]
    L = np.linalg.norm(p - q); e = (p - q) / L; f1 = (o - q) - ((o - q) @ e) * e; f1 /= np.linalg.norm(f1)
    if fr < 2: f1 = -f1
    e3 = np.array([0, 0, 1.0])
    z = q + L * r_ * (math.cos(th) * e + math.sin(th) * math.cos(ph) * f1 + math.sin(th) * math.sin(ph) * e3)
    r = L * r_; dv = np.linalg.norm(z); da = np.linalg.norm(z - a); db = np.linalg.norm(z - b); dp = np.linalg.norm(z - p); do = np.linalg.norm(z - o)
    one = lambda u: np.array([u], dtype=float); A = lambda u: u[None, :]
    U = lambda c1, r1, c2, r2, c3, r3: union3(A(c1), one(r1), A(c2), one(r2), A(c3), one(r3))[0]
    V2 = OM * (t ** 3 + 1) - lens3(one(t), one(1), one(1))[0]; V3 = 2 * OM - lens3(one(1), one(1), one(t))[0]
    IN = dp >= r and do >= r; xz = (11 / 16) * OM * r ** 3; Q = {}
    if da >= t and db >= 1:
        if IN: Q[0] = (U(a, t, b, 1, z, r), False, 0)
        if fr in (0, 2) and r < t: Q[1] = (U(a, t, b, 1, v, r), IN, xz)
        if fr in (0, 1) and t < r <= 1 and dp >= r: Q[2] = (U(v, r, a, r, b, 1), do >= r, xz)
    if dv >= t and db >= 1:
        if IN: Q[3] = (U(v, t, b, 1, z, r), da >= t, U(v, t, b, 1, a, t) - V2)
        if fr == 1 and r < t: Q[4] = (U(v, t, b, 1, a, r), IN, xz)
    if dv >= 1 and da >= 1:
        if IN and fr in (0, 1): Q[5] = (U(v, 1, a, 1, z, r), db >= 1, U(v, 1, a, 1, b, 1) - V3)
        if fr == 3 and r < 1: Q[6] = (None, False, 0)
    return Q
if sys.argv[1] == 'make':
    rng = np.random.default_rng(int(sys.argv[3])); n = int(sys.argv[4]); i = 0
    while i < n:
        bx = int(rng.integers(NB // 4, NB)); br = int(rng.integers(1, NB)); x = (bx + 0.5) / NB - 0.5; rho = (br + 0.5) / NB; t = math.hypot(x, rho)
        if not (t < 0.98 and t > 0.05 and x > -t / 2 + 0.03 and x < t * t / 2 - 0.03): continue
        fr = int(rng.integers(0, 4)); size = 10 ** rng.uniform(-2.7, -0.5)
        r0 = rng.uniform(0.02, 2.0) if rng.random() < 0.8 else rng.uniform(0.02, 1.0) * rng.random()
        sr = size * rng.uniform(0.3, 1); wt = max(4, int(size * NT * rng.uniform(0.3, 1))); wp = max(4, int(size * NT * rng.uniform(0.3, 1)))
        kt0 = int(rng.integers(0, NT - wt)); kp0 = int(rng.integers(0, NT - wp))
        print(i, fr, bx, br, '%.17g %.17g' % (r0, sr), kt0, kt0 + wt, kp0, kp0 + wp); i += 1
else:
    P = {}
    for l in open(sys.argv[4]):
        f = l.split(); i = int(f[1]); k = int(f[2]); P.setdefault(i, {})
        if k >= 0: P[i][k] = [float(u) for u in f[3:]]
    rng = np.random.default_rng(int(sys.argv[5])); K = int(sys.argv[6])
    cnt = [0] * 5; bad = [0] * 5; slack = [[], []]; grow = 0
    def report(kind, msg):
        bad[kind] += 1
        if bad[kind] <= 4: print('VIOLATION (%d): %s' % (kind, msg))
    for l in open(sys.argv[3]):
        f = l.split(); i = int(f[0])
        if i not in P: continue
        fr, bx, br = int(f[1]), int(f[2]), int(f[3]); r0, sr = float(f[4]), float(f[5]); kt0, kt1, kp0, kp1 = map(int, f[6:10])
        for kk in range(K):
            x = (bx + rng.random()) / NB - 0.5; rho = (br + rng.random()) / NB; t = math.hypot(x, rho)
            if not (t < 1 and x > -t / 2 and x <= t * t / 2): continue
            r_ = r0 + sr * rng.random(); th = 2 * math.pi / 3 * (kt0 + (kt1 - kt0) * rng.random()) / NT; ph = math.pi * (kp0 + (kp1 - kp0) * rng.random()) / NT
            Q = point(x, rho, fr, r_, th, ph); where = 'box %d frame %d cell %d %d x %.5f rho %.5f r %.5f th %.5f ph %.5f' % (i, fr, bx, br, x, rho, r_, th, ph)
            for k, (W, cutc, X) in Q.items():
                cnt[1] += 1
                if k not in P[i]: report(1, 'row %d holds at the point, not possible on the box; %s' % (k, where)); continue
                cut, W0, KL0, X0, W1, KL1 = P[i][k][:6]
                if k == 6: continue
                if cut:
                    cnt[2] += 1
                    if not cutc: report(2, 'row %d: extra void claimed, fails at the point; %s' % (k, where))
                    cnt[4] += 1
                    if X0 < X * (1 - 1e-9): report(4, 'row %d: X %.9g below %.9g; %s' % (k, X0, X, where))
                for m, (Wb, KLb) in enumerate(((W0, KL0), (W1, KL1))):
                    cnt[3] += 1; bound = Wb + KLb * (r_ - r0)
                    if bound > W * (1 + 1e-9): report(3, 'row %d form %d: bound %.9g above the volume %.9g (W %.9g, growth %.4g); %s' % (k, m, bound, W, Wb, KLb, where))
                    else: slack[m].append(W / bound)
                if KL0 > 0: grow += 1
    print('%d boxes; tests: rows %d, extra void flag %d, volume %d (with a positive growth bound %d), X %d' % (len(P), cnt[1], cnt[2], cnt[3], grow, cnt[4]))
    print('violations: rows %d, extra void flag %d, volume %d, X %d' % (bad[1], bad[2], bad[3], bad[4]))
    for m, name in ((0, 'own triple terms'), (1, 'inherited triple terms')):
        u = np.array(slack[m]) if slack[m] else np.array([1.0]); print('%s: volume / bound min %.6f median %.4f' % (name, u.min(), np.median(u)))
