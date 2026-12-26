"""Float Monte Carlo of the rejection formula of the dominant corner rule in space (NOTE of the public repository
random-euclidean-constants-3d, steiner/corner, sections 4 and 5), row by row, with EXACT volumes of unions of
three balls. Not a proof. It is the reference against which the certified bounds are measured.
Units: v = 0, b = e1, a = (x, rho, 0), t = |a| < 1.  rej = K2 int rho g1 int 1{row} 1{g(c') > g(c)} Pi dzeta dx drho.
usage: python3 mcf.py N seed [sel]     sel = "P,M": only the blocks of side 1/64 with (7 BX + 13 BR) mod M = 0
options by environment: XZ=exact|formula (default formula), BONF=1 uses the bound without the triple term."""
import sys, os, math
import numpy as np
N = int(sys.argv[1]); seed = int(sys.argv[2]); SEL = sys.argv[3] if len(sys.argv) > 3 else ''
rng = np.random.default_rng(seed); OM = 4 * math.pi / 3
K2 = 8 * math.pi ** 2 * math.gamma(10 / 3) / 3; K1 = 8 * math.pi ** 2 * math.gamma(7 / 3) / 3
BONF = bool(os.environ.get('BONF'))
from vol import lens3, union3, smt3, pw, pwc

def sample_a(n):
    if SEL:
        P_, M_ = map(int, SEL.split(','))
        if M_ < 0: blocks = [(P_, -M_)]                      # sel "bx,-br": the single block (bx, br) of side 1/64
        else: blocks = [(bx, br) for bx in range(64) for br in range(64) if (7 * bx + 13 * br) % M_ == 0]
        blocks = np.array(blocks); k = rng.integers(0, len(blocks), n)
        x = (blocks[k, 0] + rng.random(n)) / 64 - 0.5; rho = (blocks[k, 1] + rng.random(n)) / 64; area = len(blocks) / 64.0 ** 2
    else:
        x = rng.random(n) - 0.5; rho = rng.random(n); area = 1.0
    t = np.hypot(x, rho); ok = (t < 1) & (t >= 1 / 64) & (x > -t / 2) & (x <= t * t / 2)
    return x, rho, ok, area
def sample_zeta(q, n):
    """mixture: half uniform in the ball of radius 1.6 about q, half uniform in the ball of radius 4.5"""
    R1, R2 = 1.6, 4.5; u = rng.normal(size=(n, 3)); u /= np.linalg.norm(u, axis=1)[:, None]
    big = rng.random(n) < 0.5; s = np.where(big, R2, R1) * rng.random(n) ** (1 / 3)
    dens = 0.5 * (s < R1) / (OM * R1 ** 3) + 0.5 / (OM * R2 ** 3)
    return q + s[:, None] * u, 1.0 / dens

names = ['v->a', 'a->v', 'v->b', 'b->v']
res = {}; main = np.zeros(3); CH = 200000; done = 0
def add(key, val):
    res[key] = res.get(key, 0.0) + val
while done < N:
    n = min(CH, N - done); done += n
    x, rho, ok, area = sample_a(n); x, rho = x[ok], rho[ok]; m = len(x)
    t = np.hypot(x, rho); g1 = t + 1 - np.sqrt(t * t - x + 1 + math.sqrt(3) * rho); pos = g1 > 0
    x, rho, t, g1 = x[pos], rho[pos], t[pos], g1[pos]; m = len(x)
    v = np.zeros((m, 3)); a = np.stack([x, rho, np.zeros(m)], 1); b = np.zeros((m, 3)); b[:, 0] = 1
    one = np.ones(m); sig = np.linalg.norm(a - b, axis=1)
    V1 = OM * (t ** 3 + 1) - lens3(t, one, sig); V2 = OM * (t ** 3 + 1) - lens3(t, one, one); V3 = 2 * OM - lens3(one, one, t)
    V2p = union3(v, t, b, one, a, t); V3p = union3(v, one, a, one, b, one)
    XN2 = V2p - V2; XN3 = V3p - V3
    wa = area * rho * g1 / N
    for j, val in enumerate((V1 ** (-7 / 3), V2 ** (-7 / 3) - V2p ** (-7 / 3), V3 ** (-7 / 3) - V3p ** (-7 / 3))): main[j] += K1 * (wa * val).sum()
    for fr, (q, p, o) in enumerate(((v, a, b), (a, v, b), (v, b, a), (b, v, a))):
        z, wz = sample_zeta(q, m); w = K2 * wa * wz
        r = np.linalg.norm(z - q, axis=1); dv = np.linalg.norm(z, axis=1); da = np.linalg.norm(z - a, axis=1); db = np.linalg.norm(z - b, axis=1)
        dp = np.linalg.norm(z - p, axis=1); do = np.linalg.norm(z - o, axis=1); L = np.linalg.norm(p - q, axis=1)
        gp = L + r - smt3(q, p, z); conf = gp > g1
        IN = (dp >= r) & (do >= r)
        out1 = (da >= t) & (db >= 1); out2 = (dv >= t) & (db >= 1); out3 = (dv >= 1) & (da >= 1)
        def acc(key, mask, val):
            if mask.any(): add(key, (w[mask] * val).sum())
        # ---------- E1 ----------
        mk = conf & out1 & IN
        if mk.any(): acc((fr, 0, 'IN'), mk, pw(union3(a[mk], t[mk], b[mk], one[mk], z[mk], r[mk], BONF)))
        if fr in (0, 2):                                     # OUT and not IN at v: r < t
            mk = conf & out1 & (r < t)
            if mk.any():
                W = union3(a[mk], t[mk], b[mk], one[mk], v[mk], r[mk], BONF); free = IN[mk]
                acc((fr, 0, 'OUT'), mk, np.where(free, pwc(W, (11 / 16) * OM * r[mk] ** 3), pw(W)))
        if fr in (0, 1):                                     # CUT and not IN: L = t < r < 1, |z - p| >= r
            mk = conf & out1 & (r > t) & (r < 1) & (dp >= r)
            if mk.any():
                W = union3(v[mk], r[mk], a[mk], r[mk], b[mk], one[mk], BONF); free = do[mk] >= r[mk]
                acc((fr, 0, 'CUT'), mk, np.where(free, pwc(W, (11 / 16) * OM * r[mk] ** 3), pw(W)))
        # ---------- E2 ----------
        mk = conf & out2 & IN
        if mk.any():
            W = union3(v[mk], t[mk], b[mk], one[mk], z[mk], r[mk], BONF); inN = da[mk] < t[mk]
            acc((fr, 1, 'IN'), mk, np.where(inN, pw(W), pwc(W, XN2[mk])))
        if fr == 1:                                          # OUT and not IN at a: r < t (then z is in N)
            mk = conf & out2 & (r < t)
            if mk.any():
                W = union3(v[mk], t[mk], b[mk], one[mk], a[mk], r[mk], BONF); free = IN[mk]
                acc((fr, 1, 'OUT'), mk, np.where(free, pwc(W, (11 / 16) * OM * r[mk] ** 3), pw(W)))
        # ---------- E3 ----------
        if fr in (0, 1):
            mk = conf & out3 & IN
            if mk.any():
                W = union3(v[mk], one[mk], a[mk], one[mk], z[mk], r[mk], BONF); inN = db[mk] < 1
                acc((fr, 2, 'IN'), mk, np.where(inN, pw(W), pwc(W, XN3[mk])))
        if fr == 3:                                          # OUT at b: r < 1, v and a at distance >= 1 from z
            mk = conf & out3 & (r < 1)
            if mk.any():
                # four unit balls: |U3'| + |B(z,1) minus U3'|, the second by 400 random points of B(z,1)
                idx = np.nonzero(mk)[0]
                if len(idx) > 4000: sub = rng.choice(idx, 4000, replace=False); fac = len(idx) / 4000.0
                else: sub = idx; fac = 1.0
                pts = rng.normal(size=(len(sub), 400, 3)); pts /= np.linalg.norm(pts, axis=2)[:, :, None]; pts *= rng.random((len(sub), 400, 1)) ** (1 / 3)
                pts += z[sub][:, None, :]
                outside = (np.linalg.norm(pts, axis=2) >= 1) & (np.linalg.norm(pts - a[sub][:, None, :], axis=2) >= 1) & (np.linalg.norm(pts - b[sub][:, None, :], axis=2) >= 1)
                W = V3p[sub] + OM * outside.mean(1)
                add((fr, 2, 'OUT'), fac * (w[sub] * pw(W)).sum())
print('samples %d, seed %d, selection "%s", %s' % (N, seed, SEL, 'bound without the triple term' if BONF else 'exact volumes'))
print('main: E1 %.7f E2 %.7f E3 %.7f sum %.7f' % (main[0], main[1], main[2], main.sum()))
tot = np.zeros(3)
for fr in range(4):
    row = []
    for j in range(3):
        parts = {k: res.get((fr, j, k), 0.0) for k in ('IN', 'OUT', 'CUT')}; s = sum(parts.values()); tot[j] += s
        row.append('E%d %.7f (IN %.7f OUT %.7f CUT %.7f)' % (j + 1, s, parts['IN'], parts['OUT'], parts['CUT']))
    print('frame %s: %s' % (names[fr], ' | '.join(row)))
print('rejection: E1 %.7f E2 %.7f E3 %.7f sum %.7f' % (tot[0], tot[1], tot[2], tot.sum()))
