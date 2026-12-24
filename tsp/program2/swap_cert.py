# Second, independent certificate of the period-3 swap saving (NOTE.md, section 1b), written from the NOTE text only.
# Different scheme from theirs (the first program integrates z first, then 2D Jensen/triangle rule in the lateral plane):
#   F(d; w) = E[ |v| ; weight w ],  v = (X, Y, Z),  X ~ T_dx, Y ~ T_dy (triangular, independent), Z with weight w(z)
#   (F1: w = lam e^{-lam z} on a bin;  F2: w = lam^2 e^{-lam z} len(z), the density of g+g' on {g in b, g' in b'}).
#   phi(v) = |v| is jointly convex, so on every product cell of a tensor grid in (x, y, z):
#     LOWER (Jensen):  int_cell phi dmu >= mu(cell) phi(centroid(cell))            -> used for F1 (enters G with +)
#     UPPER (separately convex => phi <= its multilinear interpolant on each box) -> E[phi] <= sum_nodes phi(node) Hx Hy Hz,
#           with H = expected hat functions (1D, exact)                           -> used for F2 (enters G with -)
#   Tail z > ZM: dropped for the lower bound (phi >= 0); for the upper bound E[(rmax + z); z > ZM] in closed form.
# 1D masses/moments: lateral exactly in rationals, z in arb (prec 120); converted to doubles (rel. err <= 2^-52).
# Float sums of <= 1e6 nonnegative terms: relative error <= 1.2e-10 (Higham, any order); centroid rounding costs
#   <= 1e-15 per unit mass (phi is 1-Lipschitz).  Safety: LB*(1-1e-9) - 1e-15, UB*(1+1e-9) + 1e-15.
# Aggregation: exact integer multiplicities of every table entry over the chosen set A, then one arb sum.
# Usage: python3 swap_cert.py a_num/a_den m NL   (NL = lateral pieces per half-triangle)
import sys, itertools, numpy as np
from fractions import Fraction as Fr
from flint import arb, ctx
ctx.prec = 120
a = Fr(sys.argv[1]); m = int(sys.argv[2]); NL = int(sys.argv[3])
lam = a * a; h = a / m; LA = arb(lam.numerator) / lam.denominator
EDG = [Fr(0), Fr(12, 100), Fr(30, 100), Fr(60, 100), Fr(1), Fr(18, 10)]          # bin edges times lam; last bin unbounded
NB = 6; ZMT = 30                                                                   # z cut at 30/lam
def A_(fr): return arb(fr.numerator) / fr.denominator
# ---------------- lateral 1D data for offset d (cells): T density on [dh-h, dh+h] ----------------
def lateral(d):
    nodes = [ (d - 1) * h + h * Fr(i, NL) for i in range(2 * NL + 1) ]
    def dens(s): return (h - abs(s - d * h)) / (h * h)
    M, C, H = [], [], [Fr(0)] * (2 * NL + 1)
    for i in range(2 * NL):
        u, v = nodes[i], nodes[i + 1]; fu, fv = dens(u), dens(v)            # linear on the piece
        mass = (fu + fv) * (v - u) / 2
        mom = (v - u) * (fu * (2 * u + v) + fv * (u + 2 * v)) / 6
        c = mom / mass; M.append(mass); C.append(c)
        H[i] += mass * (v - c) / (v - u); H[i + 1] += mass * (c - u) / (v - u)
    return np.array([float(x) for x in nodes]), np.array([float(x) for x in M]), np.array([float(x) for x in C]), np.array([float(x) for x in H])
LAT = [lateral(d) for d in range(m)]
# ---------------- z 1D data ----------------
def I0(u, v):   # int_u^v lam e^{-lam z}
    return (-LA * u).exp() - ((-LA * v).exp() if v is not None else 0)
def I1(u, v):   # int z lam e^{-lam z}
    g = lambda z: (z + 1 / LA) * (-LA * z).exp()
    return g(u) - (g(v) if v is not None else 0)
def I2(u, v):
    g = lambda z: (z * z + 2 * z / LA + 2 / (LA * LA)) * (-LA * z).exp()
    return g(u) - (g(v) if v is not None else 0)
def pieces(lo_t, hi_t):           # breakpoints in units of 1/lam (Fractions): width <= 0.01 below 4, 0.1 below 12, 0.5 beyond
    pts = [lo_t]; x = lo_t
    while x < hi_t:
        st = Fr(1, 100) if x < 4 else (Fr(1, 10) if x < 12 else Fr(1, 2))
        x = min(hi_t, x + st); pts.append(x)
    return pts
def zdata(segs, tail_lin):
    """segs: list of (u_t, v_t, alpha, beta) in units of 1/lam, weight lam^k e^{-lam z}(alpha + beta z) given as
       arb-callable: mass = int w, mom = int z w.  tail_lin: (alpha, beta) for z > ZM or None (no tail)."""
    nodes, M, C, H = [], [], [], {}
    for (ut, vt, al, be) in segs:
        pts = pieces(ut, vt)
        for i in range(len(pts) - 1):
            u, v = A_(pts[i] / lam), A_(pts[i + 1] / lam)
            mass = al * I0(u, v) + be * I1(u, v); mom = al * I1(u, v) + be * I2(u, v)
            c = mom / mass; uf, vf = pts[i] / lam, pts[i + 1] / lam
            M.append(mass); C.append(c)
            H[uf] = H.get(uf, arb(0)) + mass * (A_(vf) - c) / A_(vf - uf); H[vf] = H.get(vf, arb(0)) + mass * (c - A_(uf)) / A_(vf - uf)
    keys = sorted(H)
    tail = None
    if tail_lin is not None:
        al, be = tail_lin; u = A_(Fr(ZMT) / lam)
        tail = (al * I0(u, None) + be * I1(u, None), al * I1(u, None) + be * I2(u, None))   # (mass, first moment)
    f = lambda x: float(x.mid())
    for x in M + C + [H[k] for k in keys]: assert x.rad() < 1e-25 * (1 + abs(float(x.mid())))
    return (np.array([float(k) for k in keys]), np.array([f(x) for x in M]), np.array([f(x) for x in C]),
            np.array([f(H[k]) for k in keys]), None if tail is None else (float(tail[0].upper()) * (1 + 1e-12), float(tail[1].upper()) * (1 + 1e-12)))
LO = EDG; HI = EDG[1:] + [None]
def F1z(b):
    ut, vt = LO[b], (HI[b] if HI[b] is not None else Fr(ZMT))
    return zdata([(ut, vt, arb(1), arb(0))], (arb(1), arb(0)) if HI[b] is None else None)
def F2z(b, bp):
    # density of g+g' on {g in b, g' in b'}: lam^2 e^{-lam z} len(z), len = |[max(lo, z-hi'), min(hi, z-lo')]|^+
    lo, hi, lop, hip = LO[b], HI[b], LO[bp], HI[bp]
    kinks = sorted(set([lo + lop] + [x for x in ([lo + hip] if hip is not None else []) + ([hi + lop] if hi is not None else []) +
                                     ([hi + hip] if (hi is not None and hip is not None) else [])]))
    end = kinks[-1] if (hi is not None and hip is not None) else Fr(ZMT)
    pts = [p for p in kinks if p < end] + [end]
    def lenfun(zt):  # len at z (units 1/lam) as Fraction: linear between kinks
        L = max(lo, zt - hip) if hip is not None else lo
        U = min(hi, zt - lop) if hi is not None else zt - lop
        return max(Fr(0), U - L)
    segs = []
    for i in range(len(pts) - 1):
        u, v = pts[i], pts[i + 1]; lu, lv = lenfun(u), lenfun(v)
        bet = (lv - lu) / (v - u); alp = lu - bet * u            # len(z_t) = alp + bet z_t ; z_t = lam z
        # weight in z: lam^2 e^{-lam z} * (alp + bet lam z)/lam  = lam e^{-lam z} * (alp + bet lam z)
        segs.append((u, v, A_(alp), A_(bet) * LA))
    tail = None
    if end == Fr(ZMT):
        u = Fr(ZMT); lu = lenfun(u); lv = lenfun(u + 1); bet = lv - lu; alp = lu - bet * u
        tail = (A_(alp), A_(bet) * LA)
    return zdata(segs, tail)
# ---------------- tables ----------------
def tables(zd):
    nodes, M, C, H, tail = zd
    lo = np.zeros((m, m)); up = np.zeros((m, m))
    for dx in range(m):
        xn, xM, xC, xH = LAT[dx]
        for dy in range(dx, m):
            yn, yM, yC, yH = LAT[dy]
            # lower: sum Mx My Mz phi(cx, cy, cz)
            r2 = (xC[:, None] ** 2 + yC[None, :] ** 2)
            Wxy = xM[:, None] * yM[None, :]
            L = 0.0; U = 0.0
            for k in range(len(M)):
                L += M[k] * np.sum(Wxy * np.sqrt(r2 + C[k] ** 2))
            r2n = (xn[:, None] ** 2 + yn[None, :] ** 2); Hxy = xH[:, None] * yH[None, :]
            for k in range(len(nodes)):
                U += H[k] * np.sum(Hxy * np.sqrt(r2n + nodes[k] ** 2))
            if tail is not None:
                rmax = float(np.hypot(xn[-1], yn[-1]))
                U += rmax * tail[0] + tail[1]
            lo[dx, dy] = lo[dy, dx] = L * (1 - 1e-9) - 1e-15
            up[dx, dy] = up[dy, dx] = U * (1 + 1e-9) + 1e-15
    return lo, up
import time; t0 = time.time()
F1lo = np.zeros((NB, m, m)); F1up = np.zeros((NB, m, m)); F2lo = np.zeros((NB, NB, m, m)); F2up = np.zeros((NB, NB, m, m))
for b in range(NB):
    F1lo[b], F1up[b] = tables(F1z(b))
for b in range(NB):
    for bp in range(b, NB):
        F2lo[b, bp], F2up[b, bp] = tables(F2z(b, bp)); F2lo[bp, b], F2up[bp, b] = F2lo[b, bp], F2up[b, bp]
print(f"tables done {time.time()-t0:.0f}s; max rel gap F1 {np.max((F1up-F1lo)/F1up):.2e}, F2 {np.max((F2up-F2lo)/F2up):.2e}", flush=True)
# sanity: sum over bins of F1 = E|v| for offsets; compare lower/upper
# ---------------- bin probabilities ----------------
PB = [I0(A_(LO[b] / lam), A_(HI[b] / lam) if HI[b] is not None else None) for b in range(NB)]
Pf = np.array([float(p.mid()) for p in PB])
# ---------------- per-axis keys (|c1-c0|, |c3-c2|, |c2-c0|, |c3-c1|) with multiplicities ----------------
cnt = {}
for c in itertools.product(range(m), repeat=4):
    k = (abs(c[1] - c[0]), abs(c[3] - c[2]), abs(c[2] - c[0]), abs(c[3] - c[1])); cnt[k] = cnt.get(k, 0) + 1
K = np.array(sorted(cnt)); w = np.array([cnt[tuple(k)] for k in K], dtype=np.int64); nk = len(K)
print("axis keys", nk, "sum", w.sum(), flush=True)
W2 = w[:, None] * w[None, :]                                      # int64
idx = [(K[:, i][:, None] * m + K[:, i][None, :]) for i in range(4)]  # flattened (dx, dy) index for each of the 4 distances
C1 = np.zeros((NB, NB, NB, m * m), dtype=np.int64); C2 = np.zeros_like(C1); C3 = np.zeros_like(C1); C4 = np.zeros_like(C1)
nA = 0
for b1, b2, b3 in itertools.product(range(NB), repeat=3):
    V = (F1lo[b1].ravel()[idx[0]] * (Pf[b2] * Pf[b3]) + F1lo[b3].ravel()[idx[1]] * (Pf[b1] * Pf[b2])
         - F2up[b1, b2].ravel()[idx[2]] * Pf[b3] - F2up[b2, b3].ravel()[idx[3]] * Pf[b1])
    msk = V > 0
    if not msk.any(): continue
    Wm = np.where(msk, W2, 0)
    nA += int(Wm.sum())
    for i, C in enumerate((C1, C2, C3, C4)):
        C[b1, b2, b3] += np.rint(np.bincount(idx[i].ravel(), weights=Wm.ravel().astype(np.float64), minlength=m * m)).astype(np.int64)   # integer sums < 2^53: exact
print(f"tuples in A: {nA} of {(m**8)*NB**3}", flush=True)
# exactness of the integer counts: every partial sum < 2^53
assert nA < 2**53
# ---------------- exact aggregation in arb ----------------
S = arb(0)
for b1, b2, b3 in itertools.product(range(NB), repeat=3):
    for e in range(m * m):
        dx, dy = divmod(e, m)
        if C1[b1, b2, b3, e]: S += int(C1[b1, b2, b3, e]) * arb(F1lo[b1, dx, dy]) * PB[b2] * PB[b3]
        if C2[b1, b2, b3, e]: S += int(C2[b1, b2, b3, e]) * arb(F1lo[b3, dx, dy]) * PB[b1] * PB[b2]
        if C3[b1, b2, b3, e]: S -= int(C3[b1, b2, b3, e]) * arb(F2up[b1, b2, dx, dy]) * PB[b3]
        if C4[b1, b2, b3, e]: S -= int(C4[b1, b2, b3, e]) * arb(F2up[b2, b3, dx, dy]) * PB[b1]
S = S / arb(m) ** 8
np.savez(f"swap_tables_m{m}_NL{NL}.npz", F1lo=F1lo, F1up=F1up, F2lo=F2lo, F2up=F2up, Pf=Pf, a=float(a), m=m)
print("E[G 1_A] >= ", S.lower(), "  saving per point >= ", (S / 3).lower(), flush=True)
print(f"time {time.time()-t0:.0f}s")
