# Fit the table of ball counts on the formula itself (no torus): maximise
#     2 sum_c pi_c f_c  -  sum over class pairs of phi_cc'(f_c + f_c')  -  T(f)
# phi_cc' = pair penalty of the pairs that are not two points of one closed triple (convex, piecewise linear: chords),
# T(f) = closed triples, sum of the two largest positive excesses of the three edges = max(0, z1, z2, z3, z1+z2, z1+z3, z2+z3)
# (convex; handled by cutting planes).  All coefficients are Poisson probabilities computed as in formula.py.
# usage: fitformula.py K rlo rhi H MS out.json [start.json]     radii = linspace(rlo, rhi, K) or a comma list in rlo with rhi = '-'
import sys, os, json, math, itertools, time, numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
T0 = time.time()
K = int(sys.argv[1])
rho = np.array([float(x) for x in sys.argv[2].split(',')]) if sys.argv[3] == '-' else np.round(np.linspace(float(sys.argv[2]), float(sys.argv[3]), K), 4)
H = float(sys.argv[4]); MS = int(sys.argv[5]); OUT = sys.argv[6]; NG = 48; FMAX = 0.8; SMAX = 2*FMAX; assert len(rho) == K
OM = 4*math.pi/3
states = [()] + [t for n in (1, 2, 3) for t in itertools.combinations_with_replacement(range(1, K+1), n)]
sid = {t: i for i, t in enumerate(states)}; S = len(states)
def add(t, a, n): return t if a == K+1 else tuple(sorted(t + (a,)*n))[:3]
Tm = np.zeros((K+2, 4, S), dtype=int)
for a in range(1, K+2):
    for n in range(4):
        for i, t in enumerate(states): Tm[a, n, i] = sid[add(t, a, n)]
cls = [tuple(list(t) + [K+1]*(3-len(t))) for t in states]; cid = np.zeros((K+2, K+2, K+2), dtype=int) - 1
for i, c in enumerate(cls): cid[c] = i
def pois4(v):
    e = np.exp(-v); return [e, v*e, v*v*e/2, -np.expm1(-v) - v*e - v*v*e/2]
# ---- pi_c
p = np.zeros(S); p[0] = 1.0; r0 = np.concatenate([[0.0], rho])
for a in range(1, K+1):
    q = np.zeros(S); P4 = pois4(OM*(r0[a]**3 - r0[a-1]**3))
    for n in range(4): np.add.at(q, Tm[a, n], P4[n]*p)
    p = q
pi = p
# ---- cells: every radius is an edge; s nodes = MS midpoints per cell
ed = [0.0]
for hi in [x for x in rho if x < SMAX] + [SMAX]:
    k = int(math.ceil((hi - ed[-1])/H - 1e-9)); ed += list(ed[-1] + (hi - ed[-1])*np.arange(1, k+1)/k)
ed = np.array(ed); N = len(ed) - 1; mid_ = (ed[:-1] + ed[1:])/2; wid = ed[1:] - ed[:-1]
ss = (ed[:-1, None] + wid[:, None]*(np.arange(MS) + 0.5)[None, :]/MS).ravel(); ww = np.repeat(wid/MS, MS); n = len(ss)
def lens(r1, r2, d):
    if r1 == 0 or r2 == 0: return np.zeros_like(d)
    out = np.where(d <= abs(r1 - r2), OM*min(r1, r2)**3, 0.0); m = (d > abs(r1 - r2)) & (d < r1 + r2)
    c = d[m]; out[m] = math.pi*(r1 + r2 - c)**2*(c*c + 2*c*(r1 + r2) - 3*(r1 - r2)**2)/(12*c)
    return out
I = np.zeros((K+2, K+2, n))
for a in range(1, K+1):
    I[a, K+1] = OM*rho[a-1]**3; I[K+1, a] = OM*rho[a-1]**3
    for b in range(1, K+1): I[a, b] = lens(rho[a-1], rho[b-1], ss)
Mats = np.zeros((K+2, 4, S, S))
for a in range(1, K+2):
    for k in range(4): Mats[a, k, Tm[a, k], np.arange(S)] = 1.0
shs = np.searchsorted(rho, ss, side='left') + 1
J = np.zeros((n, S, S))
for i in range(n):
    st = sid[add((), shs[i], 1)]; J[i, st, st] = 1.0
for a in range(1, K+2):
    for b in range(1, K+2):
        if a == K+1 and b == K+1: continue
        V = np.maximum(I[a, b] - I[a-1, b] - I[a, b-1] + I[a-1, b-1], 0.0)
        if V.max() == 0: continue
        P4 = pois4(V); new = np.zeros_like(J)
        for k in range(4): new += P4[k][:, None, None]*(Mats[a, k] @ J @ Mats[b, k].T)
        J = new
iu, ju = np.triu_indices(S); NP = len(iu); pid = np.zeros((S, S), dtype=int); pid[iu, ju] = np.arange(NP); pid[ju, iu] = np.arange(NP)
Dtot = (2*math.pi*ss*ss*ww)[:, None]*(J[:, iu, ju] + J[:, ju, iu])       # (n, NP): for i < j both orders, for i = j twice J_ii: with the factor 1/2 of the pair sum
Dtot[:, iu == ju] *= 0.5
Dtot = Dtot.T.copy(); del J
print("K %d radii %s; classes %d, class pairs %d, s nodes %d   (%.0f s)" % (K, list(rho), S, NP, n, time.time()-T0), flush=True)
# ---- closed triples: configurations (triangle cell, shells of the three outside distances)
gx, gw = np.polynomial.legendre.leggauss(NG)
def lens3(r1, r2, d):
    out = np.zeros(np.broadcast(r1, r2, d).shape); r1, r2, d = np.broadcast_arrays(r1, r2, d)
    ins = d <= np.abs(r1 - r2); m = ~ins & (d < r1 + r2); out[ins] = OM*np.minimum(r1, r2)[ins]**3
    a, b, c = r1[m], r2[m], d[m]; out[m] = math.pi*(a + b - c)**2*(c*c + 2*c*(a + b) - 3*(a - b)**2)/(12*c)
    return out
def lens2(a2, b2, w):
    a2 = np.maximum(a2, 0); b2 = np.maximum(b2, 0); a = np.sqrt(a2); b = np.sqrt(b2); out = np.zeros(a.shape)
    ins = w <= np.abs(a - b); m = ~ins & (w < a + b); out[ins] = math.pi*np.minimum(a2, b2)[ins]
    A, B, W, A2, B2 = a[m], b[m], w[m], a2[m], b2[m]
    c1 = np.clip((W*W + A2 - B2)/(2*W*A), -1, 1); c2 = np.clip((W*W + B2 - A2)/(2*W*B), -1, 1)
    out[m] = A2*np.arccos(c1) + B2*np.arccos(c2) - 0.5*np.sqrt(np.maximum((-W + A + B)*(W + A - B)*(W - A + B)*(W + A + B), 0))
    return out
def triple(d12, s3, w3, r1, r2, r3):
    lo = np.maximum(np.maximum(-r1, d12 - r2), s3 - r3); hi = np.minimum(np.minimum(r1, d12 + r2), s3 + r3); ok = hi > lo; out = np.zeros(lo.shape)
    if ok.any():
        lo, hi = lo[ok], hi[ok]; s = (lo + hi)[:, None]/2 + (hi - lo)[:, None]/2*gx[None, :]
        a2 = np.minimum(r1[ok, None]**2 - s*s, r2[ok, None]**2 - (s - d12[ok, None])**2); b2 = r3[ok, None]**2 - (s - s3[ok, None])**2
        out[ok] = (lens2(a2, b2, np.broadcast_to(w3[ok, None], s.shape))*gw[None, :]).sum(1)*(hi - lo)/2
    return out
def union3(a, b, c, rA, rB, rC):
    x = (b*b + c*c - a*a)/(2*c); y = np.sqrt(np.maximum(b*b - x*x, 0))
    return OM*(rA**3 + rB**3 + rC**3) - lens3(rA, rB, c) - lens3(rA, rC, b) - lens3(rB, rC, a) + triple(c, x, y, rA, rB, rC)
sub = (np.arange(8) + 0.5)/8
def frac(i, j, k):
    if ed[k+1] <= ed[i] + ed[j] and ed[j+1] <= ed[i] + ed[k] and ed[i+1] <= ed[j] + ed[k]: return 1.0
    A = (ed[i] + wid[i]*sub)[:, None, None]; B = (ed[j] + wid[j]*sub)[None, :, None]; C = (ed[k] + wid[k]*sub)[None, None, :]
    return float(((C <= A + B) & (B <= A + C) & (A <= B + C)).mean())
tri = []; wt = []
for i in range(N):
    for j in range(i, N):
        for k in range(j, N):
            if ed[k] >= ed[i+1] + ed[j+1]: break
            mult = 6 if (i < j < k) else (1 if i == j == k else 3)
            tri.append((i, j, k)); wt.append(frac(i, j, k)*mult/6.0*wid[i]*wid[j]*wid[k])
tri = np.array(tri); wt = np.array(wt); a_, b_, c_ = [mid_[tri[:, q]] for q in range(3)]
big = np.exp(-union3(a_, b_, c_, c_, c_, b_)) > 1e-12
tri, wt, a_, b_, c_ = tri[big], wt[big], a_[big], b_[big], c_[big]
sa, sb, sc = [np.searchsorted(rho, x, side='left') + 1 for x in (a_, b_, c_)]
r1 = np.concatenate([[0.0], rho]); nt = len(a_); CH = 100; tt = np.arange(1, K+2)
cw = []; cA = []; cB = []; cC = []; ca = []; cb = []; cc_ = []; cell = []; lost = 0.0
for lo in range(0, nt, CH):
    sl = slice(lo, lo + CH); a, b, c = a_[sl], b_[sl], c_[sl]; m = len(a)
    thA = np.maximum(c[:, None], r1[None, :]); thC = np.maximum(b[:, None], r1[None, :]); sh = (m, K+1, K+1, K+1)
    rA = np.broadcast_to(thA[:, :, None, None], sh).ravel(); rB = np.broadcast_to(thA[:, None, :, None], sh).ravel(); rC = np.broadcast_to(thC[:, None, None, :], sh).ravel()
    aa = np.broadcast_to(a[:, None, None, None], sh).ravel(); bb = np.broadcast_to(b[:, None, None, None], sh).ravel(); cc = np.broadcast_to(c[:, None, None, None], sh).ravel()
    Q = np.zeros((m, K+2, K+2, K+2)); Q[:, :K+1, :K+1, :K+1] = np.exp(-union3(aa, bb, cc, rA, rB, rC)).reshape(sh)
    P = Q[:, :-1] - Q[:, 1:]; P = P[:, :, :-1] - P[:, :, 1:]; P = P[:, :, :, :-1] - P[:, :, :, 1:]
    w = P*(8*math.pi**2*a*b*c*wt[sl])[:, None, None, None]
    keep = w > 1e-13; lost += float(w[~keep].sum()); q, u, v, x = np.nonzero(keep)
    cw.append(w[keep]); cA.append(cid[sb[sl][q], sc[sl][q], tt[u]]); cB.append(cid[sa[sl][q], sc[sl][q], tt[v]]); cC.append(cid[sa[sl][q], sb[sl][q], tt[x]])
    ca.append(a[q]); cb.append(b[q]); cc_.append(c[q]); cell.append(tri[sl][q])
cw, cA, cB, cC, ca, cb, cc_ = [np.concatenate(x) for x in (cw, cA, cB, cC, ca, cb, cc_)]; cell = np.concatenate(cell)
assert min(cA.min(), cB.min(), cC.min()) >= 0
print("closed triples: %d triangle cells, %d configurations, per point %.6f (dropped %.1e)   (%.0f s)" % (nt, len(cw), cw.sum(), lost, time.time()-T0), flush=True)
# ---- pairs inside closed triples, spread over the s nodes of the cell of the side
Dcl = np.zeros((NP, N))
for X, Y, side in ((cA, cB, 2), (cA, cC, 1), (cB, cC, 0)):          # edge AB has length c (index 2), AC b, BC a
    np.add.at(Dcl, (pid[X, Y], cell[:, side]), cw)
Dnc = Dtot - np.repeat(Dcl/MS, MS, axis=1); neg = float(-Dnc[Dnc < 0].sum()); Dnc = np.maximum(Dnc, 0.0)
print("pair density: total %.5f, inside closed triples %.5f, negative part cut off %.2e" % (Dtot.sum(), Dcl.sum(), neg), flush=True)
def Tfun(f):
    z1 = f[cA] + f[cB] - cc_; z2 = f[cA] + f[cC] - cb; z3 = f[cB] + f[cC] - ca
    Z = np.stack([np.zeros_like(z1), z1, z2, z3, z1 + z2, z1 + z3, z2 + z3]); k = Z.argmax(0); val = float((cw*Z.max(0)).sum())
    nA = np.array([0, 1, 1, 0, 2, 1, 1])[k]; nB = np.array([0, 1, 0, 1, 1, 2, 1])[k]; nC = np.array([0, 0, 1, 1, 1, 1, 2])[k]
    g = np.bincount(cA, cw*nA, S) + np.bincount(cB, cw*nB, S) + np.bincount(cC, cw*nC, S)
    return val, g
def Gfun(f):
    z1 = f[cA] + f[cB] - cc_; z2 = f[cA] + f[cC] - cb; z3 = f[cB] + f[cC] - ca
    return float((cw*np.maximum(np.minimum(np.minimum(z1, z2), z3), 0)).sum())
def pairs(f, D):
    F = f[iu] + f[ju]; return float((D*np.maximum(F[:, None] - ss[None, :], 0)).sum())
def value(f): return 2*float(pi @ f) - pairs(f, Dtot) + Gfun(f)
# ---- chords of phi_nc
Fg = np.linspace(0.0, SMAX, 161); phi = Dnc @ np.maximum(Fg[None, :] - ss[:, None], 0.0)            # (NP, 161)
# Chords through a subset of the grid points of each pair (the piecewise linear interpolant of a convex function lies
# above it, so the model of the pair part is on the safe side): points where the slope passes a multiple of 1/NSEG of
# its final value, and the two ends.
NSEG = int(os.environ.get('NSEG', '24')); dF = Fg[1] - Fg[0]
slg = (phi[:, 1:] - phi[:, :-1])/dF; fin = slg[:, -1]; lev = np.floor(NSEG*slg/np.maximum(fin, 1e-300)[:, None] - 1e-12).astype(int)
sel = np.zeros(phi.shape, dtype=bool); sel[:, 0] = True; sel[:, -1] = True; sel[:, 1:-1] = lev[:, 1:] > lev[:, :-1]
sel[fin <= 1e-12] = False
act = np.nonzero(fin > 1e-12)[0]
def build(sel):
    pr_l = []; sl_l = []; ic_l = []
    for p_ in act:
        j = np.nonzero(sel[p_])[0]; sgm = (phi[p_, j[1:]] - phi[p_, j[:-1]])/(Fg[j[1:]] - Fg[j[:-1]]); keep = sgm > 1e-13
        pr_l.append(np.full(int(keep.sum()), p_)); sl_l.append(sgm[keep]); ic_l.append((phi[p_, j[:-1]] - sgm*Fg[j[:-1]])[keep])
    pr_ = np.concatenate(pr_l); slv = np.concatenate(sl_l); icv = np.concatenate(ic_l); nr = len(pr_)
    rows = np.concatenate([np.arange(nr)]*3); cols = np.concatenate([iu[pr_], ju[pr_], S + pr_]); vals = np.concatenate([slv, slv, -np.ones(nr)])
    A0 = sp.csr_matrix((vals, (rows, cols)), shape=(nr, S + NP + 1)); A0.sum_duplicates(); return A0, -icv
def refine(sel, f):                                # add the two grid points around f_i + f_j for every pair
    j = np.clip(np.floor((f[iu] + f[ju])/dF).astype(int), 0, len(Fg) - 2); sel[act, j[act]] = True; sel[act, j[act] + 1] = True
MR = None
if os.environ.get('MONO'):                         # monotone table: f does not decrease when one of the three shells goes up
    mr = []
    for i, c in enumerate(cls):
        for q in range(3):
            d = list(c); d[q] += 1; d = tuple(sorted(d))
            if d[2] <= K+1 and cid[d] >= 0 and cid[d] != i: mr.append((i, cid[d]))
    mr = sorted(set(mr)); MR = sp.csr_matrix((np.concatenate([np.ones(len(mr)), -np.ones(len(mr))]), (np.concatenate([np.arange(len(mr))]*2), np.array([x for x, _ in mr] + [y for _, y in mr]))), shape=(len(mr), S + NP + 1))
    print("monotone table: %d order relations" % len(mr), flush=True)
obj = np.concatenate([-2*pi, np.ones(NP), [1.0]]); bounds = [(-0.3, FMAX)]*S + [(0, None)]*NP + [(0, None)]
f = np.zeros(S)
if len(sys.argv) > 7:
    st = json.load(open(sys.argv[7])); assert np.allclose(st['rho'], rho)
    for cl, v, _ in st['table']: f[cid[tuple(cl)]] = v
print("start: value %.6f  (2 E f %.6f, pair %.6f, G %.6f)" % (value(f), 2*pi @ f, pairs(f, Dtot), Gfun(f)), flush=True)
cutA = []; cutb = []; best = (-1, None); refine(sel, f)
for it in range(40):
    Tv, g = Tfun(f); v = value(f)
    if v > best[0]: best = (v, f.copy())
    row = np.zeros(S + NP + 1); row[:S] = g; row[-1] = -1.0; cutA.append(row); cutb.append(float(g @ f) - Tv)         # theta >= Tv + g.(f' - f)
    A0, b0 = build(sel); blocks = [A0, sp.csr_matrix(np.array(cutA))] + ([MR] if MR is not None else [])
    A = sp.vstack(blocks, format='csr'); b = np.concatenate([b0, cutb] + ([np.zeros(MR.shape[0])] if MR is not None else []))
    r = linprog(obj, A_ub=A, b_ub=b, bounds=bounds, method='highs-ipm'); assert r.status == 0, r.message
    fn = r.x[:S]; model = -r.fun; vn = value(fn); old = best[0]
    print("it %2d: rows %d, model %.6f, value at the new table %.6f, best so far %.6f, step %.4f   (%.0f s)" % (it, A.shape[0], model, vn, max(best[0], vn), np.abs(fn - f).max(), time.time()-T0), flush=True)
    refine(sel, fn); f = fn
    if it >= 3 and vn < old + 3e-6: break
v = value(f)
if v > best[0]: best = (v, f.copy())
v, f = best
print("RESULT: value %.6f  (2 E f %.6f, pair %.6f, G %.6f; pair part alone %.6f)" % (v, 2*pi @ f, pairs(f, Dtot), Gfun(f), 2*pi @ f - pairs(f, Dtot)))
for nd in (3, 2):
    print("  table rounded to %d decimals: %.6f" % (nd, value(np.round(f, nd))))
rng = np.random.default_rng(1)
for e in (0.002, 0.005, 0.01):
    print("  every entry moved by a random amount up to %.3f: %.6f (worst of 5)" % (e, min(value(f + rng.uniform(-e, e, S)) for _ in range(5))))
json.dump({'rho': [float(x) for x in rho], 'm': 3, 'fit': 'formula', 'value_formula': v,
           'table': [[list(map(int, cls[i])), round(float(f[i]), 6), float(pi[i])] for i in range(S)]}, open(OUT, 'w'), indent=0)
