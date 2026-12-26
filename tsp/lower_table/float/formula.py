# Float value of the count-table bound from the exact Poisson probabilities (no torus, no simulation).
#   value = 2 E f  -  (1/2) int 4 pi s^2 E[(f_0 + f_y - s)_+] ds  +  G
# Class of a point = (s1, s2, s3): shells of its three nearest points; shell k = (rho_{k-1}, rho_k], K+1 = beyond.
# usage: formula.py table.json NS H [NG]     NS = midpoint nodes per panel of s, H = step of the triangle grid
import sys, json, math, itertools, time, numpy as np
T0 = time.time()
tab = json.load(open(sys.argv[1])); rho = np.array(tab['rho']); K = len(rho); NS = int(sys.argv[2]); H = float(sys.argv[3]); NG = int(sys.argv[4]) if len(sys.argv) > 4 else 64
OM = 4*math.pi/3
F = np.zeros((K+2, K+2, K+2))                      # F[s1, s2, s3]; classes not in the table have f = 0
for cl, v, _ in tab['table']: F[cl[0], cl[1], cl[2]] = v
fmax = F.max(); SMAX = 2*fmax

# ---- states: the (at most 3) smallest shells <= K seen so far
states = [()] + [t for n in (1, 2, 3) for t in itertools.combinations_with_replacement(range(1, K+1), n)]
sid = {t: i for i, t in enumerate(states)}; S = len(states)
def add(t, a, n):
    return t if a == K+1 else tuple(sorted(t + (a,)*n))[:3]
Tm = np.zeros((K+2, 4, S), dtype=int)              # Tm[a, n, i] = state after n points in shell a
for a in range(1, K+2):
    for n in range(4):
        for i, t in enumerate(states): Tm[a, n, i] = sid[add(t, a, n)]
fstate = np.array([F[tuple(list(t) + [K+1]*(3-len(t)))] for t in states])       # f of the final state
def pois4(v):                                      # P(N = 0), P(1), P(2), P(>= 3) for N ~ Poisson(v)
    e = np.exp(-v); return [e, v*e, v*v*e/2, -np.expm1(-v) - v*e - v*v*e/2]

# ---- 2 E f
p = np.zeros(S); p[0] = 1.0; r0 = np.concatenate([[0.0], rho])
for a in range(1, K+1):
    q = np.zeros(S); P4 = pois4(OM*(r0[a]**3 - r0[a-1]**3))
    for n in range(4): np.add.at(q, Tm[a, n], P4[n]*p)
    p = q
Ef = float((p*fstate).sum())
print("classes in the table %d, f max %.4f, states %d;  2 E f = %.6f" % (len(tab['table']), fmax, S, 2*Ef), flush=True)

# ---- pair part
def lens(r1, r2, d):                               # volume of B(0, r1) n B(y, r2), |y| = d (arrays in d)
    if r1 == 0 or r2 == 0: return np.zeros_like(d)
    out = np.where(d <= abs(r1 - r2), OM*min(r1, r2)**3, 0.0); mid = (d > abs(r1 - r2)) & (d < r1 + r2)
    c = d[mid]; out[mid] = math.pi*(r1 + r2 - c)**2*(c*c + 2*c*(r1 + r2) - 3*(r1 - r2)**2)/(12*c)
    return out
brk = sorted(set([0.0, SMAX] + [x for x in list(rho) + [abs(a-b) for a in rho for b in rho] + [a+b for a in rho for b in rho] if 0 < x < SMAX]))
ss = np.concatenate([lo + (np.arange(NS) + 0.5)*(hi - lo)/NS for lo, hi in zip(brk[:-1], brk[1:])])
ww = np.concatenate([np.full(NS, (hi - lo)/NS) for lo, hi in zip(brk[:-1], brk[1:])]); n = len(ss)
I = np.zeros((K+2, K+2, n))                        # I[a, b] = vol(B(0, rho_a) n B(y, rho_b)), rho_{K+1} = infinity
for a in range(1, K+1):
    I[a, K+1] = OM*rho[a-1]**3; I[K+1, a] = OM*rho[a-1]**3
    for b in range(1, K+1): I[a, b] = lens(rho[a-1], rho[b-1], ss)
Mats = np.zeros((K+2, 4, S, S))
for a in range(1, K+2):
    for k in range(4): Mats[a, k, Tm[a, k], np.arange(S)] = 1.0
shs = np.searchsorted(rho, ss, side='left') + 1    # shell of the distance s itself
J = np.zeros((n, S, S))
for i in range(n):
    st = sid[add((), shs[i], 1)]; J[i, st, st] = 1.0     # each of the two points sees the other
for a in range(1, K+2):
    for b in range(1, K+2):
        if a == K+1 and b == K+1: continue
        V = np.maximum(I[a, b] - I[a-1, b] - I[a, b-1] + I[a-1, b-1], 0.0)
        if V.max() == 0: continue
        P4 = pois4(V); new = np.zeros_like(J)
        for k in range(4): new += P4[k][:, None, None]*(Mats[a, k] @ J @ Mats[b, k].T)
        J = new
tot = J.sum((1, 2)); FF = fstate[:, None] + fstate[None, :]
pen = (J*np.maximum(FF[None] - ss[:, None, None], 0.0)).sum((1, 2))
pair = float((0.5*4*math.pi*ss*ss*pen*ww).sum())
print("pair part: %d nodes in %d panels, total probability in [%.12f, %.12f]; penalty = %.6f   (%.0f s)" % (n, len(brk)-1, tot.min(), tot.max(), pair, time.time()-T0), flush=True)

# ---- closed triples
gx, gw = np.polynomial.legendre.leggauss(NG)
def lens3(r1, r2, d):
    out = np.zeros(np.broadcast(r1, r2, d).shape); r1, r2, d = np.broadcast_arrays(r1, r2, d)
    ins = d <= np.abs(r1 - r2); mid = ~ins & (d < r1 + r2)
    out[ins] = OM*np.minimum(r1, r2)[ins]**3
    a, b, c = r1[mid], r2[mid], d[mid]; out[mid] = math.pi*(a + b - c)**2*(c*c + 2*c*(a + b) - 3*(a - b)**2)/(12*c)
    return out
def lens2(a2, b2, w):                              # area of the intersection of two discs (squared radii, distance)
    a2 = np.maximum(a2, 0); b2 = np.maximum(b2, 0); a = np.sqrt(a2); b = np.sqrt(b2); out = np.zeros(a.shape)
    ins = w <= np.abs(a - b); mid = ~ins & (w < a + b)
    out[ins] = math.pi*np.minimum(a2, b2)[ins]
    A, B, W, A2, B2 = a[mid], b[mid], w[mid], a2[mid], b2[mid]
    c1 = np.clip((W*W + A2 - B2)/(2*W*A), -1, 1); c2 = np.clip((W*W + B2 - A2)/(2*W*B), -1, 1)
    kk = np.sqrt(np.maximum((-W + A + B)*(W + A - B)*(W - A + B)*(W + A + B), 0))
    out[mid] = A2*np.arccos(c1) + B2*np.arccos(c2) - 0.5*kk
    return out
def triple(d12, s3, w3, r1, r2, r3):               # centres (0,0,0), (d12,0,0), (s3,w3,0); slices along the first axis
    lo = np.maximum(np.maximum(-r1, d12 - r2), s3 - r3); hi = np.minimum(np.minimum(r1, d12 + r2), s3 + r3)
    ok = hi > lo; out = np.zeros(lo.shape)
    if ok.any():
        lo, hi = lo[ok], hi[ok]; s = (lo + hi)[:, None]/2 + (hi - lo)[:, None]/2*gx[None, :]
        a2 = np.minimum(r1[ok, None]**2 - s*s, r2[ok, None]**2 - (s - d12[ok, None])**2); b2 = r3[ok, None]**2 - (s - s3[ok, None])**2
        out[ok] = (lens2(a2, b2, np.broadcast_to(w3[ok, None], s.shape))*gw[None, :]).sum(1)*(hi - lo)/2
    return out
def union3(a, b, c, rA, rB, rC):                   # A = (0,0,0), B = (c,0,0), C: |AC| = b, |BC| = a
    x = (b*b + c*c - a*a)/(2*c); y = np.sqrt(np.maximum(b*b - x*x, 0))
    return OM*(rA**3 + rB**3 + rC**3) - lens3(rA, rB, c) - lens3(rA, rC, b) - lens3(rB, rC, a) + triple(c, x, y, rA, rB, rC)
ed = [0.0]                                         # cell edges: every radius is an edge, cells no wider than H
for hi in [x for x in rho if x < SMAX] + [SMAX]:
    k = int(math.ceil((hi - ed[-1])/H - 1e-9)); ed += list(ed[-1] + (hi - ed[-1])*np.arange(1, k+1)/k)
ed = np.array(ed); N = len(ed) - 1; mid_ = (ed[:-1] + ed[1:])/2; wid = ed[1:] - ed[:-1]
sub = (np.arange(8) + 0.5)/8
def frac(i, j, k):                                 # part of the cell where the three triangle inequalities hold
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
tri = np.array(tri); wt = np.array(wt); a_, b_, c_ = [mid_[tri[:, q]] for q in range(3)]      # a <= b <= c
RA, RB, RC = c_, c_, b_                            # A is opposite a (sides b, c), B opposite b (a, c), C opposite c (a, b)
big = np.exp(-union3(a_, b_, c_, RA, RB, RC)) > 1e-12
tri, wt, a_, b_, c_ = tri[big], wt[big], a_[big], b_[big], c_[big]
sa, sb, sc = [np.searchsorted(rho, x, side='left') + 1 for x in (a_, b_, c_)]
G = 0.0; ptot = 0.0; r1 = np.concatenate([[0.0], rho]); nt = len(a_); CH = 150
tt = np.arange(1, K+2)
for lo in range(0, nt, CH):
    sl = slice(lo, lo + CH); a, b, c = a_[sl], b_[sl], c_[sl]; m = len(a)
    thA = np.maximum(c[:, None], r1[None, :]); thB = thA; thC = np.maximum(b[:, None], r1[None, :])     # (m, K+1)
    sh = (m, K+1, K+1, K+1)
    rA = np.broadcast_to(thA[:, :, None, None], sh).ravel(); rB = np.broadcast_to(thB[:, None, :, None], sh).ravel(); rC = np.broadcast_to(thC[:, None, None, :], sh).ravel()
    aa = np.broadcast_to(a[:, None, None, None], sh).ravel(); bb = np.broadcast_to(b[:, None, None, None], sh).ravel(); cc = np.broadcast_to(c[:, None, None, None], sh).ravel()
    Q = np.zeros((m, K+2, K+2, K+2)); Q[:, :K+1, :K+1, :K+1] = np.exp(-union3(aa, bb, cc, rA, rB, rC)).reshape(sh)
    P = Q[:, :-1] - Q[:, 1:]; P = P[:, :, :-1] - P[:, :, 1:]; P = P[:, :, :, :-1] - P[:, :, :, 1:]       # P[t_A - 1, t_B - 1, t_C - 1]
    fA = F[sb[sl][:, None], sc[sl][:, None], tt[None, :]]; fB = F[sa[sl][:, None], sc[sl][:, None], tt[None, :]]; fC = F[sa[sl][:, None], sb[sl][:, None], tt[None, :]]
    g = np.minimum(np.minimum(fA[:, :, None, None] + fB[:, None, :, None] - c[:, None, None, None], fA[:, :, None, None] + fC[:, None, None, :] - b[:, None, None, None]),
                   fB[:, None, :, None] + fC[:, None, None, :] - a[:, None, None, None])
    w = 8*math.pi**2*a*b*c*wt[sl]
    G += float(((P*np.maximum(g, 0)).sum((1, 2, 3))*w).sum()); ptot += float((P.sum((1, 2, 3))*w).sum())
print("closed triples: step %g, %d triangles, %d Gauss nodes; closed triples per point (sides below %.3f) %.6f; G = %.6f   (%.0f s)" % (H, nt, NG, SMAX, ptot, G, time.time()-T0), flush=True)
print("VALUE (float): 2 E f - pair + G = %.6f - %.6f + %.6f = %.6f ; pair part alone %.6f" % (2*Ef, pair, G, 2*Ef - pair + G, 2*Ef - pair))
