"""Point by point: the density of the certifying program (its box routine called at single points, block centre,
no widths) against the rejection formula with exact volumes. Float check, not a proof.
usage: python3 pointcmp.py pts.txt probe.out NB      (pts.txt: id c fr kind bx br kt*NT+kp r ; probe.out: lines PROBE id P1 P2 P3 G Omega)"""
import sys, math
import numpy as np
from vol import lens3, union3, smt3, pw, pwc, OM
NT = 16384; NB = int(sys.argv[3])
P = {}
for l in open(sys.argv[2]):
    f = l.split(); P[int(f[1])] = [float(u) for u in f[2:]]
rows = []
for l in open(sys.argv[1]):
    f = l.split(); i = int(f[0]); fr = int(f[2]); bx = int(f[4]); br = int(f[5]); kk = int(f[6]); r = float(f[7])
    if i in P: rows.append((i, fr, bx, br, kk // NT, kk % NT, r))
def one(x): return np.array([x], dtype=float)
bad = 0; worst = 0; n = 0; ratios = {}
for (i, fr, bx, br, kt, kp, rr) in rows:
    x = (bx + 0.5) / NB - 0.5; rho = (br + 0.5) / NB; t = math.hypot(x, rho)
    v = np.zeros(3); a = np.array([x, rho, 0.0]); b = np.array([1.0, 0, 0])
    q, p, o = ((v, a, b), (a, v, b), (v, b, a), (b, v, a))[fr]
    L = np.linalg.norm(p - q); e = (p - q) / L; f1 = (o - q) - ((o - q) @ e) * e; f1 /= np.linalg.norm(f1); f1 = -f1 if fr < 2 else f1; e3 = np.array([0, 0, 1.0])
    th = 2 * math.pi / 3 * kt / NT; ph = math.pi * kp / NT
    z = q + L * rr * (math.cos(th) * e + math.sin(th) * math.cos(ph) * f1 + math.sin(th) * math.sin(ph) * e3)
    r = L * rr; dv = np.linalg.norm(z); da = np.linalg.norm(z - a); db = np.linalg.norm(z - b); dp = np.linalg.norm(z - p); do = np.linalg.norm(z - o)
    A = lambda u: u[None, :]
    V2 = OM * (t ** 3 + 1) - lens3(one(t), one(1), one(1))[0]; V3 = 2 * OM - lens3(one(1), one(1), one(t))[0]
    XN2 = union3(A(v), one(t), A(b), one(1), A(a), one(t))[0] - V2; V3p = union3(A(v), one(1), A(a), one(1), A(b), one(1))[0]; XN3 = V3p - V3
    U = lambda c1, r1, c2, r2, c3, r3: union3(A(c1), one(r1), A(c2), one(r2), A(c3), one(r3))[0]
    IN = dp >= r and do >= r; xz = (11 / 16) * OM * r ** 3; Q = [0.0, 0.0, 0.0]
    if da >= t and db >= 1:
        if IN: Q[0] += pw(U(a, t, b, 1, z, r))
        if fr in (0, 2) and r < t: W = U(a, t, b, 1, v, r); Q[0] += pwc(W, xz) if IN else pw(W)
        if fr in (0, 1) and t < r < 1 and dp >= r: W = U(v, r, a, r, b, 1); Q[0] += pwc(W, xz) if do >= r else pw(W)
    if dv >= t and db >= 1:
        if IN: W = U(v, t, b, 1, z, r); Q[1] += pw(W) if da < t else pwc(W, XN2)
        if fr == 1 and r < t: W = U(v, t, b, 1, a, r); Q[1] += pwc(W, xz) if IN else pw(W)
    if dv >= 1 and da >= 1:
        if IN and fr in (0, 1): W = U(v, 1, a, 1, z, r); Q[2] += pw(W) if db < 1 else pwc(W, XN3)
        if fr == 3 and r < 1: Q[2] += -1.0          # four balls: not compared here
    G = (L + r - smt3(A(q), A(p), A(z))[0]) / L
    for j in range(3):
        if Q[j] < 0: continue
        n += 1; pj = P[i][j]
        if Q[j] > 0 and pj > 0:
            ratios.setdefault((fr, j), []).append(pj / Q[j])
        elif (Q[j] > 0) != (pj > 0):
            bad += 1; print('row set differs: id %d frame %d class E%d program %.6g formula %.6g r %.4f th %.4f ph %.4f block %d %d' % (i, fr, j + 1, pj, Q[j], rr, th, ph, bx, br))
    if abs(P[i][3] - G) > 1e-9: print('gain differs: id %d program %.12g formula %.12g' % (i, P[i][3], G))
print('%d comparisons, %d with a different set of rows' % (n, bad))
for k in sorted(ratios):
    u = np.array(ratios[k]); print('frame %d class E%d: %4d points, program / formula min %.4f median %.4f mean %.4f max %.4f' % (k[0], k[1] + 1, len(u), u.min(), np.median(u), u.mean(), u.max()))
