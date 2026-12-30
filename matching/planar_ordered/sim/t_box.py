"""Random tests of the box statements of section 7 (floats): inner and outer discs, (B1), Lemma 9, Lemma 10,
the nesting used for the blossom cells, Lemma 6 for all N and i."""
import math, random
from areas import *
rnd = random.Random(5)
# Lemma 6 as an identity and an inequality
from math import comb
for i in range(2, 9):
    c2 = 2*(2*i - 1)/(i*(i + 1)); c3 = 6/(i*(i + 1))
    for N in range(0, 60):
        v = 1 - N + c2*comb(N, 2) - c3*comb(N, 3); w = -(N - 1)*(N - i)*(N - i - 1)/(i*(i + 1))
        assert abs(v - w) < 1e-9*(1 + abs(w)) and v <= (1 if N == 0 else 0) + 1e-12, (i, N)
print("Lemma 6: identity and inequality hold for i = 2..8, N = 0..59")
bad = dict(inner=0, outer=0, B1=0, L9=0, L10=0, G=0); nbox = 0; gain9 = []; gain10 = []
for trial in range(3000):
    k = rnd.choice((1, 2, 3)); x0 = rnd.uniform(0.02, 0.48); x1 = x0 + rnd.uniform(0.002, 0.02)
    cells = []
    for i in range(k):
        s0 = rnd.uniform(1, mfun(x1)*1.05); s1 = s0 + rnd.uniform(0.01, 0.08); t0 = rnd.uniform(-PI, PI); t1 = t0 + rnd.uniform(0.01, 0.08)
        cells.append((s0, s1, t0, t1))
    tm = [(c[2] + c[3])/2 for c in cells]; eta = [(c[3] - c[2])/2 for c in cells]
    I = [(c[0]*math.cos(t), c[0]*math.sin(t), cfun(x1, c[0]) - c[0]*e) for c, t, e in zip(cells, tm, eta)]
    O = [(c[1]*math.cos(t), c[1]*math.sin(t), cfun(x0, c[1]) + c[1]*e) for c, t, e in zip(cells, tm, eta)]
    Ipos = [d for d in I if d[2] > 0]
    B0 = (0.0, 0.0, 1.0)
    u_lo = union_area(Ipos + [B0]) - PI; u_hi = union_area(O + [B0]) - PI
    d_hi = union_area(Ipos + [B0, (1.0, 0.0, bfun(x0))]) - union_area(Ipos + [B0])
    d_lo = union_area(O + [B0, (1.0, 0.0, bfun(x1))]) - union_area(O + [B0])
    # samples of the box with the measure mu (density s) ; means of u, of psi, of alpha, lambda
    S = 60; su = sp = 0.0; sa = [0.0]*k; sl = {}
    def alpha_of(disc): return union_area([disc, B0]) - PI
    def lam_of(d1, d2): return alpha_of(d1) + alpha_of(d2) - (union_area([d1, d2, B0]) - PI)
    for _ in range(S):
        x = rnd.uniform(x0, x1); pts = [(math.sqrt(rnd.uniform(c[0]**2, c[1]**2)), rnd.uniform(c[2], c[3])) for c in cells]
        discs = [(s*math.cos(t), s*math.sin(t), cfun(x, s)) for s, t in pts]
        for d, i_, o_ in zip(discs, I, O):
            dist_i = math.hypot(d[0] - i_[0], d[1] - i_[1]); dist_o = math.hypot(d[0] - o_[0], d[1] - o_[1])
            if i_[2] > 0 and dist_i + i_[2] > d[2] + 1e-12: bad['inner'] += 1
            if dist_o + d[2] > o_[2] + 1e-12: bad['outer'] += 1
        u, d = ud(x, pts); p = psi(k, u, d)
        if not (psi(k, u_hi, d_lo) - 1e-12 <= p <= psi(k, u_lo, d_hi) + 1e-12): bad['B1'] += 1
        su += u; sp += p
        for i in range(k): sa[i] += alpha_of(discs[i])
        for i in range(k):
            for j in range(i): sl[(i, j)] = sl.get((i, j), 0.0) + lam_of(discs[i], discs[j])
    mu_u = su/S; mu_p = sp/S
    aI = [alpha_of(d) if d[2] > 0 else 0.0 for d in I]
    G = sum(sa[i]/S - aI[i] for i in range(k)) - sum(sl[(i, j)]/S - (lam_of(I[i], I[j]) if I[i][2] > 0 and I[j][2] > 0 else 0.0) for (i, j) in sl)
    if mu_u - u_lo < G - 1e-9: bad['G'] += 1                     # mean of u - u_lo >= G (same samples, so no noise in this test)
    if u_hi > u_lo + 1e-9:
        sig = (psi(k, u_lo, d_hi) - psi(k, u_hi, d_hi))/(u_hi - u_lo)
        b2 = psi(k, u_lo, d_hi) - sig*max(0.0, G)
        if mu_p > b2 + 1e-12: bad['L9'] += 1
        gain9.append((psi(k, u_lo, d_hi) - b2)/max(1e-300, psi(k, u_lo, d_hi) - mu_p))
    if k == 2:
        ubar = min(u_hi, sa[0]/S + sa[1]/S - sl[(1, 0)]/S); b3 = psi(2, ubar, d_lo)
        if mu_p < b3 - 1e-12: bad['L10'] += 1
        gain10.append((b3 - psi(2, u_hi, d_lo))/max(1e-300, mu_p - psi(2, u_hi, d_lo)))
    nbox += 1
print("boxes", nbox, " violations:", bad)
print("Lemma 9 closes on average %.2f of the gap between (B1) and the mean; Lemma 10: %.2f" % (sum(gain9)/len(gain9), sum(gain10)/len(gain10)))
# blossom cells: the covering disc for z built at the upper end of sigma (needs slope of rho_z in sigma >= 1)
worst = 9.9
for _ in range(200000):
    sg = rnd.uniform(1, 8); ds = rnd.uniform(1e-4, 0.3); tau = rnd.uniform(0, 4)
    def rz(sg):
        Yz = min(37*sg/40 - 17/40, 3*sg/4); w = 2*(Yz + tau); return max(sg, w, min(2*w, (20*w - 17*sg)/3))
    def rx(sg): return max(sg, 1 + 2*tau, min(2 + 4*tau, 1 + 40*tau/3))
    worst = min(worst, (rz(sg + ds) - rz(sg))/ds)
    assert rx(sg + ds) >= rx(sg) - 1e-12
print("least slope of rho_z in sigma over 200000 random steps: %.4f (must be >= 1 for the nesting)" % worst)
