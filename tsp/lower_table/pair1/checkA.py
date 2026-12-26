# Test of paira on a small table (K = 2) by direct enumeration, in floats.
# Phi(s) = E (f_c(0) + f_c(y) - s)_+ is computed by listing all count vectors n_ab in {0,1,2,>=3} of the regions and
# sorting the shell indices directly (no state machine). usage: checkA.py table.txt paira_binary M
import sys, math, itertools, subprocess, re
import numpy as np
lines = [l.split() for l in open(sys.argv[1]) if l.strip() and l[0] != '#']
K = int(lines[0][1]); rho = [0.0] + [int(x)/20 for x in lines[1][1:]]; F = {tuple(map(int, l[:3])): int(l[3])/1000 for l in lines[2:]}
om = 4*math.pi/3
def lens(r1, r2, s):
    if r1 == 0 or r2 == 0 or s >= r1 + r2: return 0.0
    if s <= abs(r1 - r2): return om*min(r1, r2)**3
    return math.pi*(r1 + r2 - s)**2*(s*s + 2*s*(r1 + r2) - 3*(r1 - r2)**2)/(12*s)
def Iab(a, b, s):
    if a == 0 or b == 0: return 0.0
    if a == K+1: return om*rho[b]**3
    if b == K+1: return om*rho[a]**3
    return lens(rho[a], rho[b], s)
regs = [(a, b) for a in range(1, K+2) for b in range(1, K+2) if (a, b) != (K+1, K+1)]
def vols(s): return [Iab(a, b, s) - Iab(a-1, b, s) - Iab(a, b-1, s) + Iab(a-1, b-1, s) for a, b in regs]
def pois(v): e = math.exp(-v); return [e, v*e, v*v/2*e, 1 - e - v*e - v*v/2*e]
def shell(d):
    for k in range(1, K+1):
        if d <= rho[k]: return k
    return K+1
def phi(s, V=None, s_pen=None):
    V = vols(s) if V is None else V; P = [pois(v) for v in V]; ks = shell(s); tot = 0.0; s_pen = s if s_pen is None else s_pen
    for n in itertools.product(range(4), repeat=len(regs)):
        p = 1.0
        for q, m in enumerate(n): p *= P[q][m]
        if p == 0: continue
        l0 = [ks] + [K+1]*3; ly = [ks] + [K+1]*3
        for q, m in enumerate(n): l0 += [regs[q][0]]*m; ly += [regs[q][1]]*m
        c0 = tuple(sorted(l0)[:3]); cy = tuple(sorted(ly)[:3]); g = F[c0] + F[cy] - s_pen
        if g > 0: tot += p*g
    return tot
# pi_c by listing the counts of the K shells
pi = {}
for n in itertools.product(range(4), repeat=K):
    p = 1.0; l = [K+1]*3
    for k in range(1, K+1): p *= pois(om*(rho[k]**3 - rho[k-1]**3))[n[k-1]]; l += [k]*n[k-1]
    c = tuple(sorted(l)[:3]); pi[c] = pi.get(c, 0) + p
Ef = sum(pi[c]*F[c] for c in pi)
print("enumeration: sum pi = %.12f, sum pi f = %.12f" % (sum(pi.values()), Ef))
M = int(sys.argv[3]); out = subprocess.run([sys.argv[2], sys.argv[1], str(M)], capture_output=True, text=True).stdout
m = re.search(r"sum pi_c f_c in \[([0-9.]+), ([0-9.]+)\]", out); lo, hi = float(m.group(1)), float(m.group(2))
print("paira: sum pi f in [%.12f, %.12f]: %s" % (lo, hi, "OK" if lo - 1e-11 <= Ef <= hi + 1e-11 else "DISAGREE"))
# single cells: the bound of the cell against the enumeration at both ends and with the program's own lower volumes
bad = 0; rng = np.random.default_rng(5); Fmax = max(F.values())
for j in sorted(set(list(rng.integers(0, int(2*Fmax*M), 12)) + [0, 1, int(0.65*M)-1, int(0.65*M), int(0.3*M)-1, int(0.3*M), int(0.95*M)-1])):
    o = subprocess.run([sys.argv[2], sys.argv[1], str(M), "SHOW", str(j), "V"], capture_output=True, text=True).stdout.splitlines()
    ub = float(re.search(r"E psi = ([0-9.]+)", o[2]).group(1)); VL = [[float(x) for x in l.split()] for l in o[3:3+K+1]]
    s0 = j/M; s1 = (j+1)/M; sm = (s0 + s1)/2
    e0 = phi(s0 + 1e-9) if j > 0 else phi(1e-7); e1 = phi(s1 - 1e-9)
    Vp = [VL[a-1][b-1] for a, b in regs]; vmin = [min(x) for x in zip(*[vols(s0 + (s1 - s0)*t) for t in np.linspace(1e-6, 1 - 1e-6, 41)])]
    okv = all(vp <= vm + 1e-12 for vp, vm in zip(Vp, vmin)); slack = max(vm - vp for vp, vm in zip(Vp, vmin))
    own = phi(sm, V=Vp, s_pen=s0)                         # the same sum as the program's, by enumeration
    ok = ub >= max(e0, e1) - 1e-12 and abs(ub - own) < 1e-9 and okv; bad += not ok
    print("cell %5d [%.5f, %.5f]: program %.10f; enumeration with its volumes %.10f; Phi at the ends %.10f %.10f; volumes below the minimum on 41 points: %s (largest slack %.2e)  %s" % (j, s0, s1, ub, own, e0, e1, okv, slack, "OK" if ok else "BAD"))
# cells that start at a radius rho_k: the cell (s0, s1] has the shell k + 1 (the shell of its upper end), not sigma(s0) = k
for k in range(1, K+1):
    j = round(rho[k]*M); o = subprocess.run([sys.argv[2], sys.argv[1], str(M), "SHOW", str(j)], capture_output=True, text=True).stdout.splitlines()
    ub = float(re.search(r"E psi = ([0-9.]+)", o[2]).group(1)); sh = int(re.search(r"shell (\d+)", o[2]).group(1))
    below = phi(rho[k] - 1e-9); above = phi(rho[k] + 1e-9); ok = sh == k + 1 and ub >= above - 1e-12; bad += not ok
    print("cell %d starts at rho_%d = %.2f: program uses shell %d, value %.10f; Phi just above the radius (shell %d) %.10f, just below (shell %d) %.10f  %s" % (j, k, rho[k], sh, ub, k+1, above, k, below, "OK" if ok else "BAD"))
# the integral
br = sorted(set([0.0, 2*Fmax] + [r for r in rho[1:]] + [abs(a - b) for a in rho[1:] for b in rho[1:]] + [a + b for a in rho[1:] for b in rho[1:]])); br = [x for x in br if x <= 2*Fmax]
x, w = np.polynomial.legendre.leggauss(12); pair = 0.0
for a, b in zip(br[:-1], br[1:]):
    if b - a < 1e-12: continue
    nsub = max(1, int((b - a)/0.02))
    for q in range(nsub):
        u0 = a + (b - a)*q/nsub; u1 = a + (b - a)*(q+1)/nsub
        pair += sum(w[i]*2*math.pi*(s := (u0 + (u1 - u0)*(x[i] + 1)/2))**2*phi(s) for i in range(12))*(u1 - u0)/2
m = re.search(r"Pair <= ([0-9.]+), A_lo = ([0-9.]+)", out); pb, Alo = float(m.group(1)), float(m.group(2))
print("Pair by enumeration and Gauss rule: %.8f; program (M = %d): Pair <= %.8f, difference %.6f = %.3f cell widths" % (pair, M, pb, pb - pair, (pb - pair)*M))
print("2 sum pi f - Pair: enumeration %.8f; program A_lo %.8f  %s; cells with a wrong bound: %d" % (2*Ef - pair, Alo, "OK" if Alo <= 2*Ef - pair and pb - pair < 2.0/M else "BAD", bad))
