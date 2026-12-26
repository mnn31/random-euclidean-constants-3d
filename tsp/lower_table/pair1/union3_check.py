# Float checks for UNION3.md (no part of the proof).
#   part 1: the identity of Lemma 1,
#             d/dt int phi(m_beta) dx = sum_{i<j} (s_ij)' int lam_i lam_j ( beta phi(m_beta) + phi'(m_beta) ) dx,
#           on a grid in R^3, for moving centres (also with two equal centres, and with beta < k, where the
#           right side may be negative: the identity does not depend on the sign);
#   part 2: the theorem itself on random pairs of triangles (sides grow, radii fixed), with flat triangles,
#           equal centres and nested balls among them. Volume of the union by a second formula:
#           for centres in the plane z = 0,  V = int over the plane of 2 sqrt( max_i (r_i^2 - |w - P_i|^2)_+ ) dw.
# usage: python3 union3_check.py [seed]
import sys, math
import numpy as np

rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 1)

def phi(s, k):
    sp = np.maximum(s, 0.0); return (1.0 + k*sp)*np.exp(-k*sp)
def dphi(s, k):
    sp = np.maximum(s, 0.0); return -k*k*sp*np.exp(-k*sp)

# ---------------- part 1 ----------------
L, n = 5.5, 200
ax = (np.arange(n) + 0.5)*(2*L/n) - L
X, Y, Z = np.meshgrid(ax, ax, ax, indexing='ij'); dv = (2*L/n)**3

def fields(P, r, beta):
    pw = np.stack([(X - p[0])**2 + (Y - p[1])**2 + (Z - p[2])**2 - ri*ri for p, ri in zip(P, r)])
    mn = pw.min(axis=0); E = np.exp(-beta*(pw - mn)); S = E.sum(axis=0)
    return mn - np.log(S)/beta, E/S                      # m_beta, lam

def Phi(P, r, beta, k): return phi(fields(P, r, beta)[0], k).sum()*dv

def check1(P0, Vel, r, beta, k, label):
    eps = 1e-4
    lhs = (Phi(P0 + eps*Vel, r, beta, k) - Phi(P0 - eps*Vel, r, beta, k))/(2*eps)
    mb, lam = fields(P0, r, beta); w = beta*phi(mb, k) + dphi(mb, k); rhs = 0.0; terms = []
    for i in range(3):
        for j in range(i + 1, 3):
            ds = 2*np.dot(P0[i] - P0[j], Vel[i] - Vel[j]); I = (lam[i]*lam[j]*w).sum()*dv
            rhs += ds*I; terms.append((ds, I))
    ok = abs(lhs - rhs) <= 2e-3*max(1.0, abs(lhs), abs(rhs))
    print("  %-34s beta %4.1f k %4.1f   d/dt (difference quotient) % .6f   right side % .6f   %s" % (label, beta, k, lhs, rhs, "OK" if ok else "WRONG"))
    return ok

print("part 1: the identity of Lemma 1 on a grid of %d^3 points" % n)
bad = 0
for case in range(4):
    P0 = rng.uniform(-0.9, 0.9, (3, 3)); Vel = rng.uniform(-1, 1, (3, 3)); r = rng.uniform(0.5, 1.2, 3); label = "random motion %d" % case
    if case == 2: P0[1] = P0[0]; label = "two equal centres"
    if case == 3: P0[2] = 0.5*(P0[0] + P0[1]); label = "three centres on a line"
    for beta, k in ((6.0, 2.0), (3.0, 3.0), (2.0, 4.0)):
        bad += not check1(P0, Vel, r, beta, k, label)

# ---------------- part 2 ----------------
def place(a, b, c):                                   # sides a = d23, b = d13, c = d12 -> centres in the plane
    if c == 0: return np.array([[0, 0], [0, 0], [b, 0.0]])
    x = (c*c + b*b - a*a)/(2*c); y = math.sqrt(max(b*b - x*x, 0.0))
    return np.array([[0, 0], [c, 0.0], [x, y]])

def vol(a, b, c, r, n2=1500):
    P = place(a, b, c); lo = (P - r[:, None]).min(axis=0); hi = (P + r[:, None]).max(axis=0)
    gx = lo[0] + (np.arange(n2) + 0.5)*(hi[0] - lo[0])/n2; gy = lo[1] + (np.arange(n2) + 0.5)*(hi[1] - lo[1])/n2
    GX, GY = np.meshgrid(gx, gy, indexing='ij')
    q = np.maximum.reduce([ri*ri - (GX - p[0])**2 - (GY - p[1])**2 for p, ri in zip(P, r)])
    return 2*np.sqrt(np.maximum(q, 0.0)).sum()*(hi[0] - lo[0])*(hi[1] - lo[1])/(n2*n2)

def tri(kind):
    while True:
        s = rng.uniform(0.05, 2.5, 3)
        if kind == 'flat': s[0] = s[1] + s[2]
        if kind == 'equal': s[2] = 0.0; s[0] = s[1]
        if kind == 'point': s[:] = 0.0
        if s[0] <= s[1] + s[2] + 1e-15 and s[1] <= s[0] + s[2] + 1e-15 and s[2] <= s[0] + s[1] + 1e-15: return s

print("part 2: V(larger sides) - V(smaller sides) for random pairs (grid of 1500^2 points, error of a volume about 1e-4)")
worst = 1e9; cnt = 0; tol = 5e-4; kinds = ['any', 'any', 'flat', 'equal', 'point', 'nested']
for trial in range(120):
    k0 = kinds[trial % len(kinds)]; r = rng.uniform(0.3, 1.5, 3)
    if k0 == 'nested': r[0] = 3.0; s0 = tri('any')*0.3
    else: s0 = tri(k0)
    for _ in range(1000):                              # a larger triangle: every side grows
        s1 = s0 + rng.uniform(0, 1.2, 3)*rng.integers(0, 2, 3)
        if trial % 5 == 0: s1 = s0*(1 + rng.uniform(0, 1))            # the same shape, larger
        if s1[0] <= s1[1] + s1[2] and s1[1] <= s1[0] + s1[2] and s1[2] <= s1[0] + s1[1]: break
    else: continue
    d = vol(*s1, r) - vol(*s0, r); cnt += 1; worst = min(worst, d)
    if d < -tol: bad += 1; print("  WRONG: sides", s0, "->", s1, "radii", r, "difference", d)
print("  pairs %d, smallest difference % .2e (tolerance %.0e)" % (cnt, worst, -tol))
# the second volume formula against the closed form for two balls and for one ball
def lens(r1, r2, d):
    if d >= r1 + r2: return 0.0
    if d <= abs(r1 - r2): return 4*math.pi/3*min(r1, r2)**3
    return math.pi*(r1 + r2 - d)**2*(d*d + 2*d*(r1 + r2) - 3*(r1 - r2)**2)/(12*d)
r = np.array([0.9, 0.7, 0.7]); v = vol(0.0, 1.1, 1.1, r); ex = 4*math.pi/3*(0.9**3 + 0.7**3) - lens(0.9, 0.7, 1.1)
print("  volume formula against the closed form for two balls: %.6f and %.6f" % (v, ex)); bad += abs(v - ex) > 3e-4
print("RESULT: %s" % ("all checks passed" if not bad else "%d checks FAILED" % bad))
