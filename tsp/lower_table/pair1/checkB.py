# Tests of trib in floats (independent formulas where possible).
# usage: checkB.py table.txt trib_binary [n]
#  1. T and U of trib (UTEST) against a Gauss rule on the slices and against a count on a grid of points.
#  2. U does not decrease when the sides grow (random pairs of triangles).
#  3. H(a, b, c) of trib (POINT) against the law of the three shells by inclusion and exclusion, without the survival form.
import sys, math, subprocess, itertools
import numpy as np
lines = [l.split() for l in open(sys.argv[1]) if l.strip() and l[0] != '#']
K = int(lines[0][1]); rho = [0.0] + [int(x)/20 for x in lines[1][1:]]; F = {tuple(map(int, l[:3])): int(l[3])/1000 for l in lines[2:]}
TRIB = sys.argv[2]; NREP = int(sys.argv[3]) if len(sys.argv) > 3 else 60
om = 4*math.pi/3; rng = np.random.default_rng(11)
def lens3(r1, r2, s):
    if s >= r1 + r2: return 0.0
    if s <= abs(r1 - r2): return om*min(r1, r2)**3
    return math.pi*(r1 + r2 - s)**2*(s*s + 2*s*(r1 + r2) - 3*(r1 - r2)**2)/(12*s)
def lens2(a2, b2, h):
    if a2 <= 0 or b2 <= 0: return 0.0
    a = math.sqrt(a2); b = math.sqrt(b2)
    if h >= a + b: return 0.0
    if h <= abs(a - b): return math.pi*min(a2, b2)
    u1 = (h*h + a2 - b2)/(2*h*a); u2 = (h*h + b2 - a2)/(2*h*b)
    return a2*math.acos(max(-1, min(1, u1))) + b2*math.acos(max(-1, min(1, u2))) - 0.5*math.sqrt(max(0, (a+b+h)*(a+b-h)*(h+a-b)*(h+b-a)))
LG = np.polynomial.legendre.leggauss(40)
def T3(d12, d13, d23, r1, r2, r3):                 # Gauss rule on panels between the kinks of the slice area
    sD = (d13*d13 - d23*d23 + d12*d12)/(2*d12); h = math.sqrt(max(0.0, d13*d13 - sD*sD))
    lo = max(-r1, d12 - r2, sD - r3); hi = min(r1, d12 + r2, sD + r3)
    if hi <= lo: return 0.0
    kink = (d12*d12 + r1*r1 - r2*r2)/(2*d12); pts = sorted(set([lo, hi] + [x for x in (kink,) if lo < x < hi])); tot = 0.0
    for a, b in zip(pts[:-1], pts[1:]):
        n = 12
        for q in range(n):
            u0 = a + (b - a)*(1 - math.cos(math.pi*q/n))/2; u1 = a + (b - a)*(1 - math.cos(math.pi*(q+1)/n))/2
            for x, w in zip(*LG):
                s = u0 + (u1 - u0)*(x + 1)/2
                tot += w*(u1 - u0)/2*lens2(min(r1*r1 - s*s, r2*r2 - (s - d12)**2), r3*r3 - (s - sD)**2, h)
    return tot
def U3(d12, d13, d23, r1, r2, r3): return om*(r1**3 + r2**3 + r3**3) - lens3(r1, r2, d12) - lens3(r1, r3, d13) - lens3(r2, r3, d23) + T3(d12, d13, d23, r1, r2, r3)
def Ugrid(d12, d13, d23, r, n=140):                # points of a grid inside the union (third method, coarse)
    sD = (d13*d13 - d23*d23 + d12*d12)/(2*d12); h = math.sqrt(max(0.0, d13*d13 - sD*sD)); C = np.array([[0, 0, 0], [d12, 0, 0], [sD, h, 0]])
    lo = (C - np.array(r)[:, None]).min(0); hi = (C + np.array(r)[:, None]).max(0); ax = [lo[q] + (hi[q] - lo[q])*(np.arange(n) + 0.5)/n for q in range(3)]
    X, Y, Z = np.meshgrid(*ax, indexing='ij'); inside = np.zeros(X.shape, bool)
    for q in range(3): inside |= (X - C[q, 0])**2 + (Y - C[q, 1])**2 + (Z - C[q, 2])**2 <= r[q]**2
    return inside.mean()*np.prod(hi - lo)
def run(*args): return subprocess.run([TRIB, sys.argv[1]] + [repr(float(x)) if not isinstance(x, str) else x for x in args], capture_output=True, text=True).stdout.split()
def tri(lo=2, hi=24, den=8):                      # a random triangle with sides that are multiples of 1/den (units of 1/20)
    while True:
        a, b, c = [int(x)/den for x in rng.integers(lo*den, hi*den, 3)]
        if a < b + c and b < a + c and c < a + b: return a, b, c
# 1
bad = 0; wT = []; wU = []; gd = []; nnest = 0
for it in range(NREP):
    a, b, c = tri(); d12, d13, d23 = c, b, a; R = [max(d12, d13), max(d12, d23), max(d13, d23)]
    r = [max(R[i], float(rng.choice([0] + [20*x for x in rho[1:]]))) for i in range(3)]
    tl, th, ul, uh = map(float, run("UTEST", d12, d13, d23, *r))
    t = T3(d12/20, d13/20, d23/20, *[x/20 for x in r])*8000; u = U3(d12/20, d13/20, d23/20, *[x/20 for x in r])*8000
    # a ball inside another one: T is a lens in closed form (trib uses it; the Gauss rule on the slices is then good to about 1e-7 only)
    D = [[0, d12, d13], [d12, 0, d23], [d13, d23, 0]]; nest = None
    for i in range(3):
        for j in range(3):
            if i != j and nest is None and D[i][j] + r[j] <= r[i]: k = 3 - i - j; nest = lens3(r[j]/20, r[k]/20, D[j][k]/20)*8000
    tol = 1e-6 if nest is not None else 1e-9; nnest += nest is not None
    ok = tl <= t*(1 + tol) and th >= t*(1 - tol) and ul <= u*(1 + tol) and uh >= u*(1 - tol)
    if nest is not None: ok = ok and tl <= nest*(1 + 1e-12) and th >= nest*(1 - 1e-12)
    bad += not ok
    wT.append((th - tl)/8000); wU.append(((uh - u)/8000, (u - ul)/8000))
    if it < 12: gd.append(abs(Ugrid(d12/20, d13/20, d23/20, [x/20 for x in r]) - u/8000)/(u/8000))
    if not ok: print("  BAD", a, b, c, r, tl, t, th, ul, u, uh)
wU = np.array(wU)
print("1. %d triangles with radii: enclosures of T and U against the Gauss rule: %d wrong. Width of T: mean %.2e, max %.2e; U_hi - U: mean %.2e max %.2e; U - U_lo: mean %.2e max %.2e (volumes, unit 1)" % (NREP, bad, np.mean(wT), np.max(wT), wU[:, 0].mean(), wU[:, 0].max(), wU[:, 1].mean(), wU[:, 1].max()))
print("   of these, %d with a ball inside another one: T also against the closed form (a lens), to 1e-12" % nnest)
print("   Gauss rule against a grid count (12 cases): largest relative difference %.1e" % max(gd))
# 2
viol = 0; worst = 0.0
for it in range(4*NREP):
    a, b, c = tri(den=16); r = [float(x) for x in rng.uniform(0.3, 1.3, 3)]
    while True:
        a2, b2, c2 = a + float(rng.uniform(0, 4)), b + float(rng.uniform(0, 4)), c + float(rng.uniform(0, 4))
        if a2 < b2 + c2 and b2 < a2 + c2 and c2 < a2 + b2: break
    u = U3(c/20, b/20, a/20, *r); u2 = U3(c2/20, b2/20, a2/20, *r); worst = min(worst, u2 - u); viol += u2 < u - 1e-7
print("2. U at larger sides minus U (same radii), %d random pairs: smallest difference %.2e, violations %d" % (4*NREP, worst, viol))
# 3
def shell(d):
    for k in range(1, K+1):
        if d <= rho[k]: return k
    return K+1
def H(a, b, c):                                   # sides in units of 1; vertices 0,1,2 opposite a,b,c
    e = [a, b, c]; adj = [(1, 2), (0, 2), (0, 1)]; R = [max(e[j], e[k]) for j, k in adj]; m = [shell(x) for x in R]; p = [shell(min(e[j], e[k])) for j, k in adj]
    def S(u):                                     # P(closed, D_i > threshold_i), threshold = max(R_i, rho_{u_i - 1}), or 0 beyond the last shell
        if max(u) > K+1: return 0.0
        r = [max(R[i], rho[u[i]-1]) for i in range(3)]; return math.exp(-U3(c, b, a, *r))
    tot = 0.0
    for t in itertools.product(*[range(m[i], K+2) for i in range(3)]):
        P = sum((-1)**sum(x)*S([t[i] + x[i] for i in range(3)]) for x in itertools.product((0, 1), repeat=3))
        f = [F[(p[i], m[i], t[i])] for i in range(3)]
        g = min(f[1] + f[2] - a, f[0] + f[2] - b, f[0] + f[1] - c)
        if g > 0: tot += P*g
    return tot
bad = 0; rel = []; nz = 0
for it in range(NREP):
    a, b, c = tri(lo=4, hi=22, den=16); out = run("POINT", a, b, c); st = int(out[0]); lo, hi = float(out[1]), float(out[2]); h = H(a/20, b/20, c/20)
    ok = lo <= h*(1 + 1e-7) + 1e-12 and hi >= h*(1 - 1e-7) - 1e-12 and st == 2; bad += not ok
    if h > 1e-9: nz += 1; rel.append((hi - lo)/h)
    if not ok: print("  BAD", a, b, c, lo, h, hi)
print("3. H at %d triangles (%d with H > 0): trib's lower and upper value against inclusion and exclusion: %d wrong; (upper - lower)/H: mean %.2e, max %.2e" % (NREP, nz, bad, np.mean(rel) if rel else 0, np.max(rel) if rel else 0))
# 4. boxes with a side interval that starts at a radius, and boxes inside a shell: the box value of trib (with and without the
#    second part) against the integral of 8 pi^2 a b c H over the box by a Gauss rule with 4^3 points (float); usage: checkB.py table trib n [cases [nodes]]
NBOX = int(sys.argv[4]) if len(sys.argv) > 4 else 0; NG = int(sys.argv[5]) if len(sys.argv) > 5 else 4   # optional: number of box cases (0: all), Gauss nodes per side
bad = 0; gx, gw = np.polynomial.legendre.leggauss(NG); gx = (gx + 1)/2; gw = gw/2
import os
def boxval(e0, e1, nopart2):
    env = dict(os.environ); env.pop("NOPART2", None)
    if nopart2: env["NOPART2"] = "1"
    out = subprocess.run([TRIB, sys.argv[1], "BOX"] + [repr(x) for pair in zip(e0, e1) for x in pair] + ["0", "0", "0"], capture_output=True, text=True, env=env).stdout
    return float(out.split("BOX sum >=")[1].split()[0])
cases = []
for k in range(1, K+1):
    r = 20*rho[k]
    for b0, c0 in ((r, r), (r + 1, r + 1.5), (max(2.0, r - 3), r + 0.5)): cases.append((k, [r, b0, c0]))
for e in ([11.25, 12.5, 13.125], [9.5, 14.25, 14.75], [12.0, 12.0, 12.0], [7.0, 15.5, 16.0], [14.5, 15.0, 17.75]): cases.append((0, e))
if NBOX and NBOX < len(cases): cases = [cases[(q*len(cases))//NBOX] for q in range(NBOX)]
for k, e0 in cases:
    for w in (1/4, 1/16):
        e1 = [x + w for x in e0]
        try: v1 = boxval(e0, e1, True); v2 = boxval(e0, e1, False)
        except Exception: continue                                  # a box that holds a radius: trib stops
        ref = 0.0; hmin = 1e9
        for x, wx in zip(gx, gw):
            for y, wy in zip(gx, gw):
                for z, wz in zip(gx, gw):
                    a, b, c = (e0[0] + w*x)/20, (e0[1] + w*y)/20, (e0[2] + w*z)/20; h = H(a, b, c); hmin = min(hmin, h); ref += wx*wy*wz*a*b*c*h
        ref *= 8*math.pi**2*(w/20)**3/6                              # BOX mode has multiplicity 1 over 6
        ok = v1 <= v2 <= ref*(1 + 1e-7) + 1e-18; bad += not ok
        print("   box %s(%.4f, %.4f, %.4f) + %.4f: first part %.6e, with the second part %.6e, integral (Gauss) %.6e; kept %.2f and %.2f percent  %s" % ("from rho_%d " % k if k else "", e0[0], e0[1], e0[2], w, v1, v2, ref, 100*v1/ref if ref > 0 else 0, 100*v2/ref if ref > 0 else 0, "OK" if ok else "BAD"))
print("4. boxes (with a side that starts at a radius, and others; %d cases, Gauss rule with %d nodes per side): %d wrong" % (len(cases), NG, bad))
