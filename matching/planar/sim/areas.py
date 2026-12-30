"""Own float tools for the check of the planar specification: area of a union of discs by the arc formula
(Green), and the quantities u, d, psi_k, V3 of the specification.  Floats only, no safe rounding."""
import math
PI = math.pi
A_, B0_ = 17/20, 1/2
def cfun(x, s): return (20*s - 3 - 20*x)/17
def bfun(x): return 1 - 20*x/17
def mfun(x): return 1 + 20*x/3

def union_area(discs):
    """discs: list of (cx, cy, R) with R > 0.  Area of the union."""
    ds = []
    for d in discs:                       # drop discs inside another one (and exact repeats)
        if d[2] <= 0: continue
        inside = False
        for e in ds:
            if math.hypot(d[0]-e[0], d[1]-e[1]) + d[2] <= e[2]: inside = True; break
        if not inside:
            ds = [e for e in ds if not (math.hypot(d[0]-e[0], d[1]-e[1]) + e[2] <= d[2])]
            ds.append(d)
    tot = 0.0
    for i, (cx, cy, R) in enumerate(ds):
        cov = []                           # covered angular intervals on circle i
        for j, (ex, ey, S) in enumerate(ds):
            if j == i: continue
            dx, dy = ex-cx, ey-cy; dist = math.hypot(dx, dy)
            if dist >= R + S: continue
            # here neither disc contains the other
            al = math.atan2(dy, dx); co = (R*R + dist*dist - S*S)/(2*R*dist); co = max(-1.0, min(1.0, co)); h = math.acos(co)
            a1, a2 = al - h, al + h
            while a1 < 0: a1 += 2*PI; a2 += 2*PI
            while a1 >= 2*PI: a1 -= 2*PI; a2 -= 2*PI
            if a2 > 2*PI: cov.append((a1, 2*PI)); cov.append((0.0, a2 - 2*PI))
            else: cov.append((a1, a2))
        cov.sort(); free = []; cur = 0.0
        for a1, a2 in cov:
            if a1 > cur: free.append((cur, a1))
            if a2 > cur: cur = a2
        if cur < 2*PI: free.append((cur, 2*PI))
        for t1, t2 in free:
            tot += 0.5*(R*R*(t2-t1) + R*(cx*(math.sin(t2)-math.sin(t1)) - cy*(math.cos(t2)-math.cos(t1))))
    return tot

def zpt(s, t): return (s*math.cos(t), s*math.sin(t))
def ud(x, pts):
    """u = |union of B(z_i, c_i) minus B0|, d = |D(b) minus that union|, for pts = [(s, t), ..]"""
    b = bfun(x); D = [(zpt(s, t)[0], zpt(s, t)[1], cfun(x, s)) for s, t in pts]
    U0 = union_area(D + [(0.0, 0.0, 1.0)])
    u = U0 - PI
    d = union_area(D + [(0.0, 0.0, 1.0), (1.0, 0.0, b)]) - U0
    return u, d
def psi(k, u, d):
    q = k + 1.5; return (1 + u/PI)**(-q) - (1 + (u+d)/PI)**(-q)
def in_omega(x, pts, tol=0.0):
    m = mfun(x); c = [cfun(x, s) for s, t in pts]; z = [zpt(s, t) for s, t in pts]
    for i, (s, t) in enumerate(pts):
        if not (1 <= s < m): return False
        if math.hypot(z[i][0]-1, z[i][1]) < c[i] - tol: return False
        for j in range(i):
            if math.hypot(z[i][0]-z[j][0], z[i][1]-z[j][1]) < max(c[i], c[j]) - tol: return False
    return True
PREF = {0: 1.0, 1: 3/(2*PI), 2: 15/(4*PI**2), 3: 105/(8*PI**3)}
def Darea(b):
    """|B(e1, b) minus B(0,1)|"""
    return union_area([(0, 0, 1.0), (1.0, 0.0, b)]) - PI
def blossom(sig, phi, tau):
    Yz = min(37*sig/40 - 17/40, 3*sig/4)
    rx = max(sig, 1 + 2*tau, min(2 + 4*tau, 1 + 40*tau/3))
    w = 2*(Yz + tau); rz = max(sig, w, min(2*w, (20*w - 17*sig)/3))
    z = zpt(sig, phi); V3 = union_area([(0, 0, rx), (1, 0, rx), (z[0], z[1], rz)])
    return Yz, rx, rz, V3, sig*(V3/PI)**(-2.5)
