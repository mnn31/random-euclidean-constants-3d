# INDEPENDENT rigorous upper bound for f(a) = E sqrt(X^2+Y^2+Z^2) (NOTE.md, section 1: beta_TSP(3) <= f(a)),
# X, Y iid triangular on [-a,a], Z ~ Exp(rate a^2). Written from the NOTE text only; a DIFFERENT scheme from theirs:
#   g(x,y,z) = sqrt(x^2+y^2+z^2) is convex in each coordinate separately, so on every box of a tensor grid in (|X|,|Y|,Z)
#   g <= its trilinear interpolant (interpolate in x: convexity in x; the result is still convex in y; then in z).
#   Hence f <= sum_{corners} g(corner) Wx_i Wy_j Wz_k + tail, with exact 1D "hat" weights:
#     Wx: density 2(a-x)/a^2 on [0,a] (polynomial; exact rational arithmetic),
#     Wz: density lam e^{-lam z} on [0,ZM] (closed form, arb),  tail z > ZM: E[(Z + sqrt2 a); Z > ZM] = e^{-lam ZM}(ZM + 1/lam + sqrt2 a).
# Rounding: weights are rounded UP to floats (exact Fractions / arb upper ends, then nextafter up);
#   the corner sums use IEEE round-to-nearest followed by nextafter(+inf) after EVERY operation (emulated upward rounding);
#   each numpy sum of n nonnegative terms is multiplied by 1/(1-gamma_{n-1}) <= 1 + 4e-10 (Higham: any summation order), then
#   nudged up.
# Usage: python3 upper_arb.py a_num/a_den NX NZ [ZM]
import sys, math, numpy as np
from fractions import Fraction as Fr
from flint import arb, ctx
ctx.prec = 80
a = Fr(sys.argv[1]) if len(sys.argv) > 1 else Fr(291, 200)
NX = int(sys.argv[2]) if len(sys.argv) > 2 else 600
NZ = int(sys.argv[3]) if len(sys.argv) > 3 else 3000
ZM = Fr(sys.argv[4]) if len(sys.argv) > 4 else Fr(16)
lam = a * a
INF = np.inf
def upf(fr):                     # float >= the exact Fraction fr
    f = float(fr)
    if Fr(f) < fr: f = math.nextafter(f, INF)
    return f
def upa(x):                      # float >= every point of the arb ball x
    f = float(x.upper()); return math.nextafter(f, INF)
def A(fr): return arb(fr.numerator) / fr.denominator

# x grid: floats in [0,a]; last point >= a
gx = [Fr(float(a * i / NX)) for i in range(NX)] + [Fr(upf(a))]
assert all(gx[i] < gx[i + 1] for i in range(NX)) and gx[-1] >= a
P = lambda x: 2 * (a * x - x * x / 2) / (a * a)            # int_0^x p
M = lambda x: 2 * (a * x * x / 2 - x * x * x / 3) / (a * a)  # int_0^x t p(t) dt
Wx = [Fr(0)] * (NX + 1)
for i in range(NX):
    x0, x1 = gx[i], gx[i + 1]; e = min(x1, a); h = x1 - x0
    m0 = P(e) - P(x0); m1 = M(e) - M(x0)
    Wx[i] += (x1 * m0 - m1) / h; Wx[i + 1] += (m1 - x0 * m0) / h
assert sum(Wx) == 1                                           # exact check: total mass 1
wx = np.array([upf(w) for w in Wx])
x = np.array([float(v) for v in gx])                          # exact floats

# z grid: union of uniform-in-z and equal-probability points on [0, ZM]
lamf = float(lam); ZMf = float(ZM)
zs = set(float(ZM * k / NZ) for k in range(NZ + 1))
umax = -math.expm1(-lamf * ZMf)
for k in range(1, NZ):
    zs.add(-math.log1p(-umax * k / NZ) / lamf)
z = np.array(sorted(v for v in zs if 0 <= v <= ZMf)); assert z[0] == 0 and z[-1] == ZMf
L = A(lam)
E_ = lambda t: (-L * t).exp()
Wz = [arb(0)] * len(z)
for k in range(len(z) - 1):
    z0, z1 = A(Fr(z[k])), A(Fr(z[k + 1])); h = z1 - z0
    m0 = E_(z0) - E_(z1)
    F = lambda t: -t * E_(t) - E_(t) / L
    m1 = F(z1) - F(z0)
    Wz[k] = Wz[k] + (z1 * m0 - m1) / h; Wz[k + 1] = Wz[k + 1] + (m1 - z0 * m0) / h
wz = np.array([upa(w) for w in Wz])
tail = E_(A(ZM)) * (A(ZM) + 1 / L + arb(2).sqrt() * A(a))

up = lambda v: np.nextafter(v, INF)
WW = up(wx[:, None] * wx[None, :])
x2 = up(x * x); X2 = up(x2[:, None] + x2[None, :])
n = WW.size; gam = 1 + 4e-10; assert (n - 1) * 1.12e-16 < 2e-10
S = []
for k in range(len(z)):
    zz = up(z[k] * z[k])
    g = up(np.sqrt(up(X2 + zz)))
    s = math.nextafter(float(np.sum(up(WW * g))) * gam, INF)
    S.append(up(wz[k] * s))
S = np.array(S); assert len(S) < 1e6
total = math.nextafter(float(np.sum(S)) * gam, INF)
total = math.nextafter(total + upa(tail), INF)
print(f"a = {a} = {float(a)}, NX = {NX}, z points = {len(z)}, ZM = {ZM}")
print(f"tail <= {upa(tail):.3e};  sum of z-weights (arb) = {sum(Wz, arb(0)) + E_(A(ZM))}")
print(f"CERTIFIED: f(a) <= {total!r}   (so beta_TSP(3) <= this)")
print(f"  <= 0.9742543 : {total <= 0.9742543}")
