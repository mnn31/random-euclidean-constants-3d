# Certified lower (and upper) bound for
#   P = K7 int_0^1 dt int_0^1 du h(t,u),   K7 = 8 pi^2 Gamma(7/3)/3,
#   h(t,u) = w(t) sigma(t, c(t,u)),  w(t) = t^2 (t+1)/2 a(t)^(-7/3),  c(t,u) = -1/2 + u (t+1)/2
# (substitution c = -1/2 + u(t+1)/2, dc = (t+1)/2 du, of the NOTE section 4 formula).
# No numerical integration routine is used.  Method: N x N grid of cells; on each cell (h is C^1, indeed
# real-analytic, on the closed unit square: Q >= 1/... > 0, 1 - c^2 >= 3/4, a >= 4 pi/3), by the mean-value
# theorem and int_cell (z - z_m) dz = 0:
#   |int_cell h - area h(z_m)| <= area * sum_i width(G_i) * Delta_i / 4,
# where G_i is an arb-ball enclosure of d h / d z_i over the whole cell (ball arithmetic = rigorous
# interval arithmetic).  Summing gives a certified enclosure [lower, upper] of P.
import sys, time
from flint import arb, ctx
ctx.prec = 64
N = int(sys.argv[1]) if len(sys.argv) > 1 else 256
t_start = time.time()
pi = arb.pi(); s3 = arb(3).sqrt(); omega = 4*pi/3
def J(d):  return pi*(4+d)*(2-d)**2/12            # 0 <= d <= 2 here (d = t in [0,1])
def Jp(d): return -pi*(4-d*d)/4                   # J'(d)
def parts(t, u):
    """value and partial derivatives of h at (t,u); t,u may be balls covering a cell"""
    c = -arb(1)/2 + u*(t+1)/2
    c_t = u/2; c_u = (t+1)/2
    S = (1 - c*c).sqrt()
    Q = 1 + t*t - t*c + s3*t*S
    sq = Q.sqrt()
    sig = 1 + t - sq
    # Q_t at fixed c, Q_c at fixed t
    Q_t = 2*t - c + s3*S
    Q_c = -t - s3*t*c/S
    sig_t = 1 - Q_t/(2*sq)
    sig_c = -Q_c/(2*sq)
    a = 2*omega - J(t); a_t = -Jp(t)
    am73 = a**(-arb(7)/3)
    w = t*t*(t+1)/2*am73
    w_t = (t*(t+1) + t*t/2)*am73 + t*t*(t+1)/2*(-arb(7)/3)*am73/a*a_t
    h = w*sig
    h_t = w_t*sig + w*(sig_t + sig_c*c_t)
    h_u = w*sig_c*c_u
    return h, h_t, h_u
lo = arb(0); hi = arb(0)
dt = arb(1)/N
for i in range(N):
    tm = arb(2*i+1)/(2*N)   # cell centre (exact)
    T = tm + arb(0, 1)/(2*N)  # ball covering [i/N, (i+1)/N]
    for j in range(N):
        um = arb(2*j+1)/(2*N); U = um + arb(0, 1)/(2*N)
        hm, _, _ = parts(tm, um)
        _, Gt, Gu = parts(T, U)
        rem = (2*Gt.rad() + 2*Gu.rad())*dt/4          # width(G) = 2 rad
        lo += (hm.lower() - rem)
        hi += (hm.upper() + rem)
area = dt*dt
K7 = 8*pi**2*(arb(7)/3).gamma()/3
Plo = (K7*lo*area).lower(); Phi = (K7*hi*area).upper()
print("N =", N, " prec =", ctx.prec)
print("K7 =", K7)
print("certified P in [%s, %s]" % (Plo.str(12, radius=False), Phi.str(12, radius=False)))
print("P_lower =", Plo.str(15, radius=False))
print("time %.1f s" % (time.time() - t_start))
