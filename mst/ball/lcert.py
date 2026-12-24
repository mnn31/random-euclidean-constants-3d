# Rigorous LOWER bound for
#   (L) = int_0^{5/2} max(f1(r), f2(r)) dr.
# Method (CHECK.md section 2): for any split point r*,
#   (L) >= int_0^{r*} f1 dr + int_{r*}^{5/2} f2 dr = I1 + I2 + I3,
#   I1 = int_0^{r*} (8 e^{-c r^3} - 3)/5 dr,                   c = 5 pi/12,
#   I2 = int_{r*}^{5/2} e^{-omega r^3} dr,
#   I3 = 2 pi int_0^1 u^2 J(u) du,   J(u) = int_{r*}^{5/2} r^3 e^{-r^3 V(u)} dr
#      = V^{-4/3} (Gamma(4/3, V r*^3) - Gamma(4/3, V (5/2)^3)) / 3,
#   V(u) = pi (4/3 + u - u^3/12).
# All integrals by acb.integral (arb's rigorous Gauss-Legendre/Petras integrator).
# Usage: python3 lcert.py [check]
import sys, time
from flint import arb, acb, ctx
from fmt import dec_down

ctx.prec = 80
PI = arb.pi()
OM = 4 * PI / 3
C = 5 * PI / 12
B = arb(5) / 2
RSTAR = arb(0.8619267689371248)   # exact binary64 value; any split point gives a valid bound
NAN = acb("nan")
TOL = arb(2) ** -60
S43 = acb(4) / 3


def V(u):
    return PI * (arb(4) / 3 + u - u ** 3 / 12)


def f1(r, an):          # entire in r
    return (8 * (-C * r ** 3).exp() - 3) / 5


def e_om(r, an):        # entire in r
    return (-OM * r ** 3).exp()


def g3(u, an):
    """u^2 J(u).  V^{-4/3} and Gamma(4/3, z) are analytic for Re z > 0 (principal branches),
    so on an analytic call we require Re V(u) > 0 on the whole ball."""
    Vu = V(u)
    if an and not (Vu.real > 0):
        return NAN
    a3 = acb(RSTAR) ** 3
    b3 = acb(B) ** 3
    J = Vu ** (-S43) * ((Vu * a3).gamma_upper(S43) - (Vu * b3).gamma_upper(S43)) / 3
    return u * u * J


def integ(f, a, b):
    I = acb.integral(f, acb(a), acb(b), rel_tol=TOL, abs_tol=TOL, eval_limit=10 ** 7)
    if not (I.real.is_finite() and I.imag.contains(0)):
        raise ArithmeticError("integration failed")
    return I.real


def main():
    t0 = time.time()
    I1 = integ(f1, 0, RSTAR)
    I2 = integ(e_om, RSTAR, B)
    I3 = 2 * PI * integ(g3, 0, 1)
    L = I1 + I2 + I3
    print("prec %d bits, split r* = %s" % (ctx.prec, RSTAR.str(20)))
    print("I1 = int_0^r* f1           in", I1.str(20))
    print("I2 = int_r*^5/2 e^-om r^3  in", I2.str(20))
    print("I3 = 2pi int u^2 J(u) du   in", I3.str(20))
    print("sum                        in", L.str(20))
    print("CERTIFIED: (L) >= %s   (8 digits: %s)" % (dec_down(L, 6), dec_down(L, 8)))
    print("time %.1f s" % (time.time() - t0))
    if len(sys.argv) > 1 and sys.argv[1] == "check":
        cross_checks(I1, I3)
    # crossing sanity (not needed for validity, not part of the certificate): sign of f1 - f2 at a few points
    for r in ["0.5", "0.86", "0.8619", "0.862", "0.87", "1.5"]:
        rr = arb(r)
        f2v = (-OM * rr ** 3).exp() + 2 * PI * rr ** 3 * integ(
            lambda u, an: u * u * (-(acb(rr) ** 3) * V(u)).exp(), 0, 1)
        print("r=%s  f1-f2 in %s" % (r, (f1(rr, False) - f2v).str(8)))


def cross_checks(I1, I3):
    """Independent re-computations of I1 and I3 (CHECK.md section 2)."""
    t0 = time.time()
    # I1 by the lower incomplete gamma function:
    #   int_0^a e^{-c r^3} dr = c^{-1/3} gamma(1/3, c a^3) / 3
    s13 = arb(1) / 3
    E = C ** (-s13) * (C * RSTAR ** 3).gamma_lower(s13) / 3
    I1b = (8 * E - 3 * RSTAR) / 5
    print("check I1 via gamma_lower   in", I1b.str(20), " overlap:", I1b.overlaps(I1))
    # I3 bracketed WITHOUT nested quadrature and without the Gamma closed form:
    # J(u) = int_{r*}^{5/2} r^3 e^{-r^3 V(u)} dr is decreasing in u (V is increasing), so with u_k = k/NK
    #   sum_k w_k J(u_k) <= int_0^1 u^2 J(u) du <= sum_k w_k J(u_{k-1}),  w_k = (u_k^3 - u_{k-1}^3)/3,
    # and each J(u_k) is one single-level acb.integral of an entire integrand at an exact point.
    NK = 64
    Js = []
    for k in range(NK + 1):
        Vk = acb(V(arb(k) / NK))
        Js.append(integ(lambda r, an, Vk=Vk: r ** 3 * (-(r ** 3) * Vk).exp(), RSTAR, B))
    lo = arb(0); hi = arb(0)
    for k in range(1, NK + 1):
        w = (arb(k) ** 3 - arb(k - 1) ** 3) / (3 * arb(NK) ** 3)
        lo += w * Js[k]; hi += w * Js[k - 1]
    lo = 2 * PI * lo; hi = 2 * PI * hi
    ok = (lo.lower() <= I3.upper()) and (I3.lower() <= hi.upper())
    print("check I3 bracket (u-cells, single-level r-integrals): [%s, %s]  contains I3: %s"
          % (lo.lower().str(12), hi.upper().str(12), ok))
    print("cross-check time %.1f s" % (time.time() - t0))


if __name__ == "__main__":
    main()
