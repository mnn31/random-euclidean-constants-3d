# Rigorous UPPER bound for
#   (U) = int_0^{5/2} e^{-t omega/2} W(t) dr + T,   t = r^3.
# Method (CHECK.md section 4):
#   (U) <= Gamma(4/3) omega^{-1/3} + (Gamma(4/3)/3) int_R A(q)^{-4/3} dq + T,
#   A(q) = omega/2 + V_R(x) + |P(q)|,
#   int_R A^{-4/3} dq = 2 pi int_0^1 int_0^1 (1-x^2) v A(x, v sqrt(1-x^2))^{-4/3} dv dx,
# on cells [x_i, x_{i+1}] x [v_j, v_{j+1}] of a uniform NX x NV grid:
#   A >= c_ij + V_R(x),  c_ij = omega/2 + |P(x_{i+1}, v_j sqrt(1-x_{i+1}^2))|   (Lemmas M1, M2)
#   int_{x_i}^{x_{i+1}} (1-x^2) (c + V_R(x))^{-4/3} dx <= g(x_i) w0 + (g(x_{i+1}) - g(x_i)) w1
#   (chord bound, g convex: Lemma C).
# Usage: python3 ucert.py NX NV NPROC
import sys, time
from fmt import dec_up
from multiprocessing import Pool
from flint import arb, ctx
from pclosed import P_ball

PREC = 64


def column_sum(args):
    """Upper bound (exact man*2^exp) for the sum over cells i in [i0,i1), all j, of mv_j * S_ij."""
    i0, i1, NX, NV = args
    ctx.prec = PREC
    PI = arb.pi()
    om2 = 2 * PI / 3                     # omega/2
    four3 = arb(4) / 3
    tot = arb(0)
    hx = arb(1) / NX
    for i in range(i0, i1):
        x0 = arb(i) / NX                 # exact dyadic when NX is a power of 2
        x1 = arb(i + 1) / NX
        VR0 = PI * (x0 - x0 ** 3 / 3)
        VR1 = PI * (x1 - x1 ** 3 / 3)
        # w0 = int_{x0}^{x1} (1-x^2) dx ; w1 = int_{x0}^{x1} (1-x^2)(x-x0)/h dx
        w0 = (x1 - x0) - (x1 ** 3 - x0 ** 3) / 3
        F = lambda x: (x * x / 2 - x ** 4 / 4) - x0 * (x - x ** 3 / 3)
        w1 = (F(x1) - F(x0)) / hx
        s1 = (1 - x1 * x1).sqrt()        # sqrt(1 - x_{i+1}^2)
        col = arb(0)
        for j in range(NV):
            v0 = arb(j) / NV
            v1 = arb(j + 1) / NV
            if j == 0 or i + 1 == NX:
                Plo = arb(0)             # rho = 0: |P| = 0 (Lemma P0); in any case |P| >= 0
            else:
                P = P_ball(x1, v0 * s1, PI)
                Plo = P.lower()
                if not Plo.is_finite():
                    raise ArithmeticError("non-finite P")
                if Plo < 0:
                    Plo = arb(0)
            c = (om2 + Plo).lower()      # exact lower bound of omega/2 + |P|
            g0 = (c + VR0) ** (-four3)
            g1 = (c + VR1) ** (-four3)
            S = g0 * w0 + (g1 - g0) * w1
            mv = (v1 * v1 - v0 * v0) / 2
            col += S * mv
        tot += col
    u = tot.upper()                      # exact upper end; returned as (man, exp) since arb does not pickle
    if not u.is_finite():
        raise ArithmeticError("non-finite sum")
    m, e = u.man_exp()
    return (int(m), int(e))


def main():
    NX = int(sys.argv[1]); NV = int(sys.argv[2]); NP = int(sys.argv[3]) if len(sys.argv) > 3 else 2
    t0 = time.time()
    ctx.prec = PREC
    # split the x-range into chunks for the worker pool
    nch = max(NP * 8, 1)
    edges = [round(k * NX / nch) for k in range(nch + 1)]
    tasks = [(edges[k], edges[k + 1], NX, NV) for k in range(nch) if edges[k] < edges[k + 1]]
    with Pool(NP) as pool:
        parts = pool.map(column_sum, tasks)
    ctx.prec = PREC
    S = arb(0)
    for (m, e) in parts:
        S += arb(m) * arb(2) ** e          # exact reconstruction of each part's upper end
    PI = arb.pi()
    om = 4 * PI / 3
    G43 = (arb(4) / 3).gamma()
    base = G43 * om ** (-arb(1) / 3)                 # int_0^inf e^{-omega r^3} dr
    qpart = G43 / 3 * 2 * PI * S                     # (Gamma(4/3)/3) int_R A^{-4/3} dq upper bound
    R = arb(5) / 2
    c = 5 * PI / 12
    T = 2 * PI / (3 * R * R) * (-c * R ** 3).exp() * (R ** 3 / c + 1 / c ** 2)
    total = base + qpart + T
    el = time.time() - t0
    print("grid NX=%d NV=%d, workers=%d, prec=%d bits" % (NX, NV, NP, PREC))
    print("int_0^inf e^{-omega r^3} dr  in", base.str(20))
    print("q-part upper ball            in", qpart.str(20))
    print("T(5/2)                       in", T.str(10))
    print("total ball                     ", total.str(20))
    print("CERTIFIED: (U) <= %s" % dec_up(total, 6))
    print("wall time %.1f s" % el)


if __name__ == "__main__":
    main()
