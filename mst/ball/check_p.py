# Validation of the closed form for |P(x,rho)| (pclosed.py) against an independent
# rigorous computation by slicing (acb.integral on the planar disc-difference area).
# Usage: python3 check_p.py NPOINTS SEED
import sys, time, random
from flint import arb, acb, ctx
from pclosed import P_ball

ctx.prec = 80
PI = arb.pi()
NAN = acb("nan")


def acb_safe_acos(z):
    # acos is analytic off (-inf,-1] u [1,inf) on the real axis
    return (not z.imag.contains(0)) or (z.real > -1 and z.real < 1)


def acb_safe_sqrt(z):
    # principal sqrt is analytic off (-inf,0]
    return (not z.imag.contains(0)) or (z.real > 0)


def phi_int(s, x, rho, analytic):
    """|D_a \\ D_b| in the slice p_1 = s when the two circles cross (CHECK.md (3.1))."""
    a2 = 1 - (s - x) ** 2
    b2 = 1 - s * s
    if analytic and not (acb_safe_sqrt(a2) and acb_safe_sqrt(b2)):
        return NAN
    a = a2.sqrt()
    b = b2.sqrt()
    r2 = rho * rho
    ca = (r2 + a2 - b2) / (2 * rho * a)
    cb = (r2 + b2 - a2) / (2 * rho * b)
    K = 4 * r2 * a2 - (r2 + a2 - b2) ** 2
    if analytic and not (acb_safe_acos(ca) and acb_safe_acos(cb) and acb_safe_sqrt(K)):
        return NAN
    lens = a2 * ca.acos() + b2 * cb.acos() - K.sqrt() / 2
    return PI * a2 - lens


def P_slice(x, rho, eps=arb(2) ** -40):
    """Rigorous ball for |P(x,rho)| = int_{x-1}^0 |D_a(s) \\ D_b(s)| ds, independent of pclosed."""
    d2 = x * x + rho * rho
    d = d2.sqrt()
    Rc = (1 - d2 / 4).sqrt()
    sstar = x / 2 - Rc * rho / d            # first slice where the circles cross
    nested = rho * rho < 2 * x - x * x       # at s = x-1 the point q-e1 lies inside D_b
    disjoint = rho * rho > 2 * x - x * x
    assert nested or disjoint
    lo_end = x - 1
    total = arb(0)
    s_lo = arb(sstar.mid()) - eps          # exact dyadics around s*
    s_hi = arb(sstar.mid()) + eps
    assert s_lo < sstar and sstar < s_hi
    if not (s_hi < 0):
        # no crossing slice of positive length below 0: either nested or disjoint on all of [x-1,0]
        if sstar > 0:
            return arb(0) if nested else cap_exact(x)
        raise ValueError("s* too close to 0")
    if s_lo > lo_end:
        if disjoint:
            # int_{x-1}^{s_lo} pi (1 - (s-x)^2) ds
            w = s_lo - x
            total += PI * ((w + 1) - (w ** 3 + 1) / 3)
        # piece [s_lo, s_hi]: 0 <= phi <= pi
        total += arb(0).union(PI * (s_hi - s_lo))
        start = s_hi
    else:
        # s* within eps of x-1: phi in [0, pi] on [x-1, s_hi]
        total += arb(0).union(PI * (s_hi - lo_end))
        start = s_hi
    xa, ra = acb(x), acb(rho)
    I = acb.integral(lambda s, an: phi_int(s, xa, ra, an), acb(start), acb(0),
                     rel_tol=arb(2) ** -50, abs_tol=arb(2) ** -50, eval_limit=10 ** 6)
    if not I.imag.contains(0) or not I.real.is_finite():
        raise ArithmeticError("bad integral")
    return total + I.real


def cap_exact(x):
    return PI * (1 - x) ** 2 * (2 + x) / 3


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    rnd = random.Random(seed)
    t0 = time.time()
    # exact special value: q = (0,1,0): |P| = 2pi/3 - (5pi/12)/2 = 11 pi/24
    v = P_ball(arb(0), arb(1))
    print("P(0,1) closed form", v, " 11pi/24 =", 11 * PI / 24, " overlap:", v.overlaps(11 * PI / 24))
    assert v.overlaps(11 * PI / 24)
    worst = 0.0
    fails = 0
    for k in range(n):
        while True:
            x = arb(rnd.random())
            rho = arb(rnd.random())
            if x * x + rho * rho < 1 and rho > arb("1e-3"):
                break
        c = P_ball(x, rho)
        sl = P_slice(x, rho)
        ok = c.overlaps(sl)
        diff = abs(float(c.mid()) - float(sl.mid()))
        worst = max(worst, diff)
        if not ok:
            fails += 1
            print("MISMATCH", x, rho, c, sl)
        if k < 10 or k % 50 == 0:
            print("x=%.6f rho=%.6f closed=%s slice=%s" % (float(x.mid()), float(rho.mid()), c.str(12), sl.str(12)))
    print("points %d  mismatches %d  max |mid difference| %.3e  time %.1fs" % (n, fails, worst, time.time() - t0))
    # monotonicity spot checks (not used in the proof; the proof is Lemmas M1, M2)
    bad = 0
    for k in range(2000):
        x = rnd.random() * 0.98
        r = rnd.random() * (1 - x * x) ** 0.5 * 0.98 + 1e-3
        if x * x + r * r >= 1:
            continue
        p = float(P_ball(arb(x), arb(r)).mid())
        dx = 1e-3
        if x + dx < 1 and (x + dx) ** 2 + r * r < 1:
            if float(P_ball(arb(x + dx), arb(r)).mid()) > p + 1e-12:
                bad += 1
        if x * x + (r + dx) ** 2 < 1:
            if float(P_ball(arb(x), arb(r + dx)).mid()) < p - 1e-12:
                bad += 1
    print("monotonicity spot-check violations:", bad)
    sys.exit(1 if fails or bad else 0)
