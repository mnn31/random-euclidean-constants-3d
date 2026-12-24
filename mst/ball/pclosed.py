# Closed form for |P(q)|, q = (x, rho), in arb ball arithmetic.
# See CHECK.md, section 3, for the derivation.
#
#   |P(x,rho)| = cap(x) - Phi(d/2, 0, -x/d) - Phi(d/2, x, x/d),   d = sqrt(x^2+rho^2),
#   cap(x)     = pi (1-x)^2 (2+x)/3,
#   Phi(h1,h2,ct) = |B(0,1) n {n1.p >= h1} n {n2.p >= h2}|,  n1.n2 = ct, |n1 x n2| = st,
#                 = (A_S - h1 Seg(s1, (h2 - h1 ct)/st) - h2 Seg(s2, (h1 - h2 ct)/st)) / 3,
#   A_S        = 2 (pi - acos(CP) - h1 acos(C1) - h2 acos(C2)),
#   CP = (ct - h1 h2)/(s1 s2),  C1 = (h2 - ct h1)/(st s1),  C2 = (h1 - ct h2)/(st s2),
#   s_i = sqrt(1 - h_i^2),  Seg(R, delta) = R^2 acos(delta/R) - delta sqrt(R^2 - delta^2),
# with every acos argument clamped to [-1,1] and every sqrt argument clamped to [0,inf).
from flint import arb

ONE = arb(1)
MONE = arb(-1)
ZERO = arb(0)


def acos_cl(z):
    """Ball containing acos(clamp(t,-1,1)) for every t in the ball z.
    acos is decreasing on [-1,1], so the range is [acos(hi'), acos(lo')]
    with lo' = max(lo,-1), hi' = min(hi,1); both are exact points."""
    lo = z.lower()
    hi = z.upper()
    if not (lo.is_finite() and hi.is_finite()):
        raise ArithmeticError("non-finite acos argument")
    if lo < MONE:
        lo = MONE
    if lo > ONE:
        lo = ONE
    if hi > ONE:
        hi = ONE
    if hi < MONE:
        hi = MONE
    return hi.acos().union(lo.acos())


def sqrt_nn(z):
    """Ball containing sqrt(max(t,0)) for every t in z (sqrt is increasing)."""
    lo = z.lower()
    hi = z.upper()
    if not (lo.is_finite() and hi.is_finite()):
        raise ArithmeticError("non-finite sqrt argument")
    if lo < ZERO:
        lo = ZERO
    if hi < ZERO:
        hi = ZERO
    return lo.sqrt().union(hi.sqrt())


def seg(R, delta):
    """Area of {w in R^2 : |w| <= R, w.u >= delta} for a unit vector u, R > 0."""
    return R * R * acos_cl(delta / R) - delta * sqrt_nn(R * R - delta * delta)


def phi(h1, h2, ct, st, PI):
    """|B(0,1) n {n1.p >= h1} n {n2.p >= h2}| for 0 <= h1, h2 < 1, n1.n2 = ct = cos(theta),
    st = sin(theta) > 0."""
    s1 = sqrt_nn(1 - h1 * h1)
    s2 = sqrt_nn(1 - h2 * h2)
    CP = (ct - h1 * h2) / (s1 * s2)
    C1 = (h2 - ct * h1) / (st * s1)
    C2 = (h1 - ct * h2) / (st * s2)
    AS = 2 * (PI - acos_cl(CP) - h1 * acos_cl(C1) - h2 * acos_cl(C2))
    F1 = seg(s1, (h2 - h1 * ct) / st)
    F2 = seg(s2, (h1 - h2 * ct) / st)
    return (AS - h1 * F1 - h2 * F2) / 3


def cap(x, PI):
    return PI * (1 - x) * (1 - x) * (2 + x) / 3


def P_ball(x, rho, PI=None):
    """Ball containing |P(x,rho)| for 0 <= x < 1, rho > 0, x^2 + rho^2 <= 1.
    (rho = 0 must be handled by the caller: |P(x,0)| = 0, CHECK.md Lemma P0.)"""
    if PI is None:
        PI = arb.pi()
    d = (x * x + rho * rho).sqrt()
    h1 = d / 2
    ct = x / d
    st = rho / d
    v = cap(x, PI) - phi(h1, ZERO, -ct, st, PI) - phi(h1, x, ct, st, PI)
    return v
