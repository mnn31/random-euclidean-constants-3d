# RIGOROUS lower bound for beta_MM(3): 3D transcription of Eriksson's "charge at the other endpoint" (NOTE.md, section 5).
# Ball arithmetic (python-flint / arb): every quantity is an enclosure; the final bound is the LOWER end of a ball.
# Statement certified (see NOTE.md, Proposition 2):
#   beta_MM(3) >= ER/2 + (1/2) * int_0^a Lambda(x) dx,
#   Lambda(x) = [ g1(0) - g1(B(x)) - 4 pi int_1^{m(x)} s^2 J(s,c) ( g4(A(s,c)) - g4(A(s,c)+B(x)) ) ds ]_+ ,
#   b = 1 - x/a, c = c(s,x) = b + (s-1)/a, m = 1 + x/(1-a),
#   B(x) = |B(e1,b) \ B(0,1)|,  A(s,c) = |B(s e1,c) \ B(0,1)|,  J = (1+U)/2, U = (s^2+1-c^2)/(2s),
#   g_k(v) = (4 pi/3) Gamma(k/3+1) / (4 pi/3 + v)^{(k+3)/3}  ( = E[R^k e^{-v R^3}] with R ~ 4 pi r^2 e^{-4 pi r^3/3} dr ).
# Integration: Lambda >= 0, so int_0^a Lambda >= sum over x-cells of width * max(0, lower(Lambda on the cell)).
# On an x-cell the inner integral is bounded ABOVE by int_1^{m_hi} of the integrand, with the integrand bounded above on
# each s-cell by its ball enclosure over the box (s-cell x x-cell); the integrand is >= 0 so extending to m_hi is safe.
# Usage: python3 cert_e3.py [NX] [NS] [a_num/a_den]
import sys
from fractions import Fraction
from flint import arb, ctx
ctx.prec = 80
NX = int(sys.argv[1]) if len(sys.argv) > 1 else 240
NS = int(sys.argv[2]) if len(sys.argv) > 2 else 160
af = Fraction(sys.argv[3]) if len(sys.argv) > 3 else Fraction(3, 4)
a = arb(af.numerator) / af.denominator
PI = arb.pi()
K = 4 * PI / 3
G43 = arb(4) / 3; G43 = G43.gamma()
G73 = (arb(7) / 3).gamma()

def box(lo, hi):                       # ball containing [lo, hi] (lo, hi exact Fractions)
    lo_a = arb(lo.numerator) / lo.denominator; hi_a = arb(hi.numerator) / hi.denominator
    return lo_a.union(hi_a)

def g1(v): return K * G43 / (K + v) ** (arb(4) / 3)
def g4(v): return K * G73 / (K + v) ** (arb(7) / 3)

def lens(R1, R2, d):                   # |B(0,R1) cap B(d e1,R2)|, valid for |R1-R2| <= d <= R1+R2
    u = R1 + R2 - d; w = R1 - R2          # explicit products: arb '**' on a ball containing 0 returns nan
    return PI * u * u * (d * d + 2 * d * (R1 + R2) - 3 * w * w) / (12 * d)

def outside(s, c):                     # |B(s e1, c) \ B(0,1)|
    return K * c * c * c - lens(arb(1), c, s)

def positive(x):                       # rigorously > 0 ?
    return x > 0

ER = G43 / K ** (arb(1) / 3)
one = Fraction(1)
xmax = af                              # Lambda(x) for x in [0,a)
total = arb(0)
crude = 0
lines = []
for i in range(NX):
    xl = xmax * i / NX; xh = xmax * (i + 1) / NX
    X = box(xl, xh)
    b = 1 - X / a
    B = outside(arb(1), b)             # needs |1-b| <= 1 <= 1+b : b in (0,1]  (b>0 except the last cell)
    if not positive(b - 0):            # last cell may touch b = 0: Lambda >= 0, just skip (contributes >= 0)
        continue
    first = g1(arb(0)) - g1(B)
    mh = one + xh / (one - af)         # upper end of m over the cell
    fail = arb(0)
    for j in range(NS):
        sl = one + (mh - one) * j / NS; sh = one + (mh - one) * (j + 1) / NS
        S = box(sl, sh)
        c = b + (S - 1) / a
        ok = positive(S - abs(c - 1)) and positive(c + 1 - S) and positive(c)
        if ok:
            U = (S * S + 1 - c * c) / (2 * S)
            J = (1 + U) / 2
            Jup = min(J.upper(), arb(1))               # J <= 1 always
            Jup = max(Jup, arb(0))
            A = outside(S, c)
            diff = g4(A) - g4(A + B)                   # = E[R^4 e^{-AR^3}(1-e^{-BR^3})] >= 0
            f_up = (S * S).upper() * Jup * max(diff.upper(), arb(0))
        else:                                          # crude, still rigorous: J<=1, diff <= g4(0)
            crude += 1
            f_up = (S * S).upper() * g4(arb(0)).upper()
        w = arb((sh - sl).numerator) / (sh - sl).denominator
        fail += w * f_up
    lam_lo = (first - 4 * PI * fail).lower()
    if lam_lo > 0:
        w = arb((xh - xl).numerator) / (xh - xl).denominator
        total += w * lam_lo
    lines.append((float(xl), float(lam_lo)))

bound = ER / 2 + total / 2
print(f"a = {af}, NX = {NX}, NS = {NS}, prec = {ctx.prec} bits")
print(f"ER/2 = {ER/2}")
print(f"int_0^a Lambda >= {total.lower()}")
print(f"boxes using the crude fallback: {crude}")
print(f"CERTIFIED: beta_MM(3) >= {bound.lower()}   (ball {bound})")
for t in (Fraction(2934, 10000), Fraction(2930, 10000), Fraction(29, 100)):
    print(f"  bound > {t} : {bool(bound.lower() > arb(t.numerator)/t.denominator)}")
