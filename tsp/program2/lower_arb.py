# INDEPENDENT rigorous lower bound for beta_TSP(3) (pair-penalty Lagrangian of NOTE.md, section 2).
# Written from the NOTE text only. Ball arithmetic (python-flint/arb); all case decisions on exact integers.
#   B = 2 lam E d2 + 2c - (P1 + P2)/2,   E d2 = Gamma(7/3) V^{-1/3},   V = 4 pi/3.
#   P1 = 8 pi lam int_{t0}^inf e^{-V t^3} (lam t + 2c)^3/3 dt, t0 = -2c/lam   (alternating-series evaluation, see below)
#   P2 = lam^2 int int_{al,be>=0, s>=0} 4 pi s^2 J(al,be;s) dal dbe, s = lam(al+be)+2c
#        (substitution (s,al) -> (al,be), be = q(s)-al, ds dal = lam dal dbe, from P2 = lam int 4 pi s^2 int_0^q J(al,q-al;s) dal ds).
# Cell bound (my argument, CHECK.md sec. 3): on [a0,a0+h]x[b0,b0+h], J(al,be;s) <= J(a0,b0;s) (J = P(X>al,Y>be) is monotone);
#   for fixed (a0,b0), s -> J(a0,b0;s) is nonincreasing inside each case region (it is increasing in the lens volume m, which is
#   nonincreasing in s) and can jump only at s = a0 and s = b0. Hence on s in [s_lo,s_hi]:
#   J <= max( J(a0,b0;s_lo), J(a0,b0;a0+) if s_lo < a0 <= s_hi, J(a0,b0;b0+) if s_lo < b0 <= s_hi ).
#   Weight: lam^2 4 pi int_cell s^2 = lam^2 4 pi h^2 (s_mid^2 + lam^2 h^2/6) for cells with s_lo >= 0;
#   cells crossing s = 0 use J <= 1 and s_hi^2 h^2.  Symmetry al <-> be halves the work.
# Truncation: [0,R]^2 plus a rigorous tail (CHECK.md sec. 3).
# Usage: python3 lower_arb.py K R_num   (h = 1/K, R = R_num/K * ... see below);  lam, c fixed to 5978/10000, -465/10000.
import sys, time
from flint import arb, ctx
ctx.prec = 64
K = int(sys.argv[1]) if len(sys.argv) > 1 else 500          # h = 1/K
R = arb(sys.argv[2]) if len(sys.argv) > 2 else arb(2)       # truncation box [0,R]^2 (R integer or simple decimal)
LN, LD = 5978, 10000          # lam = 5978/10000
CN = -465                      # c = -465/10000
lam = arb(LN) / LD; c = arb(CN) / LD
PI = arb.pi(); V = 4 * PI / 3
N = int((R * K).floor().mid().man_exp()[0]) if False else int(float((R * K).mid()))
D = LD * K                     # common denominator: al = 10000 i / D, s = (5978 (i+j) + 2*(-465) K) / D
h = arb(1) / K
al = [arb(i) / K for i in range(N + 2)]
Acub = [V * x * x * x for x in al]

def lens(i, j, Sn):            # lens volume |B(0,al_i) cap B(s e1, al_j)| at s = Sn/D, regime decided on integers
    An, Bn = LD * i, LD * j
    if Sn <= abs(An - Bn):
        return Acub[min(i, j)]
    if Sn >= An + Bn:
        return arb(0)
    a_, b_ = al[i], al[j]; s = arb(Sn) / D
    u = a_ + b_ - s; w = a_ - b_
    return PI * u * u * (s * s + 2 * s * (a_ + b_) - 3 * w * w) / (12 * s)

def J(i, j, Sn, fa, fb):       # P(X>al_i, Y>al_j) at distance s = Sn/D, case flags fa = [s<al_i], fb = [s<al_j]
    A, B = Acub[i], Acub[j]; m = lens(i, j, Sn); p0 = (m - A - B).exp()
    if fa and fb: return p0
    if fa: return p0 * (1 + B - m)
    if fb: return p0 * (1 + A - m)
    return p0 * ((1 + A - m) * (1 + B - m) + m)

t_start = time.time()
P2 = arb(0); crossing = 0; jumps = 0
two = 2 * LN
for i in range(N):
    An = LD * i
    for j in range(i, N):
        Bn = LD * j
        Slo = LN * (i + j) + 2 * CN * K
        Shi = Slo + two
        if Shi <= 0:
            continue
        mult = 1 if i == j else 2
        if Slo <= 0:
            shi = arb(Shi) / D
            P2 += mult * shi * shi * h * h            # J <= 1
            crossing += 1
            continue
        jm = J(i, j, Slo, Slo < An, Slo < Bn).upper()
        if Slo < An <= Shi:
            v = J(i, j, An, False, An < Bn).upper(); jumps += 1
            if v > jm: jm = v
        if Slo < Bn <= Shi:
            v = J(i, j, Bn, Bn < An, False).upper(); jumps += 1
            if v > jm: jm = v
        smid = arb(Slo + LN) / D
        P2 += mult * h * h * (smid * smid + lam * lam * h * h / 6) * jm
P2 = lam * lam * 4 * PI * P2

# tail outside [0,R]^2:  <= 16 pi lam^4 [ I2(R) I0 + I0(R) I2 ],  k = V/2,
#   I0 = int_0^inf (1+V t^3) e^{-k t^3} = Gamma(4/3) k^{-1/3} + V Gamma(4/3)/(3 k^{4/3}),  I2 = 1/(3k) + V/(3k^2),
#   I0(R), I2(R) <= (1+V) e^{-k R^3} (k R^3 + 1)/(3 k^2)   (R >= 1).
k = V / 2; G43 = (arb(4) / 3).gamma()
I0 = G43 / k ** (arb(1) / 3) + V * G43 / (3 * k ** (arb(4) / 3)); I2 = 1 / (3 * k) + V / (3 * k * k)
R3 = R * R * R
IR = (1 + V) * (-k * R3).exp() * (k * R3 + 1) / (3 * k * k)
tail = 16 * PI * (lam * lam) * (lam * lam) * (IR * I0 + IR * I2)

# P1: (lam t + 2c)^3 = sum_r C(3,r) lam^r t^r (2c)^{3-r};  int_{t0}^inf t^r e^{-Vt^3} = Gamma((r+1)/3)/(3 V^{(r+1)/3}) - int_0^{t0},
#   int_0^{t0} t^r e^{-Vt^3} dt = sum_n (-V)^n t0^{3n+r+1}/(n! (3n+r+1))  (alternating, terms decreasing: |error| <= first omitted term).
t0 = -2 * c / lam
def lowpart(r, nmax=12):
    s = arb(0); fact = arb(1)
    for n in range(nmax):
        if n > 0: fact *= n
        s += (-V) ** n * t0 ** (3 * n + r + 1) / (fact * (3 * n + r + 1))
    fact *= nmax
    err = V ** nmax * t0 ** (3 * nmax + r + 1) / (fact * (3 * nmax + r + 1))
    return s + arb(0, err.upper())
P1 = arb(0)
binom = [1, 3, 3, 1]
for r in range(4):
    full = (arb(r + 1) / 3).gamma() / (3 * V ** (arb(r + 1) / 3))
    P1 += binom[r] * lam ** r * (2 * c) ** (3 - r) * (full - lowpart(r))
P1 = 8 * PI * lam * P1 / 3

Ed2 = (arb(7) / 3).gamma() / V ** (arb(1) / 3)
Bnd = 2 * lam * Ed2 + 2 * c - (P1 + P2 + tail) / 2
print(f"lam = 5978/10000, c = -465/10000, h = 1/{K}, R = {R}, N = {N}; crossing cells {crossing}, jump evaluations {jumps}; {time.time()-t_start:.0f}s")
print(f"E d2 = {Ed2}\nP1 = {P1}\nP2 <= {P2.upper()}\ntail <= {tail.upper()}")
print(f"CERTIFIED: beta_TSP(3) >= {Bnd.lower()}")
for t in ("0.6599094", "0.6599", "0.659"):
    print(f"  > {t}: {bool(Bnd.lower() > arb(t))}")
