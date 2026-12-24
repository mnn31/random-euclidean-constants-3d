# Rigorous pair-penalty lower bound; usage: lam c NS NW SMAX  (certificate run: 0.5978 -0.0465 12800 6400 3.5)
# Rigorous lower bound for beta_TSP(3) via the pair-penalty Lagrangian with u = lam d2 + c (python-flint arb).
# B = 2 lam E d2 + 2c - P/2,  P = int_0^inf 4 pi s^2 Ephi(s) ds,
# Ephi(s) = 2 lam T(q) + lam int_0^q Jt(a, q-a; s) da,  q = (s - 2c)/lam,  T(q) = int_q^inf e^{-V a^3} da,
# Jt(a, b; s) = P(X > a, Y > b) from the Poisson counts in B(0,a) \ B(y,b), B(y,b) \ B(0,a), B(0,a) n B(y,b).
# Part 1 (tail term): single-level acb.integral in s.  Part 2: 2D cells in (s, w), a = w q, b = (1-w) q, enclosure of
# the integrand on each cell by ball arithmetic (all case splits resolved by taking the hull of the possible formulas).
import sys, time
from flint import arb, acb, ctx
ctx.prec=64
lam=arb(sys.argv[1]); c=arb(sys.argv[2]); NS=int(sys.argv[3]); NW=int(sys.argv[4]); SMAX=arb(sys.argv[5])
PI=arb.pi(); V=4*PI/3
Ed2=(arb(7)/3).gamma()/V**(arb(1)/3)
def hull(*xs):
    r=xs[0]
    for x in xs[1:]: r=r.union(x)
    return r
def amin(a,b):
    if a<b: return a
    if b<a: return b
    return hull(a,b)
def lens(a,b,s):
    full=V*amin(a,b)**3
    if s>=a+b: return arb(0)
    if s<=abs(a-b) if True else False: return full
    d=abs(a-b)
    inner_ok=(s>d) and (s<a+b) and (s>0)
    if inner_ok:
        return PI*(a+b-s)**2*(s*s+2*s*(a+b)-3*(a-b)**2)/(12*s)
    # ambiguous: true value lies in [0, full]
    return hull(arb(0),full)
def joint(a,b,s):
    A=V*a**3; B=V*b**3; m=lens(a,b,s); p0=(-(A+B-m)).exp()
    f11=p0; f10=p0*(1+B-m); f01=p0*(1+A-m); f00=p0*(1+(A-m)+(B-m)+(A-m)*(B-m)+m)
    ea = True if s<a else (False if s>a else None)
    eb = True if s<b else (False if s>b else None)
    cand=[]
    for x in ([True,False] if ea is None else [ea]):
        for y in ([True,False] if eb is None else [eb]):
            cand.append({(True,True):f11,(True,False):f10,(False,True):f01,(False,False):f00}[(x,y)])
    return hull(*cand)
T0=time.time()
# Part 1: int_0^S1 4 pi s^2 2 lam T(q(s)) ds, T(q) = (1/3) V^{-1/3} Gamma(1/3, V q^3)
# P1 over ALL s >= 0 (Tonelli): 8 pi lam int_{a >= a0} e^{-V a^3} (lam a + 2c)^3 / 3 da, a0 = -2c/lam
# (q(s) <= a  <=>  s <= lam a + 2c). Entire integrand: acb.integral on [a0, 12]; tail a > 12 is < e^{-7000}.
a0=-2*c/lam
P1=acb.integral(lambda x,an: 8*acb(PI)*acb(lam)*(-acb(V)*x**3).exp()*(acb(lam)*x+2*acb(c))**3/3,acb(a0),12,rel_tol=2.0**-40).real
P1=P1+arb(10)**-3000
# Part 2: cells
P2=arb(0)
for i in range(NS):
    s=(SMAX*i/NS).union(SMAX*(i+1)/NS); ds=SMAX/NS
    q=(s-2*c)/lam; q0=(SMAX*i/NS-2*c)/lam
    row=arb(0)
    for j in range(NW):
        w=(arb(j)/NW).union(arb(j+1)/NW)
        # J(a,b;s) is decreasing in a and in b (event inclusion): use the lower corner, exact points
        a=arb(j)/NW*q0; b=(1-arb(j+1)/NW)*q0
        row+=joint(a,b,s)
    P2+=4*PI*s*s*lam*q*row/NW*ds
P2=arb(P2.upper())
# Tail of part 2 (s > SMAX) and of part 1 (s > 6): phi <= (lam (D0+Dy) - s)_+, D0, Dy = d2 in Pi alone,
#   E phi <= 2 lam [ E D 1{D>t} + sqrt(E D^2 P(D>t)) ], t = s/(2 lam);  E D 1{D>t} = t P(D>t) + int_t^inf P(D>x) dx.
# P(D>x) = e^{-Vx^3}(1+Vx^3).  The bound is summed on cells of width 0.01 on [SMAX, 40] (monotone, see below); beyond 40 it is < 1e-1000.
ED2sq=(arb(8)/3).gamma()/V**(arb(2)/3)
def tb(s):
    t=s/(2*lam); z=V*t**3
    PD=(-z).exp()*(1+z)
    I=V**(-arb(1)/3)/3*(z.gamma_upper(arb(1)/3)+z.gamma_upper(arb(4)/3)) if hasattr(z,'gamma_upper') else None
    return 4*PI*s*s*2*lam*(t*PD+I+(ED2sq*PD).sqrt())
TAIL=arb(0); h=arb(1)/100; k=0
x=SMAX
while x<40:
    # each factor of tb except s^2 is decreasing in s here (z = V t^3 > 90): evaluate at the left end, s^2 at the right
    TAIL+=h*tb(x)*((x+h)/x)**2; x=x+h
TAIL=arb(TAIL.upper())+arb(10)**-1000
P=P1+P2+TAIL
B=2*lam*Ed2+2*c-P/2
print("lam=%s c=%s NS=%d NW=%d SMAX=%s | P1=%s P2<=%s tail<=%s | beta_TSP(3) >= %s  (%.0fs)"%(sys.argv[1],sys.argv[2],NS,NW,sys.argv[5],
   P1.str(10),P2.str(10),TAIL.upper().str(3,radius=False),B.lower().str(10,radius=False),time.time()-T0))
