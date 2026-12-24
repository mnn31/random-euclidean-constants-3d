# mpmath reference values for the debug output of `tm_cert 8 8 0 1 dbg` (table sanity check, not part of the proof)
from mpmath import mp, quad, exp, sqrt, acos, pi
mp.dps=20
G=lambda c: quad(lambda r: r**6*exp(-c*r**3),[0,1,2.5])
for c in [1,3,5,7,9]: print('G',c,G(c))
def rad(u): return sqrt(1-u*u) if abs(u)<1 else 0
def lens(a,b,d):
    if a<=0 or b<=0 or d>=a+b: return 0
    if d<=abs(a-b): return pi*min(a,b)**2
    c1=(d*d+a*a-b*b)/(2*d*a); c2=(d*d+b*b-a*a)/(2*d*b); k=(-d+a+b)*(d+a-b)*(d-a+b)*(d+a+b)
    return a*a*acos(c1)+b*b*acos(c2)-sqrt(k)/2
def P(x,r): return quad(lambda u: pi*rad(u-x)**2-lens(rad(u-x),rad(u),r),[x-1,0])
def I(x2,xq,d): return quad(lambda u: lens(rad(u-x2),rad(u-xq),d),[max(x2,xq)-1,0])
for i in [0,2,4,6]:
    for j in [0,2,4,6]:
        print('cell',i,j,'P(x_lo,rho_hi)=%.6f'%P(i/8,(j+1)/8))
print('I0(.25,.5) %.6f  I0(.5,1) %.6f  Iq(.25,.5,.25) %.6f'%(I(.25,0,.5),I(.5,0,1),I(.5,.25,.25)))
