# Own float check of the test values of SPEC.md section 7 (Monte Carlo volumes; not part of the certificate)
import math, numpy as np
a,b0=0.75,0.32; K=4*math.pi/3; rng=np.random.default_rng(11)
def lens(R1,R2,d):
    if d>=R1+R2: return 0.0
    if d<=abs(R1-R2): return K*min(R1,R2)**3
    return math.pi*(R1+R2-d)**2*(d*d+2*d*(R1+R2)-3*(R1-R2)**2)/(12*d)
def b_(x): return 1-x/a
def m_(x): return 1+x/(1-a)
def c_(x,s): return b_(x)+(s-1)/a
Bt=lambda b: b**3*(8+3*b)/16
def mc(test,lo,hi,n=4_000_000):
    p=lo+(hi-lo)*rng.random((n,3)); return test(p).mean()*np.prod(hi-lo)/K
def inb(p,c,r): return ((p-np.array(c))**2).sum(1)<r*r
print('E r / 2', math.gamma(4/3)*K**(-1/3)/2)
# I1, I2 (Vcut = 0)
n=4000; I1=0; I2=0
for i in range(n):
    x=(i+0.5)*b0/n; b=b_(x); m=m_(x); I1+=(1-(1+Bt(b))**(-4/3))*b0/n
    ns=300; hs=(m-1)/ns
    for j in range(ns):
        s=1+(j+0.5)*hs; c=c_(x,s); At=c**3-lens(1,c,s)/K; U=(s*s+1-c*c)/(2*s)
        I2+=2*s*s*(U+1)*((1+At)**(-7/3)-(1+At+Bt(b))**(-7/3))*hs*b0/n
print('I1',I1,'I2 (Vcut=0)',I2,'(E r/2)(1+I1-I2)',math.gamma(4/3)*K**(-1/3)/2*(1+I1-I2))
# A
x,s,u=0.1,1.2,-0.2; b=b_(x); c=c_(x,s); z=np.array([s*u,s*math.sqrt(1-u*u),0]); e1=np.array([1.0,0,0])
At=c**3-lens(1,c,s)/K
Vcut=mc(lambda p: inb(p,e1,b)&inb(p,z,c)&~inb(p,[0,0,0],1), e1-b, e1+b)
f=lambda v:(1+v)**(-7/3)
print('A b,m,c,Ucap,Bt,At',b,m_(x),c,(s*s+1-c*c)/(2*s),Bt(b),At,'Vcut',Vcut,'integrand',2*s*s*(f(At)-f(At+Bt(b)-Vcut)),2*s*s*(f(At)-f(At+Bt(b))))
# B and B2
def star(x,sq,uq,sz,uz,phi):
    b=b_(x); cq=c_(x,sq); cz=c_(x,sz)
    q=np.array([sq*uq,sq*math.sqrt(1-uq*uq),0]); z=np.array([sz*uz,sz*math.sqrt(1-uz*uz)*math.cos(phi),sz*math.sqrt(1-uz*uz)*math.sin(phi)])
    lo=np.minimum(np.minimum(-sq*np.ones(3),q-cq),z-cz); hi=np.maximum(np.maximum(sq*np.ones(3),q+cq),z+cz)
    U=mc(lambda p: inb(p,[0,0,0],sq)|inb(p,q,cq)|inb(p,z,cz),lo,hi)-1
    Pq=mc(lambda p: inb(p,e1,b)&inb(p,q,cq)&~inb(p,[0,0,0],sq),e1-b,e1+b)
    Pz=mc(lambda p: inb(p,e1,b)&inb(p,z,cz)&~inb(p,[0,0,0],sq),e1-b,e1+b)
    V=mc(lambda p: inb(p,e1,b)&~inb(p,[0,0,0],sq)&~inb(p,q,cq)&~inb(p,z,cz),e1-b,e1+b)
    Vlo=max(0,b**3-lens(b,sq,1)/K-Pq-Pz); g=lambda v:(1+v)**(-10/3)
    print('  b,m,cq,cz',b,m_(x),cq,cz,'|q-z|',np.linalg.norm(q-z),'U',U,'lens/K',lens(b,sq,1)/K,'Pq',Pq,'Pz',Pz,'Vlo',Vlo,'V',V,'integrand',7/math.pi*sq*sq*sz*sz*(g(U)-g(U+Vlo)))
print('B'); star(0.2,1.2,-0.3,1.5,-0.5,math.pi/2)
print('B2'); star(0.2,1.2,0.4,1.5,0.2,math.pi/2)
# C
sg,u,tau=1.25,-0.25,0.05
Yz=min((1+a)*sg/2-a/2,(1+b0)*sg/2); rx=max(sg,1+2*tau,min((1+2*tau)/(1-b0),(1+2*tau-a)/(1-a))); w=2*(Yz+tau); rz=max(sg,w,min(w/(1-b0),(w-a*sg)/(1-a)))
z=np.array([sg*u,sg*math.sqrt(1-u*u),0]); lo=np.minimum(np.minimum(-rx*np.ones(3),e1-rx),z-rz); hi=np.maximum(np.maximum(rx*np.ones(3),e1+rx),z+rz)
V3=mc(lambda p: inb(p,[0,0,0],rx)|inb(p,e1,rx)|inb(p,z,rz),lo,hi)
print('C Yz,rho_x,rho_z',Yz,rx,rz,'|z-e1|',np.linalg.norm(z-e1),'V3',V3,'integrand',4*sg*sg*V3**(-7/3))
