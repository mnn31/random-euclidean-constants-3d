# test values for SPEC.md (floats; volumes by a midpoint grid of N^3 cells, good to about 4 digits)
import numpy as np, math
from scipy import integrate
K=4*math.pi/3; a=0.75; b0=0.32
print('K %.12f  E r %.12f  E r / 2 %.12f'%(K,math.gamma(4/3)*K**(-1/3),0.5*math.gamma(4/3)*K**(-1/3)))
def lens(R1,R2,d):
    if d>=R1+R2: return 0.0
    if d<=abs(R1-R2): return K*min(R1,R2)**3
    return math.pi*(R1+R2-d)**2*(d*d+2*d*(R1+R2)-3*(R1-R2)**2)/(12*d)
Bt=lambda b: b**3*(8+3*b)/16
At=lambda s,c: (K*c**3-lens(1,c,s))/K
bx=lambda x:1-x/a; mx=lambda x:1+x/(1-a); cs=lambda x,s: bx(x)+(s-1)/a
Imain=integrate.quad(lambda x:1-(1+Bt(bx(x)))**(-4/3),0,b0,epsabs=1e-13)[0]
def base_in(s,x):
    c=cs(x,s); return s*((s+1)**2-c*c)*((1+At(s,c))**(-7/3)-(1+At(s,c)+Bt(bx(x)))**(-7/3))
Ibase=integrate.dblquad(base_in,0,b0,lambda x:1,lambda x:mx(x),epsabs=1e-11)[0]
print('I_main %.10f  I_base %.10f  (1+I_main-I_base)*Er/2 = %.8f'%(Imain,Ibase,0.5*math.gamma(4/3)*K**(-1/3)*(1+Imain-Ibase)))
def gridvol(pred,lo,hi,N=360):
    ax=[lo[i]+(hi[i]-lo[i])*(np.arange(N)+0.5)/N for i in range(3)]; tot=0
    for xv in ax[0]:
        Y,Z=np.meshgrid(ax[1],ax[2],indexing='ij'); tot+=np.count_nonzero(pred(xv,Y,Z))
    return tot*np.prod(np.array(hi)-np.array(lo))/N**3
def ball(c,r): return lambda X,Y,Z: (X-c[0])**2+(Y-c[1])**2+(Z-c[2])**2<r*r
e1=(1.0,0,0); O=(0.0,0,0)
# A: term 1
x=0.1; s=1.2; u=-0.2; b=bx(x); c=cs(x,s); z=(s*u,s*math.sqrt(1-u*u),0.0)
print('A: x 1/10 s 6/5 u -1/5: b %.10f m %.4f c %.10f Ucap %.10f Bt %.10f At %.10f'%(b,mx(x),c,(s*s+1-c*c)/(2*s),Bt(b),At(s,c)))
Be,Bz,B1=ball(e1,b),ball(z,c),ball(O,1)
vc=gridvol(lambda X,Y,Z:Be(X,Y,Z)&Bz(X,Y,Z)&~B1(X,Y,Z),(1-b,-b,-b),(1+b,b,b))/K
f73=lambda v:(1+v)**(-7/3)
print('   Vcut %.5f   integrand 2 s^2 [f(At) - f(At+Bt-Vcut)] = %.6f   (with Vcut = 0: %.6f)'%(vc,2*s*s*(f73(At(s,c))-f73(At(s,c)+Bt(b)-vc)),2*s*s*(f73(At(s,c))-f73(At(s,c)+Bt(b)))))
# B: star
x=0.2; sq=1.2; uq=-0.3; sz=1.5; uz=-0.5; ph=math.pi/2; b=bx(x); cq=cs(x,sq); cz=cs(x,sz)
q=(sq*uq,sq*math.sqrt(1-uq*uq),0.0); z=(sz*uz,sz*math.sqrt(1-uz*uz)*math.cos(ph),sz*math.sqrt(1-uz*uz)*math.sin(ph))
dqz=math.dist(q,z); print('B: x 1/5 sq 6/5 uq -3/10 sz 3/2 uz -1/2 phi pi/2: b %.10f m %.3f cq %.10f cz %.10f |q-z| %.10f'%(b,mx(x),cq,cz,dqz))
B0,Bq,Bz,Be=ball(O,sq),ball(q,cq),ball(z,cz),ball(e1,b)
lo=(-3.0,-3.0,-3.0); hi=(3.0,3.0,3.0)
Uu=gridvol(lambda X,Y,Z:B0(X,Y,Z)|Bq(X,Y,Z)|Bz(X,Y,Z),lo,hi)/K-1
loE=(1-b,-b,-b); hiE=(1+b,b,b)
v0=gridvol(lambda X,Y,Z:Be(X,Y,Z)&B0(X,Y,Z),loE,hiE)/K; vq=gridvol(lambda X,Y,Z:Be(X,Y,Z)&Bq(X,Y,Z)&~B0(X,Y,Z),loE,hiE)/K; vz=gridvol(lambda X,Y,Z:Be(X,Y,Z)&Bz(X,Y,Z)&~B0(X,Y,Z),loE,hiE)/K
vex=gridvol(lambda X,Y,Z:Be(X,Y,Z)&~(B0(X,Y,Z)|Bq(X,Y,Z)|Bz(X,Y,Z)),loE,hiE)/K
Vlo=max(0,b**3-v0-vq-vz); f=lambda v:(1+v)**(-10/3)
print('   U %.5f  pieces: Be&B0 %.5f (lens formula %.6f)  Be&Bq-B0 %.5f  Be&Bz-B0 %.5f  V_lo %.5f (exact V %.5f)'%(Uu,v0,lens(b,sq,1)/K,vq,vz,Vlo,vex))
print('   integrand (7/pi) sq^2 sz^2 [f(U) - f(U+V_lo)] = %.6f'%((7/math.pi)*sq*sq*sz*sz*(f(Uu)-f(Uu+Vlo))))
# C: blossom
sg=1.25; u=-0.25; tau=0.05
Yz=min((1+a)/2*sg-a/2,(1+b0)/2*sg); rx=max(sg,1+2*tau,min((1+2*tau)/(1-b0),(1+2*tau-a)/(1-a))); t2=2*(Yz+tau); rz=max(sg,t2,min(t2/(1-b0),(t2-a*sg)/(1-a)))
z=(sg*u,sg*math.sqrt(1-u*u),0.0)
V3=gridvol(lambda X,Y,Z:ball(O,rx)(X,Y,Z)|ball(e1,rx)(X,Y,Z)|ball(z,rz)(X,Y,Z),(-4.0,-4.0,-4.0),(4.0,4.0,4.0))/K
print('C: sigma 5/4 u -1/4 tau 1/20: Yz %.10f rho_x %.10f rho_z %.10f |z-e1| %.10f  V3 %.4f  integrand 4 sigma^2 V3^(-7/3) = %.6f'%(Yz,rx,rz,math.dist(z,e1),V3,4*sg*sg*V3**(-7/3)))
