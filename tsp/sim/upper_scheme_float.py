# float prototype of the trilinear upper scheme (choose grids). f <= sum_corners g * Wx Wy Wz + tail.
import numpy as np, sys
a=float(sys.argv[1]); NX=int(sys.argv[2]); NZ=int(sys.argv[3]); ZM=float(sys.argv[4]) if len(sys.argv)>4 else 16.0
lam=a*a
def wts_x(g):   # density 2(a-x)/a^2 on [0,a]; corner weights of linear interpolation
    W=np.zeros(len(g))
    for i in range(len(g)-1):
        x0,x1=g[i],g[i+1]; h=x1-x0; e=min(x1,a)
        # int_x0^e p(x)(x1-x)/h, p(x)(x-x0)/h
        P=lambda x: 2*(a*x-x*x/2)/a**2; M=lambda x: 2*(a*x*x/2-x**3/3)/a**2   # int p, int x p
        m0=P(e)-P(x0); m1=M(e)-M(x0)
        W[i]+= (x1*m0-m1)/h; W[i+1]+=(m1-x0*m0)/h
    return W
def wts_z(g):
    W=np.zeros(len(g))
    E=lambda z: -np.exp(-lam*z); F=lambda z: -z*np.exp(-lam*z)-np.exp(-lam*z)/lam   # int lam e^{-lam z}, int z lam e^{-lam z}
    for i in range(len(g)-1):
        z0,z1=g[i],g[i+1]; h=z1-z0; m0=E(z1)-E(z0); m1=F(z1)-F(z0)
        W[i]+=(z1*m0-m1)/h; W[i+1]+=(m1-z0*m0)/h
    return W
gx=np.linspace(0,a,NX+1)
# z grid: uniform in u = 1-exp(-lam z) on [0,u(ZM)] mixed with uniform z (take union-sorted)
gz1=np.linspace(0,ZM,NZ+1); u=np.linspace(0,1-np.exp(-lam*ZM),NZ+1); gz2=-np.log1p(-u)/lam
gz=np.unique(np.concatenate([gz1,gz2]))
Wx=wts_x(gx); Wz=wts_z(gz)
X2=(gx**2)[:,None]+(gx**2)[None,:]; WW=Wx[:,None]*Wx[None,:]
S=sum(Wz[k]*np.sum(WW*np.sqrt(X2+gz[k]**2)) for k in range(len(gz)))
tail=np.exp(-lam*ZM)*(ZM+1/lam+np.sqrt(2)*a)
print(f"a={a} NX={NX} NZ~{len(gz)} : upper = {S+tail:.9f}  (sum of weights x {Wx.sum():.12f}, z {Wz.sum()+np.exp(-lam*ZM):.12f})")
