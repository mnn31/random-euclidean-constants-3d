"""SIMULATION: rule R1 (Steiner page) in 3D Poisson, torus. Saving per point of accepted proposals, and of all proposals.
usage: sim_r1_3d.py L seed"""
import sys, numpy as np
from scipy.spatial import cKDTree
L=float(sys.argv[1]); rng=np.random.default_rng(int(sys.argv[2]))
n=rng.poisson(L**3); P=rng.random((n,3))*L; kd=cKDTree(P,boxsize=L)
D,I=kd.query(P,k=3); d1,d2=D[:,1],D[:,2]; y1,y2=I[:,1],I[:,2]
def vec(a,b): d=P[b]-P[a]; return d-L*np.round(d/L)
cnt=np.array([len(kd.query_ball_point(P[y1[x]],d2[x]*(1-1e-12))) for x in range(n)])
prop=cnt<=2
u=vec(np.arange(n),y1); v=vec(np.arange(n),y2); c=np.linalg.norm(vec(y1,y2),axis=1)
a,b=d1,d2
cosx=(a*a+b*b-c*c)/(2*a*b); ang=np.arccos(np.clip(cosx,-1,1))
area=0.5*a*b*np.sin(ang)
fermat=np.sqrt(np.maximum((a*a+b*b+c*c)/2+2*np.sqrt(3)*area,0))
smt=np.where(ang<2*np.pi/3,fermat,a+b)
s=np.where(prop,a+b-smt,0)
acc=prop.copy()
for x in np.nonzero(prop)[0]:
    for p in (y1[x],y2[x]):
        if prop[p] and x in (y1[p],y2[p]) and (d2[p],-d1[p])<(d2[x],-d1[x]): acc[x]=False
print(f"n={n} proposals/pt {prop.mean():.4f}  saving of proposals {s.sum()/n:.5f}  accepted {np.where(acc,s,0).sum()/n:.5f}")
