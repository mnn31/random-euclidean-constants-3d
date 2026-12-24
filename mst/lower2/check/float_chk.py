# Float Monte Carlo check of S and C3 (not part of the proof).  Volumes by MC with 20000 points per sample.
import numpy as np
from scipy.integrate import quad
rng=np.random.default_rng(7); R=0.875; lam=5*np.pi/12; om=4*np.pi/3
E=lambda c: quad(lambda s:(R-s)*s**5*np.exp(-c*s**3),0,R)[0]
G3=lambda c: quad(lambda r:r**6*np.exp(-c*r**3),R,2.5)[0]
def inball(P,c): return ((P-c)**2).sum(-1)<=1
u=np.zeros(3); v=np.array([1.,0,0])
# S: w uniform in B(u,1); keep if |w-v|>1
N=1500; acc=[]
for _ in range(N):
    w=rng.normal(size=3); w*=rng.random()**(1/3)/np.linalg.norm(w)
    d=np.linalg.norm(w-v)
    if d<=1: acc.append(0); continue
    a=np.pi*(d**3*(8-3*d)-5)/12
    P=w+ (lambda x: x/np.linalg.norm(x,axis=1)[:,None]*rng.random((20000,1))**(1/3))(rng.normal(size=(20000,3)))
    b=om*np.mean(inball(P,v)&~inball(P,u))
    acc.append(E(lam+a)-E(lam+a+b))
acc=np.array(acc); print("S float = %.5f +- %.5f"%(2*np.pi*om*acc.mean(), 2*np.pi*om*acc.std()/np.sqrt(N)))
# C3 rooted: y1,y2 uniform in unit ball; weight 1+2*1{|y1-y2|>1}; (1/6)*om^2*E[w G3(|U|)]
acc=[]
for _ in range(N):
    y=rng.normal(size=(2,3)); y=y/np.linalg.norm(y,axis=1)[:,None]*rng.random((2,1))**(1/3)
    wgt=1+2*(np.linalg.norm(y[0]-y[1])>1)
    # |U| = 2 om - J(|y1|) + |B2 \ (B0 u B1)|
    a=np.linalg.norm(y[0]); J=np.pi*(4+a)*(2-a)**2/12
    P=y[1]+(lambda x: x/np.linalg.norm(x,axis=1)[:,None]*rng.random((20000,1))**(1/3))(rng.normal(size=(20000,3)))
    q=om*np.mean(~inball(P,u)&~inball(P,y[0]))
    acc.append(wgt*G3(2*om-J+q))
acc=np.array(acc); print("C3 float = %.6f +- %.6f"%(om**2/6*acc.mean(), om**2/6*acc.std()/np.sqrt(N)))
