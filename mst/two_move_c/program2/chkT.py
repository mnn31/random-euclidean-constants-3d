# independent float check of the MODE 2 bound: T_cert(cell pair) <= exact T3 at random points of the cells.
# exact T3 = |B(q2) n B(q) n B(0) n {p1<0}| by slice x chord quadrature (numpy).
import numpy as np, sys
NQ,N2=int(sys.argv[2]),int(sys.argv[3]); rng=np.random.default_rng(1)
def T3(xq,rq,x2,y2,z2,NS=400,NY=400):
    lo=max(x2,xq)-1.0
    if lo>=0: return 0.0
    u=lo+(np.arange(NS)+.5)*(-lo)/NS
    a=np.sqrt(np.maximum(0,1-(u-x2)**2)); b=np.sqrt(np.maximum(0,1-u*u)); aq=np.sqrt(np.maximum(0,1-(u-xq)**2))
    tot=0.0
    for i in range(NS):
        if a[i]<=0 or b[i]<=0 or aq[i]<=0: continue
        y=y2-a[i]+(np.arange(NY)+.5)*2*a[i]/NY
        w2=np.sqrt(np.maximum(0,a[i]**2-(y-y2)**2)); w0=np.sqrt(np.maximum(0,b[i]**2-y*y)); wq=np.sqrt(np.maximum(0,aq[i]**2-(y-rq)**2))
        lo_z=np.maximum(np.maximum(z2-w2,-w0),-wq); hi_z=np.minimum(np.minimum(z2+w2,w0),wq)
        ok=(b[i]**2-y*y>0)&(aq[i]**2-(y-rq)**2>0)
        tot+=np.sum(np.where(ok,np.maximum(0,hi_z-lo_z),0))*2*a[i]/NY
    return tot*(-lo)/NS
viol=0; n=0; worst=1e9; ratios=[]
for l in open(sys.argv[1]):
    i,j,a,b,e,T,iq=l.split(); i,j,a,b,e=map(int,(i,j,a,b,e)); T=float(T)
    if T<=0: continue
    mn=1e9
    for _ in range(6):
        xq=(i+rng.random())/NQ; rq=(j+rng.random())/NQ; x2=(a+rng.random())/N2; y2=(b+rng.random())/N2; z2=(e+rng.random())/N2
        mn=min(mn,T3(xq,rq,x2,y2,z2))
    # also the worst corner candidates
    mn=min(mn,T3((i+1)/NQ,(j+1)/NQ,(a+1)/N2,(b+(1 if b/N2>=j/NQ else 0))/N2,(e+1)/N2), T3((i+1)/NQ,j/NQ,(a+1)/N2,(b+(1 if b/N2>=j/NQ else 0))/N2,(e+1)/N2))
    n+=1; ratios.append(T/mn if mn>0 else 9)
    if T>mn+2e-4: viol+=1; print("VIOLATION",l.strip(),mn)
    worst=min(worst,mn-T)
print("cells with T>0:",n,"violations:",viol,"min(exact - cert) = %.5f"%worst,"median cert/exact-min %.3f"%np.median(ratios))
