# mc_point.py -- FLOAT ONLY: Monte Carlo value of H(a, b, c) of SPEC.md at one triangle, straight from the definition
# (Poisson points, lens, nearest outer points, types, classes, table).  Shares no formula with O1.c.
# usage: python3 mc_point.py TABLE a b c [samples] [rule]      rule: T (type radius rho_sigma(R), SPEC version 2), S (type radius R, version 1)
#        env FAM=E for the family "no outer point in B(y,a) u B(z,a)"; SEED
import sys, os, math, numpy as np
tab=sys.argv[1]; a,b,c=map(float,sys.argv[2:5]); N=int(sys.argv[5]) if len(sys.argv)>5 else 1000000; rule=sys.argv[6] if len(sys.argv)>6 else 'T'
fam=os.environ.get('FAM','M'); rng=np.random.default_rng(int(os.environ.get('SEED','1')))
K=None; f={}
for line in open(tab):
    w=line.split()
    if not w or w[0].startswith('#'): continue
    if w[0]=='K': K=int(w[1]); continue
    if w[0]=='RHO20': rho=np.array([int(v) for v in w[1:]])/20.0; continue
    f[(int(w[0]),int(w[1]),int(w[2]))]=int(w[3])/1000.0
F=np.zeros((K+2,K+2,K+2))
for (s1,s2,s3),v in f.items(): F[s1,s2,s3]=v
def sig(d): return np.searchsorted(rho,d)+1            # shell: rho_(k-1) < d <= rho_k ; K+1 beyond
def fcls(*cols):
    w=np.sort(np.stack(np.broadcast_arrays(*cols),-1),-1); return F[w[...,0],w[...,1],w[...,2]]
assert a<b<c<a+b
Y=np.array([0.,0,0]); Z=np.array([c,0,0]); xi=(a*a-b*b+c*c)/(2*c); X=np.array([xi,math.sqrt(a*a-xi*xi),0])
Rm=max(rho[-1],c)+1e-9; lo=np.minimum(np.minimum(X,Y),Z)-Rm; hi=np.maximum(np.maximum(X,Y),Z)+Rm; V=float(np.prod(hi-lo))
sides={'x':(a,b),'y':(a,c),'z':(b,c)}; P={'x':X,'y':Y,'z':Z}
tot=0.0; tot2=0.0; totn=0.0; totn2=0.0; done=0; BATCH=20000
while done<N:
    n=min(BATCH,N-done); cnt=rng.poisson(V,n); m=cnt.max(); pts=lo+(hi-lo)*rng.random((n,m,3)); live=np.arange(m)[None,:]<cnt[:,None]
    d={v:np.where(live,np.linalg.norm(pts-P[v],axis=2),np.inf) for v in 'xyz'}
    if fam=='E': empty=~(((d['y']<a)|(d['z']<a)).any(1))
    else: empty=~(((d['y']<b)&(d['z']<b)).any(1))
    fv={}
    for v in 'xyz':
        s,R=sides[v]; D=d[v].min(1); t=sig(D); sR=int(sig(R)); ss=int(sig(s))
        if rule=='T': one= (d[v]<=rho[sR-1]).sum(1)<=1 if sR<=K else np.zeros(n,bool)
        else: one=(d[v]<=R).sum(1)<=1
        fv[v]=np.where(one,fcls(ss,sR,t),fcls(np.minimum(ss,t),t,t))
    g0=np.maximum(0,np.minimum(np.minimum(fv['x']+fv['y']-a,fv['x']+fv['z']-b),fv['y']+fv['z']-c)); g=g0*empty; gn=g0*(~empty)
    tot+=g.sum(); tot2+=(g*g).sum(); totn+=gn.sum(); totn2+=(gn*gn).sum(); done+=n
mean=tot/N; sd=math.sqrt(max(tot2/N-mean*mean,0)/N)
print("MC family %s rule %s: H(%.6f, %.6f, %.6f) = %.6g +- %.2g  (%d samples)"%(fam,rule,a,b,c,mean,sd,N))
mn=totn/N; sdn=math.sqrt(max(totn2/N-mn*mn,0)/N)
print("   part of the credit lost to the empty set, E[gt 1{empty set has a point}] = %.4g +- %.2g"%(mn,sdn))
