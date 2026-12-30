# ovl.py -- FLOAT STUDY (proves nothing): our shell-class table with triangles that may overlap.
# Idea of the family: L. Eriksson, "A lower bound for the three-dimensional Euclidean travelling salesman constant",
# 27 Dec 2026 (airr.science ARR-2026-2MP4FCHQE2919B2G), Lemma 2: for cycles with DISTINCT greatest edges,
#   sum over a forest of w_e + sum over the cycles of (smallest w on the cycle) <= sum over all edges of w_e.
# value = [ 2 sum f(class) - sum_pairs w + G ] / n,  w = (f + f' - d)_+,  with the TRUE class of every point, and G one of
#   E    : his eligible triangles: yz longest side, x = the nearest other point to the pair {y, z}, x in the lens of yz
#   BEST : for every pair yz the best apex x in its lens (largest credit); the largest family his Lemma 2 allows
#   FOREST: sum of all w minus the heaviest forest: the ceiling of every credit that only uses "a tour minus an edge is a forest"
#   OURS : edge-disjoint anchored triples of the earlier bound with true classes (for comparison; the certified rule uses lower classes)
#   M    : for every pair yz the apex with the smallest longer arm (the first point met by the growing lens of y and z), if it is in the lens of yz
#   E2, M2: the triangles of E, M with a class rule that a certificate could use (see sample()); FAM=E|E2|M|M2 chooses the family of the fit
# The printed numbers are TOTALS: first two terms + the family.
# usage: python3 ovl.py N RADII [fit OUT] TABLE...        env SEED (default 12), FMAX (default 0.85), NOBEST=1 skips BEST, FAM=E|E2|O (fit)
import sys, os, time, itertools, numpy as np, scipy.sparse as sp
from scipy.spatial import cKDTree
from scipy.sparse.csgraph import minimum_spanning_tree
from scipy.optimize import minimize
n=int(sys.argv[1]); rs=sys.argv[2]; args=sys.argv[3:]; fit=None
if args and args[0]=='fit': fit=args[1]; args=args[2:]
RAD={'K10':[10,12,13,14,15,16,17,19,21,24],'K14':[8,10,11,12,13,14,15,16,17,18,19,21,23,26],
     'K20':[7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,26,28]}
rho20=np.array(RAD[rs]); rho=rho20/20.0; K=len(rho); FMAX=float(os.environ.get('FMAX','0.85')); RMAX=2*FMAX; KN=(7 if os.environ.get("NOBEST") else 24)
cls=[c for c in itertools.product(range(K+1),repeat=3) if c[0]<=c[1]<=c[2]]; C=len(cls)
lut=np.zeros((K+1,K+1,K+1),np.int64)
for i,c in enumerate(cls): lut[c]=i
cov=[]
for i,c in enumerate(cls):
    for q in range(3):
        d=list(c); d[q]+=1
        if d[q]<=K and d[0]<=d[1]<=d[2]: cov.append((i,lut[tuple(d)]))
cov=np.array(cov)
def dist(X,L,p,q):
    D=X[p]-X[q]; D-=L*np.round(D/L); return np.sqrt((D*D).sum(1))
def sample(seed,best=True):
    L=n**(1/3); rng=np.random.default_rng(seed); X=rng.random((n,3))*L; tree=cKDTree(X,boxsize=L)
    dd,ii=tree.query(X,k=KN+1); dd=dd[:,1:]; ii=ii[:,1:]
    sh=np.searchsorted(rho,dd[:,:3],side='left'); code=lut[sh[:,0],sh[:,1],sh[:,2]]
    P=tree.query_pairs(RMAX,output_type='ndarray'); I=P[:,0].astype(np.int64); J=P[:,1].astype(np.int64); del P
    d=dist(X,L,I,J)
    # E: nearest other point to the pair
    nI=np.where(ii[I,0]!=J,ii[I,0],ii[I,1]); aI=np.where(ii[I,0]!=J,dd[I,0],dd[I,1])
    nJ=np.where(ii[J,0]!=I,ii[J,0],ii[J,1]); aJ=np.where(ii[J,0]!=I,dd[J,0],dd[J,1])
    fromI=aI<=aJ; x=np.where(fromI,nI,nJ); y=np.where(fromI,I,J); z=np.where(fromI,J,I); a=np.minimum(aI,aJ); b=dist(X,L,x,z)
    ok=b<d
    E=dict(x=x[ok],y=y[ok],z=z[ok],a=a[ok],b=b[ok],c=d[ok])
    S=dict(code=code,I=I,J=J,d=d,E=E)
    # E2 / M2: the same triangles with the class rule of the earlier bound, extended to x: the true class of a point if at most one outer
    # point is within R of it (R = c for y and z, b for x), else the lower class (min(s, t), t, t), t = shell of its nearest
    # outer point, s = shell of its nearest side (a for x and y, b for z; for M: the shorter side at that point)
    NOUT=int(os.environ.get('NOUT','1'))    # the class rule is exact with up to NOUT outer points within R (1: as in the earlier bound; 2: one more)
    CR=os.environ.get('CR','')              # other class rules: L1, L1p, L2 (see below); empty: the rule of NOUT
    def outer3(v,p,q):
        m=(ii[v,:6]!=p[:,None])&(ii[v,:6]!=q[:,None]); t=np.where(m,dd[v,:6],np.inf); t.sort(1); return t[:,0],t[:,1],t[:,2]
    def three(*cols):
        w=np.sort(np.stack(cols,1),1); return lut[w[:,0],w[:,1],w[:,2]]
    def lowrule(T):
        low={}
        for nm,v,p,q,R,sd in (('x',T['x'],T['y'],T['z'],np.maximum(T['a'],T['b']),np.minimum(T['a'],T['b'])),('y',T['y'],T['x'],T['z'],T['c'],T['a']),('z',T['z'],T['x'],T['y'],T['c'],T['b'])):
            o1,o2,o3=outer3(v,p,q); t=np.searchsorted(rho,o1); s_=np.searchsorted(rho,sd); sR=np.searchsorted(rho,R); t2=np.searchsorted(rho,o2)
            if CR=='L1': low[nm]=three(s_,sR,t,t,t)                                 # three smallest of s, R, t1, t1, t1: always below the true class
            elif CR=='L1p': low[nm]=np.where(o2<=R,three(s_,sR,t,t,t),code[v])     # true class with at most one outer point within R, else L1
            elif CR=='Q1':      # type 1 iff at most one outer point within rho_sigma(R) (a table radius); never type 1 if R > rho_K
                rr=np.where(sR<len(rho),rho[np.minimum(sR,len(rho)-1)],0.0); low[nm]=np.where((sR<len(rho))&(o2>rr),code[v],lut[np.minimum(s_,t),t,t])
            elif CR=='L2': low[nm]=three(s_,sR,t,t2,t2)                             # three smallest of s, R, t1, t2, t2
            elif NOUT==1: low[nm]=np.where(o2<=R,lut[np.minimum(s_,t),t,t],code[v])
            else:       # three smallest of {s, s, t1, t2, t2}: below the true class when a third outer point is within R
                low[nm]=np.where(o3<=R,three(s_,s_,t,t2,t2),code[v])
            assert (np.array(cls)[low[nm]]<=np.array(cls)[code[v]]).all()         # never above the true class
        return low
    S['E2']=lowrule(E)
    # M: for every pair yz (c <= CB) the apex with the smallest longer arm among the KM nearest points of y and of z
    CB=float(os.environ.get('CB','1.45')); KM=min(KN,int(os.environ.get('KM','16'))); m=np.where(d<=CB)[0]; out=[]
    for s0 in range(0,len(m),400000):
        k=m[s0:s0+400000]; Ib=I[k]; Jb=J[k]; db=d[k]; bestms=np.full(len(k),np.inf); bx=np.full(len(k),-1); ba_=np.zeros(len(k)); bb_=np.zeros(len(k))
        for (P_,Q_,sw) in ((Ib,Jb,0),(Jb,Ib,1)):
            for j in range(KM):
                xa=ii[P_,j]; aa=dd[P_,j]; okc=(aa<db)&(xa!=Q_); bq=np.full(len(k),np.inf); bq[okc]=dist(X,L,xa[okc],Q_[okc]); ms=np.maximum(aa,bq); upd=okc&(bq<db)&(ms<bestms)
                bestms[upd]=ms[upd]; bx[upd]=xa[upd]; ba_[upd]=(aa if sw==0 else bq)[upd]; bb_[upd]=(bq if sw==0 else aa)[upd]
        g=bx>=0; out.append((bx[g],Ib[g],Jb[g],ba_[g],bb_[g],db[g]))
    M=dict(zip('xyzabc',[np.concatenate(t) for t in zip(*out)])); S['M']=M; S['M2']=lowrule(M)
    # OURS: anchored triples of the earlier bound (x, y = nearest of x, z = second nearest of x), true classes
    x=np.arange(n); y=ii[:,0]; z=ii[:,1]; a=dd[:,0]; b=dd[:,1]; c=dist(X,L,y,z)
    def outer1(v,p,q):
        m=(ii[v,:5]!=p[:,None])&(ii[v,:5]!=q[:,None]); t=np.where(m,dd[v,:5],np.inf); return t.min(1)
    ok=(c>b)&(ii[y,0]==x)&(outer1(y,x,z)>b)&(outer1(z,x,y)>a)
    S['O']=dict(x=x[ok],y=y[ok],z=z[ok],a=a[ok],b=b[ok],c=c[ok])
    if best:
        # BEST: all triangles (pair yz with c <= CB, apex among the KN nearest points of y, in the lens); grouped by the pair
        CB=1.45; m=d<=CB; Ib=I[m]; Jb=J[m]; db=d[m]; pid=np.repeat(np.arange(len(Ib)),KN)
        xa=ii[Ib].ravel(); ya=np.repeat(Ib,KN); za=np.repeat(Jb,KN); aa=dd[Ib].ravel(); ca=np.repeat(db,KN)
        k=(aa<ca)&(xa!=za); xa=xa[k]; ya=ya[k]; za=za[k]; aa=aa[k]; ca=ca[k]; pid=pid[k]; ba=dist(X,L,xa,za); k=ba<ca
        S['B']=dict(x=xa[k],y=ya[k],z=za[k],a=aa[k],b=ba[k],c=ca[k],pid=pid[k],npair=len(Ib))
    return S
def credit(T,u):
    return np.minimum.reduce([u[T['x']]+u[T['y']]-T['a'],u[T['x']]+u[T['z']]-T['b'],u[T['y']]+u[T['z']]-T['c']])
def parts(S,f):
    u=f[S['code']]; w=np.maximum(u[S['I']]+u[S['J']]-S['d'],0); r={}
    r['2f']=2*u.sum()/n; r['pairs']=w.sum()/n
    r['OURS']=np.maximum(credit(S['O'],u),0).sum()/n
    def lowcredit(T,Lw): return np.maximum(np.minimum.reduce([f[Lw['x']]+f[Lw['y']]-T['a'],f[Lw['x']]+f[Lw['z']]-T['b'],f[Lw['y']]+f[Lw['z']]-T['c']]),0).sum()/n
    r['E']=np.maximum(credit(S['E'],u),0).sum()/n; r['E2']=lowcredit(S['E'],S['E2'])
    r['M']=np.maximum(credit(S['M'],u),0).sum()/n; r['M2']=lowcredit(S['M'],S['M2'])
    if 'B' in S:
        g=np.maximum(credit(S['B'],u),0); mx=np.zeros(S['B']['npair']); np.maximum.at(mx,S['B']['pid'],g); r['BEST']=mx.sum()/n
    k=w>0; M=2.0; G=sp.csr_matrix((M-w[k],(S['I'][k],S['J'][k])),shape=(n,n)); T=minimum_spanning_tree(G); r['FOREST']=(w.sum()-(M*T.nnz-T.sum()))/n
    return r
def softplus(a,tau):
    z=a/tau; return tau*np.where(z>30,z,np.log1p(np.exp(np.minimum(z,30)))), 1/(1+np.exp(-np.clip(z,-60,60)))
def value(S,f,tau,mu,fam='E'):
    cl=S['code']; u=f[cl]; a=u[S['I']]+u[S['J']]-S['d']; p,dp=softplus(a,tau)
    T=S[fam[0] if fam in ('E2','M2') else fam]
    if fam in ('E2','M2'): cx,cy,cz=S[fam]['x'],S[fam]['y'],S[fam]['z']
    else: cx,cy,cz=cl[T['x']],cl[T['y']],cl[T['z']]
    ta=np.stack([f[cx]+f[cy]-T['a'],f[cx]+f[cz]-T['b'],f[cy]+f[cz]-T['c']],1); am=ta.argmin(1); mn=ta[np.arange(len(am)),am]
    g,dg=softplus(mn,tau); val=(2*u.sum()-p.sum()+g.sum())/n
    G=2*np.bincount(cl,minlength=C).astype(float)-np.bincount(cl[S['I']],weights=dp,minlength=C)-np.bincount(cl[S['J']],weights=dp,minlength=C)
    P0=np.where(am==2,cy,cx); P1=np.where(am==0,cy,cz)
    G+=np.bincount(P0,weights=dg,minlength=C)+np.bincount(P1,weights=dg,minlength=C); G/=n
    v=np.maximum(f[cov[:,0]]-f[cov[:,1]],0); val-=mu*(v*v).sum()
    G-=2*mu*(np.bincount(cov[:,0],weights=v,minlength=C)-np.bincount(cov[:,1],weights=v,minlength=C))
    return val,G
def monotone(f):
    g=f.copy()
    for i,c in enumerate(cls):
        for q in range(3):
            d=list(c); d[q]-=1
            if d[q]>=0 and d[0]<=d[1]<=d[2]: g[i]=max(g[i],g[lut[tuple(d)]])
    return g
def read_table(fn):
    f=np.zeros(C)
    for line in open(fn):
        w=line.split()
        if not w or w[0][0]=='#' or w[0] in ('K','RHO20'):
            if w and w[0]=='RHO20': assert [int(t) for t in w[1:]]==list(rho20)
            continue
        f[lut[int(w[0])-1,int(w[1])-1,int(w[2])-1]]=int(w[3])/1000.0
    return f
def show(tag,S,f):
    r=parts(S,f); base=r['2f']-r['pairs']
    print('%s: first two %.5f | OURS %.5f | E %.5f | E2 %.5f | M %.5f | M2 %.5f |%s FOREST %.5f   (max f %.3f)'%(tag,base,base+r['OURS'],base+r['E'],base+r['E2'],base+r['M'],base+r['M2'],
          (' BEST %.5f |'%(base+r['BEST'])) if 'BEST' in r else '',base+r['FOREST'],f.max()),flush=True)
t0=time.time(); best=not os.environ.get('NOBEST')
if fit:
    fam=os.environ.get('FAM','E'); A=sample(11,best=False); f=read_table(args[0]); show('start table, train',A,f)
    for tau,mu in ((0.003,100.0),(0.001,1000.0),(0.0005,10000.0)):
        r=minimize(lambda f: (lambda v,g: (-v,-g))(*value(A,f,tau,mu,fam)),f,jac=True,method='L-BFGS-B',bounds=[(0.0,FMAX)]*C,options=dict(maxiter=500,maxfun=700))
        f=r.x; print('  tau %.4f mu %.0f: iterations %d (%.0f s)'%(tau,mu,r.nit,time.time()-t0),flush=True)
    fm=np.round(monotone(f)*1000)/1000.0; show('fitted for %s, monotone, rounded, train'%fam,A,fm); A=None
    with open(fit,'w') as h:
        h.write('# table of ball counts: class (s1 s2 s3) = shells of the three nearest points, value f in units of 1/1000\n# shell k = (rho_{k-1}, rho_k], rho_0 = 0, shell K+1 = beyond rho_K; radii in units of 1/20\n# FLOAT STUDY table fitted by ovl.py for the family %s; not used by any certified program\n'%fam)
        h.write('K %d\nRHO20 %s\n'%(K,' '.join(str(t) for t in rho20)))
        for i,c in enumerate(cls): h.write('%d %d %d %d\n'%(c[0]+1,c[1]+1,c[2]+1,int(round(fm[i]*1000))))
    args=args+[fit]
B=sample(int(os.environ.get('SEED','12')),best=best)
print('test sample: n %d, pairs %d, eligible triangles E %d, ours %d  (%.0f s)'%(n,len(B['d']),len(B['E']['a']),len(B['O']['a']),time.time()-t0),flush=True)
for fn in args: show(os.path.basename(fn),B,read_table(fn))
