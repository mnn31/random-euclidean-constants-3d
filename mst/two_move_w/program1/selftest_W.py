# Pointwise self-test of tm_certW (rule W). Float; not part of the certificate.
# usage: selftest_W.py gen NQ N2 n seed out.txt ; selftest_W.py chk NQ N2 pts.txt res.txt [CQ C2]
# Step "gen": random q cells, q2 base cells and points.  Step "chk": compare the program's cell bounds with values
# computed here from the definitions of the regions (chords of the slices), not from the program's formulas:
#   kept cell  =>  the point is in D;   c_U >= c;   L_lo <= L = |P2|;   every term of c_U and L_lo on its safe side;
#   Lemma 1 (|P2| = cap - I0 - Iq + T3) numerically;   the box used for T_lo contains the point.
import numpy as np, sys
NQ,N2=int(sys.argv[2]),int(sys.argv[3])
CQ,C2=(int(sys.argv[6]),int(sys.argv[7])) if sys.argv[1]=='chk' and len(sys.argv)>7 else (0,0)
def V(x): return np.pi*(x-x**3/3)
def inter(balls,slo,shi,NS=240,NY=240):
    # volume of {slo < p1 < shi} n (intersection of the unit balls with centres (c1, cy, cz) in the list), by chords
    slo=max([slo]+[b[0]-1 for b in balls]); shi=min([shi]+[b[0]+1 for b in balls])
    if shi<=slo: return 0.0
    s=slo+(np.arange(NS)+.5)*(shi-slo)/NS
    c1,cy,cz=balls[0]; a=np.sqrt(np.maximum(0,1-(s-c1)**2))
    y=cy-a[:,None]+(np.arange(NY)[None,:]+.5)*2*a[:,None]/NY
    lo=-np.inf; hi=np.inf; ok=True
    for (c1,cy,cz) in balls:
        r2=(1-(s-c1)**2)[:,None]-(y-cy)**2; w=np.sqrt(np.maximum(0,r2)); ok=ok&(r2>0)
        lo=np.maximum(lo,cz-w); hi=np.minimum(hi,cz+w)
    seg=np.where(ok,np.maximum(0,hi-lo),0)
    return float((seg.sum(axis=1)*2*a/NY).sum()*(shi-slo)/NS)
def vol_region(xq,rq,x2,y2,z2,which,NS=240,NY=240):
    # which = 'P2': B(q2) n {p1<0} minus (B(0) u B(q));  'P': B(q) n {p1<0} minus B(0);  'S': B(q) n {0<=p1<x2} minus B(0)
    if which=='P2': c1,cy,cz,slo,shi=x2,y2,z2,max(-1.0,x2-1.0),0.0
    elif which=='P': c1,cy,cz,slo,shi=xq,rq,0.0,max(-1.0,xq-1.0),0.0
    else: c1,cy,cz,slo,shi=xq,rq,0.0,0.0,min(x2,xq+1.0)
    if shi<=slo: return 0.0
    s=slo+(np.arange(NS)+.5)*(shi-slo)/NS
    a=np.sqrt(np.maximum(0,1-(s-c1)**2))                    # radius of the slice of the ball that carries the region
    y=cy-a[:,None]+(np.arange(NY)[None,:]+.5)*2*a[:,None]/NY
    w=np.sqrt(np.maximum(0,a[:,None]**2-(y-cy)**2))         # region lies in z in [cz-w, cz+w]
    b2=1-s**2; w0=np.sqrt(np.maximum(0,b2[:,None]-y*y))     # B(0): |z| <= w0 (0 if the line misses it)
    m=w0
    if which=='P2':
        aq2=1-(s-xq)**2; wq=np.sqrt(np.maximum(0,aq2[:,None]-(y-rq)**2)); m=np.maximum(w0,wq)   # B(0) u B(q): |z| <= m
    lo=cz-w; hi=cz+w
    cut=np.maximum(0,np.minimum(hi,m)-np.maximum(lo,-m))    # part of [lo,hi] inside [-m,m]
    cut=np.where(m>0,cut,0)
    return float((((hi-lo)-cut).sum(axis=1)*2*a/NY).sum()*(shi-slo)/NS)
if sys.argv[1]=='gen':
    n=int(sys.argv[4]); rng=np.random.default_rng(int(sys.argv[5])); out=[]
    while len(out)<n:
        i=rng.integers(NQ); j=rng.integers(NQ)
        if ((i+1)/NQ)**2+((j+1)/NQ)**2>1: continue
        a=rng.integers(N2); b=rng.integers(-N2-1,int((j+1)/NQ*N2)+N2+1); e=rng.integers(N2)
        out.append("%d %d %d %d %d %.17g %.17g %.17g %.17g %.17g\n"%(i,j,a,b,e,(a+rng.random())/N2,(b+rng.random())/N2,(e+rng.random())/N2,(i+rng.random())/NQ,(j+rng.random())/NQ))
    open(sys.argv[6],'w').write(''.join(out)); sys.exit()
pts=[l.split() for l in open(sys.argv[4])]; res=[l.split() for l in open(sys.argv[5])]
assert len(pts)==len(res)
nk=[0,0,0,0]; names=['kept but point outside D','c_U < c','L_lo > |P2|','cap_lo > cap','I0_U < I0','Iq_U < Iq','T_lo > T3','P_U < |P(q)|','S_U < |S(q)_<x2|','Lemma 1 off','point not in the box of T_lo','F_lo > cap - I0']
bad=[0]*12; worst=[1e9]*12; rL=[]; rT=[]; TOL=2e-4
def chk(k,slack):
    worst[k]=min(worst[k],slack)
    if slack<-TOL: bad[k]+=1
for p_,r in zip(pts,res):
    kind=int(r[0]); cU,Llo,g,capl,i0u,iqu,tlo,pu,su=map(float,r[1:10]); nk[kind]+=1
    if kind==0: continue
    x2,y2,z2,xq,rq=map(float,p_[5:10])
    n2=x2*x2+y2*y2+z2*z2; u2=(x2-xq)**2+(y2-rq)**2+z2*z2
    inD = (n2>1 and u2<=1) or (n2<=1 and x2>xq)
    if not inD: bad[0]+=1; continue
    B0=(0.0,0.0,0.0); Bq=(xq,rq,0.0); B2=(x2,y2,z2)
    P=vol_region(xq,rq,x2,y2,z2,'P'); S=vol_region(xq,rq,x2,y2,z2,'S'); L=vol_region(xq,rq,x2,y2,z2,'P2')
    c=2*np.pi/3+max(V(xq),V(min(x2,1.0)))+P+S
    cap=inter([B2],-9,0); I0=inter([B2,B0],-9,0); Iq=inter([B2,Bq],-9,0); T3=inter([B2,Bq,B0],-9,0)
    chk(1,cU-c); chk(2,L-Llo); chk(3,cap-capl); chk(4,i0u-I0); chk(5,iqu-Iq); chk(6,T3-tlo); chk(7,pu-P); chk(8,su-S)
    chk(9,-abs(L-(cap-I0-Iq+T3))+TOL)
    if CQ:
        ax,by,ez,Ib,Jb=map(float,r[10:15])
        inbox=(ax/C2<=x2<=(ax+1)/C2) and (by/C2<=y2<=(by+1)/C2) and (ez/C2<=z2<=(ez+1)/C2) and (Ib/CQ<=xq<=(Ib+1)/CQ) and (Jb/CQ<=rq<=(Jb+1)/CQ)
        chk(10,0.0 if inbox else -1.0)
        if len(r)>15: chk(11,vol_region(x2,float(np.hypot(y2,z2)),9.0,0,0,"P")-float(r[15]))   # F = |B(q2) n {p1<0} minus B(0)| from its definition
    if Llo>0: rL.append(Llo/L if L>0 else 99)
    if tlo>0: rT.append(tlo/T3 if T3>0 else 99)
print("points %d; leaf kept: kind a %d, b %d, c %d; not kept %d"%(len(pts),nk[1],nk[2],nk[3],nk[0]))
for k in range(12 if CQ else 10): print("  %-28s %5d   (smallest slack %.7f)"%(names[k],bad[k],worst[k] if k else 0))
print("  median L_lo/|P2| where L_lo > 0: %.3f;  median T_lo/T3 where T_lo > 0: %.3f"%(float(np.median(rL)) if rL else 0,float(np.median(rT)) if rT else 0))
print("SELFTEST PASSED" if sum(bad)==0 else "SELFTEST FAILED")
