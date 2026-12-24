# usage: a m edges NR NL   (certificate: 1.52 8 0.12,0.3,0.6,1,1.8 1600 16)
# Rigorous gain of the period-3 discretised swap rule in the column tour (python-flint arb).
# Column a x a, points with z-gaps iid Exp(lam), lam = a^2, lateral positions iid uniform. Block p0 p1 p2 p3,
# gaps g1, g2, g3. Swap (path p0 p2 p1 p3) iff the tuple tau = (cells of p0..p3 in an m x m grid, bins of g1..g3)
# is in the set A chosen below. Gain G = |p0p1| + |p2p3| - |p0p2| - |p1p3|.
#   E[G 1_tau] = m^-8 [ F1(c0,c1,b1) P2 P3 + F1(c2,c3,b3) P1 P2 - F2(c0,c2,b1,b2) P3 - F2(c1,c3,b2,b3) P1 ],
# F1(c,c',b) = E[ |p'-p| 1{g in b} | p in c, p' in c' ], Delta z = g;  F2 the same with Delta z = g1 + g2, g1 in b1, g2 in b2.
# F depends on the cells only through the offsets (|di|, |dj|).  Lateral law of Delta x given the cells: triangular
# T(s) = (h - |s - di h|)/h^2 on [di h - h, di h + h], h = a/m.  F = int int T(s) T(t) H(sqrt(s^2+t^2)) ds dt,
# H(r) = int w(z) sqrt(r^2 + z^2) dz, w the (unnormalised) density of Delta z on the bin event.
# H is increasing and convex in r, and H(sqrt(s^2+t^2)) is convex in (s,t).
#   F1 LOWER: Jensen on each lateral sub-rectangle K: int_K T T H >= (int_K T T) H(|xbar_K|), xbar = weighted centroid,
#             and H(|xbar|) >= H(r_k) for the r-grid point r_k <= |xbar| (monotone).
#   F2 UPPER: on each triangle, H(sqrt(s^2+t^2)) <= linear interpolant of vertex values (convex in (s,t)); vertex
#             values bounded above by the chord of H on the r-grid (convex in r); weight x interpolant is cubic,
#             integrated exactly by the degree-3 triangle rule.
# H on the r-grid: single-level acb.integral per analytic piece of w, at exact real r, z in [0, Z0], plus a tail bound.
import sys, time, itertools
import numpy as np
from flint import arb, acb, ctx
ctx.prec=64
a=arb(sys.argv[1]); m=int(sys.argv[2]); EDGES=[arb(e) for e in sys.argv[3].split(',')]; NR=int(sys.argv[4]); NL=int(sys.argv[5])
lam=a*a; h=a/m; Z0=arb(40)
bins=[(arb(0) if i==0 else EDGES[i-1]/lam, None if i==len(EDGES) else EDGES[i]/lam) for i in range(len(EDGES)+1)]
nb=len(bins)
Pb=[(-lam*lo).exp()-((-lam*hi).exp() if hi is not None else 0) for lo,hi in bins]
RMAX=a*arb(2).sqrt()*arb('1.0001'); RG=[RMAX*k/NR for k in range(NR+1)]
T0=time.time()
def pieces_F1(b):
    lo,hi=b; return [(lo, hi, lam, arb(0))]            # w = e^{-lam z} (alpha + beta z) on [lo, hi]
def pieces_F2(b1,b2):
    (l1,h1),(l2,h2)=b1,b2
    INF=arb(10)**6
    H1=h1 if h1 is not None else INF; H2=h2 if h2 is not None else INF
    def ln(z): # length of {z1 in [l1,H1] : z - z1 in [l2,H2]}
        lo=l1 if l1>z-H2 else z-H2; hi=H1 if H1<z-l2 else z-l2
        v=hi-lo; return v if v>0 else arb(0)
    br=sorted([l1+l2,l1+H2,H1+l2,H1+H2],key=lambda x: float(x.mid()))
    out=[]
    for u,v in zip(br,br[1:]):
        if float(v.mid())-float(u.mid())<=0: continue
        p=u+(v-u)/3; q=u+2*(v-u)/3; fp=ln(p); fq=ln(q); beta=(fq-fp)/(q-p); alpha=fp-beta*p
        out.append((u, None if float(v.mid())>1e5 else v, lam*lam*alpha, lam*lam*beta))
    return out
def Hvals(pcs):
    vals=[]
    for r in RG:
        tot=arb(0); r2=r*r
        for lo,hi,al,be in pcs:
            if float(lo.mid())>=float(Z0.mid()): continue
            top=Z0 if (hi is None or hi>Z0) else hi
            if r2==0:
                f=lambda z,an: (-acb(lam)*z).exp()*(acb(al)+acb(be)*z)*z
            else:
                f=lambda z,an,r2=r2: (-acb(lam)*z).exp()*(acb(al)+acb(be)*z)*acb.sqrt(acb(r2)+z*z,analytic=an)
            tot+=acb.integral(f,acb(lo),acb(top),rel_tol=2.0**-35).real
        vals.append(tot)
    # tail z > Z0: w(z) <= lam^2 z e^{-lam z} (F2) or lam e^{-lam z} (F1); sqrt <= z + r
    E=(-lam*Z0).exp()
    tail=lam*lam*E*(Z0*Z0/lam+2*Z0/lam**2+2/lam**3 + RMAX*(Z0/lam+1/lam**2)) + lam*E*(Z0+1/lam+RMAX)
    return [arb(v.lower()) for v in vals], [arb((v+tail).upper()) for v in vals]
def H_up(r):   # convex chord on the r-grid, r an arb ball of a nonnegative number
    k=int(float((r/RMAX*NR).upper().mid())); k=min(max(k,0),NR-1)
    # make sure r lies in [RG[k], RG[k+1]]; widen if needed
    while k>0 and not (r>=RG[k]): k-=1
    while k<NR-1 and not (r<=RG[k+1]): k+=1
    assert r>=RG[k] and r<=RG[k+1], "r-grid"
    return CUR_UP[k]+(CUR_UP[k+1]-CUR_UP[k])*(r-RG[k])/(RG[k+1]-RG[k])
def H_lo(r):
    k=int(float((r/RMAX*NR).lower().mid())); k=min(max(k,0),NR)
    while k>0 and not (RG[k]<=r): k-=1
    return CUR_LO[k]
def nnsqrt(q):   # sqrt of a ball known to enclose a nonnegative number
    assert q>=0 or q==0, 'negative square'
    return q.sqrt()
def Tw(s,d):   # triangular weight, s exact or ball
    v=(h-abs(s-d*h))/(h*h); return v
def lateral(di,dj,mode):
    # sub-rectangles: each axis [d h - h, d h + h] cut into NL equal parts (NL even, kinks on grid lines)
    xs=[h*arb(di*NL-NL+2*k)/NL for k in range(NL+1)]; ys=[h*arb(dj*NL-NL+2*k)/NL for k in range(NL+1)]   # exact 0 where the true value is 0
    tot=arb(0)
    if mode=='lo':
        def mom(u0,u1,d):  # int of T over [u0,u1] and first moment (T linear there)
            f0=Tw(u0,d); f1=Tw(u1,d); L=u1-u0
            m0=L*(f0+f1)/2; m1=L*(f0*(2*u0+u1)+f1*(u0+2*u1))/6
            return m0,m1
        MX=[mom(xs[k],xs[k+1],di) for k in range(NL)]; MY=[mom(ys[k],ys[k+1],dj) for k in range(NL)]
        for (wx,mx) in MX:
            for (wy,my) in MY:
                W=wx*wy
                if not (W>0): continue
                xb=mx/wx; yb=my/wy; q=(xb*xb+yb*yb).lower()
                rlo=arb(q).sqrt().lower() if q>0 else arb(0)      # exact point <= |xbar|
                tot+=W*H_lo(arb(rlo))
        return arb(tot.lower())
    else:
        HV={}
        def hv(i,j):
            if (i,j) not in HV:
                x=xs[i]; y=ys[j]; HV[(i,j)]=H_up(nnsqrt(x*x+y*y))
            return HV[(i,j)]
        w=lambda x,y: Tw(x,di)*Tw(y,dj)
        def tri(P):
            (x1,y1,h1),(x2,y2,h2),(x3,y3,h3)=P
            area=abs((x2-x1)*(y3-y1)-(x3-x1)*(y2-y1))/2
            s=(w(x1,y1)*h1+w(x2,y2)*h2+w(x3,y3)*h3)/20
            for p,q in ((0,1),(1,2),(0,2)):
                s+=w((P[p][0]+P[q][0])/2,(P[p][1]+P[q][1])/2)*(P[p][2]+P[q][2])/2*2/15
            s+=w((x1+x2+x3)/3,(y1+y2+y3)/3)*(h1+h2+h3)/3*9/20
            return area*s
        for i in range(NL):
            for j in range(NL):
                A=(xs[i],ys[j],hv(i,j)); B=(xs[i+1],ys[j],hv(i+1,j)); C=(xs[i+1],ys[j+1],hv(i+1,j+1)); D=(xs[i],ys[j+1],hv(i,j+1))
                tot+=tri([A,B,C])+tri([A,C,D])
        return arb(tot.upper())
# ---- tables
F1={}; F2={}
for b in range(nb):
    CUR_LO,CUR_UP=Hvals(pieces_F1(bins[b]))
    for di in range(m):
        for dj in range(di,m):
            F1[(di,dj,b)]=F1[(dj,di,b)]=lateral(di,dj,'lo')
print("F1 table done (%.0fs)"%(time.time()-T0),flush=True)
for b1 in range(nb):
    for b2 in range(nb):
        CUR_LO,CUR_UP=Hvals(pieces_F2(bins[b1],bins[b2]))
        for di in range(m):
            for dj in range(di,m):
                F2[(di,dj,b1,b2)]=F2[(dj,di,b1,b2)]=lateral(di,dj,'up')
print("F2 table done (%.0fs)"%(time.time()-T0),flush=True)
# sanity: sum over cell pairs of F1 = E|Delta| on the bin (both laws), compare plain f(a) pieces
# ---- selection (float, conservative: a tuple is kept iff its float lower bound > 1e-12) and rigorous sum
f1=np.zeros((m,m,nb)); f2=np.zeros((m,m,nb,nb)); pb=np.array([float(p.lower()) for p in Pb]); pbu=np.array([float(p.upper()) for p in Pb])
for k,v in F1.items(): f1[k]=float(v.lower())
for k,v in F2.items(): f2[k]=float(v.upper())
cells=[(i,j) for i in range(m) for j in range(m)]
CI=np.array([c[0] for c in cells]); CJ=np.array([c[1] for c in cells]); M2=m*m
cnt1=np.zeros((M2,M2,nb,nb,nb),dtype=np.int64); cnt2=np.zeros_like(cnt1); cnt3=np.zeros_like(cnt1); cnt4=np.zeros_like(cnt1)
SAVE=(M2**4*nb**3<=5*10**7)
if SAVE: SEL=np.zeros((M2,M2,M2,M2,nb,nb,nb),dtype=bool)
c2,c3,B1,B2,B3=np.meshgrid(np.arange(M2),np.arange(M2),np.arange(nb),np.arange(nb),np.arange(nb),indexing='ij')
c2,c3,B1,B2,B3=[x.ravel() for x in (c2,c3,B1,B2,B3)]
o=lambda x,y: (np.abs(CI[x]-CI[y]),np.abs(CJ[x]-CJ[y]))
d23=o(c2,c3)
T23=f1[d23[0],d23[1],B3]*pb[B1]*pb[B2]
nsel=0
for c0 in range(M2):
    d02=o(np.full_like(c2,c0),c2); T02=f2[d02[0],d02[1],B1,B2]*pbu[B3]
    for c1 in range(M2):
        d01=(abs(CI[c0]-CI[c1]),abs(CJ[c0]-CJ[c1])); d13=o(np.full_like(c3,c1),c3)
        L=f1[d01[0],d01[1],B1]*pb[B2]*pb[B3]+T23-T02-f2[d13[0],d13[1],B2,B3]*pbu[B1]
        sel=L>1e-12; k=int(sel.sum()); nsel+=k
        if k==0: continue
        if SAVE: SEL[c0,c1][c2[sel],c3[sel],B1[sel],B2[sel],B3[sel]]=True
        np.add.at(cnt1,(np.full(k,c0),np.full(k,c1),B1[sel],B2[sel],B3[sel]),1)
        np.add.at(cnt2,(c2[sel],c3[sel],B3[sel],B1[sel],B2[sel]),1)
        np.add.at(cnt3,(np.full(k,c0),c2[sel],B1[sel],B2[sel],B3[sel]),1)
        np.add.at(cnt4,(np.full(k,c1),c3[sel],B2[sel],B3[sel],B1[sel]),1)
G=arb(0)
def off(x,y): return (abs(int(CI[x])-int(CI[y])),abs(int(CJ[x])-int(CJ[y])))
for idx in zip(*np.nonzero(cnt1)):
    x,y,b1,b2,b3=idx; G+=int(cnt1[idx])*F1[off(x,y)+(b1,)]*Pb[b2]*Pb[b3]
for idx in zip(*np.nonzero(cnt2)):
    x,y,b3,b1,b2=idx; G+=int(cnt2[idx])*F1[off(x,y)+(b3,)]*Pb[b1]*Pb[b2]
for idx in zip(*np.nonzero(cnt3)):
    x,y,b1,b2,b3=idx; G-=int(cnt3[idx])*F2[off(x,y)+(b1,b2)]*Pb[b3]
for idx in zip(*np.nonzero(cnt4)):
    x,y,b2,b3,b1=idx; G-=int(cnt4[idx])*F2[off(x,y)+(b2,b3)]*Pb[b1]
G=G/arb(m)**8
print("a=%s m=%d edges=%s NR=%d NL=%d | tuples kept %d of %d | E[G 1_A] >= %s | saving per point >= %s  (%.0fs)"%(
  sys.argv[1],m,sys.argv[3],NR,NL,nsel,M2**4*nb**3,G.lower().str(10,radius=False),(G/3).lower().str(10,radius=False),time.time()-T0))
if SAVE: np.save('sel_%s_%d.npy'%(sys.argv[1],m),SEL)
import json; json.dump({'F1':{str(k):[float(v.lower()),float(v.upper())] for k,v in F1.items()},'F2':{str(k):[float(v.lower()),float(v.upper())] for k,v in F2.items()}},open('tab_%s_%d.json'%(sys.argv[1],m),'w'))
