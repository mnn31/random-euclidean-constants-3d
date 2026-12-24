# usage: a m edges NR NL
# Rigorous upper bound for beta_TSP(3): column tour with period-4 blocks (5 points p0..p4, ends fixed, the 3 interior
# points visited in one of 6 orders chosen from discretised data). All quantities are UPPER bounds (python-flint arb).
# Column a x a, lam = a^2. Heights in rescaled units u = lam z, gaps u_k iid Exp(1). Bins of u: edges given.
# Data tau = (cells c0..c4 in an m x m grid, bins b1..b4 of the 4 gaps). For an edge (i,j), i<j:
#   E[|p_i p_j| 1_tau] = m^-10 F_{ij}(offset(c_i,c_j); b_{i+1..j}) prod_{k not in (i,j]} P(b_k),
#   F(offset; bins) = int int T(s) T(t) H(sqrt(s^2+t^2)) ds dt,  H(r) = int e^{-u} vol(u) sqrt(r^2 + (u/lam)^2) du,
#   vol(u) = (k-1)-volume of {(u_1..u_k) in b x ... x b : sum = u}  (piecewise polynomial, exact rational).
# Upper bounds as in swap_arb.py (convex interpolation on triangles, chord on the r-grid, explicit tail).
import sys, time, itertools
from fractions import Fraction as Fr
import numpy as np
from flint import arb, acb, ctx
ctx.prec=64
a=arb(sys.argv[1]); m=int(sys.argv[2]); EDG=[Fr(e) for e in sys.argv[3].split(',')]; NR=int(sys.argv[4]); NL=int(sys.argv[5])
lam=a*a; h=a/m; U0=Fr(90)
BINS=[(Fr(0) if i==0 else EDG[i-1], None if i==len(EDG) else EDG[i]) for i in range(len(EDG)+1)]; nb=len(BINS)
def af(x): return arb(x.numerator)/x.denominator
Pb=[(-af(lo)).exp()-((-af(hi)).exp() if hi is not None else arb(0)) for lo,hi in BINS]
RMAX=a*arb(2).sqrt()*arb('1.0001'); RG=[RMAX*k/NR for k in range(NR+1)]
T0=time.time()
# ---------- exact piecewise polynomials: list of (lo, hi or None, coeffs [c0, c1, ...]) in the variable u
def padd(p,q):
    r=[Fr(0)]*max(len(p),len(q))
    for i,c in enumerate(p): r[i]+=c
    for i,c in enumerate(q): r[i]+=c
    return r
def pshift(p,s):  # p(u - s)
    r=[Fr(0)]*len(p)
    from math import comb
    for n,c in enumerate(p):
        for k in range(n+1): r[k]+=c*comb(n,k)*(-s)**(n-k)
    return r
def pint(p):  # antiderivative with zero constant
    return [Fr(0)]+[c/(i+1) for i,c in enumerate(p)]
def peval(p,x): return sum(c*x**i for i,c in enumerate(p))
def conv_ind(f,l,hh):
    # g(u) = int_{u-hh}^{u-l} f(v) dv for f piecewise polynomial with compact or right-infinite support
    # build antiderivative F (continuous), F = 0 left of support
    pieces=sorted(f,key=lambda t:t[0]); Fp=[]; acc=Fr(0)
    for lo,hi,p in pieces:
        P=pint(p); c=acc-peval(P,lo); P=padd(P,[c]); Fp.append((lo,hi,P))
        if hi is not None: acc=peval(P,hi)
    def Fpiece_shift(s):  # F(u - s) as pieces
        out=[(lo+s, None if hi is None else hi+s, pshift(P,s)) for lo,hi,P in Fp]
        last=Fp[-1]
        if last[1] is not None: out.append((last[1]+s,None,[acc]))   # constant after support
        return out
    A=Fpiece_shift(l)
    B=Fpiece_shift(hh) if hh is not None else []
    bps=sorted(set([x for lo,hi,_ in A+B for x in (lo,hi) if x is not None]))
    res=[]
    def at(pcs,x):  # poly active on [x, next)
        for lo,hi,P in pcs:
            if lo<=x and (hi is None or x<hi): return P
        return [Fr(0)]
    for i,x in enumerate(bps):
        nx=bps[i+1] if i+1<len(bps) else None
        P=padd(at(A,x),[-c for c in at(B,x)])
        if any(c!=0 for c in P): res.append((x,nx,P))
    return res
def law(bins):
    lo,hi=BINS[bins[0]]; f=[(lo,hi,[Fr(1)])]
    for b in bins[1:]:
        l2,h2=BINS[b]; f=conv_ind(f,l2,h2)
    return f
# ---------- H on the r-grid for a law
def Hup(f):
    k=len(BINS)  # unused
    vals=[]
    for r in RG:
        r2=r*r; tot=arb(0)
        for lo,hi,P in f:
            if lo>=U0: continue
            top=U0 if (hi is None or hi>U0) else hi
            Pa=[af(c) for c in P]
            if r2==0:
                g=lambda u,an,Pa=Pa: (-u).exp()*sum(acb(c)*u**i for i,c in enumerate(Pa))*u/acb(lam)
            else:
                g=lambda u,an,Pa=Pa,r2=r2: (-u).exp()*sum(acb(c)*u**i for i,c in enumerate(Pa))*acb.sqrt(acb(r2)+u*u/acb(lam*lam),analytic=an)
            tot+=acb.integral(g,acb(af(lo)),acb(af(top)),rel_tol=2.0**-35).real
        vals.append(tot)
    # tail u > U0: vol(u) <= u^{k-1}/(k-1)! <= u^3 (k <= 3 here, conservative), sqrt <= RMAX + u/lam:
    # int_U0^inf e^{-u} u^3 (RMAX + u/lam) du = RMAX Gamma(4,U0) + Gamma(5,U0)/lam
    # U.gamma_upper(arb(s)) is the upper incomplete gamma function Gamma(s, U) with U = 90
    # (python-flint convention: z.gamma_upper(s) = Gamma(s, z)); so this is RMAX Gamma(4, 90) + Gamma(5, 90)/lam.
    U=af(U0); tail=RMAX*U.gamma_upper(arb(4))+U.gamma_upper(arb(5))/lam
    return [arb((v+tail).upper()) for v in vals]
def H_up(r):
    k=int(float((r/RMAX*NR).upper().mid())); k=min(max(k,0),NR-1)
    while k>0 and not (r>=RG[k]): k-=1
    while k<NR-1 and not (r<=RG[k+1]): k+=1
    assert r>=RG[k] and r<=RG[k+1], "r-grid"
    return CUR[k]+(CUR[k+1]-CUR[k])*(r-RG[k])/(RG[k+1]-RG[k])
def Tw(s,d): return (h-abs(s-d*h))/(h*h)
def lateral_up(di,dj):
    xs=[h*arb(di*NL-NL+2*k)/NL for k in range(NL+1)]; ys=[h*arb(dj*NL-NL+2*k)/NL for k in range(NL+1)]
    HV={}
    def hv(i,j):
        if (i,j) not in HV:
            q=xs[i]*xs[i]+ys[j]*ys[j]; HV[(i,j)]=H_up(q.sqrt() if q>0 else arb(0))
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
    tot=arb(0)
    for i in range(NL):
        for j in range(NL):
            A=(xs[i],ys[j],hv(i,j)); B=(xs[i+1],ys[j],hv(i+1,j)); C=(xs[i+1],ys[j+1],hv(i+1,j+1)); D=(xs[i],ys[j+1],hv(i,j+1))
            tot+=tri([A,B,C])+tri([A,C,D])
    return arb(tot.upper())
# ---------- tables: F[k][bins tuple][(di,dj)]
F={}
for k in (1,2,3):
    for bins in itertools.product(range(nb),repeat=k):
        CUR=Hup(law(bins))
        for di in range(m):
            for dj in range(di,m):
                F[(bins,di,dj)]=F[(bins,dj,di)]=lateral_up(di,dj)
    print("tables k=%d done (%.0fs)"%(k,time.time()-T0),flush=True)
# sanity: summing a 1-gap table over all bins and cell offsets must give f(a) (plain column cost)
plain=arb(0)
for di in range(m):
    for dj in range(m):
        mult=(2*(m-di) if di else m)*(2*(m-dj) if dj else m)
        for b in range(nb): plain+=mult*F[((b,),di,dj)]
print("check: plain column cost from the tables <= %s"%(plain/m**4).str(10),flush=True)
# ---------- selection (float) and exact aggregation of counts
ORD=[((0,1),(1,2),(2,3),(3,4)),((0,1),(1,3),(2,3),(2,4)),((0,2),(1,2),(1,3),(3,4)),((0,2),(2,3),(1,3),(1,4)),((0,3),(1,3),(1,2),(2,4)),((0,3),(2,3),(1,2),(1,4))]
PAIRS=[(0,1),(1,2),(2,3),(3,4),(0,2),(1,3),(2,4),(0,3),(1,4)]; PI={p:i for i,p in enumerate(PAIRS)}
M2=m*m; CI=np.array([c//m for c in range(M2)]); CJ=np.array([c%m for c in range(M2)])
pbf=np.array([float(p.upper()) for p in Pb])
# float table T[pair][di,dj,b1,b2,b3,b4] = F(...) * prod of other bins (upper bounds as floats)
Tf=np.zeros((9,m,m,nb,nb,nb,nb))
for pi,(i,j) in enumerate(PAIRS):
    for di in range(m):
        for dj in range(m):
            for bb in itertools.product(range(nb),repeat=4):
                v=float(F[(tuple(bb[i:j]),di,dj)].upper())
                for k in range(4):
                    if not (i<=k<j): v*=pbf[bb[k]]
                Tf[(pi,di,dj)+bb]=v
c2,c3,c4,B1,B2,B3,B4=[x.ravel() for x in np.meshgrid(*[np.arange(M2)]*3,*[np.arange(nb)]*4,indexing='ij')]
C=[None,None,c2,c3,c4]
KEY=9*m*m*nb**4
counts=np.zeros(KEY,dtype=np.int64)
def off(x,y): return np.abs(CI[x]-CI[y]), np.abs(CJ[x]-CJ[y])
choice_hist=np.zeros(6,dtype=np.int64)
SAVE=M2**5*nb**4<=3*10**7
if SAVE: CH=np.zeros((M2,M2,M2,M2,M2,nb,nb,nb,nb),dtype=np.uint8)
for c0 in range(M2):
    C[0]=np.full_like(c2,c0)
    for c1 in range(M2):
        C[1]=np.full_like(c2,c1)
        O={p:off(C[p[0]],C[p[1]]) for p in PAIRS}
        val={p:Tf[(PI[p],)+O[p]+(B1,B2,B3,B4)] for p in PAIRS}
        cost=np.stack([sum(val[p] for p in o) for o in ORD]); ch=np.argmin(cost,0)
        choice_hist+=np.bincount(ch,minlength=6)
        if SAVE: CH[c0,c1][c2,c3,c4,B1,B2,B3,B4]=ch
        for oi,o in enumerate(ORD):
            sel=ch==oi
            if not sel.any(): continue
            for p in o:
                di,dj=O[p]; key=((((PI[p]*m+di[sel])*m+dj[sel])*nb+B1[sel])*nb+B2[sel])*nb*nb+B3[sel]*nb+B4[sel]
                counts+=np.bincount(key,minlength=KEY)
tot=arb(0)
for key in np.nonzero(counts)[0]:
    k=int(key); b4=k%nb; k//=nb; b3=k%nb; k//=nb; b2=k%nb; k//=nb; b1=k%nb; k//=nb; dj=k%m; k//=m; di=k%m; pi=k//m
    i,j=PAIRS[pi]; bb=(b1,b2,b3,b4); v=F[(bb[i:j],di,dj)]
    for t in range(4):
        if not (i<=t<j): v=v*Pb[bb[t]]
    tot+=int(counts[key])*v
beta=tot/arb(m)**10/4
print("a=%s m=%d edges=%s NR=%d NL=%d | orders used %s | beta_TSP(3) <= %s  (%.0fs)"%(sys.argv[1],m,sys.argv[3],NR,NL,list(choice_hist),beta.upper().str(10,radius=False),time.time()-T0))
if SAVE: np.save('choice_%s_%d.npy'%(sys.argv[1],m),CH)
