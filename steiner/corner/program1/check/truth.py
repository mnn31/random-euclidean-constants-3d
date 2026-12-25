# Pointwise test of rej3s.c against the rule itself.
# For a configuration (a' = (x, rho); frame; z given by (r, th, ph)) the four points v = 0, a = a', b = e1, z are
# fixed. The event "c = (v; a, b) is in class j and c' = (q; p, z) is a corner of F" is then a Boolean function of
# the emptiness of a few balls (no other point of the process inside). This file evaluates that function straight
# from the rule (nearest neighbours, proposers), expands it in products of emptiness indicators (Moebius inversion
# over the truth table) and integrates over the scale: each product gives |union of its balls|^(-10/3). The
# volumes of the unions are taken from one common set of sample points. Nothing of sections 3 to 6 of the note is
# used except the meaning of the frame coordinates (section 6.2).
#   stage 1:  truth.py snap points.txt probes.txt mainfile        (snaps the points to the grid of the program)
#   stage 2:  truth.py cmp probes.txt probe_output.txt [samples [cachefile [fast]]]
#             A program value below the rule's value is looked at again with 10 times, then 80 times the samples,
#             and counted as low if it stays below 0.99 of the rule's value. With 'fast': one look, low = below 0.9.
import numpy as np, sys, itertools
NB=2048; NT=16384
def geom(x,rho,fr,r,th,ph):
    v=np.zeros(3); a=np.array([x,rho,0.0]); b=np.array([1.0,0,0]); t=np.hypot(x,rho)
    q,p,o=[(v,a,b),(a,v,b),(v,b,a),(b,v,a)][fr]; Lq=np.linalg.norm(p-q); e=(p-q)/Lq
    f1=np.array([-rho,x,0.0])/t if fr<2 else np.array([0.0,1.0,0.0])
    z=q+Lq*r*(np.cos(th)*e+np.sin(th)*np.cos(ph)*f1+np.sin(th)*np.sin(ph)*np.array([0,0,1.0]))
    return v,a,b,z,[(0,1),(1,0),(0,2),(2,0)][fr]
def gain(V,A,B):
    a=np.linalg.norm(A-V); b=np.linalg.norm(B-V); c=np.linalg.norm(A-B)
    if (a*a+b*b-c*c)/(2*a*b)<=-0.5: return 0.0
    if (a*a+c*c-b*b)/(2*a*c)<=-0.5: return b-c
    if (b*b+c*c-a*a)/(2*b*c)<=-0.5: return a-c
    s=(a+b+c)/2; ar=np.sqrt(max(s*(s-a)*(s-b)*(s-c),0.0)); return a+b-np.sqrt((a*a+b*b+c*c)/2+2*np.sqrt(3)*ar)
class World:
    """Four given points; 'empty(i, rad)' = no further point of the process in B(pt_i, rad)."""
    def __init__(s,pts): s.pts=pts; s.balls=[]; s.val=None; s.d=[[np.linalg.norm(pts[i]-pts[j]) for j in range(4)] for i in range(4)]
    def empty(s,i,rad):
        key=(i,rad)
        if key not in s.balls: s.balls.append(key)
        return True if s.val is None else s.val[s.balls.index(key)]
    def nn(s,x,y):                       # NN(x) = y
        ok=all(s.d[x][w]>s.d[x][y] for w in range(4) if w not in (x,y))
        return ok & s.empty(x,s.d[x][y])
    def prop(s,x,y1,y2):                 # x proposes, y1(x) = y1, y2(x) = y2
        o=[w for w in range(4) if w not in (x,y1,y2)][0]
        ok=(s.d[x][y1]<s.d[x][y2]) and (s.d[x][o]>s.d[x][y2]) and (s.d[y1][o]>=s.d[x][y2]) and (s.d[y1][y2]>=s.d[x][y2])
        return ok & s.empty(x,s.d[x][y2]) & s.nn(y1,x) & s.empty(y1,s.d[x][y2])
    def event(s,j,q,p):                  # points: 0 = v, 1 = a, 2 = b, 3 = z
        V,A,B,Z=0,1,2,3
        Aa=s.nn(A,V); Ab=s.nn(B,V); Oa=s.nn(V,A); R1=s.prop(V,A,B)
        cls=[Aa&Ab, Oa&Ab&(not Aa), R1&(not Ab)][j]
        N=lambda u,w: s.nn(u,w)|s.nn(w,u)
        inF=(N(q,p)&N(q,Z)) | s.prop(q,p,Z) | s.prop(q,Z,p)
        return cls & inF
def truth(x,rho,fr,r,th,ph,nsamp=60000,seed=1):
    v,a,b,z,(q,p)=geom(x,rho,fr,r,th,ph); pts=[v,a,b,z]
    gc=gain(v,a,b); gq=gain(pts[q],pts[p],z)
    out=[0.0,0.0,0.0]
    if not (gq>gc>0): return out,gq,gc
    if np.linalg.norm(a)>=1 or np.linalg.norm(a-b)<1: return out,gq,gc          # c needs |a| < |b| <= |a - b|
    rng=np.random.default_rng(seed)
    for j in range(3):
        W=World(pts); W.event(j,q,p); m=len(W.balls)
        tt=np.zeros(1<<m)
        for bits in range(1<<m):
            W.val=[bool(bits>>i&1) for i in range(m)]; tt[bits]=W.event(j,q,p)
        if not tt.any(): continue
        coef=tt.copy()                                   # Moebius inversion: f = sum_S coef_S prod_{i in S} E_i
        for i in range(m):
            for bits in range(1<<m):
                if bits>>i&1: coef[bits]-=coef[bits^(1<<i)]
        assert coef[0]==0
        cen=np.array([pts[i] for i,_ in W.balls]); rad=np.array([rr for _,rr in W.balls])
        lo=(cen-rad[:,None]).min(0); hi=(cen+rad[:,None]).max(0); X=lo+(hi-lo)*rng.random((nsamp,3))
        sig=np.zeros(nsamp,dtype=np.int64)
        for i in range(m): sig|=(((X-cen[i])**2).sum(1)<rad[i]**2).astype(np.int64)<<i
        cnt=np.bincount(sig,minlength=1<<m).astype(float)
        sub=cnt.copy()                                   # sub[S] = number of samples whose signature is a subset of S
        for i in range(m):
            for bits in range(1<<m):
                if bits>>i&1: sub[bits]+=sub[bits^(1<<i)]
        full=(1<<m)-1; vol=np.prod(hi-lo)/nsamp
        tot=0.0
        for S in range(1,1<<m):
            if coef[S]!=0:
                u=(nsamp-sub[full^S])*vol                # volume of the union of the balls of S
                tot+=coef[S]*u**(-10.0/3)
        out[j]=max(tot,0.0)
    return out,gq,gc
if sys.argv[1]=="snap":
    pr=open(sys.argv[3],"w"); blocks=set()
    for i,l in enumerate(open(sys.argv[2])):
        t=l.split(); c,fr,kind=int(t[0]),int(t[1]),int(t[2]); x,rho,r,th,ph=[float(u) for u in t[3:8]]
        bx=int(np.floor(x*NB))+NB//2; br=int(np.floor(rho*NB)); kt=int(round(th/(2*np.pi/3)*NT)); kp=int(round(ph/np.pi*NT))
        kt=min(max(kt,0),NT); kp=min(max(kp,0),NT)
        pr.write("%d %d %d %d %d %d %d %.17g\n"%(i,c,fr,kind,bx,br,kt*NT+kp,r)); blocks.add((bx,br))
    pr.close(); mf=open(sys.argv[4],"w"); mf.write("# n %d nb %d NSL 256\n"%(NB,NB))
    for bx,br in sorted(blocks): mf.write("%d %d 1 1 1 1\n"%(bx,br))
else:
    P={}
    for l in open(sys.argv[3]):
        t=l.split()
        if t and t[0]=="PROBE": P[int(t[1])]=[float(u) for u in t[2:7]]
    NS1=int(sys.argv[4]) if len(sys.argv)>4 else 100000
    import os
    cache=sys.argv[5] if len(sys.argv)>5 else None; CA={}        # optional file that keeps the first-look values of the rule
    if cache and os.path.exists(cache):
        for l in open(cache): t=l.split(); CA[int(t[0])]=[float(u) for u in t[1:4]]
    cf=open(cache,"a") if cache else None
    FAST=len(sys.argv)>6                                         # one look only, 'low' means below 0.9 of the rule
    n=0; real=0; miss=0; low=0; ratios=[]; tab={}
    for l in open(sys.argv[2]):
        t=l.split(); i,c,fr,kind,bx,br,kk=[int(u) for u in t[:7]]; r=float(t[7]); kt,kp=divmod(kk,NT)
        x=(bx-NB//2+0.5)/NB; rho=(br+0.5)/NB; th=2*np.pi/3*kt/NT; ph=np.pi*kp/NT
        n+=1
        if i in CA: tr=CA[i]
        else:
            tr,gq,gc=truth(x,rho,fr,r,th,ph,nsamp=NS1,seed=1000+i)
            if cf: cf.write("%d %.12g %.12g %.12g\n"%(i,tr[0],tr[1],tr[2]))
        if i not in P: prog=[0,0,0]; om=0
        else: prog=P[i][:3]; om=P[i][4]
        key=(fr,c)
        for j in range(3):
            if tr[j]>0:
                real+=1; pv=prog[j] if om>0 else 0.0; st=tab.setdefault((fr,j+1),[0,0,0,[]]); st[0]+=1
                if pv<=0: miss+=1; st[1]+=1
                elif pv<tr[j]:
                    if FAST: tr2=tr
                    else:
                        tr2,_,_=truth(x,rho,fr,r,th,ph,nsamp=10*NS1,seed=5000000+i)       # second look, ten times the samples
                        if pv<0.99*tr2[j]: tr2,_,_=truth(x,rho,fr,r,th,ph,nsamp=80*NS1,seed=9000000+i)   # third look
                    if pv<(0.9 if FAST else 0.99)*tr2[j]: low+=1; st[2]+=1
                    st[3].append(pv/tr2[j])
                else: st[3].append(pv/tr[j])
    print("probe points %d; (point, class) pairs where the rule gives a positive density: %d; program gives 0: %d; program below the rule: %d"%(n,real,miss,low))
    for k in sorted(tab):
        st=tab[k]; rr=np.array(st[3]) if st[3] else np.array([np.nan])
        print("  frame %d class E%d: pairs %4d, program 0: %4d, program low: %4d, ratio program/rule: min %.3f median %.3f"%(k[0],k[1],st[0],st[1],st[2],rr.min(),np.median(rr)))
