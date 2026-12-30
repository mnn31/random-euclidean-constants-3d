# geoord.py -- FLOATS ONLY, no bound, no rounding control. The geometry of sections 7A.3, 7B.2 and 9A of PROOF.md:
# point geometry with exact arcs, and the enclosures over a
# cell B = box of (sigma, phi, tau) x square of q. The names of this program are listed in NAMES.md (Y = Yc, c = nu_u, R = Ro_u, W = Theta_tau, om = So).
import math
MUT=''          # tests of the test: 'delta' (no angle margin), 'hull' (no hull at the kinks of s_u, t_u), 'dY' (no dY_u in grad rho), 'psi' (Psi from sure covers only)
A_=0.85; B0=0.5; ASTAR=A_/(A_-B0); TP=2*math.pi
def Yz(s): return min((1+A_)*s/2-A_/2,(1+B0)*s/2)
def dYz(s): return (1+A_)/2 if s<ASTAR else (1+B0)/2
# ---------------- exact arcs at a point
def cover(i,j,discs):
    """arc of circle i covered by the open disc j: (direction, half width)"""
    xi,yi,ri=discs[i]; xj,yj,rj=discs[j]; dx=xj-xi; dy=yj-yi; d=math.hypot(dx,dy); u=(ri+rj)-d; dif=ri-rj
    if u<=0 or d-dif<=0: return math.atan2(dy,dx),0.0
    if d+dif<=0: return math.atan2(dy,dx),math.pi
    return math.atan2(dy,dx),2*math.atan2(math.sqrt(u*(d-dif)),math.sqrt((d+dif)*(d+ri+rj)))
def comp(cov):
    """complement on the circle of arcs (centre, half width): list of (al, be) in [0, 2 pi]"""
    iv=[]
    for th,hw in cov:
        if hw<=0: continue
        if hw>=math.pi: return []
        lo=(th-hw)%TP; hi=lo+2*hw
        if hi>TP: iv.append((lo,TP)); iv.append((0.0,hi-TP))
        else: iv.append((lo,hi))
    iv.sort(); arcs=[]; cur=0.0
    for lo,hi in iv:
        if lo>cur: arcs.append((cur,lo))
        cur=max(cur,hi)
    if cur<TP: arcs.append((cur,TP))
    return arcs
def lnarcs(arcs,r): return (r*sum(b-a for a,b in arcs), r*sum(math.sin(b)-math.sin(a) for a,b in arcs), r*sum(math.cos(a)-math.cos(b) for a,b in arcs))
def LN(i,discs,others=None):
    others=[j for j in range(len(discs)) if j!=i] if others is None else others
    return lnarcs(comp([cover(i,j,discs) for j in others]),discs[i][2])
def area(discs):
    t=0.0
    for i,(x,y,r) in enumerate(discs):
        L,nx,ny=LN(i,discs); t+=r*L+x*nx+y*ny
    return 0.5*t
def point(x,rooms=2):
    """all quantities of 7A.3 and Lemma 7B.4 at x = (sigma, phi, tau, q1, q2)"""
    s,ph,ta,q1,q2=x; yz=Yz(s); sp=math.sqrt(1+s*s-2*s*math.cos(ph)); C=[(0.0,0.0),(1.0,0.0),(s*math.cos(ph),s*math.sin(ph))]
    Y=[1+yz-sp,1+yz-s,yz] if rooms==2 else [0.5,0.5,yz]; ru=[1.0,1.0,s]; c=[2*(Y[u]+ta) for u in range(3)]; su=[max(s,c[u]) for u in range(3)]
    d=[math.hypot(q1-cc[0],q2-cc[1]) for cc in C]; g=[d[u]-Y[u] for u in range(3)]; H=[d[u]-A_*ru[u] for u in range(3)]
    ug=min(range(3),key=lambda u:g[u]); uH=min(range(3),key=lambda u:H[u]); r1=2*(g[ug]-ta)/(1+B0); r2=(2*(g[ug]-ta)-H[uH])/A_; rho=max(r1,r2)
    e=[Y[u]+ta+(1+B0)*rho/2 for u in range(3)]; t=[max(su[u],e[u]) for u in range(3)]
    R=[max(su[u],min(c[u]/(1-B0),(c[u]-A_*ru[u])/(1-A_))) for u in range(3)]
    return dict(C=C,Y=Y,ru=ru,c=c,su=su,d=d,g=g,H=H,ug=ug,uH=uH,r1=r1,r2=r2,rho=rho,e=e,t=t,R=R,sp=sp,delta=min(d),
                inW=all(d[u]>su[u] for u in range(3)) and rho<min(d))
def discs_om(x,p=None):
    p=p or point(x); return [(p['C'][u][0],p['C'][u][1],p['t'][u]) for u in range(3)]+[(x[3],x[4],p['rho'])]
def om(x,p=None):
    """So (here omega-) as the difference of two exact union areas"""
    D=discs_om(x,p); return area(D)-area(D[:3])
def area_A(x,p=None):
    p=p or point(x); return area([(p['C'][u][0],p['C'][u][1],p['su'][u]) for u in range(3)])
def psi_arcs(u,D):
    """Psi_u at a point by the list of covers of Lemma 9A.4a: the outside of disc q, and the two other discs of T"""
    th,a=cover(u,3,D); cov=[(th+math.pi,math.pi-a)]+[cover(u,j,D) for j in range(3) if j!=u]
    if a<=0: return []
    return comp(cov)
def dY(x,p):
    s,ph=x[0],x[1]; y=dYz(s); return [[y-(s-math.cos(ph))/p['sp'],-s*math.sin(ph)/p['sp'],0,0,0],[y-1,0,0,0,0],[y,0,0,0,0]]
def grad_d(x,p,u):
    s,ph,ta,q1,q2=x; e=((q1-p['C'][u][0])/p['d'][u],(q2-p['C'][u][1])/p['d'][u]); v=[0.0,0.0,0.0,e[0],e[1]]
    if u==2: v[0]=-(e[0]*math.cos(ph)+e[1]*math.sin(ph)); v[1]=-s*(-e[0]*math.sin(ph)+e[1]*math.cos(ph))
    return v
def grad_rho(x,p):
    dy=dY(x,p); gg=[a-b for a,b in zip(grad_d(x,p,p['ug']),dy[p['ug']])]; gg[2]-=1.0
    if p['r1']>=p['r2']: return [2*v/(1+B0) for v in gg]
    gh=grad_d(x,p,p['uH'])
    if p['uH']==2: gh[0]-=A_
    return [(2*gg[k]-gh[k])/A_ for k in range(5)]
def grad_t(x,p,gr):
    dy=dY(x,p); out=[]
    for u in range(3):
        if p['e'][u]>=p['su'][u]: v=[dy[u][k]+(1+B0)/2*gr[k] for k in range(5)]; v[2]+=1.0
        elif p['c'][u]>=x[0]: v=[2*dy[u][k] for k in range(5)]; v[2]+=2.0
        else: v=[1.0,0,0,0,0]
        out.append(v)
    return out
def d_om(x):
    """the five derivatives of So (here om, omega-) by Lemma 9A.2a with the tables of 9A.3; also the arcs"""
    s,ph=x[0],x[1]; p=point(x); D=discs_om(x,p); gr=grad_rho(x,p); gt=grad_t(x,p,gr)
    Lq=LN(3,D); ps=[lnarcs(psi_arcs(u,D),D[u][2]) for u in range(3)]
    dCz=[(math.cos(ph),math.sin(ph)),(-s*math.sin(ph),s*math.cos(ph)),(0,0),(0,0),(0,0)]; dq=[(0,0),(0,0),(0,0),(1,0),(0,1)]
    out=[]
    for j in range(5):
        v=Lq[0]*gr[j]+Lq[1]*dq[j][0]+Lq[2]*dq[j][1]
        for u in range(3): v-=ps[u][0]*gt[u][j]
        v-=ps[2][1]*dCz[j][0]+ps[2][2]*dCz[j][1]
        out.append(v)
    val=0.5*(p['rho']*Lq[0]+x[3]*Lq[1]+x[4]*Lq[2]-sum(D[u][2]*ps[u][0]+D[u][0]*ps[u][1]+D[u][1]*ps[u][2] for u in range(3)))
    return out,dict(Lq=Lq,ps=ps,gr=gr,gt=gt,p=p,val=val)
# ---------------- intervals (pairs lo, hi)
def iadd(a,b): return (a[0]+b[0],a[1]+b[1])
def isub(a,b): return (a[0]-b[1],a[1]-b[0])
def imul(a,b):
    v=(a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]); return (min(v),max(v))
def iscale(c,a): return (c*a[0],c*a[1]) if c>=0 else (c*a[1],c*a[0])
def ihull(a,b): return (min(a[0],b[0]),max(a[1],b[1]))
def imig(a): return 0.0 if a[0]<=0<=a[1] else min(abs(a[0]),abs(a[1]))
def imag(a): return max(abs(a[0]),abs(a[1]))
def idiv(a,b):
    assert b[0]>0; v=(a[0]/b[0],a[0]/b[1],a[1]/b[0],a[1]/b[1]); return (min(v),max(v))
def icos(a):
    lo,hi=a; v=[math.cos(lo),math.cos(hi)]; k=math.ceil(lo/math.pi)
    while k*math.pi<=hi: v.append(math.cos(k*math.pi)); k+=1
    return (min(v),max(v))
def isin(a): return icos((a[0]-math.pi/2,a[1]-math.pi/2))
def inorm(vx,vy): return (math.hypot(imig(vx),imig(vy)),math.hypot(imag(vx),imag(vy)))
def imax(L): return (max(v[0] for v in L),max(v[1] for v in L))
def active(L):
    """indices of the terms of a maximum that can be active (9A.3)"""
    m=max(v[0] for v in L); return [k for k,v in enumerate(L) if v[1]>=m]
def pair_cover(i,j,cen,rad):
    """9A.4, steps 1 to 3: (centre, a-, a+) of the cover of circle i by disc j over the cell; fallback (0, 0, pi)"""
    Dx=isub(cen[j][0],cen[i][0]); Dy=isub(cen[j][1],cen[i][1]); dm,dp=inorm(Dx,Dy); cx=0.5*(Dx[0]+Dx[1]); cy=0.5*(Dy[0]+Dy[1])
    e=0.5*math.hypot(Dx[1]-Dx[0],Dy[1]-Dy[0]); dc=math.hypot(cx,cy)
    if dm<=0 or dc<=0 or rad[i][0]<=0 or rad[j][0]<=0: return (0.0,0.0,math.pi)
    thc=math.atan2(cy,cx); Dl=math.asin(e/dc) if e<dc else math.pi
    if MUT=='delta': Dl=0.0
    # kappa = (|D|^2 + r_i^2 - r_j^2)/(2 |D| r_i) = |D|/(2 r_i) + (r_i^2 - r_j^2)/(2 |D| r_i), in interval arithmetic
    num=isub(iadd((dm*dm,dp*dp),(rad[i][0]**2,rad[i][1]**2)),(rad[j][0]**2,rad[j][1]**2)); den=(2*dm*rad[i][0],2*dp*rad[i][1]); kap=idiv(num,den)
    gm=math.acos(max(-1.0,min(1.0,kap[1]))); gp=math.acos(max(-1.0,min(1.0,kap[0])))
    return (thc,max(0.0,gm-Dl),min(math.pi,gp+Dl))
def ln_encl(Fm,Fp,r):
    lm=sum(b-a for a,b in Fm); lp=sum(b-a for a,b in Fp); m=lp-lm
    nx=sum(math.sin(b)-math.sin(a) for a,b in Fm); ny=sum(math.cos(a)-math.cos(b) for a,b in Fm)
    L=(r[0]*lm,r[1]*lp); Nx=imul(r,(nx-m,nx+m)); Ny=imul(r,(ny-m,ny+m)); c=2*r[1]
    return L,(max(Nx[0],-c),min(Nx[1],c)),(max(Ny[0],-c),min(Ny[1],c))
def cell_encl(c,h,rooms=2):
    """enclosures over the cell with centre c and widths h (9A.3, 9A.4, Lemma 9A.4a)"""
    I=[(c[k]-h[k]/2,c[k]+h[k]/2) for k in range(5)]; S,PH,TA,Q1,Q2=I; cs=icos(PH); sn=isin(PH)
    Cz=(imul(S,cs),imul(S,sn)); cen=[((0.0,0.0),(0.0,0.0)),((1.0,1.0),(0.0,0.0)),Cz,(Q1,Q2)]
    yz=(Yz(S[0]),Yz(S[1])); dy=((1+A_)/2,(1+A_)/2) if S[1]<ASTAR else (((1+B0)/2,(1+B0)/2) if S[0]>ASTAR else ((1+B0)/2,(1+A_)/2))
    spf=lambda s,p: math.sqrt(1+s*s-2*s*math.cos(p)); SP=(spf(S[0],PH[0]),spf(S[1],PH[1]))           # sigma' grows in sigma and in phi
    one=(1.0,1.0); zero=(0.0,0.0)
    if rooms==2:
        Yi=[isub(iadd(one,yz),SP),(1+Yz(S[1])-S[1],1+Yz(S[0])-S[0]),yz]                             # Y_1 falls in sigma
        dYi=[[isub(dy,idiv(isub(S,cs),SP)),iscale(-1,idiv(imul(S,sn),SP)),zero,zero,zero],[isub(dy,one),zero,zero,zero,zero],[dy,zero,zero,zero,zero]]
    else:
        Yi=[(0.5,0.5),(0.5,0.5),yz]; dYi=[[zero]*5,[zero]*5,[dy,zero,zero,zero,zero]]
    ri=[one,one,S]; ci=[iscale(2,iadd(Yi[u],TA)) for u in range(3)]; si=[imax([S,ci[u]]) for u in range(3)]
    dci=[[iscale(2,dYi[u][k]) for k in range(5)] for u in range(3)]
    for u in range(3): dci[u][2]=iadd(dci[u][2],(2.0,2.0))
    eS=[one,zero,zero,zero,zero]
    def hullv(L): return [(min(v[k][0] for v in L),max(v[k][1] for v in L)) for k in range(5)]
    dsi=[]
    for u in range(3):
        act=active([S,ci[u]])
        if MUT=='hull': act=[0] if 0.5*(S[0]+S[1])>=0.5*(ci[u][0]+ci[u][1]) else [1]
        dsi.append(hullv([[eS,dci[u]][k] for k in act]))
    dvec=[(isub(Q1,cen[u][0]),isub(Q2,cen[u][1])) for u in range(3)]; d=[inorm(*dvec[u]) for u in range(3)]
    out=dict(I=I,Y=Yi,c=ci,s=si,d=d,delta=(min(x[0] for x in d),min(x[1] for x in d)),cen=cen,dY=dYi,ds=dsi)
    out['R']=[max(si[u][1],min(ci[u][1]/(1-B0),(ci[u][1]-A_*ri[u][0])/(1-A_))) for u in range(3)]      # upper ends R_u+ (for u = z: a r_u from below)
    out['ok']=False
    if min(x[0] for x in d)<=0: return out
    e=[]
    for u in range(3):
        ex=idiv(dvec[u][0],d[u]) if dvec[u][0][0]>=0 or dvec[u][0][1]<=0 else (dvec[u][0][0]/d[u][0],dvec[u][0][1]/d[u][0])
        ey=idiv(dvec[u][1],d[u]) if dvec[u][1][0]>=0 or dvec[u][1][1]<=0 else (dvec[u][1][0]/d[u][0],dvec[u][1][1]/d[u][0])
        e.append(((max(ex[0],-1.0),min(ex[1],1.0)),(max(ey[0],-1.0),min(ey[1],1.0))))
    def gd(u):
        v=[zero,zero,zero,e[u][0],e[u][1]]
        if u==2:
            v[0]=iscale(-1,iadd(imul(e[2][0],cs),imul(e[2][1],sn))); v[1]=iscale(-1,imul(S,iadd(imul(e[2][0],iscale(-1,sn)),imul(e[2][1],cs))))
        return v
    g=[isub(d[u],Yi[u]) for u in range(3)]; H=[isub(d[u],iscale(A_,ri[u])) for u in range(3)]
    gmin=(min(x[0] for x in g),min(x[1] for x in g)); Hmin=(min(x[0] for x in H),min(x[1] for x in H))
    r1=(2*(gmin[0]-TA[1])/(1+B0),2*(gmin[1]-TA[0])/(1+B0))
    def Bm(lower):                                                                                   # 9A.3, the last lines of the kinks: 2 g - H = min_u max_v (2 g_u - H_v), the term v = u taken together
        best=math.inf
        for u in range(3):
            if lower: t=max([d[u][0]-2*Yi[u][1]+A_*ri[u][0]-2*TA[1]]+[2*d[u][0]-d[v][1]-2*Yi[u][1]+A_*ri[v][0]-2*TA[1] for v in range(3) if v!=u])
            else: t=max([d[u][1]-2*Yi[u][0]+A_*ri[u][1]-2*TA[0]]+[2*d[u][1]-d[v][0]-2*Yi[u][0]+A_*ri[v][1]-2*TA[0] for v in range(3) if v!=u])
            best=min(best,t)
        return best
    r2=(Bm(True)/A_,Bm(False)/A_); rho=(max(r1[0],r2[0]),max(r1[1],r2[1]))
    grs=[]; ugs=[u for u in range(3) if g[u][0]<=gmin[1]]; uHs=[u for u in range(3) if H[u][0]<=Hmin[1]]
    eT=[zero,zero,one,zero,zero]
    for u in ugs:
        gg=gd(u)
        if MUT!='dY' or u==2: gg=[isub(gg[k],dYi[u][k]) for k in range(5)]
        gg[2]=isub(gg[2],one)
        if r1[1]>=r2[0]: grs.append([iscale(2/(1+B0),v) for v in gg])
        if r2[1]>=r1[0]:
            for w in uHs:
                if w==u:
                    v=gd(u); v=[isub(v[k],iscale(2,dYi[u][k])) for k in range(5)] if (MUT!='dY' or u==2) else v     # 2 g_u - H_u = d_u - 2 Y_u + a r_u
                    if u==2: v[0]=iadd(v[0],(A_,A_))
                    v[2]=isub(v[2],(2.0,2.0)); grs.append([iscale(1/A_,t) for t in v])
                else:
                    gh=gd(w)
                    if w==2: gh[0]=isub(gh[0],(A_,A_))
                    grs.append([iscale(1/A_,isub(iscale(2,gg[k]),gh[k])) for k in range(5)])
    grho=hullv(grs)
    ei=[iadd(iadd(Yi[u],TA),iscale((1+B0)/2,rho)) for u in range(3)]; ti=[imax([S,ci[u],ei[u]]) for u in range(3)]
    dei=[[iadd(dYi[u][k],iscale((1+B0)/2,grho[k])) for k in range(5)] for u in range(3)]
    for u in range(3): dei[u][2]=iadd(dei[u][2],one)
    dti=[]
    for u in range(3):
        act=active([S,ci[u],ei[u]])
        if MUT=='hull':
            mids=[0.5*(S[0]+S[1]),0.5*(ci[u][0]+ci[u][1]),0.5*(ei[u][0]+ei[u][1])]; act=[max(range(3),key=lambda k:mids[k])]
        dti.append(hullv([[eS,dci[u],dei[u]][k] for k in act]))
    # gradient of delta and of the constraints of the share
    us=[u for u in range(3) if d[u][0]<=out['delta'][1]]; ddelta=hullv([gd(u) for u in us])
    out.update(rho=rho,grho=grho,e=ei,t=ti,dt=dti,gd=gd,ddelta=ddelta,r1=r1,r2=r2)
    out['inside']=all(d[u][0]>si[u][1] for u in range(3)) and rho[1]<out['delta'][0]
    if rho[0]<=0: return out
    out['ok']=True; rad=ti+[rho]
    # circle q: free of the three discs
    pc=[pair_cover(3,j,cen,rad) for j in range(3)]
    Lq=ln_encl(comp([(th,ap) for th,am,ap in pc]),comp([(th,am) for th,am,ap in pc]),rho)
    # circle u: Psi- = sure cover by q minus the possible covers by the two others; Psi+ = possible cover by q minus the sure covers
    ps=[]
    for u in range(3):
        thq,amq,apq=pair_cover(u,3,cen,rad); oth=[pair_cover(u,j,cen,rad) for j in range(3) if j!=u]
        if MUT=='psi': Pm=comp([(thq+math.pi,math.pi-amq)]+[(th,am) for th,am,ap in oth]) if amq>0 else []
        else: Pm=comp([(thq+math.pi,math.pi-amq)]+[(th,ap) for th,am,ap in oth]) if amq>0 else []
        Pp=comp([(thq+math.pi,math.pi-apq)]+[(th,am) for th,am,ap in oth])
        ps.append(ln_encl(Pm,Pp,ti[u]))
    out['Lq']=Lq; out['ps']=ps
    dCz=[(cs,sn),(imul(S,iscale(-1,sn)),imul(S,cs))]; W=[]
    for j in range(5):
        t=imul(Lq[0],grho[j])
        if j==3: t=iadd(t,Lq[1])
        if j==4: t=iadd(t,Lq[2])
        for u in range(3): t=isub(t,imul(ps[u][0],dti[u][j]))
        if j in (0,1): t=isub(t,iadd(imul(ps[2][1],dCz[j][0]),imul(ps[2][2],dCz[j][1])))
        W.append(t)
    out['W']=W
    # the same for A = Vh (three discs s_u): Lemma 9A.2
    radA=si; lnA=[]
    for u in range(3):
        pcu=[pair_cover(u,j,cen[:3],radA) for j in range(3) if j!=u]
        lnA.append(ln_encl(comp([(th,ap) for th,am,ap in pcu]),comp([(th,am) for th,am,ap in pcu]),radA[u]))
    WA=[]
    for j in range(3):
        t=zero
        for u in range(3): t=iadd(t,imul(lnA[u][0],dsi[u][j]))
        if j in (0,1): t=iadd(t,iadd(imul(lnA[2][1],dCz[j][0]),imul(lnA[2][2],dCz[j][1])))
        WA.append(t)
    out['WA']=WA
    return out
def mv_numbers(W,h):
    lam=[0.5*(w[0]+w[1]) for w in W]; ww=[0.5*(w[1]-w[0]) for w in W]; n=len(W)
    e1=sum(ww[j]*h[j]/4 for j in range(n)); m2=sum(lam[j]**2*h[j]**2/12 for j in range(n))+sum(ww[j]**2*h[j]**2/48 for j in range(n))+e1*e1
    Dl=sum((abs(lam[j])+ww[j])*h[j]/2 for j in range(n)); return lam,ww,e1,m2,Dl
def M_v(v,c,h,wc,W):
    """Lemma 9A.3a: upper bound of the mean over the cell of sigma exp(-v omega-)"""
    lam,ww,e1,m2,Dl=mv_numbers(W,h); E=math.exp(-v*wc)
    return c[0]*E+v*E*(c[0]*e1-lam[0]*h[0]**2/12)+(c[0]+h[0]/2)*v*v*E*math.exp(min(700.0,v*Dl))*m2/2, Dl
def share_formula(t,a):
    """Lemma 9A.5: upper bound of P(t + sum a_j U_j > 0), U_j uniform on [-1, 1]; small a_j are moved into t"""
    mx=max(a+[1e-300]); big=[v for v in a if v>1e-3*mx]; t=t+sum(v for v in a if v<=1e-3*mx)
    if not big: return 1.0 if t>0 else 0.0
    n=len(big); s=-t; tot=0.0; A=sum(big)
    if s>=A: return 0.0
    if s<=-A: return 1.0
    for m in range(1<<n):
        v=s+A-2*sum(big[j] for j in range(n) if m>>j&1)
        if v>0: tot+=(-1)**bin(m).count('1')*v**n
    return min(1.0,max(0.0,1-tot/(math.factorial(n)*math.prod(2*v for v in big))))
def share(c,h,enc,rooms=2):
    """least of the shares of the constraints psi_u = d_u - s_u and psi_W = delta - rho (those that are not sure)"""
    p=point(c,rooms); best=1.0
    cons=[]
    for u in range(3):
        if enc['d'][u][0]>enc['s'][u][1]: continue
        G=[isub(enc['gd'](u)[k],enc['ds'][u][k]) for k in range(5)]; cons.append((p['d'][u]-p['su'][u],G))
    if not enc['rho'][1]<enc['delta'][0]:
        G=[isub(enc['ddelta'][k],enc['grho'][k]) for k in range(5)]; cons.append((p['delta']-p['rho'],G))
    for val,G in cons:
        mu=[0.5*(x[0]+x[1]) for x in G]; w=[0.5*(x[1]-x[0]) for x in G]
        best=min(best,share_formula(val+sum(w[j]*h[j]/2 for j in range(5)),[abs(mu[j])*h[j]/2 for j in range(5)]))
    return best
