# wholebox.py -- FLOATS ONLY. One whole box b of (sigma, phi, tau) by the rule of section 9A of PROOF.md (cells of 9A.5 with the
# share, Lemma 9A.5b, the sizes of 9A.1, Lemma 9A.1a with K parts, bound (iii) alone) against a direct integration over b.
#   python3 wholebox.py s0 s1 p0 p1 t0 t1 eta K nx nq
# eta: width of the squares of q; nx: points per variable of the direct integration (midpoints); nq: its grid of q per axis
import sys, math, json, time
import numpy as np
import geoord as G
s0,s1,p0,p1,t0,t1,eta=[float(v) for v in sys.argv[1:8]]; K=int(sys.argv[8]); nx=int(sys.argv[9]); nq=int(sys.argv[10])
assert s0>=1 and t0>=0 and p0>=math.acos(1/(2*s1)) and p1<=math.pi                      # a full box inside the domain (9A.1)
cb=[(s0+s1)/2,(p0+p1)/2,(t0+t1)/2]; hb=[s1-s0,p1-p0,t1-t0]; mb=hb[1]*hb[2]*(s1*s1-s0*s0)/2; volb=hb[0]*hb[1]*hb[2]
# --- the frame of q: squares that cover the three discs B(u, R_u+) for every point of b
encb=G.cell_encl(cb+[50.0,50.0],hb+[1e-9,1e-9]); Rp=encb['R']; cen=encb['cen']
xlo=min(cen[u][0][0]-Rp[u] for u in range(3)); xhi=max(cen[u][0][1]+Rp[u] for u in range(3)); ylo=min(cen[u][1][0]-Rp[u] for u in range(3)); yhi=max(cen[u][1][1]+Rp[u] for u in range(3))
nxq=math.ceil((xhi-xlo)/eta); nyq=math.ceil((yhi-ylo)/eta)
# --- Ah_b (9A.6), and the sizes (9A.1)
lamA,wA,e1A,m2A,DlA=G.mv_numbers(encb['WA'],hb) if encb['ok'] else (None,)*5
pc=G.point(cb+[50.0,50.0]); Ac=G.area_A(cb+[0,0],pc)
Abar=Ac+e1A+lamA[0]*hb[0]**2/(12*cb[0]) if encb['ok'] else None
Amax=G.area([(0,0,encb['s'][0][1]),(1,0,encb['s'][1][1]),(s1*math.cos(cb[1]),s1*math.sin(cb[1]),encb['s'][2][1]+s1*hb[1]/2)])   # the outer discs of Lemma 9A.5a (2)
if Abar is None or Abar>Amax: Abar=Amax
E0=G.area([(0,0,G.point(cb+[0,0],rooms=0)['R'][0]),(1,0,G.point(cb+[0,0],rooms=0)['R'][1]),(cb[0]*math.cos(cb[1]),cb[0]*math.sin(cb[1]),G.point(cb+[0,0],rooms=0)['R'][2])])
v0=1.0/Abar; js=[j for j in range(-80,80) if 0.03/E0<=v0*2**(j/4)<=25/Abar]; vs=np.array([v0*2**(j/4) for j in js])
# --- the loop over the cells (9A.5)
Sum=np.zeros(len(vs)); cnt=dict(cells=0,dropped=0,plain=0,with_enclosures=0,inside=0,ii_better=0); t_=time.time()
sp=s1; sm=s0
for ix in range(nxq):
    for iy in range(nyq):
        c=cb+[xlo+(ix+0.5)*eta,ylo+(iy+0.5)*eta]; h=hb+[eta,eta]; enc=G.cell_encl(c,h); cnt['cells']+=1
        d=enc['d']
        if any(d[u][1]<enc['s'][u][0] for u in range(3)) or all(d[u][0]>=enc['R'][u] for u in range(3)) or ('rho' in enc and enc['rho'][0]>=enc['delta'][1]): cnt['dropped']+=1; continue
        if 'rho' not in enc: Sum+=volb*eta*eta*sp; cnt['plain']+=1; continue                  # d_u- = 0: share 1, w_low = 0
        sh=G.share(c,h,enc)
        if not enc['ok']: Sum+=volb*eta*eta*sh*sp; cnt['plain']+=1; continue                    # rho- <= 0: (i) with w_low = 0
        cnt['with_enclosures']+=1; cnt['inside']+=bool(enc['inside'])
        wc=G.om(c); lam,ww,e1,m2,Dl=G.mv_numbers(enc['W'],h); wl=max(0.0,wc-Dl); wh=wc+Dl; E=np.exp(-vs*wc)
        b1=sh*sp*np.exp(-vs*wl)
        M=c[0]*E+vs*E*(c[0]*e1-lam[0]*h[0]**2/12)+sp*vs*vs*E*np.exp(np.minimum(700.0,vs*Dl))*m2/2
        b2=M-(1-sh)*sm*np.exp(-vs*wh); cnt['ii_better']+=int((b2<b1).sum()>len(vs)/2)
        Sum+=volb*eta*eta*np.minimum(b1,b2)
Qbar=Sum/mb; tcells=time.time()-t_
# --- Lemma 9A.1a
def lemmaV(x,K):
    x=np.minimum.accumulate(x); tot=0.0
    for j in range(len(vs)-1):
        e=np.linspace(vs[j],vs[j+1],K+1)
        for u,w in zip(e[:-1],e[1:]):
            m=(u+w)/2; cm=x[j]+(x[j+1]-x[j])*(m-vs[j])/(vs[j+1]-vs[j]); tot+=(w-u)*(u*w)**0.75*math.exp(-m*cm)
    return tot
I3=4*math.pi**2/3*mb*lemmaV(Abar+Qbar,K)
# --- direct integration: midpoints in b, grid in q, fine trapezoid rule in log v over a wide range
lv=np.linspace(math.log(vs[0])-6,math.log(vs[-1])+4,1500); vv=np.exp(lv); t_=time.time()
tot=0.0; totw=0.0; Qdir=np.zeros(len(vs)); Adir=0.0; totJ=0.0; win=0.0
for a in range(nx):
    for b_ in range(nx):
        for cc in range(nx):
            x=[s0+(a+0.5)*hb[0]/nx,p0+(b_+0.5)*hb[1]/nx,t0+(cc+0.5)*hb[2]/nx]; p=G.point(x+[50.0,50.0]); R=p['R']; C=p['C']
            X0=min(C[u][0]-R[u] for u in range(3)); X1=max(C[u][0]+R[u] for u in range(3)); Y0=min(C[u][1]-R[u] for u in range(3)); Y1=max(C[u][1]+R[u] for u in range(3))
            oms=[]; ca=(X1-X0)*(Y1-Y0)/nq**2
            for i in range(nq):
                for k in range(nq):
                    pt=x+[X0+(i+0.5)*(X1-X0)/nq,Y0+(k+0.5)*(Y1-Y0)/nq]; pp=G.point(pt)
                    if pp['inW']: oms.append(G.om(pt,pp))
            oms=np.array(oms); A=G.area_A(x+[0,0],p)
            Q=lambda v: np.array([np.exp(-vi*oms).sum()*ca for vi in np.atleast_1d(v)])
            f=vv**2.5*np.exp(-vv*(A+Q(vv))); Phi=4*math.pi**2/3*np.trapezoid(f,lv)
            fw=vs**2.5*np.exp(-vs*(A+Q(vs))); win+=x[0]*4*math.pi**2/3*np.trapezoid(fw,np.log(vs))
            tot+=x[0]*Phi; totw+=x[0]; Qdir+=x[0]*Q(vs); Adir+=x[0]*A
tdir=time.time()-t_; n3=nx**3
direct=tot/n3*volb; Qmean=Qdir/totw; Amean=Adir/totw
# the Jensen step of Lemma 9A.1 with the true means, on the window, and Lemma 9A.1a with the true means
JV_true=4*math.pi**2/3*mb*lemmaV(Amean+Qmean,K); Jtrap=4*math.pi**2/3*mb*np.trapezoid(vs**2.5*np.exp(-vs*(Amean+Qmean)),np.log(vs))
print(json.dumps(dict(box=[s0,s1,p0,p1,t0,t1],eta=eta,K=K,sizes=len(vs),v_first=float(vs[0]),v_last=float(vs[-1]),**cnt,seconds_cells=round(tcells,1),seconds_direct=round(tdir,1),
  Abar_plus=Abar,A_mean_sampled=Amean,A_max_outer_discs=Amax,
  least_Qbar_minus_sampled_mean=float((Qbar-Qmean).min()),Qbar_over_sampled_mean_min=float((Qbar/Qmean).min()),Qbar_over_sampled_mean_max=float((Qbar/Qmean).max()),
  Qbar_over_mean_at=[[float(vs[i]*Abar),float(Qbar[i]/Qmean[i])] for i in range(0,len(vs),6)],
  I3=I3,direct_integral=direct,I3_over_direct=I3/direct,direct_window_only=win/n3*volb,
  steps=dict(lemmaJ_on_true_means_trapezoid=Jtrap,lemmaJ_and_V_on_true_means=JV_true,with_cell_bounds=I3))))
