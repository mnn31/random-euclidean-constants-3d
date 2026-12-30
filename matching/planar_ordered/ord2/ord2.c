/* ord2.c: the ordered bound of SPEC_ORD.md (version 1, revision b; plane, a = 17/20, b0 = 1/2), written from that text and from
   SPEC_CUT.md alone. A second program: it shares nothing with the first one but the two texts.

   For a box b of (sigma, phi, tau) inside the domain the program gives
       I3(b) <= integral over b of sigma Phi^,          Phi^ = (4 pi^2/3) * integral over v of v^(3/2) exp(-v (A + Q2(v))) dv,
       I0(b) >= integral over b of sigma F0(|E0_tau|)   (the old term, without slack),
   and the statement is  G_ord >= (3/(2 pi)) * sum over disjoint boxes of max(0, I3 - I0)   (ordsum.py adds the lines).

   ORD2.md has the proof of every step that is this program's own. In short:
     variables p = (q_1, q_2, s, phi, tau) with s = sigma^2/2 (the measure sigma dsigma is ds: all means are plain means);
     omega-(p) = |B(q, rho) minus the three discs B(u, t_u)|, its gradient by Lemma D' of the SPEC with the arcs as jets;
     a cell (a box of p) gets an upper bound of the integral of exp(-v omega-) over its part in W, for a ladder of sizes v;
     the sums over the cells of b, divided by the volume of b, are upper bounds of the mean of Q2(v_j) (Lemma J), and
     Lemma V turns the table x_j = Abar + Qbar_j into a lower bound of the integral over v.

   modes (see main):  spec | fd | cells | expt | lemv | win | time   (tests),   run   (lines for ordsum.py) */
#include "../cert2/fat.h"
#include "../cert2/jet.h"
#include <time.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif
static I CA, C3740, C1740, C34, C13, C43, C2017, CHALF;
static void consts(void){ CA=idiv(ip(17.0),ip(20.0)); C3740=idiv(ip(37.0),ip(40.0)); C1740=idiv(ip(17.0),ip(40.0)); C34=idiv(ip(3.0),ip(4.0));
    C13=idiv(ip(1.0),ip(3.0)); C43=idiv(ip(4.0),ip(3.0)); C2017=idiv(ip(20.0),ip(17.0)); CHALF=ip(0.5); }

/* ---------- powers ---------- */
static inline double pw_lo(double t,int n){ double p=t; for(int i=1;i<n;i++) p=up_mul(p,t); return dn_div(1.0,up_mul(p,nextafter(sqrt(t),INFINITY))); }   /* t^(-(n+1/2)) from below */
static inline double pw_hi(double t,int n){ double p=t; for(int i=1;i<n;i++) p=dn_mul(p,t); return up_div(1.0,dn_mul(p,sqrt(t))); }                      /* from above */
static inline double F1_up(double t){ return pw_hi(dn_div(t,IPI.hi),3); }                    /* F1(t) = (t/pi)^(-7/2), t > 0 */
static inline double F1_lo(double t){ return pw_lo(up_div(t,IPI.lo),3); }
static inline double F1p_up(double t){ return up_div(up_mul(3.5,pw_hi(dn_div(t,IPI.hi),4)),IPI.lo); }                          /* |F1'(t)| */
static inline double F1pp_up(double t){ return up_div(up_mul(15.75,pw_hi(dn_div(t,IPI.hi),5)),dn_mul(IPI.lo,IPI.lo)); }      /* F1''(t) */
static inline double F1pp_lo(double t){ return dn_div(dn_mul(15.75,pw_lo(up_div(t,IPI.lo),5)),up_mul(IPI.hi,IPI.hi)); }
static inline double F0_lo(double t){ return pw_lo(up_div(t,IPI.lo),2); }                    /* F0(t) = (t/pi)^(-5/2) */
static inline double F0_up(double t){ return pw_hi(dn_div(t,IPI.hi),2); }
static inline double F0p_up(double t){ return up_div(up_mul(2.5,pw_hi(dn_div(t,IPI.hi),3)),IPI.lo); }                          /* |F0'(t)| */
static inline double F0p_lo(double t){ return dn_div(dn_mul(2.5,pw_lo(up_div(t,IPI.lo),3)),IPI.hi); }
static inline double F1p_lo(double t){ return dn_div(dn_mul(3.5,pw_lo(up_div(t,IPI.lo),4)),IPI.hi); }
static inline double F0pp_up(double t){ return up_div(up_mul(8.75,pw_hi(dn_div(t,IPI.hi),4)),dn_mul(IPI.lo,IPI.lo)); }
/* enclosure of s^(1/n), s > 0: guesses from the library, then checked by multiplication with directed rounding */
static I iroot(I s,int n){ double lo=pow(s.lo,1.0/n)*(1-1e-15), hi=pow(s.hi,1.0/n)*(1+1e-15);
    for(;;){ double p=lo; for(int i=1;i<n;i++) p=up_mul(p,lo); if(p<=s.lo) break; lo=nextafter(lo,0.0); }
    for(;;){ double p=hi; for(int i=1;i<n;i++) p=dn_mul(p,hi); if(p>=s.hi) break; hi=nextafter(hi,INFINITY); }
    I r={lo,hi}; return r; }
static inline I ipowm2n(I s,int n){ return idiv(ip(1.0),isqr(iroot(s,n))); }                  /* s^(-2/n) */

/* ---------- the geometry of section 1 as jets (variables: 0, 1 = q; 2 = sigma; 3 = phi; 4 = tau) ---------- */
/* smooth3: no kink of s_0, Yz, s_z in the cell; smooth: also none of g, H, rho (the branches of every min and max are decided).
   Then the radii and centres are smooth on the cell, and dYz (the slope of Yz), s0br (0: s_0 = sigma, 1: s_0 = 1 + 2 tau) and
   drho[k] (the partial derivatives of rho, as jets) are set. */
typedef struct { J x,y,sg,ph,tau,cs,sn,zx,zy,Yz,s0,sz,R0,Rz,d[3],su[3],Ru[3],g,H,delta,rho; int smooth3, smooth, s0br; I dYz; J drho[NV]; } Geo;
/* -1: a <= b on the whole cell, +1: a >= b on the whole cell, 0: not decided */
static inline int jcmp(J a,J b){ if(a.r.hi<=b.r.lo) return -1; if(a.r.lo>=b.r.hi) return 1;
    if(a.ok&&b.ok){ J d=jsub(a,b); if(d.r.hi<=0) return -1; if(d.r.lo>=0) return 1; } return 0; }
static void geo_build(Geo* G,const double* lo,const double* hi,int withq){
    for(int k=0;k<NV;k++) HH[k]=0;
    G->sg=jvar(2,lo[2],hi[2]); G->ph=jvar(3,lo[3],hi[3]); G->tau=jvar(4,lo[4],hi[4]);
    jcossin(G->ph,&G->cs,&G->sn); G->zx=jmul(G->sg,G->cs); G->zy=jmul(G->sg,G->sn);
    J ya=jaddc(jmulc(G->sg,C3740),ineg(C1740)), yb=jmulc(G->sg,C34);
    G->Yz=jmin(ya,yb);
    J c0=jaddc(jmulc(G->tau,ip(2.0)),ip(1.0)), cz=jmulc(jadd(G->Yz,G->tau),ip(2.0));
    G->s0=jmax(G->sg,c0); G->sz=jmax(G->sg,cz);
    G->R0=jmax(G->s0,jmin(jmulc(c0,ip(2.0)),jmulc(jaddc(jmulc(c0,ip(20.0)),ip(-17.0)),C13)));
    G->Rz=jmax(G->sz,jmin(jmulc(cz,ip(2.0)),jmulc(jsub(jmulc(cz,ip(20.0)),jmulc(G->sg,ip(17.0))),C13)));
    G->su[0]=G->su[1]=G->s0; G->su[2]=G->sz; G->Ru[0]=G->Ru[1]=G->R0; G->Ru[2]=G->Rz;
    { int a=jcmp(ya,yb), b=jcmp(G->sg,c0), c=jcmp(G->sg,cz); G->smooth3= a!=0 && b!=0 && c<0; G->dYz= a<0? C3740 : C34; G->s0br= b>0? 0:1; G->smooth=0; }
    if(!withq) return;
    G->x=jvar(0,lo[0],hi[0]); G->y=jvar(1,lo[1],hi[1]);
    J y2=jsqr(G->y), x1=jaddc(G->x,ip(-1.0)), xz=jsub(G->x,G->zx), yz=jsub(G->y,G->zy);
    G->d[0]=jsqrt(jadd(jsqr(G->x),y2)); G->d[1]=jsqrt(jadd(jsqr(x1),y2));
    G->d[2]=jsqrt(jadd(jsqr(xz),jsqr(yz)));
    J gu[3], Hu[3]; gu[0]=jaddc(G->d[0],ip(-0.5)); gu[1]=jaddc(G->d[1],ip(-0.5)); gu[2]=jsub(G->d[2],G->Yz);
    Hu[0]=jaddc(G->d[0],ineg(CA)); Hu[1]=jaddc(G->d[1],ineg(CA)); Hu[2]=jsub(G->d[2],jmulc(G->sg,CA));
    G->g=jmin(jmin(gu[0],gu[1]),gu[2]);
    G->H=jmin(jmin(Hu[0],Hu[1]),Hu[2]);
    G->delta=jmin(jmin(G->d[0],G->d[1]),G->d[2]);
    J gt=jsub(G->g,G->tau), r1=jmulc(gt,C43), r2=jmulc(jsub(jmulc(gt,ip(2.0)),G->H),C2017);
    G->rho=jmax(r1,r2);
    /* the derivatives of rho as jets, if every branch is decided */
    if(!G->smooth3 || iv_fail) return;
    int ug=-1, vH=-1;
    for(int u=0;u<3;u++){ int a=(u+1)%3, b=(u+2)%3; if(jcmp(gu[u],gu[a])<0 && jcmp(gu[u],gu[b])<0) ug=u; if(jcmp(Hu[u],Hu[a])<0 && jcmp(Hu[u],Hu[b])<0) vH=u; }
    int br=jcmp(r1,r2); if(ug<0 || vH<0 || br==0) return;
    if(!(G->d[0].r.lo>0 && G->d[1].r.lo>0 && G->d[2].r.lo>0)) return;
    J dd[3][NV]; J zero=jconst(ip(0.0));
    for(int u=0;u<3;u++) for(int k=0;k<NV;k++) dd[u][k]=zero;
    dd[0][0]=jdiv(G->x,G->d[0]); dd[0][1]=jdiv(G->y,G->d[0]); dd[1][0]=jdiv(x1,G->d[1]); dd[1][1]=jdiv(G->y,G->d[1]);
    dd[2][0]=jdiv(xz,G->d[2]); dd[2][1]=jdiv(yz,G->d[2]);
    dd[2][2]=jsub(zero,jadd(jmul(dd[2][0],G->cs),jmul(dd[2][1],G->sn)));           /* d|q - z|/dsigma = -e . (cos phi, sin phi) */
    dd[2][3]=jsub(jmul(dd[2][0],G->zy),jmul(dd[2][1],G->zx));                       /* d|q - z|/dphi = -e . (-z_y, z_x) */
    if(iv_fail){ iv_fail=0; return; }
    J dg[NV], dH[NV];
    for(int k=0;k<NV;k++){ dg[k]=dd[ug][k]; dH[k]=dd[vH][k]; }
    if(ug==2) dg[2]=jaddc(dg[2],ineg(G->dYz)); if(vH==2) dH[2]=jaddc(dH[2],ineg(CA));
    dg[4]=jaddc(dg[4],ip(-1.0));                                                    /* g - tau */
    for(int k=0;k<NV;k++) G->drho[k]= br>0? jmulc(dg[k],C43) : jmulc(jsub(jmulc(dg[k],ip(2.0)),dH[k]),C2017);
    for(int k=0;k<NV;k++){ if(isect(G->drho[k].r,G->rho.g[k]).lo>isect(G->drho[k].r,G->rho.g[k]).hi) return; }
    G->smooth=1; }

/* ---------- union of n <= 4 discs given by jets: value at the centre and gradient over the cell ---------- */
typedef struct { J X[4],Y[4],r[4]; int n; } Cfg;
static void cfg_of(const Geo* G,Cfg* C,int withq){ J z=jconst(ip(0.0)), o=jconst(ip(1.0));
    C->X[0]=z; C->Y[0]=z; C->r[0]=G->s0; C->X[1]=o; C->Y[1]=z; C->r[1]=G->s0; C->X[2]=G->zx; C->Y[2]=G->zy; C->r[2]=G->sz; C->n=3;
    if(withq){ C->X[3]=G->x; C->Y[3]=G->y; C->r[3]=G->rho; C->n=4; } }
static inline double halfdiag(I a,double ma,I b,double mb){ double ex=fmax(up_add(a.hi,-ma),up_add(ma,-a.lo)), ey=fmax(up_add(b.hi,-mb),up_add(mb,-b.lo));
    return nextafter(sqrt(up_add(up_mul(ex,ex),up_mul(ey,ey))),INFINITY); }
/* integrals of 1, cos, sin over the union of the pieces (all inside [-pi, pi]) */
static void sweep3(APiece* P,int n,I* c1,I* cc,I* cs){
    for(int a=1;a<n;a++){ APiece t=P[a]; int b=a; while(b>0 && P[b-1].l.a.lo>t.l.a.lo){ P[b]=P[b-1]; b--; } P[b]=t; }
    I s1=ip(0.0), sc=ip(0.0), ss=ip(0.0); double eps=0; AEnd cur; int have=0;
    for(int a=0;a<n;a++){ eps=up_add(eps,up_add(P[a].l.a.hi,-P[a].l.a.lo));
        AEnd L= have? aend_max(P[a].l,cur) : P[a].l; I W=isub(P[a].u.a,L.a);
        if(W.hi>0){ I t1=W, tc=isub(P[a].u.sn,L.sn), ts=isub(L.cs,P[a].u.cs);
            if(W.lo<0){ t1=ihull(t1,ip(0.0)); tc=ihull(tc,ip(0.0)); ts=ihull(ts,ip(0.0)); }
            s1=iadd(s1,t1); sc=iadd(sc,tc); ss=iadd(ss,ts); }
        cur= have? aend_max(cur,P[a].u) : P[a].u; have=1; }
    s1.lo=dn_add(s1.lo,-eps); s1.hi=up_add(s1.hi,eps); sc.lo=dn_add(sc.lo,-eps); sc.hi=up_add(sc.hi,eps); ss.lo=dn_add(ss.lo,-eps); ss.hi=up_add(ss.hi,eps);
    *c1=s1; *cc=sc; *cs=ss; }
static _Thread_local long why[8]={0};              /* test output only: why the jets of the free arcs were not formed */
/* sin and cos of the angle a + dev(p); esn, ecs enclose the sine and cosine of the fixed angle a */
static inline void jsincos_end(const J* dv,I esn,I ecs,J* sn,J* cs){ double mc=imag(dv->c), mr=imag(dv->r);
    I cr={dn_add(ecs.lo,-mr),up_add(ecs.hi,mr)}, sr={dn_add(esn.lo,-mr),up_add(esn.hi,mr)};
    if(cr.lo<-1) cr.lo=-1; if(cr.hi>1) cr.hi=1; if(sr.lo<-1) sr.lo=-1; if(sr.hi>1) sr.hi=1;
    sn->ok=cs->ok=dv->ok; sn->c.lo=dn_add(esn.lo,-mc); sn->c.hi=up_add(esn.hi,mc); cs->c.lo=dn_add(ecs.lo,-mc); cs->c.hi=up_add(ecs.hi,mc);
    for(int k=0;k<NV;k++){ if(iszero(dv->g[k])){ sn->g[k]=cs->g[k]=dv->g[k]; } else { sn->g[k]=imul(cr,dv->g[k]); cs->g[k]=ineg(imul(sr,dv->g[k])); } }
    jfin(sn,sr); jfin(cs,cr); }
/* an end of an arc: T its position counted from the base end (in [0, 2 pi]), S and C the sine and cosine of its angle */
typedef struct { J T, S, C; } EJ;
static inline J jhull(J a,J b){ J o; o.ok=a.ok&&b.ok; o.c=ihullz(a.c,b.c); for(int k=0;k<NV;k++) o.g[k]=ihullz(a.g[k],b.g[k]); o.r=ihullz(a.r,b.r); return o; }
/* the later (max) or the earlier (min) of two ends; where the order is not decided on the cell: the hull (the function is one of
   the two at every point, continuous, and its gradient set lies in the hull of the two gradients) */
static inline EJ ej_max(EJ a,EJ b){ int c=jcmp(a.T,b.T); if(c>0) return a; if(c<0) return b; EJ o; o.T=jmax(a.T,b.T); o.S=jhull(a.S,b.S); o.C=jhull(a.C,b.C); return o; }
static inline EJ ej_min(EJ a,EJ b){ int c=jcmp(a.T,b.T); if(c<0) return a; if(c>0) return b; EJ o; o.T=jmin(a.T,b.T); o.S=jhull(a.S,b.S); o.C=jhull(a.C,b.C); return o; }
/* add sign * (length, integral of cos, integral of sin) of the interval [lo, up] if up > lo, nothing if not; hull if not decided */
static inline void add_piece(const EJ* lo,const EJ* up,int sign,J* th,J* cc,J* ss,int* hull){ J len=jsub(up->T,lo->T); if(len.r.hi<=0) return;
    J s=jsub(up->S,lo->S), c=jsub(lo->C,up->C);
    if(!(len.r.lo>=0)){ J z=jconst(ip(0.0)); if(len.c.lo<0) len.c.lo=0; if(len.c.hi<0) len.c.hi=0; len.r.lo=0;
        for(int k=0;k<NV;k++) len.g[k]=ihullz(len.g[k],z.c); s=jhull(s,z); c=jhull(c,z); *hull=1; }
    if(sign>0){ *th=jadd(*th,len); *cc=jadd(*cc,s); *ss=jadd(*ss,c); } else { *th=jsub(*th,len); *cc=jsub(*cc,s); *ss=jsub(*ss,c); } }
/* The free part Phi of one circle, when m <= 3 other discs cut proper arcs out of it on the whole cell (0 < beta < pi).
   The end e of arc j at the point p of the cell has the angle a_e + dev_e(p): a_e a fixed angle (ang[e] encloses it, esn[e], ecs[e]
   its sine and cosine), dev_e a jet. Ends 2j (lower, psi_j - beta_j) and 2j+1 (upper, psi_j + beta_j).
   A base end e0 is looked for such that, counted from it, every other end stays inside (0, 2 pi) on the whole cell. Then no end
   crosses the base, so for every arc it is fixed on the cell whether it contains the base point ("passes the base": its upper
   end comes before its lower end; the arc of the base end itself counts as passing, with the missing end at 0 or 2 pi).
   On the line [0, 2 pi] the covered set is the union of at most three intervals with moving ends:
       Z0 = [0, max of the upper ends of the arcs that pass the base],   Z1 = [min of their lower ends, 2 pi],
   (positions are kept as base + position, so 0 stands for the base end and 2 pi for the base end after one turn)
       [lower end, upper end] for each arc that does not pass the base.
   Intervals that overlap on the whole cell are first joined (their union is the interval from the earlier lower end to the
   later upper end). The measure of the union of the rest, and the integrals of cos and sin over it, follow by inclusion and
   exclusion, the intersections being [max of the lower ends, min of the upper ends] (empty if the max is not below the min).
   Returns 1 and the jets of |Phi|, int_Phi cos, int_Phi sin; 0 if no base is found. *hull is set if some order was not decided. */
static int circle_gen(int m,const J* dev,const I* ang,const I* esn,const I* ecs,J* th,J* cc,J* ss,int* hull){
    I tp=itwopi(); J zero=jconst(ip(0.0)); if(m==0){ *th=jconst(tp); *cc=zero; *ss=zero; return 1; }
    int n=2*m;
    for(int e0=0;e0<n;e0++){ int b=e0>>1; EJ E[6]; I posn[6]; int okb=1;
        for(int e=0;e<n && okb;e++){ if(e==e0) continue; I p=isub(ang[e],ang[e0]); double k=floor(imid(p)/6.283185307179586);
            if(k>0) p=isub(p,iscale(tp,k)); else if(k<0) p=iadd(p,iscale(tp,-k));
            if(!(p.lo>0 && p.hi<tp.lo)){ okb=0; break; }
            J T=jaddc(jsub(dev[e],dev[e0]),p); if(!(T.ok && T.r.lo>0 && T.r.hi<tp.lo)){ okb=0; break; }
            E[e].T=jaddc(dev[e],p); posn[e]=p; }            /* kept without the base, so that the base cancels in differences of two ends */
        if(!okb) continue;
        int wrap[3]={0,0,0};
        for(int j=0;j<m && okb;j++){ if(j==b) continue; double D=imid(posn[2*j+1])-imid(posn[2*j]); if(fabs(D)<1e-9){ okb=0; break; } wrap[j]= D<0; }
        if(!okb) continue;
        for(int e=0;e<n;e++) jsincos_end(&dev[e],esn[e],ecs[e],&E[e].S,&E[e].C);
        EJ at0=E[e0], at2pi=E[e0]; at0.T=dev[e0]; at2pi.T=jaddc(dev[e0],tp);        /* the two ends of the line: the base, and the base after one turn */
        EJ Klo[4], Kup[4]; int nK=0, have0=0, have1=0; EJ M0=at0, m1=at2pi;
        if(e0&1){ m1=E[2*b]; have1=1; }                               /* the base is the upper end of b: b covers [its lower end, 2 pi] */
        else { M0=E[2*b+1]; have0=1; }                                /* the base is the lower end of b: b covers [0, its upper end] */
        for(int j=0;j<m;j++){ if(j==b || !wrap[j]) continue;
            M0= have0? ej_max(M0,E[2*j+1]) : E[2*j+1]; have0=1; m1= have1? ej_min(m1,E[2*j]) : E[2*j]; have1=1; }
        if(have0){ Klo[nK]=at0; Kup[nK]=M0; nK++; }
        if(have1){ Klo[nK]=m1; Kup[nK]=at2pi; nK++; }
        for(int j=0;j<m;j++){ if(j==b || wrap[j]) continue; Klo[nK]=E[2*j]; Kup[nK]=E[2*j+1]; nK++; }
        /* two intervals that overlap on the whole cell are one interval [earlier lower end, later upper end] */
        for(int again=1;again;){ again=0;
            for(int a=0;a<nK && !again;a++) for(int c=a+1;c<nK && !again;c++){ EJ l=ej_max(Klo[a],Klo[c]), u=ej_min(Kup[a],Kup[c]); J len=jsub(u.T,l.T);
                if(len.ok && len.r.lo>=0){ Klo[a]=ej_min(Klo[a],Klo[c]); Kup[a]=ej_max(Kup[a],Kup[c]); for(int t=c;t+1<nK;t++){ Klo[t]=Klo[t+1]; Kup[t]=Kup[t+1]; } nK--; again=1; } } }
        J T=zero, Cc=zero, Ss=zero;                                   /* inclusion and exclusion over the nK <= 4 intervals */
        for(int mask=1;mask<(1<<nK);mask++){ EJ l=at0, u=at2pi; int first=1, cnt=0;
            for(int a=0;a<nK;a++) if(mask>>a&1){ cnt++; if(first){ l=Klo[a]; u=Kup[a]; first=0; } else { l=ej_max(l,Klo[a]); u=ej_min(u,Kup[a]); } }
            add_piece(&l,&u,(cnt&1)? 1:-1,&T,&Cc,&Ss,hull); }
        J F=jsub(jconst(tp),T); if(F.r.lo<0) F.r.lo=0; if(F.r.hi>tp.hi) F.r.hi=tp.hi; if(F.c.lo<0) F.c.lo=0; if(F.c.hi>tp.hi) F.c.hi=tp.hi;
        *th=F; *cc=jsub(zero,Cc); *ss=jsub(zero,Ss); return 1; }
    return 0; }
/* the angle of the vector (dot, cross) for dot > 0 on the cell, by |atan t| <= |t| (the jet is used for small angles) */
static inline J jang2(J cross,J dot){ J o; o.ok=cross.ok&&dot.ok;
    if(!(dot.r.lo>0)){ iv_fail=1; o=jconst(ip(0.0)); o.ok=0; o.r.lo=-4; o.r.hi=4; return o; }
    I tc=idiv(cross.c,dot.c), tr=idiv(cross.r,dot.r); o.c.lo=fmin(tc.lo,0.0); o.c.hi=fmax(tc.hi,0.0); I nat={fmin(tr.lo,0.0),fmax(tr.hi,0.0)};
    if(nat.lo<-1.5707963267948968) nat.lo=-1.5707963267948968; if(nat.hi>1.5707963267948968) nat.hi=1.5707963267948968;
    I den=iadd(isqr(dot.r),isqr(cross.r));
    for(int k=0;k<NV;k++){ I t=ip(0.0); if(!iszero(cross.g[k])) t=imul(dot.r,cross.g[k]); if(!iszero(dot.g[k])) t=isub(t,imul(cross.r,dot.g[k])); o.g[k]= iszero(t)? t : idiv(t,den); }
    jfin(&o,nat); return o; }
/* Lemma D of the SPEC with jets: L_i = r_i |Phi_i|, N_i = r_i int_Phi_i (cos, sin) for every circle, and v at the centre
   (v = (1/2) sum_i (r_i L_i + C_i . N_i)). The fixed angles are those of the machine points N (the middles of the centre
   values): psi_ij(p) = t_ij + an_ij(p), t_ij the angle of N_j - N_i, an the angle of C_j(p) - C_i(p) against that direction;
   beta_ij(p) = arccos(kappa_ij(p)), fixed angle arccos(k_ref) with k_ref the middle of kappa at the centre.
   Returns 1 if every circle could be done (each other disc cuts a proper arc on the whole cell, or none, or holds the circle),
   0 if not (a cut may appear or vanish in the cell, or no base end): then the caller uses the plain bound. */
typedef struct { J L[4], Nx[4], Ny[4]; I vc; int have, hull, okc[4], hullc[4], rngc[4]; } UJ;
/* okc[i]: the jets of circle i are there (hullc[i]: with some order of ends not decided); have: of all circles;
   rngc[i]: only the ranges L[i].r, Nx[i].r, Ny[i].r hold (a cut may vanish in the cell) */
/* two jets of the same function: the intersection of the enclosures */
static inline J jisect(J a,J b){ if(!b.ok) return a; if(!a.ok) return b; J o; o.ok=1; o.c=isect(a.c,b.c); o.r=isect(a.r,b.r); for(int k=0;k<NV;k++) o.g[k]=isect(a.g[k],b.g[k]); return o; }
/* optional: jets of the differences r_i - r_j of the radii, found without the common part of the two radii */
typedef struct { J d[4][4]; int ok[4][4]; } DR;
static _Thread_local const DR* DRJ=0;
static int arcs_jets(const Cfg* C,int mode,UJ* U){ int n=C->n; iv_fail=0; U->hull=0; double mx[4], my[4]; for(int i=0;i<4;i++) U->okc[i]=U->hullc[i]=U->rngc[i]=0;
    for(int i=0;i<n;i++){ if(!(C->X[i].ok && C->Y[i].ok && C->r[i].ok) || !(C->r[i].r.lo>0)) return 0; mx[i]=imid(C->X[i].c); my[i]=imid(C->Y[i].c); }
    J D2[4][4], Dd[4][4], An[4][4]; I TH[4][4], UX[4][4], UY[4][4];
    for(int i=0;i<n;i++) for(int j=i+1;j<n;j++){ J dx=jsub(C->X[j],C->X[i]), dy=jsub(C->Y[j],C->Y[i]);
        D2[i][j]=jadd(jsqr(dx),jsqr(dy)); Dd[i][j]=jsqrt(D2[i][j]);
        I nx=isub(ip(mx[j]),ip(mx[i])), ny=isub(ip(my[j]),ip(my[i])); I nd=isqrt(iadd(isqr(nx),isqr(ny))); if(!(nd.lo>0)){ iv_fail=0; return 0; }
        An[i][j]=jang2(jsub(jmulc(dy,nx),jmulc(dx,ny)),jadd(jmulc(dx,nx),jmulc(dy,ny)));
        I th=fatan2(ny,nx); if(iv_fail){ iv_fail=0; return 0; }
        TH[i][j]=th; UX[i][j]=idiv(nx,nd); UY[i][j]=idiv(ny,nd); TH[j][i]=iadd(th,IPI); UX[j][i]=ineg(UX[i][j]); UY[j][i]=ineg(UY[i][j]);
        D2[j][i]=D2[i][j]; Dd[j][i]=Dd[i][j]; An[j][i]=An[i][j]; }
    I one=ip(1.0), zero=ip(0.0);
    int all=1;
    for(int i=0;i<n;i++){ J ri2=jsqr(C->r[i]); J dev[6]; I ang[6], esn[6], ecs[6]; int m=0, dead=0, bad=0; double van=0; double cap=INFINITY;
        for(int j=0;j<n;j++){ if(j==i) continue;
            J kap=jdiv(jadd(D2[i][j],jsub(ri2,jsqr(C->r[j]))),jmulc(jmul(Dd[i][j],C->r[i]),ip(2.0)));
            if(DRJ && DRJ->ok[i][j]){ /* with Delta = r_i - r_j given as a jet of its own: kappa = Delta/D + (D^2 - Delta^2)/(2 D r_i) */
                J De=DRJ->d[i][j]; J k2=jadd(jdiv(De,Dd[i][j]),jdiv(jsub(D2[i][j],jsqr(De)),jmulc(jmul(Dd[i][j],C->r[i]),ip(2.0)))); kap=jisect(kap,k2); }
            if(iv_fail){ iv_fail=0; bad=1; break; }
            int ins= mode==1 && i<3 && j==3;                           /* the set is the part of the circle INSIDE disc j (and outside the others) */
            if(!ins){ if(kap.r.lo>=1) continue;                        /* no point of the circle in that disc, on the whole cell */
                      if(kap.r.hi<=-1){ dead=1; break; } }             /* the circle lies in that disc, on the whole cell */
            else    { if(kap.r.lo>=1){ dead=1; break; }                /* no point of the circle in disc q: the set is empty */
                      if(kap.r.hi<=-1) continue; }                     /* the circle lies in disc q: no limit from q */
            if(!(kap.ok && An[i][j].ok)){ why[0]++; bad=1; break; } if(!(kap.r.lo>-1 && kap.r.hi<1)){
                /* The arc of disc j on the circle has the half angle arccos(kappa). It may vanish in the cell (kappa reaches 1), or
                   fill the circle (kappa reaches -1). A cover that may vanish is left out and paid for below (van); if the set lies
                   inside an arc that may vanish, the set is short (cap). */
                if(kap.r.lo>0.5){ I bm=dacos(ip(kap.r.lo)); double l2=up_mul(2.0,bm.hi); why[1]++;
                    if(!ins){ van=up_add(van,l2); } else { if(l2<cap) cap=l2; } continue; }
                if(kap.r.hi<-0.5){ I bm=dacos(ip(-kap.r.hi)); double l2=up_mul(2.0,bm.hi); why[1]++;
                    if(ins){ van=up_add(van,l2); } else { if(l2<cap) cap=l2; } continue; }
                why[2]++; bad=1; break; }
            I sr=isqrt(imul(isub(one,kap.r),iadd(one,kap.r))); double kref=imid(kap.c); if(!(sr.lo>0 && kref>-1 && kref<1)){ why[3]++; bad=1; break; }
            I B=dacos_pt(kref); J be; be.ok=1;                         /* beta at the centre: |arccos'| <= 1/sr.lo on the cell */
            double wc=up_div(fmax(up_add(kap.c.hi,-kref),up_add(kref,-kap.c.lo)),sr.lo); be.c.lo=dn_add(B.lo,-wc); be.c.hi=up_add(B.hi,wc);
            for(int k=0;k<NV;k++) be.g[k]= iszero(kap.g[k])? kap.g[k] : ineg(idiv(kap.g[k],sr));
            be.r=jcent(&be); if(be.r.lo<0) be.r.lo=0; if(be.r.hi>IPI.hi) be.r.hi=IPI.hi;
            J bd=jaddc(be,ineg(B));                                    /* beta(p) - arccos(k_ref) */
            I cb=ip(kref), sb=isqrt(imul(isub(one,cb),iadd(one,cb))); I ux=UX[i][j], uy=UY[i][j]; I a=imul(ux,cb), b=imul(uy,sb), p=imul(uy,cb), q=imul(ux,sb);
            int e0= ins? 2*m+1 : 2*m, e1= ins? 2*m : 2*m+1;            /* ins: the cover is the rest of the circle, from psi + beta on to psi - beta */
            dev[e0]=jsub(An[i][j],bd); dev[e1]=jadd(An[i][j],bd);
            ang[e0]=isub(TH[i][j],B); ecs[e0]=iadd(a,b); esn[e0]=isub(p,q); ang[e1]=iadd(TH[i][j],B); ecs[e1]=isub(a,b); esn[e1]=iadd(p,q);
            m++; }
        if(dead){ U->L[i]=U->Nx[i]=U->Ny[i]=jconst(zero); U->okc[i]=1; continue; }
        if(cap<INFINITY){ /* the set lies in an arc of length <= cap at every point of the cell: ranges only */
            double rc=up_mul(C->r[i].r.hi,cap); J t=jconst(ip(0.0)); t.ok=0; t.r.lo=0; t.r.hi=rc; t.c=t.r; U->L[i]=t; t.r.lo=-rc; t.c=t.r; U->Nx[i]=U->Ny[i]=t;
            U->rngc[i]=1; all=0; continue; }
        if(bad){ all=0; continue; }
        J th,cc,ss; int hl=0; if(!circle_gen(m,dev,ang,esn,ecs,&th,&cc,&ss,&hl) || iv_fail){ iv_fail=0; why[4]++; all=0; continue; }
        if(hl){ U->hull=1; U->hullc[i]=1; }
        if(van>0){ /* Phi = Phi' minus the left out arcs (Phi' the free part without them), of total length <= van at every point:
                      |Phi| in [|Phi'| - van, |Phi'|], and the integrals of cos and sin change by at most van. No derivatives. */
            if(!(th.ok && cc.ok && ss.ok) || iv_fail){ iv_fail=0; all=0; continue; }
            th.ok=cc.ok=ss.ok=0; th.r.lo=fmax(0.0,dn_add(th.r.lo,-van)); th.c.lo=fmax(0.0,dn_add(th.c.lo,-van));
            cc.r.lo=dn_add(cc.r.lo,-van); cc.r.hi=up_add(cc.r.hi,van); cc.c=cc.r; ss.r.lo=dn_add(ss.r.lo,-van); ss.r.hi=up_add(ss.r.hi,van); ss.c=ss.r;
            U->L[i]=jmul(C->r[i],th); U->Nx[i]=jmul(C->r[i],cc); U->Ny[i]=jmul(C->r[i],ss); if(iv_fail){ iv_fail=0; all=0; continue; }
            U->rngc[i]=1; all=0; continue; }
        U->L[i]=jmul(C->r[i],th); U->Nx[i]=jmul(C->r[i],cc); U->Ny[i]=jmul(C->r[i],ss);
        if(iv_fail || !(U->L[i].ok && U->Nx[i].ok && U->Ny[i].ok)){ iv_fail=0; why[5]++; all=0; continue; }
        U->okc[i]=1; }
    if(!all) return 0;
    I v=zero; for(int i=0;i<n;i++){ I t=iadd(imul(C->r[i].c,U->L[i].c),iadd(imul(C->X[i].c,U->Nx[i].c),imul(C->Y[i].c,U->Ny[i].c)));
        v= (mode==1 && i<3)? isub(v,t) : iadd(v,t); }
    U->vc=iscale(v,0.5); return 1; }
static int union_jets(const Cfg* C,UJ* U){ return arcs_jets(C,0,U); }
static _Thread_local I dbg_L[4], dbg_Nx[4], dbg_Ny[4]; static _Thread_local int dbg_st[4];
static int use_struct=1;                 /* 0: the plain bound for every circle (for comparisons) */
static _Thread_local long n_struct=0, n_lip=0;
/* The plain bound of the free parts: the free part of the machine discs at the centre, and for every other set of ends e'
   |int over Phi(e) - int over Phi(e')| <= sum of |e_k - e'_k| (for 1, cos, sin). Fills enclosures of L_i, N_i over the cell and
   v at the centre; returns 1 if no bounded enclosure. */
static int union_plain(const Cfg* C,const int* skip,int needv,I* Lr,I* Nx,I* Ny,I* vc){ int n=C->n; Disc N[4]; Fat F[4]; iv_fail=0;
    for(int i=0;i<n;i++){ if(!(C->X[i].ok && C->Y[i].ok && C->r[i].ok) || !(C->r[i].r.lo>0)) return 1;
        N[i].x=imid(C->X[i].c); N[i].y=imid(C->Y[i].c); N[i].r=imid(C->r[i].c); if(!(N[i].r>0)) return 1;
        F[i].x=N[i].x; F[i].y=N[i].y; F[i].rlo=C->r[i].c.lo; F[i].rhi=C->r[i].c.hi; F[i].e=halfdiag(C->X[i].c,N[i].x,C->Y[i].c,N[i].y); }
    J D2[4][4], Dd[4][4], An[4][4];
    for(int i=0;i<n;i++) for(int j=i+1;j<n;j++){ J dx=jsub(C->X[j],C->X[i]), dy=jsub(C->Y[j],C->Y[i]);
        D2[i][j]=jadd(jsqr(dx),jsqr(dy)); Dd[i][j]=jsqrt(D2[i][j]);
        I nx=isub(ip(N[j].x),ip(N[i].x)), ny=isub(ip(N[j].y),ip(N[i].y));           /* the direction of the nominal pair */
        An[i][j]=jang(jsub(jmulc(dy,nx),jmulc(dx,ny)),jadd(jmulc(dx,nx),jmulc(dy,ny)));
        D2[j][i]=D2[i][j]; Dd[j][i]=Dd[i][j]; An[j][i]=An[i][j]; }
    if(iv_fail){ iv_fail=0; return 1; }
    I tp=itwopi();
    for(int i=0;i<n;i++){ if(skip[i]) continue; J ri2=jsqr(C->r[i]); J kap[3]; AEnd lo[3], up[3]; int st[3], jj[3], nj=0, dead=0, sure_dead=0;
        for(int j=0;j<n;j++){ if(j==i) continue;
            kap[nj]=jdiv(jadd(D2[i][j],jsub(ri2,jsqr(C->r[j]))),jmulc(jmul(Dd[i][j],C->r[i]),ip(2.0)));
            st[nj]=arc_ends(&N[i],&N[j],&lo[nj],&up[nj]); if(st[nj]==2) dead=1; if(kap[nj].r.hi<=-1) sure_dead=1; jj[nj]=j; nj++; }
        if(iv_fail){ iv_fail=0; return 1; }
        if(sure_dead){ Lr[i]=Nx[i]=Ny[i]=ip(0.0); continue; }                             /* the circle lies in another disc on the whole cell */
        double D=0; APiece P[12]; int np=0;
        for(int t=0;t<nj;t++){ J b=jacosc(kap[t]); const J* an=&An[i][jj[t]];
            I PH= st[t]==1? iscale(isub(up[t].a,lo[t].a),0.5) : (st[t]==2? IPI : ip(0.0));
            I e1,e2; if(b.ok && an->ok){ e1=jsub(*an,b).r; e2=jadd(*an,b).r; } else { e1=isub(an->r,b.r); e2=iadd(an->r,b.r); }
            D=up_add(D,up_add(imag(iadd(e1,PH)),imag(isub(e2,PH))));
            if(st[t]==1) np+=cut_pieces(lo[t],up[t],-1,1,P+np); }
        I t1=tp, tc=ip(0.0), ts=ip(0.0);
        if(!dead && np>0) sweep3(P,np,&t1,&tc,&ts); else if(!dead){ t1=ip(0.0); }
        I th= dead? ip(0.0) : isub(tp,t1), c= dead? ip(0.0) : ineg(tc), s= dead? ip(0.0) : ineg(ts);
        th.lo=dn_add(th.lo,-D); th.hi=up_add(th.hi,D); c.lo=dn_add(c.lo,-D); c.hi=up_add(c.hi,D); s.lo=dn_add(s.lo,-D); s.hi=up_add(s.hi,D);
        if(th.lo<0) th.lo=0; if(th.hi>tp.hi) th.hi=tp.hi; if(c.lo<-2) c.lo=-2; if(c.hi>2) c.hi=2; if(s.lo<-2) s.lo=-2; if(s.hi>2) s.hi=2;
        Lr[i]=imul(C->r[i].r,th); Nx[i]=imul(C->r[i].r,c); Ny[i]=imul(C->r[i].r,s); }
    if(iv_fail){ iv_fail=0; return 1; }
    if(needv){ vc->lo=funion_lo(F,n); vc->hi=funion_hi(F,n); } return 0; }
/* returns 0 and fills Gr[k] (enclosures of dv/dp_k over the cell) and vc (enclosure of v at the centre); 1 if no bounded enclosure.
   Lemma D of the SPEC: dv = sum_i (L_i dr_i + N_i . dC_i). U->have = 1 if the jets of L_i, N_i are there. */
static int grad_union(const Cfg* C,I* Gr,I* vc,UJ* U){ int n=C->n; I Lr[4],Nx[4],Ny[4]; U->have=0; for(int i=0;i<4;i++) U->okc[i]=U->hullc[i]=U->rngc[i]=0;
    if(use_struct && union_jets(C,U)){ U->have=1; *vc=U->vc; }
    else { iv_fail=0; if(!use_struct) for(int i=0;i<4;i++) U->okc[i]=U->hullc[i]=U->rngc[i]=0; }
    /* the plain bound for the circles that have neither jets nor ranges; v at the centre from the fat discs if the jets are not complete */
    { int skip[4], any=0; for(int i=0;i<n;i++){ skip[i]= U->okc[i] || U->rngc[i]; if(!skip[i]) any=1; }                 /* skip[i]: no plain bound for circle i */
      if(any || !U->have){ if(!any) for(int i=0;i<n;i++) skip[i]=1;
          int f=union_plain(C,skip,!U->have,Lr,Nx,Ny,vc);
          if(f){ if(!U->have) return 1; for(int i=0;i<n;i++) skip[i]=1; } }
      for(int i=0;i<n;i++){ if(U->okc[i]){ n_struct++; dbg_st[i]= U->hullc[i]? 2:1; } else { n_lip++; dbg_st[i]=0; }
          if(skip[i]){ Lr[i]=U->L[i].r; Nx[i]=U->Nx[i].r; Ny[i]=U->Ny[i].r; }
 } }
    for(int i=0;i<n;i++){ dbg_L[i]=Lr[i]; dbg_Nx[i]=Nx[i]; dbg_Ny[i]=Ny[i]; }
    for(int k=0;k<NV;k++){ I t=ip(0.0);
        for(int i=0;i<n;i++){
            if(!iszero(C->X[i].g[k])) t=iadd(t,imul(Nx[i],C->X[i].g[k]));
            if(!iszero(C->Y[i].g[k])) t=iadd(t,imul(Ny[i],C->Y[i].g[k]));
            if(!iszero(C->r[i].g[k])) t=iadd(t,imul(Lr[i],C->r[i].g[k])); }
        Gr[k]=t; }
    return 0; }
/* lower (in = 1) or upper bound of the union area over the whole cell, from the ranges alone */
static double plain_union(const Cfg* C,int in){ Fat F[4]; for(int i=0;i<C->n;i++){ F[i].x=imid(C->X[i].r); F[i].y=imid(C->Y[i].r);
        F[i].rlo=C->r[i].r.lo; F[i].rhi=C->r[i].r.hi; if(!(F[i].rlo>0)) F[i].rlo=0; if(!(F[i].rhi>0)) F[i].rhi=0;
        F[i].e=halfdiag(C->X[i].r,F[i].x,C->Y[i].r,F[i].y); }
    return in? funion_lo(F,C->n) : funion_hi(F,C->n); }

/* ---------- the share of a cell on which a function is >= 0 for sure ---------- */
/* P(a1 x1 + a2 x2 >= s) for x1, x2 independent and uniform on [-1, 1], a1 >= a2 > 0. The sum T has a trapezoid density
   (height 1/(2 a1), flat on |T| <= a1 - a2, 0 at |T| = a1 + a2), so for s >= 0 the value is
   l(s) = (a1 - s)/(2 a1) on s <= a1 - a2 and g(s) = (a1 + a2 - s)^2/(8 a1 a2) on a1 - a2 <= s <= a1 + a2, and
   g - l = (a1 - a2 - s)^2/(8 a1 a2) >= 0: l is a lower bound and g an upper bound on all of [0, a1 + a2]. */
static inline double phi2_lo_pos(double a1,double a2,double s){            /* s >= 0, from below */
    if(s>=up_add(a1,-a2)){ double n=dn_add(dn_add(a1,a2),-s); if(!(n>0)) return 0; double v=dn_div(dn_mul(n,n),up_mul(8.0,up_mul(a1,a2))); return v>1? 1:v; }
    double n=dn_add(a1,-s); if(!(n>0)) return 0; double v=dn_div(n,up_mul(2.0,a1)); return v>1? 1:v; }
static inline double phi2_hi_pos(double a1,double a2,double s){            /* s >= 0, from above */
    if(s<=dn_add(a1,-a2)){ double v=up_div(up_add(a1,-s),dn_mul(2.0,a1)); return v>1? 1: (v<0? 0:v); }
    double n=up_add(up_add(a1,a2),-s); if(!(n>0)) return 0; double v=up_div(up_mul(n,n),dn_mul(8.0,dn_mul(a1,a2))); return v>1? 1:v; }
static inline double phi2_lo(double a1,double a2,double s){ if(s>=0) return phi2_lo_pos(a1,a2,s); double v=dn_add(1.0,-phi2_hi_pos(a1,a2,-s)); return v<0? 0:v; }
/* lower bound of P(sum_k a_k x_k >= t), the x_k independent and uniform on [-1, 1], all a_k >= 0 (exact doubles).
   The two largest a are taken exactly (phi2); the three others are cut into 4 parts each. On a part, s = t - sum_j a_j x_j has
   the mean s_m (its value at the centre of the part) and the variance sum_j a_j^2/48, and phi2 has a derivative with the
   Lipschitz constant M = 1/(4 a1 a2) (the slope of the trapezoid), so
       mean over the part of phi2(s) >= phi2(s_m) - (M/2) sum_j a_j^2/48.
   If a2 is tiny against a1, the others are moved into t (sum a_j x_j >= -sum a_j) and one variable is left. */
static double hs_prob_lo(const double* a_,double t){ double a[NV]; for(int k=0;k<NV;k++) a[k]=a_[k];
    for(int i=1;i<NV;i++){ double v=a[i]; int j=i; while(j>0 && a[j-1]<v){ a[j]=a[j-1]; j--; } a[j]=v; }
    double tot=0; for(int k=0;k<NV;k++) tot=up_add(tot,a[k]);
    if(t<=-tot) return 1; if(!(t<dn_add(dn_add(dn_add(dn_add(a[0],a[1]),a[2]),a[3]),a[4]))) return 0;
    if(!(a[1]>1e-6*a[0])){ double s=t; for(int k=1;k<NV;k++) s=up_add(s,a[k]); double n=dn_add(a[0],-s); if(!(n>0)) return 0; double v=dn_div(n,up_mul(2.0,a[0])); return v>1? 1:v; }
    double var=0; for(int k=2;k<NV;k++) var=up_add(var,up_mul(a[k],a[k])); double corr=up_div(up_div(var,48.0),dn_mul(8.0,dn_mul(a[0],a[1])));
    static const double xi[4]={-0.75,-0.25,0.25,0.75}; double sum=0;
    for(int i=0;i<4;i++){ double s1=up_add(t,up_mul(a[2],xi[i]));
        for(int j=0;j<4;j++){ double s2=up_add(s1,up_mul(a[3],xi[j]));
            for(int l=0;l<4;l++){ double s3=up_add(s2,up_mul(a[4],xi[l])); double v=dn_add(phi2_lo(a[0],a[1],s3),-corr); if(v>0) sum=dn_add(sum,v); } } }
    double v=dn_mul(sum,0.015625); return v>1? 1:v; }
/* For a jet f on the cell: f(p) >= f.c.lo + sum_k (lam_k x_k - w_k) HH_k with x_k = (p_k - m_k)/HH_k in [-1, 1], lam_k the middle
   and w_k the half width of f.g[k] (mean value theorem). So the share of the cube m +- HH on which f >= 0 is at least
   P(sum a_k x_k >= t), a_k = |lam_k| HH_k from below, t = sum w_k HH_k + sum (error of a_k) - f.c.lo from above.
   est (no bound, for the choice of the cut only): an estimate of the largest share that f >= 0 can have. aout: the a_k. */
static double share_ge0(const J* f,double* est,double* aout){ if(est) *est=1; if(!f->ok) return 0;
    double a[NV], t=-f->c.lo, t2=f->c.hi;
    for(int k=0;k<NV;k++){ a[k]=0; if(!(HH[k]>0) || iszero(f->g[k])) continue; double lam=imid(f->g[k]), w=fmax(up_add(f->g[k].hi,-lam),up_add(lam,-f->g[k].lo));
        double al=dn_mul(fabs(lam),HH[k]), ah=up_mul(fabs(lam),HH[k]); a[k]=al; double e=up_add(up_mul(w,HH[k]),up_add(ah,-al)); t=up_add(t,e); t2=up_add(t2,e); }
    if(aout) for(int k=0;k<NV;k++) aout[k]=a[k];
    if(est){ double e=1-hs_prob_lo(a,t2); *est= e<0? 0:e; }
    return hs_prob_lo(a,t); }

/* |E sum_k lam_k xi_k| for xi uniform on the cell: the centre m of the jets is the middle of the cell up to rounding, |E xi_k| <= HH_k - w_k/2 */
static inline double off_centre(const double* lam,const double* lo,const double* hi,int k0){ double el=0;
    for(int k=k0;k<NV;k++){ double e=up_add(HH[k],-dn_mul(0.5,dn_add(hi[k],-lo[k]))); if(e>0) el=up_add(el,up_mul(fabs(lam[k]),e)); } return el; }
static _Thread_local long n_fail=0;
/* ---------- one box of the old term: the integral of sigma F0(|E_tau|) over the box is at most U vol ---------- */
/* E_tau is the union of the discs B(u, R_u). The same centred bound as for the second term, with F0 and three variables;
   the box is cut at phi = arccos(1/(2 sigma_0)) from below (a superset of its part in the domain). */
typedef struct { int kind; double U, vol, gap; int split; double lo[NV], hi[NV]; } C0;
static void cell_old(const double* lo0,const double* hi0,C0* o){ o->kind=0; o->U=0; o->gap=0; o->split=-1; o->vol=0;
    for(int k=0;k<NV;k++){ o->lo[k]=lo0[k]; o->hi[k]=hi0[k]; } o->lo[0]=o->hi[0]=o->lo[1]=o->hi[1]=0;
    iv_fail=0;
    { I thr=dacos(idiv(ip(1.0),iscale(ip(o->lo[2]),2.0))); if(o->hi[3]<=thr.lo) return; if(o->lo[3]<thr.lo) o->lo[3]=thr.lo; }
    double vol=1; for(int k=2;k<NV;k++) vol=up_mul(vol,up_add(o->hi[k],-o->lo[k])); o->vol=vol;
    Geo G; geo_build(&G,o->lo,o->hi,0); iv_fail=0;
    Cfg C; J z=jconst(ip(0.0)), one=jconst(ip(1.0)); C.X[0]=z; C.Y[0]=z; C.r[0]=G.R0; C.X[1]=one; C.Y[1]=z; C.r[1]=G.R0; C.X[2]=G.zx; C.Y[2]=G.zy; C.r[2]=G.Rz; C.n=3;
    I P25=ipowm2n(G.sg.r,5);
    double vlo=plain_union(&C,1); if(iv_fail){ iv_fail=0; n_fail++; }
    double vt=dn_mul(vlo,P25.lo); if(!(vt>0)){ fprintf(stderr,"cut2: no positive lower bound of the area of E\n"); exit(1); }
    o->kind=2; o->U=F0_up(vt); o->gap=o->U;
    double wsc[NV]={0,0,2,o->hi[2],2}; double best=-1; for(int k=2;k<NV;k++){ double sc=(o->hi[k]-o->lo[k])*wsc[k]; if(sc>best){ best=sc; o->split=k; } }
    I Gr[NV], vc; UJ Uj;
    if(grad_union(&C,Gr,&vc,&Uj)==0){ double hv=0; for(int k=2;k<NV;k++) hv=up_add(hv,up_mul(imag(Gr[k]),HH[k]));
        I vr={dn_add(vc.lo,-hv),up_add(vc.hi,hv)}; if(vr.lo<0) vr.lo=0;
        I P25c=ipowm2n(G.sg.c,5); double L=dn_mul(vc.lo,P25c.lo), W=0, T=0, S2=0, wk[NV], lam[NV]; wk[0]=wk[1]=lam[0]=lam[1]=0;
        for(int k=2;k<NV;k++){ I t=imul(P25,Gr[k]);
            if(k==2) t=isub(t,imul(imul(idiv(ip(2.0),ip(5.0)),idiv(P25,G.sg.r)),vr));
            lam[k]=imid(t); wk[k]=fmax(up_add(t.hi,-lam[k]),up_add(lam[k],-t.lo));
            W=up_add(W,up_mul(wk[k],HH[k])); double a=up_mul(fabs(lam[k]),HH[k]); T=up_add(T,a); S2=up_add(S2,up_div(up_mul(a,a),3.0)); }
        double base=dn_add(dn_add(L,-T),-W), el=off_centre(lam,o->lo,o->hi,2); S2=up_add(S2,up_mul(el,el));
        if(base>0.3*L){ double f=F0_up(L), fp=F0p_up(L), fpp=F0pp_up(base);
            double U=up_add(up_add(f,up_mul(fp,up_add(up_mul(W,0.5),el))),up_mul(up_mul(0.5,fpp),up_add(S2,up_mul(W,W))));
            if(U<o->U){ o->kind=1; o->U=U; o->gap=fp*W*0.5+0.5*fpp*(W*W+S2);
                best=-1; for(int k=2;k<NV;k++){ double a=fabs(lam[k])*HH[k]; double sc=fp*wk[k]*HH[k]*0.5+0.5*fpp*a*a/3.0; if(sc>best){ best=sc; o->split=k; } } } } }
    else n_fail++; }

/* ---------- the sums of one box b of (sigma, phi, tau) ---------- */
typedef struct { double sum; long cells, forced; double eps; int maxdepth; } Acc;
static inline void halves(const double* lo,const double* hi,int k,double* l1,double* h1,double* l2,double* h2){
    for(int j=0;j<NV;j++){ l1[j]=l2[j]=lo[j]; h1[j]=h2[j]=hi[j]; } double m=lo[k]+0.5*(hi[k]-lo[k]); if(!(m>lo[k] && m<hi[k])){ return; } h1[k]=m; l2[k]=m; }
/* I0: upper bound of the integral of sigma F0(|E|) over the box */
static void rec_old(const double* lo,const double* hi,int depth,Acc* A){ C0 o; cell_old(lo,hi,&o); if(o.kind==0) return;
    int fin= o.gap*o.vol<=A->eps;
    if(!fin && (depth>=A->maxdepth || o.split<0 || !(o.hi[o.split]-o.lo[o.split]>1e-9))){ fin=1; A->forced++; }
    if(fin){ A->sum=up_add(A->sum,up_mul(o.U,o.vol)); A->cells++; return; }
    double l1[NV],h1[NV],l2[NV],h2[NV]; halves(o.lo,o.hi,o.split,l1,h1,l2,h2); rec_old(l1,h1,depth+1,A); rec_old(l2,h2,depth+1,A); }

/* ====================== the ordered bound of SPEC_ORD ====================== */
/* ---------- exp with an enclosure ---------- */
/* x = k ln 2 + r with |r| < 0.4; exp(r) by its Taylor polynomial of degree 13 in interval arithmetic, remainder
   |r|^14/14! e^|r| < 0.4^14 * 1.5/14! < 5e-17; the factor 2^k is exact (the result is a normal number for |x| <= 700). */
static const I LN2={0x1.62e42fefa39efp-1, 0x1.62e42fefa39f0p-1};
static I iexp_pt(double x){
    if(!(x<700)){ I r={1e300,INFINITY}; return r; }
    if(!(x>-700)){ I r={0.0,1e-300}; return r; }
    double kd=floor(x*1.4426950408889634+0.5);
    I r=isub(ip(x),imul(ip(kd),LN2));
    if(!(r.lo>-0.4 && r.hi<0.4)){ fprintf(stderr,"ord2: iexp, reduction failed\n"); exit(1); }
    I s=ip(1.0); for(int n=13;n>=1;n--) s=iadd(ip(1.0),idiv(imul(r,s),ip((double)n)));
    s.lo=dn_add(s.lo,-5e-17); s.hi=up_add(s.hi,5e-17);
    int k=(int)kd; I o={ldexp(s.lo,k),ldexp(s.hi,k)}; return o; }
/* upper bound of phi(y) = (e^y - 1)/y (phi(0) = 1), given an enclosure ey of e^y for the exact double y.
   |y| < 1e-3: phi = sum_n y^n/(n+1)!, the terms from n = 5 on are below |y|^5/700 < 2e-18. */
static inline double phi_up(double y,I ey){
    if(fabs(y)<1e-3){ I Y=ip(y); I s=iadd(ip(1.0),idiv(Y,ip(5.0)));
        s=iadd(ip(1.0),imul(idiv(Y,ip(4.0)),s)); s=iadd(ip(1.0),imul(idiv(Y,ip(3.0)),s)); s=iadd(ip(1.0),imul(iscale(Y,0.5),s));
        return up_add(s.hi,2e-18); }
    if(y>0) return up_div(up_add(ey.hi,-1.0),y);
    return up_div(up_add(1.0,-ey.lo),-y); }

/* ---------- the sizes: v_j = VB[j mod 4] 2^(floor(j/4)), j any integer (VB = 2^(i/4) as machine numbers) ---------- */
#define NSMAX 64
static const double VB[4]={1.0, 0x1.306fe0a31b715p+0, 0x1.6a09e667f3bcdp+0, 0x1.ae89f995ad3adp+0};
static inline double vsize(int j){ int q= j>=0? j/4 : -((-j+3)/4); return ldexp(VB[j-4*q],q); }

/* ---------- the geometry of SPEC_ORD section 1 as jets; variables: 0, 1 = q; 2 = s = sigma^2/2; 3 = phi; 4 = tau ---------- */
/* A box b = [s0, s1] x [p0, p1] x [t0, t1] of (sigma, phi, tau), machine numbers. The jets live on the cube m +- HH that
   holds the box in the variables (s, phi, tau); every enclosure is one for the points of the box itself (the range of sigma
   is cut to [s0, s1]; the centre m lies in the box, so every segment from m to a point of the box lies in the box). */
typedef struct { double s0,s1,p0,p1,t0,t1; } Box;
/* the order of two jets on the cell: by their ranges, else by the range of their difference (0: not decided) */
static inline int jcmpd(J a,J b){ int c=jcmp(a,b); if(c || !(a.ok && b.ok)) return c; J d=jsub(a,b); if(!d.ok) return 0; if(d.r.lo>0) return 1; if(d.r.hi<0) return -1; return 0; }
typedef struct { J s,sg,tau,cs,sn,zx,zy,sp,Yz,Y[3],c[3],su[3],Ru[3]; double wtrue[NV];           /* wtrue: lower bounds of the widths of the box */
    /* smooth3: the form of Yz is decided on the box; sbr[u]: the branch of s_u = max(sigma, c_u) (0: sigma, 1: c_u, -1: open).
       As jets (index 2, 3):
       isg = d sigma/ds = 1/sigma, dY[u][k], ds[u][k] (the partial derivatives of Y_u and s_u), dz?[k] (of the centre z). */
    int smooth3, sbr[3]; J isg, dY[3][2], dzx[2], dzy[2]; } G3;
static I ASTAR;                                    /* a* = a/(a - b0) = 17/7 */
static void g3_build(G3* G,const Box* b){
    for(int k=0;k<NV;k++){ HH[k]=0; G->wtrue[k]=0; }
    double slo=dn_mul(0.5,dn_mul(b->s0,b->s0)), shi=up_mul(0.5,up_mul(b->s1,b->s1));
    double tlo=up_mul(0.5,up_mul(b->s0,b->s0)), thi=dn_mul(0.5,dn_mul(b->s1,b->s1));        /* [tlo, thi] lies in the true range of s */
    G->s=jvar(2,slo,shi); J ph=jvar(3,b->p0,b->p1); G->tau=jvar(4,b->t0,b->t1);
    double m=G->s.c.lo; if(!(m>tlo && m<thi)){ fprintf(stderr,"ord2: box too thin in sigma\n"); exit(1); }
    G->wtrue[2]=dn_add(thi,-tlo); G->wtrue[3]=dn_add(b->p1,-b->p0); G->wtrue[4]=dn_add(b->t1,-b->t0);
    G->sg=jsqrt(jmulc(G->s,ip(2.0)));
    if(G->sg.r.lo<b->s0) G->sg.r.lo=b->s0; if(G->sg.r.hi>b->s1) G->sg.r.hi=b->s1;
    jcossin(ph,&G->cs,&G->sn); G->zx=jmul(G->sg,G->cs); G->zy=jmul(G->sg,G->sn);
    G->sp=jsqrt(jadd(jsqr(jaddc(G->zx,ip(-1.0))),jsqr(G->zy)));                               /* sigma' = |z - e_1| */
    I one=ip(1.0);
    J ya=jaddc(jmulc(G->sg,C3740),ineg(C1740)), yb=jmulc(G->sg,C34);                          /* the two forms of Yz */
    J y1a=jaddc(jmulc(G->sg,ineg(isub(one,C3740))),isub(one,C1740)), y1b=jaddc(jmulc(G->sg,ip(-0.25)),one);   /* 1 + Yz - sigma */
    int yz=0; I slope=C3740;                                                                 /* yz: the form of Yz is decided; slope = Yz' */
    if(b->s1<=ASTAR.lo){ G->Yz=ya; G->Y[1]=y1a; yz=1; } else if(b->s0>=ASTAR.hi){ G->Yz=yb; G->Y[1]=y1b; yz=1; slope=C34; } else { G->Yz=jmin(ya,yb); G->Y[1]=jmin(y1a,y1b); }
    G->Y[0]=jsub(jaddc(G->Yz,one),G->sp); G->Y[2]=G->Yz; G->smooth3=yz;
    for(int u=0;u<3;u++){ G->c[u]=jmulc(jadd(G->Y[u],G->tau),ip(2.0));
        if(u==2){ G->su[u]=G->c[u]; G->sbr[u]=1; }                                            /* 2 Yz >= sigma: s_z = c_z always */
        else { int c=jcmpd(G->sg,G->c[u]); G->sbr[u]= c>0? 0 : (c<0? 1 : -1); G->su[u]= c>0? G->sg : (c<0? G->c[u] : jmax(G->sg,G->c[u])); }
        J ar= u<2? jconst(ip(17.0)) : jmulc(G->sg,ip(17.0));
        G->Ru[u]=jmax(G->su[u],jmin(jmulc(G->c[u],ip(2.0)),jmulc(jsub(jmulc(G->c[u],ip(20.0)),ar),C13))); }
    if(G->smooth3 && !iv_fail){ J zero=jconst(ip(0.0)); G->isg=jdiv(jconst(one),G->sg);
        /* d sigma'/d sigma = (sigma - cos phi)/sigma', d sigma'/d phi = sigma sin phi/sigma'; by s: times 1/sigma */
        J a0=jdiv(jsub(G->sg,G->cs),G->sp), a1=jdiv(G->zy,G->sp);
        G->dY[0][0]=jmul(jsub(jconst(slope),a0),G->isg); G->dY[0][1]=jsub(zero,a1);
        G->dY[1][0]=jmulc(G->isg,isub(slope,one)); G->dY[1][1]=zero; G->dY[2][0]=jmulc(G->isg,slope); G->dY[2][1]=zero;
        G->dzx[0]=jmul(G->cs,G->isg); G->dzy[0]=jmul(G->sn,G->isg); G->dzx[1]=jsub(zero,G->zy); G->dzy[1]=G->zx;
        if(iv_fail) G->smooth3=0; }
    iv_fail=0; }

/* the part of a cell that depends on q. Returns 0 if the cell is dropped: (a) inside a disc B(u, s_u) at every point,
   (b) outside the three discs B(u, R_u) at every point, (c) rho >= delta at every point. okd: all d_u > 0 on the cell. */
/* smooth: every branch (the point of g, the point of H, the form of rho, the term of every t_u) is decided on the cell and
   the box is smooth3; then drho[k] and dt[u][k] are the partial derivatives of rho and t_u as jets (zt[u][k] = 1: it is 0). */
static long d_w[8];
typedef struct { J x,y,d[3],delta,rho,t[3]; int okd, allin; I rd; DR dr; int smooth; J drho[NV], dt[3][NV]; int zt[3][NV]; } GQ;
static inline I jdiff_r(J a,J b){ I t=isub(a.r,b.r); if(a.ok && b.ok) t=isect(t,jsub(a,b).r); return t; }
static int gq_build(const G3* G,GQ* Q,double x0,double x1,double y0,double y1){
    Q->x=jvar(0,x0,x1); Q->y=jvar(1,y0,y1); Q->okd=1; Q->allin=1; iv_fail=0;
    J dx[3], dy[3]; dx[0]=Q->x; dy[0]=Q->y; dx[1]=jaddc(Q->x,ip(-1.0)); dy[1]=Q->y; dx[2]=jsub(Q->x,G->zx); dy[2]=jsub(Q->y,G->zy);
    int allout=1;
    for(int u=0;u<3;u++){ J D2=jadd(jsqr(dx[u]),jsqr(dy[u]));
        if(D2.r.lo>0) Q->d[u]=jsqrt(D2); else { Q->okd=0; I r=D2.r; if(r.lo<0) r.lo=0; Q->d[u]=jconst(ip(0.0)); Q->d[u].ok=0; Q->d[u].r=isqrt(r); Q->d[u].c=Q->d[u].r; }
        I t=jdiff_r(Q->d[u],G->su[u]); if(t.hi<0) return 0;                                   /* (a) */
        if(!(t.lo>=0)) Q->allin=0;
        I b=jdiff_r(Q->d[u],G->Ru[u]); if(!(b.lo>=0)) allout=0; }
    if(allout) return 0;                                                                      /* (b) */
    J gu[3], Hu[3]; for(int u=0;u<3;u++) gu[u]=jsub(Q->d[u],G->Y[u]);
    Hu[0]=jaddc(Q->d[0],ineg(CA)); Hu[1]=jaddc(Q->d[1],ineg(CA)); Hu[2]=jsub(Q->d[2],jmulc(G->sg,CA));
    J g=jmin(jmin(gu[0],gu[1]),gu[2]), H=jmin(jmin(Hu[0],Hu[1]),Hu[2]); Q->delta=jmin(jmin(Q->d[0],Q->d[1]),Q->d[2]);
    J gt=jsub(g,G->tau), r1=jmulc(gt,C43), r2=jmulc(jsub(jmulc(gt,ip(2.0)),H),C2017);
    Q->rho=jmax(r1,r2);
    Q->rd=jdiff_r(Q->rho,Q->delta); if(Q->rd.lo>=0) return 0;                                 /* (c) */
    J eu[3]; for(int u=0;u<3;u++){ eu[u]=jadd(jadd(G->Y[u],G->tau),jmulc(Q->rho,C34)); Q->t[u]=jmax(G->su[u],eu[u]); }
    Q->smooth=0;
    { /* the differences of the radii for the arcs: where t_u = Y_u + tau + (3/4) rho on the whole cell,
         t_u - t_w = Y_u - Y_w and t_u - rho = Y_u + tau - rho/4 */
        int third[3]; for(int u=0;u<3;u++) third[u]= jcmpd(G->su[u],eu[u])<0;
        for(int i=0;i<4;i++) for(int j=0;j<4;j++) Q->dr.ok[i][j]=0;
        for(int u=0;u<3;u++){ if(!third[u]) continue;
            for(int w=0;w<3;w++) if(w!=u && third[w]){ Q->dr.d[u][w]=jsub(G->Y[u],G->Y[w]); Q->dr.ok[u][w]=1; }
            J e=jsub(jadd(G->Y[u],G->tau),jmulc(Q->rho,ip(0.25))); Q->dr.d[u][3]=e; Q->dr.ok[u][3]=1; Q->dr.d[3][u]=jsub(jconst(ip(0.0)),e); Q->dr.ok[3][u]=1; }
        iv_fail=0; }
    if(G->smooth3 && Q->okd && !iv_fail){ int ug=-1, vH=-1, tb[3];
        for(int u=0;u<3;u++){ int a=(u+1)%3, b=(u+2)%3; if(jcmpd(gu[u],gu[a])<0 && jcmpd(gu[u],gu[b])<0) ug=u; if(jcmpd(Hu[u],Hu[a])<0 && jcmpd(Hu[u],Hu[b])<0) vH=u; tb[u]=jcmpd(G->su[u],eu[u]); }
        int br=jcmpd(r1,r2);
        for(int u=0;u<3;u++) if(tb[u]>0 && G->sbr[u]<0) tb[u]=0;                 /* t_u = s_u, and the branch of s_u is open */
        if(ug<0) d_w[0]++; if(vH<0) d_w[1]++; if(br==0) d_w[2]++; for(int u=0;u<3;u++) if(tb[u]==0) d_w[3+u]++;
        if(ug>=0 && vH>=0 && br!=0 && tb[0]!=0 && tb[1]!=0 && tb[2]!=0){ J zero=jconst(ip(0.0)), dd[3][NV];
            for(int u=0;u<3;u++){ for(int k=0;k<NV;k++) dd[u][k]=zero; dd[u][0]=jdiv(dx[u],Q->d[u]); dd[u][1]=jdiv(dy[u],Q->d[u]); }
            for(int k=2;k<4;k++) dd[2][k]=jsub(zero,jadd(jmul(dd[2][0],G->dzx[k-2]),jmul(dd[2][1],G->dzy[k-2])));          /* d|q - z| = -e . dz */
            J dg[NV], dH[NV]; for(int k=0;k<NV;k++){ dg[k]=dd[ug][k]; dH[k]=dd[vH][k]; }
            dg[2]=jsub(dg[2],G->dY[ug][0]); dg[3]=jsub(dg[3],G->dY[ug][1]); dg[4]=jaddc(dg[4],ip(-1.0));                     /* g - tau */
            if(vH==2) dH[2]=jsub(dH[2],jmulc(G->isg,CA));
            for(int k=0;k<NV;k++) Q->drho[k]= br>0? jmulc(dg[k],C43) : jmulc(jsub(jmulc(dg[k],ip(2.0)),dH[k]),C2017);
            for(int u=0;u<3;u++) for(int k=0;k<NV;k++){ Q->zt[u][k]=0;
                if(tb[u]>0){ /* t_u = s_u: sigma (slope 1/sigma by s) or c_u = 2 (Y_u + tau) */
                    if(G->sbr[u]==0){ if(k==2) Q->dt[u][k]=G->isg; else { Q->dt[u][k]=zero; Q->zt[u][k]=1; } }
                    else { if(k==2||k==3) Q->dt[u][k]=jmulc(G->dY[u][k-2],ip(2.0)); else if(k==4) Q->dt[u][k]=jconst(ip(2.0)); else { Q->dt[u][k]=zero; Q->zt[u][k]=1; } } }
                else { J t=jmulc(Q->drho[k],C34); if(k==2||k==3) t=jadd(t,G->dY[u][k-2]); if(k==4) t=jaddc(t,ip(1.0)); Q->dt[u][k]=t; } }
            if(!iv_fail){ Q->smooth=1; for(int k=0;k<NV;k++) (void)isect(Q->drho[k].r,Q->rho.g[k]); } } }
    iv_fail=0; return 1; }

/* ---------- omega- = |B(q, rho) minus the three discs B(u, t_u)|: value at the centre and gradient over the cell ---------- */
/* Lemma D' of the SPEC: d omega- = L_q d rho + N_q . dq - sum_u (l_u dt_u + n_u . dC_u). The arcs come from arcs_jets (mode 1:
   circle 3 = circle q with the three discs as covers; circle u with the two other discs of T as covers and the part outside
   disc q as a cover, see ORD2.md). A circle without jets or ranges gets the difference of two plain bounds (Lemma D for the
   union of four discs and of three discs: the free part of circle u in the union of three, minus its free part in the union
   of four, is Psi_u). Returns 0 and fills Gr[k] (enclosures of the partial derivatives over the cell) and wc (enclosure of
   omega- at the centre); 1 if there is no bounded enclosure. */
static void fat_of(const Cfg* C,int i,int centre,Fat* F){ I X= centre? C->X[i].c : C->X[i].r, Y= centre? C->Y[i].c : C->Y[i].r, R= centre? C->r[i].c : C->r[i].r;
    F->x=imid(X); F->y=imid(Y); F->rlo=R.lo; F->rhi=R.hi; if(!(F->rlo>0)) F->rlo=0; if(!(F->rhi>0)) F->rhi=0; F->e=halfdiag(X,F->x,Y,F->y); }
static I omega_fat(const Cfg* C,int centre){ Fat X, A[3]; fat_of(C,3,centre,&X); for(int u=0;u<3;u++) fat_of(C,u,centre,&A[u]);
    I w; w.lo=fminus_lo(&X,A,3); w.hi=fminus_hi(&X,A,3); return w; }
static _Thread_local long n_oj=0, n_op=0;
static int grad_omega(const Cfg* C,I* Gr,I* wc,UJ* U){ I Lr[4],Nx[4],Ny[4]; for(int i=0;i<4;i++) U->okc[i]=U->hullc[i]=U->rngc[i]=0;
    U->have= arcs_jets(C,1,U); iv_fail=0;
    int skip[4], any=0; for(int i=0;i<4;i++){ skip[i]= U->okc[i] || U->rngc[i]; if(!skip[i]) any=1; else { Lr[i]=U->L[i].r; Nx[i]=U->Nx[i].r; Ny[i]=U->Ny[i].r; } }
    if(any){ I L4[4],X4[4],Y4[4],L3[4],X3[4],Y3[4],dum; n_op++;
        if(union_plain(C,skip,0,L4,X4,Y4,&dum)) return 1;
        if(!(skip[0]&&skip[1]&&skip[2])){ Cfg C3=*C; C3.n=3; int sk3[4]={skip[0],skip[1],skip[2],1}; if(union_plain(&C3,sk3,0,L3,X3,Y3,&dum)) return 1; }
        for(int u=0;u<3;u++) if(!skip[u]){ Lr[u]=isub(L3[u],L4[u]); if(Lr[u].lo<0) Lr[u].lo=0; Nx[u]=isub(X3[u],X4[u]); Ny[u]=isub(Y3[u],Y4[u]); }
        if(!skip[3]){ Lr[3]=L4[3]; Nx[3]=X4[3]; Ny[3]=Y4[3]; } }
    else n_oj++;
    for(int i=0;i<4;i++){ dbg_L[i]=Lr[i]; dbg_Nx[i]=Nx[i]; dbg_Ny[i]=Ny[i]; dbg_st[i]= U->okc[i]? (U->hullc[i]? 2:1) : (U->rngc[i]? 3:0); }
    if(U->have) *wc=U->vc; else { iv_fail=0; *wc=omega_fat(C,1); if(iv_fail){ iv_fail=0; return 1; } }
    if(wc->lo<0) wc->lo=0;
    for(int k=0;k<NV;k++){ I t=ip(0.0);
        for(int i=0;i<4;i++){ I e=ip(0.0);
            if(!iszero(C->X[i].g[k])) e=iadd(e,imul(Nx[i],C->X[i].g[k]));
            if(!iszero(C->Y[i].g[k])) e=iadd(e,imul(Ny[i],C->Y[i].g[k]));
            if(!iszero(C->r[i].g[k])) e=iadd(e,imul(Lr[i],C->r[i].g[k]));
            t= i<3? isub(t,e) : iadd(t,e); }
        Gr[k]=t; }
    return iv_fail? (iv_fail=0,1) : 0; }

/* ---------- one cell: what is needed for every size ---------- */
/* xi = p - m, h = HH. Three facts about omega- on the cell are used (ORD2.md has the proofs):
   (F1) first order, lower line:  omega-(p) >= wclo + sum_k (lam_k xi_k - w_k |xi_k|),  [lam_k - w_k, lam_k + w_k] an enclosure of the
        k-th partial derivative over the cell. So exp(-v omega-) <= exp(-v wclo) prod_k exp(-v lam_k xi_k + v w_k |xi_k|), and the
        mean of the right side over the cube is exp(-v wclo) prod_k (phi(v a_k) + phi(v b_k))/2, a_k = h_k (w_k - lam_k),
        b_k = h_k (w_k + lam_k), phi(y) = (e^y - 1)/y.                                              (the product form)
   (F2) first order, upper line:  omega-(p) <= wchi + sum_k (lam_k xi_k + w_k |xi_k|); used for the part of the cell outside W.
   (F3) second order (cells without kinks): omega-(p) >= wclo + sum_k l_k xi_k + qlo(xi),
        qlo(xi) = - sum_k rad_k |xi_k| + (1/2) sum_k Hd_k xi_k^2 + sum_{k<j} (Hmid_kj xi_k xi_j - Hrad_kj |xi_k xi_j|),
        l_k h_k = ah_k a machine number, rad_k the distance of l_k to the ends of the enclosure of the gradient AT THE CENTRE,
        Hd_k the lower end and Hmid +- Hrad the enclosure of the second derivatives over the cell.   (the tilted form)
   out: a lower bound of the share of the cube that lies in the cell and outside W, by the half space S of share_ge0 for one
   constraint; sgn[k] the direction in which S grows.  wlow <= omega- <= whigh on the cell. */
typedef struct { int kind;                 /* 0 dropped, 1 with the forms above, 2 plain (only wlow) */
    double vol, out, rm1, wlow, whigh, wclo, wchi, a[NV], b[NV]; int interior, sgn[NV]; double est; I Gr[NV], wc;
    int sec, cause; double ah[NV], rh[NV], Qb; I hd[NV], hm[NV][NV]; double hr[NV][NV]; } OC;
static long n_k2=0, n_sec=0, n_fo=0, d_s3=0, d_sq=0, d_uh=0;      /* test output only (not exact with several threads) */
static int use_sec=1, use_fkg=1, use_dr=1;
/* the share for f >= 0 with the signs of the half space: as share_ge0 */
static double share_sgn(const J* f,double* est,int* sgn){ double av[NV]; double sh=share_ge0(f,est,av);
    for(int k=0;k<NV;k++) sgn[k]= av[k]>0? (imid(f->g[k])>0? 1:-1) : 0; return sh; }
static inline int jzero(const J* a){ if(!iszero(a->c) || !iszero(a->r)) return 0; for(int k=0;k<NV;k++) if(!iszero(a->g[k])) return 0; return 1; }
/* An upper bound of the area of B(c1, R1) meet B(c2, R2) for |c1 c2| = R1 + R2 - delta (0 if delta <= 0; -1: no bound).
   The area grows with delta at fixed radii, and with each radius at fixed delta (move the centre away by the growth of the
   radius: the new disc holds the old one). So values R1, R2, delta from above give a bound for the whole cell. */
static double lens_up(double R1,double R2,double delta){ if(!(delta>0)) return 0; if(!(R1>0 && R2>0)) return -1;
    I r1=ip(R1), r2=ip(R2), d=isub(iadd(r1,r2),ip(delta)); if(!(d.lo>up_add(fabs(R1-R2),1e-6))) return -1;
    I d2=isqr(d), a=isqr(r1), b=isqr(r2), k1=idiv(iadd(d2,isub(a,b)),iscale(imul(d,r1),2.0)), k2=idiv(iadd(d2,isub(b,a)),iscale(imul(d,r2),2.0));
    if(!(k1.lo>-1 && k1.hi<1 && k2.lo>-1 && k2.hi<1)) return -1; I one=ip(1.0);
    I s1=isqrt(imul(isub(one,k1),iadd(one,k1))), s2=isqrt(imul(isub(one,k2),iadd(one,k2)));
    I A=iadd(imul(a,isub(dacos(k1),imul(k1,s1))),imul(b,isub(dacos(k2),imul(k2,s2)))); if(iv_fail){ iv_fail=0; return -1; } return A.hi; }
static int use_lens=1; static double LENS_MAX=0.75, LENS_SMALL=0.05; static long n_lens=0;      /* choices, not part of the proof */
/* The forms of one cell for omega' = |B(q, rho) minus the discs B(u, t_u), u not in mask|, and with them for omega-:
       omega' - lens <= omega- <= omega',   lens >= the sum over u in mask of |B(q, rho) meet B(u, t_u)| on the cell
   (mask 0, lens 0: omega- itself). A disc left out is put far away with radius 1, so it meets nothing. */
static void forms(const G3* G,const GQ* Q,int mask,double lens,OC* o){ o->sec=0; o->cause=0;
    Cfg C; J z=jconst(ip(0.0)), one=jconst(ip(1.0)); DR dr=Q->dr;
    C.X[0]=z; C.Y[0]=z; C.X[1]=one; C.Y[1]=z; C.X[2]=G->zx; C.Y[2]=G->zy; C.X[3]=Q->x; C.Y[3]=Q->y; for(int u=0;u<3;u++) C.r[u]=Q->t[u]; C.r[3]=Q->rho; C.n=4;
    for(int u=0;u<3;u++) if((mask>>u)&1){ C.X[u]=jconst(ip(1000.0+100.0*u)); C.Y[u]=jconst(ip(1000.0)); C.r[u]=one; for(int j=0;j<4;j++) dr.ok[u][j]=dr.ok[j][u]=0; }
    UJ U; I wc; DRJ= use_dr? &dr : 0; int go=grad_omega(&C,o->Gr,&wc,&U); DRJ=0;
    if(go==0){ double D=0; o->wc=wc; J Gk[NV]; int sec= use_sec && U.have && Q->smooth; o->cause= !U.have? 2 : 1; if(mask){} else if(!G->smooth3) d_s3++; else if(!Q->smooth) d_sq++; else if(!U.have) d_uh++;
        if(sec){ /* the gradient as jets: G_k = L_q d_k rho + N_q . d_k q - sum_u l_u d_k t_u - n_z . d_k z */
            for(int k=0;k<NV;k++){ J t=jmul(U.L[3],Q->drho[k]); if(k==0) t=jadd(t,U.Nx[3]); if(k==1) t=jadd(t,U.Ny[3]);
                for(int u=0;u<3;u++) if(!Q->zt[u][k] && !((mask>>u)&1)) t=jsub(t,jmul(U.L[u],Q->dt[u][k]));
                if((k==2||k==3) && !(mask&4)) t=jsub(t,jadd(jmul(U.Nx[2],G->dzx[k-2]),jmul(U.Ny[2],G->dzy[k-2])));
                Gk[k]=t; if(!t.ok) sec=0; }
            if(iv_fail){ iv_fail=0; sec=0; }
            if(sec) for(int k=0;k<NV;k++) o->Gr[k]=isect(o->Gr[k],Gk[k].r); }
        double lam1[NV], w1[NV];
        for(int k=0;k<NV;k++){ double lam=imid(o->Gr[k]), w=fmax(up_add(o->Gr[k].hi,-lam),up_add(lam,-o->Gr[k].lo)); lam1[k]=lam; w1[k]=w;
            o->a[k]=up_mul(HH[k],up_add(w,-lam)); o->b[k]=up_mul(HH[k],up_add(w,lam)); D=up_add(D,up_mul(up_add(fabs(lam),w),HH[k])); }
        if(D<INFINITY){ o->kind=1; o->wclo=dn_add(wc.lo,-lens); o->wchi=wc.hi; double wl=dn_add(o->wclo,-D); o->wlow= wl>0? wl:0; o->whigh=up_add(wc.hi,D);
            if(sec){ double T=0, Qa=0, Qb=0;
                for(int k=0;k<NV;k++){ I gc=isect(Gk[k].c,o->Gr[k]); double lam=imid(gc); o->ah[k]=lam*HH[k]; I li=idiv(ip(o->ah[k]),ip(HH[k]));
                    double rad=fmax(up_add(gc.hi,-li.lo),up_add(li.hi,-gc.lo)); o->rh[k]=up_mul(rad,HH[k]); T=up_add(T,fabs(o->ah[k])); Qa=up_add(Qa,o->rh[k]); Qb=up_add(Qb,o->rh[k]);
                    I hkk=isect(Gk[k].g[k],Gk[k].g[k]); double h2=up_mul(HH[k],HH[k]); I H2={dn_mul(HH[k],HH[k]),h2};
                    o->hd[k]=iscale(imul(ip(hkk.lo),H2),0.5);                                 /* (1/2) Hd_k h_k^2 */
                    Qb=up_add(Qb,up_mul(0.5,up_mul(fabs(hkk.lo),h2))); Qa=up_add(Qa,up_mul(0.5,up_mul(imag(hkk),h2)));
                    for(int j=k+1;j<NV;j++){ I hx=isect(Gk[k].g[j],Gk[j].g[k]); double mid=imid(hx), rr=fmax(up_add(hx.hi,-mid),up_add(mid,-hx.lo));
                        I hh=imul(ip(HH[k]),ip(HH[j])); o->hm[k][j]=imul(ip(mid),hh); o->hr[k][j]=up_mul(rr,hh.hi);
                        double c=up_mul(up_add(fabs(mid),rr),hh.hi); Qa=up_add(Qa,c); Qb=up_add(Qb,c); } }
                o->Qb=Qb; o->sec=1; if(!mask) n_sec++;
                double D2=up_add(T,Qa), wl2=dn_add(o->wclo,-D2), wh2=up_add(wc.hi,D2); if(wl2>o->wlow) o->wlow=wl2; if(wh2<o->whigh) o->whigh=wh2; }
            else if(!mask) n_fo++;
            return; } }
    iv_fail=0; I wr=omega_fat(&C,0); if(iv_fail){ iv_fail=0; wr.lo=0; } wr.lo=dn_add(wr.lo,-lens); if(wr.lo>0) o->wlow=wr.lo; if(!mask) n_k2++; }

static void qcell(const G3* G,double x0,double x1,double y0,double y1,OC* o,OC* o2){ GQ Q; o2->kind=0; o->kind=0; o->out=0; o->interior=0; o->est=0; o->sec=0;
    if(!gq_build(G,&Q,x0,x1,y0,y1)) return;
    double vol=1, ratio=1, wt[NV]={dn_add(x1,-x0),dn_add(y1,-y0),G->wtrue[2],G->wtrue[3],G->wtrue[4]};
    for(int k=0;k<NV;k++){ double w2=up_mul(2.0,HH[k]); vol=up_mul(vol,w2); ratio=up_mul(ratio,up_div(w2,wt[k])); o->sgn[k]=0; }
    o->vol=vol; o->rm1=up_add(ratio,-1.0);                             /* the cell is the cube up to this share */
    int rpos= Q.rho.ok && Q.rho.r.lo>0;
    o->interior= Q.allin && Q.rd.hi<0 && rpos && Q.okd;
    if(!o->interior){ double sin_lo=0, est, sh, open_est=0; int sg[NV];     /* the functions that are >= 0 outside W: s_u - d_u, rho - delta */
        #define TRY(F) { J f_=(F); sh=share_sgn(&f_,&est,sg); if(sh>sin_lo){ sin_lo=sh; for(int k=0;k<NV;k++) o->sgn[k]=sg[k]; } if(est>open_est) open_est=est; }
        for(int u=0;u<3;u++){ I t=jdiff_r(Q.d[u],G->su[u]); if(!(t.lo>=0)) TRY(jsub(G->su[u],Q.d[u])) }
        if(!(Q.rd.hi<0)) TRY(jsub(Q.rho,Q.delta))
        #undef TRY
        iv_fail=0; o->out=sin_lo; o->est=open_est-sin_lo; }
    o->kind=2; o->wlow=0; o->whigh=INFINITY; o->wclo=0; o->wchi=INFINITY;
    if(!(rpos && Q.okd)){ n_k2++; return; }
    forms(G,&Q,0,0.0,o);
    if(use_lens && !o->sec){ /* discs whose cut into B(q, rho) is small on the cell are left out, their largest cut is paid */
        int mask=0; double lens=0;
        for(int u=0;u<3;u++){ J de=jsub(jadd(Q.rho,Q.t[u]),Q.d[u]); double l=lens_up(Q.rho.r.hi,Q.t[u].r.hi,de.r.hi); if(l>0 && l<=LENS_MAX && (de.r.lo<=0 || l<=LENS_SMALL)){ mask|=1<<u; lens=up_add(lens,l); } }
        iv_fail=0;
        if(mask){ *o2=*o; forms(G,&Q,mask,lens,o2); if(o2->kind!=1) o2->kind=0; else n_lens++; } } }

/* the moments of the density proportional to e^(y x) on [-1, 1], for y in the interval yi, E an enclosure of e^y:
     m0 = mean of e^(y x) over [-1, 1] = sinh y / y,   mu1 = E x = L(y) = coth y - 1/y,   mu2 = E x^2 = 1 - 2 L(y)/y,
     nu = E |x| = 1 - tanh(y/2)/y.
   |y| < 1/4: the series (alternating with decreasing terms for L and tanh; the error is at most the first term left out). */
static inline I isq_pos(I a){ I r={dn_mul(a.lo,a.lo),up_mul(a.hi,a.hi)}; return r; }
typedef struct { I m0, mu1, mu2, nu; } Mom;
static inline I ipm(I a,double e){ I r={dn_add(a.lo,-e),up_add(a.hi,e)}; return r; }
static void moments(I yi,I E,Mom* M){ double ay=imag(yi);
    if(ay<0.25){ I y2=isqr(yi), y4=isqr(y2); I one=ip(1.0);
        double y6=up_mul(y4.hi,y2.hi), y8=up_mul(y4.hi,y4.hi);
        I m0=iadd(one,iadd(idiv(y2,ip(6.0)),iadd(idiv(y4,ip(120.0)),idiv(imul(y4,y2),ip(5040.0))))); m0.hi=up_add(m0.hi,up_div(y8,300000.0)); M->m0=m0;
        I Ly=iadd(isub(idiv(one,ip(3.0)),idiv(y2,ip(45.0))),idiv(iscale(y4,2.0),ip(945.0))); Ly=ipm(Ly,up_div(y6,4725.0));        /* L(y)/y */
        M->mu1=imul(yi,Ly); M->mu2=isub(one,iscale(Ly,2.0));
        I th=iadd(isub(ip(0.5),idiv(y2,ip(24.0))),idiv(y4,ip(240.0))); th=ipm(th,up_div(up_mul(17.0,y6),40320.0)); M->nu=isub(one,th); return; }
    /* |y| >= 1/4: yi does not hold 0 */
    I one=ip(1.0), E2=isq_pos(E), ry=idiv(one,yi);
    M->m0=imul(idiv(isub(E2,one),iscale(E,2.0)),ry);
    I L=isub(idiv(iadd(E2,one),isub(E2,one)),ry); M->mu1=L; M->mu2=isub(one,iscale(imul(L,ry),2.0));
    M->nu=isub(one,imul(idiv(isub(E,one),iadd(E,one)),ry));
    if(M->mu2.lo<0) M->mu2.lo=0; if(M->mu2.hi>1) M->mu2.hi=1; if(M->nu.lo<0) M->nu.lo=0; if(M->nu.hi>1) M->nu.hi=1;
    if(M->mu1.lo<-1) M->mu1.lo=-1; if(M->mu1.hi>1) M->mu1.hi=1; }
static inline double phi_lo(double y,I ey){
    if(fabs(y)<1e-3){ I Y=ip(y); I s=iadd(ip(1.0),idiv(Y,ip(5.0)));
        s=iadd(ip(1.0),imul(idiv(Y,ip(4.0)),s)); s=iadd(ip(1.0),imul(idiv(Y,ip(3.0)),s)); s=iadd(ip(1.0),imul(iscale(Y,0.5),s));
        return dn_add(s.lo,-2e-18); }
    if(y>0) return dn_div(dn_add(ey.lo,-1.0),y);
    return dn_div(dn_add(1.0,-ey.hi),-y); }

/* The cell's bounds for the sizes v_(j0), ..., v_(j0+ns-1) are added to sum[]: vol * the least of
     (i)   (1 - out) exp(-v wlow),
     (ii)  full - cut,   full = the mean of the upper envelope over the cube (product form (F1), or tilted form (F3)),
                         cut  = a lower bound of (1/vol) * the integral of exp(-v omega-) over the part of the cell in S.
   cut: by (F2), exp(-v omega-) >= exp(-v wchi) prod_k n_k(xi_k), n_k = exp(-v lam_k xi_k - v w_k |xi_k|). For the variables k in
   which n_k does not fall in the direction in which S grows ("good": b_k <= 0 for sgn +1, a_k <= 0 for sgn -1, or sgn 0) the
   inequality of Harris (two functions that grow in every variable are positively correlated under a product measure) gives
       integral over S of prod n_k >= |S| * prod over good k of mean(n_k) * prod over the other k of min(n_k),
   mean(n_k) = (phi(-v a_k) + phi(-v b_k))/2, min(n_k) = exp(-v max(a_k, b_k)). The part of the cube outside the cell (share rm1)
   is taken off with the largest value of the lower envelope.
   Four exponentials of each kind; the size v_(j+4) = 2 v_j squares them (upper ends up, lower ends down). */
static _Thread_local double dbg_cut=0;      /* test output: the last cut */
static void cell_add(const OC* o,int j0,int ns,double* sum){ double share=up_add(1.0,-dn_add(o->out,-o->rm1)); if(share>1) share=1;
    I el[4], eh[4], ec[4], ecl[4], ea[4][NV], eb[4][NV], ey[4][NV], yi[4][NV], eq[4]; double ya[4][NV], yb[4][NV], vq[4];
    int k1= o->kind==1, cut= k1 && o->out>0, se= k1 && o->sec, fo= k1 && (!o->sec || cut || !(up_mul(vsize(j0+ns-1),o->Qb)<0.3));
    for(int j=0;j<ns;j++){ int i=j&3; double v=vsize(j0+j);
        if(j<4){ el[i]=iexp_pt(-dn_mul(v,o->wlow));
            if(k1){ ec[i]=iexp_pt(-dn_mul(v,o->wclo)); }
            if(cut){ eh[i]=iexp_pt(-up_mul(v,o->whigh)); ecl[i]=iexp_pt(-up_mul(v,o->wchi)); }
            if(fo) for(int k=0;k<NV;k++){ ya[i][k]=up_mul(v,o->a[k]); yb[i][k]=up_mul(v,o->b[k]); ea[i][k]=iexp_pt(ya[i][k]); eb[i][k]=iexp_pt(yb[i][k]); }
            if(se){ for(int k=0;k<NV;k++){ yi[i][k]=imul(ip(v),ip(-o->ah[k])); ey[i][k].lo=iexp_pt(yi[i][k].lo).lo; ey[i][k].hi=iexp_pt(yi[i][k].hi).hi; }
                    vq[i]=up_mul(v,o->Qb); eq[i]=iexp_pt(vq[i]); } }
        else { el[i]=isq_pos(el[i]);
            if(k1){ ec[i]=isq_pos(ec[i]); }
            if(cut){ eh[i]=isq_pos(eh[i]); ecl[i]=isq_pos(ecl[i]); }
            if(fo) for(int k=0;k<NV;k++){ ya[i][k]=2*ya[i][k]; yb[i][k]=2*yb[i][k]; ea[i][k]=isq_pos(ea[i][k]); eb[i][k]=isq_pos(eb[i][k]); }
            if(se){ for(int k=0;k<NV;k++){ yi[i][k]=iscale(yi[i][k],2.0); ey[i][k]=isq_pos(ey[i][k]); } vq[i]=2*vq[i]; eq[i]=isq_pos(eq[i]); } }
        double val=up_mul(share,el[i].hi);
        if(k1 && val>1e-13){ double full=INFINITY;
            if(se && vq[i]<2.0){ Mom M[NV]; double P=ec[i].hi; I t=ip(0.0);
                for(int k=0;k<NV;k++){ moments(yi[i][k],ey[i][k],&M[k]); P=up_mul(P,M[k].m0.hi);
                    t=iadd(t,isub(imul(o->hd[k],M[k].mu2),iscale(M[k].nu,o->rh[k]))); }
                for(int k=0;k<NV;k++) for(int l=k+1;l<NV;l++) t=iadd(t,isub(imul(o->hm[k][l],imul(M[k].mu1,M[l].mu1)),iscale(imul(M[k].nu,M[l].nu),o->hr[k][l])));
                double R=up_mul(up_mul(0.5,up_mul(vq[i],vq[i])),eq[i].hi);
                double br=up_add(up_add(1.0,R),-dn_mul(v,t.lo));
                full=up_mul(P,br); }
            if(!se || !(vq[i]<0.3)){ double f1=ec[i].hi;
                for(int k=0;k<NV;k++) f1=up_mul(f1,up_mul(0.5,up_add(phi_up(ya[i][k],ea[i][k]),phi_up(yb[i][k],eb[i][k]))));
                if(f1<full) full=f1; }
            double v2=full;
            if(cut){ double c;
                if(use_fkg){ double G=ecl[i].lo, Nmax=ec[i].hi;
                    for(int k=0;k<NV;k++){ I ia=idiv(ip(1.0),ea[i][k]), ib=idiv(ip(1.0),eb[i][k]);                      /* e^(-v a_k), e^(-v b_k) */
                        int good= o->sgn[k]==0 || (o->sgn[k]>0? o->b[k]<=0 : o->a[k]<=0);
                        double nmin= fmin(ia.lo,ib.lo), nmean=dn_mul(0.5,dn_add(phi_lo(-ya[i][k],ia),phi_lo(-yb[i][k],ib)));
                        G=dn_mul(G, good? nmean : nmin); Nmax=up_mul(Nmax,fmax(ea[i][k].hi,eb[i][k].hi)); }
                    c=dn_add(dn_mul(o->out,G),-up_mul(o->rm1,Nmax)); double c0=dn_mul(dn_add(o->out,-o->rm1),eh[i].lo); if(!(c>c0)) c=c0; }
                else c=dn_mul(dn_add(o->out,-o->rm1),eh[i].lo);
                dbg_cut=c; if(c>0) v2=up_add(full,-c); }
            if(v2<val) val=v2; if(val<0) val=0; }
        sum[j]=up_add(sum[j],up_mul(o->vol,val)); } }

/* a cell with two forms: both bound the same integral, the smaller value counts for every size */
static void cell_add2(const OC* o,const OC* o2,int j0,int ns,double* sum){ if(o2->kind!=1 || ns>160){ cell_add(o,j0,ns,sum); return; }
    double t1[160], t2[160]; for(int j=0;j<ns;j++) t1[j]=t2[j]=0; cell_add(o,j0,ns,t1); cell_add(o2,j0,ns,t2);
    for(int j=0;j<ns;j++) sum[j]=up_add(sum[j],fmin(t1[j],t2[j])); }

/* ---------- Lemma V of the SPEC: lower bound of the integral over v of v^(3/2) exp(-v xbar(v)) from the table x_j >= xbar(v_j) ---------- */
static double lemma_v(int j0,int ns,const double* x_,int K){ double x[NSMAX]; double tot=0;
    for(int j=0;j<ns;j++){ x[j]=x_[j]; if(j>0 && x[j-1]<x[j]) x[j]=x[j-1]; }                  /* step 1: nonincreasing */
    for(int j=0;j+1<ns;j++){ double va=vsize(j0+j), vb=vsize(j0+j+1); I len=isub(ip(vb),ip(va)), D=isub(ip(x[j]),ip(x[j+1]));   /* D >= 0 */
        double u=va;
        for(int i=1;i<=K;i++){ double w= i==K? vb : va+(vb-va)*((double)i/K); if(!(w>u)) continue;
            I m=iscale(iadd(ip(u),ip(w)),0.5), t=idiv(isub(m,ip(va)),len), c=isub(ip(x[j]),imul(D,t));
            double ex=up_mul(m.hi,c.hi); if(c.hi<0) ex=0;
            double r=sqrt(sqrt(dn_mul(u,w))), p=dn_mul(dn_mul(r,r),r);                          /* (u w)^(3/4) from below */
            tot=dn_add(tot,dn_mul(dn_mul(dn_add(w,-u),p),iexp_pt(-ex).lo)); u=w; } }
    return tot; }

/* Option O5 of the SPEC (revision d), the form with the left value. Q_j >= Q2bar(v_j), Q2bar nonincreasing with a convex
   logarithm (a mixture of exp(-v x)). The list is made nonincreasing. On [v_j, v_(j+1)], at th = k/K (K a power of 2):
   Q2bar <= g_k = Q_j^(1 - th) Q_(j+1)^th, found by square roots rounded up between two neighbours (each such value is an upper
   bound at its place, by the convexity again). The parts are [u_k, u_(k+1)] with u_k rounded UP from the place of th = k/K,
   so Q2bar <= g_k on the part; there the integrand is >= v^(3/2) exp(-v (Ab + g_k)), which has a concave logarithm, so the
   part counts (w - u) (u w)^(3/4) exp(-m (Ab + g_k)), m = (u + w)/2. */
#define O5KMAX 256
static double lemma_v5(int j0,int ns,double Ab,const double* Q_,int K){ double Q[NSMAX], g[O5KMAX+1]; double tot=0; if(K>O5KMAX) K=O5KMAX;
    for(int j=0;j<ns;j++){ Q[j]=Q_[j]; if(j>0 && Q[j-1]<Q[j]) Q[j]=Q[j-1]; if(!(Q[j]>=0)) return 0; }
    for(int j=0;j+1<ns;j++){ double va=vsize(j0+j), vb=vsize(j0+j+1), len=up_add(vb,-va); g[0]=Q[j]; g[K]=Q[j+1];
        for(int st=K;st>1;st/=2) for(int k=st/2;k<K;k+=st){ double pr=up_mul(g[k-st/2],g[k+st/2]); g[k]= pr>0? nextafter(sqrt(pr),INFINITY) : 0; if(g[k]>g[k-st/2]) g[k]=g[k-st/2]; }
        double u=va;
        for(int k=0;k<K;k++){ double w= k==K-1? vb : up_add(va,up_mul(len,(double)(k+1)/K)); if(w>vb) w=vb; if(!(w>u)){ continue; }
            double m=up_mul(0.5,up_add(u,w)), ex=up_mul(m,up_add(Ab,g[k]));
            double r=sqrt(sqrt(dn_mul(u,w))), p=dn_mul(dn_mul(r,r),r);
            tot=dn_add(tot,dn_mul(dn_mul(dn_add(w,-u),p),iexp_pt(-ex).lo)); u=w; } }
    return tot; }
static int O5_K=256;

typedef struct FP_ { double Y[3], c[3], s[3], R[3], t[3], d[3], ux[3], uy[3], rho, delta, sp; int inW; } FP;
/* ---------- one box b: Abar, the sums over the cells, I3 and I0 ---------- */
typedef struct { double I3, I0, Abar, Ac, mb, xhi, V, V4; int j0, ns; long cells, counted, interior, plain; double S[NSMAX], X[NSMAX]; double secs; int bad; } BR;
static double WIN_LO=0.05, WIN_HI=16.0;            /* the window of sizes: WIN_LO/xhi <= v_j <= WIN_HI/Abar (a choice) */
static int LV_K=4;
static int diag_j=-100000, diag_n=64; static const Box* diag_b; static unsigned long long diag_seed=99; static double diag_bd[7], diag_tr[7], diag_w[7]; static long diag_ct[7], diag_l[7];
static double fl_point(const double* p,struct FP_* f,int withq); static double urand(unsigned long long* s);
static void rec_q(const G3* G,double x0,double x1,double y0,double y1,int depth,int qd,BR* R){ OC o, o2; qcell(G,x0,x1,y0,y1,&o,&o2); R->cells++;
    if(o.kind==0) return;
    if(!o.interior && depth<qd){ double xm=x0+0.5*(x1-x0), ym=y0+0.5*(y1-y0);
        if(xm>x0 && xm<x1 && ym>y0 && ym<y1){ rec_q(G,x0,xm,y0,ym,depth+1,qd,R); rec_q(G,xm,x1,y0,ym,depth+1,qd,R); rec_q(G,x0,xm,ym,y1,depth+1,qd,R); rec_q(G,xm,x1,ym,y1,depth+1,qd,R); return; } }
    R->counted++; if(o.interior) R->interior++; if(o.kind==2) R->plain++;
    cell_add2(&o,&o2,R->j0,R->ns,R->S);
    if(diag_j>-1000){ /* test output: bound and sampled value of the cell at one size, by class */
        int cl= o.kind==2? 6 : (o.interior? 0:3)+(o.sec? 0:o.cause); if(o.kind==1){ double W=0; for(int k=0;k<NV;k++) W+=0.5*(o.a[k]+o.b[k]); diag_w[cl]+=W; } double one=0; cell_add2(&o,&o2,diag_j,1,&one); if(o2.kind==1) diag_l[cl]++; double v=vsize(diag_j), acc=0; int n=diag_n;
        double sl=dn_mul(0.5,dn_mul(diag_b->s0,diag_b->s0)), sh=up_mul(0.5,up_mul(diag_b->s1,diag_b->s1));
        for(int t=0;t<n;t++){ double q[5]={x0+(x1-x0)*urand(&diag_seed),y0+(y1-y0)*urand(&diag_seed),sqrt(2*(sl+(sh-sl)*urand(&diag_seed))),diag_b->p0+(diag_b->p1-diag_b->p0)*urand(&diag_seed),diag_b->t0+(diag_b->t1-diag_b->t0)*urand(&diag_seed)};
            FP f; double w=fl_point(q,&f,1); if(f.inW) acc+=exp(-v*w); }
        diag_bd[cl]+=one; diag_tr[cl]+=acc/n*o.vol; diag_ct[cl]++; } }
static void box_do(const Box* b,double hq,int qd,int dold,BR* R){ struct timespec T0,T1; clock_gettime(CLOCK_MONOTONIC,&T0);
    memset(R,0,sizeof(*R)); iv_fail=0;
    { I thr=dacos(idiv(ip(1.0),iscale(ip(b->s1),2.0)));                                       /* a full box inside the domain (SPEC 2.2) */
      if(!(b->p0>=thr.hi && b->p1<=IPI.lo && b->s0>=1 && b->s1>b->s0 && b->p1>b->p0 && b->t0>=0 && b->t1>b->t0)){ R->bad=1; return; } }
    /* I0, the old term (the geometry without slack, in the variable sigma) */
    { double lo[NV]={0,0,b->s0,b->p0,b->t0}, hi[NV]={0,0,b->s1,b->p1,b->t1}; Acc A={0,0,0,0,dold}; rec_old(lo,hi,0,&A); R->I0=A.sum; }
    G3 G; g3_build(&G,b);
    R->mb=dn_mul(dn_mul(G.wtrue[2],G.wtrue[3]),G.wtrue[4]);                                  /* the volume of b in (s, phi, tau), from below */
    /* Abar: the mean of A = |union of B(u, s_u)| over b, first order form; or the largest value */
    Cfg C3; J z=jconst(ip(0.0)), one=jconst(ip(1.0));
    C3.X[0]=z; C3.Y[0]=z; C3.X[1]=one; C3.Y[1]=z; C3.X[2]=G.zx; C3.Y[2]=G.zy; for(int u=0;u<3;u++) C3.r[u]=G.su[u]; C3.n=3;
    double Ab=plain_union(&C3,0); if(iv_fail || !(Ab>0)){ R->bad=2; iv_fail=0; return; }
    { I Gr[NV], vc; UJ U;
      if(grad_union(&C3,Gr,&vc,&U)==0){ double t=vc.hi; R->Ac=vc.hi;
          for(int k=2;k<NV;k++){ double lam=imid(Gr[k]), w=fmax(up_add(Gr[k].hi,-lam),up_add(lam,-Gr[k].lo));
              double e=up_add(HH[k],-dn_mul(0.5,G.wtrue[k])); if(e<0) e=0;                    /* |centre of the box - m| <= e, mean |xi| <= HH/2 + e */
              t=up_add(t,up_add(up_mul(w,up_add(up_mul(0.5,HH[k]),e)),up_mul(fabs(lam),e))); }
          if(t<Ab) Ab=t; }
      iv_fail=0; }
    R->Abar=Ab;
    /* the window of sizes */
    Cfg CR=C3; for(int u=0;u<3;u++) CR.r[u]=G.Ru[u];
    double xhi=plain_union(&CR,0); if(iv_fail || !(xhi>=Ab)){ iv_fail=0; xhi=Ab; } R->xhi=xhi;
    int j0=(int)ceil(4*log2(WIN_LO/xhi)), j1=(int)floor(4*log2(WIN_HI/Ab)); if(j1-j0+1>NSMAX) j0=j1-NSMAX+1; if(j1<j0+1){ R->bad=3; return; }
    R->j0=j0; R->ns=j1-j0+1;
    /* the squares of q: a grid over the three discs B(u, R_u+) */
    double xa=INFINITY, xb=-INFINITY, ya=INFINITY, yb=-INFINITY; I cx[3]={ip(0.0),ip(1.0),G.zx.r}, cy[3]={ip(0.0),ip(0.0),G.zy.r};
    for(int u=0;u<3;u++){ double r=G.Ru[u].r.hi; xa=fmin(xa,dn_add(cx[u].lo,-r)); xb=fmax(xb,up_add(cx[u].hi,r)); ya=fmin(ya,dn_add(cy[u].lo,-r)); yb=fmax(yb,up_add(cy[u].hi,r)); }
    int nx=(int)ceil((xb-xa)/hq), ny=(int)ceil((yb-ya)/hq); if(nx<1) nx=1; if(ny<1) ny=1;
    for(int iy=0;iy<ny;iy++){ double y0= iy==0? ya : ya+(yb-ya)*((double)iy/ny), y1= iy==ny-1? yb : ya+(yb-ya)*((double)(iy+1)/ny);
        for(int ix=0;ix<nx;ix++){ double x0= ix==0? xa : xa+(xb-xa)*((double)ix/nx), x1= ix==nx-1? xb : xa+(xb-xa)*((double)(ix+1)/nx);
            rec_q(&G,x0,x1,y0,y1,0,qd,R); } }
    /* Lemma J: x_j = Abar + Sum_j/m_b; Lemma V; I3 = (4 pi^2/3) m_b V */
    for(int j=0;j<R->ns;j++) R->X[j]=up_add(Ab,up_div(R->S[j],R->mb));
    R->V=lemma_v(R->j0,R->ns,R->X,LV_K);
    if(O5_K>0){ double Qb[NSMAX]; for(int j=0;j<R->ns;j++) Qb[j]=up_div(R->S[j],R->mb); double V5=lemma_v5(R->j0,R->ns,Ab,Qb,O5_K); R->V4=R->V; if(V5>R->V) R->V=V5; }
    R->I3=dn_mul(dn_div(dn_mul(4.0,dn_mul(IPI.lo,IPI.lo)),3.0),dn_mul(R->mb,R->V));
    clock_gettime(CLOCK_MONOTONIC,&T1); R->secs=(T1.tv_sec-T0.tv_sec)+1e-9*(T1.tv_nsec-T0.tv_nsec); }

/* ====================== tests (floats, no bound) and the run ====================== */
/* everything of SPEC_ORD section 1 at the point p = (q_1, q_2, sigma, phi, tau) in plain doubles; returns omega- (0 if rho <= 0) */
static double fl_point(const double* p,FP* f,int withq){ const double a=0.85, b0=0.5; double sg=p[2], ph=p[3], tau=p[4];
    double Yz=fmin((1+a)*sg/2-a/2,(1+b0)*sg/2), r[3]={1,1,sg}; f->sp=sqrt(1+sg*sg-2*sg*cos(ph));
    f->Y[0]=1+Yz-f->sp; f->Y[1]=1+Yz-sg; f->Y[2]=Yz; f->ux[0]=0; f->uy[0]=0; f->ux[1]=1; f->uy[1]=0; f->ux[2]=sg*cos(ph); f->uy[2]=sg*sin(ph);
    for(int u=0;u<3;u++){ f->c[u]=2*(f->Y[u]+tau); f->s[u]=fmax(sg,f->c[u]); f->R[u]=fmax(f->s[u],fmin(f->c[u]/(1-b0),(f->c[u]-a*r[u])/(1-a))); }
    if(!withq) return 0;
    double g=INFINITY, H=INFINITY, de=INFINITY; int in=0;
    for(int u=0;u<3;u++){ double d=hypot(p[0]-f->ux[u],p[1]-f->uy[u]); f->d[u]=d; if(d<f->s[u]) in=1; g=fmin(g,d-f->Y[u]); H=fmin(H,d-a*r[u]); de=fmin(de,d); }
    double rho=fmax(2*(g-tau)/(1+b0),(2*(g-tau)-H)/a); f->rho=rho; f->delta=de; f->inW= !in && rho<de;
    for(int u=0;u<3;u++) f->t[u]=fmax(f->s[u],f->Y[u]+tau+(1+b0)*rho/2);
    if(!(rho>0)) return 0;
    Disc X={p[0],p[1],rho}, A[3]; for(int u=0;u<3;u++){ A[u].x=f->ux[u]; A[u].y=f->uy[u]; A[u].r=f->t[u]; }
    I w=disc_minus(&X,A,3); return 0.5*(w.lo+w.hi); }
static double fl_A(const double* p){ FP f; fl_point(p,&f,0); Disc A[3]; for(int u=0;u<3;u++){ A[u].x=f.ux[u]; A[u].y=f.uy[u]; A[u].r=f.s[u]; } I w=disc_union(A,3); return 0.5*(w.lo+w.hi); }
static double fl_E0(const double* p){ const double a=0.85; double sg=p[2], tau=p[4], Yz=fmin(1.85*sg/2-a/2,0.75*sg), Y[3]={0.5,0.5,Yz}, r[3]={1,1,sg}; Disc A[3];
    for(int u=0;u<3;u++){ double c=2*(Y[u]+tau), s=fmax(sg,c); A[u].r=fmax(s,fmin(2*c,(c-a*r[u])/0.15)); } A[0].x=A[0].y=A[1].y=0; A[1].x=1; A[2].x=sg*cos(p[3]); A[2].y=sg*sin(p[3]);
    I w=disc_union(A,3); return 0.5*(w.lo+w.hi); }
/* the arcs of Lemma D' by brute force: L[i] = r_i |set_i|, N[i] = r_i int (cos, sin); i = 0, 1, 2: Psi_u, i = 3: Phi_q */
static void fl_arcs(const double* p,const FP* f,int M,double* L,double* Nx,double* Ny){ double cx[4]={f->ux[0],f->ux[1],f->ux[2],p[0]}, cy[4]={f->uy[0],f->uy[1],f->uy[2],p[1]}, r[4]={f->t[0],f->t[1],f->t[2],f->rho};
    for(int i=0;i<4;i++){ double s1=0, sc=0, ss=0;
        for(int m=0;m<M;m++){ double th=2*M_PI*(m+0.5)/M, x=cx[i]+r[i]*cos(th), y=cy[i]+r[i]*sin(th); int ok=1;
            for(int j=0;j<3 && ok;j++){ if(j==i) continue; if(hypot(x-cx[j],y-cy[j])<r[j]) ok=0; }
            if(ok && i<3 && !(hypot(x-cx[3],y-cy[3])<r[3])) ok=0;
            if(ok){ s1+=1; sc+=cos(th); ss+=sin(th); } }
        double w=2*M_PI/M*r[i]; L[i]=s1*w; Nx[i]=sc*w; Ny[i]=ss*w; } }
static double urand(unsigned long long* s){ *s=*s*6364136223846793005ULL+1442695040888963407ULL; return (double)((*s>>11)&((1ULL<<53)-1))/9007199254740992.0; }
static void rand_point(unsigned long long* s,double* p){ FP f; for(;;){ p[2]=1.02+2.5*urand(s)*urand(s); p[4]=0.01+1.5*urand(s)*urand(s);
        double t0=acos(1/(2*p[2])); p[3]=t0+0.02+(M_PI-t0-0.04)*urand(s); fl_point(p,&f,0);
        double R=fmax(f.R[0],fmax(f.R[1],f.R[2]))+p[2]+1; p[0]=-R+(2*R+1)*urand(s); p[1]=-R+2*R*urand(s);
        fl_point(p,&f,1); if(f.inW) return; } }
static void cfg4(const G3* G,const GQ* Q,Cfg* C){ J z=jconst(ip(0.0)), one=jconst(ip(1.0));
    C->X[0]=z; C->Y[0]=z; C->X[1]=one; C->Y[1]=z; C->X[2]=G->zx; C->Y[2]=G->zy; C->X[3]=Q->x; C->Y[3]=Q->y; for(int u=0;u<3;u++) C->r[u]=Q->t[u]; C->r[3]=Q->rho; C->n=4; }
static long checks=0, miss=0;
#define INS(iv,val,tol,what) do{ checks++; if(!((iv).lo-(tol)<=(val) && (val)<=(iv).hi+(tol))){ miss++; if(miss<40) printf("  MISS %s: [%.9f, %.9f] against %.9f\n",what,(iv).lo,(iv).hi,(double)(val)); } }while(0)
static void box_round(Box* b,const double* p,double hs,double hp,double ht){ b->s0=p[2]-hs; b->s1=p[2]+hs; b->p0=p[3]-hp; b->p1=p[3]+hp; b->t0=p[4]-ht; b->t1=p[4]+ht; if(b->t0<0) b->t0=0; }

static unsigned fnv1a(const char* p,size_t n){ unsigned h=2166136261u; for(size_t i=0;i<n;i++){ h^=(unsigned char)p[i]; h*=16777619u; } return h; }
int main(int argc,char** argv){ iv_init(); consts(); ASTAR=idiv(ip(17.0),ip(7.0)); const char* mode= argc>1? argv[1]:"";
    if(!strcmp(mode,"expt")){ /* iexp against the library, and phi */
        unsigned long long s=11; double worst=0; long bad=0; int n= argc>2? atoi(argv[2]):200000;
        for(int i=0;i<n;i++){ double x=-60+120*urand(&s); if(i%3==0) x*=0.01; if(i%7==0) x*=10; I e=iexp_pt(x); double l=exp(x);
            if(!(e.lo<=l*(1+4e-16) && l*(1-4e-16)<=e.hi) || !(e.lo<=e.hi)) bad++; double w=(e.hi-e.lo)/l; if(w>worst) worst=w;
            if(fabs(x)<30){ double ph= x!=0? expm1(x)/x : 1, pu=phi_up(x,e); if(!(pu>=ph*(1-1e-15)) || pu>ph*(1+1e-9)+1e-300) bad++; } }
        printf("expt: %d points, outside %ld, largest relative width %.3g\n",n,bad,worst); return bad!=0; }
    if(!strcmp(mode,"lemv")){ /* Lemma V against a fine numerical integral for made-up convex tables x(v) = A + sum c_i exp(-v w_i) */
        unsigned long long s=5; int n= argc>2? atoi(argv[2]):200; double worst_lo=1, worst_hi=0, w5_lo=1, w5_hi=0; long bad=0;
        for(int it=0;it<n;it++){ double A=5+40*urand(&s), c[4], w[4]; for(int i=0;i<4;i++){ c[i]=3*A*urand(&s); w[i]=A*(0.05+2*urand(&s)*urand(&s)); }
            double xh=A; for(int i=0;i<4;i++) xh+=c[i]; int j0=(int)ceil(4*log2(WIN_LO/xh)), j1=(int)floor(4*log2(WIN_HI/A)), ns=j1-j0+1; if(ns>NSMAX){ j0=j1-NSMAX+1; ns=NSMAX; }
            double x[NSMAX]; for(int j=0;j<ns;j++){ double v=vsize(j0+j); x[j]=A; for(int i=0;i<4;i++) x[j]+=c[i]*exp(-v*w[i]); x[j]*=1+1e-12; }
            double fine=0, va=vsize(j0), vb=vsize(j0+ns-1); int M=200000; double lr=log(vb/va)/M;
            for(int m=0;m<M;m++){ double v=va*exp((m+0.5)*lr), xx=A; for(int i=0;i<4;i++) xx+=c[i]*exp(-v*w[i]); fine+=pow(v,2.5)*exp(-v*xx)*lr; }
            { double Qq[NSMAX]; for(int j=0;j<ns;j++) Qq[j]=x[j]-A*(1-1e-13); for(int K=4;K<=256;K*=4){ double l5=lemma_v5(j0,ns,A,Qq,K), r=l5/fine; if(r>1+1e-9){ bad++; printf("  ABOVE (O5): K %d ratio %.9f\n",K,r); }
                if(K==64){ if(r<w5_lo) w5_lo=r; if(r>w5_hi) w5_hi=r; } } }
            for(int K=1;K<=4;K*=2){ double lv=lemma_v(j0,ns,x,K), r=lv/fine; if(r>1+1e-9){ bad++; printf("  ABOVE: K %d ratio %.9f\n",K,r); }
                if(K==4){ if(r<worst_lo) worst_lo=r; if(r>worst_hi) worst_hi=r; } } }
        printf("lemv: %d tables, above the integral %ld, ratio with K = 4 between %.6f and %.6f; option O5 with 64 parts between %.6f and %.6f\n",n,bad,worst_lo,worst_hi,w5_lo,w5_hi); return bad!=0; }
    if(!strcmp(mode,"spec")){ /* the float values of SPEC_ORD 8.1 */
        static const double P[5][3]={{1.3,2.0,0.2},{2.0,1.5,0.5},{1.05,3.0,0.05},{1.1,1.3,0.1},{3.0,2.2,1.0}};
        static const double TY[5][3]={{-0.164659,0.4775,0.7775},{0.253123,0.425,1.425},{-0.498618,0.49625,0.54625},{0.319118,0.4925,0.5925},{-0.428452,0.25,2.25}};
        static const double TC[5][3]={{0.070682,1.355,1.955},{1.506245,1.85,3.85},{-0.897236,1.0925,1.1925},{0.838235,1.185,1.385},{1.143097,2.5,6.5}};
        static const double TS[5][3]={{1.3,1.355,1.955},{2,2,3.85},{1.05,1.0925,1.1925},{1.1,1.185,1.385},{3,3,6.5}};
        static const double TR[5][3]={{1.3,2.71,3.91},{3.012491,3.7,7.7},{1.05,1.616667,2},{1.1,2.233333,2.77},{3,5,13}};
        static const double TA[5]={15.76241847,47.39049275,8.46233112,9.41958717,133.05876695};
        double h=1e-9;
        for(int i=0;i<5;i++){ double p[5]={0,0,P[i][0],P[i][1],P[i][2]}; Box b; box_round(&b,p,h,h,h); G3 G; g3_build(&G,&b);
            for(int u=0;u<3;u++){ INS(G.Y[u].r,TY[i][u],1e-6,"Y_u"); INS(G.c[u].r,TC[i][u],1e-6,"c_u"); INS(G.su[u].r,TS[i][u],1e-6,"s_u"); INS(G.Ru[u].r,TR[i][u],1e-6,"R_u"); }
            Cfg C3; J z=jconst(ip(0.0)), one=jconst(ip(1.0)); C3.X[0]=z; C3.Y[0]=z; C3.X[1]=one; C3.Y[1]=z; C3.X[2]=G.zx; C3.Y[2]=G.zy; for(int u=0;u<3;u++) C3.r[u]=G.su[u]; C3.n=3;
            I Gr[NV], vc; UJ U; if(grad_union(&C3,Gr,&vc,&U)){ miss++; printf("  no enclosure of A at point %d\n",i+1); } else INS(vc,TA[i],2e-7,"A");
            I pl={plain_union(&C3,1),plain_union(&C3,0)}; INS(pl,TA[i],1e-6,"A (plain)"); INS(pl,fl_A(p),1e-6,"A (float)"); }
        static const double X[4][5]={{1.3,2.0,0.2,0.6,-1.8},{2.0,1.5,0.5,0.6,-3.6},{1.05,3.0,0.05,1.9,-0.8},{1.1,1.3,0.1,1.5,-1.2}};
        static const double Trho[4]={1.575187,3.596205,1.131364,1.135294};
        static const double Tt[4][3]={{1.3,1.858890,2.158890},{3.450277,3.622154,4.622154},{1.05,1.394773,1.444773},{1.270588,1.443971,1.543971}};
        static const double Tom[4]={4.51654537,23.58028381,1.95858562,2.06159962};
        static const double Tarc[4][4]={{0.344466,1.498927,0,3.857085},{0.864530,1.239097,0,3.963559},{0,1.779099,0,3.725779},{0,1.694059,0,3.756885}};
        static const double Tgr[4][5]={{0.176471,0,-2.352941,-0.255212,-1.148455},{0.1,0,-1.333333,-0.147242,-1.325178},{0.176471,0,-2.352941,0.879305,-0.781605},{0.176471,0,-2.352941,0.452489,-1.085973}};
        static const double Tgo[4][5]={{0.464559,0,-12.164867,-1.445472,-7.497280},{1.092169,2.739930,-19.005028,-1.288037,-18.056886},{0.601543,0,-8.020575,3.689552,-3.279601},{0.612382,0,-8.165091,1.932093,-4.637023}};
        h=1e-8;
        for(int i=0;i<4;i++){ double p[5]={X[i][3],X[i][4],X[i][0],X[i][1],X[i][2]}; Box b; box_round(&b,p,h,h,h); G3 G; g3_build(&G,&b); GQ Q;
            if(!gq_build(&G,&Q,p[0]-h,p[0]+h,p[1]-h,p[1]+h)){ miss++; printf("  place %d dropped\n",i+1); continue; }
            INS(Q.rho.r,Trho[i],2e-6,"rho"); for(int u=0;u<3;u++) INS(Q.t[u].r,Tt[i][u],2e-6,"t_u");
            /* the table has the derivatives by (sigma, phi, tau, q_1, q_2); here: index 2 is s = sigma^2/2, d/dsigma = sigma d/ds */
            I gs=imul(Q.rho.g[2],G.sg.r); INS(gs,Tgr[i][0],2e-6,"d rho/d sigma"); INS(Q.rho.g[3],Tgr[i][1],2e-6,"d rho/d phi"); INS(Q.rho.g[4],Tgr[i][2],2e-6,"d rho/d tau");
            INS(Q.rho.g[0],Tgr[i][3],2e-6,"d rho/d q1"); INS(Q.rho.g[1],Tgr[i][4],2e-6,"d rho/d q2");
            Cfg C; cfg4(&G,&Q,&C); I Gr[NV], wc; UJ U;
            if(grad_omega(&C,Gr,&wc,&U)){ miss++; printf("  no enclosure at place %d\n",i+1); continue; }
            INS(wc,Tom[i],2e-7,"omega-"); I wf=omega_fat(&C,0); INS(wf,Tom[i],1e-5,"omega- (fat discs)");
            for(int c=0;c<4;c++){ I a=idiv(dbg_L[c],C.r[c].r); INS(a,Tarc[i][c],2e-6,"arc"); }
            I g2=imul(Gr[2],G.sg.r); INS(g2,Tgo[i][0],3e-6,"d omega/d sigma"); INS(Gr[3],Tgo[i][1],3e-6,"d omega/d phi"); INS(Gr[4],Tgo[i][2],3e-6,"d omega/d tau");
            INS(Gr[0],Tgo[i][3],3e-6,"d omega/d q1"); INS(Gr[1],Tgo[i][4],3e-6,"d omega/d q2");
            FP f; double w=fl_point(p,&f,1); checks++; if(fabs(w-Tom[i])>1e-7 || !f.inW){ miss++; printf("  float omega at place %d: %.9f\n",i+1,w); } }
        printf("spec: %ld checks, %ld misses\n",checks,miss); return miss!=0; }
    if(!strcmp(mode,"fd")){ /* at random places of W: omega-, its gradient (central differences) and the arcs (brute force) against a tiny cell */
        int n= argc>2? atoi(argv[2]):300; unsigned long long s= argc>3? strtoull(argv[3],0,10):1; double h=1e-7, st=2e-5, worst=0, worstw=0; long nojet=0, kinks=0;
        for(int it=0;it<n;it++){ double p[5]; rand_point(&s,p); Box b; box_round(&b,p,h,h,h); G3 G; g3_build(&G,&b); GQ Q;
            if(!gq_build(&G,&Q,p[0]-h,p[0]+h,p[1]-h,p[1]+h)){ continue; }
            Cfg C; cfg4(&G,&Q,&C); I Gr[NV], wc; UJ U; if(!(Q.rho.r.lo>0) || grad_omega(&C,Gr,&wc,&U)){ nojet++; continue; }
            FP f; double w=fl_point(p,&f,1); INS(wc,w,1e-7,"omega-"); double e=fmax(wc.lo-w,w-wc.hi); if(e>worstw) worstw=e;
            double L[4],Nx[4],Ny[4]; fl_arcs(p,&f,20000,L,Nx,Ny);
            for(int c=0;c<4;c++){ double tol=2e-3*C.r[c].r.hi; INS(dbg_L[c],L[c],tol,"L"); INS(dbg_Nx[c],Nx[c],tol,"N_x"); INS(dbg_Ny[c],Ny[c],tol,"N_y"); }
            /* at a kink the two one-sided differences differ: such places are left out of the comparison of the gradient */
            static const int map[5]={0,1,2,3,4}; int kink=0; double fd[5];
            for(int k=0;k<5;k++){ double pp[5], pm[5]; for(int j=0;j<5;j++){ pp[j]=pm[j]=p[j]; } pp[map[k]]+=st; pm[map[k]]-=st; FP f2; double wp=fl_point(pp,&f2,1), wm=fl_point(pm,&f2,1);
                double d1=(wp-w)/st, d2=(w-wm)/st; if(fabs(d1-d2)>2e-3*(1+fabs(d1))) kink=1; fd[k]=(wp-wm)/(2*st); }
            if(kink){ kinks++; continue; }
            for(int k=0;k<5;k++){ I g=Gr[k]; if(k==2) g=imul(g,G.sg.r); INS(g,fd[k],2e-4*(1+fabs(fd[k])),"gradient"); double e2=fmax(g.lo-fd[k],fd[k]-g.hi); if(e2>worst) worst=e2; } }
        printf("fd: %d places, %ld checks, %ld misses; no enclosure at %ld, kinks at %ld; largest distance: value %.3g, gradient %.3g\n",n,checks,miss,nojet,kinks,worstw,worst); return miss!=0; }
    if(getenv("ORD_NOFKG")) use_fkg=0; if(getenv("ORD_NOSEC")) use_sec=0; if(getenv("ORD_NODR")) use_dr=0; if(getenv("ORD_O5")) O5_K=atoi(getenv("ORD_O5")); if(getenv("ORD_NOLENS")) use_lens=0; if(getenv("ORD_LENS")) LENS_MAX=atof(getenv("ORD_LENS")); if(getenv("ORD_LENS2")) LENS_SMALL=atof(getenv("ORD_LENS2"));      /* tests only */
    if(!strcmp(mode,"mom")){ /* the moments of the tilted form against a numerical integral (Simpson, 20000 parts, long double) */
        int n= argc>2? atoi(argv[2]):2000; unsigned long long s=5; long bad=0; double wmax=0;
        for(int it=0;it<n;it++){ double y=(urand(&s)*2-1)*(it%3==0? 0.3 : (it%3==1? 3 : 40)); if(it<8) y=(it-4)*0.25*(1+1e-16); double wd=urand(&s)<0.5? 0 : 1e-6*fabs(y);
            I yi={y-wd,y+wd}, E={iexp_pt(yi.lo).lo,iexp_pt(yi.hi).hi}; Mom M; moments(yi,E,&M);
            for(int e=0;e<2;e++){ long double yy= e? yi.hi:yi.lo, I0=0,I1=0,I2=0,I3=0; int N=20000;
                for(int i=0;i<=N;i++){ long double x=-1+2.0L*i/N, w=(i==0||i==N)? 1 : (i&1? 4:2), f=expl(yy*(x-(yy>0?1:-1))); I0+=w*f; I1+=w*f*x; I2+=w*f*x*x; I3+=w*f*fabsl(x); }
                long double sc=expl(yy*(yy>0?1:-1))*(2.0L/N/3)/2, m0=I0*sc, m1=I1/I0, m2=I2/I0, nu=I3/I0;
                /* Simpson's error for |x| (a kink at the middle node i = N/2: none, the node is a panel end) */
                #define CK(NAME,IV,VAL) { double tol=1e-9*(1+fabs((double)(VAL))); if(!((IV).lo<=(VAL)+tol && (VAL)-tol<=(IV).hi)){ bad++; if(bad<20) printf("  MISS %s: y %.6g: [%.12g, %.12g] against %.12Lg\n",NAME,(double)yy,(IV).lo,(IV).hi,(long double)(VAL)); } double w_=((IV).hi-(IV).lo)/(1+fabs((double)(VAL))); if(wd==0 && w_>wmax) wmax=w_; }
                CK("m0",M.m0,m0) CK("mu1",M.mu1,m1) CK("mu2",M.mu2,m2) CK("nu",M.nu,nu)
                #undef CK
            } }
        printf("mom: %d values of y, misses %ld, largest relative width at a point %.3g\n",n,bad,wmax); return bad!=0; }
    if(!strcmp(mode,"cells")){ /* random cells round places of W: every enclosure against sampled points, the cell bound against the sampled mean */
        int n= argc>2? atoi(argv[2]):500; unsigned long long s= argc>3? strtoull(argv[3],0,10):1; double hrel= argc>4? atof(argv[4]):0.05; int npt= argc>5? atoi(argv[5]):400;
        long wrong=0, k1=0, k2=0, edge=0, nint=0, nf3=0, ncut=0, nl2=0; double cutb=0, cutm=0; double wsum=0, tsum=0, f3max=0; long sth[4][4]={{0}}; double sb[3]={0,0,0}, sm[3]={0,0,0}, sbi[3]={0,0,0}, smi[3]={0,0,0};
        for(int it=0;it<n;it++){ double p[5]; rand_point(&s,p); double sz=p[2]+2*p[4], hh=0.5*hrel*sz*(0.5+urand(&s));
            Box b; box_round(&b,p,hh,hh/p[2],hh/2); if(b.s0<=1.0001) b.s0=1.0001; { double t0=acos(1/(2*b.s1))+1e-9; if(b.p0<t0) b.p0=t0; if(b.p1>3.1415926) b.p1=3.1415926; if(!(b.p1>b.p0)) continue; }
            G3 G; g3_build(&G,&b); double x0=p[0]-hh, x1=p[0]+hh, y0=p[1]-hh, y1=p[1]+hh; GQ Q; OC o, o2; qcell(&G,x0,x1,y0,y1,&o,&o2);
            double lo5[5]={x0,y0,b.s0,b.p0,b.t0}, hi5[5]={x1,y1,b.s1,b.p1,b.t1}, m5[5]={G.s.c.lo,0,0,0,0};
            int live=gq_build(&G,&Q,x0,x1,y0,y1); Cfg C; if(live) cfg4(&G,&Q,&C);
            I Gr[NV], wc; UJ U; int have= live && Q.rho.ok && Q.rho.r.lo>0 && Q.okd && grad_omega(&C,Gr,&wc,&U)==0;
            m5[0]=imid(ip(x0+0.5*(x1-x0))); (void)m5;
            double cq1=Q.x.c.lo, cq2=Q.y.c.lo, cs=G.s.c.lo, cp=b.p0+0.5*(b.p1-b.p0), ct=b.t0+0.5*(b.t1-b.t0);
            /* three sizes: v omega-(centre) about 0.5, 2, 6 */
            double sums[3]={0,0,0}, cuts[2][3]={{0}}, aout[3]={0,0,0}, aout2[3]={0,0,0}; int jv[3]; { double pc[5]={cq1,cq2,sqrt(2*cs),cp,ct}; FP fc; double wcn=fl_point(pc,&fc,1); if(!(wcn>1e-3)) wcn=1e-3;
                static const double tg[3]={0.5,2,6}; for(int a=0;a<3;a++){ jv[a]=(int)floor(4*log2(tg[a]/wcn)+0.5); if(o.kind) cell_add2(&o,&o2,jv[a],1,&sums[a]); for(int fo=0;fo<2;fo++){ const OC* oo= fo? &o2:&o; double dm=0; dbg_cut=0; if(oo->kind==1) cell_add(oo,jv[a],1,&dm); cuts[fo][a]=dbg_cut; } } }
            if(o.kind==1){ double W=0, T=0; for(int k=0;k<5;k++){ W+=0.5*(o.a[k]+o.b[k]); T+=0.5*fabs(o.b[k]-o.a[k]); } wsum+=W; tsum+=T; }
            double acc[3]={0,0,0}, acc2[3]={0,0,0}; long nin=0;
            for(int t=0;t<npt;t++){ double q[5]; for(int k=0;k<5;k++){ double u=urand(&s); if(t<32) u=(t>>k)&1; q[k]=lo5[k]+(hi5[k]-lo5[k])*u; }
                /* uniform in s = sigma^2/2 */ { double sl=0.5*b.s0*b.s0, sh=0.5*b.s1*b.s1, u= t<32? (double)((t>>2)&1) : urand(&s); q[2]=sqrt(2*(sl+(sh-sl)*u)); if(q[2]<b.s0) q[2]=b.s0; if(q[2]>b.s1) q[2]=b.s1; }
                FP f; double w=fl_point(q,&f,1);
                if(f.inW){ nin++; if(!live || o.kind==0){ wrong++; if(wrong<20) printf("  WRONG: a place of W in a dropped cell (cell %d)\n",it); continue; }
                    if(!(w>=o.wlow-1e-7)){ wrong++; if(wrong<20) printf("  WRONG: omega %.9f below wlow %.9f (cell %d)\n",w,o.wlow,it); }
                    if(o.kind==1 && !(w<=o.whigh+1e-7)){ wrong++; if(wrong<20) printf("  WRONG: omega %.9f above whigh %.9f\n",w,o.whigh); }
                    for(int a=0;a<3;a++){ double v=vsize(jv[a]), e=exp(-v*w); acc[a]+=e; acc2[a]+=e*e; } }
                if(!f.inW && o.kind==1 && f.rho>0) for(int a=0;a<3;a++){ double e=exp(-vsize(jv[a])*w); aout[a]+=e; aout2[a]+=e*e; }
                if(live){ INS(Q.rho.r,f.rho,1e-9,"rho"); for(int u=0;u<3;u++){ INS(G.Y[u].r,f.Y[u],1e-9,"Y_u"); INS(Q.t[u].r,f.t[u],1e-9,"t_u"); INS(G.su[u].r,f.s[u],1e-9,"s_u"); INS(G.Ru[u].r,f.R[u],1e-9,"R_u"); } }
                if(have && f.rho>0){ /* the lower line of the product form, and the arcs */
                    double xi[5]={q[0]-cq1,q[1]-cq2,0.5*q[2]*q[2]-cs,q[3]-cp,q[4]-ct}, line=wc.lo; xi[3]=q[3]-imid(ip(b.p0+0.5*(b.p1-b.p0))); 
                    for(int k=0;k<5;k++){ double lam=imid(Gr[k]), ww=fmax(Gr[k].hi-lam,lam-Gr[k].lo); line+=lam*xi[k]-ww*fabs(xi[k]); }
                    checks++; if(!(w>=line-1e-7*(1+fabs(w)))){ miss++; if(miss<40) printf("  MISS line: omega %.9f below %.9f (cell %d, state %d%d%d%d)\n",w,line,it,dbg_st[0],dbg_st[1],dbg_st[2],dbg_st[3]); }
                    for(int fo=0;fo<2;fo++){ const OC* oo= fo? &o2:&o; if(oo->kind!=1) continue; OC o=*oo; if(fo) nl2++;
                        /* the lines (F1), (F2) and the second order line (F3) with the numbers that the cell bound uses (both forms) */
                        double x[5], l1=o.wclo, l2=o.wchi; for(int k=0;k<5;k++){ x[k]=xi[k]/HH[k]; l1-= x[k]>0? o.a[k]*x[k] : -o.b[k]*x[k]; l2+= x[k]>0? o.b[k]*x[k] : -o.a[k]*x[k]; }
                        checks+=2; if(!(w>=l1-1e-7*(1+fabs(w)))){ miss++; if(miss<40) printf("  MISS F1: omega %.9f below %.9f (cell %d)\n",w,l1,it); }
                        if(!(w<=l2+1e-7*(1+fabs(w)))){ miss++; if(miss<40) printf("  MISS F2: omega %.9f above %.9f (cell %d)\n",w,l2,it); }
                        if(o.sec){ double l3=o.wclo; for(int k=0;k<5;k++){ l3+=o.ah[k]*x[k]-o.rh[k]*fabs(x[k])+o.hd[k].lo*x[k]*x[k]; for(int l=k+1;l<5;l++) l3+=o.hm[k][l].lo*x[k]*x[l]-o.hr[k][l]*fabs(x[k]*x[l]); }
                            checks++; nf3++; double gap=(w-l3)/(1+fabs(w)); if(gap>f3max) f3max=gap; if(!(gap>=-1e-7)){ miss++; if(miss<40) printf("  MISS F3: omega %.9f below %.9f (cell %d)\n",w,l3,it); } } }
                    if(t<24){ double L[4],Nx[4],Ny[4]; fl_arcs(q,&f,4000,L,Nx,Ny);
                        for(int c=0;c<4;c++){ double tol=6e-3*C.r[c].r.hi; INS(dbg_L[c],L[c],tol,"L"); INS(dbg_Nx[c],Nx[c],tol,"N_x"); INS(dbg_Ny[c],Ny[c],tol,"N_y"); } } } }
            if(have) for(int c=0;c<4;c++) sth[c][dbg_st[c]]++;
            if(o.kind==1) k1++; if(o.kind==2) k2++; if(o.kind && !o.interior) edge++; if(o.kind && o.interior) nint++;
            if(o.kind==1) for(int fo=0;fo<2;fo++) for(int a=0;a<3;a++) if(cuts[fo][a]>0){ double mean=aout[a]/npt, sd=sqrt(fmax(aout2[a]/npt-mean*mean,0)/npt); ncut++; cutb+=cuts[fo][a]*o.vol; cutm+=mean*o.vol;
                if(cuts[fo][a]>mean+5*sd+1e-12){ wrong++; if(wrong<20) printf("  WRONG: cut %.6g above the sampled value %.6g outside W (sd %.2g; cell %d)\n",cuts[fo][a],mean,sd,it); } }
            if(o.kind) for(int a=0;a<3;a++){ double mean=acc[a]/npt, sd=sqrt(fmax(acc2[a]/npt-mean*mean,0)/npt), bd=sums[a]/o.vol;
                if(bd<mean-5*sd-1e-12){ wrong++; if(wrong<20) printf("  WRONG: bound %.6g below the sampled mean %.6g (sd %.2g; cell %d kind %d interior %d out %.4f)\n",bd,mean,sd,it,o.kind,o.interior,o.out); }
                sb[a]+=bd*o.vol; sm[a]+=mean*o.vol; if(o.interior){ sbi[a]+=bd*o.vol; smi[a]+=mean*o.vol; } } }
        printf("cells: %d cells of relative width %.4g (product form %ld, plain %ld; edge %ld, interior %ld), %ld checks, %ld misses, wrong %ld\n",n,hrel,k1,k2,edge,nint,checks,miss,wrong);
        { static const double tg[3]={0.5,2,6}; for(int a=0;a<3;a++) printf("  size with v omega-(centre) about %.1f: bound / sampled mean = %.5f (all cells), %.5f (interior cells)\n",tg[a],sb[a]/sm[a],sbi[a]/smi[a]); }
        printf("  product form cells: sum of w_k h_k / sum of |lambda_k| h_k = %.4f\n",wsum/tsum);
        for(int c=0;c<4;c++) printf("  circle %d: plain %ld, jets %ld, jets with hull %ld, ranges %ld\n",c,sth[c][0],sth[c][1],sth[c][2],sth[c][3]);
        printf("  cuts: %ld compared, sum of the cuts / sum of the sampled values outside W = %.4f\n",ncut,cutb/cutm);
        printf("  second order line: %ld checks, largest relative gap above it %.3g; checks of the form with discs left out: %ld\n",nf3,f3max,nl2);
        printf("  second order cells %ld, first order %ld (box not smooth %ld, cell not smooth %ld, arcs without jets %ld); jet bug count %ld\n",n_sec,n_fo,d_s3,d_sq,d_uh,jet_bug); return (miss!=0 || wrong!=0 || jet_bug!=0); }
    if(!strcmp(mode,"win")){ /* one box: the certified table against a float table */
        if(argc<6){ fprintf(stderr,"win sigma phi tau eta [qd] [nq] [dold]\n"); return 2; }
        double p[5]={0,0,atof(argv[2]),atof(argv[3]),atof(argv[4])}, eta=atof(argv[5]); int qd= argc>6? atoi(argv[6]):0, nq= argc>7? atoi(argv[7]):300, dold= argc>8? atoi(argv[8]):0;
        double sz=p[2]+2*p[4], hh=0.5*eta*sz; Box b; box_round(&b,p,hh,hh/p[2],hh/2); BR R; if(getenv("ORD_DIAG")){ diag_j=atoi(getenv("ORD_DIAG")); diag_b=&b; } box_do(&b,eta*sz,qd,dold,&R);
        printf("  open branches: point of g %ld, point of H %ld, form of rho %ld, t_0 %ld, t_1 %ld, t_z %ld\n",d_w[0],d_w[1],d_w[2],d_w[3],d_w[4],d_w[5]);
        if(diag_j>-1000){ static const char* nm[7]={"interior, second order","interior, kink","interior, arcs no jets","edge, second order","edge, kink","edge, arcs no jets","plain"}; double tb=0, tt=0;
            for(int c=0;c<7;c++){ tb+=diag_bd[c]; tt+=diag_tr[c]; }
            printf("  size v = %.5g, by class: cells, bound, sampled, excess as a share of the whole sampled value\n",vsize(diag_j));
            for(int c=0;c<7;c++) printf("    %-24s %7ld  %.5f  %.5f  %+.4f   mean sum w h %.4f, with a second form %ld\n",nm[c],diag_ct[c],diag_bd[c]/R.mb,diag_tr[c]/R.mb,(diag_bd[c]-diag_tr[c])/tt,diag_w[c]/(diag_ct[c]+1e-9),diag_l[c]); }
        if(R.bad){ printf("win: box refused (%d)\n",R.bad); return 1; }
        /* floats: 2 x 2 x 2 Gauss points of the box in (s, phi, tau), q on a grid of nq x nq midpoints */
        double Qf[NSMAX], Af=0, Ef=0; for(int j=0;j<R.ns;j++) Qf[j]=0; double g=0.5773502691896258;
        double sl=0.5*b.s0*b.s0, sh=0.5*b.s1*b.s1;
        for(int c=0;c<8;c++){ double q[5]; double us=0.5+0.5*g*((c&1)?1:-1), up=0.5+0.5*g*((c&2)?1:-1), ut=0.5+0.5*g*((c&4)?1:-1);
            q[2]=sqrt(2*(sl+(sh-sl)*us)); q[3]=b.p0+(b.p1-b.p0)*up; q[4]=b.t0+(b.t1-b.t0)*ut; FP f; fl_point(q,&f,0); Af+=fl_A(q)/8; Ef+=pow(fl_E0(q)/M_PI,-2.5)/8;
            double xa=INFINITY, xb=-INFINITY, ya=INFINITY, yb=-INFINITY; for(int u=0;u<3;u++){ xa=fmin(xa,f.ux[u]-f.R[u]); xb=fmax(xb,f.ux[u]+f.R[u]); ya=fmin(ya,f.uy[u]-f.R[u]); yb=fmax(yb,f.uy[u]+f.R[u]); }
            double da=(xb-xa)/nq*(yb-ya)/nq;
            #pragma omp parallel
            { double loc[NSMAX]; for(int j=0;j<R.ns;j++) loc[j]=0; fesetround(FE_DOWNWARD);
              #pragma omp for schedule(dynamic,8)
              for(int iy=0;iy<nq;iy++) for(int ix=0;ix<nq;ix++){ double qq[5]={xa+(xb-xa)*(ix+0.5)/nq,ya+(yb-ya)*(iy+0.5)/nq,q[2],q[3],q[4]}; FP f2; double w=fl_point(qq,&f2,1);
                  if(f2.inW) for(int j=0;j<R.ns;j++) loc[j]+=exp(-vsize(R.j0+j)*w); }
              #pragma omp critical
              for(int j=0;j<R.ns;j++) Qf[j]+=loc[j]*da/8; } }
        double Xf[NSMAX]; for(int j=0;j<R.ns;j++) Xf[j]=Af+Qf[j];
        double Vf=lemma_v(R.j0,R.ns,Xf,4), c43=4*M_PI*M_PI/3, mbs=R.mb;
        printf("win: box sigma [%.5f, %.5f] phi [%.5f, %.5f] tau [%.5f, %.5f], eta %.4g, qd %d\n",b.s0,b.s1,b.p0,b.p1,b.t0,b.t1,eta,qd);
        printf("  cells %ld, counted %ld (interior %ld, plain %ld), %.2f s, %.1f microseconds per counted cell\n",R.cells,R.counted,R.interior,R.plain,R.secs,1e6*R.secs/fmax(1,R.counted));
        printf("  second order cells %ld, first order %ld (box not smooth %ld, cell not smooth %ld, arcs without jets %ld), plain %ld\n",n_sec,n_fo,d_s3,d_sq,d_uh,n_k2);
        printf("  Abar %.6f (float mean %.6f), window j %d .. %d\n",R.Abar,Af,R.j0,R.j0+R.ns-1);
        for(int j=0;j<R.ns;j+=4) printf("  v %.5g: Qbar %.5f, float %.5f, ratio %.4f\n",vsize(R.j0+j),R.S[j]/R.mb,Qf[j],R.S[j]/R.mb/Qf[j]);
        printf("  Phi^ (mean): certified %.8f, float table with Lemma V %.8f, ratio %.4f;  old term: certified %.8f, float %.8f\n",R.I3/mbs,c43*Vf,R.I3/mbs/(c43*Vf),R.I0/mbs,Ef);
        printf("  gain of the box: certified %.8f of float %.8f = %.4f\n",(R.I3-R.I0)/mbs,c43*Vf-Ef,(R.I3-R.I0)/mbs/(c43*Vf-Ef)); return 0; }
    if(!strcmp(mode,"run")){ /* run OUT sa sb ta tb eta [qd] [dold]: the fine boxes of one rectangle of (sigma, tau), all phi; one line per box */
        if(argc<8){ fprintf(stderr,"run OUT sigma_a sigma_b tau_a tau_b eta [qd] [dold]\n"); return 2; }
        const char* out=argv[2]; double sa=strtod(argv[3],0), sb=strtod(argv[4],0), ta=strtod(argv[5],0), tb=strtod(argv[6],0), eta=strtod(argv[7],0); int qd= argc>8? atoi(argv[8]):0, dold= argc>9? atoi(argv[9]):0;
        double sref=sa+2*ta, hs=eta*sref, hq=eta*sref; int ns=(int)ceil((sb-sa)/hs-1e-9), nt=(int)ceil((tb-ta)/(0.5*hs)-1e-9); if(ns<1) ns=1; if(nt<1) nt=1;
        char head[400]; snprintf(head,sizeof head,"ORD2 run form 5 sigma %a %a tau %a %a eta %a qd %d dold %d K %d win %a %a lens %a %a O5 %d",sa,sb,ta,tb,eta,qd,dold,LV_K,WIN_LO,WIN_HI,LENS_MAX,LENS_SMALL,O5_K);
        /* the list of boxes */
        int* np=malloc(sizeof(int)*ns); double* pmin=malloc(sizeof(double)*ns); long nb=0;
        #define SE(i) ((i)<=0? sa : (i)>=ns? sb : sa+(sb-sa)*((double)(i)/ns))
        #define TE(i) ((i)<=0? ta : (i)>=nt? tb : ta+(tb-ta)*((double)(i)/nt))
        for(int is=0;is<ns;is++){ double s0=SE(is), s1=SE(is+1); I thr=dacos(idiv(ip(1.0),iscale(ip(s1),2.0))); pmin[is]=thr.hi;
            np[is]=(int)ceil((IPI.lo-pmin[is])/(hs/s0)-1e-9); if(np[is]<1) np[is]=1; nb+=(long)np[is]*nt; }
        char* done=calloc(nb,1); long ndone=0;
        /* Every line ends with the mark " #" and the 32 bit FNV-1a sum of the text before it. A file that exists is read: only
           whole lines with a right mark count as done; if any other line is found (a line cut by a stop), the file is written
           anew with the good lines only, so that no record is ever joined to a piece of another. */
        FILE* f=fopen(out,"r");
        if(f){ char line[1024]; if(!fgets(line,sizeof line,f) || strncmp(line,head,strlen(head)) || line[strlen(head)]!='\n'){ fprintf(stderr,"ord2: %s has another head line\n",out); return 1; }
            char tmp[1200]; snprintf(tmp,sizeof tmp,"%s.tmp",out); FILE* g=fopen(tmp,"w"); if(!g){ fprintf(stderr,"ord2: cannot write %s\n",tmp); return 1; } fprintf(g,"%s\n",head); long nbad=0;
            while(fgets(line,sizeof line,f)){ size_t L=strlen(line); int good=0; char* mk= L>11? line+L-11 : 0;
                if(mk && line[L-1]=='\n' && mk[0]==' ' && mk[1]=='#'){ unsigned hv=0; if(sscanf(mk+2,"%8x",&hv)==1 && hv==fnv1a(line,(size_t)(mk-line))) good=1; }
                int is,ip_,it; char c0=0;
                if(good && sscanf(line,"%c %d %d %d",&c0,&is,&ip_,&it)==4 && (c0=='B'||c0=='X') && is>=0 && is<ns && it>=0 && it<nt && ip_>=0 && ip_<np[is]){
                    long id=0; for(int i=0;i<is;i++) id+=(long)np[i]*nt; id+=(long)ip_*nt+it;
                    if(c0=='X') continue;                                                       /* a refused box is tried again */
                    if(!done[id]){ done[id]=1; ndone++; fputs(line,g); } else nbad++; }
                else nbad++; }
            fclose(f); fclose(g);
            if(nbad){ fprintf(stderr,"ord2: %s: %ld lines that are not whole or not in the grid were left out\n",out,nbad); }
            if(rename(tmp,out)){ fprintf(stderr,"ord2: cannot renew %s\n",out); return 1; }
            f=fopen(out,"a"); }
        else { f=fopen(out,"w"); if(f){ fprintf(f,"%s\n",head); fflush(f); } }
        if(!f){ fprintf(stderr,"ord2: cannot open %s\n",out); return 1; }
        fprintf(stderr,"ord2 run: %d rows of sigma, %d of tau, %ld boxes, %ld done before\n",ns,nt,nb,ndone);
        long* first=malloc(sizeof(long)*(ns+1)); first[0]=0; for(int i=0;i<ns;i++) first[i+1]=first[i]+(long)np[i]*nt;
        double tot=0; long cells=0; time_t T0=time(0);
        #pragma omp parallel
        { iv_init();
          #pragma omp for schedule(dynamic,1)
          for(long id=0;id<nb;id++){ if(done[id]) continue; int is=0; while(first[is+1]<=id) is++; long r=id-first[is]; int ipp=(int)(r/nt), it=(int)(r%nt);
              Box b; b.s0=SE(is); b.s1=SE(is+1); b.t0=TE(it); b.t1=TE(it+1);
              b.p0= ipp==0? pmin[is] : pmin[is]+(IPI.lo-pmin[is])*((double)ipp/np[is]); b.p1= ipp==np[is]-1? IPI.lo : pmin[is]+(IPI.lo-pmin[is])*((double)(ipp+1)/np[is]);
              BR R; box_do(&b,hq,qd,dold,&R);
              #pragma omp critical
              { char ln[900];
                if(R.bad) snprintf(ln,sizeof ln,"X %d %d %d refused %d",is,ipp,it,R.bad);
                else snprintf(ln,sizeof ln,"B %d %d %d  %a %a %a %a %a %a  %a %a  j %d %d cells %ld %ld t %.2f  A %.6f I3 %.6e I0 %.6e",is,ipp,it,b.s0,b.s1,b.p0,b.p1,b.t0,b.t1,R.I3,R.I0,R.j0,R.ns,R.cells,R.counted,R.secs,R.Abar,R.I3,R.I0);
                fprintf(f,"%s #%08x\n",ln,fnv1a(ln,strlen(ln))); fflush(f); if(!R.bad){ double gv=R.I3-R.I0; if(gv>0) tot+=gv; cells+=R.counted; } } } }
        fclose(f); fprintf(stderr,"ord2 run: this call added (3/(2 pi)) sum = %.9f (floats, see ordsum.py), %ld counted cells, %ld s, jet bug count %ld\n",tot*1.5/M_PI,cells,(long)(time(0)-T0),jet_bug); return 0; }
    fprintf(stderr,"modes: spec | fd | cells | expt | lemv | mom | win | run\n"); return 2; }
