/* cord.c: program 1 for the triple charge with finer rooms and the ordered bound, plane. A working version for measurements:
   the SPEC (SPEC_ORD.md) is not final. Written from PROOF_ORD.md version 2 (sections 1.6, 2.5, 2.6, 2.7), PROOF_CUT / SPEC_CUT
   version 2, and on top of the parts of ../cut1/cspec.c that do not change (arcs of 5.3, shares of 5.6, the rule (up) of 5.2).
   Intervals with rounding mode downward (../cert1/iv.h); exact unions of discs (../cut1/area4.h).

   Shape (sigma, phi, tau), T = {0, e_1, z}. Finer rooms (1.6): Y_0 = 1 + Yz - sigma', sigma' = |z - e_1|, Y_1 = 1 + Yz - sigma, Y_z = Yz,
   in cap and g only: c_u = 2 (Y_u + tau), s_u = max(sigma, c_u), g = min_u (d_u - Y_u), H = min_u (d_u - a r_u),
   rho = max(2 (g - tau)/(1 + b0), (2 (g - tau) - H)/a), W = { q outside the discs B(u, s_u) : rho < delta },
   R_u = max(sigma, c_u, min(c_u/(1 - b0), (c_u - a r_u)/(1 - a))).
   A = |union of B(u, s_u)|,  V(q) = |that union u B(q, rho)|,
   omega-(q) = |B(q, rho) minus the union of B(u, max(sigma, c_u, c_u/2 + (1 + b0) rho/2))|     (2.5).
       Phi(sigma, phi, tau) = integral over v > 0 of v^(3/2) max(P_ii(v), P_iii(v)) dv,
       P_ii = exp(-v A) - v Q1(v),  Q1(v) = integral over W of exp(-v V(q)) dq,
       P_iii = exp(-v (A + Q2(v))),  Q2(v) = integral over W of exp(-v omega-(q)) dq,
       gain >= 2 pi * integral of sigma (Phi - old),   old = Gamma(5/2) |E|^(-5/2) with the E of SPEC_CUT (no slack).
   For a box b the program bounds from below  IPhi(b) <= integral over b of sigma Phi  like this:
     sizes v_0 < ... < v_n (v_(j+M) = 2 v_j); one loop over the cells of q gives, for all sizes,
        q1[j] >= (1/|b|) * integral over b and W of sigma exp(-v_j V),     q2[j] >= the same with omega-
     (rule (up) of SPEC_CUT 5.2 with F = exp(-v_j x), bounds (i) and (ii) of 5.5 with the shares of 5.6);
     sA >= (1/|b|) * integral over b of sigma A;   with the weight sigma on b (mean of sigma = sigma_c):
        mean of exp(-v (A + Q2(v))) >= exp(-v (Abar + Q2bar(v)))      (Jensen),     Q2bar(v) <= the chord of Q2bar between two sizes (convex in v),
        mean of P_ii(v) >= exp(-v Abar) - v Q1bar(v),                   the same for Q1bar,
     and on every part of [v_j, v_(j+1)] the larger of the two lower bounds of the integral over the part.
   Modes:
     cord pt SIGMA PHI TAU V HQ                 at one shape and one size: A, Q1, Q2, P_ii, P_iii (test against PROOF_ORD 2.9)
     cord box S0 S1 F0 F1 T0 T1 HQ N1 M K       one box: IPhi, I0, the gain of the box, the pieces per size
     cord check N SEED WIDTH                     random cells: the inequalities of the rule against sampled points
     cord boxmc S0 S1 F0 F1 T0 T1 HQ NPOINTS SEED   one box: the sums over the cells against a Monte Carlo sum (floats) */
#include "../cut1/area4.h"
#include <omp.h>
#include <stdint.h>

static I IA, IB0, ASTAR, TWOPI;
static int ARCBUG=0;                /* 1 (env CORD_ARCBUG) brings back the fault of the first version of the arc routine, to show that the test finds it */
static int DTEST=1, SHX=1;      /* refinements; 0 switches them off (for comparisons) */
static int PLANT=0;      /* PLANT > 0: a planted error, for the tests only */
static inline double mag(I a){ return fmax(fabs(a.lo),fabs(a.hi)); }
static inline double mig(I a){ return (a.lo<=0 && a.hi>=0)? 0.0: fmin(fabs(a.lo),fabs(a.hi)); }
static inline I imin2(I a,I b){ I r={fmin(a.lo,b.lo),fmin(a.hi,b.hi)}; return r; }
static inline I imax2(I a,I b){ I r={fmax(a.lo,b.lo),fmax(a.hi,b.hi)}; return r; }
static inline double midd(I a){ return a.lo+(a.hi-a.lo)*0.5; }                       /* any number near the middle */
static inline double hwid(I a,double m){ return fmax(up_add(a.hi,-m),up_add(m,-a.lo)); }   /* max distance from m to the ends, from above */
static inline int finite_i(I a){ return a.lo==a.lo && a.hi==a.hi && a.lo>-1e300 && a.hi<1e300; }

/* (v/pi)^(-k/2) for odd k, at a point v > 0 */
static I pw(double v,int k){ I x=idiv(ip(v),IPI), p=ip(1.0); for(int i=0;i<(k-1)/2;i++) p=imul(p,x); return idiv(ip(1.0),imul(p,isqrt(x))); }
static I F0i(double v){ return pw(v,5); }
/* exp(-x) at a point: Taylor series for -x/2^k with |x/2^k| <= 1/16 up to degree 10 (the rest is below 0.007 times the last term), then k squarings */
static I iexpn_pt(double x){
    if(!(x==x)){ I r={0.0,INFINITY}; return r; }
    if(x>745.0){ I r={0.0,5e-324}; return r; }
    if(x<-700.0){ I r={1e300,INFINITY}; return r; }
    int k=0; double a=fabs(x); while(a>0.0625){ a*=0.5; k++; }
    I t=ip(-ldexp(x,-k)), s=ip(1.0), term=ip(1.0);
    for(int n=1;n<=10;n++){ term=idiv(imul(term,t),ip((double)n)); s=iadd(s,term); }
    double R=up_mul(mag(term),0.007); s.lo-=R; s.hi=up_add(s.hi,R);
    for(int i=0;i<k;i++) s=isqr(s);
    if(s.lo<0) s.lo=0; return s; }
static I iexpn(I x){ I r={iexpn_pt(x.hi).lo,iexpn_pt(x.lo).hi}; return r; }

/* Yz as an interval function; the radii of the old term (SPEC_CUT, no slack): R_0 and R_z */
static I Yzi(I S){ return imin2(isub(iscale(imul(iadd(ip(1.0),IA),S),0.5),iscale(IA,0.5)), iscale(imul(iadd(ip(1.0),IB0),S),0.5)); }
static I Rold(I S,I T,int z){ I c= z? iadd(iscale(Yzi(S),2.0),iscale(T,2.0)): iadd(ip(1.0),iscale(T,2.0)), r= z? S: ip(1.0), su=imax2(S,c);
    return imax2(su, imin2(idiv(c,isub(ip(1.0),IB0)), idiv(isub(c,imul(IA,r)),isub(ip(1.0),IA)))); }

/* ---------- 5.3: the free part of circle i over a box ---------- */
typedef struct { I x,y,r; } DB;                     /* a disc over a box: interval centre, interval radius */
static I kap_at(double d,double ri,double rj){ I D=ip(d),Ri=ip(ri),Rj=ip(rj); return idiv(isub(iadd(isqr(D),isqr(Ri)),isqr(Rj)),iscale(imul(D,Ri),2.0)); }
/* kappa = (d^2 + ri^2 - rj^2)/(2 d ri) over intervals with d- > 0, ri- > 0, rj- >= 0. It falls in rj; its derivative in d has the
   sign of d^2 - ri^2 + rj^2 and in ri the sign of ri^2 - d^2 + rj^2. Where both signs are fixed on the box the ends are corner values. */
static I kappa(I d,I ri,I rj){
    I nat=idiv(isub(iadd(isqr(d),isqr(ri)),isqr(rj)),iscale(imul(d,ri),2.0));
    I P=isub(iadd(isqr(d),isqr(rj)),isqr(ri)), Q=isub(iadd(isqr(ri),isqr(rj)),isqr(d));
    int sd= P.lo>=0? 1: (P.hi<=0? -1: 0), sr= Q.lo>=0? 1: (Q.hi<=0? -1: 0);
    if(sd && sr){ I hi=kap_at(sd>0? d.hi: d.lo, sr>0? ri.hi: ri.lo, rj.lo), lo=kap_at(sd>0? d.lo: d.hi, sr>0? ri.lo: ri.hi, rj.hi);
        if(lo.lo>nat.lo) nat.lo=lo.lo; if(hi.hi<nat.hi) nat.hi=hi.hi; }
    return nat; }
static void sc_any(double a,I* sn,I* cs){ I A=ip(a); while(A.hi>3.2) A=isub(A,TWOPI); while(A.lo<-3.2) A=iadd(A,TWOPI); isincos(A,sn,cs); }
/* L in [r- l-, r+ l+], N in r (n- + [-m, m]^2) cut to 2 r+ (step 5). Needs d[i].r.lo > 0. */
/* inv >= 0 (SPEC_ORD 3.3, circle u): the cover by disc inv is replaced by its complement, so the result is the part of circle i
   that lies in none of the other discs and INSIDE disc inv:  Psi- = circle minus { (theta + pi, pi - a-) of inv, possible covers of the others },
   Psi+ = circle minus { (theta + pi, pi - a+) of inv, sure covers of the others }. */
static void arcsx(const DB* d,int n,int i,int inv,I* L,I* Nx,I* Ny){
    double plo[4],phi[4],slo[4],shi[4]; int np=0, ns=0, pall=0; I ri=d[i].r;
    for(int j=0;j<n;j++){ if(j==i) continue;
        I Dx=isub(d[j].x,d[i].x), Dy=isub(d[j].y,d[i].y);
        double mx=mig(Dx), my=mig(Dy), Mx=mag(Dx), My=mag(Dy);
        I dd={sqrt(mx*mx+my*my), isqrt(ip(up_add(up_mul(Mx,Mx),up_mul(My,My)))).hi};
        if(dd.lo>0) dd.lo=isqrt(ip(mx*mx+my*my)).lo;
        int fb=0; double am=0, ap=4.0, thc=0;
        if(!(dd.lo>0) || !(ri.lo>0) || !(d[j].r.lo>0) || !finite_i(dd)) fb=1;
        if(!fb){ iv_fail=0; I k=kappa(dd,ri,d[j].r);
            if(iv_fail || !(k.lo==k.lo) || !(k.hi==k.hi)){ iv_fail=0; fb=1; }
            else { if(k.lo>=1.0){ if(j==inv){ *L=ip(0.0); *Nx=ip(0.0); *Ny=ip(0.0); return; } continue; }        /* (a): surely no cover; for inv: no point of circle i in disc inv */
                if(k.hi<=-1.0){ if(j==inv) continue; *L=ip(0.0); *Nx=ip(0.0); *Ny=ip(0.0); return; }       /* (a): circle i lies in disc j; for inv: no limit */
                iv_fail=0; double gm=iacos_pt(k.hi).lo, gp=iacos_pt(k.lo).hi;
                thc=atan2(midd(Dy),midd(Dx));
                if(iv_fail || !(fabs(thc)<=3.15)){ iv_fail=0; fb=1; }
                else { I sn,cs; isincos(ip(thc),&sn,&cs); I cr=isub(imul(Dx,sn),imul(Dy,cs)), dt=iadd(imul(Dx,cs),imul(Dy,sn));
                    if(dt.lo>0){ double Del=iatan_pt(up_div(mag(cr),dt.lo)).hi; am=gm-Del; ap=up_add(gp,Del); } else fb=1; } } }
        if(fb){ am=0; ap=4.0; thc=0; }
        if(j==inv){ double cl=thc+IPI.lo, ch=up_add(thc,IPI.hi);                           /* the opposite centre, enclosed */
            if(PLANT==3) am=ap; if(!(am>0)) pall=1; else { double hp=up_add(IPI.hi,-am); plo[np]=cl-hp; phi[np]=up_add(ch,hp); np++; }       /* possible: half width pi - a-, up */
            double hs=IPI.lo-ap; if(hs>0){ double a=up_add(ch,-hs), b=cl+hs; if(a<b){ slo[ns]=a; shi[ns]=b; ns++; } }  /* sure: half width pi - a+, down */
            continue; }
        if(ap>=IPI.lo) pall=1; else { plo[np]=thc-ap; phi[np]=up_add(thc,ap); np++; }       /* possible cover, ends rounded outward */
        if(am>0){ double a=up_add(thc,-am), b=thc+am; if(a<b){ slo[ns]=a; shi[ns]=b; ns++; } } }     /* sure cover, ends rounded inward */
    /* l+ = 2 pi - |union of the sure covers|, the union from below */
    double cov=0;
    if(ns>0){ double L0=slo[0]; for(int k=1;k<ns;k++) if(slo[k]<L0) L0=slo[k]; double E=L0+TWOPI.lo, a[8],b[8]; int m=0;
        for(int k=0;k<ns;k++){
            if(slo[k]>=E){ double a2=up_add(slo[k],-TWOPI.lo), b2=shi[k]-TWOPI.hi; if(a2<L0) a2=L0;                   /* the same arc one turn back (made smaller) */
                if(!ARCBUG){ double be= b2<E? b2: E; if(be>a2){ a[m]=a2; b[m]=be; m++; }                                     /* cut at the end of the window ... */
                    double w=b2-TWOPI.hi; if(w>L0 && up_add(slo[k],-2.0*TWOPI.lo)<=L0){ a[m]=L0; b[m]= w<E? w: E; m++; } }    /* ... and the rest comes again at its start (two turns back; it starts at or before L0: tested) */
                else if(b2>a2){ a[m]=a2; b[m]=b2; m++; }                                                                     /* ARCBUG: the first version (tests only) */
                continue; }
            a[m]=slo[k]; b[m]= shi[k]<E? shi[k]: E; m++; double w=shi[k]-TWOPI.hi; if(w>L0){ a[m]=L0; b[m]=w; m++; } }
        for(int p=1;p<m;p++){ double ta=a[p],tb=b[p]; int q=p-1; while(q>=0 && a[q]>ta){ a[q+1]=a[q]; b[q+1]=b[q]; q--; } a[q+1]=ta; b[q+1]=tb; }
        double ca=a[0], cb=b[0]; for(int p=1;p<m;p++){ if(a[p]<=cb){ if(b[p]>cb) cb=b[p]; } else { cov+=cb-ca; ca=a[p]; cb=b[p]; } } cov+=cb-ca; }
    double lplus=up_add(TWOPI.hi,-cov), lminus=0; I nx=ip(0.0), ny=ip(0.0);
    /* Phi- = the circle minus the possible covers: its length from below, the integral of (cos, sin) over it enclosed */
    if(pall) lminus=0;
    else if(np==0) lminus=TWOPI.lo;
    else { double L0=plo[0]; for(int k=1;k<np;k++) if(plo[k]<L0) L0=plo[k]; double E=L0+TWOPI.lo, a[8],b[8]; int m=0;
        for(int k=0;k<np;k++){
            double pl=plo[k], ph=phi[k];
            if(ARCBUG){ /* the first version (tests only). Its fault: a cover that starts after the window and, one turn back, still ends after it
                           (possible only for the complemented cover) kept its start after the window, which left a false free arc. */
                if(pl>E){ double a2=pl-TWOPI.hi, b2=up_add(ph,-TWOPI.lo); if(a2>=L0 && b2<=E){ a[m]=a2; b[m]=b2; m++; continue; } }
                if(ph<=E){ a[m]=pl; b[m]=ph; m++; }
                else { double w=up_add(ph,-TWOPI.lo); if(w<L0) w=L0; a[m]=pl; b[m]=INFINITY; m++; a[m]=L0; b[m]=w; m++; }
                continue; }
            if(pl>E){ double a2=pl-TWOPI.hi, b2=up_add(ph,-TWOPI.lo);                               /* the same arc one turn back (made larger) */
                if(a2>=L0){ pl=a2; ph=b2; } else { a[m]=L0; b[m]=INFINITY; m++; continue; } }       /* (a2 < L0 only by rounding: the whole circle counts as covered) */
            if(ph<=E){ a[m]=pl; b[m]=ph; m++; }
            else { double w=up_add(ph,-TWOPI.lo); if(w<L0) w=L0; a[m]=pl; b[m]=INFINITY; m++; a[m]=L0; b[m]=w; m++; } }   /* to the end of the window, and the rest at its start */
        for(int p=1;p<m;p++){ double ta=a[p],tb=b[p]; int q=p-1; while(q>=0 && a[q]>ta){ a[q+1]=a[q]; b[q+1]=b[q]; q--; } a[q+1]=ta; b[q+1]=tb; }
        double cb=b[0];
        for(int p=1;p<=m;p++){ int last=(p==m); if(!last && a[p]<=cb){ if(b[p]>cb) cb=b[p]; continue; }
            if(last && cb==INFINITY) break;
            /* a free arc from cb to a[p] (or to L0 + 2 pi after the last piece) */
            I s1,c1,s2,c2; sc_any(cb,&s1,&c1);
            if(last){ sc_any(L0,&s2,&c2); double len=isub(iadd(ip(L0),TWOPI),ip(cb)).lo; if(len>0) lminus+=len; }
            else { sc_any(a[p],&s2,&c2); lminus+=a[p]-cb; }
            nx=iadd(nx,isub(s2,s1)); ny=iadd(ny,isub(c1,c2));
            if(!last) cb=b[p]; } }
    if(lminus>TWOPI.lo) lminus=TWOPI.lo; if(lplus<lminus) lplus=lminus; if(lplus>TWOPI.hi) lplus=TWOPI.hi;
    double m=up_add(lplus,-lminus), cap=up_mul(2.0,ri.hi);
    I Lr={ri.lo*lminus, up_mul(ri.hi,lplus)}; *L=Lr;
    I tx={nx.lo-m,up_add(nx.hi,m)}, ty={ny.lo-m,up_add(ny.hi,m)}; I X=imul(ri,tx), Y=imul(ri,ty);
    if(X.lo<-cap) X.lo=-cap; if(X.hi>cap) X.hi=cap; if(Y.lo<-cap) Y.lo=-cap; if(Y.hi>cap) Y.hi=cap; *Nx=X; *Ny=Y; }


static void arcs53(const DB* d,int n,int i,I* L,I* Nx,I* Ny){ arcsx(d,n,i,-1,L,Nx,Ny); }

/* ---------- a box of (sigma, phi, tau) ---------- */
#define NVMAX 96
typedef struct {
    double s0,s1,f0,f1,t0,t1;
    I S,T, SC,FC,TC, HS,HF,HT;          /* ranges, centres (enclosures of the exact middles), widths */
    I cf,sf, Zx,Zy;                      /* cos phi, sin phi and z over the box */
    I ypr;                               /* Yz' (hull at the kink) */
    I Y[3], dY[3][3];                    /* Y_u over the box and their derivatives in (sigma, phi, tau) */
    I c[3], s[3], ds[3][3], R[3];        /* c_u, s_u, the derivatives of s_u (hull at the kink s_u = sigma = c_u), R_u */
    I Yc[3], cc[3], sc[3]; double zcx,zcy,zce;   /* at the centre; z(c) lies within zce of the point (zcx, zcy) */
    double eta, ezb;                     /* half width in phi from above; bound of |z - (zcx, zcy)| over the box */
    DiscI Pp[3]; I aPp; double Am, Ap;   /* P+ and its area, A- = |P-| from below, A+ = |P+| from above */
    int nv, M; long j0; double v[NVMAX]; /* the sizes */
} Box;
/* Y_0, Y_1, Y_z for sigma in S and phi with cos, sin in cf, sf */
static void rooms(I S,I cf,I sf,I* Y,I* sgp){ I Yz=Yzi(S); I sp=isqrt(isub(iadd(ip(1.0),isqr(S)),iscale(imul(S,cf),2.0)));
    Y[0]=isub(iadd(ip(1.0),Yz),sp); Y[1]=isub(iadd(ip(1.0),Yz),S); Y[2]=Yz; *sgp=sp; }
static void box_setup(Box* b,double s0,double s1,double f0,double f1,double t0,double t1){
    b->s0=s0; b->s1=s1; b->f0=f0; b->f1=f1; b->t0=t0; b->t1=t1; b->nv=0; b->M=1;
    b->S=(I){s0,s1}; b->T=(I){t0,t1};
    b->SC=iscale(iadd(ip(s0),ip(s1)),0.5); b->FC=iscale(iadd(ip(f0),ip(f1)),0.5); b->TC=iscale(iadd(ip(t0),ip(t1)),0.5);
    b->HS=isub(ip(s1),ip(s0)); b->HF=isub(ip(f1),ip(f0)); b->HT=isub(ip(t1),ip(t0));
    b->eta=fmax(up_add(f1,-b->FC.lo),up_add(b->FC.hi,-f0));
    I sm,cm; isincos(b->FC,&sm,&cm); I cd={1.0-up_mul(up_mul(b->eta,b->eta),0.5),1.0}, sd={-b->eta,b->eta};
    b->cf=isub(imul(cm,cd),imul(sm,sd)); b->sf=iadd(imul(sm,cd),imul(cm,sd));
    if(b->cf.lo<-1) b->cf.lo=-1; if(b->cf.hi>1) b->cf.hi=1; if(b->sf.lo<-1) b->sf.lo=-1; if(b->sf.hi>1) b->sf.hi=1;
    b->Zx=imul(b->S,b->cf); b->Zy=imul(b->S,b->sf);
    if(s1<=ASTAR.lo) b->ypr=iscale(iadd(ip(1.0),IA),0.5); else if(s0>=ASTAR.hi) b->ypr=iscale(iadd(ip(1.0),IB0),0.5);
    else { I a1=iscale(iadd(ip(1.0),IB0),0.5), a2=iscale(iadd(ip(1.0),IA),0.5); b->ypr=ihull(a1,a2); }
    I sp; rooms(b->S,b->cf,b->sf,b->Y,&sp);
    /* derivatives of the rooms: sigma' = (1 + sigma^2 - 2 sigma cos phi)^(1/2), d/d sigma = (sigma - cos phi)/sigma', d/d phi = sigma sin phi/sigma' */
    iv_fail=0; I dsp_s=idiv(isub(b->S,b->cf),sp), dsp_f=idiv(imul(b->S,b->sf),sp);
    if(iv_fail || !(sp.lo>0)){ iv_fail=0; dsp_s=(I){-1.0,1.0}; dsp_f=(I){-s1,s1}; }             /* |d sigma'/d sigma| <= 1, |d sigma'/d phi| <= sigma always */
    if(dsp_s.lo<-1) dsp_s.lo=-1; if(dsp_s.hi>1) dsp_s.hi=1; if(dsp_f.lo<-s1) dsp_f.lo=-s1; if(dsp_f.hi>s1) dsp_f.hi=s1;
    b->dY[0][0]=isub(b->ypr,dsp_s); b->dY[0][1]=ineg(dsp_f); b->dY[0][2]=ip(0.0);
    b->dY[1][0]=isub(b->ypr,ip(1.0)); b->dY[1][1]=ip(0.0); b->dY[1][2]=ip(0.0);
    b->dY[2][0]=b->ypr; b->dY[2][1]=ip(0.0); b->dY[2][2]=ip(0.0);
    for(int u=0;u<3;u++){ b->c[u]=iscale(iadd(b->Y[u],b->T),2.0); b->s[u]=imax2(b->S,b->c[u]);
        I r= u==2? b->S: ip(1.0);
        b->R[u]=imax2(b->s[u], imin2(idiv(b->c[u],isub(ip(1.0),IB0)), idiv(isub(b->c[u],imul(IA,r)),isub(ip(1.0),IA))));
        I dc[3]={iscale(b->dY[u][0],2.0),iscale(b->dY[u][1],2.0),ip(2.0)}, dsg[3]={ip(1.0),ip(0.0),ip(0.0)};
        for(int j=0;j<3;j++){ if(b->c[u].hi<=s0) b->ds[u][j]=dsg[j]; else if(b->c[u].lo>=s1) b->ds[u][j]=dc[j]; else b->ds[u][j]=ihull(dsg[j],dc[j]); } }
    I spc, cfc=cm, sfc=sm; rooms(b->SC,cfc,sfc,b->Yc,&spc);
    for(int u=0;u<3;u++){ b->cc[u]=iscale(iadd(b->Yc[u],b->TC),2.0); b->sc[u]=imax2(b->SC,b->cc[u]); }
    Pt zc=polar(b->SC.lo,b->FC); b->zcx=zc.x; b->zcy=zc.y; b->zce=up_add(zc.eps,up_add(b->SC.hi,-b->SC.lo));
    b->ezb=up_add(up_add(up_mul(b->HS.hi,0.5),up_mul(s1,b->eta)),b->zce);
    /* P+ and P-: discs round 0, e_1 and the point (zcx, zcy) that hold, or lie in, the three discs of every point of the box */
    double rp=up_add(b->s[2].hi,b->ezb), rm=b->s[2].lo-b->ezb;
    b->Pp[0]=(DiscI){0.0,0.0,{b->s[0].hi,b->s[0].hi}}; b->Pp[1]=(DiscI){1.0,0.0,{b->s[1].hi,b->s[1].hi}}; b->Pp[2]=(DiscI){zc.x,zc.y,{rp,rp}};
    DiscI Pm[3]; Pm[0]=(DiscI){0.0,0.0,{b->s[0].lo,b->s[0].lo}}; Pm[1]=(DiscI){1.0,0.0,{b->s[1].lo,b->s[1].lo}}; Pm[2]=(DiscI){zc.x,zc.y,{rm,rm}};
    b->aPp=UA4(b->Pp,3); b->Ap=b->aPp.hi; b->Am=union_lo(Pm,3); }
/* the sizes: one ladder for all boxes, v_j = B[j mod 4] 2^(j div 4) with B = 1 and three machine numbers near 2^(1/4), 2^(1/2), 2^(3/4)
   (SPEC_ORD 3.5: any four machine numbers and their exact multiples by powers of 2). The window of a box: v0 <= v_j <= v1, widened to the ladder. */
static double ladder(long j){ static const double Bs[4]={1.0,1.189207115002721,1.4142135623730951,1.681792830507429}; long q= j>=0? j/4: -((-j+3)/4); return ldexp(Bs[j-4*q],(int)q); }
static void box_sizes(Box* b,double v0,double v1,int M){ (void)M; b->M=4; long j0=(long)floor(4.0*log2(v0)), j1=(long)ceil(4.0*log2(v1)); if(j1-j0+1>NVMAX) j1=j0+NVMAX-1; if(j1<j0+1) j1=j0+1;
    b->nv=(int)(j1-j0+1); b->j0=j0; for(int k=0;k<b->nv;k++){ b->v[k]=ladder(j0+k); if(k>0 && !(b->v[k]>b->v[k-1])){ fprintf(stderr,"sizes not increasing\n"); exit(1); } if(k>=4 && b->v[k]!=2.0*b->v[k-4]){ fprintf(stderr,"ladder broken\n"); exit(1); } } }
/* out[j] = an enclosure of exp(-v_j x), j = 0..nv-1: M exponentials, the rest by squaring */
static void etab(const Box* b,double x,I* out){ for(int j=0;j<b->nv;j++){ if(j<b->M) out[j]=iexpn(imul(ip(b->v[j]),ip(x))); else { out[j]=isqr(out[j-b->M]); } } }

/* ---------- 5.6: shares ---------- */
/* P(t + a1 U1 + a2 U2 > 0) from above; U uniform on [-1, 1], independent; a1 >= a2 >= 0 */
static double share2(double t,double a1,double a2){
    if(up_add(up_add(t,a1),a2)<=0) return 0.0; if(t>=up_add(a1,a2)) return 1.0; if(!(a1>0)) return 1.0;
    I x=ip(t), A1=ip(a1), A2=ip(a2), P;
    if(a2<1e-9*a1){ I y=ip(up_add(t,a2)); P=idiv(iadd(A1,y),iscale(A1,2.0)); }
    else if(fabs(t)<=a1-a2) P=iadd(ip(0.5),idiv(x,iscale(A1,2.0)));
    else if(t<0) P=idiv(isqr(iadd(iadd(A1,A2),x)),iscale(imul(A1,A2),8.0));
    else P=isub(ip(1.0),idiv(isqr(isub(iadd(A1,A2),x)),iscale(imul(A1,A2),8.0)));
    double p=up_add(P.hi,1e-12); return p>1? 1.0: (p<0? 0.0: p); }
/* the share of the cell where a constraint psi can be > 0: psi(c) <= p, gradient enclosures G over the cell, half widths hw.
   The two largest terms exactly, the next two by upper sums (the share grows with t), the last one moved into t. */
/* P(t + a_1 U_1 + ... + a_n U_n > 0) from above, n <= 5, all a_j > 0, U_j uniform on [-1, 1], independent: with V_j = (U_j + 1)/2 and
   y = (sum a - t)/2 it is 1 - P(sum a_j V_j <= y), and P(sum a_j V_j <= y) = (1/(n! prod a_j)) * sum over the subsets S of (-1)^|S| (y - sum over S of a_j)_+^n
   (the volume of the part of a box under a plane). Intervals; the upper end, plus 1e-9 for the rounding of the a_j by the caller. Returns 2 if not usable. */
static double share_exact(double t,const double* a,int n){ I y=iscale(isub(ip(0.0),ip(t)),0.5), sa=ip(0.0), den=ip(1.0);
    for(int j=0;j<n;j++){ sa=iadd(sa,ip(a[j])); den=imul(den,imul(ip(a[j]),ip((double)(j+1)))); } y=iadd(y,iscale(sa,0.5));
    if(y.hi<=0) return 1.0; if(y.lo>=sa.hi) return 0.0; if(!(den.lo>0)) return 2.0;
    I sum=ip(0.0);
    for(int m=0;m<(1<<n);m++){ I x=y; int par=0; for(int j=0;j<n;j++) if(m>>j&1){ x=isub(x,ip(a[j])); par^=1; }
        if(x.hi<=0) continue; if(x.lo<0) x.lo=0;                                                 /* the positive part */
        I pw=x; for(int k=1;k<n;k++) pw=imul(pw,x); if(pw.lo<0) pw.lo=0;
        sum= par? isub(sum,pw): iadd(sum,pw); }
    iv_fail=0; I Pl=idiv(sum,den); if(iv_fail){ iv_fail=0; return 2.0; }
    double r=up_add(up_add(1.0,-Pl.lo),1e-9); if(!(r==r)) return 2.0; return r<0? 0.0: r; }
static double share5(double p,const I* G,const double* hw){ double t=p, a[5];
    for(int j=0;j<5;j++){ if(!finite_i(G[j])) return 1.0; double m=midd(G[j]), w=hwid(G[j],m); a[j]=up_mul(fabs(m),hw[j]); t=up_add(t,up_mul(w,hw[j])); }
    for(int p1=1;p1<5;p1++){ double v=a[p1]; int q=p1-1; while(q>=0 && a[q]<v){ a[q+1]=a[q]; q--; } a[q+1]=v; }       /* descending */
    t=up_add(t,a[4]);
    int K3=6, K4=4; if(a[3]<0.03*a[0]){ t=up_add(t,a[3]); K4=0; } if(a[2]<0.03*a[0]){ t=up_add(t,a[2]); K3=0; }
    if(up_add(up_add(up_add(up_add(t,a[0]),a[1]),K3? a[2]: 0.0),K4? a[3]: 0.0)<=0) return 0.0;
    double sx=2.0;
    if(SHX && a[0]>0){ /* the exact form with all terms that are not tiny (a tiny term is moved into t, as below); the smaller of the two bounds counts */
        double t0=p, b5[5]; int n=0; for(int j=0;j<5;j++){ double m=midd(G[j]), w=hwid(G[j],m); if(PLANT!=7) t0=up_add(t0,up_mul(w,hw[j])); }      /* planted error 7: the widths of the gradients left out */
        for(int j=0;j<5;j++){ if(a[j]>=0.03*a[0]) b5[n++]=a[j]; else t0=up_add(t0,a[j]); }
        sx=share_exact(t0,b5,n); }
    if(!K3){ double s2=share2(t,a[0],a[1]); return sx<s2? sx: s2; }
    double sum=0; int cnt=0;
    for(int i3=1;i3<=K3;i3++){ double u3=up_add(-1.0,up_div(2.0*i3,(double)K3)), t3=up_add(t,up_mul(a[2],u3));
        if(!K4){ sum=up_add(sum,share2(t3,a[0],a[1])); cnt++; }
        else for(int i4=1;i4<=K4;i4++){ double u4=up_add(-1.0,up_div(2.0*i4,(double)K4)); sum=up_add(sum,share2(up_add(t3,up_mul(a[3],u4)),a[0],a[1])); cnt++; } }
    double s=up_div(sum,(double)cnt); if(s>1) s=1.0; return sx<s? sx: s; }


/* ---------- one cell: the box b times the square [x0, x0 + h] x [y0, y0 + h] (ends and centre exact doubles) ---------- */
typedef struct { long cells, inside, edge, plain, dropped, nomv; } Stat;
typedef struct { int have; I Lq, lu[3], Rw[3]; I rho, WV[5], WO[5], Vc, Oc, grho[5]; double lamV[5], wV[5], lamO[5], wO[5], share; int mvV, mvO; } CellDbg;
static __thread CellDbg cdbg; static int want_dbg=0; static int DIFFARCS=0, WITHO1=1;
/* at the centre of the box and the place (xc, yc): the distances d_u, rho and delta, enclosed */
static __thread I Dcen;              /* rho_2 - rho_1 at the centre, set by centre_vals */
static void centre_vals(const Box* b,double xc,double yc,I* dc,I* rhoc,I* delc){ double cx[3]={0.0,1.0,b->zcx}, cy[3]={0.0,0.0,b->zcy};
    for(int u=0;u<3;u++){ dc[u]=idist(xc,yc,cx[u],cy[u]); if(u==2){ dc[u].lo-=b->zce; dc[u].hi=up_add(dc[u].hi,b->zce); } if(dc[u].lo<0) dc[u].lo=0; }
    I rc_[3]={ip(1.0),ip(1.0),b->SC};
    I gc=isub(dc[0],b->Yc[0]), Hc=isub(dc[0],imul(IA,rc_[0])); *delc=dc[0];
    for(int u=1;u<3;u++){ gc=imin2(gc,isub(dc[u],b->Yc[u])); Hc=imin2(Hc,isub(dc[u],imul(IA,rc_[u]))); *delc=imin2(*delc,dc[u]); }
    I gt2=iscale(isub(gc,b->TC),2.0); *rhoc=imax2(idiv(gt2,iadd(ip(1.0),IB0)),idiv(isub(gt2,Hc),IA));
    Dcen=isub(imul(gt2,isub(idiv(ip(1.0),IA),idiv(ip(1.0),iadd(ip(1.0),IB0)))),idiv(Hc,IA)); }
/* the three radii of the ordered bound at given c_u, sigma and rho */
static void wradii(const I* c,I S,I rho,I* Rw){ I k=iscale(iadd(ip(1.0),IB0),0.5); for(int u=0;u<3;u++) Rw[u]=imax2(imax2(S,c[u]),iadd(iscale(c[u],0.5),imul(k,rho))); }
/* the bounds (i) and (ii) of SPEC_CUT 5.5 for F = exp(-v_j x), all sizes; added to acc[j].
   vc: the value at the centre; lam, w: middle and half width of the gradient enclosures (mv = 0: none); vmin: a lower bound on the cell */
static void add_sizes(const Box* b,double h2,double share,int mv,I vc,const double* lam,const double* w,const double* hj,double vmin,double* acc){
    int n=b->nv; double sigp=b->s1, sigm=b->s0, e1=0,m2=0,Delta=0, vlow=-INFINITY, vp=INFINITY, br=0;
    if(mv){ for(int j=0;j<5;j++){ e1=up_add(e1,up_mul(up_mul(w[j],hj[j]),0.25));
            m2=up_add(m2,up_add(up_div(up_mul(up_mul(lam[j],lam[j]),up_mul(hj[j],hj[j])),12.0),up_div(up_mul(up_mul(w[j],w[j]),up_mul(hj[j],hj[j])),48.0)));
            Delta=up_add(Delta,up_mul(up_add(fabs(lam[j]),w[j]),up_mul(hj[j],0.5))); }
        m2=up_add(m2,up_mul(e1,e1)); vlow=vc.lo-Delta; vp=up_add(vc.hi,Delta);
        br=up_add(up_mul(b->SC.hi,e1),-idiv(imul(ip(lam[0]),isqr(b->HS)),ip(12.0)).lo); }
    if(vlow>vmin) vmin=vlow;
    I Em[NVMAX],Ec[NVMAX],El[NVMAX],Ep[NVMAX],Eh[NVMAX];
    etab(b,vmin,Em);
    if(mv){ etab(b,vc.lo,Ec); etab(b,vlow,El); if(share<1.0) etab(b,vp,Ep); if(br<0) etab(b,vc.hi,Eh); }
    for(int j=0;j<n;j++){ double v=b->v[j], bd=up_mul(up_mul(h2,share),up_mul(sigp,Em[j].hi));
        if(mv){ double dterm= br>=0? up_mul(up_mul(v,Ec[j].hi),br): up_mul(v*Eh[j].lo,br);
            double Mj=up_add(up_add(up_mul(b->SC.hi,Ec[j].hi),dterm),up_mul(up_mul(sigp,up_mul(up_mul(v,v),El[j].hi)),up_mul(m2,0.5)));
            double rest= share<1.0? (1.0-share)*sigm*Ep[j].lo: 0.0; double val=up_add(Mj,-rest); if(val<0) val=0; double bd2=up_mul(h2,val); if(bd2<bd) bd=bd2; }
        acc[j]=up_add(acc[j],bd); } }
/* adds to q1[j] and q2[j] upper bounds of ( integral over b x square, q in W, of sigma exp(-v_j V) ) / |b| and the same with omega- */
static void cell(const Box* b,double x0,double y0,double h,Stat* st,double* q1,double* q2){
    double xc=x0+h*0.5, yc=y0+h*0.5, x1=x0+h, y1=y0+h, eq=up_mul(h,0.70710678118654757);
    if(!((xc-x0)==(x1-xc) && (yc-y0)==(y1-yc) && up_add(x0,h)==x1 && up_add(y0,h)==y1)){ fprintf(stderr,"cell: the square is not exact\n"); exit(1); }
    if(want_dbg) cdbg.have=0;
    I QX={x0,x1}, QY={y0,y1};
    I Dx[3],Dy[3]; Dx[0]=QX; Dy[0]=QY; Dx[1]=isub(QX,ip(1.0)); Dy[1]=QY; Dx[2]=isub(QX,b->Zx); Dy[2]=isub(QY,b->Zy);
    double dl[3],dh[3], cx[3]={0.0,1.0,b->zcx}, cy[3]={0.0,0.0,b->zcy}, eb[3]={0.0,0.0,b->ezb};
    for(int u=0;u<3;u++){ double mx=mig(Dx[u]),my=mig(Dy[u]),Mx=mag(Dx[u]),My=mag(Dy[u]);
        dl[u]=isqrt(ip(mx*mx+my*my)).lo; dh[u]=isqrt(ip(up_add(up_mul(Mx,Mx),up_mul(My,My)))).hi;
        I d=idist(xc,yc,cx[u],cy[u]); double l2=d.lo-eq-eb[u], h2_=up_add(up_add(d.hi,eq),eb[u]);
        if(l2>dl[u]) dl[u]=l2; if(h2_<dh[u]) dh[u]=h2_; if(dl[u]<0) dl[u]=0; }
    /* drop tests of SPEC_CUT 5.5 */
    for(int u=0;u<3;u++) if(dh[u]<b->s[u].lo){ st->dropped++; return; }                                    /* (a) */
    if(dl[0]>=b->R[0].hi && dl[1]>=b->R[1].hi && dl[2]>=b->R[2].hi){ st->dropped++; return; }              /* (b) */
    /* rho over the cell: rho_1 from g, rho_2 by M5 */
    I ru[3]={ip(1.0),ip(1.0),b->S};
    I gu[3],Hu[3]; double gmin_lo=INFINITY,gmin_hi=INFINITY,Hmin_hi=INFINITY,dmin_lo=INFINITY,dmin_hi=INFINITY;
    for(int u=0;u<3;u++){ I du={dl[u],dh[u]}; gu[u]=isub(du,b->Y[u]); Hu[u]=isub(du,imul(IA,ru[u]));
        if(gu[u].lo<gmin_lo) gmin_lo=gu[u].lo; if(gu[u].hi<gmin_hi) gmin_hi=gu[u].hi; if(Hu[u].hi<Hmin_hi) Hmin_hi=Hu[u].hi;
        if(dl[u]<dmin_lo) dmin_lo=dl[u]; if(dh[u]<dmin_hi) dmin_hi=dh[u]; }
    I gI={gmin_lo,gmin_hi}; I rho1=idiv(iscale(isub(gI,b->T),2.0),iadd(ip(1.0),IB0));
    double Bl=INFINITY,Bh=INFINITY;
    for(int u=0;u<3;u++){ double ml=-INFINITY,mh=-INFINITY; I du={dl[u],dh[u]};
        for(int v=0;v<3;v++){ I t; if(v==u) t=iadd(isub(du,iscale(b->Y[u],2.0)),imul(IA,ru[u])); else { I dv={dl[v],dh[v]}; t=iadd(isub(isub(iscale(du,2.0),dv),iscale(b->Y[u],2.0)),imul(IA,ru[v])); }
            t=isub(t,iscale(b->T,2.0)); if(t.lo>ml) ml=t.lo; if(t.hi>mh) mh=t.hi; }
        if(ml<Bl) Bl=ml; if(mh<Bh) Bh=mh; }
    I BI={Bl,Bh}; I rho2=idiv(BI,IA); I rho=imax2(rho1,rho2);
    if(rho.lo>=dmin_hi){ st->dropped++; return; }                                                          /* (c) */
    st->cells++;
    double sigp=b->s1, h2=up_mul(h,h);
    double hj[5]={b->HS.hi,b->HF.hi,b->HT.hi,h,h}, hw[5]; for(int j=0;j<5;j++) hw[j]=up_mul(hj[j],0.5);
    int can= rho.lo>0; for(int u=0;u<3;u++) if(!(dl[u]>0)) can=0;
    if(!can){ /* (i) with the plain rule: V >= A- + |B(q_c, rho- - e_q) minus P+|, omega- >= 0, share 1 */
        double r=rho.lo-eq, S=0; if(r>0){ DiscI e[4]; e[0]=b->Pp[0]; e[1]=b->Pp[1]; e[2]=b->Pp[2]; e[3]=(DiscI){xc,yc,{r,r}}; S=UA4(e,4).lo-b->aPp.hi; if(S<0) S=0; }
        st->plain++; I E1[NVMAX]; if(WITHO1) etab(b,b->Am+S,E1);
        for(int j=0;j<b->nv;j++){ if(WITHO1) q1[j]=up_add(q1[j],up_mul(h2,up_mul(sigp,E1[j].hi))); q2[j]=up_add(q2[j],up_mul(h2,sigp)); }      /* omega-: w_low = 0 */
        return; }
    /* unit vectors e_u = (q - C_u)/d_u (exact ranges by monotonicity), gradients of d_u in (sigma, phi, tau, q1, q2) */
    I ex[3],ey[3], gd[3][5];
    for(int u=0;u<3;u++){ for(int c=0;c<2;c++){ I A= c? Dy[u]: Dx[u], Bq= c? Dx[u]: Dy[u]; double hi,lo;
            { double a=A.hi, o= a>=0? mig(Bq): mag(Bq); if(a==0 && o==0) hi=1; else hi=idiv(ip(a),isqrt(iadd(isqr(ip(a)),isqr(ip(o))))).hi; }
            { double a=A.lo, o= a<=0? mig(Bq): mag(Bq); if(a==0 && o==0) lo=-1; else lo=idiv(ip(a),isqrt(iadd(isqr(ip(a)),isqr(ip(o))))).lo; }
            if(hi>1) hi=1; if(lo<-1) lo=-1; if(c) ey[u]=(I){lo,hi}; else ex[u]=(I){lo,hi}; }
        gd[u][0]=ip(0.0); gd[u][1]=ip(0.0); gd[u][2]=ip(0.0); gd[u][3]=ex[u]; gd[u][4]=ey[u]; }
    { I er=iadd(imul(ex[2],b->cf),imul(ey[2],b->sf)), ef=isub(imul(ey[2],b->cf),imul(ex[2],b->sf));
      if(er.lo<-1) er.lo=-1; if(er.hi>1) er.hi=1; if(ef.lo<-1) ef.lo=-1; if(ef.hi>1) ef.hi=1;
      gd[2][0]=ineg(er); gd[2][1]=ineg(imul(b->S,ef)); }
    /* gradient of rho: the hull over all branches that can be active on the cell. The rooms Y_u depend on sigma and phi. */
    I dr[3]={ip(0.0),ip(0.0),ip(1.0)};
    int b1= rho1.hi>=rho2.lo, b2= rho2.hi>=rho1.lo; I grho[5]; int first=1;
    I dc[3], rhoc, delc; centre_vals(b,xc,yc,dc,&rhoc,&delc);
    if(DTEST){ /* Which form of rho is active on the cell, decided more sharply than by the two intervals. D = rho_2 - rho_1 = 2 k (g - tau) - H/a,
                  k = 1/a - 1/(1 + b0), is Lipschitz and piecewise smooth; its gradient lies in the hull, over the points u that can give g
                  and v that can give H on the cell, of 2 k (grad g_u - e_tau) - (grad H_v)/a. So |D(x) - D(c)| <= sum of |grad_j D| times the
                  half widths. If D > 0 on the whole cell the first form is not active; if D < 0 the second is not. */
        I k2=isub(idiv(ip(1.0),IA),idiv(ip(1.0),iadd(ip(1.0),IB0))), GD[5]; int f=1; double rad=0;
        for(int u=0;u<3;u++){ if(!(gu[u].lo<=gmin_hi)) continue; for(int v=0;v<3;v++){ if(!(Hu[v].lo<=Hmin_hi)) continue;
            for(int j=0;j<5;j++){ I tg=gd[u][j]; if(j<2) tg=isub(tg,b->dY[u][j]); if(j==2) tg=isub(tg,ip(1.0)); I th=gd[v][j]; if(j==0) th=isub(th,imul(IA,dr[v]));
                I t=isub(imul(iscale(tg,2.0),k2),idiv(th,IA)); GD[j]= f? t: ihull(GD[j],t); } f=0; } }
        if(!f){ int okk=1; for(int j=0;j<5;j++){ if(!finite_i(GD[j])) okk=0; rad=up_add(rad,up_mul(mag(GD[j]),hw[j])); }
            if(PLANT==6) rad=0;                                                                 /* planted error 6: the form is chosen at the centre alone */
            if(okk && finite_i(Dcen)){ if(Dcen.lo-rad>0) b1=0; if(up_add(Dcen.hi,rad)<0) b2=0; } } }
    for(int u=0;u<3;u++){ if(!(gu[u].lo<=gmin_hi)) continue;                                                  /* u can give g */
        if(b1){ I k=idiv(ip(2.0),iadd(ip(1.0),IB0)); for(int j=0;j<5;j++){ I t=gd[u][j]; if(j<2 && PLANT!=2) t=isub(t,b->dY[u][j]); if(j==2) t=isub(t,ip(1.0)); t=imul(k,t); grho[j]= first? t: ihull(grho[j],t); } first=0; }
        if(b2) for(int v=0;v<3;v++){ if(!(Hu[v].lo<=Hmin_hi)) continue;                                      /* v can give H */
            for(int j=0;j<5;j++){ I t= v==u? gd[u][j]: isub(iscale(gd[u][j],2.0),gd[v][j]);
                if(j<2) t=isub(t,iscale(b->dY[u][j],2.0)); if(j==0) t=iadd(t,imul(IA,dr[v])); if(j==2) t=isub(t,ip(2.0));
                t=idiv(t,IA); grho[j]= first? t: ihull(grho[j],t); } first=0; } }
    /* the centre */
    if(rhoc.lo<rho.lo) rhoc.lo=rho.lo; if(rhoc.hi>rho.hi) rhoc.hi=rho.hi; if(rhoc.hi<rhoc.lo) rhoc.hi=rhoc.lo;
    /* shares (SPEC_CUT 5.6) */
    int inW= rho.hi<dmin_lo; for(int u=0;u<3;u++) if(!(dl[u]>b->s[u].hi)) inW=0;
    double share=1.0;
    if(inW) st->inside++;
    else if(!first){ st->edge++;
        for(int u=0;u<3;u++){ if(dl[u]>b->s[u].hi) continue; I G[5]; for(int j=0;j<5;j++) G[j]=gd[u][j];
            for(int j=0;j<3;j++) G[j]=isub(G[j],b->ds[u][j]);
            double p=isub(dc[u],b->sc[u]).hi; if(u==2) p=up_add(p,0.0); double s=share5(p,G,hw); if(s<share) share=s; }
        if(!(rho.hi<dmin_lo)){ I G[5]; int f=1; for(int u=0;u<3;u++){ if(!(dl[u]<=dmin_hi)) continue; for(int j=0;j<5;j++) G[j]= f? gd[u][j]: ihull(G[j],gd[u][j]); f=0; }
            for(int j=0;j<5;j++) G[j]=isub(G[j],grho[j]);
            double p=isub(delc,rhoc).hi; double s=share5(p,G,hw); if(PLANT==5) s*=0.9; if(s<share) share=s; } }
    else st->edge++;
    /* V: the union of the four discs B(u, s_u), B(q, rho) */
    I dCz[2][2]={{b->cf,b->sf},{ineg(imul(b->S,b->sf)),imul(b->S,b->cf)}};            /* d z/d sigma, d z/d phi */
    DB d4[4]; d4[0]=(DB){ip(0.0),ip(0.0),b->s[0]}; d4[1]=(DB){ip(1.0),ip(0.0),b->s[1]}; d4[2]=(DB){b->Zx,b->Zy,b->s[2]}; d4[3]=(DB){QX,QY,rho};
    I L[4],Nx[4],Ny[4], WV[5], WO[5]; int mvV=!first, mvO=!first; double lamV[5],wV[5],lamO[5],wO[5]; I Vc=ip(0.0);
    if(WITHO1){
    if(!first){ for(int i=0;i<4;i++) arcs53(d4,4,i,&L[i],&Nx[i],&Ny[i]);
        for(int j=0;j<5;j++){ I t=imul(L[3],grho[j]); if(j<3) for(int u=0;u<3;u++) t=iadd(t,imul(L[u],b->ds[u][j]));
            if(j<2) t=iadd(t,iadd(imul(Nx[2],dCz[j][0]),imul(Ny[2],dCz[j][1]))); if(j==3) t=iadd(t,Nx[3]); if(j==4) t=iadd(t,Ny[3]); WV[j]=t; if(!finite_i(t)) mvV=0; } }
    DiscI e[4]; e[0]=(DiscI){0.0,0.0,b->sc[0]}; e[1]=(DiscI){1.0,0.0,b->sc[1]}; e[2]=(DiscI){b->zcx,b->zcy,{b->sc[2].lo-b->zce,up_add(b->sc[2].hi,b->zce)}}; e[3]=(DiscI){xc,yc,rhoc};
    Vc=UA4(e,4); if(Vc.lo<b->Am) Vc.lo=b->Am;
    if(mvV) for(int j=0;j<5;j++){ lamV[j]=midd(WV[j]); wV[j]=hwid(WV[j],lamV[j]); } else st->nomv++;
    add_sizes(b,h2,share,mvV,Vc,lamV,wV,hj,b->Am,q1); } else mvV=0;
    /* omega-: B(q, rho) minus the three discs B(u, Rw_u), Rw_u = max(sigma, c_u, c_u/2 + (1 + b0) rho/2) */
    I Rw[3], dRw[3][5], kk=iscale(iadd(ip(1.0),IB0),0.5); wradii(b->c,b->S,rho,Rw);
    if(!first) for(int u=0;u<3;u++){ I val[3]={b->S,b->c[u],iadd(iscale(b->c[u],0.5),imul(kk,rho))}; double top=fmax(val[0].lo,fmax(val[1].lo,val[2].lo)); int f=1;
        for(int k=0;k<3;k++){ if(!(val[k].hi>=top)) continue; if(PLANT==4 && k==2) continue;
            for(int j=0;j<5;j++){ I t; if(k==0) t=ip(j==0? 1.0: 0.0); else { I dcu= j<2? iscale(b->dY[u][j],2.0): ip(j==2? 2.0: 0.0); t= k==1? dcu: iadd(iscale(dcu,0.5),imul(kk,grho[j])); }
                dRw[u][j]= f? t: ihull(dRw[u][j],t); } f=0; } }
    DB w4[4]; w4[0]=(DB){ip(0.0),ip(0.0),Rw[0]}; w4[1]=(DB){ip(1.0),ip(0.0),Rw[1]}; w4[2]=(DB){b->Zx,b->Zy,Rw[2]}; w4[3]=(DB){QX,QY,rho};
    if(!first){ I Lq,Nqx,Nqy,lu[3],nux[3],nuy[3]; arcs53(w4,4,3,&Lq,&Nqx,&Nqy);
        if(DIFFARCS){ I L4[3],N4x[3],N4y[3],L3[3],N3x[3],N3y[3];                               /* the wider form: four discs minus three */
            for(int i=0;i<3;i++){ arcs53(w4,4,i,&L4[i],&N4x[i],&N4y[i]); arcs53(w4,3,i,&L3[i],&N3x[i],&N3y[i]); lu[i]=isub(L3[i],L4[i]); nux[i]=isub(N3x[i],N4x[i]); nuy[i]=isub(N3y[i],N4y[i]); } }
        else for(int i=0;i<3;i++) arcsx(w4,4,i,3,&lu[i],&nux[i],&nuy[i]);
        if(want_dbg){ cdbg.Lq=Lq; for(int i=0;i<3;i++) cdbg.lu[i]=lu[i]; }
        /* d omega- = L_q d rho + N_q . dq - sum over u of ( l_u dt_u + n_u . dC_u ) */
        for(int j=0;j<5;j++){ I t=imul(Lq,grho[j]); for(int u=0;u<3;u++) t=isub(t,imul(lu[u],dRw[u][j]));
            if(j<2 && PLANT!=1) t=isub(t,iadd(imul(nux[2],dCz[j][0]),imul(nuy[2],dCz[j][1]))); if(j==3) t=iadd(t,Nqx); if(j==4) t=iadd(t,Nqy); WO[j]=t; if(!finite_i(t)) mvO=0; } }
    I Rwc[3]; wradii(b->cc,b->SC,rhoc,Rwc);
    DiscI o[4]; o[0]=(DiscI){0.0,0.0,Rwc[0]}; o[1]=(DiscI){1.0,0.0,Rwc[1]}; o[2]=(DiscI){b->zcx,b->zcy,{Rwc[2].lo-b->zce,up_add(Rwc[2].hi,b->zce)}}; o[3]=(DiscI){xc,yc,rhoc};
    I U4=UA4(o,4), U3=UA4(o,3); I Oc={U4.lo-U3.hi,up_add(U4.hi,-U3.lo)}; if(Oc.lo<0) Oc.lo=0; if(Oc.hi<Oc.lo) Oc.hi=Oc.lo;
    if(mvO) for(int j=0;j<5;j++){ lamO[j]=midd(WO[j]); wO[j]=hwid(WO[j],lamO[j]); }
    add_sizes(b,h2,share,mvO,Oc,lamO,wO,hj,0.0,q2);
    if(want_dbg){ cdbg.have=1; for(int u=0;u<3;u++) cdbg.Rw[u]=Rw[u]; cdbg.rho=rho; cdbg.Vc=Vc; cdbg.Oc=Oc; cdbg.share=share; cdbg.mvV=mvV; cdbg.mvO=mvO;
        for(int j=0;j<5;j++){ cdbg.grho[j]= first? ip(0.0): grho[j]; if(mvV){ cdbg.WV[j]=WV[j]; cdbg.lamV[j]=lamV[j]; cdbg.wV[j]=wV[j]; } if(mvO){ cdbg.WO[j]=WO[j]; cdbg.lamO[j]=lamO[j]; cdbg.wO[j]=wO[j]; } } } }

/* ---------- the box ---------- */
/* sA >= integral over the box of sigma A (finer rooms), I0 >= integral over the box of sigma F0(|E|) (E of SPEC_CUT, no slack) */
static void first_old(double s0,double s1,double f0,double f1,double t0,double t1,double* sA,double* I0){
    Box b; box_setup(&b,s0,s1,f0,f1,t0,t1); I vol=imul(imul(b.HS,b.HF),b.HT);
    double mean=up_mul(s1,b.Ap);
    DB d3[3]; d3[0]=(DB){ip(0.0),ip(0.0),b.s[0]}; d3[1]=(DB){ip(1.0),ip(0.0),b.s[1]}; d3[2]=(DB){b.Zx,b.Zy,b.s[2]};
    I L[3],Nx[3],Ny[3]; for(int i=0;i<3;i++) arcs53(d3,3,i,&L[i],&Nx[i],&Ny[i]);
    I dCz[2][2]={{b.cf,b.sf},{ineg(imul(b.S,b.sf)),imul(b.S,b.cf)}}, W[3]; int ok=1;
    for(int j=0;j<3;j++){ I t=ip(0.0); for(int u=0;u<3;u++) t=iadd(t,imul(L[u],b.ds[u][j])); if(j<2) t=iadd(t,iadd(imul(Nx[2],dCz[j][0]),imul(Ny[2],dCz[j][1]))); W[j]=t; if(!finite_i(t)) ok=0; }
    if(ok){ double hj[3]={b.HS.hi,b.HF.hi,b.HT.hi}, e1=0, lam0=midd(W[0]);
        for(int j=0;j<3;j++){ double m=midd(W[j]); e1=up_add(e1,up_mul(up_mul(hwid(W[j],m),hj[j]),0.25)); }
        DiscI e[3]; e[0]=(DiscI){0.0,0.0,b.sc[0]}; e[1]=(DiscI){1.0,0.0,b.sc[1]}; e[2]=(DiscI){b.zcx,b.zcy,{b.sc[2].lo-b.zce,up_add(b.sc[2].hi,b.zce)}};
        I Ac=UA4(e,3);
        /* A <= A(c) + lambda.xi + sum w |xi|: the mean of sigma A is at most sigma_c A(c) + lambda_sigma h_sigma^2/12 + sigma_c e1 */
        double m=up_add(up_add(up_mul(b.SC.hi,Ac.hi),idiv(imul(ip(lam0),isqr(b.HS)),ip(12.0)).hi),up_mul(b.SC.hi,e1)); if(m<mean) mean=m; }
    *sA=up_mul(vol.hi,mean);
    I R0=Rold(ip(s0),ip(t0),0), Rz=Rold(ip(s0),ip(t0),1); Pt z0=polar(s0,b.FC); double rz=Rz.lo-up_add(up_mul(s0,b.eta),z0.eps);
    DiscI E[3]; E[0]=(DiscI){0.0,0.0,{R0.lo,R0.lo}}; E[1]=(DiscI){1.0,0.0,{R0.lo,R0.lo}}; E[2]=(DiscI){z0.x,z0.y,{rz,rz}};
    double El=union_lo(E,3); *I0=up_mul(vol.hi,up_mul(s1,F0i(El).hi)); }
static double grid_side(double target){ int k; double fr=frexp(target,&k); int m=(int)floor(fr*8.0); if(m<4) m=4; if(m>7) m=7; return ldexp((double)m,k-3); }
static double phi_min(double s1){ return iacos_pt(idiv(ip(1.0),iscale(ip(s1),2.0)).lo).hi; }
typedef struct { double I3a, I3b, I3c, I3d, I0, Abar, mb, tcell; long cells, j0; int nv; double v[NVMAX], q1[NVMAX], q2[NVMAX]; } BoxOut;
static double VLO=0.1, VHI=12.0; static int KC=128, KD=256;
/* Lemma V of SPEC_ORD 4.3 (with the option O1 of section 7 if x1 is given). Nodes v[0..n-1], numbers x2[j] >= Q2bar(v_j) and x1[j] >= X1bar(v_j),
   both made nonincreasing by the caller, Abar >= the mean of A. K parts per piece. geo = 0: the chord of the upper bounds, taken at the
   middle of a part ((iii)) and at its left end ((ii)), as in the SPEC. geo = 1 (option O5 of the SPEC, revision d, in the form with the left value): ln Q is convex
   in v (Hoelder), so Q(v) <= Q(v_j)^(1 - th) Q(v_(j+1))^th; its value at the left end of the part is used for the whole part, where the
   integrand v^(3/2) exp(-v x) with a constant x is log-concave. Returns a lower bound of the integral over v of v^(3/2) max(P_iii, P_ii) in means. */
static double lemmaV(int n,const double* v,double Abar,const double* x2,const double* x1,int K,int geo){ double tot=0; static __thread double g1[1025], g2[1025]; if(K>1024) K=1024;
    if(geo){ int Kp=1; while(Kp<K) Kp*=2; K=Kp; }
    for(int j=0;j+1<n;j++){ double va=v[j], vb=v[j+1], dv=up_add(vb,-va); I den=isub(ip(vb),ip(va));
        if(geo){ g2[0]=x2[j]; g2[K]=x2[j+1]; if(x1){ g1[0]=x1[j]; g1[K]=x1[j+1]; }
            for(int st=K;st>1;st/=2) for(int k=st/2;k<K;k+=st){ g2[k]=isqrt(ip(up_mul(g2[k-st/2],g2[k+st/2]))).hi; if(g2[k]>g2[k-st/2]) g2[k]=g2[k-st/2];
                if(x1){ g1[k]=isqrt(ip(up_mul(g1[k-st/2],g1[k+st/2]))).hi; if(g1[k]>g1[k-st/2]) g1[k]=g1[k-st/2]; } } }
        double u=va;
        for(int k=0;k<K;k++){ double w= k==K-1? vb: up_add(va,up_mul(dv,(double)(k+1)/K)); if(w>vb) w=vb; if(w<u) w=u;          /* ends rounded up: th(u) >= k/K */
            if(w>u){ I m=iscale(iadd(ip(u),ip(w)),0.5), r=isqrt(imul(ip(u),ip(w))); double r34=imul(r,isqrt(r)).lo, wid=w-u, xx;
                if(geo) xx=up_add(Abar,g2[k]);
                else { I th=idiv(isub(m,ip(va)),den); if(th.lo<0) th.lo=0; if(th.hi>1) th.hi=1; xx=iadd(ip(Abar),iadd(ip(x2[j]),imul(isub(ip(x2[j+1]),ip(x2[j])),th))).hi; }
                double p3=r34*iexpn(imul(m,ip(xx))).lo, best=p3;
                if(x1){ double c1;
                    if(geo) c1=g1[k];
                    else { I th=idiv(isub(ip(u),ip(va)),den); if(th.lo<0) th.lo=0; if(th.hi>1) th.hi=1; c1=iadd(ip(x1[j]),imul(isub(ip(x1[j+1]),ip(x1[j])),th)).hi; if(c1>x1[j]) c1=x1[j]; }
                    double p2=r34*iexpn(imul(m,ip(Abar))).lo-up_mul(c1,up_mul(up_mul(w,w),isqrt(ip(w)).hi)); if(p2>best) best=p2; }
                if(best>0) tot+=wid*best; }
            u=w; } }
    return tot; }
/* one box. hq: side of the squares; N1^3 parts of the box for Abar+ and the old term */
static void do_box(double s0,double s1,double f0,double f1,double t0,double t1,double hq,int N1,int M,int K,BoxOut* o,Stat* st){ (void)M; (void)K;
    Box b; box_setup(&b,s0,s1,f0,f1,t0,t1); I vol=imul(imul(b.HS,b.HF),b.HT);
    double a1=0,a0=0;
    for(int i=0;i<N1;i++) for(int j=0;j<N1;j++) for(int k=0;k<N1;k++){
        double u0= i==0? s0: s0+(s1-s0)*((double)i/N1), u1= i==N1-1? s1: s0+(s1-s0)*((double)(i+1)/N1);
        double v0= j==0? f0: f0+(f1-f0)*((double)j/N1), v1= j==N1-1? f1: f0+(f1-f0)*((double)(j+1)/N1);
        double w0= k==0? t0: t0+(t1-t0)*((double)k/N1), w1= k==N1-1? t1: t0+(t1-t0)*((double)(k+1)/N1);
        double pA,p0; first_old(u0,u1,v0,v1,w0,w1,&pA,&p0); a1=up_add(a1,pA); a0=up_add(a0,p0); }
    I Rz=Rold(b.S,b.T,1), R0=Rold(b.S,b.T,0); double Eup=up_mul(IPI.hi,up_add(up_mul(2.0,up_mul(R0.hi,R0.hi)),up_mul(Rz.hi,Rz.hi)));       /* a number above |E0| (only to place the window) */
    box_sizes(&b,VLO/Eup,VHI/b.Am,4); int n=b.nv;
    double q1[NVMAX],q2[NVMAX]; for(int j=0;j<n;j++){ q1[j]=0; q2[j]=0; }
    double tc=omp_get_wtime(); long c0=st->cells;
    double h=grid_side(hq), rz=up_add(b.R[2].hi,b.ezb), Rm=fmax(b.R[0].hi,b.R[1].hi);
    double xl=fmin(-Rm,b.zcx-rz), xh=fmax(up_add(1.0,Rm),up_add(b.zcx,rz)), yl=fmin(-Rm,b.zcy-rz), yh=fmax(Rm,up_add(b.zcy,rz));
    long i0=(long)floor(xl/h)-1, i1=(long)ceil(xh/h)+1, j0=(long)floor(yl/h)-1, j1=(long)ceil(yh/h)+1;
    for(long i=i0;i<i1;i++) for(long j=j0;j<j1;j++) cell(&b,(double)i*h,(double)j*h,h,st,q1,q2);
    o->tcell=omp_get_wtime()-tc; o->cells=st->cells-c0;
    /* Lemma J: m_b = integral of sigma over b = |b| sigma_c; the means with the weight sigma. The sums of the cells are (integral)/|b|. */
    I mb=imul(vol,b.SC); double Abar=up_div(a1,mb.lo); o->Abar=Abar; o->nv=n; o->j0=b.j0; o->mb=mb.lo;
    for(int j=0;j<n;j++){ o->v[j]=b.v[j]; q1[j]=up_div(q1[j],b.SC.lo); q2[j]=up_div(q2[j],b.SC.lo); }
    for(int j=1;j<n;j++){ if(q1[j]>q1[j-1]) q1[j]=q1[j-1]; if(q2[j]>q2[j-1]) q2[j]=q2[j-1]; }           /* Lemma V, step 1 */
    for(int j=0;j<n;j++){ o->q1[j]=q1[j]; o->q2[j]=q2[j]; }
    double c43=idiv(iscale(isqr(IPI),4.0),ip(3.0)).lo, k0=c43*mb.lo;                                 /* (4 pi^2/3) m_b from below */
    o->I3a=k0*lemmaV(n,b.v,Abar,q2,NULL,4,0);
    if(WITHO1){ o->I3b=k0*lemmaV(n,b.v,Abar,q2,q1,4,0); o->I3c=k0*lemmaV(n,b.v,Abar,q2,q1,KC,0); o->I3d=k0*lemmaV(n,b.v,Abar,q2,q1,KD,1); }
    else { o->I3b=o->I3a; o->I3c=k0*lemmaV(n,b.v,Abar,q2,NULL,KC,0); o->I3d=k0*lemmaV(n,b.v,Abar,q2,NULL,KD,1); }
    if(o->I3b<o->I3a) o->I3b=o->I3a; if(o->I3c<o->I3b) o->I3c=o->I3b; if(o->I3d<o->I3c) o->I3d=o->I3c;                /* each is a lower bound of the same integral */
    o->I0=a0; }
/* the gain of a box per unit of volume, (3/(2 pi)) (I3 - I0)/|b|, floats, for the screen only */
static double gain(const BoxOut* o,double I3){ double g=I3-o->I0; return g>0? 0.477464829*g: 0.0; }

/* ---------- modes ---------- */
static void mode_pt(char** a){ double sg=atof(a[2]),ph=atof(a[3]),ta=atof(a[4]),hq=atof(a[5]);
    Box b; box_setup(&b,sg,sg,ph,ph,ta,ta); b.nv=3; b.M=4; b.v[0]=ldexp(1.0,-40); b.v[1]=0.0625; b.v[2]=0.25; Stat st; memset(&st,0,sizeof st); double q1[3]={0,0,0},q2[3]={0,0,0};
    double h=grid_side(hq), rz=up_add(b.R[2].hi,b.ezb), Rm=fmax(b.R[0].hi,b.R[1].hi);
    double xl=fmin(-Rm,b.zcx-rz), xh=fmax(up_add(1.0,Rm),up_add(b.zcx,rz)), yl=fmin(-Rm,b.zcy-rz), yh=fmax(Rm,up_add(b.zcy,rz));
    long i0=(long)floor(xl/h)-1, i1=(long)ceil(xh/h)+1, j0=(long)floor(yl/h)-1, j1=(long)ceil(yh/h)+1; double t0=omp_get_wtime();
    for(long i=i0;i<i1;i++) for(long j=j0;j<j1;j++) cell(&b,(double)i*h,(double)j*h,h,&st,q1,q2);
    I R0=Rold(b.S,b.T,0), Rz=Rold(b.S,b.T,1); DiscI E[3]; E[0]=(DiscI){0.0,0.0,R0}; E[1]=(DiscI){1.0,0.0,R0}; E[2]=(DiscI){b.zcx,b.zcy,Rz}; double Ev=UA4(E,3).lo;
    printf("point %g %g %g (squares %g): Y %.6f %.6f %.6f | c %.6f %.6f %.6f | s %.6f %.6f %.6f | R %.6f %.6f %.6f | A %.8f | |W| <= %.4f | Q2 at v = 1/16, 1/4 <= %.4f, %.4f | old F0(|E0|) %.8f | cells %ld, %.1f s\n",
        sg,ph,ta,h,b.Y[0].hi,b.Y[1].hi,b.Y[2].hi,b.c[0].hi,b.c[1].hi,b.c[2].hi,b.s[0].hi,b.s[1].hi,b.s[2].hi,b.R[0].hi,b.R[1].hi,b.R[2].hi,b.Ap,q2[0]/sg,q2[1]/sg,q2[2]/sg,F0i(Ev).hi,st.cells,omp_get_wtime()-t0); }
/* place: one point of (sigma, phi, tau) and one place q (a square of side 2^-30 round it): the numbers of the second table of SPEC_ORD 8.1 */
static void mode_place(char** a){ double sg=atof(a[2]),ph=atof(a[3]),ta=atof(a[4]),x=atof(a[5]),y=atof(a[6]), h=ldexp(1.0,-30);
    Box b; box_setup(&b,sg,sg,ph,ph,ta,ta); b.nv=1; b.M=4; b.v[0]=1.0; Stat st; memset(&st,0,sizeof st); double q1[1]={0},q2[1]={0}; want_dbg=1;
    double x0=floor(x/h)*h, y0=floor(y/h)*h; cell(&b,x0,y0,h,&st,q1,q2); CellDbg D=cdbg; if(!D.have){ printf("no cell at this place (dropped or plain)\n"); return; }
    printf("place %g %g %g %g %g: rho %.6f | t %.6f %.6f %.6f | omega- %.8f | Psi_0, Psi_1, Psi_z, Phi_q %.6f %.6f %.6f %.6f | grad rho %.6f %.6f %.6f %.6f %.6f | grad omega- %.6f %.6f %.6f %.6f %.6f | widths of the last five: %.1e %.1e %.1e %.1e %.1e\n",
        sg,ph,ta,x,y,midd(D.rho),midd(D.Rw[0]),midd(D.Rw[1]),midd(D.Rw[2]),midd(D.Oc),midd(D.lu[0])/midd(D.Rw[0]),midd(D.lu[1])/midd(D.Rw[1]),midd(D.lu[2])/midd(D.Rw[2]),midd(D.Lq)/midd(D.rho),
        midd(D.grho[0]),midd(D.grho[1]),midd(D.grho[2]),midd(D.grho[3]),midd(D.grho[4]),midd(D.WO[0]),midd(D.WO[1]),midd(D.WO[2]),midd(D.WO[3]),midd(D.WO[4]),
        D.WO[0].hi-D.WO[0].lo,D.WO[1].hi-D.WO[1].lo,D.WO[2].hi-D.WO[2].lo,D.WO[3].hi-D.WO[3].lo,D.WO[4].hi-D.WO[4].lo); }
static void mode_box(char** a){ double s0=atof(a[2]),s1=atof(a[3]),f0=atof(a[4]),f1=atof(a[5]),t0=atof(a[6]),t1=atof(a[7]),hq=atof(a[8]); int N1=atoi(a[9]);
    Stat st; memset(&st,0,sizeof st); BoxOut o; double tt=omp_get_wtime(); do_box(s0,s1,f0,f1,t0,t1,hq,N1,4,4,&o,&st); tt=omp_get_wtime()-tt; double vol=(s1-s0)*(f1-f0)*(t1-t0);
    printf("box sigma [%g, %g] phi [%g, %g] tau [%g, %g] squares %g N1 %d: per unit of (sigma, phi, tau): old <= %.6e; gain >= %.6e ((iii), K = 4), %.6e (with O1), %.6e (K = 128), %.6e (geometric, 256); Phi^ >= %.8f, %.8f, %.8f, %.8f; Abar %.5f; sizes %d from %.4g to %.4g; cells %ld (inside %ld, edge %ld, plain %ld, nomv %ld), %.2f s (cells %.2f s, %.1f microseconds per cell)\n",
        s0,s1,f0,f1,t0,t1,grid_side(hq),N1,0.477464829*o.I0/vol,gain(&o,o.I3a)/vol,gain(&o,o.I3b)/vol,gain(&o,o.I3c)/vol,gain(&o,o.I3d)/vol,o.I3a/o.mb,o.I3b/o.mb,o.I3c/o.mb,o.I3d/o.mb,o.Abar,o.nv,o.v[0],o.v[o.nv-1],o.cells,st.inside,st.edge,st.plain,st.nomv,tt,o.tcell,1e6*o.tcell/(o.cells+1e-9));
    if(getenv("CORD_V")) for(int j=0;j<o.nv;j++) printf("  v %.5f  v*Abar %.3f  X1bar %.5f  Q2bar %.5f\n",o.v[j],o.v[j]*o.Abar,o.q1[j],o.q2[j]); }

/* ---------- check: random cells, sampled points against the enclosures and the bounds ---------- */
static uint64_t rs_=88172645463325252ULL; static double rnd(void){ rs_^=rs_<<13; rs_^=rs_>>7; rs_^=rs_<<17; return (double)(rs_>>11)/9007199254740992.0; }
/* floats at a point: rho, in W or not, V and omega- (areas by the exact union at point discs) */
static int pt_vals(double sg,double ph,double ta,double x,double y,double* rho_,double* V_,double* O_){
    double a=0.85,b0=0.5, zx=sg*cos(ph), zy=sg*sin(ph), sp=sqrt(1+sg*sg-2*sg*cos(ph)), Yz=fmin(((1+a)*sg-a)/2,(1+b0)*sg/2);
    double Y[3]={1+Yz-sp,1+Yz-sg,Yz}, r[3]={1,1,sg}, cx[3]={0,1,zx}, cy[3]={0,0,zy}, d[3],c[3],s[3], g=1e300,H=1e300,dl=1e300; int out=1;
    for(int u=0;u<3;u++){ d[u]=hypot(x-cx[u],y-cy[u]); c[u]=2*(Y[u]+ta); s[u]=fmax(sg,c[u]); if(d[u]-Y[u]<g) g=d[u]-Y[u]; if(d[u]-a*r[u]<H) H=d[u]-a*r[u]; if(d[u]<dl) dl=d[u]; if(d[u]<s[u]) out=0; }
    double rho=fmax(2*(g-ta)/(1+b0),(2*(g-ta)-H)/a); *rho_=rho; *V_=0; *O_=0; if(!(rho>0)) return 0;
    DiscI e[4],o[4]; for(int u=0;u<3;u++){ e[u]=(DiscI){cx[u],cy[u],{s[u],s[u]}}; double Rw=fmax(s[u],c[u]/2+(1+b0)*rho/2); o[u]=(DiscI){cx[u],cy[u],{Rw,Rw}}; }
    e[3]=(DiscI){x,y,{rho,rho}}; o[3]=e[3]; I v=UA4(e,4), u4=UA4(o,4), u3=UA4(o,3); *V_=midd(v); *O_=midd(u4)-midd(u3); if(*O_<0) *O_=0;
    return out && rho<dl; }
/* a second look at one cell and one size with NB random points: 1 if the bounds q1, q2 are below the sampled means by more than 5 standard errors */
static int relook(const Box* b,double x0,double y0,double h,double v,double q1,double q2,long NB,int* w1,int* w2){ double m1=0,m2=0,s1=0,s2=0;
    for(long k=0;k<NB;k++){ double sg=b->s0+(b->s1-b->s0)*rnd(), ph=b->f0+(b->f1-b->f0)*rnd(), ta=b->t0+(b->t1-b->t0)*rnd(), x=x0+h*rnd(), y=y0+h*rnd(), r,V,O;
        if(pt_vals(sg,ph,ta,x,y,&r,&V,&O)){ double e1=sg*exp(-v*V), e2=sg*exp(-v*O); m1+=e1; m2+=e2; s1+=e1*e1; s2+=e2*e2; } }
    m1/=NB; m2/=NB; double se1=sqrt(fmax(0,s1/NB-m1*m1)/NB), se2=sqrt(fmax(0,s2/NB-m2*m2)/NB);
    *w1= q1<(m1-5*se1)*h*h; *w2= q2<(m2-5*se2)*h*h;
    if((*w1||*w2) && getenv("CORD_DBG")) printf("  second look: box [%.5f, %.5f] [%.5f, %.5f] [%.5f, %.5f] cell %.6f %.6f h %g v %.5g: V bound %.5e mean %.5e +- %.1e | omega- bound %.5e mean %.5e +- %.1e\n",b->s0,b->s1,b->f0,b->f1,b->t0,b->t1,x0,y0,h,v,q1,m1*h*h,se1*h*h,q2,m2*h*h,se2*h*h);
    return *w1||*w2; }
/* floats: the lengths |Psi_u| (u = 0, 1, z) and |Phi_q| at a point, by NA angles */
static int PSI_NA=3000;
static void psi_pt(double sg,double ph,double ta,double x,double y,double* len,double* tt,double* rho_){ int NA=PSI_NA;
    double a=0.85,b0=0.5, zx=sg*cos(ph), zy=sg*sin(ph), sp=sqrt(1+sg*sg-2*sg*cos(ph)), Yz=fmin(((1+a)*sg-a)/2,(1+b0)*sg/2);
    double Y[3]={1+Yz-sp,1+Yz-sg,Yz}, r[3]={1,1,sg}, cx[4]={0,1,zx,x}, cy[4]={0,0,zy,y}, d[3], g=1e300,H=1e300, R[4];
    for(int u=0;u<3;u++){ d[u]=hypot(x-cx[u],y-cy[u]); if(d[u]-Y[u]<g) g=d[u]-Y[u]; if(d[u]-a*r[u]<H) H=d[u]-a*r[u]; }
    double rho=fmax(2*(g-ta)/(1+b0),(2*(g-ta)-H)/a); *rho_=rho; for(int u=0;u<3;u++){ R[u]=fmax(fmax(sg,2*(Y[u]+ta)),Y[u]+ta+(1+b0)*rho/2); tt[u]=R[u]; } R[3]=rho;
    for(int u=0;u<4;u++){ int cnt=0; for(int k=0;k<NA;k++){ double th=6.283185307179586*(k+0.5)/NA, px=cx[u]+R[u]*cos(th), py=cy[u]+R[u]*sin(th); int ok=1;
            for(int w=0;w<3;w++) if(w!=u && hypot(px-cx[w],py-cy[w])<R[w]) ok=0;
            if(u<3 && !(hypot(px-x,py-y)<rho)) ok=0; cnt+=ok; } len[u]=6.283185307179586*cnt/NA; } }
/* floats: one of the two common points of two circles (which = 0, 1); 0 if there is none */
static int circ2(double x1,double y1,double r1,double x2,double y2,double r2,int which,double* px,double* py){ double dx=x2-x1, dy=y2-y1, d=hypot(dx,dy); if(!(d>1e-9) || d>=r1+r2 || d<=fabs(r1-r2)) return 0;
    double a=(d*d+r1*r1-r2*r2)/(2*d), h2=r1*r1-a*a; if(!(h2>0)) return 0; double hh=sqrt(h2)*(which? 1: -1); *px=x1+(a*dx-hh*dy)/d; *py=y1+(a*dy+hh*dx)/d; return 1; }
static void mode_check(char** a){ long N=atol(a[2]); rs_^=(uint64_t)atol(a[3])*2654435761ULL; double eta=atof(a[4]); int NP=128; int ARCS= getenv("CORD_ARCS")!=NULL; if(ARCS) NP=48;       /* CORD_ARCS: the arcs only, at the 32 corners and 16 more points of each cell */
    long npsi=0,bad_psi=0,bad_t=0,flagged=0,sig1=0,sig2=0,tested=0,bad_rho=0,bad_mvV=0,bad_mvO=0,bad_sh=0,bad1=0,bad2=0,npt=0,nin=0,nomvV=0,nomvO=0; double sb1=0,sm1=0,sb2=0,sm2=0; want_dbg=1;
    int EDGE= getenv("CORD_EDGE")!=NULL;      /* CORD_EDGE: half of the boxes at the edges of the domain, half of the cells where the circle of B(q, rho) passes a common point of two of the circles */
    while(tested<N){ double sg=1.0+3.0*rnd()*rnd(), ta=2.0*rnd()*rnd(), pm=acos(1/(2*sg)), ph=pm+(M_PI-pm)*rnd();
        if(EDGE && rnd()<0.5){ int e=(int)(4*rnd()); if(e==0){ sg=1.0+0.06*rnd(); pm=acos(1/(2*sg)); ph=pm+(M_PI-pm)*rnd(); } if(e==1) ph=M_PI-0.25*rnd()*rnd(); if(e==2) ph=pm+0.05*rnd(); if(e==3 || rnd()<0.3) ta=0.04*rnd()*rnd(); }
        double sc=sg+2*ta;
        double s0=sg,s1=sg+eta*sc*rnd(), t0=ta,t1=ta+0.5*eta*sc*rnd(), f0=ph,f1=ph+eta*sc/sg*rnd(); if(f1>3.14159) continue; if(s0<=1.0001) continue;
        Box b; box_setup(&b,s0,s1,f0,f1,t0,t1); double Eup=3.15*(2*b.R[0].hi*b.R[0].hi+b.R[2].hi*b.R[2].hi); box_sizes(&b,VLO/Eup,VHI/b.Am,2); int n=b.nv;
        double h=grid_side(eta*sc), R=fmax(b.R[0].hi,b.R[2].hi);
        for(int tries=0;tries<40 && tested<N;tries++){ double u=rnd(); int w=(int)(3*rnd()); double cxw= w==0? 0: w==1? 1: b.zcx, cyw= w==2? b.zcy: 0, ang=6.2831853*rnd(), rr=b.s0+(R-b.s0)*u;
            double qx=cxw+rr*cos(ang), qy=cyw+rr*sin(ang);
            if(EDGE && rnd()<0.5){ int pr=(int)(3*rnd()), wh=(int)(2*rnd()), u1= pr==2? 1: 0, u2= pr==0? 1: 2; double a2=6.2831853*rnd(), sgc=(s0+s1)/2, phc=(f0+f1)/2, tac=(t0+t1)/2, ux[3]={0,1,sgc*cos(phc)}, uy[3]={0,0,sgc*sin(phc)};
                int sv=PSI_NA; PSI_NA=1; for(int it=0;it<8;it++){ double len[4],tt[3],rr2,px,py; psi_pt(sgc,phc,tac,qx,qy,len,tt,&rr2); if(!(rr2>0) || !circ2(ux[u1],uy[u1],tt[u1],ux[u2],uy[u2],tt[u2],wh,&px,&py)) break; qx=px+rr2*cos(a2); qy=py+rr2*sin(a2); } PSI_NA=sv;
                qx+=(2*rnd()-1)*h; qy+=(2*rnd()-1)*h; }
            double x0=floor(qx/h)*h, y0=floor(qy/h)*h; Stat st; memset(&st,0,sizeof st); double q1[NVMAX],q2[NVMAX]; for(int j=0;j<n;j++){ q1[j]=0; q2[j]=0; }
            cell(&b,x0,y0,h,&st,q1,q2); if(!st.cells) continue; tested++; tries=40;
            double m1[NVMAX],m2[NVMAX],v1[NVMAX],v2[NVMAX]; for(int j=0;j<n;j++){ m1[j]=0; m2[j]=0; v1[j]=0; v2[j]=0; } int cnt=0; CellDbg D=cdbg; if(D.have){ if(!D.mvV) nomvV++; if(!D.mvO) nomvO++; }
            double xc=x0+h/2,yc=y0+h/2, sgc=(s0+s1)/2, phc=(f0+f1)/2, tac=(t0+t1)/2, rc,Vc,Oc; pt_vals(sgc,phc,tac,xc,yc,&rc,&Vc,&Oc);
            for(int k=0;k<NP;k++){ double xi[5]; for(int j=0;j<5;j++) xi[j]= k<32? ((k>>j)&1? 0.5: -0.5): rnd()-0.5;
                double sgp=sgc+xi[0]*(s1-s0), php=phc+xi[1]*(f1-f0), tap=tac+xi[2]*(t1-t0), x=xc+xi[3]*h, y=yc+xi[4]*h, r,V,O; int in=pt_vals(sgp,php,tap,x,y,&r,&V,&O); npt++;
                if(D.have && D.mvO && (ARCS || (k>=(EDGE? 24: 32) && k<40))){ double len[4],tt[3],rr; psi_pt(sgp,php,tap,x,y,len,tt,&rr); npsi++;
                    for(int u=0;u<3;u++){ double l=tt[u]*len[u], tol=0.02*tt[u]; if(l<D.lu[u].lo-tol || l>D.lu[u].hi+tol){ bad_psi++;
                            if(getenv("CORD_DBG")) printf("  arc %d: box [%.6f, %.6f] [%.6f, %.6f] [%.6f, %.6f] cell %.6f %.6f h %g point %.6f %.6f %.6f %.6f %.6f: t l = %.5f, enclosure [%.5f, %.5f], t %.5f in [%.5f, %.5f], rho %.5f in [%.5f, %.5f]\n",u,s0,s1,f0,f1,t0,t1,x0,y0,h,sgp,php,tap,x,y,l,D.lu[u].lo,D.lu[u].hi,tt[u],D.Rw[u].lo,D.Rw[u].hi,rr,D.rho.lo,D.rho.hi); }
                        if(tt[u]<D.Rw[u].lo-1e-9 || tt[u]>D.Rw[u].hi+1e-9) bad_t++; }
                    { double l=rr*len[3], tol=0.02*rr; if(l<D.Lq.lo-tol || l>D.Lq.hi+tol){ bad_psi++; if(getenv("CORD_DBG")) printf("  arc q: cell %.6f %.6f point %.6f %.6f %.6f %.6f %.6f: rho l = %.5f, enclosure [%.5f, %.5f]\n",x0,y0,sgp,php,tap,x,y,l,D.Lq.lo,D.Lq.hi); } } }
                if(D.have){ if(r<D.rho.lo-1e-9 || r>D.rho.hi+1e-9) bad_rho++;
                    double hh[5]={s1-s0,f1-f0,t1-t0,h,h}, lo=0,hi=0,lo2=0,hi2=0; for(int j=0;j<5;j++){ double t=xi[j]*hh[j];
                        if(D.mvV){ lo+=fmin(D.WV[j].lo*t,D.WV[j].hi*t); hi+=fmax(D.WV[j].lo*t,D.WV[j].hi*t); } if(D.mvO){ lo2+=fmin(D.WO[j].lo*t,D.WO[j].hi*t); hi2+=fmax(D.WO[j].lo*t,D.WO[j].hi*t); } }
                    if(D.mvV && (V-Vc<lo-1e-7 || V-Vc>hi+1e-7)) bad_mvV++;
                    if(D.mvO && (O-Oc<lo2-1e-7 || O-Oc>hi2+1e-7)){ bad_mvO++; if(getenv("CORD_DBG") && bad_mvO<6) printf("  mvO: box %.4f %.4f %.4f cell %.4f %.4f h %g xi %.2f %.2f %.2f %.2f %.2f: dO %.3e in [%.3e, %.3e]\n",sgc,phc,tac,xc,yc,h,xi[0],xi[1],xi[2],xi[3],xi[4],O-Oc,lo2,hi2); } }
                if(k>=32){ cnt++; if(in){ nin++; for(int j=0;j<n;j++){ double e1=sgp*exp(-b.v[j]*V), e2=sgp*exp(-b.v[j]*O); m1[j]+=e1; m2[j]+=e2; v1[j]+=e1*e1; v2[j]+=e2*e2; } } } }
            if(D.have){ int k=0; for(int j=0;j<n;j++) if(m1[j]>0) k++; (void)k; }
            { double fr=0; for(int j=0;j<1;j++) fr=m2[0]; (void)fr; }
            if(!ARCS) for(int j=0;j<n;j+=3){ double mm1=m1[j]/cnt*h*h, mm2=m2[j]/cnt*h*h; sb1+=q1[j]; sm1+=mm1; sb2+=q2[j]; sm2+=mm2;
                double se1=sqrt(fmax(0,v1[j]/cnt-(m1[j]/cnt)*(m1[j]/cnt))/cnt)*h*h, se2=sqrt(fmax(0,v2[j]/cnt-(m2[j]/cnt)*(m2[j]/cnt))/cnt)*h*h;      /* standard error of the sampled mean */
                if(q1[j]<mm1*(1-1e-9)-1e-300) bad1++; if(q2[j]<mm2*(1-1e-9)-1e-300) bad2++;
                if(q1[j]<mm1-5*se1-1e-300 || q2[j]<mm2-5*se2-1e-300){ int w1,w2; relook(&b,x0,y0,h,b.v[j],q1[j],q2[j],20000,&w1,&w2); sig1+=w1; sig2+=w2; flagged++; } } } }
    printf("check: width %g, %ld cells, %ld points (%ld in W); rho outside its enclosure %ld; points with the arcs compared %ld: an arc Psi_u or Phi_q outside [Psi-, Psi+] %ld, a radius t_u outside %ld; (MV) broken for V %ld, for omega- %ld; cells without (MV): V %ld, omega- %ld; size-and-cell pairs with the bound below the sampled mean: V %ld, omega- %ld, flagged at 96 points %ld, of these still below at 20000 points: V %ld, omega- %ld; sum of bounds / sum of sampled means: V %.3f, omega- %.3f\n",
        eta,tested,npt,nin,bad_rho,npsi,bad_psi,bad_t,bad_mvV,bad_mvO,nomvV,nomvO,bad1,bad2,flagged,sig1,sig2,sb1/sm1,sb2/sm2); (void)bad_sh; }


/* boxmc: the whole loop over the cells of one box against a plain Monte Carlo sum over (sigma, phi, tau, q); floats, a test only */
static void mode_boxmc(char** a){ double s0=atof(a[2]),s1=atof(a[3]),f0=atof(a[4]),f1=atof(a[5]),t0=atof(a[6]),t1=atof(a[7]),hq=atof(a[8]); long NB=atol(a[9]); rs_^=(uint64_t)atol(a[10])*2654435761ULL;
    Stat st; memset(&st,0,sizeof st); BoxOut o; do_box(s0,s1,f0,f1,t0,t1,hq,2,2,4,&o,&st);
    Box b; box_setup(&b,s0,s1,f0,f1,t0,t1); double R=1.25*fmax(b.R[0].hi,b.R[2].hi)+0.5, xl=fmin(-R,b.zcx-R), xh=fmax(1+R,b.zcx+R), yl=fmin(-R,b.zcy-R), yh=fmax(R,b.zcy+R), AR=(xh-xl)*(yh-yl);
    int n=o.nv; double m1[NVMAX],m2[NVMAX],v1[NVMAX],v2[NVMAX], mA=0; for(int j=0;j<n;j++){ m1[j]=m2[j]=v1[j]=v2[j]=0; } long far=0;
    for(long k=0;k<NB;k++){ double sg=s0+(s1-s0)*rnd(), ph=f0+(f1-f0)*rnd(), ta=t0+(t1-t0)*rnd(), x=xl+(xh-xl)*rnd(), y=yl+(yh-yl)*rnd(), r,V,O;
        if(pt_vals(sg,ph,ta,x,y,&r,&V,&O)){ if(hypot(x,y)>fmax(b.R[0].hi,b.R[2].hi)+s1+1e-9 ) far++;
            for(int j=0;j<n;j++){ double e1=sg*exp(-o.v[j]*V), e2=sg*exp(-o.v[j]*O); m1[j]+=e1; m2[j]+=e2; v1[j]+=e1*e1; v2[j]+=e2*e2; } }
        if(k<2000){ double zx=sg*cos(ph), zy=sg*sin(ph), sp=hypot(zx-1,zy), Yz=fmin((1.85*sg-0.85)/2,0.75*sg); double c0=2*(1+Yz-sp+ta), c1=2*(1+Yz-sg+ta), cz=2*(Yz+ta);
            DiscI e[3]={{0,0,{fmax(sg,c0),fmax(sg,c0)}},{1,0,{fmax(sg,c1),fmax(sg,c1)}},{zx,zy,{fmax(sg,cz),fmax(sg,cz)}}}; mA+=sg*midd(UA4(e,3)); } }
    double sc=(s0+s1)/2; int bad=0; printf("boxmc: sigma [%g, %g] phi [%g, %g] tau [%g, %g] squares %g, %ld points; places of W beyond the radius of the box setup: %ld; Abar %.5f against the sampled %.5f\n",s0,s1,f0,f1,t0,t1,grid_side(hq),NB,far,o.Abar,mA/2000/sc);
    for(int j=0;j<n;j++){ double e1=m1[j]/NB, e2=m2[j]/NB, se1=sqrt(fmax(0,v1[j]/NB-e1*e1)/NB), se2=sqrt(fmax(0,v2[j]/NB-e2*e2)/NB), k=AR/sc; e1*=k; e2*=k; se1*=k; se2*=k;
        int w= (o.q1[j]<e1-4*se1) || (o.q2[j]<e2-4*se2); bad+=w;
        if(j%3==0 || w) printf("  v %.5g: Q1bar bound %.5e, sampled %.5e +- %.1e, ratio %.4f | Q2bar bound %.5e, sampled %.5e +- %.1e, ratio %.4f %s\n",o.v[j],o.q1[j],e1,se1,o.q1[j]/e1,o.q2[j],e2,se2,o.q2[j]/e2,w?"BOUND BELOW":""); }
    printf("  sizes with a bound more than 4 standard errors below the sampled value: %d of %d\n",bad,n); }


/* lv: Lemma V against a fine numerical integral for made-up tables x(v) = A + sum c_i exp(-v w_i) (and X1(v) = sum c_i exp(-v (A + w_i))) */
static void mode_lv(char** a){ int N=atoi(a[2]); rs_^=(uint64_t)atol(a[3])*2654435761ULL; int bad=0; double worst[4]={1,1,1,1}, best[4]={0,0,0,0};
    for(int t=0;t<N;t++){ double A=5+100*rnd(), c[6], w[6]; int nc=1+(int)(6*rnd()); for(int i=0;i<nc;i++){ c[i]=3*A*rnd()/nc; w[i]=A*(0.02+2*rnd()*rnd()); }
        Box b; b.nv=0; box_sizes(&b,0.1/(4*A),12.0/A,4); int n=b.nv; double x2[NVMAX],x1[NVMAX];
        for(int j=0;j<n;j++){ x2[j]=0; x1[j]=0; for(int i=0;i<nc;i++){ x2[j]+=c[i]*exp(-b.v[j]*w[i]); x1[j]+=c[i]*exp(-b.v[j]*(A+w[i])); } x2[j]*=1+1e-12; x1[j]*=1+1e-12; }
        double r[4]={lemmaV(n,b.v,A,x2,NULL,4,0),lemmaV(n,b.v,A,x2,x1,4,0),lemmaV(n,b.v,A,x2,x1,KC,0),lemmaV(n,b.v,A,x2,x1,KD,1)};
        /* the true integrals over the window: of v^(3/2) P_iii and of v^(3/2) max(P_iii, P_ii), by the midpoint rule on 200000 parts in ln v */
        double lo=log(b.v[0]), hi=log(b.v[n-1]), T3=0, Tm=0; int NN=200000;
        for(int k=0;k<NN;k++){ double v=exp(lo+(hi-lo)*(k+0.5)/NN), q=0, x=0; for(int i=0;i<nc;i++){ q+=c[i]*exp(-v*w[i]); x+=c[i]*exp(-v*(A+w[i])); }
            double p3=exp(-v*(A+q)), p2=exp(-v*A)-v*x, f=v*v*sqrt(v)*(hi-lo)/NN; T3+=f*p3; Tm+=f*(p3>p2? p3: p2); }
        double ref[4]={T3,Tm,Tm,Tm};
        for(int k=0;k<4;k++){ double q=r[k]/ref[k]; if(q>1+1e-7) bad++; if(q<worst[k]) worst[k]=q; if(q>best[k]) best[k]=q; } }
    printf("lv: %d made-up tables; results above the numerical integral: %d; ratio to it, least and largest: (iii) K = 4: %.5f %.5f | with O1, K = 4: %.5f %.5f | K = %d: %.5f %.5f | geometric, %d: %.5f %.5f\n",N,bad,worst[0],best[0],worst[1],best[1],KC,worst[2],best[2],KD,worst[3],best[3]); }


/* shtest: the share against a Monte Carlo value for random t and a */
static void mode_shtest(char** a){ int N=atoi(a[2]); rs_^=(uint64_t)atol(a[3])*2654435761ULL; int bad=0, above=0; double so=0,sn=0,sm=0, worst=0;
    for(int t=0;t<N;t++){ I G[5]; double hw[5], av[5], sa=0; for(int j=0;j<5;j++){ double m=(rnd()<0.2? 0.05: 1.0)*(2*rnd()-1)*pow(rnd(),2), w=0.02*rnd()*rnd(); G[j]=(I){m-w,m+w}; hw[j]=0.01+rnd(); av[j]=fabs(m)*hw[j]; sa+=av[j]; }
        double p=sa*(2.4*rnd()-1.2); SHX=1; double s1=share5(p,G,hw); SHX=0; double s0=share5(p,G,hw); SHX=1;
        double tt=p; for(int j=0;j<5;j++) tt+=0.5*(G[j].hi-G[j].lo)*hw[j];
        long in=0, NM=200000; for(long k=0;k<NM;k++){ double x=tt; for(int j=0;j<5;j++) x+=av[j]*(2*rnd()-1); if(x>0) in++; } double pm=(double)in/NM, se=sqrt(pm*(1-pm)/NM)+1e-6;
        if(s1<pm-5*se) bad++; if(s1>s0+1e-12) above++; so+=s0; sn+=s1; sm+=pm; if(s1-pm>worst) worst=s1-pm; }
    printf("shtest: %d cases; the new share below the sampled probability (5 standard errors): %d; above the old share: %d; mean old share %.5f, new %.5f, sampled %.5f; largest new - sampled %.4f\n",N,bad,above,so/N,sn/N,sm/N,worst); }


/* arctest N SEED WIDTH: the arc routine alone against a count over 4000 angles. Four random discs (half of the cases with the centres (0, 0) and (1, 0)
   exactly, as in the run), centres and radii in intervals of half width up to WIDTH, one circle i, with the complemented cover of disc 3 (if i < 3)
   or without; at the centre of the intervals and at 5 random points in them the length r |Psi| and the vector r * integral of (cos, sin) over Psi
   must lie in the enclosures L, Nx, Ny (tolerance: 8 angles of the count). */
static void mode_arctest(char** a){ long N=atol(a[2]); rs_^=(uint64_t)atol(a[3])*2654435761ULL; double W=atof(a[4]); int NA=4000; long badL=0, badN=0, cases=0, zero=0, full=0, ncomp=0; double wsum=0;
    for(long t=0;t<N;t++){ DB d[4]; double cx[4],cy[4],cr[4],wx[4],wy[4],wr[4];
        int lay=(int)(5*rnd()), fi=-1;
        for(int k=0;k<4;k++){ cx[k]=3*rnd()-1.5; cy[k]=3*rnd()-1.5; cr[k]=0.3+1.5*rnd(); wx[k]=W*rnd(); wy[k]=W*rnd(); wr[k]=W*rnd(); }
        if(lay>=2){ cx[0]=0; cy[0]=0; wx[0]=wy[0]=0; cx[1]=1; cy[1]=0; wx[1]=wy[1]=0; if(lay==3){ double sg=1+2*rnd()*rnd(), ph=acos(1/(2*sg))+(M_PI-acos(1/(2*sg)))*rnd(); cx[2]=sg*cos(ph); cy[2]=sg*sin(ph); cr[0]=cr[1]=sg+rnd()*rnd(); cr[2]=sg+rnd()*rnd(); cr[3]=0.2+2*rnd(); cx[3]=4*rnd()-1.5; cy[3]=4*rnd()-2; } }
        if(lay==4){ /* the circle of disc 3 passes (nearly) through a common point of two of the other circles: the place where the covers begin to wrap */
            if(rnd()<0.5){ cx[0]=0; cy[0]=0; wx[0]=wy[0]=0; cx[1]=1; cy[1]=0; wx[1]=wy[1]=0; }
            int i0=(int)(3*rnd()), j0=(i0+1+(int)(2*rnd()))%3; double px,py, a2=6.2831853*rnd(), e=(0.02+W)*(2*rnd()-1)*rnd();
            if(circ2(cx[i0],cy[i0],cr[i0],cx[j0],cy[j0],cr[j0],(int)(2*rnd()),&px,&py)){ cr[3]=0.2+2*rnd(); cx[3]=px+(cr[3]+e)*cos(a2); cy[3]=py+(cr[3]+e)*sin(a2); if(rnd()<0.8) fi=i0; } }
        for(int k=0;k<4;k++){ d[k].x=(I){cx[k]-wx[k],cx[k]+wx[k]}; d[k].y=(I){cy[k]-wy[k],cy[k]+wy[k]}; d[k].r=(I){cr[k]-wr[k],cr[k]+wr[k]}; }
        int i= fi>=0? fi: (int)(4*rnd()), inv= (i<3 && rnd()<0.7)? 3: -1, n= inv<0 && rnd()<0.3? 3: 4; if(i>=n) i=n-1;
        I L,Nx,Ny; arcsx(d,n,i,inv,&L,&Nx,&Ny); cases++; if(inv>=0) ncomp++; wsum+=L.hi-L.lo; if(L.hi==0) zero++; if(L.lo>6.28*d[i].r.lo) full++;
        for(int smp=0;smp<6;smp++){ double px[4],py[4],pr[4]; for(int k=0;k<4;k++){ double u1= smp? 2*rnd()-1: 0, u2= smp? 2*rnd()-1: 0, u3= smp? 2*rnd()-1: 0; if(smp>=4){ u1= u1>0? 1: -1; u2= u2>0? 1: -1; u3= u3>0? 1: -1; }
                px[k]=cx[k]+u1*wx[k]; py[k]=cy[k]+u2*wy[k]; pr[k]=cr[k]+u3*wr[k]; }
            long cnt=0; double sx=0, sy=0;
            for(int k=0;k<NA;k++){ double th=6.283185307179586*(k+0.5)/NA, qx=px[i]+pr[i]*cos(th), qy=py[i]+pr[i]*sin(th); int ok=1;
                for(int j=0;j<n && ok;j++){ if(j==i) continue; int in= hypot(qx-px[j],qy-py[j])<pr[j]; if(j==inv){ if(!in) ok=0; } else if(in) ok=0; }
                if(ok){ cnt++; sx+=cos(th); sy+=sin(th); } }
            double dth=6.283185307179586/NA, l=pr[i]*cnt*dth, vx=pr[i]*sx*dth, vy=pr[i]*sy*dth, tol=8*dth*pr[i];
            if(l<L.lo-tol || l>L.hi+tol){ badL++; if(getenv("CORD_DBG") && badL<5) printf("  arctest: case %ld circle %d inv %d n %d: length %.5f outside [%.5f, %.5f]\n",t,i,inv,n,l,L.lo,L.hi); }
            if(vx<Nx.lo-tol || vx>Nx.hi+tol || vy<Ny.lo-tol || vy>Ny.hi+tol){ badN++; if(getenv("CORD_DBG") && badN<5) printf("  arctest: case %ld circle %d inv %d n %d: vector (%.5f, %.5f) outside [%.5f, %.5f] x [%.5f, %.5f]\n",t,i,inv,n,vx,vy,Nx.lo,Nx.hi,Ny.lo,Ny.hi); } } }
    printf("arctest: %ld cases (%ld with the complemented cover), half width up to %g: a length outside its enclosure %ld, a vector outside %ld (of %ld points); mean width of the length enclosure %.4f; cases with length 0: %ld, with the full circle: %ld\n",cases,ncomp,W,badL,badN,6*cases,wsum/cases,zero,full); }

/* ---------- the run ---------- */
/* coarse boxes: the ends of SPEC_CUT 8.4, and beyond them the far ends suggested in SPEC_ORD 8.3 */
#define NSG 16
#define NTG 15
static const double SG[NSG]={1,1.05,1.1,1.2,1.3,1.45,1.6,1.8,2,2.4,3,4,5,6.5,9,12}, TG[NTG]={0,0.02,0.05,0.1,0.16,0.25,0.38,0.55,0.75,1,1.4,2,2.8,4,6};
typedef struct { int r,j,p; double s0,s1,f0,f1,t0,t1,hq; } Fine;
/* the fine boxes of the coarse box (i, l, k) at the width eta (SPEC_CUT 8.3): rows of sigma, in each row its own steps of tau and phi.
   The thirds of the angles are cut at two fixed angles per i; the lowest third starts at arccos(1/(2 sigma_1)) of its row (a full box inside the domain). */
static long fine_boxes(int i,int l,int k,double eta,Fine** out){ double sa=SG[i],sb=SG[i+1],ta=TG[l],tb=TG[l+1];
    double fI=phi_min(sb), B1=fI+(IPI.lo-fI)*(1.0/3), B2=fI+(IPI.lo-fI)*(2.0/3);
    int ns=(int)ceil((sb-sa)/(eta*(sa+2*ta))-1e-9); if(ns<1) ns=1; long n=0, cap=1024; Fine* F=malloc(cap*sizeof(Fine));
    for(int r=0;r<ns;r++){ double s0= r==0? sa: sa+(sb-sa)*((double)r/ns), s1= r==ns-1? sb: sa+(sb-sa)*((double)(r+1)/ns), s=s0+2*ta;
        int nt=(int)ceil((tb-ta)/(eta*s/2)-1e-9); if(nt<1) nt=1;
        double pa= k==0? phi_min(s1): (k==1? B1: B2), pb= k==0? B1: (k==1? B2: IPI.lo);
        int np=(int)ceil((pb-pa)/(eta*s/s0)-1e-9); if(np<1) np=1;
        for(int j=0;j<nt;j++) for(int p=0;p<np;p++){ if(n==cap){ cap*=2; F=realloc(F,cap*sizeof(Fine)); }
            Fine f; f.r=r; f.j=j; f.p=p; f.s0=s0; f.s1=s1; f.t0= j==0? ta: ta+(tb-ta)*((double)j/nt); f.t1= j==nt-1? tb: ta+(tb-ta)*((double)(j+1)/nt);
            f.f0= p==0? pa: pa+(pb-pa)*((double)p/np); f.f1= p==np-1? pb: pa+(pb-pa)*((double)(p+1)/np); f.hq=eta*s; F[n++]=f; } }
    *out=F; return n; }
/* run STEPS OUT N1 [FIRST LAST]: a line of STEPS is "S step | i l k | eta | o1" (o1 = 1: with the option O1). One flushed line per finished box:
   B step i l k eta r j p  s0 s1 f0 f1 t0 t1  I3a I3b I3c I3d I0  o1= sizes= j0= cells= time=      (the eleven numbers after p are hex doubles) */
/* FNV-1a, 32 bits, of n bytes: the check sum in the end mark of a line */
static unsigned fnv32(const char* t,int n){ unsigned h=2166136261u; for(int i=0;i<n;i++){ h^=(unsigned char)t[i]; h*=16777619u; } return h; }
static void mode_run(int argc,char** argv){ const char* plan=argv[2]; const char* outn=argv[3]; int N1=atoi(argv[4]);
    long first= argc>6? atol(argv[5]): 1, last= argc>6? atol(argv[6]): 100000000;
    typedef struct { int i,l,k,r,j,p; double eta; } Key; Key* K=NULL; long nk=0, ck=0; double tot[4]={0,0,0,0};
    FILE* f=fopen(outn,"r"); char line[2048];
    if(f){ while(fgets(line,sizeof line,f)){ Key q; long st; double e[11];
            int x1,x2,used=0; long x3,x4; double x5; unsigned cks=0; char nl=0;
            /* only a complete line counts as done: all 24 fields, the end mark with the right check sum, the line end (a line cut by a stop is made again) */
            char* em=strstr(line," end="); if(!em || line[0]!='B') continue;
            if(sscanf(em," end=%8x%c",&cks,&nl)!=2 || nl!='\n' || strlen(em)!=14 || cks!=fnv32(line,(int)(em-line))) continue;
            *em=0;
            if(sscanf(line,"B %ld %d %d %d %lf %d %d %d %la %la %la %la %la %la %la %la %la %la %la o1=%d sizes=%d j0=%ld cells=%ld time=%lf%n",&st,&q.i,&q.l,&q.k,&q.eta,&q.r,&q.j,&q.p,&e[0],&e[1],&e[2],&e[3],&e[4],&e[5],&e[6],&e[7],&e[8],&e[9],&e[10],&x1,&x2,&x3,&x4,&x5,&used)==24 && used==(int)(em-line)){
                if(nk==ck){ ck= ck? 2*ck: 4096; K=realloc(K,ck*sizeof(Key)); } K[nk++]=q; for(int c=0;c<4;c++){ double g=e[6+c]-e[10]; if(g>0) tot[c]+=g; } } } fclose(f); }
    { FILE* g=fopen(outn,"rb"); int lastc='\n'; if(g){ if(fseek(g,-1,SEEK_END)==0) lastc=fgetc(g); fclose(g); }       /* a file that ends inside a line (a stop during a write): */
      if(lastc!='\n'){ FILE* h=fopen(outn,"a"); if(h){ fputc('\n',h); fclose(h); } fprintf(stderr,"%s ended inside a line; a line end was added (sumord.py refuses the cut line until it is removed)\n",outn); } }   /* never join it with the next line */
    FILE* out=fopen(outn,"a"); if(!out){ perror(outn); exit(1); }
    FILE* pf=fopen(plan,"r"); if(!pf){ perror(plan); exit(1); }
    double tst=omp_get_wtime(); long cells=0;
    fprintf(stderr,"resume: %ld finished boxes in %s\n",nk,outn);
    while(fgets(line,sizeof line,pf)){ long step; int i,l,k,o1; double eta;
        if(sscanf(line,"S %ld | %d %d %d | %lf | %d",&step,&i,&l,&k,&eta,&o1)!=6) continue;
        if(step<first || step>last) continue; if(i<0 || i>=NSG-1 || l<0 || l>=NTG-1 || k<0 || k>2){ fprintf(stderr,"bad step %ld\n",step); continue; }
        Fine* F; long n=fine_boxes(i,l,k,eta,&F); double gs[4]={0,0,0,0}; long cstep=0, skipped=0; WITHO1=o1;
        char* done=calloc(n,1); for(long q=0;q<nk;q++) if(K[q].i==i && K[q].l==l && K[q].k==k && fabs(K[q].eta-eta)<1e-12) for(long m=0;m<n;m++) if(K[q].r==F[m].r && K[q].j==F[m].j && K[q].p==F[m].p){ done[m]=1; break; }
        #pragma omp parallel
        { iv_init();
          #pragma omp for schedule(dynamic,1)
          for(long m=0;m<n;m++){
            if(done[m]){
                #pragma omp atomic
                skipped++;
                continue; }
            Stat st; memset(&st,0,sizeof st); BoxOut o; double t0=omp_get_wtime(); do_box(F[m].s0,F[m].s1,F[m].f0,F[m].f1,F[m].t0,F[m].t1,F[m].hq,N1,4,4,&o,&st);
            #pragma omp critical
            { char rec[1024]; int len=snprintf(rec,sizeof rec,"B %ld %d %d %d %.17g %d %d %d %a %a %a %a %a %a %a %a %a %a %a o1=%d sizes=%d j0=%ld cells=%ld time=%.2f",step,i,l,k,eta,F[m].r,F[m].j,F[m].p,F[m].s0,F[m].s1,F[m].f0,F[m].f1,F[m].t0,F[m].t1,
                  o.I3a,o.I3b,o.I3c,o.I3d,o.I0,o1,o.nv,o.j0,st.cells,omp_get_wtime()-t0);
              if(len<=0 || len>=(int)sizeof rec){ fprintf(stderr,"line too long\n"); exit(1); }
              fprintf(out,"%s end=%08x\n",rec,fnv32(rec,len));             /* the end mark: the check sum (FNV-1a, 32 bits) of the text before it */
              fflush(out); double I3[4]={o.I3a,o.I3b,o.I3c,o.I3d}; for(int c=0;c<4;c++){ double g=I3[c]-o.I0; if(g>0) gs[c]+=g; } cstep+=st.cells; } } }
        free(F); free(done); for(int c=0;c<4;c++) tot[c]+=gs[c]; cells+=cstep; double kf=3/(2*3.141592653589793);
        fprintf(stderr,"step %ld (%d %d %d eta %.4g o1 %d): %ld boxes (%ld already there), %ld cells, gain of the step %.4e %.4e %.4e %.4e; all lines so far (not yet the best width per coarse box): %.6f %.6f %.6f %.6f; %.0f s, %.3g cells/s\n",
            step,i,l,k,eta,o1,n,skipped,cstep,gs[0]*kf,gs[1]*kf,gs[2]*kf,gs[3]*kf,tot[0]*kf,tot[1]*kf,tot[2]*kf,tot[3]*kf,omp_get_wtime()-tst,cells/(omp_get_wtime()-tst+1e-9)); fflush(stderr); }
    fclose(pf); fclose(out); }

int main(int argc,char** argv){ iv_init(); iatan_init(); IA=idiv(ip(17.0),ip(20.0)); IB0=ip(0.5); ASTAR=idiv(IA,isub(IA,IB0)); TWOPI=iscale(IPI,2.0);
    if(getenv("CORD_DIFF")) DIFFARCS=1; if(getenv("CORD_ARCBUG")) ARCBUG=1; if(getenv("CORD_NODTEST")) DTEST=0; if(getenv("CORD_NOSHX")) SHX=0; if(getenv("CORD_PLANT")) PLANT=atoi(getenv("CORD_PLANT")); if(getenv("CORD_NOO1")) WITHO1=0; if(getenv("CORD_VLO")) VLO=atof(getenv("CORD_VLO")); if(getenv("CORD_VHI")) VHI=atof(getenv("CORD_VHI"));
    if(argc>5 && !strcmp(argv[1],"pt")) mode_pt(argv);
    else if(argc>6 && !strcmp(argv[1],"place")) mode_place(argv);
    else if(argc>3 && !strcmp(argv[1],"lv")) mode_lv(argv);
    else if(argc>3 && !strcmp(argv[1],"shtest")) mode_shtest(argv);
    else if(argc>4 && !strcmp(argv[1],"arctest")) mode_arctest(argv);
    else if(argc>4 && !strcmp(argv[1],"run")) mode_run(argc,argv);
    else if(argc>9 && !strcmp(argv[1],"box")) mode_box(argv);
    else if(argc>4 && !strcmp(argv[1],"check")) mode_check(argv);
    else if(argc>10 && !strcmp(argv[1],"boxmc")) mode_boxmc(argv);
    else { fprintf(stderr,"modes: pt | box (see the head of the file)\n"); return 2; } return 0; }
