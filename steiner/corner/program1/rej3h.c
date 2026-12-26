/* Corner rule in 3D, program 1, part B: certified upper bound of the rejection term, and the certified saving
       s >= sum over blocks C and classes j of max(0, main_j(C) - rej_j(C)).
   Method (PROOF.md section 6): for each apex q and shared edge qp (four frames: v->a, a->v, v->b, b->v) the point
   zeta is written in spherical coordinates around q with axis qp, in units of L = |qp|:
       zeta = q + L r (cos th e + sin th cos ph f1 + sin th sin ph e3),  0 <= th <= 2 pi/3, 0 <= ph <= pi (doubled).
   Then g(c')/L = G(r, th), increasing in r and decreasing in th, and the test g(c') > g(c) reads G > g1/L.
   The outer cell enters the test only through the number g1/L, which is resolved by a table over fine subcells.
   usage: rej3h mainfile nf eps_abs eps_rel sw srmin tw subd [out]
   One rounding mode (downward). Stopping tests use float estimates; every number added is a rigorous upper bound.
   compile: gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -DNTS=64 -o rej3h rej3h.c -lm */
#include "geo3.h"
#include <omp.h>
#include <string.h>
#define MT 14
#define NT (1<<MT)
static I CT[NT+1], ST[NT+1], CP[NT+1];          /* cos, sin of th_K = (2 pi/3) K/NT ; cos of ph_K = pi K/NT */
static const I ONE={1.0,1.0};
static double EPSA,EPSR,SW,SRMIN,TW; static int SUBD=2; static const double EPSO=0.02; static int THIN=0, SUB=1, USET=1, SELM=0, SELP=1;
#define VERSION "rej3h-3"
#ifndef NTS
#define NTS 16
#endif

/* cos and sin of a thin interval y in [0, 3.2]: alternating Taylor series, terms decrease since y^2 < 12 */
static I icos_t(I y){ I y2=isqr(y), term=ip(1.0), sum=ip(1.0);
    for(int k=1;k<=22;k++){ term=idiv(imul(term,y2),ip((2.0*k-1)*(2.0*k))); sum=(k&1)?isub(sum,term):iadd(sum,term); }
    sum.lo=dn_add(sum.lo,-term.hi); sum.hi=up_add(sum.hi,term.hi); if(sum.lo<-1)sum.lo=-1; if(sum.hi>1)sum.hi=1; return sum; }
static I isin_t(I y){ I y2=isqr(y), term=y, sum=y;
    for(int k=1;k<=22;k++){ term=idiv(imul(term,y2),ip((2.0*k)*(2.0*k+1))); sum=(k&1)?isub(sum,term):iadd(sum,term); }
    sum.lo=dn_add(sum.lo,-term.hi); sum.hi=up_add(sum.hi,term.hi); if(sum.lo<-1)sum.lo=-1; if(sum.hi>1)sum.hi=1; return sum; }
typedef struct { int n; double*g,*pre; } Tab;                                   /* sorted thresholds and prefix sums of weights */
static inline double Omega(const Tab*T,double gam){ int lo=0,hi=T->n; while(lo<hi){ int m=(lo+hi)/2; if(T->g[m]<gam) lo=m+1; else hi=m; } return T->pre[lo]; }
typedef struct { I lam,ou,ow,on2,lams,ous,ows,on2s; double cz,cq; int perm[3]; const Tab*tab; double RM; } Frame;
typedef struct { I x,rho,t,t2,sig,ts,sigs; double del,tlo,tm; double Us[3],Uc[3],XN[3],V3p; Frame F[4]; } Cell;
static inline double pw(double Wlo){ return ipow103(ip(Wlo)).hi; }
static inline double pwc(double Wlo,double X){ double a=ipow103(ip(Wlo)).hi, b=ipow103(ip(up_add(Wlo,X))).lo; return up_add(a,-b); }
/* lower bound of |A u B(.,r)|, A = union of two balls (radii r1, r2; centre distances d1, d2), given a lower bound Alo of |A| */
static inline double W1(double Alo,double rr,I r1,I d1,I r2,I d2,I d12,double*T){
    *T=0; if(!(rr>0)) return Alo;
    I r=ip(rr); I vr=imul(IOM,icube(r)); I j1=ilens3(r,r1,d1), j2=ilens3(r,r2,d2);
    double w=Alo, e=isub(vr,iadd(j1,j2)).lo;
    if(USET && fmin(j1.hi,j2.hi)>0.01*Alo){ *T=tri_lo(r1,r2,d12,rr,d1,d2); e=dn_add(e,*T); }      /* inclusion-exclusion with the triple term */
    if(e>0) w=dn_add(Alo,e);
    double w1=isub(iadd(vr,imul(IOM,icube(r1))),j1).lo, w2=isub(iadd(vr,imul(IOM,icube(r2))),j2).lo;
    if(w1>w) w=w1; if(w2>w) w=w2; return w; }
/* upper bound of G(r, th) = (1 + r - SMT3)/1 for the triangle q=(0,0), p=(1,0), z=r(cos th, sin th); ct, st enclose cos th, sin th */
static double gunit(double rp,I ct,I st){
    if(!(rp>0)) return 0; I r=ip(rp);
    I pz2=iadd(isub(isqr(r),iscale(imul(r,ct),2.0)),ONE); if(pz2.lo<0) pz2.lo=0; I pz=isqrt(pz2);
    I S2=iadd(iadd(isub(isqr(r),imul(r,ct)),ONE),imul(ISQ3,imul(r,st))); if(S2.lo<0) S2.lo=0;
    double g=isub(iadd(ONE,r),isqrt(S2)).hi;                                    /* SMT3 >= S always */
    I hp=iscale(pz,0.5);
    if(iadd(isub(ONE,imul(r,ct)),hp).hi<=0){ double g2=isub(r,pz).hi; if(g2<g) g=g2; }      /* angle at p >= 120: SMT3 = 1 + |pz| */
    if(iadd(isub(r,ct),hp).hi<=0){ double g2=isub(ONE,pz).hi; if(g2<g) g=g2; }               /* angle at z >= 120: SMT3 = r + |pz| */
    return g>0?g:0; }
/* Lower bound of |B1 u B2 u B3| from the exact identity |U u B3| = |U| + |B3| - |B3 n B1| - |B3 n B2| + |B1 n B2 n B3|.
   Ulo <= |B1 u B2|; v3lo <= |B3|; the radius of B3 is <= r3hi; radii of B1, B2 are in [R1lo,R1hi], [R2lo,R2hi]; the centre
   distances from B3 are >= D1lo, D2lo; T <= |B1 n B2 n B3|. A lens grows with its radii and shrinks with the distance. */
static inline double Wcf(double Ulo,double v3lo,double r3hi,double R1lo,double R1hi,double D1lo,double R2lo,double R2hi,double D2lo,double T){
    I r3=ip(r3hi); double j1=ilens3(r3,ip(R1hi),ip(D1lo>0?D1lo:0)).hi, j2=ilens3(r3,ip(R2hi),ip(D2lo>0?D2lo:0)).hi;
    double w=Ulo, e=dn_add(dn_add(v3lo,-up_add(j1,j2)),T); if(e>0) w=dn_add(Ulo,e);
    double w1=dn_add(dn_add(dn_mul(IOM.lo,dn_mul(R1lo,dn_mul(R1lo,R1lo))),v3lo),-j1), w2=dn_add(dn_add(dn_mul(IOM.lo,dn_mul(R2lo,dn_mul(R2lo,R2lo))),v3lo),-j2);
    if(w1>w) w=w1; if(w2>w) w=w2; if(v3lo>w) w=v3lo; return w; }
static const double C1116=0.6875;
static inline double xz(double rhi){ return up_mul(up_mul(C1116,IOM.hi),up_mul(rhi,up_mul(rhi,rhi))); }
/* ---- rows ----
   0 E1 IN, 1 E1 OUT at v, 2 E1 CUT, 3 E2 IN, 4 E2 OUT at a, 5 E3 IN, 6 E3 OUT at b.  Rows 0..5 have a triple term. */
#define NR 7
static const int RCL[NR]={0,0,0,1,1,2,2};
typedef struct { int poss[NR], cut[NR], uni; I dv,da,db; } Fl;
typedef struct { int on[NR]; double g0[NR],g1[NR],c0[NR],c1[NR], W[NR],KL[NR],X[NR]; } Rows;   /* W, KL, X: for tests only */
/* Which rows are possible on cell x box (poss), where the smaller density with the extra void applies for sure (cut),
   and whether nothing is undecided (uni; steering only). Distances of zeta to v, a, b over cell x box are returned. */
static void flags(const Cell*c,int fr,I rp,I ct,I st,I cp,Fl*F){
    const Frame*f=&c->F[fr]; I lam=f->lam, r=imul(lam,rp), t=c->t;
    I e1=iadd(isub(isqr(rp),iscale(imul(rp,ct),2.0)),ONE); if(e1.lo<0) e1.lo=0; I dp=imul(lam,isqrt(e1));
    I hh=isub(f->on2, iscale(imul(r, iadd(imul(f->ou,ct),imul(f->ow,imul(st,cp)))),2.0));       /* |zeta-o|^2 - |zeta-q|^2 */
    I do2=iadd(isqr(r),hh); if(do2.lo<0) do2.lo=0; I dO=isqrt(do2);
    int p_ge = ct.lo<=0 || dn_mul(2*rp.lo,ct.lo)<=1, p_sure = ct.hi<=0 || up_mul(2*rp.hi,ct.hi)<=1;   /* |zeta-p| >= |zeta-q| iff 2 r cos th <= 1 */
    int o_ge = hh.hi>=0, o_sure = hh.lo>=0;
    I d[3]={r,dp,dO}; I dv=d[f->perm[0]], da=d[f->perm[1]], db=d[f->perm[2]]; F->dv=dv; F->da=da; F->db=db;
    int a_out = (fr==1)? rp.hi>=1 : (fr==0)? (ct.lo<=0 || rp.hi>=dn_mul(2.0,ct.lo)) : da.hi>=t.lo;   /* |zeta - a| >= t possible; frame 0: r >= 2 cos th */
    int a_outs= (fr==1)? rp.lo>=1 : (fr==0)? (ct.hi<=0 || rp.lo>=up_mul(2.0,ct.hi)) : da.lo>=t.hi;   /* ... for sure */
    int v_out = (fr==0)? rp.hi>=1 : dv.hi>=t.lo, v_outs = (fr==0)? rp.lo>=1 : dv.lo>=t.hi;          /* |zeta| >= t */
    int b_out = db.hi>=1, b_outs = db.lo>=1;
    int o3 = dv.hi>=1 && da.hi>=1, o3s = dv.lo>=1 && da.lo>=1;
    int IN = p_ge && o_ge, INs = p_sure && o_sure;
    int out1=a_out&&b_out, out1s=a_outs&&b_outs, out2=v_out&&b_out, out2s=v_outs&&b_outs;
    int sure[NR], cpo[NR]; for(int k=0;k<NR;k++){ F->poss[k]=F->cut[k]=sure[k]=cpo[k]=0; }
    F->poss[0]=out1&&IN; sure[0]=out1s&&INs;
    if(fr==0||fr==2){ int lt=(fr==0? rp.lo<1 : rp.lo<t.hi), lts=(fr==0? rp.hi<1 : rp.hi<t.lo);      /* |zeta| < t */
        F->poss[1]=out1&&lt; sure[1]=out1s&&lts; F->cut[1]=INs; cpo[1]=IN; }
    if(fr==0||fr==1){ F->poss[2]=out1 && rp.hi>1 && dn_mul(t.lo,rp.lo)<=1 && p_ge; sure[2]=out1s && rp.lo>1 && up_mul(t.hi,rp.hi)<=1 && p_sure;
        F->cut[2]=o_sure; cpo[2]=o_ge; }
    F->poss[3]=out2&&IN; sure[3]=out2s&&INs; F->cut[3]=a_outs; cpo[3]=a_out;
    if(fr==1){ F->poss[4]=out2&&rp.lo<1; sure[4]=out2s&&rp.hi<1; F->cut[4]=INs; cpo[4]=IN; }
    if(fr==0||fr==1){ F->poss[5]=o3&&IN; sure[5]=o3s&&INs; F->cut[5]=b_outs; cpo[5]=b_out; }
    if(fr==3){ F->poss[6]=o3&&rp.lo<1; sure[6]=o3s&&rp.hi<1; }
    F->uni=1; for(int k=0;k<NR;k++) if(F->poss[k]!=sure[k] || (F->poss[k] && F->cut[k]!=cpo[k])) F->uni=0;
}
/* Upper bound of f = (1-c)(1+(1+c)m/2): 2 pi rho^2 f is the integral of (1 + n.d) over the cap of the sphere of radius rho
   that lies in a ball of radius R at centre distance D; c = (rho^2+D^2-R^2)/(2 rho D) clipped to [-1,1], and m = u.d =
   (Q-rho^2-D^2)/(2 rho D) with Q = |centre - q|^2 (usem = 0: the factor 1 + n.d is replaced by 1, i.e. m = 0).
   f decreases in c and increases in m. */
static double capf(I rho,I D,I R,I Q,int usem){
    I den=iscale(imul(rho,D),2.0); if(!(den.lo>0)) return 2.0;
    I num=isub(iadd(isqr(rho),isqr(D)),isqr(R));
    double clo= num.lo>=0? dn_div(num.lo,den.hi) : dn_div(num.lo,den.lo); if(clo>=1) return 0; if(clo<-1) clo=-1;
    double mhi=0;
    if(usem){ I nm=isub(Q,iadd(isqr(rho),isqr(D))); mhi= nm.hi>=0? up_div(nm.hi,den.lo) : up_div(nm.hi,den.hi); if(mhi>1) mhi=1; if(mhi<-1) mhi=-1; }
    double h= mhi>=0? up_mul(up_add(1.0,clo),0.5) : dn_mul(dn_add(1.0,clo),0.5);
    double b=up_add(1.0,up_mul(h,mhi)); if(b<0) b=0;
    return up_mul(up_add(1.0,-clo),b); }
/* lower bound of dW/d rho over the box: W = volume of two fixed balls and one ball of radius rho that grows */
static inline double kap(double f1,double f2,double rlo){
    double K=dn_mul(dn_mul(2.0,IPI.lo),dn_add(2.0,-up_add(f1,f2))); if(!(K>0)) return 0; return dn_mul(K,dn_mul(rlo,rlo)); }
/* Values of the rows on cell x box. For row k (possible on the box, class in mask): g0[k] >= density at the lower radius
   of the box, g1[k] >= density of W + (lower bound of the growth of W along the ray up to the upper radius); c0, c1 the
   same for the density with the extra void. Along a ray the density is below the chord from g0 to g1 (it is convex and
   decreasing in W, and W grows at least linearly).
   T[6]: triple terms. fresh = 1: computed here for the shrunk ball of this box and returned; fresh = 0: taken as given
   (values of an enclosing box), and no triple term is computed. */
static void rowvals(const Cell*c,int fr,I rp,I ct,I st,I cp,double rplo,I cts,I sts,I cps,double eps,double sr,int mask,const Fl*F,Rows*R,double*T,int fresh){
    const Frame*f=&c->F[fr]; I lam=f->lam, r=imul(lam,rp), t=c->t;
    for(int k=0;k<NR;k++) R->on[k]= F->poss[k] && (mask>>RCL[k]&1);
    int any=0; for(int k=0;k<NR;k++) any|=R->on[k]; if(!any) return;
    I dv=F->dv, da=F->da, db=F->db;
    double rlo=dn_mul(lam.lo,rplo), rhi=up_mul(lam.hi,rp.hi);                  /* rlo <= |zeta - q| <= rhi */
    double W[NR]={0,0,0,0,0,0,0}, kp[NR]={0,0,0,0,0,0,0}, Xc[NR]={0,0,0,0,0,0,0};
    I tmI=ip(c->tm), tlI=ip(c->tlo), omd=ip(1.0-c->del);
    double tlo3=c->t.lo, thi3=c->t.hi;
    double Dv=dn_mul(dn_mul(IOM.lo,rlo),dn_mul(rlo,rlo));
    /* centre geometry (thin): distances from z** = z(a*; rplo, d*) to v, a*, e1, and the radius rho of the shrunk ball */
    I dvs=ONE,das=ONE,dbs=ONE; double rho=0;
    if(fresh || R->on[6]){ I rs=imul(f->lams,ip(rplo)), rl=ip(rplo);
        I e1s=iadd(isub(isqr(rl),iscale(imul(rl,cts),2.0)),ONE); if(e1s.lo<0) e1s.lo=0; I dps=imul(f->lams,isqrt(e1s));
        I hs=isub(f->on2s, iscale(imul(rs, iadd(imul(f->ous,cts),imul(f->ows,imul(sts,cps)))),2.0));
        I do2s=iadd(isqr(rs),hs); if(do2s.lo<0) do2s.lo=0; I dos=isqrt(do2s);
        I ds[3]={rs,dps,dos}; dvs=ds[f->perm[0]]; das=ds[f->perm[1]]; dbs=ds[f->perm[2]];
        rho=dn_add(dn_mul(rlo,dn_add(1.0,-eps)), -up_add(up_mul(f->cz,up_mul(rplo,c->del)),up_mul(f->cq,c->del))); }   /* B(zeta,|zeta-q|) contains B(z**, rho) */
    /* distances at the lower radius of the box (all directions of the box, all a of the cell) */
    I dvq=ONE,daq=ONE,dbq=ONE,rq=imul(lam,ip(rp.lo)); double vq=dn_mul(IOM.lo,dn_mul(rq.lo,dn_mul(rq.lo,rq.lo)));
    if(R->on[0]||R->on[3]||R->on[5]){ I rl0=ip(rp.lo);
        I e1q=iadd(isub(isqr(rl0),iscale(imul(rl0,ct),2.0)),ONE); if(e1q.lo<0) e1q.lo=0; I dpq=imul(lam,isqrt(e1q));
        I hq=isub(f->on2, iscale(imul(rq, iadd(imul(f->ou,ct),imul(f->ow,imul(st,cp)))),2.0));
        I do2q=iadd(isqr(rq),hq); if(do2q.lo<0) do2q.lo=0; I doq=isqrt(do2q);
        I dq[3]={rq,dpq,doq}; dvq=dq[f->perm[0]]; daq=dq[f->perm[1]]; dbq=dq[f->perm[2]]; }
    /* |centre - q|^2 for the centres v, a, e1 */
    I Z0=ip(0.0), sg2=isqr(c->sig), Qv,Qa,Qb;
    if(fr==0||fr==2){ Qv=Z0; Qa=c->t2; Qb=ONE; } else if(fr==1){ Qv=c->t2; Qa=Z0; Qb=sg2; } else { Qv=ONE; Qa=sg2; Qb=Z0; }
    #define FIX(w,j) { if(c->Uc[j]>w) w=c->Uc[j]; if(Dv>w) w=Dv; }
    if(R->on[0]){ double w=0; if(fresh){ w=W1(c->Us[0],rho,tmI,das,ONE,dbs,c->sigs,&T[0]); FIX(w,0); }       /* B(a,t) u B(e1,1) u B(zeta,r) */
        double wc=Wcf(c->Uc[0],vq,rq.hi,tlo3,thi3,daq.lo,1.0,1.0,dbq.lo,T[0]); if(wc>w) w=wc; W[0]=w;
        if(sr>0) kp[0]=kap(capf(r,da,t,Qa,1),capf(r,db,ONE,Qb,1),rlo); }
    if(R->on[1]){ double w=c->Uc[0]; if(fresh){ double wo=W1(c->Us[0],rlo,tmI,c->ts,ONE,ONE,c->sigs,&T[1]); if(wo>w) w=wo; }   /* B(a,t) u B(e1,1) u B(v,r) */
        double wc=Wcf(c->Uc[0],Dv,rlo,tlo3,thi3,thi3,1.0,1.0,1.0,T[1]); if(wc>w) w=wc; W[1]=w;
        if(sr>0) kp[1]=kap(capf(r,t,t,Z0,0),capf(r,ONE,ONE,Z0,0),rlo);
        Xc[1]=xz(fmin(rhi,t.hi)); }
    if(R->on[2]){ double rr=fmax(rlo,t.lo), ra=dn_add(rr,-c->del); I RR=ip(rr);                              /* B(v,r) u B(a,r) u B(e1,1), t < r <= 1 */
        double w=isub(iadd(imul(IOM,icube(RR)),IOM),ilens3(RR,ONE,ONE)).lo;
        if(fresh){ T[2]=0; if(ra>0){ I A=ip(ra); double two=isub(imul(IOM,iadd(icube(RR),icube(A))),ilens3(RR,A,c->ts)).lo;
            double e=isub(IOM,iadd(ilens3(ONE,RR,ONE),ilens3(ONE,A,c->sigs))).lo;
            if(USET){ T[2]=tri_lo(RR,A,c->ts,1.0,ONE,c->sigs); e=dn_add(e,T[2]); }
            if(e>0) two=dn_add(two,e); if(two>w) w=two; } }
        { double two=isub(iscale(imul(IOM,icube(RR)),2.0),ilens3(RR,RR,ip(tlo3))).lo;
          double e=dn_add(isub(IOM,iadd(ilens3(ONE,RR,ONE),ilens3(ONE,RR,ip(c->sig.lo)))).lo,T[2]);
          if(e>0) two=dn_add(two,e); if(two>w) w=two; }
        if(c->Uc[0]>w) w=c->Uc[0]; W[2]=w; Xc[2]=xz(fmin(rhi,1.0)); }
    if(R->on[3]){ double w=0; if(fresh){ w=W1(c->Us[1],rho,tlI,dvs,ONE,dbs,ONE,&T[3]); FIX(w,1); }           /* B(v,t) u B(e1,1) u B(zeta,r) */
        double wc=Wcf(c->Uc[1],vq,rq.hi,tlo3,thi3,dvq.lo,1.0,1.0,dbq.lo,T[3]); if(wc>w) w=wc; W[3]=w;
        if(sr>0) kp[3]=kap(capf(r,dv,t,Qv,1),capf(r,db,ONE,Qb,1),rlo);
        Xc[3]=c->XN[1]; }
    if(R->on[4]){ double w=c->Uc[1]; if(fresh){ double wo=W1(c->Us[1],dn_add(rlo,-c->del),tlI,c->ts,ONE,c->sigs,ONE,&T[4]); if(wo>w) w=wo; }   /* B(v,t) u B(e1,1) u B(a,r) */
        double wc=Wcf(c->Uc[1],Dv,rlo,tlo3,thi3,thi3,1.0,1.0,c->sig.lo,T[4]); if(wc>w) w=wc; W[4]=w;
        if(sr>0) kp[4]=kap(capf(r,t,t,Z0,0),capf(r,c->sig,ONE,Z0,0),rlo);
        Xc[4]=xz(fmin(rhi,t.hi)); }
    if(R->on[5]){ double w=0; if(fresh){ w=W1(c->Us[2],rho,ONE,dvs,omd,das,c->ts,&T[5]); FIX(w,2); }         /* B(v,1) u B(a,1) u B(zeta,r) */
        double wc=Wcf(c->Uc[2],vq,rq.hi,1.0,1.0,dvq.lo,1.0,1.0,daq.lo,T[5]); if(wc>w) w=wc; W[5]=w;
        if(sr>0) kp[5]=kap(capf(r,dv,ONE,Qv,1),capf(r,da,ONE,Qa,1),rlo);
        Xc[5]=c->XN[2]; }
    if(R->on[6]){ double w=c->V3p, rz=dn_add(1.0,-up_add(sr,up_mul(rp.hi,eps)));                             /* e1 proposes, y1 = zeta, y2 = v: four balls */
        if(rz>0){ I Z=ip(rz); double e=isub(imul(IOM,icube(Z)),iadd(ilens3(Z,ONE,dvs),iadd(ilens3(Z,omd,das),ilens3(Z,ONE,dbs)))).lo; if(e>0) w=dn_add(w,e); }
        W[6]=w; }
    double dr=dn_mul(lam.lo,sr);
    for(int k=0;k<NR;k++) if(R->on[k]){ R->W[k]=W[k]; R->KL[k]=dn_mul(kp[k],lam.lo); R->X[k]=Xc[k];
        double w1=W[k]; if(kp[k]>0 && dr>0) w1=dn_add(W[k],dn_mul(kp[k],dr));
        R->g0[k]=pw(W[k]); R->g1[k]= w1>W[k]? pw(w1) : R->g0[k];
        if(Xc[k]>0){ R->c0[k]=pwc(W[k],Xc[k]); R->c1[k]= w1>W[k]? pwc(w1,Xc[k]) : R->c0[k]; } else { R->c0[k]=R->g0[k]; R->c1[k]=R->g1[k]; } }
}
typedef struct { const Cell*c; int fr; double acc[3]; long nb,ns; double omt; } Ctx;
static inline double bmeas(double r0,double sr,int kt0,int kt1,int kp0,int kp1){
    double rh=r0+sr; double r3=up_div(up_add(up_mul(rh,up_mul(rh,rh)),-dn_mul(r0,dn_mul(r0,r0))),3.0);
    double dph=up_div(up_mul(IPI.hi,(double)(kp1-kp0)),(double)NT);
    return up_mul(up_mul(r3,up_add(CT[kt0].hi,-CT[kt1].lo)),dph); }
static inline void boxiv(double r0,double sr,int kt0,int kt1,int kp0,int kp1,I*rp,I*ct,I*st,I*cp){
    *rp=(I){r0,r0+sr}; *ct=(I){CT[kt1].lo,CT[kt0].hi}; *cp=(I){CP[kp1].lo,CP[kp0].hi}; int KH=3*(NT/4);
    if(kt1<=KH) *st=(I){ST[kt0].lo,ST[kt1].hi}; else if(kt0>=KH) *st=(I){ST[kt1].lo,ST[kt0].hi}; else *st=(I){fmin(ST[kt0].lo,ST[kt1].lo),1.0}; }
/* Sum over the sub-boxes of a box of measure x table weight x (rows possible on the sub-box, with the chord value at the
   middle radius of the sub-box). R, R0, DR: row values of the whole box, its lower radius and its radial width. */
static void sub(Ctx*X,const Rows*R,double R0,double DR,double r0,double sr,int kt0,int kt1,int kp0,int kp1,int depth,const Fl*Fgiven,double Omgiven,double*out,double*Mw){
    const Cell*c=X->c; const Frame*f=&c->F[X->fr]; I rp,ct,st,cp; boxiv(r0,sr,kt0,kt1,kp0,kp1,&rp,&ct,&st,&cp);
    double Om=Omgiven; Fl Fs; const Fl*F=Fgiven;
    if(Om<0){ X->ns++; Om=Omega(f->tab,gunit(rp.hi,CT[kt0],ST[kt0])); if(!(Om>0)) return; }
    if(!F){ flags(c,X->fr,rp,ct,st,cp,&Fs); F=&Fs; }       /* flags of an enclosing box are valid here; they are passed down when nothing is undecided */
    int any=0; for(int k=0;k<NR;k++) any|=(R->on[k]&&F->poss[k]); if(!any) return;
    if(depth>0){
        int vary=!F->uni; if(!vary){ double Oml=Omega(f->tab,gunit(rp.lo,CT[kt1],ST[kt1])); vary= Oml<Om; }
        int sR= sr>0, sT=(kt1-kt0)>=2, sP=(kp1-kp0)>=2 && !F->uni;
        if(vary && (sR||sT||sP)){ int ktc=(kt0+kt1)/2, kpc=(kp0+kp1)/2; double rc=r0+sr/2;
            for(int a=0;a<=sR;a++) for(int b=0;b<=sT;b++) for(int e=0;e<=sP;e++)
                sub(X,R,R0,DR, sR?(a?rc:r0):r0, sR?sr/2:sr, sT?(b?ktc:kt0):kt0, sT?(b?kt1:ktc):kt1, sP?(e?kpc:kp0):kp0, sP?(e?kp1:kpc):kp1, depth-1,F->uni?F:NULL,-1.0,out,Mw);
            return; } }
    double mo=up_mul(bmeas(r0,sr,kt0,kt1,kp0,kp1),Om);
    double fr_=0; if(DR>0){ fr_=dn_div(dn_add(dn_add(r0,-R0),dn_mul(sr,0.5)),DR); if(fr_<0) fr_=0; if(fr_>1) fr_=1; }
    for(int k=0;k<NR;k++) if(R->on[k]&&F->poss[k]){
        double a0= F->cut[k]? R->c0[k]:R->g0[k], a1= F->cut[k]? R->c1[k]:R->g1[k];
        double d=dn_add(a0,-a1); if(!(d>0)) d=0; double v=up_add(a0,-dn_mul(d,fr_));
        out[RCL[k]]=up_add(out[RCL[k]],up_mul(mo,v)); Mw[2*k+(F->cut[k]?1:0)]+=mo; }
}
static void rec(Ctx*X,double r0,double sr,int kt0,int kt1,int kp0,int kp1,int mask,const double*Tin){
    const Cell*c=X->c; const Frame*f=&c->F[X->fr]; X->nb++;
    I rp,ct,st,cp; boxiv(r0,sr,kt0,kt1,kp0,kp1,&rp,&ct,&st,&cp);
    double gh=gunit(rp.hi,CT[kt0],ST[kt0]); double Om=Omega(f->tab,gh); if(!(Om>0)) return;
    int ktc=(kt0+kt1)/2, kpc=(kp0+kp1)/2;
    double dth=up_div(up_mul(up_mul(IPI.hi,2.0),(double)(kt1-kt0)),3.0*NT), dph=up_div(up_mul(IPI.hi,(double)(kp1-kp0)),(double)NT);
    double eps=up_add(up_mul(dth,0.5),up_mul(up_mul(ST[ktc].hi,dph),0.5));
    double lh=f->lam.hi, er=lh*sr, et=lh*rp.hi*dth, ep=lh*rp.hi*st.hi*dph, em=fmax(er,fmax(et,ep));
    double T[6]={0,0,0,0,0,0}, Tc[6]; int fresh=!Tin || em>TW; if(!fresh) memcpy(T,Tin,sizeof T);
    Fl F; flags(c,X->fr,rp,ct,st,cp,&F); Rows R; rowvals(c,X->fr,rp,ct,st,cp,rp.lo,CT[ktc],ST[ktc],CP[kpc],eps,sr,mask,&F,&R,T,fresh);
    double Ph[3]={0,0,0}, Mw[2*NR]; memset(Mw,0,sizeof Mw); sub(X,&R,r0,sr,r0,sr,kt0,kt1,kp0,kp1,SUBD,&F,Om,Ph,Mw);
    if(!(Ph[0]>0||Ph[1]>0||Ph[2]>0)) return;
    int cr=sr>SRMIN, cth=(kt1-kt0)>=4, cph=(kp1-kp0)>=4;
    if(!(cr||cth||cph)){ for(int j=0;j<3;j++) if(Ph[j]>0) X->acc[j]=up_add(X->acc[j],Ph[j]); return; }
    double rc=r0+sr/2, gc=gunit(rc,CT[ktc],ST[ktc]), Omc=Omega(f->tab,gc), Lo[3]={0,0,0};      /* float estimate of the integral: steering only */
    if(Omc>0){ Fl Fc; Rows Rc; I rci=ip(rc); flags(c,X->fr,rci,CT[ktc],ST[ktc],CP[kpc],&Fc); memcpy(Tc,T,sizeof T);
        rowvals(c,X->fr,rci,CT[ktc],ST[ktc],CP[kpc],rc,CT[ktc],ST[ktc],CP[kpc],0.0,0.0,mask,&Fc,&Rc,Tc,0);
        for(int k=0;k<NR;k++) if(Rc.on[k]) Lo[RCL[k]]+=(Mw[2*k]*Rc.g0[k]+Mw[2*k+1]*Rc.c0[k])*(Omc/Om); }
    int keep=0;
    for(int j=0;j<3;j++) if(Ph[j]>0){ double hi=Ph[j], lo=Lo[j];
        if(hi-lo<=EPSA*X->omt+EPSR*hi) X->acc[j]=up_add(X->acc[j],Ph[j]); else keep|=1<<j; }
    if(!keep) return;
    int sR=0,sT=0,sP=0;
    if(em>SW){ sR=cr&&er>=em/2; sT=cth&&et>=em/2; sP=cph&&ep>=em/2; if(!(sR||sT||sP)){ sR=cr; sT=cth; sP=cph; } }
    else if(Om>(1+EPSO)*Omc){ sR=cr; sT=cth; }
    if(!(sR||sT||sP)){ for(int j=0;j<3;j++) if(keep>>j&1) X->acc[j]=up_add(X->acc[j],Ph[j]); return; }
    for(int a=0;a<=sR;a++) for(int b=0;b<=sT;b++) for(int e=0;e<=sP;e++)
        rec(X, sR?(a?rc:r0):r0, sR?sr/2:sr, sT?(b?ktc:kt0):kt0, sT?(b?kt1:ktc):kt1, sP?(e?kpc:kp0):kp0, sP?(e?kp1:kpc):kp1, keep, T);
}
static int cmpd(const void*a,const void*b){ double x=((const double*)a)[0], y=((const double*)b)[0]; return x<y?-1:x>y; }
int main(int argc,char**argv){
    if(argc<9){ fprintf(stderr,"usage: rej3h mainfile nf eps_abs eps_rel sw srmin tw subd [out]\n"); return 1; }
    FILE*fp=fopen(argv[1],"r"); int n,nbk,nsl; if(!fp||fscanf(fp,"# n %d nb %d NSL %d",&n,&nbk,&nsl)!=3){ fprintf(stderr,"bad main file\n"); return 1; }
    int nf=atoi(argv[2]); EPSA=atof(argv[3]); EPSR=atof(argv[4]); SW=atof(argv[5]); SRMIN=atof(argv[6]); TW=atof(argv[7]); SUBD=atoi(argv[8]);
    if(nf%nbk || (nf&(nf-1))){ fprintf(stderr,"nf must be a power of two multiple of nb\n"); return 1; }
    int cap=nbk*nbk, m=0; int*BX=malloc(cap*sizeof(int)),*BR=malloc(cap*sizeof(int)); double*M=malloc(cap*3*sizeof(double)); long cnt;
    while(m<cap && fscanf(fp,"%d %d %lf %lf %lf %ld",&BX[m],&BR[m],&M[3*m],&M[3*m+1],&M[3*m+2],&cnt)==6) m++;
    fclose(fp); iv_init();
    act_init(); if(getenv("REJ_NOT")) USET=0;
    if(getenv("REJ_THIN")){ THIN=1; printf("DIAGNOSTIC RUN (cell centres only): NOT A BOUND\n"); }
    if(getenv("REJ_SEL")){ sscanf(getenv("REJ_SEL"),"%d,%d",&SELP,&SELM); printf("DIAGNOSTIC RUN (blocks selected by parent %d mod %d): NOT THE FULL SUM\n",SELP,SELM); }
    /* optional list of classes to leave out (lines: bx br mask, bit j of mask = class j is computed). A class left out
       gets the value inf, so it adds nothing to s. Any choice is valid. */
    int*CM=malloc(m*sizeof(int)); long cmsum=0; for(int i=0;i<m;i++) CM[i]=7;
    if(getenv("REJ_SKIP")){ FILE*sf=fopen(getenv("REJ_SKIP"),"r"); int bx,br,mk; if(!sf){ fprintf(stderr,"no skip file\n"); return 1; }
        while(fscanf(sf,"%d %d %d",&bx,&br,&mk)==3) for(int i=0;i<m;i++) if(BX[i]==bx && BR[i]==br) CM[i]=mk&7;
        fclose(sf); for(int i=0;i<m;i++) cmsum+=(long)(i+1)*CM[i]; printf("class list %s (check sum %ld)\n",getenv("REJ_SKIP"),cmsum); }
    if(getenv("REJ_SUB")){ SUB=atoi(getenv("REJ_SUB")); printf("DIAGNOSTIC RUN (every %d-th block): NOT THE FULL SUM\n",SUB); }
    for(int K=0;K<=NT;K++){ I y=idiv(iscale(IPI,2.0*K),ip(3.0*NT)); CT[K]=icos_t(y); ST[K]=isin_t(y); CP[K]=icos_t(idiv(iscale(IPI,(double)K),ip((double)NT))); }
    CT[0]=ONE; ST[0]=ip(0.0); CP[0]=ONE; CP[NT]=ip(-1.0);
    { double e=0; for(int K=0;K<=NT;K+=37){ double y=2*M_PI*K/(3.0*NT); e=fmax(e,fmax(fabs(CT[K].lo-cos(y)),fabs(ST[K].hi-sin(y)))); e=fmax(e,CT[K].hi-CT[K].lo); } if(e>1e-12){ fprintf(stderr,"trig table self-test failed %g\n",e); return 1; } }
    I K2=idiv(iscale(imul(isqr(IPI),IG43),8.0*28.0),ip(27.0));                  /* 8 pi^2 Gamma(10/3)/3 */
    double TAIL=up_div(up_mul(up_mul(4.0,IPI.hi),ipow103(IOM).hi),5764801.0);    /* 4 pi omega^(-10/3) 7^(-7)/7 */
    double h=1.0/nbk, hf=1.0/nf; int q=nf/nbk; const int NIN[3]={4,4,2};
    double*R=calloc((size_t)m*3,sizeof(double)); double*FR=calloc(12,sizeof(double)); long boxes=0, skipped=0;
    /* checkpoint file: one header line (version tag and every parameter), then one line per finished block.
       A block found there with the same header is not computed again; its three numbers are read back exactly (%a). */
    char*done=calloc(m,1); FILE*ck=NULL; long resumed=0;
    if(getenv("REJ_CKPT")){ char tag[512], line[1024];
        double msum=0; for(int i=0;i<3*m;i++) msum+=M[i];
        snprintf(tag,sizeof tag,"# %s main %s msum %a n %d nb %d m %d nf %d epsa %a epsr %a sw %a srmin %a tw %a subd %d NTS %d MT %d USET %d THIN %d SUB %d SEL %d,%d CM %ld",
            VERSION,argv[1],msum,n,nbk,m,nf,EPSA,EPSR,SW,SRMIN,TW,SUBD,NTS,MT,USET,THIN,SUB,SELP,SELM,cmsum);
        FILE*rd=fopen(getenv("REJ_CKPT"),"r");
        if(rd){ if(!fgets(line,sizeof line,rd)){ fprintf(stderr,"empty checkpoint\n"); return 1; }
            line[strcspn(line,"\n")]=0; if(strcmp(line,tag)){ fprintf(stderr,"checkpoint header differs:\n%s\n%s\n",line,tag); return 1; }
            int i,bx,br; double a,b,c2; long nb2; char e;
            while(fgets(line,sizeof line,rd)) if(sscanf(line,"%d %d %d %la %la %la %ld %c",&i,&bx,&br,&a,&b,&c2,&nb2,&e)==8 && e=='.' && i>=0 && i<m && bx==BX[i] && br==BR[i]){
                R[3*i]=a; R[3*i+1]=b; R[3*i+2]=c2; if(!done[i]){ done[i]=1; resumed++; boxes+=nb2; } }
            fclose(rd); ck=fopen(getenv("REJ_CKPT"),"a"); }
        else { ck=fopen(getenv("REJ_CKPT"),"w"); fprintf(ck,"%s\n",tag); fflush(ck); }
        printf("checkpoint %s: %ld blocks read back\n",getenv("REJ_CKPT"),resumed); fflush(stdout); }

    #pragma omp parallel
    { iv_init(); long nbx=0; double fr_loc[12]; memset(fr_loc,0,sizeof fr_loc);
      double*ga=malloc(2*q*q*sizeof(double)),*gb=malloc(2*q*q*sizeof(double)),*g1=malloc(q*q*sizeof(double)),*p1=malloc((q*q+1)*sizeof(double)),*g2=malloc(q*q*sizeof(double)),*p2=malloc((q*q+1)*sizeof(double));
      #pragma omp for schedule(dynamic,1)
      for(int i=0;i<m;i++){
        double*r=R+3*i; if(done[i]) continue; r[0]=r[1]=r[2]=INFINITY; long nb0=nbx;
        if(!(M[3*i]>0 || M[3*i+1]>0 || M[3*i+2]>0)) continue;
        if(i%SUB) continue;
        if(SELM && (((BX[i]/SELP)*7+(BR[i]/SELP)*13)%SELM)) continue;
        if(!CM[i]) continue;
        iv_fail=0; Cell c; int bx=BX[i]-nbk/2, br=BR[i];
        c.x=(I){bx*h,(bx+1)*h}; c.rho=(I){br*h,(br+1)*h};
        if(THIN){ c.x=ip((bx+0.5)*h); c.rho=ip((br+0.5)*h); }          /* diagnostic only, not a bound */
        c.t2=iadd(isqr(c.x),isqr(c.rho)); c.t=isqrt(c.t2);
        if(!(c.t.lo>=0.015625)) continue;
        if(c.t.hi>1){ c.t.hi=1; c.t2.hi=1; }
        c.sig=isqrt(iadd(isub(c.t2,iscale(c.x,2.0)),ONE)); if(c.sig.hi<1) continue; if(c.sig.lo<1) c.sig.lo=1;
        double xs=(bx+0.5)*h, rs=(br+0.5)*h; c.del=up_mul(h,0.70710678118654757); if(THIN) c.del=0;
        c.ts=isqrt(iadd(isqr(ip(xs)),isqr(ip(rs)))); c.sigs=isqrt(iadd(isqr(isub(ip(xs),ONE)),isqr(ip(rs))));
        c.tlo=c.t.lo; c.tm=dn_add(c.t.lo,-c.del); if(c.tm<0) c.tm=0;
        I tl=ip(c.tlo), tmI=ip(c.tm), omd=ip(1.0-c.del);
        c.Uc[0]=isub(imul(IOM,iadd(icube(tl),ONE)), ilens3(tl,ONE,ip(c.sig.lo))).lo;
        c.Uc[1]=isub(imul(IOM,iadd(icube(tl),ONE)), ilens3(tl,ONE,ONE)).lo;
        c.Uc[2]=isub(iscale(IOM,2.0), ilens3(ONE,ONE,tl)).lo;
        c.Us[0]=isub(imul(IOM,iadd(icube(tmI),ONE)), ilens3(tmI,ONE,c.sigs)).lo;
        c.Us[1]=c.Uc[1];
        c.Us[2]=isub(imul(IOM,iadd(ONE,icube(omd))), ilens3(ONE,omd,c.ts)).lo;
        double Vl,Vh, cx[3]={0.0,1.0,xs}, cy[3]={0.0,0.0,rs};
        { I rr[3]={ip(c.t.hi),ONE,ip(up_add(c.t.hi,c.del))}; union3(cx,cy,rr,&Vl,&Vh); c.XN[1]=up_add(Vh,-c.Uc[1]); }
        { I rr[3]={ONE,ONE,ip(up_add(1.0,c.del))}; union3(cx,cy,rr,&Vl,&Vh); c.XN[2]=up_add(Vh,-c.Uc[2]); }
        { I rr[3]={ONE,ONE,omd}; union3(cx,cy,rr,&Vl,&Vh); c.V3p=Vl; }
        c.XN[0]=0; if(iv_fail || !(c.XN[1]>0) || !(c.XN[2]>0)) continue;
        /* tables over the fine subcells: thresholds g1/L (lower ends) and weights area * rho * g1 * L^3 (upper ends) */
        int nk=0; double wbt=0;
        for(int ix=0;ix<q;ix++) for(int ir=0;ir<q;ir++){
            I x={(bx*q+ix)*hf,(bx*q+ix+1)*hf}, rho={(br*q+ir)*hf,(br*q+ir+1)*hf};
            I t2=iadd(isqr(x),isqr(rho)), t=isqrt(t2);
            I g=isub(iadd(t,ONE), isqrt(iadd(isub(t2,x),iadd(ONE,imul(ISQ3,rho)))));
            if(t.lo>=1 || x.hi<=-up_mul(t.hi,0.5) || x.lo>up_mul(up_mul(t.hi,t.hi),0.5) || g.hi<=0) continue;
            if(t.hi>1) t.hi=1;
            if(THIN){ x=ip(x.lo+hf/2); rho=ip(rho.lo+hf/2); t2=iadd(isqr(x),isqr(rho)); t=isqrt(t2); g=isub(iadd(t,ONE), isqrt(iadd(isub(t2,x),iadd(ONE,imul(ISQ3,rho))))); }
            double gl=g.lo>0?g.lo:0, w=up_mul(up_mul(up_mul(hf,hf),rho.hi),g.hi);
            gb[2*nk]=gl; gb[2*nk+1]=w; ga[2*nk]=dn_div(gl,t.hi); ga[2*nk+1]=up_mul(w,up_mul(t.hi,up_mul(t.hi,t.hi))); nk++; wbt=up_add(wbt,w); }
        if(!nk){ r[0]=r[1]=r[2]=0; continue; }
        qsort(ga,nk,2*sizeof(double),cmpd); qsort(gb,nk,2*sizeof(double),cmpd);
        p1[0]=p2[0]=0; for(int k=0;k<nk;k++){ g1[k]=ga[2*k]; p1[k+1]=up_add(p1[k],ga[2*k+1]); g2[k]=gb[2*k]; p2[k+1]=up_add(p2[k],gb[2*k+1]); }
        Tab Ta={nk,g1,p1}, Tb={nk,g2,p2};
        /* frames: 0 v->a, 1 a->v, 2 v->b, 3 b->v */
        I ca=idiv(c.x,c.t), sa=idiv(c.rho,c.t), cas=idiv(ip(xs),c.ts), sas=idiv(ip(rs),c.ts);
        double RMa=8; while(dn_mul(c.t.lo,RMa)<7) RMa*=2;
        c.F[0]=(Frame){c.t,ca,ineg(sa),ONE, c.ts,cas,ineg(sas),ONE, 1,0,{0,1,2},&Ta,RMa};
        c.F[1]=(Frame){c.t,isub(c.t,ca),ineg(sa),isqr(c.sig), c.ts,isub(c.ts,cas),ineg(sas),isqr(c.sigs), 1,1,{1,0,2},&Ta,RMa};
        c.F[2]=(Frame){ONE,c.x,c.rho,c.t2, ONE,ip(xs),ip(rs),isqr(c.ts), 0,0,{0,2,1},&Tb,8};
        c.F[3]=(Frame){ONE,isub(ONE,c.x),c.rho,isqr(c.sig), ONE,isub(ONE,ip(xs)),ip(rs),isqr(c.sigs), 0,0,{1,2,0},&Tb,8};
        if(iv_fail) continue;
        double tot[3]={0,0,0};
        for(int fr=0;fr<4;fr++){ Ctx X; X.c=&c; X.fr=fr; X.acc[0]=X.acc[1]=X.acc[2]=0; X.nb=0; X.ns=0; X.omt=c.F[fr].tab->pre[nk];
            rec(&X,0.0,c.F[fr].RM,0,NT,0,NT,CM[i],NULL); nbx+=X.nb;
            for(int j=0;j<3;j++){ tot[j]=up_add(tot[j],X.acc[j]); fr_loc[3*fr+j]=up_add(fr_loc[3*fr+j],up_mul(up_mul(K2.hi,2.0),X.acc[j])); } }
        if(iv_fail) continue;
        for(int j=0;j<3;j++) r[j]= (CM[i]>>j&1)? up_mul(K2.hi, up_add(up_mul(2.0,tot[j]), up_mul(up_mul(NIN[j],TAIL),wbt))) : INFINITY;
        if(ck){
          #pragma omp critical(ckw)
          { fprintf(ck,"%d %d %d %a %a %a %ld .\n",i,BX[i],BR[i],r[0],r[1],r[2],nbx-nb0); fflush(ck); } } }
      #pragma omp critical
      { boxes+=nbx; for(int k=0;k<12;k++) FR[k]+=fr_loc[k]; } }
    double net=0, mainS[3]={0,0,0}, rejS[3]={0,0,0}, netS[3]={0,0,0};
    for(int i=0;i<m;i++) for(int j=0;j<3;j++){ double mm=M[3*i+j], rr=R[3*i+j];
        if(i%SUB) continue;
        if(SELM && (((BX[i]/SELP)*7+(BR[i]/SELP)*13)%SELM)) continue;
        mainS[j]=dn_add(mainS[j],mm); if(rr<INFINITY) rejS[j]=up_add(rejS[j],rr); else if(mm>0) skipped++;
        if(rr<mm){ double d=dn_add(mm,-rr); netS[j]=dn_add(netS[j],d); net=dn_add(net,d); } }
    if(argc>9){ FILE*o=fopen(argv[9],"w"); fprintf(o,"# n %d nb %d nf %d\n",n,nbk,nf);
        for(int i=0;i<m;i++) fprintf(o,"%d %d %.17g %.17g %.17g %.17g %.17g %.17g\n",BX[i],BR[i],M[3*i],M[3*i+1],M[3*i+2],R[3*i],R[3*i+1],R[3*i+2]); fclose(o); }
    printf("n %d nb %d nf %d epsa %g epsr %g sw %g srmin %g tw %g subd %d\n main %.7f %.7f %.7f\n rej<= %.7f %.7f %.7f (sum %.7f)\n net>= %.7f %.7f %.7f\n s >= %.7f | boxes %ld skipped %ld\n",
        n,nbk,nf,EPSA,EPSR,SW,SRMIN,TW,SUBD,mainS[0],mainS[1],mainS[2],rejS[0],rejS[1],rejS[2],rejS[0]+rejS[1]+rejS[2],netS[0],netS[1],netS[2],net,boxes,skipped);
    const char*fn[4]={"v->a","a->v","v->b","b->v"}; for(int f=0;f<4;f++) printf(" frame %s: %.7f %.7f %.7f\n",fn[f],FR[3*f],FR[3*f+1],FR[3*f+2]);
    return 0; }
