/* geom.h: enclosures of volumes of regions made of balls about the three points of a triangle.
   Rounding mode FE_DOWNWARD (iv.h); every result is an interval or a lower / upper bound that holds for all
   triangles with sides in the given intervals.

   Points x, y, z with sides  a = |xy|, b = |xz|, c = |yz|.
   The first part (arccos table, Jlens, lens2, T3) is taken unchanged from the program for the closed triples of
   the earlier bound (trib.c, version trib-4, folder low3d/progB1): lens of two balls in closed form; intersection
   of three balls by slices orthogonal to the axis of the first two centres, with sqrt(area) concave (Brunn and
   Minkowski) for the upper bound and the chord rule for the lower bound.
   The second part is new: V3 (any of the three radii may be infinite), the lens L(rho) = B(y, rho) n B(z, rho),
   its part outside three balls, and the union of three balls with the lens. These are what a rule with an empty
   lens needs (families with one triangle per longest side: L. Eriksson's lemma; triangles with empty balls:
   T. Coleman).
   Call geom_init() once (after iv_init()). */
#include "iv.h"
#include "ivx.h"
#include <string.h>
static I OMEGA; static long GEOM_AMB=0;

/* ---- arccos by a table of enclosed cosines ---- */
#define MA 262144
static double COSLO[MA+1], COSHI[MA+1], THLO[MA+1], THHI[MA+1];      /* COSLO[i] <= cos(pi i/MA) <= COSHI[i], THLO[i] <= pi i/MA <= THHI[i] */
static void icossin(I a,I* c,I* s){ I a2=isqr(a); I tc=ip(1.0), ts=a; I sc=tc, ss=ts;       /* as in corner_rej2w.c: a^2 < 12 */
    for(int k=1;k<=24;k++){ tc=idiv(imul(tc,a2),ip((double)(2*k-1)*(2*k))); ts=idiv(imul(ts,a2),ip((double)(2*k)*(2*k+1)));
        if(k&1){ sc=isub(sc,tc); ss=isub(ss,ts); } else { sc=iadd(sc,tc); ss=iadd(ss,ts); } }
    I tc2=idiv(imul(tc,a2),ip(49.0*50)), ts2=idiv(imul(ts,a2),ip(50.0*51));
    double ec=fmax(fabs(tc2.lo),fabs(tc2.hi)), es=fmax(fabs(ts2.lo),fabs(ts2.hi));
    sc.lo=dn_add(sc.lo,-ec); sc.hi=up_add(sc.hi,ec); ss.lo=dn_add(ss.lo,-es); ss.hi=up_add(ss.hi,es);
    if(sc.lo<-1) sc.lo=-1; if(sc.hi>1) sc.hi=1; if(ss.lo<-1) ss.lo=-1; if(ss.hi>1) ss.hi=1; *c=sc; *s=ss; }
static void build_acos(void){ for(int i=0;i<=MA;i++){ I th=idiv(iscale(IPI,(double)i),ip((double)MA)); I c,s; icossin(th,&c,&s);
        COSLO[i]=c.lo; COSHI[i]=c.hi; THLO[i]=th.lo; THHI[i]=th.hi; } THLO[0]=0; THHI[0]=0; }
/* lower bound of arccos(u): an angle pi i/MA whose cosine is surely >= u */
static double acos_lo(double u){ if(!(u<1)) return 0; if(u<=-1) return THLO[MA];
    int i=(int)(acos(u)/3.141592653589793*MA)-1; if(i<0) i=0; if(i>MA) i=MA;            /* only a guess */
    while(i>0 && !(COSLO[i]>=u)) i--; if(!(COSLO[i]>=u)) return 0;
    while(i<MA && COSLO[i+1]>=u) i++;
    return THLO[i]; }
/* upper bound of arccos(u): an angle pi i/MA whose cosine is surely <= u */
static double acos_hi(double u){ if(!(u>-1)) return THHI[MA]; if(u>=1) return 0;
    int i=(int)(acos(u)/3.141592653589793*MA)+2; if(i<0) i=0; if(i>MA) i=MA;
    while(i<MA && !(COSHI[i]<=u)) i++; if(!(COSHI[i]<=u)) return THHI[MA];
    while(i>0 && COSHI[i-1]<=u) i--;
    return THHI[i]; }
static I iacos_t(I u){ I r={acos_lo(u.hi),acos_hi(u.lo)}; return r; }

/* J(r1, r2, D): volume of the intersection of two balls (radii exact doubles >= 0, distance an interval); from corner_rej2w.c */
static I Jlens(double r1,double r2,I D){
    if(!(r1>0)||!(r2>0)) return ip(0.0);
    I s=iadd(ip(r1),ip(r2)), d=isub(ip(r1),ip(r2)); double ad_lo=fmax(0,fmax(d.lo,-d.hi)), ad_hi=fmax(fabs(d.lo),fabs(d.hi));
    double rm=fmin(r1,r2); I full=imul(OMEGA,icube(ip(rm)));
    if(D.lo>=s.hi) return ip(0.0);
    if(D.hi<=ad_lo) return full;
    if(D.lo>ad_hi && D.hi<s.lo && D.lo>0){
        I a=isqr(isub(s,D)); I b=isub(iadd(isqr(D),iscale(imul(D,s),2.0)),iscale(isqr(d),3.0));
        I v=idiv(imul(IPI,imul(a,b)),iscale(D,12.0));
        if(v.lo<0) v.lo=0; if(v.hi>full.hi) v.hi=full.hi; return v; }
    {
    #pragma omp atomic
    GEOM_AMB++;
    }
    I r={0,full.hi}; return r; }
static I ballvol(double r){ if(!(r>0)) return ip(0.0); return imul(OMEGA,icube(ip(r))); }

/* ---- area of the intersection of two discs: squared radii al, be > 0, distance of the centres h >= 0 (intervals).
   A = al th_a + be th_b - (1/2) sqrt(Q_+), th_a = arccos(clamp((h^2 + al - be)/(2 h sqrt(al)))), th_b likewise,
   Q = 4 h^2 al - (h^2 + al - be)^2. With the clamp this one formula holds in all three cases (apart, overlapping, nested).
   Also returns the enclosures of th_a and th_b: dA/d(al) = th_a, dA/d(be) = th_b. ---- */
static I lens2(I al,I be,I h,I* tha,I* thb){
    I PIH={0,IPI.hi};
    if(!(al.lo>0)||!(be.lo>0)){ iv_fail=1; *tha=PIH; *thb=PIH; I r={0,0}; return r; }
    if(!(h.lo>0)){                                          /* h may be 0: only the monotone bounds */
        double mh=fmin(al.hi,be.hi); I r; r.hi=up_mul(IPI.hi,mh); *tha=PIH; *thb=PIH;
        if(h.hi>0){ I t1,t2; I v=lens2(al,be,ip(h.hi),&t1,&t2); r.lo=v.lo; } else r.lo=dn_mul(IPI.lo,fmin(al.lo,be.lo));
        return r; }
    I a=isqrt(al), b=isqrt(be), h2=isqr(h);
    I n1=iadd(h2,isub(al,be)), n2=iadd(h2,isub(be,al));
    I u1=idiv(n1,iscale(imul(h,a),2.0)), u2=idiv(n2,iscale(imul(h,b),2.0));
    *tha=iacos_t(u1); *thb=iacos_t(u2);
    I Q=isub(iscale(imul(h2,al),4.0),isqr(n1)); if(Q.lo<0) Q.lo=0; if(Q.hi<0) Q.hi=0;
    I rt=isqrt(Q);
    I A=isub(iadd(imul(al,*tha),imul(be,*thb)),iscale(rt,0.5));
    double mh=up_mul(IPI.hi,fmin(al.hi,be.hi)); if(A.hi>mh) A.hi=mh; if(A.lo<0) A.lo=0; if(A.hi<0) A.hi=0; return A; }

/* ---- T = |B1 n B2 n B3|: slices orthogonal to the axis x1 x2 (NOTE_LOW.md, section 6). sqrt(A(s)) is concave. ---- */
#ifndef NT
#define NT 24
#endif
static double CK[NT+1];
typedef struct { double Alo,Ahi,qlo,qhi,mlo,mhi; int pos; } Node;
static double sqint_hi(double len,double ya,double yb){ if(len==0) return 0; if(!(len>0)||ya!=ya||yb!=yb) return INFINITY; if(ya<0) ya=0; if(yb<0) yb=0;
    return up_div(up_mul(len,up_add(up_add(up_mul(ya,ya),up_mul(ya,yb)),up_mul(yb,yb))),3.0); }
/* upper bound of m * w for a slope m of either sign and a width w in [wlo, whi], 0 <= wlo <= whi */
static double mw_hi(double m,double wlo,double whi){ return m>=0? up_mul(m,whi) : up_mul(m,wlo); }
/* upper bound of the largest value of R2 - (s - c)^2 for s in [x0, x1], c in [c.lo, c.hi] */
static double parmax(double R2hi,I c,double x0,double x1){ double d=0; if(c.hi<x0) d=dn_add(x0,-c.hi); else if(c.lo>x1) d=dn_add(c.lo,-x1); return up_add(R2hi,-dn_mul(d,d)); }
/* The distances are intervals: the bounds hold for every triangle with sides in them (point intervals in the main rule). */
static void T3(I D12,I D13,I D23,double r1,double r2,double r3,int want,double* Tlo,double* Thi){
    /* want: 1 = lower bound only, 2 = upper bound only, 3 = both */
    *Tlo=0; I mn=ballvol(fmin(r1,fmin(r2,r3))); *Thi=mn.hi;
    if(!(D12.lo>0)||!(D13.lo>=0)||!(D23.lo>=0)||!(r1>0)||!(r2>0)||!(r3>0)){ if(!(r1>0)||!(r2>0)||!(r3>0)) *Thi=0; return; }
    /* a ball inside another one: if d_ij + r_j <= r_i then B_j lies in B_i and T = |B_j n B_k|, a lens in closed form */
    { const I* Dm[3][3]={{0,&D12,&D13},{&D12,0,&D23},{&D13,&D23,0}}; double rr[3]={r1,r2,r3};
      for(int i=0;i<3;i++) for(int j=0;j<3;j++){ if(i==j) continue; int k=3-i-j;
          if(up_add(Dm[i][j]->hi,rr[j])<=rr[i]){ int sv0=iv_fail; iv_fail=0; I J=Jlens(rr[j],rr[k],*Dm[j][k]);
              if(!iv_fail){ iv_fail=sv0; if(J.lo>0) *Tlo=J.lo; if(J.hi<*Thi) *Thi=J.hi; return; } iv_fail=sv0; } } }
    int sv=iv_fail; iv_fail=0;
    I sD=idiv(iadd(isub(isqr(D13),isqr(D23)),isqr(D12)),iscale(D12,2.0));
    I h2=isub(isqr(D13),isqr(sD)); if(h2.lo<0) h2.lo=0; if(h2.hi<0) h2.hi=0; I h=isqrt(h2);
    I r1q=isqr(ip(r1)), r2q=isqr(ip(r2)), r3q=isqr(ip(r3));
    double lo=fmax(fmax(-r1,dn_add(D12.lo,-r2)),dn_add(sD.lo,-r3)), hi=fmin(fmin(r1,up_add(D12.hi,r2)),up_add(sD.hi,r3));
    if(iv_fail){ iv_fail=sv; return; }
    if(!(hi>lo)){ *Thi=0; iv_fail=sv; return; }
    double s[NT+1]; Node nd[NT+1]; double len=hi-lo;
    for(int k=0;k<=NT;k++){ s[k]= k==0? lo : (k==NT? hi : lo+len*CK[k]); if(k>0 && !(s[k]>s[k-1])) s[k]=s[k-1]; if(s[k]>hi) s[k]=hi; }
    for(int k=0;k<=NT;k++){ Node* n=&nd[k]; n->Alo=0; n->Ahi=0; n->qlo=0; n->qhi=0; n->mlo=0; n->mhi=0; n->pos=0;
        I S=ip(s[k]); I p=isub(r1q,isqr(S)), q=isub(r2q,isqr(isub(S,D12)));
        I al={fmin(p.lo,q.lo),fmin(p.hi,q.hi)}; I ds=isub(S,sD); I be=isub(r3q,isqr(ds));
        if(!(al.hi>0)||!(be.hi>0)) continue;                         /* A = 0 at this node */
        I dp=ip(-2.0*s[k]); I dq=ineg(isub(S,D12)); dq=iadd(dq,dq);                  /* derivatives of the two parabolas: -2 s (exact) and -2 (s - d12) */
        I dal; if(p.hi<q.lo) dal=dp; else if(q.hi<p.lo) dal=dq; else dal=ihull(dp,dq);
        I dbe=ineg(ds); dbe=iadd(dbe,dbe);
        if(al.lo>0 && be.lo>0){ I ta,tb; I A=lens2(al,be,h,&ta,&tb); n->Alo=A.lo; n->Ahi=A.hi;
            if(A.lo>0){ n->pos=1; n->qlo=sqrt(A.lo); n->qhi=nextafter(sqrt(A.hi),INFINITY);
                I Ap=iadd(imul(ta,dal),imul(tb,dbe)); I q2={dn_mul(2.0,n->qlo),up_mul(2.0,n->qhi)}; I m=idiv(Ap,q2); n->mlo=m.lo; n->mhi=m.hi; } }
        else { I al2=al, be2=be; if(al2.lo<=0) al2.lo=al2.hi; if(be2.lo<=0) be2.lo=be2.hi;      /* only an upper bound: use the upper ends */
            al2.lo=al2.hi; be2.lo=be2.hi; I ta,tb; I A=lens2(al2,be2,h,&ta,&tb); n->Ahi=A.hi; } }
    double TL=0, TH=0;
    for(int k=0;k<NT;k++){ double wlo=dn_add(s[k+1],-s[k]), whi=up_add(s[k+1],-s[k]); if(!(whi>0)) continue;
        Node *n0=&nd[k], *n1=&nd[k+1];
        if((want&1) && n0->pos && n1->pos && wlo>0)
            TL=dn_add(TL,dn_div(dn_mul(wlo,dn_add(dn_add(n0->Alo,dn_mul(n0->qlo,n1->qlo)),n1->Alo)),3.0));
        if(want&2){ double best=INFINITY;
            if(!(n0->pos && n1->pos)){                           /* first order: largest squared radii of the slice */
                double am=fmin(parmax(r1q.hi,ip(0.0),s[k],s[k+1]),parmax(r2q.hi,D12,s[k],s[k+1])), bm=parmax(r3q.hi,sD,s[k],s[k+1]);
                if(!(am>0)||!(bm>0)) best=0; else { I ta,tb; I A=lens2(ip(am),ip(bm),h,&ta,&tb); best=up_mul(whi,A.hi); } }
            if(n0->pos){ double y=up_add(n0->qhi,mw_hi(n0->mhi,wlo,whi)); double c=sqint_hi(whi,n0->qhi,y); if(c<best) best=c; }      /* tangent at the left node */
            if(n1->pos){ double y=up_add(n1->qhi,mw_hi(-n1->mlo,wlo,whi)); double c=sqint_hi(whi,n1->qhi,y); if(c<best) best=c; }     /* tangent at the right node */
            if(n0->pos && n1->pos && n0->mhi>n1->mlo && wlo>0){     /* both tangents, cut at about their crossing (any cut is valid) */
                double t=(n1->qhi-n1->mlo*whi-n0->qhi)/(n0->mhi-n1->mlo); if(!(t>=0)) t=0; if(t>wlo) t=wlo;
                double tau=up_add(whi,-t), taul=dn_add(wlo,-t); if(taul<0) taul=0;      /* the right part has a length in [taul, tau] */
                double y0=up_add(n0->qhi,up_mul(n0->mhi,t)), y1=up_add(n1->qhi,mw_hi(-n1->mlo,taul,tau));
                double c=up_add(sqint_hi(t,n0->qhi,y0),sqint_hi(tau,n1->qhi,y1)); if(c<best) best=c; }
            TH=up_add(TH,best); } }
    if(iv_fail){ iv_fail=sv; return; }                               /* keep the trivial bounds */
    iv_fail=sv; if(want&1) *Tlo=TL; if((want&2) && TH<*Thi) *Thi=TH; }

static void geom_init(void){ OMEGA=ipi43(); build_acos(); for(int k=0;k<=NT;k++) CK[k]=0.5*(1.0-cos(3.141592653589793*k/NT)); /* any increasing nodes are valid */ }

/* ================= second part ================= */
/* |B(x, rx) n B(y, ry) n B(z, rz)| as an interval; a radius may be INFINITY (no ball), not all three.
   want: 1 lower end only (upper end trivial), 2 upper end only, 3 both. */
static I V3(I a,I b,I c,double rx,double ry,double rz,int want){
    int fx=isfinite(rx), fy=isfinite(ry), fz=isfinite(rz);
    if((fx&&!(rx>0))||(fy&&!(ry>0))||(fz&&!(rz>0))) return ip(0.0);
    if(fx&&fy&&fz){ double tl,th; T3(a,b,c,rx,ry,rz,want,&tl,&th); I r={tl,th}; return r; }
    if(fx&&fy) return Jlens(rx,ry,a);
    if(fx&&fz) return Jlens(rx,rz,b);
    if(fy&&fz) return Jlens(ry,rz,c);
    if(fx) return ballvol(rx); if(fy) return ballvol(ry); if(fz) return ballvol(rz);
    iv_fail=1; I r={0,INFINITY}; return r; }
/* the same for radii that are intervals with exact ends: the volume is nondecreasing in each radius */
static I V3r(I a,I b,I c,I rx,I ry,I rz){
    I lo=V3(a,b,c,rx.lo,ry.lo,rz.lo,1), hi=V3(a,b,c,rx.hi,ry.hi,rz.hi,2); I r={lo.lo,hi.hi}; if(r.lo<0) r.lo=0; return r; }
static inline I imin_r(I r,I rho){ I m={fmin(r.lo,rho.lo),fmin(r.hi,rho.hi)}; return m; }
static const I RINF={INFINITY,INFINITY};

/* |L(rho) n (B(x, r1) u B(y, r2) u B(z, r3))|, L(rho) = B(y, rho) n B(z, rho). Radii are intervals with exact ends
   (a radius 0 = no ball). Inclusion and exclusion; concentric balls are replaced by the smaller one. */
static I lens_in_balls(I a,I b,I c,I rho,I r1,I r2,I r3){
    I m2=imin_r(r2,rho), m3=imin_r(r3,rho);
    I s=V3r(a,b,c,r1,rho,rho);
    s=iadd(s,V3r(a,b,c,RINF,m2,rho)); s=iadd(s,V3r(a,b,c,RINF,rho,m3));
    s=isub(s,V3r(a,b,c,r1,m2,rho)); s=isub(s,V3r(a,b,c,r1,rho,m3)); s=isub(s,V3r(a,b,c,RINF,m2,m3));
    s=iadd(s,V3r(a,b,c,r1,m2,m3));
    I L=V3r(a,b,c,RINF,rho,rho); if(s.lo<0) s.lo=0; if(s.hi>L.hi) s.hi=L.hi; return s; }
/* |L(rho) \ (B(x, r1) u B(y, r2) u B(z, r3))| */
static I lens_minus_balls(I a,I b,I c,I rho,I r1,I r2,I r3){
    if(r2.lo>=rho.hi || r3.lo>=rho.hi) return ip(0.0);                 /* the lens lies in a ball about y or z */
    I L=V3r(a,b,c,RINF,rho,rho); I v=isub(L,lens_in_balls(a,b,c,rho,r1,r2,r3)); if(v.lo<0) v.lo=0; if(v.hi>L.hi) v.hi=L.hi; if(v.hi<0) v.hi=0; return v; }
/* |B(x, r1) u B(y, r2) u B(z, r3)| */
static I union3(I a,I b,I c,I r1,I r2,I r3){
    I v=iadd(iadd(V3r(a,b,c,r1,RINF,RINF),V3r(a,b,c,RINF,r2,RINF)),V3r(a,b,c,RINF,RINF,r3));
    v=isub(v,V3r(a,b,c,r1,r2,RINF)); v=isub(v,V3r(a,b,c,r1,RINF,r3)); v=isub(v,V3r(a,b,c,RINF,r2,r3));
    v=iadd(v,V3r(a,b,c,r1,r2,r3)); if(v.lo<0) v.lo=0; return v; }
/* |B(x, r1) u B(y, r2) u B(z, r3) u L(rho)| */
static I union3_lens(I a,I b,I c,I rho,I r1,I r2,I r3){ return iadd(union3(a,b,c,r1,r2,r3),lens_minus_balls(a,b,c,rho,r1,r2,r3)); }
