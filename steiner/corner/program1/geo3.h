/* 3D helpers for the corner rule certificate (PROOF.md sections 5 to 7). Needs FE_DOWNWARD (iv_init in every thread). */
#include "ugeo.h"
static const I IOM={4.1887902047863905, 4.1887902047863914};      /* omega = 4 pi/3 = 4.18879020478639098... */
static const I ISQ3={1.7320508075688772, 1.7320508075688774};     /* sqrt 3 = 1.73205080756887729... */
static const I IG43={0.8929795115692491, 0.8929795115692493};     /* Gamma(4/3) = 0.892979511569249211... */
static inline I icube(I a){ return imul(a,isqr(a)); }              /* a >= 0 in all uses */
/* cube root of a positive interval: float guess, widened until cubing proves it */
static I icbrt(I x){ if(!(x.lo>0)){ iv_fail=1; return (I){0,INFINITY}; }
    double lo=cbrt(x.lo), hi=cbrt(x.hi);
    for(int k=0;k<100 && up_mul(up_mul(lo,lo),lo)>x.lo;k++) lo=nextafter(lo,0);
    for(int k=0;k<100 && dn_mul(dn_mul(hi,hi),hi)<x.hi;k++) hi=nextafter(hi,INFINITY);
    if(up_mul(up_mul(lo,lo),lo)>x.lo || dn_mul(dn_mul(hi,hi),hi)<x.hi) iv_fail=1;
    return (I){lo,hi}; }
static inline I ipow73(I v){ return idiv(ip(1.0), imul(isqr(v),icbrt(v))); }       /* v^(-7/3)  */
static inline I ipow103(I v){ return idiv(ip(1.0), imul(icube(v),icbrt(v))); }     /* v^(-10/3) */
/* volume of the intersection of two balls, radii r1, r2 >= 0, centre distance d >= 0. Encloses the three regimes. */
static I ilens3(I r1,I r2,I d){
    I rs=iadd(r1,r2), rd=isub(r1,r2); I ard= rd.lo>=0? rd : (rd.hi<=0? ineg(rd) : (I){0,fmax(-rd.lo,rd.hi)});
    I rmin={fmin(r1.lo,r2.lo),fmin(r1.hi,r2.hi)}; I full=imul(IOM,icube(rmin));
    if(d.lo>=rs.hi) return ip(0.0);
    if(d.hi<=ard.lo) return full;
    I res;
    if(d.lo>0){ I e=isub(rs,d); if(e.lo<0) e.lo=0;
        I q=isub(iadd(isqr(d),imul(iscale(d,2.0),rs)), iscale(isqr(rd),3.0));
        res=idiv(imul(IPI,imul(isqr(e),q)), iscale(d,12.0)); if(res.lo<0) res.lo=0; if(res.hi>full.hi) res.hi=full.hi; }
    else res=(I){0,full.hi};
    if(!(d.hi<rs.lo)) res.lo=0;                         /* may be disjoint */
    if(!(d.lo>ard.hi)){ res.hi=full.hi; if(res.lo>full.lo) res.lo=full.lo; }   /* may be nested */
    return res; }
/* area of the intersection of two discs (regimes enclosed); *ok=0 if undecidable */
static I dlens(I r1,I r2,I d,int*ok){
    I rs=iadd(r1,r2), rd=isub(r1,r2); I ard= rd.lo>=0? rd : (rd.hi<=0? ineg(rd) : (I){0,fmax(-rd.lo,rd.hi)});
    if(d.lo>=rs.hi) return ip(0.0);
    if(d.hi<=ard.lo){ I rmin={fmin(r1.lo,r2.lo),fmin(r1.hi,r2.hi)}; return imul(IPI,isqr(rmin)); }
    if(d.hi<rs.lo && d.lo>ard.hi) return ilens(r1,r2,d);
    *ok=0; return ip(0.0); }
/* Triple intersection volume of three balls with centres (cx[i], cy[i], 0) and radii r[i], by horizontal slices
   of thickness DH = 1/NSL (PROOF.md section 6): lower and upper bounds. */
#ifndef NSL
#define NSL 256
#endif
static void triple3(const double*cx,const double*cy,const I*r,double*Tlo,double*Thi){
    double rmin_hi=fmin(r[0].hi,fmin(r[1].hi,r[2].hi)), rmin_lo=fmin(r[0].lo,fmin(r[1].lo,r[2].lo));
    I d01=idist(cx[0],cy[0],cx[1],cy[1]), d02=idist(cx[0],cy[0],cx[2],cy[2]), d12=idist(cx[1],cy[1],cx[2],cy[2]);
    const double DH=1.0/NSL; double slo=0, shi=0;
    for(int k=0;k<NSL*4;k++){ double h=k*DH;            /* exact: k/NSL with NSL a power of two */
        if(!(h<rmin_hi)) break;
        DiscI D[3]; int ok=1; double amin=INFINITY; I sa=ip(0.0);
        for(int i=0;i<3;i++){ I q=isub(isqr(r[i]),isqr(ip(h))); if(q.lo<0) q.lo=0; D[i].x=cx[i]; D[i].y=cy[i]; D[i].r=isqrt(q);
            I ai=imul(IPI,q); sa=iadd(sa,ai); if(ai.hi<amin) amin=ai.hi; if(!(D[i].r.lo>0)) ok=0; }
        double alo=0, ahi=amin;
        if(ok){ I l01=dlens(D[0].r,D[1].r,d01,&ok), l02=dlens(D[0].r,D[2].r,d02,&ok), l12=dlens(D[1].r,D[2].r,d12,&ok);
            if(ok){ int ok2; I u=union_area_iv(D,3,&ok2);
                if(ok2){ I t=iadd(isub(u,sa),iadd(l01,iadd(l02,l12))); if(t.lo>alo) alo=t.lo; if(t.hi<ahi) ahi=t.hi; if(ahi<0) ahi=0; }
                double m=fmin(l01.hi,fmin(l02.hi,l12.hi)); if(m<ahi) ahi=m; } }
        shi=up_add(shi,ahi);                             /* left endpoint: upper sum */
        if(k>=1 && h<rmin_lo) slo=dn_add(slo,alo);      /* right endpoints h_1 .. h_K, K = floor(rmin_lo/DH): lower sum */
    }
    *Tlo=dn_mul(dn_mul(slo,DH),2.0); *Thi=up_mul(up_mul(shi,DH),2.0); }
/* volume of the union of three balls: lower and upper bounds */
static void union3(const double*cx,const double*cy,const I*r,double*Vlo,double*Vhi){
    I d01=idist(cx[0],cy[0],cx[1],cy[1]), d02=idist(cx[0],cy[0],cx[2],cy[2]), d12=idist(cx[1],cy[1],cx[2],cy[2]);
    I s=imul(IOM,iadd(icube(r[0]),iadd(icube(r[1]),icube(r[2]))));
    I j=iadd(ilens3(r[0],r[1],d01),iadd(ilens3(r[0],r[2],d02),ilens3(r[1],r[2],d12)));
    double Tl,Th; triple3(cx,cy,r,&Tl,&Th); I v=iadd(isub(s,j),(I){Tl,Th}); *Vlo=v.lo; *Vhi=v.hi; }
/* ---- lower bound of the triple intersection of three balls (PROOF.md 6.5, "three balls at once") ----
   Table of lower bounds of acos on a grid; acos is decreasing, so acos(c) >= ACT[k] for any grid point c_k >= c. */
#define NAC 65536
static double ACT[NAC+1];
static void act_init(void){ for(int k=0;k<=NAC;k++){ double c=-1.0+k*(2.0/NAC); ACT[k]=iacos_pt(c).lo; if(ACT[k]<0) ACT[k]=0; } ACT[NAC]=0; }
static inline double acos_lo(double c){ if(!(c<1)) return 0; if(c<-1) c=-1; int k=(int)floor((c+1.0)*(NAC/2.0))+2; if(k>NAC) k=NAC; return ACT[k]; }
/* lower bound of the area of the intersection of two discs of radii sqrt(a2), sqrt(b2) at centre distance <= w */
static double lens2_lo(double a2,double b2,double w){
    if(!(a2>0) || !(b2>0)) return 0;
    double ra=sqrt(a2), rb=sqrt(b2);                         /* rounded down */
    if(w>=dn_add(ra,rb)) return 0;
    double mn=ra<rb?ra:rb, df=ra<rb? dn_add(rb,-ra):dn_add(ra,-rb);
    if(w<=df) return dn_mul(IPI.lo,dn_mul(mn,mn));
    I A=ip(ra), B=ip(rb), W=ip(w), A2=isqr(A), B2=isqr(B), W2=isqr(W);
    I c1=idiv(iadd(isub(W2,B2),A2), imul(iscale(W,2.0),A)), c2=idiv(iadd(isub(W2,A2),B2), imul(iscale(W,2.0),B));
    I k=imul(imul(iadd(ineg(W),iadd(A,B)), iadd(W,isub(A,B))), imul(iadd(isub(W,A),B), iadd(W,iadd(A,B)))); if(k.hi<0) k.hi=0;
    double area=dn_add(dn_add(dn_mul(A2.lo,acos_lo(c1.hi)),dn_mul(B2.lo,acos_lo(c2.hi))), -up_mul(nextafter(sqrt(k.hi),INFINITY),0.5));
    return area>0?area:0; }
/* balls 1, 2 (radii R1, R2, centre distance d12) and ball 3 (radius r3 at distances d1, d2 from the centres of 1, 2).
   Slices orthogonal to the axis of 1 and 2: the slice of (1 n 2) is a disc on the axis, the slice of 3 a disc at
   distance w3 from the axis; both squared radii are concave in the position s, so their minimum over an interval of
   s is taken at an end point. */
#ifndef NTS
#define NTS 12
#endif
static double tri_lo(I R1,I R2,I d12,double r3,I d1,I d2){
    if(!(r3>0) || !(d12.lo>0)) return 0;
    int sv=iv_fail; iv_fail=0;
    I s3=idiv(iadd(isub(isqr(d1),isqr(d2)),isqr(d12)), iscale(d12,2.0)); I w2=isub(isqr(d1),isqr(s3));
    double w3=w2.hi>0? nextafter(sqrt(w2.hi),INFINITY):0;
    double lo=fmax(-R1.lo,fmax(d12.hi-R2.lo,s3.hi-r3)), hi=fmin(R1.lo,fmin(d12.lo+R2.lo,s3.lo+r3));
    if(iv_fail || !(hi>lo)){ iv_fail=sv; return 0; }
    double hstep=(hi-lo)/NTS, sum=0, pa=0, pb=0; I R12=isqr(R1), R22=isqr(R2), r32=isqr(ip(r3));
    for(int k=0;k<=NTS;k++){ double s=lo+k*hstep; if(k==NTS) s=fmin(s,hi); I S=ip(s);
        double a2=fmin(isub(R12,isqr(S)).lo, isub(R22,isqr(isub(S,d12))).lo), b2=isub(r32,isqr(isub(S,s3))).lo;
        if(k>0){ double ds=dn_add(s,-(lo+(k-1)*hstep)); if(ds>0) sum=dn_add(sum,dn_mul(lens2_lo(fmin(a2,pa),fmin(b2,pb),w3),ds)); }
        pa=a2; pb=b2; }
    iv_fail=sv; return sum; }
