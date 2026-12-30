#pragma once
/* 113a, program 1: tools on top of iv.h (intervals, rounding mode downward) and ugeo.h (area of a union of discs).
   Notation of ../SPEC.md. a = 17/20, b0 = 1/2. */
#include "iv.h"
#include "ugeo.h"
#include <string.h>
/* c(x, s) = (20 s - 3 - 20 x)/17,  b(x) = 1 - 20 x/17,  m(x) = 1 + 20 x/3   for doubles x, s (taken as exact numbers) */
static inline I cfun(double x,double s){ return idiv(isub(isub(iscale(ip(s),20.0),ip(3.0)),iscale(ip(x),20.0)),ip(17.0)); }
static inline I bfun(double x){ return isub(ip(1.0),idiv(iscale(ip(x),20.0),ip(17.0))); }
static inline I mfun(double x){ return iadd(ip(1.0),idiv(iscale(ip(x),20.0),ip(3.0))); }
/* sine and cosine of an interval inside [-3.2, 3.2]: series for th/16, then four doublings */
static void isincos(I th,I* sn,I* cs){
    if(!(th.lo>=-3.2 && th.hi<=3.2)){ fprintf(stderr,"isincos: argument out of range\n"); exit(1); }
    I h=iscale(th,0.0625), h2=isqr(h), s=ip(0.0), c=ip(0.0), ts=h, tc=ip(1.0);
    for(int k=0;k<8;k++){                               /* ts = h^(2k+1)/(2k+1)!,  tc = h^(2k)/(2k)! */
        if(k&1){ s=isub(s,ts); c=isub(c,tc); } else { s=iadd(s,ts); c=iadd(c,tc); }
        tc=idiv(imul(tc,h2),ip((double)((2*k+1)*(2*k+2))));
        ts=idiv(imul(ts,h2),ip((double)((2*k+2)*(2*k+3)))); }
    /* alternating series with decreasing terms (|h| <= 0.2): the tails are below the next terms, which ts and tc now hold */
    double Rs=fmax(fabs(ts.lo),fabs(ts.hi)), Rc=fmax(fabs(tc.lo),fabs(tc.hi));
    s.lo=s.lo-Rs; s.hi=up_add(s.hi,Rs); c.lo=c.lo-Rc; c.hi=up_add(c.hi,Rc);
    for(int k=0;k<4;k++){ I s2=iscale(imul(s,c),2.0), c2=isub(ip(1.0),iscale(isqr(s),2.0)); s=s2; c=c2;
        if(s.lo<-1) s.lo=-1; if(s.hi>1) s.hi=1; if(c.lo<-1) c.lo=-1; if(c.hi>1) c.hi=1; }
    *sn=s; *cs=c; }
/* the point s (cos th, sin th): a double point and a bound eps of its distance from the true point */
typedef struct { double x,y,eps; } Pt;
static Pt polar(double s,I th){ I sn,cs; isincos(th,&sn,&cs); I X=iscale(cs,s), Y=iscale(sn,s);
    Pt p; p.x=X.lo; p.y=Y.lo; p.eps=up_add(up_add(X.hi,-X.lo),up_add(Y.hi,-Y.lo)); return p; }
/* the angle pi * num/den */
static inline I angle(long num,long den){ return imul(IPI,idiv(ip((double)num),ip((double)den))); }
/* enclosure of the area of a union of at most 8 discs. Where ugeo.h cannot decide a comparison, all radii are moved by a small
   amount up (for the upper end) and down (for the lower end); the area grows with every radius. */
static __thread long ua_retry=0;
static I UA(const DiscI* d,int n){ int ok; iv_fail=0; I A=union_area_iv(d,n,&ok); if(ok && !iv_fail && A.lo==A.lo && A.hi==A.hi && A.hi<1e300 && A.lo>-1e300) return A;
    ua_retry++; double del=1e-11;
    for(int t=0;t<14;t++,del=up_mul(del,4.0)){ DiscI u[8],l[8]; int nl=0;
        for(int i=0;i<n;i++){ u[i]=d[i]; u[i].r.lo=d[i].r.lo+del; u[i].r.hi=up_add(d[i].r.hi,del); if(u[i].r.lo<d[i].r.hi) u[i].r.lo=d[i].r.hi;     /* a radius above every admissible one */
            double lo=d[i].r.lo-del; lo=nextafter(lo,-INFINITY); if(lo>0){ l[nl]=d[i]; l[nl].r.lo=lo; l[nl].r.hi=lo; nl++; } }
        int ok1,ok2=1; iv_fail=0; I Au=union_area_iv(u,n,&ok1); int f1=iv_fail; iv_fail=0; I Al=ip(0.0); if(nl>0) Al=union_area_iv(l,nl,&ok2); int f2=iv_fail; iv_fail=0;
        if(ok1&&ok2&&!f1&&!f2&&Au.hi==Au.hi&&Al.lo==Al.lo&&Au.hi<1e300&&Al.lo>-1e300){ I r={Al.lo,Au.hi}; if(r.lo<0) r.lo=0; return r; } }
    fprintf(stderr,"UA: no decision after all retries\n"); exit(1); }
/* F_k(u/pi) = (1 + u/pi)^(-(k+3/2)) for a double u >= 0 */
static inline I Fk(int k,double u){ I t=iadd(ip(1.0),idiv(ip(u),IPI)), pw=t; for(int i=0;i<k;i++) pw=imul(pw,t); return idiv(ip(1.0),imul(pw,isqrt(t))); }
/* psi_k(u, d) = F_k(u/pi) - F_k((u+d)/pi), upper and lower bounds for doubles u, d >= 0 */
static inline double psi_up(int k,double u,double d){ if(u<0) u=0; if(d<=0) return 0; double v=-((-Fk(k,u).hi)+Fk(k,up_add(u,d)).lo); return v>0?v:0; }
static inline double psi_dn(int k,double u,double d){ if(u<0) u=0; if(d<=0) return 0; double v=Fk(k,u).lo-Fk(k,u+d).hi; return v>0?v:0; }
static const DiscI B0disc={0.0,0.0,{1.0,1.0}};
