#pragma once
/* Minimal interval arithmetic with directed rounding (IEEE 754 double).
   The FPU rounding mode must be FE_DOWNWARD (call iv_init() in every thread). Lower ends are computed directly
   (rounded down); upper ends as -( (-a) op b ) which, rounded down, is the upward-rounded result.
   sqrt is correctly rounded by IEEE; the upper end of sqrt is nextafter(sqrt_down(x), +inf).
   atan uses three argument halvings and an alternating Taylor series with an explicit remainder bound.
   Compile with: -O2 -frounding-math -ffp-contract=off -fno-fast-math (iv_init stops the program if the rounding does not work) */
#include <fenv.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
typedef struct { double lo, hi; } I;
static inline double up_mul(double a,double b);
static inline double up_add(double a,double b);
/* Sets the rounding mode and tests that directed rounding really works in this build: without -frounding-math a compiler may
   turn -((-a)*b) into a*b (the upper end is then rounded down) or fold constants in round-to-nearest. The operands are volatile
   so that the test is done at run time. A build that fails stops here, before any bound is computed. */
static inline void iv_init(void){ if(fesetround(FE_DOWNWARD)!=0){ fprintf(stderr,"fesetround failed\n"); exit(1);}
    volatile double t3=1.0, t9=3.0, one=1.0, tiny=0x1p-80; double x=t3/t9, dn=x*x, up=up_mul(x,x), sd=one+tiny, su=up_add(one,tiny), dd=t3/t9, ud=-((-t3)/t9);
    if(!(up>dn) || !(sd==1.0) || !(su>1.0) || !(ud>dd) || !(one-tiny<1.0)){
        fprintf(stderr,"iv_init: directed rounding does not work in this build (compile with -O2 -frounding-math -ffp-contract=off -fno-fast-math)\n"); exit(1); } }
static inline double dn_add(double a,double b){ return a+b; }
static inline double up_add(double a,double b){ return -((-a)-b); }
static inline double dn_mul(double a,double b){ return a*b; }
static inline double up_mul(double a,double b){ return -((-a)*b); }
static inline double dn_div(double a,double b){ return a/b; }
static inline double up_div(double a,double b){ return -((-a)/b); }
static inline I ip(double x){ I r={x,x}; return r; }
static inline I iadd(I a,I b){ I r={a.lo+b.lo, up_add(a.hi,b.hi)}; return r; }
static inline I isub(I a,I b){ I r={a.lo-b.hi, up_add(a.hi,-b.lo)}; return r; }
static inline I ineg(I a){ I r={-a.hi,-a.lo}; return r; }
static inline I imul(I a,I b){
    double p1=dn_mul(a.lo,b.lo),p2=dn_mul(a.lo,b.hi),p3=dn_mul(a.hi,b.lo),p4=dn_mul(a.hi,b.hi);
    double q1=up_mul(a.lo,b.lo),q2=up_mul(a.lo,b.hi),q3=up_mul(a.hi,b.lo),q4=up_mul(a.hi,b.hi);
    I r={fmin(fmin(p1,p2),fmin(p3,p4)), fmax(fmax(q1,q2),fmax(q3,q4))}; return r; }
static inline I isqr(I a){ if(a.lo>=0){ I r={dn_mul(a.lo,a.lo),up_mul(a.hi,a.hi)}; return r; }
    if(a.hi<=0){ I r={dn_mul(a.hi,a.hi),up_mul(a.lo,a.lo)}; return r; }
    I r={0, fmax(up_mul(a.lo,a.lo),up_mul(a.hi,a.hi))}; return r; }
static __thread int iv_fail=0;   /* one flag for each thread (changed from the W3 copy, where it was one flag for all) */   /* set when an operation is undefined on the interval (division by 0, sqrt of negative) */
#pragma omp threadprivate(iv_fail)
static inline I idiv(I a,I b){ if(b.lo<=0 && b.hi>=0){ iv_fail=1; I r={-INFINITY,INFINITY}; return r; }
    double p1=dn_div(a.lo,b.lo),p2=dn_div(a.lo,b.hi),p3=dn_div(a.hi,b.lo),p4=dn_div(a.hi,b.hi);
    double q1=up_div(a.lo,b.lo),q2=up_div(a.lo,b.hi),q3=up_div(a.hi,b.lo),q4=up_div(a.hi,b.hi);
    I r={fmin(fmin(p1,p2),fmin(p3,p4)), fmax(fmax(q1,q2),fmax(q3,q4))}; return r; }
static inline I isqrt(I a){ if(a.hi<0){ iv_fail=1; I r={0,0}; return r; }
    I r={ a.lo>0? sqrt(a.lo):0, nextafter(sqrt(a.hi),INFINITY)}; return r; }
static inline I iscale(I a,double c){ /* c exact double >= 0 */ I r={dn_mul(a.lo,c),up_mul(a.hi,c)}; return r; }
static inline I ihull(I a,I b){ I r={fmin(a.lo,b.lo),fmax(a.hi,b.hi)}; return r; }
static const I IPI={3.141592653589793, 3.1415926535897936};   /* pi lies strictly between these doubles */
/* atan of a single double p, enclosed */
/* (113a copy) the series of the m113b copy is kept as iatan_pt_slow; iatan_pt uses a table of atan(k/64), k = 0..64, made with it
   by iatan_init(), and atan p = atan pk + atan q, q = (p - pk)/(1 + p pk), |q| <= 1/128, atan q = q - q^3/3 + q^5/5 - q^7/7 + R, |R| <= |q|^9/9 */
static I iatan_pt_slow(double p){
    I y=ip(p), one=ip(1.0);
    for(int k=0;k<3;k++){ y=idiv(y, iadd(one, isqrt(iadd(one,isqr(y))))); }   /* atan(p)=8 atan(y) */
    I y2=isqr(y), term=y, s=ip(0.0); int N=9;    /* y <= tan(pi/32) < 0.0985, so the remainder below is under 1e-22 (it is added in any case) */
    for(int k=0;k<=N;k++){ I t=iscale(term,1.0); t=idiv(t,ip(2.0*k+1)); s= (k&1)? isub(s,t) : iadd(s,t); term=imul(term,y2); }
    /* remainder of the alternating series with decreasing terms: |R| <= y^(2N+3)/(2N+3); term now holds y^(2N+3) */
    double R=up_div(term.hi,2.0*N+3); s.lo=s.lo-R; s.hi=up_add(s.hi,R);
    return iscale(s,8.0);
}
static I iatan_tab[65]; static int iatan_tab_ready=0;
static void iatan_init(void){ for(int k=0;k<=64;k++) iatan_tab[k]=iatan_pt_slow(k/64.0); iatan_tab_ready=1; }   /* call once, before any other thread starts */
static I iatan_pt(double p){
    if(p<0){ return ineg(iatan_pt(-p)); }
    if(p>1){ /* atan(p) = pi/2 - atan(1/p), with 1/p in [0,1] */
        I q=idiv(ip(1.0),ip(p)); I a=iatan_pt(q.lo);
        /* atan increases with slope at most 1, so atan(1/p) <= atan(q.lo) + (q.hi - q.lo)   (one series in place of two) */
        I t={a.lo, up_add(a.hi, up_add(q.hi,-q.lo))};
        return isub(iscale(IPI,0.5), t); }
    if(!iatan_tab_ready) return iatan_pt_slow(p);
    int k=(int)(p*64+0.5); if(k>64) k=64; if(k<0) k=0; double pk=k/64.0;                 /* pk is exact */
    I q=idiv(isub(ip(p),ip(pk)), iadd(ip(1.0), imul(ip(p),ip(pk))));
    I q2=isqr(q);
    I s=isub(ip(1.0), imul(q2, isub(idiv(ip(1.0),ip(3.0)), imul(q2, isub(idiv(ip(1.0),ip(5.0)), idiv(q2,ip(7.0)))))));
    I r=imul(q,s);
    double aq=fmax(fabs(q.lo),fabs(q.hi)); if(!(aq<=0.0079)){ return iatan_pt_slow(p); }
    double q4=up_mul(up_mul(aq,aq),up_mul(aq,aq)); double R=up_div(up_mul(up_mul(q4,q4),aq),9.0);
    r.lo=r.lo-R; r.hi=up_add(r.hi,R);
    return iadd(iatan_tab[k], r);
}
static inline I iatan(I x){ I a=iatan_pt(x.lo);
    double w=up_add(x.hi,-x.lo);
    if(w<=1e-9){ I r={a.lo, up_add(a.hi,w)}; return r; }      /* slope of atan at most 1: narrow input, one series */
    I b=iatan_pt(x.hi); I r={a.lo,b.hi}; return r; }
/* atan2 on intervals, result in (-pi, pi]; sets iv_fail on branch ambiguity */
static I iatan2(I y,I x){
    if(x.lo>0) return iatan(idiv(y,x));
    if(x.hi<0){ I t=iatan(idiv(y,x)); if(y.lo>=0) return iadd(t,IPI); if(y.hi<0) return isub(t,IPI); iv_fail=1; return t; }
    I half={1.5707963267948966-1e-15, 1.5707963267948966+1e-15};   /* encloses pi/2 */
    if(y.lo>0) return isub(half, iatan(idiv(x,y)));
    if(y.hi<0) return isub(ineg(half), iatan(idiv(x,y)));
    iv_fail=1; I r={-4,4}; return r;
}
/* acos of an interval inside [-1,1] (clamped), decreasing */
static I iacos_pt(double z){ if(z>1) z=1; if(z<-1) z=-1; I Z=ip(z); I s=isqrt(isub(ip(1.0),isqr(Z))); if(s.lo<0) s.lo=0; return iatan2(s,Z); }
static inline I iacos(I z){ I a=iacos_pt(z.hi), b=iacos_pt(z.lo); I r={a.lo,b.hi}; return r; }
