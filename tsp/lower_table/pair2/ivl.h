/* ivl.h -- interval arithmetic with outward rounding, written for the programs A2 and B2.
   Rule: the rounding mode is FE_UPWARD all the time (set once in main, tested by iv_check()).  An upper end is computed directly;
   a lower end is computed as -( (-a) op b ) through a volatile, so that the compiler cannot fold the two negations.
   Build with -frounding-math -ffp-contract=off -fno-fast-math.  sqrt is the correctly rounded IEEE operation.
   exp, atan and acos are NOT taken from the library: they are enclosed here by series with a remainder bound. */
#ifndef IVL_H
#define IVL_H
#include <math.h>
#include <fenv.h>
#include <stdio.h>
#include <stdlib.h>
typedef struct { double lo, hi; } iv;
static inline double up_add(double a,double b){ volatile double t=a+b; return t; }
static inline double dn_add(double a,double b){ volatile double t=(-a)+(-b); return -t; }
static inline double up_mul(double a,double b){ volatile double t=a*b; return t; }
static inline double dn_mul(double a,double b){ volatile double t=(-a)*b; return -t; }
static inline double up_div(double a,double b){ volatile double t=a/b; return t; }
static inline double dn_div(double a,double b){ volatile double t=(-a)/b; return -t; }
static inline double up_sqrt(double a){ volatile double t=sqrt(a); return t; }
static inline double dn_sqrt(double a){ volatile double t=sqrt(a); if(t<=0) return 0; return nextafter(t,0.0); }   /* t >= sqrt(a) and no double lies between */
static inline iv iv_pt(double x){ iv r={x,x}; return r; }
static inline iv iv_mk(double l,double h){ iv r={l,h}; return r; }
static inline iv iv_add(iv a,iv b){ iv r={dn_add(a.lo,b.lo),up_add(a.hi,b.hi)}; return r; }
static inline iv iv_neg(iv a){ iv r={-a.hi,-a.lo}; return r; }
static inline iv iv_sub(iv a,iv b){ return iv_add(a,iv_neg(b)); }
static inline double min4(double a,double b,double c,double d){ double m=a; if(b<m)m=b; if(c<m)m=c; if(d<m)m=d; return m; }
static inline double max4(double a,double b,double c,double d){ double m=a; if(b>m)m=b; if(c>m)m=c; if(d>m)m=d; return m; }
static inline iv iv_mul(iv a,iv b){ iv r;
    if(a.lo>=0 && b.lo>=0){ r.lo=dn_mul(a.lo,b.lo); r.hi=up_mul(a.hi,b.hi); return r; }
    r.lo=min4(dn_mul(a.lo,b.lo),dn_mul(a.lo,b.hi),dn_mul(a.hi,b.lo),dn_mul(a.hi,b.hi));
    r.hi=max4(up_mul(a.lo,b.lo),up_mul(a.lo,b.hi),up_mul(a.hi,b.lo),up_mul(a.hi,b.hi)); return r; }
static inline iv iv_sqr(iv a){ iv r; if(a.lo>=0){ r.lo=dn_mul(a.lo,a.lo); r.hi=up_mul(a.hi,a.hi); } else if(a.hi<=0){ r.lo=dn_mul(a.hi,a.hi); r.hi=up_mul(a.lo,a.lo); }
    else { r.lo=0; double x=up_mul(a.lo,a.lo), y=up_mul(a.hi,a.hi); r.hi= x>y? x:y; } return r; }
static inline iv iv_div(iv a,iv b){ if(!(b.lo>0)){ fprintf(stderr,"iv_div: divisor not positive\n"); exit(3); } iv r;
    r.lo= a.lo>=0? dn_div(a.lo,b.hi) : dn_div(a.lo,b.lo); r.hi= a.hi>=0? up_div(a.hi,b.lo) : up_div(a.hi,b.hi); return r; }
static inline iv iv_sqrt(iv a){ iv r={ a.lo>0? dn_sqrt(a.lo):0, a.hi>0? up_sqrt(a.hi):0 }; return r; }           /* of the part >= 0 */
static inline iv iv_int(long n){ iv r={(double)n,(double)n}; if((long)r.lo!=n){ fprintf(stderr,"iv_int: not exact\n"); exit(3); } return r; }
static inline iv iv_rat(long p,long q){ return iv_div(iv_int(p),iv_int(q)); }                                       /* p/q, q > 0 */
static inline iv iv_scale(iv a,double c){ return iv_mul(a,iv_pt(c)); }
static inline iv iv_hull(iv a,iv b){ iv r={ a.lo<b.lo? a.lo:b.lo, a.hi>b.hi? a.hi:b.hi }; return r; }
static inline iv iv_clamp(iv a,double l,double h){ iv r=a; if(r.lo<l) r.lo=l; if(r.hi<l) r.hi=l; if(r.hi>h) r.hi=h; if(r.lo>h) r.lo=h; return r; }
/* pi: 0x1.921fb54442d18p+1 < pi < 0x1.921fb54442d19p+1  (pi = 3.14159265358979323846...; the two doubles are 3.141592653589793116 and 3.141592653589793560) */
static const iv IV_PI={0x1.921fb54442d18p+1,0x1.921fb54442d19p+1};
static int iv_check(void){ volatile double one=1.0, tiny=1e-30; volatile double s=one+tiny; volatile double d=-((-one)+(-tiny)); return (s>1.0) && (d==1.0) && fegetround()==FE_UPWARD; }
/* exp of a point: halve the argument until |y| <= 1/8, Taylor polynomial of degree 14 with the remainder |y|^15/15! * e^(1/8) < 3e-26, then square. */
static iv iv_exp_pt(double x){ if(x>700 || x<-700){ if(x<0) return iv_mk(0,1e-300); fprintf(stderr,"iv_exp: too large\n"); exit(3); }
    int k=0; double y=x; while(fabs(y)>0.125){ y*=0.5; k++; }                     /* exact: powers of two, no underflow here */
    iv Y=iv_pt(y), s=iv_pt(1.0);
    for(int n=14;n>=1;n--){ s=iv_add(iv_pt(1.0),iv_div(iv_mul(Y,s),iv_int(n))); }   /* Horner: 1 + y/1 (1 + y/2 (1 + ... (1 + y/14))) */
    s.lo=dn_add(s.lo,-3e-26); s.hi=up_add(s.hi,3e-26);
    for(int i=0;i<k;i++) s=iv_sqr(s);
    if(s.lo<0) s.lo=0; return s; }
static inline iv iv_exp(iv a){ iv l=iv_exp_pt(a.lo), h=iv_exp_pt(a.hi); return iv_mk(l.lo,h.hi); }
/* atan on [0, 1.01]: four times atan(t) = 2 atan(t/(1+sqrt(1+t^2))), then t <= tan(pi/60) < 0.053 and
   P(t) <= atan(t) <= P(t) + t^21/21,  P(t) = t - t^3/3 + ... - t^19/19  (alternating series with decreasing terms). */
static iv iv_atan01(iv t){ if(t.lo<0 || t.hi>1.01){ fprintf(stderr,"iv_atan01: out of range\n"); exit(3); }
    for(int i=0;i<4;i++){ iv q=iv_sqrt(iv_add(iv_pt(1.0),iv_sqr(t))); t=iv_div(t,iv_add(iv_pt(1.0),q)); }
    iv t2=iv_sqr(t), s=iv_rat(-1,19);                                               /* P/t as a polynomial in t^2, Horner */
    for(int n=17;n>=1;n-=2){ iv c=iv_rat(1,n); if(((n-1)/2)%2) c=iv_neg(c); s=iv_add(c,iv_mul(t2,s)); }
    iv P=iv_mul(t,s); double rem=t.hi; for(int i=0;i<20;i++) rem=up_mul(rem,t.hi); rem=up_div(rem,21.0);
    P.hi=up_add(P.hi,rem); return iv_mk(dn_mul(P.lo,16.0),up_mul(P.hi,16.0)); }
/* acos of a point in [-1,1]: for x >= 0  acos x = 2 atan sqrt((1-x)/(1+x));  for x < 0  acos x = pi - acos(-x) */
static iv iv_acos_pt(double x){ if(x>1) x=1; if(x<-1) x=-1; int neg= x<0; if(neg) x=-x;
    iv X=iv_pt(x), t=iv_sqrt(iv_div(iv_sub(iv_pt(1.0),X),iv_add(iv_pt(1.0),X))); iv a=iv_atan01(t); a=iv_mk(dn_mul(a.lo,2.0),up_mul(a.hi,2.0));
    if(a.lo<0) a.lo=0; if(neg) a=iv_sub(IV_PI,a); return a; }
static inline iv iv_acos(iv a){ a=iv_clamp(a,-1.0,1.0); iv l=iv_acos_pt(a.hi), h=iv_acos_pt(a.lo); return iv_mk(l.lo,h.hi); }   /* acos decreases */
#endif
