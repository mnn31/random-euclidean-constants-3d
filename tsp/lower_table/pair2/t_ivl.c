#include "ivl.h"
#include <quadmath.h>
int main(void){ fesetround(FE_UPWARD); if(!iv_check()){ printf("rounding mode not upward\n"); return 1; }
    unsigned long long x=88172645463325252ULL; long bad=0, n=0; double wexp=0, wat=0, wac=0, wsq=0;
    for(long t=0;t<2000000;t++){ x^=x<<13; x^=x>>7; x^=x<<17; double u=(x>>11)*(1.0/9007199254740992.0);
        double a=-60.0*u+5.0*(t%7==0); iv e=iv_exp_pt(a); __float128 te=expq((__float128)a); if(!((__float128)e.lo<=te && te<=(__float128)e.hi)) bad++; double w=(e.hi-e.lo)/e.hi; if(w>wexp) wexp=w;
        double c=2*u-1; if(t%1000==0) c= (t%2000==0)? 1.0 : -1.0; if(t%1000==1) c=1-1e-15*u; if(t%1000==2) c=-1+1e-15*u; if(t%1000==3) c=1e-17*u;
        iv ac=iv_acos_pt(c); __float128 tc=acosq((__float128)c); if(!((__float128)ac.lo<=tc && tc<=(__float128)ac.hi)) bad++; w=ac.hi-ac.lo; if(w>wac) wac=w;
        iv at=iv_atan01(iv_pt(u)); __float128 ta=atanq((__float128)u); if(!((__float128)at.lo<=ta && ta<=(__float128)at.hi)) bad++; w=at.hi-at.lo; if(w>wat) wat=w;
        iv sq=iv_sqrt(iv_pt(u*100)); __float128 ts=sqrtq((__float128)(u*100)); if(!((__float128)sq.lo<=ts && ts<=(__float128)sq.hi)) bad++; w=sq.hi-sq.lo; if(w>wsq) wsq=w;
        iv p=iv_mul(iv_mk(-u,u*0.5),iv_mk(c,c+u)); __float128 lo=1e300,hi=-1e300; double A[2]={-u,u*0.5},Bv[2]={c,c+u}; for(int i=0;i<2;i++)for(int j=0;j<2;j++){ __float128 v=(__float128)A[i]*Bv[j]; if(v<lo)lo=v; if(v>hi)hi=v; }
        if(!((__float128)p.lo<=lo && hi<=(__float128)p.hi)) bad++;
        iv d=iv_div(iv_mk(-u,u*0.5),iv_mk(0.1+u,0.2+2*u)); __float128 dl=(__float128)(-u)/(0.1+u), dh=(__float128)(u*0.5)/(0.1+u); if(!((__float128)d.lo<=dl && dh<=(__float128)d.hi)) bad++;
        iv sm=iv_add(iv_pt(u),iv_pt(c*1e-17)); __float128 ss=(__float128)u+(__float128)(c*1e-17); if(!((__float128)sm.lo<=ss && ss<=(__float128)sm.hi)) bad++;
        n+=7; }
    __float128 pi=4*atanq(1); if(!((__float128)IV_PI.lo<pi && pi<(__float128)IV_PI.hi)) bad++;
    printf("tests %ld, not enclosed %ld; largest width: exp (relative) %.2e, acos %.2e, atan %.2e, sqrt %.2e\n",n,bad,wexp,wac,wat,wsq); return bad!=0; }
