#pragma once
/* area4.h: areas for the triple charge with cuts, on top of ../cert1/geo.h (intervals, rounding mode downward).
   A disc is a DiscI: centre = two doubles, radius = an interval. Every result holds for all radii inside the intervals.
   If a centre is only known within eps, the caller moves the radius by eps in the safe direction first
   (down for a disc that is subtracted from below or united from below, up otherwise).
     union_up(d, n)        upper bound of |B1 u .. u Bn|, n <= 7
     union_lo(d, n)        lower bound of the same
     diff_lo(b4, d, n)     lower bound of |B4 minus (B1 u .. u Bn)|, n <= 6
     diff_up(b4, d, n)     upper bound of the same
   All four use monotonicity: the union grows with every radius; the difference grows with the radius of B4 and falls with the
   radii of the others. So each bound is ONE evaluation at end points of the radius intervals (point radii, tight enclosures):
     union_up at all upper radii, union_lo at all lower radii,
     diff_lo at (lower radius of B4, upper radii of the others), diff_up at (upper radius of B4, lower radii of the others),
   and the difference at point radii is |B4 u B1 u .. u Bn| - |B1 u .. u Bn| (lower end minus upper end, or the reverse).
   Discs with radius <= 0 are empty. Discs that surely do not meet B4 are left out of the difference (this changes nothing). */
#include "geo.h"
/* UA4: enclosure of the area of a union of n <= 8 discs for all radii in their intervals; never stops the program.
   1. the routine union_area_iv as it is; 2. if a comparison is undecided: upper end from radii moved up, lower end from radii
   moved down, by del*(i+1) for disc i (different steps separate discs that nearly coincide), del = 1e-11 * 4^t, t = 0..13;
   3. if that fails too: the largest single disc from below, the sum of the discs from above. */
static __thread long ua4_retry=0, ua4_crude=0;
static I UA4(const DiscI* d,int n){ int ok; iv_fail=0; I A=union_area_iv(d,n,&ok); if(ok && !iv_fail && A.lo==A.lo && A.hi==A.hi && A.hi<1e300 && A.lo>-1e300){ if(A.lo<0) A.lo=0; return A; }
    ua4_retry++; double del=1e-11;
    for(int t=0;t<14;t++,del=up_mul(del,4.0)){ DiscI u[8],l[8]; int nl=0;
        for(int i=0;i<n;i++){ double st=up_mul(del,(double)(i+1)); u[i]=d[i]; u[i].r.hi=up_add(d[i].r.hi,st); u[i].r.lo=u[i].r.hi;      /* one radius above every admissible one */
            double lo=d[i].r.lo-st; lo=nextafter(lo,-INFINITY); if(lo>0){ l[nl]=d[i]; l[nl].r.lo=lo; l[nl].r.hi=lo; nl++; } }       /* one radius below every admissible one */
        int ok1,ok2=1; iv_fail=0; I Au=union_area_iv(u,n,&ok1); int f1=iv_fail; iv_fail=0; I Al=ip(0.0); if(nl>0) Al=union_area_iv(l,nl,&ok2); int f2=iv_fail; iv_fail=0;
        if(ok1&&ok2&&!f1&&!f2&&Au.hi==Au.hi&&Al.lo==Al.lo&&Au.hi<1e300&&Al.lo>-1e300){ I r={Al.lo,Au.hi}; if(r.lo<0) r.lo=0; return r; } }
    ua4_crude++; I r={0,0}; for(int i=0;i<n;i++){ I a=imul(IPI,isqr(d[i].r)); if(d[i].r.lo>0 && a.lo>r.lo) r.lo=a.lo; r.hi=up_add(r.hi,a.hi); } return r; }
static inline int a4_disjoint(double x1,double y1,double r1,double x2,double y2,double r2){ double rs=up_add(r1,r2); I dx=isub(ip(x1),ip(x2)), dy=isub(ip(y1),ip(y2)); return iadd(isqr(dx),isqr(dy)).lo>=up_mul(rs,rs); }
/* the discs at one end of their radius intervals (up = 1: upper ends), empty ones dropped */
static int a4_pack(const DiscI* d,int n,DiscI* e,int up){ int m=0; for(int i=0;i<n;i++){ double r= up? d[i].r.hi: d[i].r.lo; if(!(r>0)) continue; e[m]=d[i]; e[m].r.lo=e[m].r.hi=r; m++; } return m; }
static double union_up(const DiscI* d,int n){ DiscI e[8]; int m=a4_pack(d,n,e,1); if(m==0) return 0; return UA4(e,m).hi; }
static double union_lo(const DiscI* d,int n){ DiscI e[8]; int m=a4_pack(d,n,e,0); if(m==0) return 0; return UA4(e,m).lo; }
/* enclosure of |B(b4 centre, r4) minus the union of the discs d at the chosen ends| for point radii */
static I a4_diff_pt(const DiscI* b4,double r4,const DiscI* d,int n,int up){ I z={0,0}; if(!(r4>0)) return z;
    DiscI b=*b4; b.r.lo=b.r.hi=r4; I a4=imul(IPI,isqr(b.r)); DiscI e[8]; int m0=a4_pack(d,n,e,up), m=0;
    for(int i=0;i<m0;i++) if(!a4_disjoint(b.x,b.y,r4,e[i].x,e[i].y,e[i].r.hi)) e[m++]=e[i];
    if(m==0) return a4;
    I U=UA4(e,m); e[m]=b; I V=UA4(e,m+1); double lo=V.lo-U.hi, hi=up_add(V.hi,-U.lo);
    z.lo= lo>0? lo: 0; z.hi= hi<a4.hi? hi: a4.hi; if(z.hi<z.lo) z.hi=z.lo; return z; }
static double diff_lo(const DiscI* b4,const DiscI* d,int n){ return a4_diff_pt(b4,b4->r.lo,d,n,1).lo; }
static double diff_up(const DiscI* b4,const DiscI* d,int n){ return a4_diff_pt(b4,b4->r.hi,d,n,0).hi; }
