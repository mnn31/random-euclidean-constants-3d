/* jet.h: a function of NV variables on a cell (a product of intervals), kept as
       c : an enclosure of its value at the centre of the cell,
       g : enclosures of its NV partial derivatives over the whole cell (for a function with kinks: of the
           derivatives of every smooth branch that occurs in the cell),
       r : an enclosure of its values over the whole cell.
   r is the intersection of the plain interval result and of the centred form c + sum_k g_k [-h_k, h_k]
   (mean value theorem; for a Lipschitz function with kinks the theorem of Lebourg, whose gradient set is the
   convex hull of the limits of gradients, hence inside g). h_k = HH[k], the half width of the cell.
   ok = 0: the derivatives are not bounded on the cell (only r may be used).
   Every operation keeps these three meanings. An empty intersection would show a fault and is counted in jet_bug. */
#ifndef JET_H
#define JET_H
#include "discs.h"
#define NV 5
typedef struct { I c, r; I g[NV]; int ok; } J;
static _Thread_local double HH[NV];
static _Thread_local long jet_bug=0;
static inline double imag(I a){ return fmax(fabs(a.lo),fabs(a.hi)); }
static inline int iszero(I a){ return a.lo==0 && a.hi==0; }
static inline double imid(I a){ double m=a.lo+0.5*(a.hi-a.lo); if(!(m>=a.lo && m<=a.hi)) m=a.lo; return m; }
static inline I isect(I a,I b){ I r={fmax(a.lo,b.lo),fmin(a.hi,b.hi)}; if(r.lo>r.hi){ jet_bug++; return a; } return r; }
static inline I jcent(const J* a){ I r=a->c; for(int k=0;k<NV;k++) if(HH[k]>0 && !iszero(a->g[k])){ double t=up_mul(imag(a->g[k]),HH[k]); r.lo=dn_add(r.lo,-t); r.hi=up_add(r.hi,t); } return r; }
static inline void jfin(J* a,I nat){ a->r= a->ok? isect(jcent(a),nat) : nat; }
static inline J jconst(I c){ J a; a.c=c; a.r=c; a.ok=1; for(int k=0;k<NV;k++) a.g[k]=ip(0.0); return a; }
/* the variable k on [lo, hi]; sets HH[k] */
static inline J jvar(int k,double lo,double hi){ I b={lo,hi}; double m=imid(b); J a=jconst(ip(m)); a.r=b; a.g[k]=ip(1.0); HH[k]=fmax(up_add(hi,-m),up_add(m,-lo)); return a; }
static inline J jadd(J a,J b){ J o; o.ok=a.ok&&b.ok; o.c=iadd(a.c,b.c); for(int k=0;k<NV;k++) o.g[k]=iadd(a.g[k],b.g[k]); jfin(&o,iadd(a.r,b.r)); return o; }
static inline J jsub(J a,J b){ J o; o.ok=a.ok&&b.ok; o.c=isub(a.c,b.c); for(int k=0;k<NV;k++) o.g[k]=isub(a.g[k],b.g[k]); jfin(&o,isub(a.r,b.r)); return o; }
static inline J jaddc(J a,I c){ a.c=iadd(a.c,c); a.r=iadd(a.r,c); return a; }
static inline J jmulc(J a,I c){ J o; o.ok=a.ok; o.c=imul(a.c,c); for(int k=0;k<NV;k++) o.g[k]= iszero(a.g[k])? a.g[k] : imul(a.g[k],c); jfin(&o,imul(a.r,c)); return o; }
static inline J jmul(J a,J b){ J o; o.ok=a.ok&&b.ok; o.c=imul(a.c,b.c);
    for(int k=0;k<NV;k++){ I t=ip(0.0); if(!iszero(a.g[k])) t=imul(a.g[k],b.r); if(!iszero(b.g[k])) t=iadd(t,imul(b.g[k],a.r)); o.g[k]=t; }
    jfin(&o,imul(a.r,b.r)); return o; }
static inline J jsqr(J a){ J o; o.ok=a.ok; o.c=isqr(a.c); I t=iscale(a.r,2.0); for(int k=0;k<NV;k++) o.g[k]= iszero(a.g[k])? a.g[k] : imul(a.g[k],t); jfin(&o,isqr(a.r)); return o; }
/* a/b, b without 0 on the cell (else iv_fail) */
static inline J jdiv(J a,J b){ J o; o.ok=a.ok&&b.ok; if(b.r.lo<=0 && b.r.hi>=0){ iv_fail=1; o=jconst(ip(0.0)); o.ok=0; o.r.lo=-INFINITY; o.r.hi=INFINITY; return o; }
    o.c=idiv(a.c,b.c); I q=idiv(a.r,b.r);
    for(int k=0;k<NV;k++){ I t=a.g[k]; if(!iszero(b.g[k])) t=isub(t,imul(q,b.g[k])); o.g[k]= iszero(t)? t : idiv(t,b.r); }
    jfin(&o,q); return o; }
/* sqrt(a), a > 0 on the cell (else iv_fail) */
static inline J jsqrt(J a){ J o; o.ok=a.ok; if(!(a.r.lo>0)){ iv_fail=1; o=jconst(ip(0.0)); o.ok=0; o.r=isqrt(a.r); return o; }
    o.c=isqrt(a.c); I s=isqrt(a.r), t=iscale(s,2.0); for(int k=0;k<NV;k++) o.g[k]= iszero(a.g[k])? a.g[k] : idiv(a.g[k],t); jfin(&o,s); return o; }
static inline I ihullz(I a,I b){ I r={fmin(a.lo,b.lo),fmax(a.hi,b.hi)}; return r; }
static inline J jmin(J a,J b){ if(a.r.hi<=b.r.lo) return a; if(b.r.hi<=a.r.lo) return b;
    if(a.ok&&b.ok){ J d=jsub(a,b); if(d.r.hi<=0) return a; if(d.r.lo>=0) return b; }
    J o; o.ok=a.ok&&b.ok; o.c.lo=fmin(a.c.lo,b.c.lo); o.c.hi=fmin(a.c.hi,b.c.hi); for(int k=0;k<NV;k++) o.g[k]=ihullz(a.g[k],b.g[k]);
    I nat={fmin(a.r.lo,b.r.lo),fmin(a.r.hi,b.r.hi)}; jfin(&o,nat); return o; }
static inline J jmax(J a,J b){ if(a.r.lo>=b.r.hi) return a; if(b.r.lo>=a.r.hi) return b;
    if(a.ok&&b.ok){ J d=jsub(a,b); if(d.r.lo>=0) return a; if(d.r.hi<=0) return b; }
    J o; o.ok=a.ok&&b.ok; o.c.lo=fmax(a.c.lo,b.c.lo); o.c.hi=fmax(a.c.hi,b.c.hi); for(int k=0;k<NV;k++) o.g[k]=ihullz(a.g[k],b.g[k]);
    I nat={fmax(a.r.lo,b.r.lo),fmax(a.r.hi,b.r.hi)}; jfin(&o,nat); return o; }
/* cos and sin of a jet (the slope of both is at most 1 in size) */
static inline void jcossin(J ph,J* cs,J* sn){ I cc,sc; dcossin(ph.c,&cc,&sc); double h=up_add(ph.r.hi,-ph.r.lo);
    I cr={dn_add(cc.lo,-h),up_add(cc.hi,h)}, sr={dn_add(sc.lo,-h),up_add(sc.hi,h)};
    if(cr.lo<-1) cr.lo=-1; if(cr.hi>1) cr.hi=1; if(sr.lo<-1) sr.lo=-1; if(sr.hi>1) sr.hi=1;
    cs->ok=sn->ok=ph.ok; cs->c=cc; sn->c=sc;
    for(int k=0;k<NV;k++){ if(iszero(ph.g[k])){ cs->g[k]=sn->g[k]=ph.g[k]; } else { cs->g[k]=ineg(imul(sr,ph.g[k])); sn->g[k]=imul(cr,ph.g[k]); } }
    jfin(cs,cr); jfin(sn,sr); }
/* the angle of the vector (dot, cross), for dot > 0 on the cell (else iv_fail): atan(cross/dot) */
static inline J jang(J cross,J dot){ J o; o.ok=cross.ok&&dot.ok;
    if(!(dot.r.lo>0)){ iv_fail=1; o=jconst(ip(0.0)); o.ok=0; o.r.lo=-4; o.r.hi=4; return o; }
    o.c=iatan(idiv(cross.c,dot.c)); I den=iadd(isqr(dot.r),isqr(cross.r));
    for(int k=0;k<NV;k++){ I t=ip(0.0); if(!iszero(cross.g[k])) t=imul(dot.r,cross.g[k]); if(!iszero(dot.g[k])) t=isub(t,imul(cross.r,dot.g[k])); o.g[k]= iszero(t)? t : idiv(t,den); }
    jfin(&o,iatan(idiv(cross.r,dot.r))); return o; }
/* acos of the jet cut to [-1, 1] (continuous; no bounded derivative when the cell reaches -1 or 1: then ok = 0) */
static inline J jacosc(J kp){ J o; I kr=kp.r, kc=kp.c; if(kr.lo<-1) kr.lo=-1; if(kr.hi>1) kr.hi=1; if(kr.lo>1) kr.lo=1; if(kr.hi<-1) kr.hi=-1;
    if(kc.lo<-1) kc.lo=-1; if(kc.hi>1) kc.hi=1; if(kc.lo>1) kc.lo=1; if(kc.hi<-1) kc.hi=-1;
    o.c=dacos(kc); I nat=dacos(kr); for(int k=0;k<NV;k++) o.g[k]=ip(0.0);
    if(kp.ok && kp.r.lo>-1 && kp.r.hi<1){ I s=isqrt(imul(isub(ip(1.0),kp.r),iadd(ip(1.0),kp.r)));
        if(s.lo>0){ for(int k=0;k<NV;k++) if(!iszero(kp.g[k])) o.g[k]=ineg(idiv(kp.g[k],s)); o.ok=1; jfin(&o,nat); return o; } }
    o.ok=0; o.r=nat; return o; }
#endif
