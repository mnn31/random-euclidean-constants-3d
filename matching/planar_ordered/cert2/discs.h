/* discs.h: enclosures of the areas of intersections and unions of up to four discs in the plane.
   Rounding mode FE_DOWNWARD (iv.h, call iv_init() in every thread). Every result is an interval that holds for
   the discs given by doubles (centre x, y and radius r are taken as exact numbers).

   Method (no case list of shapes, no decision that could fail):
   1. Two discs: the closed formula with clamps,
          L(d, r1, r2) = r1^2 acos(c1) + r2^2 acos(c2) - (1/2) sqrt(max(0, (r1+r2-d)(d+r1-r2)(d-r1+r2)(d+r1+r2))),
          c1 = clamp((d^2 + r1^2 - r2^2)/(2 d r1)), c2 likewise, clamp to [-1, 1].
      With the clamps the formula is right for every d > 0 (disjoint: 0; one inside the other: the small disc).
   2. Three or four discs D_1..D_n, all different: the intersection K is convex and its boundary is made of the
      parts of the circles C_i that lie in all the other discs. By Green's formula, with the origin at any point,
          |K| = sum_i  integral over {theta : c_i + r_i e(theta) in D_j for all j != i} of g_i(theta) d theta,
          g_i(theta) = (1/2) (r_i^2 + r_i (cx_i cos theta + cy_i sin theta)),      e(theta) = (cos theta, sin theta).
      (If K has no inner point the sets of angles have measure 0, see README.md.) The part of C_i in D_j is the arc
      about the direction theta_ij of c_j - c_i with half width phi_ij = acos(clamp((d^2 + r_i^2 - r_j^2)/(2 d r_i))):
      empty for phi = 0, the whole circle for phi = pi. An arc is kept as an interval [l, u] = [theta - phi, theta + phi]
      of the real line, of length at most 2 pi. The intersection of two or three arcs on the circle is the union
      of the intervals  [l_1, u_1] n ([l_2, u_2] + 2 pi m) n ([l_3, u_3] + 2 pi n),  m, n in {-1, 0, 1}  (these
      pieces are disjoint but for end points, and no other shift meets [l_1, u_1] in more than a point since the
      directions lie in (-pi, pi]). The integral of g over [L, U], L = max of lower ends, U = min of upper ends, is
          G(U) - G(L) if U > L, else 0,       G(t) = (1/2) (r^2 t + r cx sin t - r cy cos t).
      With intervals for L and U: if the sign of U - L is not decided, the hull of 0 and of G(U) - G(L) is taken
      (the function is continuous). So a near tangency or three circles through one point cost width, never an error.
   3. Clamps: 0 <= |intersection| <= the upper end of every intersection of fewer of the discs, and
      |K_m| >= |K_X| + |K_Y| - |K_(X n Y)| for sets X, Y of discs with X u Y = m that share a disc.
      Two discs near a tangency: the lens changes with d at the rate of the common chord (at most 2 min(r)).
   4. Union: inclusion and exclusion over the up to 15 intersections; then max of the discs <= union <= sum.
   Discs with r <= 0 are empty. Discs that are equal are used once.
   iv_fail is set if something cannot be enclosed (two different centres closer than about 1e-150). */
#ifndef DISCS_H
#define DISCS_H
#include "iv.h"
typedef struct { double x, y, r; } Disc;

static inline I imax2(I a,I b){ I r={ a.lo>b.lo? a.lo:b.lo, a.hi>b.hi? a.hi:b.hi }; return r; }
static inline I imin2(I a,I b){ I r={ a.lo<b.lo? a.lo:b.lo, a.hi<b.hi? a.hi:b.hi }; return r; }
static inline I ihalfpi(void){ return iscale(IPI,0.5); }
static inline I itwopi(void){ return iscale(IPI,2.0); }

/* cos and sin of an interval with a^2 < 12: alternating series, 24 terms, the next term bounds the rest */
static void dcossin_small(I a,I* c,I* s){ I a2=isqr(a); I tc=ip(1.0), ts=a; I sc=tc, ss=ts;
    for(int k=1;k<=24;k++){ tc=idiv(imul(tc,a2),ip((double)(2*k-1)*(2*k))); ts=idiv(imul(ts,a2),ip((double)(2*k)*(2*k+1)));
        if(k&1){ sc=isub(sc,tc); ss=isub(ss,ts); } else { sc=iadd(sc,tc); ss=iadd(ss,ts); } }
    I tc2=idiv(imul(tc,a2),ip(49.0*50)), ts2=idiv(imul(ts,a2),ip(50.0*51));
    double ec=fmax(fabs(tc2.lo),fabs(tc2.hi)), es=fmax(fabs(ts2.lo),fabs(ts2.hi));
    sc.lo=dn_add(sc.lo,-ec); sc.hi=up_add(sc.hi,ec); ss.lo=dn_add(ss.lo,-es); ss.hi=up_add(ss.hi,es);
    if(sc.lo<-1) sc.lo=-1; if(sc.hi>1) sc.hi=1; if(ss.lo<-1) ss.lo=-1; if(ss.hi>1) ss.hi=1; *c=sc; *s=ss; }
/* cos and sin of an interval a: a whole multiple of 2 pi is taken off first (any whole number is allowed there) */
static void dcossin(I a,I* c,I* s){
    double k=floor((0.5*(a.lo+a.hi))/6.283185307179586+0.5);                 /* only a guess */
    I b=a; if(k>0) b=isub(a,iscale(itwopi(),k)); else if(k<0) b=iadd(a,iscale(itwopi(),-k));
    if(!(b.lo>-3.4 && b.hi<3.4)){ iv_fail=1; c->lo=-1; c->hi=1; s->lo=-1; s->hi=1; return; }
    dcossin_small(b,c,s); }
/* the angle of the vector (x, y) in (-pi, pi]; the vector is not 0 and does not straddle the negative x axis */
static I datan2(I y,I x){
    double ay=fmax(fabs(y.lo),fabs(y.hi)), ax=fmax(fabs(x.lo),fabs(x.hi));
    if(y.lo>0 && (ay>=ax || !(x.lo>0 || x.hi<0))) return isub(ihalfpi(),iatan(idiv(x,y)));
    if(y.hi<0 && (ay>=ax || !(x.lo>0 || x.hi<0))) return isub(ineg(ihalfpi()),iatan(idiv(x,y)));
    if(x.lo>0) return iatan(idiv(y,x));
    if(x.hi<0){ I t=iatan(idiv(y,x)); if(y.lo>=0) return iadd(t,IPI); if(y.hi<0) return isub(t,IPI); }
    iv_fail=1; I r={-4,4}; return r; }
/* acos of a number, clamped to [-1, 1]; sqrt((1 - z)(1 + z)) keeps the accuracy near 1 and -1 */
static I dacos_pt(double z){ if(z>=1) return ip(0.0); if(z<=-1) return IPI;
    I Z=ip(z); I s=isqrt(imul(isub(ip(1.0),Z),iadd(ip(1.0),Z))); if(s.lo<0) s.lo=0;
    I r=datan2(s,Z); if(r.lo<0) r.lo=0; if(r.hi>IPI.hi) r.hi=IPI.hi; return r; }
static inline I dacos(I z){ I a=dacos_pt(z.hi), b=dacos_pt(z.lo); I r={a.lo,b.hi}; return r; }
static inline I disc_area(double r){ if(!(r>0)) return ip(0.0); return imul(IPI,isqr(ip(r))); }

/* the distance of two centres that differ */
static I ddist2(const Disc* a,const Disc* b,I* dx,I* dy){ *dx=isub(ip(b->x),ip(a->x)); *dy=isub(ip(b->y),ip(a->y)); return iadd(isqr(*dx),isqr(*dy)); }
/* two discs: closed formula with clamps */
static I lens2(const Disc* a,const Disc* b){
    if(!(a->r>0) || !(b->r>0)) return ip(0.0);
    double rm= a->r<b->r? a->r:b->r; I small=disc_area(rm);
    if(a->x==b->x && a->y==b->y) return small;
    I dx,dy; I d2=ddist2(a,b,&dx,&dy), d=isqrt(d2); I r1=ip(a->r), r2=ip(b->r);
    if(!(d.lo>0)){ iv_fail=1; I r={0,small.hi}; return r; }
    I s=iadd(r1,r2); if(d.lo>=s.hi) return ip(0.0);
    I q1=isub(isqr(r1),isqr(r2));
    I c1=idiv(iadd(d2,q1),iscale(imul(d,r1),2.0)), c2=idiv(isub(d2,q1),iscale(imul(d,r2),2.0));
    I f=imul(imul(isub(s,d),iadd(d,isub(r1,r2))),imul(isub(d,isub(r1,r2)),iadd(d,s)));
    if(f.lo<0) f.lo=0; if(f.hi<0) f.hi=0;
    I A=isub(iadd(imul(isqr(r1),dacos(c1)),imul(isqr(r2),dacos(c2))),iscale(isqrt(f),0.5));
    if(A.lo<0) A.lo=0; if(A.hi>small.hi) A.hi=small.hi;
    /* near a tangency the formula is wide; d/dd of the lens is minus the common chord, which is at most 2 rm:
       lens <= 2 rm (r1 + r2 - d)_+   and   lens >= pi rm^2 - 2 rm (d - |r1 - r2|)_+ */
    { double t=isub(s,d).hi; if(t<0) t=0; double ub=up_mul(up_mul(2.0,rm),t); if(ub<A.hi) A.hi=ub;
      I df= a->r>b->r? isub(r1,r2):isub(r2,r1); double e=isub(d,df).hi; if(e<0) e=0; double lb=dn_add(small.lo,-up_mul(up_mul(2.0,rm),e)); if(lb>A.lo) A.lo=lb; }
    if(A.hi<A.lo){ if(A.lo-A.hi>1e-9*(1+A.lo)) iv_fail=1; A.hi=A.lo; } return A; }

typedef struct { int st; I l, u; } Arc;                 /* st = 0: surely empty; st = 1: the interval [l, u] */
/* the part of the circle of di that lies in the disc dj (the two discs are not equal) */
static Arc arc_of(const Disc* di,const Disc* dj){ Arc a; a.st=0; a.l=ip(0.0); a.u=ip(0.0);
    if(di->x==dj->x && di->y==dj->y){ if(dj->r>di->r){ a.st=1; a.l=ineg(IPI); a.u=IPI; } return a; }
    I dx,dy; I d2=ddist2(di,dj,&dx,&dy), d=isqrt(d2); I ri=ip(di->r), rj=ip(dj->r);
    if(!(d.lo>0)){ iv_fail=1; a.st=1; a.l=ineg(IPI); a.u=IPI; return a; }
    I c=idiv(iadd(d2,isub(isqr(ri),isqr(rj))),iscale(imul(d,ri),2.0));
    if(c.lo>=1) return a;
    I phi=dacos(c), th=datan2(dy,dx);
    a.st=1; a.l=isub(th,phi); a.u=iadd(th,phi); return a; }
/* integral of g = (1/2)(r^2 + r (cx cos t + cy sin t)) over [L, U] if U > L, else 0 */
static I gint(double r,I cx,I cy,I L,I U){ I W=isub(U,L); if(W.hi<=0) return ip(0.0);
    I cL,sL,cU,sU; dcossin(L,&cL,&sL); dcossin(U,&cU,&sU); I R=ip(r);
    I v=imul(isqr(R),W); v=iadd(v,imul(imul(R,cx),isub(sU,sL))); v=isub(v,imul(imul(R,cy),isub(cU,cL))); v=iscale(v,0.5);
    if(W.lo<0) v=ihull(v,ip(0.0));
    return v; }
/* integral of g over the intersection of n = 1, 2 or 3 arcs of one circle */
static I arcint(double r,I cx,I cy,const Arc* A,int n){
    if(n==1) return gint(r,cx,cy,A[0].l,A[0].u);
    I tp=itwopi(), sum=ip(0.0); I sh[3]; sh[0]=ineg(tp); sh[1]=ip(0.0); sh[2]=tp;
    for(int m=0;m<3;m++){ I L=imax2(A[0].l,iadd(A[1].l,sh[m])), U=imin2(A[0].u,iadd(A[1].u,sh[m]));
        if(n==2){ sum=iadd(sum,gint(r,cx,cy,L,U)); continue; }
        if(isub(U,L).hi<=0) continue;
        for(int q=0;q<3;q++){ I L2=imax2(L,iadd(A[2].l,sh[q])), U2=imin2(U,iadd(A[2].u,sh[q])); sum=iadd(sum,gint(r,cx,cy,L2,U2)); } }
    return sum; }
/* intersection of the n = 2, 3 or 4 discs D[idx[0..n-1]] (all with r > 0, no two equal) by Green's formula; origin at the first centre */
static I inter_green(const Disc* D,const int* idx,int n){ I tot=ip(0.0);
    for(int a=0;a<n;a++){ const Disc* di=&D[idx[a]]; Arc A[3]; int na=0, empty=0;
        for(int b=0;b<n && !empty;b++){ if(b==a) continue; A[na]=arc_of(di,&D[idx[b]]); if(!A[na].st) empty=1; na++; }
        if(empty) continue;
        I cx=isub(ip(di->x),ip(D[idx[0]].x)), cy=isub(ip(di->y),ip(D[idx[0]].y));
        tot=iadd(tot,arcint(di->r,cx,cy,A,na)); }
    return tot; }

/* All intersections of the discs D[0..n-1], n <= 4: out[mask] for every mask of 1..n discs.
   Returns the mask of the discs that are used (r > 0, not equal to an earlier one). */
static unsigned inter_all(const Disc* D,int n,I* out){ unsigned use=0;
    for(int i=0;i<n;i++){ if(!(D[i].r>0)) continue; int dup=0;
        for(int j=0;j<i;j++) if((use>>j&1) && D[j].x==D[i].x && D[j].y==D[i].y && D[j].r==D[i].r) dup=1;
        if(!dup) use|=1u<<i; }
    for(unsigned m=1;m<(1u<<n);m++){ out[m]=ip(0.0);
        int idx[4], k=0, bad=0; for(int i=0;i<n;i++) if(m>>i&1){ if(!(D[i].r>0)) bad=1; if(use>>i&1) idx[k++]=i; }
        if(bad) continue;                                               /* an empty disc: 0 */
        /* discs that are equal to an earlier one drop out of the intersection: the value is the one of the mask of the kept discs */
        unsigned mk=0; for(int q=0;q<k;q++) mk|=1u<<idx[q];
        for(int i=0;i<n;i++) if((m>>i&1) && !(use>>i&1)){ for(int j=0;j<i;j++) if((use>>j&1) && D[j].x==D[i].x && D[j].y==D[i].y && D[j].r==D[i].r){ mk|=1u<<j; break; } }
        if(mk!=m){ out[m]=out[mk]; continue; }                          /* mk < m: a bit is dropped or moved down, so out[mk] is there */
        if(k==1){ out[m]=disc_area(D[idx[0]].r); continue; }
        I v= k==2? lens2(&D[idx[0]],&D[idx[1]]) : inter_green(D,idx,k);
        if(v.lo<0) v.lo=0;
        for(int q=0;q<k;q++){ unsigned sub=m&~(1u<<idx[q]); if(v.hi>out[sub].hi) v.hi=out[sub].hi; }
        /* for X u Y = m with X n Y not empty: K_X u K_Y lies in K_(X n Y), so |K_m| >= |K_X| + |K_Y| - |K_(X n Y)| */
        for(unsigned X=1;X<m;X++) if((X&m)==X) for(unsigned Y=X+1;Y<m;Y++) if((Y&m)==Y && (X|Y)==m && (X&Y)){
            double lb=dn_add(dn_add(out[X].lo,out[Y].lo),-out[X&Y].hi); if(lb>v.lo) v.lo=lb; }
        if(v.hi<v.lo){ if(v.lo-v.hi>1e-9*(1+fabs(v.lo))) iv_fail=1; v.lo=v.hi; }
        out[m]=v; }
    return use; }
/* union of the discs D[0..n-1], n <= 4 */
static I union_area(const Disc* D,int n){ I out[16]; unsigned use=inter_all(D,n,out);
    I s=ip(0.0), sum1=ip(0.0); double big=0;
    for(unsigned m=1;m<(1u<<n);m++){ if((m&use)!=m) continue; int k=__builtin_popcount(m);
        if(k&1) s=iadd(s,out[m]); else s=isub(s,out[m]);
        if(k==1){ sum1=iadd(sum1,out[m]); if(out[m].lo>big) big=out[m].lo; } }
    if(s.lo<big) s.lo=big; if(s.hi>sum1.hi) s.hi=sum1.hi; if(s.hi<s.lo){ iv_fail=1; s.hi=s.lo; }
    return s; }
/* union with radii in intervals: the union grows with every radius */
static I union_area_r(const Disc* D,const double* rlo,const double* rhi,int n){ Disc A[4], B[4];
    for(int i=0;i<n;i++){ A[i]=D[i]; A[i].r=rlo[i]; B[i]=D[i]; B[i].r=rhi[i]; }
    I a=union_area(A,n), b=union_area(B,n); I r={a.lo,b.hi}; return r; }

/* ---------------------------------------------------------------------------------------------------------------
   Second way, for up to DMAX discs and much faster: one sweep per circle.
   Union: |U| = sum_i ( pi r_i^2 - integral of g_i over the part of C_i that lies in some other disc ).
   Intersection: |K| = sum_i ( pi r_i^2 - integral of g_i over the part of C_i that lies outside some other disc ).
   (Origin at 0; the centres are doubles.) The part of C_i in D_j is the arc [theta - phi, theta + phi], its
   complement is [theta + phi, theta - phi + 2 pi]. An arc is cut into pieces inside [-pi, pi] (shifts by 2 pi),
   the pieces are sorted by their lower ends and swept: with cur = the largest upper end so far, a piece [l, u]
   adds the integral of g over [max(l, cur), u] if that is an interval. The sine and cosine of an end point are
   algebraic (the end is a point where two circles meet): cos(theta +- phi) = ex c -+ ey sqrt(1 - c^2), and so on;
   only the angles themselves need an arc tangent.
   The order of the sweep is the order of the lower ends of the INTERVALS of the lower ends. If the true order is
   another one, the pieces that the sweep adds are still disjoint and inside the union, and what it misses lies
   in the intervals [l.lo, l.hi] of the lower ends (see README.md); so  (sum of their widths) * max |g|  is added
   to both sides. Undecided signs and undecided maxima take hulls. */
#define DMAX 6
typedef struct { I a, sn, cs; } AEnd;                      /* an end: angle with its sine and cosine */
typedef struct { AEnd l, u; } APiece;
/* atan for a thin interval: one series at the lower end, then the width (the slope of atan is at most 1) */
static I fatan_pt(double p){ if(p<0) return ineg(fatan_pt(-p));
    I y=ip(p), one=ip(1.0);
    for(int k=0;k<3;k++) y=idiv(y,iadd(one,isqrt(iadd(one,isqr(y)))));            /* atan(p) = 8 atan(y), y <= tan(pi/16) < 0.2 */
    I y2=isqr(y), term=y, s=ip(0.0); int N=11;
    for(int k=0;k<=N;k++){ I t=idiv(term,ip(2.0*k+1)); s= (k&1)? isub(s,t):iadd(s,t); term=imul(term,y2); }
    double R=up_div(term.hi,2.0*N+3); s.lo=s.lo-R; s.hi=up_add(s.hi,R);            /* alternating, decreasing: rest <= next term */
    return iscale(s,8.0); }
static inline I fatan(I q){ I a=fatan_pt(q.lo); a.hi=up_add(a.hi,up_add(q.hi,-q.lo)); return a; }
static I fatan2(I y,I x){
    double ay=fmax(fabs(y.lo),fabs(y.hi)), ax=fmax(fabs(x.lo),fabs(x.hi));
    if(y.lo>0 && (ay>=ax || !(x.lo>0 || x.hi<0))) return isub(ihalfpi(),fatan(idiv(x,y)));
    if(y.hi<0 && (ay>=ax || !(x.lo>0 || x.hi<0))) return isub(ineg(ihalfpi()),fatan(idiv(x,y)));
    if(x.lo>0) return fatan(idiv(y,x));
    if(x.hi<0){ I t=fatan(idiv(y,x)); if(y.lo>=0) return iadd(t,IPI); if(y.hi<0) return isub(t,IPI); }
    iv_fail=1; I r={-4,4}; return r; }
static inline AEnd aend_hull(AEnd p,AEnd q){ AEnd r; r.a=ihull(p.a,q.a); r.sn=ihull(p.sn,q.sn); r.cs=ihull(p.cs,q.cs); return r; }
static inline AEnd aend_max(AEnd p,AEnd q){ if(p.a.lo>=q.a.hi) return p; if(q.a.lo>=p.a.hi) return q; AEnd r=aend_hull(p,q); r.a=imax2(p.a,q.a); return r; }
static inline AEnd aend_min(AEnd p,AEnd q){ if(p.a.hi<=q.a.lo) return p; if(q.a.hi<=p.a.lo) return q; AEnd r=aend_hull(p,q); r.a=imin2(p.a,q.a); return r; }
/* The arc of the circle of di cut out by dj. Returns 0: no point of the circle is in dj (surely), 2: the whole circle is
   in dj (surely), 1: the arc [lo, up] = [theta - phi, theta + phi] with the records of its two ends. */
static int arc_ends(const Disc* di,const Disc* dj,AEnd* lo,AEnd* up){
    if(di->x==dj->x && di->y==dj->y) return dj->r>di->r? 2:0;
    I dx=isub(ip(dj->x),ip(di->x)), dy=isub(ip(dj->y),ip(di->y)); I d2=iadd(isqr(dx),isqr(dy)), d=isqrt(d2);
    if(!(d.lo>0)){ iv_fail=1; return 0; }
    I ri=ip(di->r), rj=ip(dj->r);
    I c=idiv(iadd(d2,isub(isqr(ri),isqr(rj))),iscale(imul(d,ri),2.0));
    if(c.lo>=1) return 0; if(c.hi<=-1) return 2;
    if(c.hi>1) c.hi=1; if(c.lo<-1) c.lo=-1;
    I s=isqrt(imul(isub(ip(1.0),c),iadd(ip(1.0),c))); if(s.lo<0) s.lo=0; if(s.hi>1) s.hi=1;
    I phi=fatan2(s,c); if(phi.lo<0) phi.lo=0; if(phi.hi>IPI.hi) phi.hi=IPI.hi;
    I th=fatan2(dy,dx), ex=idiv(dx,d), ey=idiv(dy,d);
    I a=imul(ex,c), b=imul(ey,s), p=imul(ey,c), q=imul(ex,s);
    lo->a=isub(th,phi); lo->cs=iadd(a,b); lo->sn=isub(p,q);                        /* theta - phi */
    up->a=iadd(th,phi); up->cs=isub(a,b); up->sn=iadd(p,q);                        /* theta + phi */
    return 1; }
/* cut the interval [l, u] of the real line (l >= -pi - small ... any) into its pieces inside [-pi, pi] after shifts by 2 pi m, m = mlo..mhi */
static int cut_pieces(AEnd l,AEnd u,int mlo,int mhi,APiece* out){ int n=0; I tp=itwopi();
    AEnd PL={ineg(IPI),ip(0.0),ip(-1.0)}, PU={IPI,ip(0.0),ip(-1.0)};
    for(int m=mlo;m<=mhi;m++){ AEnd a=l, b=u;
        if(m>0){ I sh=iscale(tp,(double)m); a.a=iadd(a.a,sh); b.a=iadd(b.a,sh); } else if(m<0){ I sh=iscale(tp,(double)(-m)); a.a=isub(a.a,sh); b.a=isub(b.a,sh); }
        if(b.a.hi<=PL.a.lo || a.a.lo>=PU.a.hi) continue;                           /* surely outside [-pi, pi] */
        out[n].l=aend_max(a,PL); out[n].u=aend_min(b,PU);
        if(isub(out[n].u.a,out[n].l.a).hi<=0) continue;
        n++; }
    return n; }
/* integral of g over [L, U] if U > L, else 0;  G(t) = (1/2)(r^2 t + r cx sin t - r cy cos t) */
static inline I gpiece(double r,double cx,double cy,const AEnd* L,const AEnd* U){ I W=isub(U->a,L->a); if(W.hi<=0) return ip(0.0);
    I R=ip(r); I v=imul(isqr(R),W); v=iadd(v,imul(imul(R,ip(cx)),isub(U->sn,L->sn))); v=isub(v,imul(imul(R,ip(cy)),isub(U->cs,L->cs))); v=iscale(v,0.5);
    if(W.lo<0) v=ihull(v,ip(0.0));
    return v; }
/* integral of g over the union of the pieces P[0..n-1] (all inside [-pi, pi]) */
static I sweep(double r,double cx,double cy,APiece* P,int n){
    for(int a=1;a<n;a++){ APiece t=P[a]; int b=a; while(b>0 && P[b-1].l.a.lo>t.l.a.lo){ P[b]=P[b-1]; b--; } P[b]=t; }
    I sum=ip(0.0); double eps=0; AEnd cur; int have=0;
    for(int a=0;a<n;a++){ eps=up_add(eps,up_add(P[a].l.a.hi,-P[a].l.a.lo));
        if(!have){ sum=iadd(sum,gpiece(r,cx,cy,&P[a].l,&P[a].u)); cur=P[a].u; have=1; continue; }
        AEnd L=aend_max(P[a].l,cur); sum=iadd(sum,gpiece(r,cx,cy,&L,&P[a].u)); cur=aend_max(cur,P[a].u); }
    double gm=up_mul(0.5,up_add(up_mul(r,r),up_mul(r,up_add(fabs(cx),fabs(cy))))); double al=up_mul(eps,gm);
    sum.lo=dn_add(sum.lo,-al); sum.hi=up_add(sum.hi,al); return sum; }
/* union (inter = 0) or intersection (inter = 1) of the discs D[0..n-1], n <= DMAX: all r > 0, no two equal */
static I sweep_area(const Disc* D,int n,int inter){ I tot=ip(0.0);
    for(int i=0;i<n;i++){ APiece P[3*DMAX]; int np=0, dead=0;
        for(int j=0;j<n && !dead;j++){ if(j==i) continue; AEnd lo,up; int st=arc_ends(&D[i],&D[j],&lo,&up);
            if(!inter){ if(st==2) dead=1; else if(st==1) np+=cut_pieces(lo,up,-1,1,P+np); }
            else { if(st==0) dead=1; else if(st==1){ AEnd u2=lo; u2.a=iadd(u2.a,itwopi()); np+=cut_pieces(up,u2,-1,0,P+np); } } }
        if(dead) continue;                                              /* the circle carries no part of the boundary */
        I full=disc_area(D[i].r);
        tot=iadd(tot, np? isub(full,sweep(D[i].r,D[i].x,D[i].y,P,np)) : full); }
    return tot; }
/* union of n <= DMAX discs (any: empty discs and equal discs are taken out first), with the plain clamps */
static I union_fast(const Disc* D,int n){ Disc E[DMAX]; int m=0; double big=0, sum=0;
    for(int i=0;i<n;i++){ if(!(D[i].r>0)) continue; int dup=0; for(int j=0;j<m;j++) if(E[j].x==D[i].x && E[j].y==D[i].y && E[j].r==D[i].r) dup=1;
        if(!dup) E[m++]=D[i]; }
    if(m==0) return ip(0.0);
    for(int i=0;i<m;i++){ I a=disc_area(E[i].r); if(a.lo>big) big=a.lo; sum=up_add(sum,a.hi); }
    I u= m==1? disc_area(E[0].r) : sweep_area(E,m,0);
    if(u.lo<big) u.lo=big; if(u.hi>sum) u.hi=sum;
    if(m>1 && u.hi-u.lo>1e-11*(1+u.hi)){ /* wide (a near tangency): bounds from the pairs alone.
        union >= sum of the discs - sum of all lenses;  union <= sum of the discs - the lenses of any tree on the discs */
        I L[DMAX][DMAX]; double lo=0, hi=sum, sl=0; for(int i=0;i<m;i++) lo=dn_add(lo,disc_area(E[i].r).lo);
        for(int i=0;i<m;i++) for(int j=i+1;j<m;j++){ L[i][j]=L[j][i]=lens2(&E[i],&E[j]); sl=up_add(sl,L[i][j].hi); }
        lo=dn_add(lo,-sl);
        int in[DMAX]={1,0,0,0,0,0}; for(int step=1;step<m;step++){ int bj=-1; double bw=-1; for(int i=0;i<m;i++) if(in[i]) for(int j=0;j<m;j++) if(!in[j] && L[i][j].lo>bw){ bw=L[i][j].lo; bj=j; }
            in[bj]=1; hi=up_add(hi,-bw); }
        if(lo>u.lo) u.lo=lo; if(hi<u.hi) u.hi=hi; }
    if(u.hi<u.lo){ if(u.lo-u.hi>1e-9*(1+u.lo)) iv_fail=1; u.hi=u.lo; } return u; }
/* intersection of n <= DMAX discs */
static I inter_fast(const Disc* D,int n){ Disc E[DMAX]; int m=0; double small=INFINITY;
    for(int i=0;i<n;i++){ if(!(D[i].r>0)) return ip(0.0); int dup=0; for(int j=0;j<m;j++) if(E[j].x==D[i].x && E[j].y==D[i].y && E[j].r==D[i].r) dup=1;
        if(!dup) E[m++]=D[i]; }
    if(m==0) return ip(0.0);
    for(int i=0;i<m;i++){ I a=disc_area(E[i].r); if(a.hi<small) small=a.hi; }
    I u= m==1? disc_area(E[0].r) : sweep_area(E,m,1);
    if(u.lo<0) u.lo=0; if(u.hi>small) u.hi=small; if(u.hi<u.lo){ if(u.lo-u.hi>1e-9*(1+u.lo)) iv_fail=1; u.lo=u.hi; } return u; }
#endif
