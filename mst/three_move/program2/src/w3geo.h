/* w3geo.h: interval geometry for the third move integral (G3) of W3_LEMMA.md.  Written from the lemma only.
   All functions need FE_DOWNWARD in the calling thread (iv_init) and the compiler flags of iv.h.
   Balls have radius 1.  A slab is a set {s0 <= p1 < s1}.  A section of a ball with first coordinate x at height s
   is a disc of radius rad(s, x) = sqrt(1 - (s - x)^2).
   Facts used (each stated where it is used):
     F1  the area of a lens of two discs grows with each radius and falls with the distance of the centres;
     F2  the square root of the area of the sections of a convex body is concave on its support (Brunn, Minkowski);
     F3  the cube root of the volume of the sections of a convex body is concave on its support. */
#pragma once
#include "ugeo.h"
#include "ivexp.h"
static long w3_amb=0;            /* lens calls that could not decide between the cases (bounds then 0 and the full disc) */
#pragma omp threadprivate(w3_amb)

/* lens area of discs with radii a, b >= 0 (doubles) at distance d >= 0 (double): enclosure */
static I w3_lens_point(double a,double b,double d){
    I z={0,0}; if(a<=0||b<=0) return z;
    double mn=fmin(a,b); I full=imul(imul(IPI,ip(mn)),ip(mn));
    double slo=dn_add(a,b), shi=up_add(a,b), e1=dn_add(a,-b), e2=up_add(a,-b), dlo, dhi;      /* a - b in [e1, e2] */
    if(e1>=0){ dlo=e1; dhi=e2; } else if(e2<=0){ dlo=-e2; dhi=-e1; } else { dlo=0; dhi=fmax(-e1,e2); }   /* |a - b| in [dlo, dhi] */
    if(shi<=d) return z;                 /* a + b <= d: no common area */
    if(d<=dlo) return full;              /* d <= |a - b|: the smaller disc lies in the larger */
    /* the disc of radius mn - delta about the centre of the smaller disc lies in both discs when delta >= d - |a - b|: a lower bound in every case */
    double del=up_add(d,-dlo), m2, alt=0; if(del<0) del=0; m2=dn_add(mn,-del); if(m2>0) alt=dn_mul(dn_mul(IPI.lo,m2),m2);
    if(d<1e-8){ I r={alt,full.hi}; return r; }          /* nearly one centre: the formula with d in the denominator is not used */
    if(slo>d && d>dhi){ I L=ilens(ip(a),ip(b),ip(d)); if(L.lo<alt) L.lo=alt; if(L.hi>full.hi) L.hi=full.hi; if(L.hi<L.lo) L.hi=full.hi; return L; }
    /* no decision (d within rounding of a + b or of |a - b|): the disc of radius mn - delta about the centre of the smaller
       disc lies in the larger one when delta >= d - |a - b|; this is a lower bound in every case */
    w3_amb++; I r={alt,full.hi}; return r; }
/* the same for interval radii and distance, by F1 */
static I w3_lens(I ra,I rb,I d){
    I lo=w3_lens_point(ra.lo<0?0:ra.lo, rb.lo<0?0:rb.lo, d.hi<0?0:d.hi), hi=w3_lens_point(ra.hi<0?0:ra.hi, rb.hi<0?0:rb.hi, d.lo<0?0:d.lo);
    I r={lo.lo,hi.hi}; return r; }
static inline I w3_rad(double s,double x){ I t=isub(ip(s),ip(x)); I u=isub(ip(1.0),isqr(t)); I z={0,0}; if(u.hi<=0) return z; if(u.lo<0) u.lo=0; return isqrt(u); }
/* largest radius of the sections of a ball with first coordinate in [x0, x1] at heights in [s0, s1] (upper bound) */
static inline double w3_radmax(double s0,double s1,double x0,double x1){
    if(s1>=x0 && s0<=x1) return 1.0; double g= s1<x0? up_add(x0,-s1) : up_add(s0,-x1);   /* gap >= 0, rounded up would shrink the radius: */
    g= s1<x0? dn_add(x0,-s1) : dn_add(s0,-x1); if(g<0) g=0;                               /* use the gap rounded down */
    double u=up_add(1.0,-dn_mul(g,g)); if(u<=0) return 0; return nextafter(sqrt(u),INFINITY); }
/* cube root, enclosure */
static I w3_cbrt(I a){ I r; if(a.lo<=0) r.lo=0; else { double c=cbrt(a.lo); while(c>0 && up_mul(up_mul(c,c),c)>a.lo) c=nextafter(c,0.0); r.lo=c; }
    if(a.hi<=0) r.hi=0; else { double c=cbrt(a.hi); while(dn_mul(dn_mul(c,c),c)<a.hi) c=nextafter(c,INFINITY); r.hi=c; } return r; }
static inline double w3_cube_lo(double c){ return c<=0?0:dn_mul(dn_mul(c,c),c); }

/* ---- slices ---------------------------------------------------------------------------------------------
   Heights s_j = (j0 + j) / M for j = 0 .. n.  u[j] encloses sqrt(a(s_j)), a = area of the section of one convex body.
   Slice k is [s_k, s_k+1].
   Lower bound of the integral of a over slice k (F2): if u_k > 0 and u_k+1 > 0 the slice lies in the support, sqrt(a)
   is concave there, so it is >= the chord, and the integral of the squared chord is h (u0^2 + u0 u1 + u1^2) / 3. Else 0.
   Upper bound (F2): if s_k-1 and s_k are in the support, then for s in the slice and in the support
   sqrt(a(s)) <= u_k + (u_k - u_k-1) t, t = (s - s_k)/h (a concave function lies below the continued chord), and the
   integral of the square is h (U^2 + U D + D^2/3), D = u_k - u_k-1.  The same from the right with s_k+1, s_k+2.
   Outside the support a = 0 <= any square.  If neither chord is available: h * amax[k], amax an upper bound of a on
   the slice. */
static inline double w3_node(int j,int M){ return (double)j/M; }
static double w3_slice_lo(const I *u,int k,I h){ double u0=u[k].lo,u1=u[k+1].lo; if(!(u0>0&&u1>0)) return 0;
    return dn_div(dn_mul(h.lo,dn_add(dn_add(dn_mul(u0,u0),dn_mul(u0,u1)),dn_mul(u1,u1))),3.0); }
static double w3_slice_up(const I *u,int k,int n2,I h,double amax){   /* u[] is valid for indices -1 .. n2 */
    double best=up_mul(h.hi,amax);
    const I W1={1.0-1e-12,1.0+1e-12};      /* neighbour slices have equal width up to rounding of the nodes j / M */
    if(u[k-1].lo>0 && u[k].lo>0){ I U=u[k], D=imul(isub(u[k],u[k-1]),W1); I e=iadd(iadd(isqr(U),imul(U,D)),idiv(isqr(D),ip(3.0))); double b=up_mul(h.hi,e.hi); if(b<best) best=b; }
    if(k+2<=n2 && u[k+1].lo>0 && u[k+2].lo>0){ I U=u[k+1], D=imul(isub(u[k+1],u[k+2]),W1); I e=iadd(iadd(isqr(U),imul(U,D)),idiv(isqr(D),ip(3.0))); double b=up_mul(h.hi,e.hi); if(b<best) best=b; }
    return best<0?0:best; }

/* WL(xa, xb, d) = volume of B(a) n B(b) n {-1 <= p1 < 0}, first coordinates xa, xb >= 0, distance of the other two
   coordinates in d.  Enclosure.  M slices. */
#define W3_MMAX 256
static I w3_WL(double xa,double xb,I d,int M){
    I uu[W3_MMAX+4], *u=uu+1, r={0,0}; double xm=fmax(xa,xb); if(xm>=1) return r;
    for(int j=-1;j<=M+2;j++){ double s=w3_node(j-M,M); u[j]=isqrt(w3_lens(w3_rad(s,xa),w3_rad(s,xb),d)); }
    for(int k=0;k<M;k++){ double s0=w3_node(k-M,M), s1=w3_node(k+1-M,M); I h=isub(ip(s1),ip(s0));
        if(u[k+1].hi<=0) continue;                       /* F1 with radii growing in s on the left: a(s) <= a(s1) = 0 on this slice */
        r.lo=dn_add(r.lo,w3_slice_lo(u,k,h));
        double am=w3_lens(w3_rad(s1,xa),w3_rad(s1,xb),d).hi;   /* left of 0 and x >= 0: the radii grow with s, so a <= a(s1) */
        r.hi=up_add(r.hi,w3_slice_up(u,k,M+2,h,am)); }
    return r; }
/* WR: lower bounds of the volume of B(a) n B(b) n {0 <= p1 < m} for m = i / H, i = 0 .. nh (M a multiple of H). out[i]. */
static void w3_WR_lo(double xa,double xb,I d,int M,int H,int nh,double *out){
    int step=M/H, n=nh*step; double acc=0; out[0]=0; I ua,ub;
    ua=isqrt(w3_lens(w3_rad(0.0,xa),w3_rad(0.0,xb),d));
    for(int k=0;k<n;k++){ double s0=w3_node(k,M), s1=w3_node(k+1,M); I h=isub(ip(s1),ip(s0)); I uv[2];
        ub=isqrt(w3_lens(w3_rad(s1,xa),w3_rad(s1,xb),d)); uv[0]=ua; uv[1]=ub; acc=dn_add(acc,w3_slice_lo(uv,0,h)); ua=ub;
        if((k+1)%step==0) out[(k+1)/step]=acc; } }
/* WR over cells: upper bounds of the volume of B(a) n B(b) n {0 <= p1 < m}, m = i / H, i = 0 .. nh, for all centres with
   first coordinates in [xa0, xa1] and [xb0, xb1] and distance of the other two coordinates at least d.lo.  On each slice
   the section radii are at most w3_radmax and the lens area grows with the radii and falls with the distance. */
static void w3_WR_up_cell(double xa0,double xa1,double xb0,double xb1,I d,int M,int H,int nh,double *out){
    int step=M/H, n=nh*step; double acc=0, dl=d.lo<0?0:d.lo; out[0]=0;
    for(int k=0;k<n;k++){ double s0=w3_node(k,M), s1=w3_node(k+1,M); I h=isub(ip(s1),ip(s0));
        double ra=w3_radmax(s0,s1,xa0,xa1), rb=w3_radmax(s0,s1,xb0,xb1);
        if(ra>0 && rb>0){ I l=w3_lens_point(ra,rb,dl); acc=up_add(acc,up_mul(h.hi,l.hi)); }
        if((k+1)%step==0) out[(k+1)/step]=acc; } }
/* area of the common part of three discs, lower bound */
static double w3_tri_try(const DiscI *D,const I *l){ /* by the area of the union; -1 if the union routine cannot decide a comparison */
    int ok, save=iv_fail; I U=union_area_iv(D,3,&ok); iv_fail=save; if(!ok) return -1;
    /* |D0 n D1 n D2| = l01 + l02 + l12 - |D0| - |D1| - |D2| + |D0 u D1 u D2| */
    I s=iadd(iadd(l[0],l[1]),l[2]); for(int i=0;i<3;i++) s=isub(s,imul(IPI,isqr(D[i].r))); s=iadd(s,U); return s.lo>0?s.lo:0; }
static double w3_tri_lo(const DiscI *D){
    for(int i=0;i<3;i++) if(D[i].r.hi<=0) return 0;
    for(int i=0;i<3;i++){ int j=(i+1)%3, k=(i+2)%3;       /* two discs with one centre: their common part is the smaller disc */
        if(D[i].x==D[j].x && D[i].y==D[j].y){ I rm={fmin(D[i].r.lo,D[j].r.lo),fmin(D[i].r.hi,D[j].r.hi)};
            if(D[k].x==D[i].x && D[k].y==D[i].y){ double m=fmin(rm.lo,D[k].r.lo); return m>0? dn_mul(dn_mul(IPI.lo,m),m) : 0; }      /* three discs with one centre */
            I l=w3_lens(rm,D[k].r,idist(D[i].x,D[i].y,D[k].x,D[k].y)); return l.lo>0?l.lo:0; } }
    I d[3]={idist(D[0].x,D[0].y,D[1].x,D[1].y),idist(D[0].x,D[0].y,D[2].x,D[2].y),idist(D[1].x,D[1].y,D[2].x,D[2].y)}, l[3];
    l[0]=w3_lens(D[0].r,D[1].r,d[0]); if(l[0].hi<=0) return 0;
    l[1]=w3_lens(D[0].r,D[2].r,d[1]); if(l[1].hi<=0) return 0;
    l[2]=w3_lens(D[1].r,D[2].r,d[2]); if(l[2].hi<=0) return 0;
    double t=w3_tri_try(D,l); if(t>=0) return t;
    /* The union routine gives up on special positions (grid points give them often). The common area grows with each
       radius, so slightly smaller radii give a lower bound. */
    static const double eps[3][3]={{1e-7,2.3e-7,3.7e-7},{5.1e-7,1.3e-7,2.9e-7},{0.7e-7,4.3e-7,1.9e-7}};
    for(int a=0;a<3;a++){ DiscI E[3]; I m[3]; int z=0;
        for(int i=0;i<3;i++){ E[i]=D[i]; double r=dn_mul(D[i].r.lo,1.0-eps[a][i]); E[i].r.lo=r; E[i].r.hi=r; if(!(r>0)) z=1; }
        if(z) return 0;
        m[0]=w3_lens(E[0].r,E[1].r,d[0]); m[1]=w3_lens(E[0].r,E[2].r,d[1]); m[2]=w3_lens(E[1].r,E[2].r,d[2]);
        if(m[0].hi<=0||m[1].hi<=0||m[2].hi<=0) continue;
        t=w3_tri_try(E,m); if(t>=0) return t; }
    /* last resort: |A n B n C| >= |A n B| + |A n C| - |A| */
    double b=0, v;
    v=dn_add(dn_add(l[0].lo,l[1].lo),-imul(IPI,isqr(D[0].r)).hi); if(v>b) b=v;
    v=dn_add(dn_add(l[0].lo,l[2].lo),-imul(IPI,isqr(D[1].r)).hi); if(v>b) b=v;
    v=dn_add(dn_add(l[1].lo,l[2].lo),-imul(IPI,isqr(D[2].r)).hi); if(v>b) b=v;
    return b; }
/* T: lower bound of the volume of B(a) n B(b) n B(c) n {-1 <= p1 < 0}; centres (x, y, z), x >= 0. */
static double w3_T_lo(const double *a,const double *b,const double *c,int M){
    double xm=fmax(a[0],fmax(b[0],c[0])); if(xm>=1) return 0;
    #define W3_D2(p,q) ((p[1]-q[1])*(p[1]-q[1])+(p[2]-q[2])*(p[2]-q[2]))
    if(W3_D2(a,b)>=4.1||W3_D2(a,c)>=4.1||W3_D2(b,c)>=4.1) return 0;      /* far apart: no common point (float test, the result 0 is valid anyway) */
    double acc=0; I up={0,0},uc; DiscI D[3]; const double *P[3]={a,b,c};
    for(int j=0;j<=M;j++){ double s=w3_node(j-M,M);
        for(int i=0;i<3;i++){ D[i].x=P[i][1]; D[i].y=P[i][2]; D[i].r=w3_rad(s,P[i][0]); }
        I ar={w3_tri_lo(D),INFINITY}; uc=isqrt(ar);
        if(j>0){ I uv[2]={up,uc}; double s0=w3_node(j-1-M,M); I h=isub(ip(s),ip(s0)); acc=dn_add(acc,w3_slice_lo(uv,0,h)); }
        up=uc; }
    return acc; }

/* ---- the functions of one variable -------------------------------------------------------------------------- */
static inline I w3_cap(I x){ /* pi (2 - 3x + x^3)/3 on 0 <= x <= 1, falling: volume of B(c) n {p1 < 0} for x_c = x */
    I r; I a=ip(x.hi>1?1:x.hi), b=ip(x.lo<0?0:x.lo);
    I fa=idiv(imul(IPI,iadd(isub(ip(2.0),iscale(a,3.0)),imul(a,isqr(a)))),ip(3.0)), fb=idiv(imul(IPI,iadd(isub(ip(2.0),iscale(b,3.0)),imul(b,isqr(b)))),ip(3.0));
    r.lo=fa.lo<0?0:fa.lo; r.hi=fb.hi; return r; }
static inline I w3_V(I m){ /* V(min(m,1)) = pi (m - m^3/3) on 0 <= m <= 1, rising: volume of B(0) n {0 <= p1 < m} */
    I a=ip(m.lo<0?0:(m.lo>1?1:m.lo)), b=ip(m.hi<0?0:(m.hi>1?1:m.hi));
    I fa=imul(IPI,isub(a,idiv(imul(a,isqr(a)),ip(3.0)))), fb=imul(IPI,isub(b,idiv(imul(b,isqr(b)),ip(3.0)))); I r={fa.lo<0?0:fa.lo,fb.hi}; return r; }
static inline I w3_prim(I t){ /* t - t^3/3 on [-1, 1], rising; arguments are cut to [-1, 1] */
    I a=ip(t.lo<-1?-1:(t.lo>1?1:t.lo)), b=ip(t.hi<-1?-1:(t.hi>1?1:t.hi));
    I fa=isub(a,idiv(imul(a,isqr(a)),ip(3.0))), fb=isub(b,idiv(imul(b,isqr(b)),ip(3.0))); I r={fa.lo,fb.hi}; return r; }
static inline I w3_slab_point(double x,double m){ /* |B(c) n {0 <= p1 < m}|, x_c = x >= 0, m >= 0: pi [g(min(m-x,1)) - g(max(-x,-1))], g(t) = t - t^3/3 */
    I X=ip(x), z={0,0}; I b=isub(ip(m),X), a=isub(ip(0.0),X); if(b.hi<=-1.0||b.hi<=a.lo) return z;
    I r=imul(IPI,isub(w3_prim(b),w3_prim(a))); if(r.lo<0) r.lo=0; return r; }

/* ---- G3(c) = int_0^{5/2} r^9 exp(-c r^3) dr ---------------------------------------------------------------------
   With t = r^3, U = 125/8: G3 = (1/3) int_0^U t^(7/3) e^(-ct) dt = (U^(10/3)/3) e^(-Uc) sum_{k>=0} (Uc)^k / prod_{i=0..k} (10/3 + i)
   (integration by parts, all terms positive).  U^(10/3) = (5/2)^10 = 9536.7431640625.  Nodes c = j / KG. */
static double *W3_GLO,*W3_GHI; static long W3_JG; static int W3_KG;
static void w3_G3_build(int KG,int cmax){ W3_KG=KG; W3_JG=(long)cmax*KG; W3_GLO=malloc(sizeof(double)*(W3_JG+1)); W3_GHI=malloc(sizeof(double)*(W3_JG+1));
    #pragma omp parallel
    { iv_init();
      #pragma omp for schedule(dynamic,64)
      for(long j=0;j<=W3_JG;j++){ I C=idiv(ip((double)j),ip((double)KG)); I X=iscale(C,15.625);          /* U c */
          I term=idiv(ip(3.0),ip(10.0)), s=term; int k; double x=X.hi;
          for(k=1;;k++){ term=imul(term,idiv(iscale(X,3.0),ip(10.0+3.0*k))); s=iadd(s,term); if(k>2*x+20 && term.hi<1e-30*s.lo) break; }
          double rho=up_div(up_mul(3.0,x),10.0+3.0*(k+1)); double tail=up_div(up_mul(term.hi,rho),dn_add(1.0,-rho)); s.hi=up_add(s.hi,tail);   /* later terms: ratio <= rho < 1 */
          I g=idiv(imul(imul(ip(9536.7431640625),iexpneg(X)),s),ip(3.0)); W3_GLO[j]=g.lo; W3_GHI[j]=g.hi; } } }
/* G3 falls, so the node at or above c gives a lower bound and the node at or below c an upper bound */
static inline double w3_Glo(double c){ if(c<0) c=0; double t=up_mul(c,(double)W3_KG); long j=(long)ceil(t); if(j>W3_JG) return 0; return W3_GLO[j]; }
static inline double w3_Ghi(double c){ if(c<0) c=0; double t=dn_mul(c,(double)W3_KG); long j=(long)floor(t); if(j>W3_JG) j=W3_JG; return W3_GHI[j]; }
