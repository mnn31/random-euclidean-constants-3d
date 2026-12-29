/* w3cert.c: certified lower bound of Gain_3, the integral (G3) of W3_LEMMA.md (third move of the search).
   Second program, written from the lemma only.  The mathematics is in README.md.

   Coordinates: q3 = (x3, r3, 0) with r3 >= 0, 0 <= x3 < 1 (rotation about the first axis), z_q >= 0 (reflection).
   Gain_3 = 4 pi int r3 Phi dq dq2 dx3 dr3,  Phi = G3(A3) - G3(A3 + L3).
   Expressions valid at every point of the domain:
     A3 <= A^ = 2pi/3 + [cap(x_q) - WL(0,q)] + [cap(x2) - max(WL(0,q2), WL(q,q2))] + V(min(m_1,1)) + [s(x_q,m_2) - WR(0,q;m_2)]
                + [s(x2,x3) - max(WR(0,q2;x3), WR(q,q2;x3))],      m_1 = max(x_q,x2,x3), m_2 = max(x2,x3)
     L3 >= L+ = max(L^, 0),  L^ = [cap(x3) - WL(0,q3)] - WL(q,q3) - WL(q2,q3) + T(0,q,q3) + T(0,q2,q3)
   Cell C = K_q x K_2 x K_3 (cubes of side 1/N for q and q2, a rectangle 1/N3x by 1/N3r for q3), product measure
   (uniform on K_q, K_2 and in x3, density r3 in r3).  With A_lo <= A^ <= A_hi, l0 <= L+ <= l1 on C, mean A^ <= Abar,
   mean L^ >= Lbar, share of the domain in C >= p:
     int_{C n domain} 4 pi r3 Phi >= mass(C) * { p [G3(A~) - G3(A~ + l0)] + s max(0, (Lbar - l0) - (1 - p)(l1 - l0)) },
     A~ = min(A_hi, A_lo + (Abar - A_lo)/p),   s = [G3(A_hi + l0) - G3(A_hi + l1)] / (l1 - l0).
   All positions are the doubles k / M (M slices per unit; N | N3x | N3r, 2 N3r | M).

   usage: w3cert N N3x N3r M NT NT3x NT3r [options by environment]
     LOG=file      progress file, one line per part (ix2, iy2); a restart takes over finished parts with the same identity
     TDIR=dir      directory for the node tables of T (default .)
     PARTS=a:b     only parts a <= number < b (default all)
     TEST=n SEED=s test mode: statistics of n random cells are checked against random points (no sum)            */
#include "w3geo.h"
#include <string.h>
#include <stdint.h>
#include <omp.h>
#ifndef DAMAGE
#define DAMAGE 0        /* 1..5: wrong on purpose, for the test of the cell check only */
#define VERSION "w3cert 4"
#else
#define VERSION "w3cert 4 DAMAGED"
#endif
static int N,N3x,N3r,M,NT,NT3x,NT3r,cq,cx,cr,R3x,R3r,RTq,RTx,RTr,MT=32;
static inline double pos(int k){ return (double)k/M; }
static inline float f_dn(double x){ return (float)x; }            /* FE_DOWNWARD: conversions round down */
static inline float f_up(double x){ return -(float)(-x); }
/* |difference| of two positions that are a master units apart: |k1/M rounded - k2/M rounded| is within 4e-15 of |a|/M */
static I du(int a){ I e={-4e-15,4e-15}; if(a==0){ I z={0,0}; return z; } I r=iadd(idiv(ip((double)(a<0?-a:a)),ip((double)M)),e); if(r.lo<0) r.lo=0; return r; }
static I dist2u(int a,int b){ if(a==0&&b==0){ I z={0,0}; return z; } return isqrt(iadd(isqr(du(a)),isqr(du(b)))); }
static void die(const char *s){ fprintf(stderr,"FAILED: %s\n",s); exit(2); }
static void *xmalloc(size_t n){ void *p=malloc(n?n:1); if(!p) die("out of memory"); return p; }

/* ---------------------------------------------------------------- node tables of the pair volumes ------------- */
static int NA,NS;                                   /* offsets a, b in 0 .. NA-1 (coarse cells), NS pairs a >= b */
static inline int SYM(int a,int b){ if(a<0) a=-a; if(b<0) b=-b; if(a<b){ int t=a; a=b; b=t; } return a*(a+1)/2+b; }
static float *wl0lo,*wl0hi;     /* [ix 0..N][NS]            WL(0, x, rho): cube root lower, volume upper */
static float *wr0lo;            /* [ix 0..2N][NS][h 0..2N3x] WR(0, x, rho; h/N3x): cube root lower */
static float *wlqlo,*wlqhi;     /* [ixq 0..N][ix2 0..N][NS] */
static float *wrqlo;            /* [ixq 0..N][ix2 0..2N][NS][h 0..N3x] */
static float *wr0up;            /* [ix cell 0..2N-1][NS][h 0..2N3x]  upper bound of WR(0, c; h/N3x) for x_c in the cell, offsets at least (a, b) */
static float *wrqup;            /* [ixq cell 0..N-1][ix2 cell 0..2N-1][NS][h 0..N3x]  the same for WR(q, q2; h/N3x) */
#define WR0U(ix,s,h)     ((((size_t)(ix))*NS+(s))*(2*N3x+1)+(h))
#define WRQU(i,j,s,h)    (((((size_t)(i))*(2*N)+(j))*NS+(s))*(N3x+1)+(h))
#define WL0(ix,s)        (((size_t)(ix))*NS+(s))
#define WR0(ix,s,h)      ((((size_t)(ix))*NS+(s))*(2*N3x+1)+(h))
#define WLQ(i,j,s)       ((((size_t)(i))*(N+1)+(j))*NS+(s))
#define WRQ(i,j,s,h)     (((((size_t)(i))*(2*N+1)+(j))*NS+(s))*(N3x+1)+(h))
static void build_pair_nodes(void){
    NA=2*N+2; NS=NA*(NA+1)/2;
    wl0lo=xmalloc(sizeof(float)*(N+1)*NS); wl0hi=xmalloc(sizeof(float)*(N+1)*NS);
    wr0lo=xmalloc(sizeof(float)*(size_t)(2*N+1)*NS*(2*N3x+1));
    wlqlo=xmalloc(sizeof(float)*(size_t)(N+1)*(N+1)*NS); wlqhi=xmalloc(sizeof(float)*(size_t)(N+1)*(N+1)*NS);
    wrqlo=xmalloc(sizeof(float)*(size_t)(N+1)*(2*N+1)*NS*(N3x+1));
    wr0up=xmalloc(sizeof(float)*(size_t)(2*N)*NS*(2*N3x+1)); wrqup=xmalloc(sizeof(float)*(size_t)N*(2*N)*NS*(N3x+1));
    int fails=0;
    #pragma omp parallel reduction(+:fails)
    { iv_init(); double *out=xmalloc(sizeof(double)*(2*N3x+2));
      #pragma omp for schedule(dynamic,4) collapse(2)
      for(int a=0;a<NA;a++) for(int b=0;b<NA;b++){ if(b>a) continue; int s=SYM(a,b); I d=dist2u(a*cq,b*cq);
          for(int ix=0;ix<=2*N;ix++){ double x=pos(ix*cq);
              if(ix<=N){ I W=w3_WL(0.0,x,d,M); wl0lo[WL0(ix,s)]=f_dn(w3_cbrt(W).lo); wl0hi[WL0(ix,s)]=f_up(W.hi); }
              w3_WR_lo(0.0,x,d,M,N3x,2*N3x,out); for(int h=0;h<=2*N3x;h++){ I v={out[h],out[h]}; wr0lo[WR0(ix,s,h)]=f_dn(w3_cbrt(v).lo); } }
          for(int i=0;i<=N;i++){ double xq=pos(i*cq);
              for(int j=0;j<=2*N;j++){ double x2=pos(j*cq);
                  if(j<=N){ I W=w3_WL(xq,x2,d,M); wlqlo[WLQ(i,j,s)]=f_dn(w3_cbrt(W).lo); wlqhi[WLQ(i,j,s)]=f_up(W.hi); }
                  w3_WR_lo(xq,x2,d,M,N3x,N3x,out); for(int h=0;h<=N3x;h++){ I v={out[h],out[h]}; wrqlo[WRQ(i,j,s,h)]=f_dn(w3_cbrt(v).lo); } } }
          for(int ix=0;ix<2*N;ix++){ w3_WR_up_cell(0.0,0.0,pos(ix*cq),pos((ix+1)*cq),d,M,N3x,2*N3x,out); for(int h=0;h<=2*N3x;h++) wr0up[WR0U(ix,s,h)]=f_up(out[h]); }
          for(int i=0;i<N;i++) for(int j=0;j<2*N;j++){ w3_WR_up_cell(pos(i*cq),pos((i+1)*cq),pos(j*cq),pos((j+1)*cq),d,M,N3x,N3x,out); for(int h=0;h<=N3x;h++) wrqup[WRQU(i,j,s,h)]=f_up(out[h]); } }
      fails+=iv_fail; free(out); }
    if(fails) die("undefined interval operation in the pair tables"); }

/* ---------------------------------------------------------------- functions of the first coordinates ----------- */
static I capmean(int ka,int kb){ /* mean of cap over [pos(ka), pos(kb)], cap = pi (2 - 3x + x^3)/3 for x <= 1, 0 beyond */
    I z={0,0}; if(ka>=M) return z; if(kb>M) die("capmean: cell across 1");
    I a=ip(pos(ka)), b=ip(pos(kb)); I ex=iscale(iadd(a,b),0.5), ex3=iscale(imul(iadd(a,b),iadd(isqr(a),isqr(b))),0.25);
    I r=idiv(imul(IPI,iadd(isub(ip(2.0),iscale(ex,3.0)),ex3)),ip(3.0)); if(r.lo<0) r.lo=0; return r; }
static I cap_pt(int k){ I z={0,0}; if(k>=M) return z; I x=ip(pos(k)); return w3_cap(x); }
static I Vmean(int ka,int kb){ /* mean of V(min(m,1)), V = pi (m - m^3/3), over [pos(ka), pos(kb)] */
    I one=ip(1.0); if(ka>=M) return w3_V(one); if(kb>M) die("Vmean: cell across 1");
    I a=ip(pos(ka)), b=ip(pos(kb)); I em=iscale(iadd(a,b),0.5), em3=iscale(imul(iadd(a,b),iadd(isqr(a),isqr(b))),0.25);
    return imul(IPI,isub(em,idiv(em3,ip(3.0)))); }
/* s(x, m) = |B(c) n {0 <= p1 < m}| for x_c = x: pi [u - ((u-x)^3 + x^3)/3], u = min(m, x+1).
   For fixed m <= 2 it rises in x up to x = m/2 and falls after; it rises in m. */
static double s_max(int xa,int xb,int md){ /* upper bound over x in [pos(xa),pos(xb)], m <= pos(md) */
    double m=pos(md), a=pos(xa), b=pos(xb), h=0.5*m; I v;
    if(nextafter(h,INFINITY)<a) v=w3_slab_point(a,m); else if(h>b) v=w3_slab_point(b,m);
    else { /* the top x = m/2 is in the cell (so x <= 1 there or m >= 2): F(x,m) = pi [m - ((m-x)^3 + x^3)/3] <= pi [m - m^3/12] (the bracket is least at x = m/2). For m <= x+1, s = F(x,m). For m > x+1, s = s(x,x+1) rises in x <= 1, so s <= F(m-1,m). */
        I mm=ip(m); v=imul(IPI,isub(mm,idiv(imul(mm,isqr(mm)),ip(12.0)))); I full=iscale(IPI,4.0/3.0+1e-15); if(v.hi>full.hi) v.hi=full.hi; }
    return v.hi; }
static double s_mean_up(int xa,int xb,int mc,int md){ /* upper bound of the mean over x uniform in [xa,xb], m uniform in [mc,md] (mc = md: fixed m) */
    if(xa>=M){ /* x >= 1: s = g(m - x + 1), g(w) = pi (w^2 - w^3/3) for w >= 0 and 0 below, convex for w <= 1: the mean is at most the mean of the four corner values */
        if(md>M) return s_max(xa,xb,md);
        double t=up_add(up_add(w3_slab_point(pos(xa),pos(mc)).hi,w3_slab_point(pos(xa),pos(md)).hi),up_add(w3_slab_point(pos(xb),pos(mc)).hi,w3_slab_point(pos(xb),pos(md)).hi)); return up_mul(0.25,t); }
    if(xb>M) die("s_mean_up: cell across 1");
    I a=ip(pos(xa)), b=ip(pos(xb)), c=ip(pos(mc)), d=ip(pos(md));
    if(pos(md)<=pos(xa)+1.0 && md-xa<=M){ /* u = m everywhere: mean = pi [Em - Em^3/3 + Em^2 Ex - Em Ex^2] */
        I ex=iscale(iadd(a,b),0.5), ex2=idiv(iadd(iadd(isqr(a),imul(a,b)),isqr(b)),ip(3.0));
        I em=iscale(iadd(c,d),0.5), em2=idiv(iadd(iadd(isqr(c),imul(c,d)),isqr(d)),ip(3.0)), em3=iscale(imul(iadd(c,d),iadd(isqr(c),isqr(d))),0.25);
        I r=imul(IPI,iadd(isub(isub(em,idiv(em3,ip(3.0))),imul(em,ex2)),imul(em2,ex))); return r.hi; }
    /* else: s <= the right part of the whole ball, pi [x + 2/3 - x^3/3]; mean over x */
    I ex=iscale(iadd(a,b),0.5), ex3=iscale(imul(iadd(a,b),iadd(isqr(a),isqr(b))),0.25);
    I r=imul(IPI,isub(iadd(ex,idiv(ip(2.0),ip(3.0))),idiv(ex3,ip(3.0)))); double t=s_max(xa,xb,md); return fmin(r.hi,t); }

/* ---------------------------------------------------------------- statistics of the cells K_q ------------------ */
/* K_q = (ix, iy, iz), ix in [0,N), iy in [-N,N), iz in [0,N).  K_2 = (ix, iy, iz), ix in [0,2N), iy in [-2N,2N), iz in [-N,2N). */
static int NKQ; static inline int KQ(int ix,int iy,int iz){ return (ix*2*N+(iy+N))*N+iz; }
static inline int amin_of(int i){ return i>=0? i : -(i+1); }      /* least |coordinate| over the cell [i, i+1], in cells */
typedef struct { float mean,min,max; } St;
static double *q_inp;            /* lower bound of P(|q| <= 1) */
static St *q_P;                  /* P(q) = cap(x_q) - WL(0,q): mean = upper bound of the mean */
static float *q_L2min;          /* [kq][h 0..2N3x]  lower bound of layer 2 on K_q for m_2 >= h/N3x */
static St *q_L2c,*q_L2f,*q_L2n;  /* layer 2 = s(x_q,m) - WR(0,q;m): m in the coarse cell j (2N), in the fine cell i (N3x), at the node j/N (2N+1) */
static double ball_share_cube(int kx,int ky,int kz,int side,int inside){ /* cube [k, k+side]^3 in master units; lower bound of the share inside (or outside) the unit ball */
    int S=16; long cnt=0; for(int a=0;a<S;a++) for(int b=0;b<S;b++) for(int c=0;c<S;c++){
        double x0=pos(kx)+(pos(kx+side)-pos(kx))*a/S, x1=pos(kx)+(pos(kx+side)-pos(kx))*(a+1)/S;
        double y0=pos(ky)+(pos(ky+side)-pos(ky))*b/S, y1=pos(ky)+(pos(ky+side)-pos(ky))*(b+1)/S;
        double z0=pos(kz)+(pos(kz+side)-pos(kz))*c/S, z1=pos(kz)+(pos(kz+side)-pos(kz))*(c+1)/S;
        x0-=1e-14; y0-=1e-14; z0-=1e-14; x1+=1e-14; y1+=1e-14; z1+=1e-14;         /* the sub-boxes cover the cube */
        double fx=fmax(fabs(x0),fabs(x1)), fy=fmax(fabs(y0),fabs(y1)), fz=fmax(fabs(z0),fabs(z1));
        double nx=(x0<=0&&x1>=0)?0:fmin(fabs(x0),fabs(x1)), ny=(y0<=0&&y1>=0)?0:fmin(fabs(y0),fabs(y1)), nz=(z0<=0&&z1>=0)?0:fmin(fabs(z0),fabs(z1));
        if(inside){ if(up_add(up_add(up_mul(fx,fx),up_mul(fy,fy)),up_mul(fz,fz))<=1.0) cnt++; }
        else { if(dn_add(dn_add(dn_mul(nx,nx),dn_mul(ny,ny)),dn_mul(nz,nz))>1.0) cnt++; } }
    return dn_mul(dn_div((double)cnt,(double)S*S*S),1.0-1e-12); }      /* the sub-boxes have equal volume up to rounding */
/* corner rule: lower bound of the mean of W over a box from the cube roots at its corners (equal weights), 0 if a corner is 0 */
static inline double cube_of_mean(double sum,int n,double mn){ if(!(mn>0)) return 0; double m=dn_div(sum,(double)n); return dn_mul(dn_mul(m,m),m); }
static void build_q_stats(void){
    NKQ=N*2*N*N; q_inp=xmalloc(sizeof(double)*NKQ); q_P=xmalloc(sizeof(St)*NKQ);
    q_L2min=xmalloc(sizeof(float)*(size_t)NKQ*(2*N3x+1));
    q_L2c=xmalloc(sizeof(St)*(size_t)NKQ*2*N); q_L2f=xmalloc(sizeof(St)*(size_t)NKQ*N3x); q_L2n=xmalloc(sizeof(St)*(size_t)NKQ*(2*N+1));
    int fails=0;
    #pragma omp parallel reduction(+:fails)
    { iv_init();
      #pragma omp for schedule(dynamic,8)
      for(int ix=0;ix<N;ix++) for(int iy=-N;iy<N;iy++) for(int iz=0;iz<N;iz++){ int k=KQ(ix,iy,iz);
          q_inp[k]=ball_share_cube(ix*cq,iy*cq,iz*cq,cq,1);
          int ay[2]={iy<0?-iy:iy,(iy+1)<0?-(iy+1):(iy+1)}, az[2]={iz,iz+1}; int sc[4]; for(int u=0;u<2;u++) for(int v=0;v<2;v++) sc[u*2+v]=SYM(ay[u],az[v]);
          int smin=SYM(amin_of(iy),iz), smax=SYM(ay[0]>ay[1]?ay[0]:ay[1],iz+1);
          /* layer 2 = s(x_q, m) - WR(0, q; m) rises in m; s(., m) has one top, so its least value is at an end of the cell */
          for(int h=0;h<=2*N3x;h++){ double sm=fmin(w3_slab_point(pos(ix*cq),pos(h*cx)).lo,w3_slab_point(pos((ix+1)*cq),pos(h*cx)).lo); q_L2min[(size_t)k*(2*N3x+1)+h]=f_dn(fmax(0.0,dn_add(sm,-wr0up[WR0U(ix,smin,h)]))); }
          /* P = cap(x_q) - WL(0, q) falls in x_q and rises in the distance from the axis */
          double sum=0,mn=1e30; for(int e=0;e<2;e++) for(int c=0;c<4;c++){ double f=wl0lo[WL0(ix+e,sc[c])]; sum=dn_add(sum,f); if(f<mn) mn=f; }
          double wmean=cube_of_mean(sum,8,mn), wmin=w3_cube_lo(wl0lo[WL0(ix,smax)]), wmax=wl0hi[WL0(ix+1,smin)];
          I cm=capmean(ix*cq,(ix+1)*cq), c0=cap_pt(ix*cq), c1=cap_pt((ix+1)*cq);
          q_P[k].mean=f_up(up_add(cm.hi,-wmean)); q_P[k].min=f_dn(fmax(0,dn_add(c1.lo,-wmax))); q_P[k].max=f_up(up_add(c0.hi,-wmin));
          /* layer 2 */
          for(int t=0;t<3;t++){ int nj= t==0? 2*N : (t==1? N3x : 2*N+1);
              for(int j=0;j<nj;j++){ int h0,h1,m0,m1;                 /* heights in fine cells (h) and in master units (m) */
                  if(t==0){ h0=j*R3x; h1=(j+1)*R3x; } else if(t==1){ h0=j; h1=j+1; } else { h0=h1=j*R3x; }
                  m0=h0*cx; m1=h1*cx; sum=0; mn=1e30; double mnhi=1e30;
                  for(int e=0;e<2;e++) for(int c=0;c<4;c++){ double f0=wr0lo[WR0(ix+e,sc[c],h0)], f1=wr0lo[WR0(ix+e,sc[c],h1)];
                      sum=dn_add(sum,dn_add(f0,f1)); if(f0<mn) mn=f0; if(f1<mn) mn=f1; if(f1<mnhi) mnhi=f1; }
                  double rmean=cube_of_mean(sum,16,mn);
                  St *o= t==0? &q_L2c[(size_t)k*2*N+j] : (t==1? &q_L2f[(size_t)k*N3x+j] : &q_L2n[(size_t)k*(2*N+1)+j]);
                  o->mean=f_up(up_add(s_mean_up(ix*cq,(ix+1)*cq,m0,m1),-rmean));
                  o->max=f_up(up_add(s_max(ix*cq,(ix+1)*cq,m1),-w3_cube_lo(mnhi)));   /* layer 2 rises in m; at m1: WR >= least corner value (concave in q) */
                  o->min=0;                                                            /* layer 2 >= 0 */
              } } }
      fails+=iv_fail; }
    if(fails) die("undefined interval operation in the K_q statistics"); }

/* ---------------------------------------------------------------- pair statistics (q, q2) ---------------------- */
static St *jqm;                 /* [ixq N][ix2 N][NS']  WL(q, q2): mean = lower bound of the mean; NS' over |dy|,|dz| <= 2N */
static float *jqp;              /* [ixq N][ix2 2N][NS'][i N3x]  lower bound of the mean of WR(q, q2; x3) over K_q x K_2 x (x3 cell) */
static int NB,NSB;
#define JQM(i,j,s)   ((((size_t)(i))*N+(j))*NSB+(s))
#define JQP(i,j,s,h) (((((size_t)(i))*2*N+(j))*NSB+(s))*N3x+(h))
static void build_pair_stats(void){
    NB=2*N+1; NSB=NB*(NB+1)/2; jqm=xmalloc(sizeof(St)*(size_t)N*N*NSB); jqp=xmalloc(sizeof(float)*(size_t)N*2*N*NSB*N3x);
    static const double w3[3]={0.25,0.5,0.25};
    #pragma omp parallel
    { iv_init();
      #pragma omp for schedule(dynamic,4) collapse(2)
      for(int a=0;a<NB;a++) for(int b=0;b<NB;b++){ if(b>a) continue; int s=SYM(a,b);
          int so[9]; double wo[9]; for(int u=0;u<3;u++) for(int v=0;v<3;v++){ so[u*3+v]=SYM(a+u-1,b+v-1); wo[u*3+v]=w3[u]*w3[v]; }
          int smin=SYM(a>0?a-1:0,b>0?b-1:0);
          for(int i=0;i<N;i++) for(int j=0;j<2*N;j++){
              if(j<N){ double sum=0,mn=1e30; for(int e=0;e<2;e++) for(int f=0;f<2;f++) for(int c=0;c<9;c++){ double v=wlqlo[WLQ(i+e,j+f,so[c])]; sum=dn_add(sum,dn_mul(dn_mul(wo[c],0.25),v)); if(v<mn) mn=v; }
                  St *o=&jqm[JQM(i,j,s)]; o->mean= mn>0? f_dn(w3_cube_lo(sum)) : 0; o->min=f_dn(w3_cube_lo(mn)); o->max=wlqhi[WLQ(i,j,smin)]; }
              for(int h=0;h<N3x;h++){ double sum=0,mn=1e30; for(int e=0;e<2;e++) for(int f=0;f<2;f++) for(int g=0;g<2;g++) for(int c=0;c<9;c++){
                      double v=wrqlo[WRQ(i+e,j+f,so[c],h+g)]; sum=dn_add(sum,dn_mul(dn_mul(wo[c],0.125),v)); if(v<mn) mn=v; }
                  jqp[JQP(i,j,s,h)]= mn>0? f_dn(w3_cube_lo(sum)) : 0; } } } } }

/* ---------------------------------------------------------------- tables for L ---------------------------------- */
/* WL(c, q3) for a cube K_c and a cell K_3 depends on x_c, x3, |r3 - y_c|, |z_c|; it falls in each of the four.
   Node tables: first coordinates pos(ix cq), pos(i3 cx), distances (jy cr, kz cq). */
static float *jmax;      /* [ix 0..N][i3 0..N3x][jy 0..2N3r][kz 0..2N]  upper bound of WL at the node */
static float *jfh,*jfl;  /* the same nodes: upper and lower bound of WL^(1/3) */
static float *jcen;      /* [ix N][i3 N3x][k 0..4N3r][kz 2N]  upper bound of WL^(1/3) at x_c = pos((ix+1/2)cq), x3 = pos((i3+1/2)cx), distances (k cr/2, (kz+1/2)cq) */
static float *n0min,*n0max,*n0bar,*w03max;   /* [i3][ir]  N0 = cap(x3) - WL(0,q3) over K_3: least, largest, lower bound of the mean (density r3); largest WL(0,q3) */
static double *m3;       /* [ir]  lower bound of the r3-mass of the cell [ir, ir+1]: (r1^2 - r0^2)/2 */
static double *wr8;      /* [ir]  (r1 - r0) / (4 (r0 + r1)), rounded up: weight of the correction for the density r3 */
static float *in3c,*out3c; /* [i3][ir]  upper bounds of the share of K_3 (density r3) outside / inside the unit disc */
#define JMX(ix,i3,jy,kz) (((((size_t)(ix))*(N3x+1)+(i3))*(2*N3r+1)+(jy))*(2*N+1)+(kz))
#define JCN(ix,i3,k,kz)  (((((size_t)(ix))*N3x+(i3))*(4*N3r+1)+(k))*(2*N)+(kz))
/* Upper bound of the mean of W = f^3 over a box (uniform measure), f >= 0 concave on the box when the box lies in the
   support (m > 0): m <= f <= Mf on the box and mean f <= fc = f(centre).  t^3 is convex, so f^3 lies below the chord on
   [m, Mf]: mean f^3 <= m^3 + (fc - m)(Mf^2 + Mf m + m^2).  If m = 0 the box may leave the support: W <= Mf^3.
   Density r3: mean_w g <= mean_u g + (g_max - g_min) (r1 - r0) / (4 (r0 + r1)), see README. */
static inline double mean_up(double m,double Mf,double fc,double w8){
    double M3=up_mul(up_mul(Mf,Mf),Mf); if(!(m>0)) return M3;
    if(fc<m) fc=m; if(fc>Mf) fc=Mf;
    fc=up_mul(fc,1.0+1e-12); if(fc>Mf) fc=Mf;      /* the centre used is a double next to the true midpoint (README, Rounding) */
    double m3_=dn_mul(dn_mul(m,m),m), u=up_add(up_mul(up_mul(m,m),m),up_mul(up_add(fc,-m),up_add(up_add(up_mul(Mf,Mf),up_mul(Mf,m)),up_mul(m,m))));
    u=up_add(u,up_mul(up_add(M3,-m3_),w8)); return u<M3?u:M3; }
static void build_L_tables(void){
    size_t nj=(size_t)(N+1)*(N3x+1)*(2*N3r+1)*(2*N+1), ncn=(size_t)N*N3x*(4*N3r+1)*(2*N); int n3=N3x*3*N3r;
    jmax=xmalloc(sizeof(float)*nj); jfh=xmalloc(sizeof(float)*nj); jfl=xmalloc(sizeof(float)*nj); jcen=xmalloc(sizeof(float)*ncn);
    n0min=xmalloc(sizeof(float)*n3); n0max=xmalloc(sizeof(float)*n3); n0bar=xmalloc(sizeof(float)*n3); w03max=xmalloc(sizeof(float)*n3); m3=xmalloc(sizeof(double)*3*N3r); wr8=xmalloc(sizeof(double)*3*N3r);
    in3c=xmalloc(sizeof(float)*n3); out3c=xmalloc(sizeof(float)*n3); int fails=0;
    for(int ir=0;ir<3*N3r;ir++){ double r0=pos(ir*cr),r1=pos((ir+1)*cr); m3[ir]=dn_mul(0.5,dn_add(dn_mul(r1,r1),-up_mul(r0,r0))); if(m3[ir]<0) m3[ir]=0;
        wr8[ir]=up_div(up_add(r1,-r0),dn_mul(4.0,dn_add(r0,r1))); }
    #pragma omp parallel reduction(+:fails)
    { iv_init();
      #pragma omp for schedule(dynamic,4) collapse(2)
      for(int jy=0;jy<=2*N3r;jy++) for(int kz=0;kz<=2*N;kz++){ I d=dist2u(jy*cr,kz*cq);
          for(int ix=0;ix<=N;ix++) for(int i3=0;i3<=N3x;i3++){ float v=0,fh=0,fl=0; if(ix<N && i3<N3x && d.lo<2.0){ I W=w3_WL(pos(ix*cq),pos(i3*cx),d,M); I c=w3_cbrt(W); v=f_up(W.hi); fh=f_up(c.hi); fl=f_dn(c.lo); }
              jmax[JMX(ix,i3,jy,kz)]=v; jfh[JMX(ix,i3,jy,kz)]=fh; jfl[JMX(ix,i3,jy,kz)]=fl; } }
      #pragma omp for schedule(dynamic,4) collapse(2)
      for(int k=0;k<=4*N3r;k++) for(int kz=0;kz<2*N;kz++){ I d=dist2u(k*(cr/2),kz*cq+cq/2);
          for(int ix=0;ix<N;ix++) for(int i3=0;i3<N3x;i3++){ float v=0; if(d.lo<2.0){ I W=w3_WL(pos(ix*cq+cq/2),pos(i3*cx+cx/2),d,M); v=f_up(w3_cbrt(W).hi); } jcen[JCN(ix,i3,k,kz)]=v; } }
      #pragma omp for schedule(dynamic,4)
      for(int i3=0;i3<N3x;i3++) for(int ir=0;ir<3*N3r;ir++){ int k3=i3*3*N3r+ir;
          /* N0 falls in x3 and rises in r3 */
          I chi=cap_pt(i3*cx), clo=cap_pt((i3+1)*cx), cm=capmean(i3*cx,(i3+1)*cx);
          I Wnear=w3_WL(0.0,pos(i3*cx),du(ir*cr),M), Wfar=w3_WL(0.0,pos((i3+1)*cx),du((ir+1)*cr),M), Wa=w3_WL(0.0,pos((i3+1)*cx),du(ir*cr),M), Wb=w3_WL(0.0,pos(i3*cx),du((ir+1)*cr),M), Wc=w3_WL(0.0,pos(i3*cx+cx/2),du(ir*cr+cr/2),M);
          n0min[k3]=f_dn(fmax(0,dn_add(clo.lo,-Wa.hi))); n0max[k3]=f_up(up_add(chi.hi,-Wb.lo)); w03max[k3]=f_up(Wnear.hi);
          double wm=mean_up(w3_cbrt(Wfar).lo,w3_cbrt(Wnear).hi,w3_cbrt(Wc).hi,wr8[ir]); if(wm>Wnear.hi) wm=Wnear.hi;
          n0bar[k3]=f_dn(dn_add(cm.lo,-wm));
          /* shares: sub-rectangles, density r */
          int S=16; double x0=pos(i3*cx),x1=pos((i3+1)*cx),r0=pos(ir*cr),r1=pos((ir+1)*cr); double tot=up_add(up_mul(r1,r1),-dn_mul(r0,r0)), pin=0,pout=0;
          for(int a=0;a<S;a++) for(int b=0;b<S;b++){ double xa=x0+(x1-x0)*a/S-1e-14, xb=x0+(x1-x0)*(a+1)/S+1e-14, ra=r0+(r1-r0)*b/S, rb=r0+(r1-r0)*(b+1)/S;   /* x >= 0, r >= 0 */
              double w=dn_div(dn_add(dn_mul(rb,rb),-up_mul(ra,ra)),tot); if(w<0) w=0; w=dn_mul(dn_div(w,(double)S),1.0-1e-12);
              double ral=ra-1e-14, rbh=rb+1e-14; if(ral<0) ral=0; if(xa<0) xa=0;
              if(up_add(up_mul(xb,xb),up_mul(rbh,rbh))<=1.0) pin=dn_add(pin,w); else if(dn_add(dn_mul(xa,xa),dn_mul(ral,ral))>1.0) pout=dn_add(pout,w); }
          in3c[k3]=f_up(fmin(1.0,fmax(0.0,up_add(1.0,-pin))));     /* share NOT inside  <= 1 - pin  */
          out3c[k3]=f_up(fmin(1.0,fmax(0.0,up_add(1.0,-pout)))); } /* share NOT outside <= 1 - pout */
      fails+=iv_fail; }
    if(fails) die("undefined interval operation in the L tables"); }

/* ---------------------------------------------------------------- shares of ball conditions on two blocks ------- */
/* Z = difference of two independent points. Each axis: a list of sub-intervals [lo, hi] with lower bounds of their
   masses. in = lower bound of P(|Z| <= 1), out = lower bound of P(|Z| > 1). */
typedef struct { int n; double lo[80],hi[80],w[80]; } Axis;
static void share_ball(const Axis *X,const Axis *Y,const Axis *Z,double *in,double *out){
    double pin=0,pout=0; double fx[80],nx[80],fy[80],ny[80],fz[80],nz[80];
    #define FN(A,f_,g_) for(int i=0;i<A->n;i++){ double a=A->lo[i],b=A->hi[i]; double F=fmax(fabs(a),fabs(b)), Nn=(a<=0&&b>=0)?0:fmin(fabs(a),fabs(b)); f_[i]=up_mul(F,F); g_[i]=dn_mul(Nn,Nn); }
    FN(X,fx,nx) FN(Y,fy,ny) FN(Z,fz,nz)
    for(int i=0;i<X->n;i++) for(int j=0;j<Y->n;j++){ double wxy=dn_mul(X->w[i],Y->w[j]), f2=up_add(fx[i],fy[j]), n2=dn_add(nx[i],ny[j]);
        for(int k=0;k<Z->n;k++){ if(up_add(f2,fz[k])<=1.0) pin=dn_add(pin,dn_mul(wxy,Z->w[k])); else if(dn_add(n2,nz[k])>1.0) pout=dn_add(pout,dn_mul(wxy,Z->w[k])); } }
    *in=pin; *out=pout; }
/* difference of a point uniform in [c, c + h1] and a point uniform in [0, h2] (h2 = R h1, R >= 1 integer, in master units
   c1 = M h1, c2 = M h2, offset c0 = M c): sub-intervals of width h1/s; trapezoid density, masses exact up to rounding down */
static void axis_diff(Axis *A,int c0,int c1,int c2,int s){ int R=c2/c1, n=(R+1)*s; if(n>80) die("axis_diff: too many parts"); A->n=n;
    double a=pos(0), h1=(double)c1/M; (void)a;
    for(int t=0;t<n;t++){ I lo=iadd(idiv(ip((double)(c0-c2)*s+(double)c1*t),ip((double)M*s)),(I){-4e-15,4e-15}), hi=iadd(idiv(ip((double)(c0-c2)*s+(double)c1*(t+1)),ip((double)M*s)),(I){-4e-15,4e-15});
        A->lo[t]=lo.lo; A->hi[t]=hi.hi;
        double w; if(t<s) w=dn_div(2.0*t+1.0,2.0*s*s*R); else if(t>=n-s) w=dn_div(2.0*(n-1-t)+1.0,2.0*s*s*R); else w=dn_div(1.0,(double)s*R); A->w[t]=w; } (void)h1; }
static void axis_unif(Axis *A,int k0,int k1,int s){ A->n=s; for(int t=0;t<s;t++){ double a=pos(k0),b=pos(k1); A->lo[t]=a+(b-a)*t/s-1e-14; A->hi[t]=a+(b-a)*(t+1)/s+1e-14; A->w[t]=dn_div(1.0,(double)s); } }
static float *pqq_in;                 /* [dx 0..N+1][dy][dz]  lower bound of P(|q2 - q| <= 1), cells at offset (dx,dy,dz) in coarse cells (absolute values) */
static float *c3_in,*c3_out;          /* [dxi][dyi][kz]  lower bounds of P(|q3 - c| <= 1), P(|q3 - c| > 1), c uniform in a coarse cube, q3 uniform in a fine cell (no density) */
static int NDX,NDY;
#define PQQ(a,b,c) ((((size_t)(a))*(2*N+2)+(b))*(2*N+2)+(c))
#define C3I(dx,dy,kz) ((((size_t)(dx))*NDY+(dy))*(2*N)+(kz))
static void build_shares(void){
    pqq_in=xmalloc(sizeof(float)*(size_t)(2*N+2)*(2*N+2)*(2*N+2));
    NDX=2*N*R3x+N3x; NDY=2*N*R3r+3*N3r+2*N*R3r; c3_in=xmalloc(sizeof(float)*(size_t)NDX*NDY*2*N); c3_out=xmalloc(sizeof(float)*(size_t)NDX*NDY*2*N);
    #pragma omp parallel
    { iv_init(); Axis X,Y,Z;
      #pragma omp for schedule(dynamic,2)
      for(int a=0;a<2*N+2;a++) for(int b=0;b<2*N+2;b++) for(int c=0;c<2*N+2;c++){ float v=0;
          /* quick: farthest and nearest corners */
          double f2=(double)((a+1)*(a+1)+(b+1)*(b+1)+(c+1)*(c+1))*cq*cq/((double)M*M), n2=(double)((a>0?(a-1)*(a-1):0)+(b>0?(b-1)*(b-1):0)+(c>0?(c-1)*(c-1):0))*cq*cq/((double)M*M);
          if(f2<0.999999) v=1; else if(n2>1.000001) v=0; else { double in,out; axis_diff(&X,a*cq,cq,cq,16); axis_diff(&Y,b*cq,cq,cq,16); axis_diff(&Z,c*cq,cq,cq,16); share_ball(&X,&Y,&Z,&in,&out); v=f_dn(in); }
          pqq_in[PQQ(a,b,c)]=v; }
      #pragma omp for schedule(dynamic,2)
      for(int dx=0;dx<NDX;dx++) for(int dy=0;dy<NDY;dy++) for(int kz=0;kz<2*N;kz++){
          int c0x=(dx-2*N*R3x)*cx, c0y=(dy-2*N*R3r)*cr;       /* x3_lo - x_lo, r3_lo - y_lo in master units */
          float vi=0,vo=0; double in,out; int sx= R3x>=8?1:8/R3x, sy= R3r>=8?1:8/R3r; if(sx<2) sx=2; if(sy<2) sy=2;
          axis_diff(&X,c0x,cx,cq,sx); axis_diff(&Y,c0y,cr,cq,sy); axis_unif(&Z,kz*cq,(kz+1)*cq,16); share_ball(&X,&Y,&Z,&in,&out); vi=f_dn(in); vo=f_dn(out);
          c3_in[C3I(dx,dy,kz)]=vi; c3_out[C3I(dx,dy,kz)]=vo; } } }
/* index of the (cube, K_3) pair: cube with lower corner (ix, iy) in coarse cells, least |z| cell kz; K_3 = (i3, ir) */
static inline size_t c3idx(int ix,int iy,int kz,int i3,int ir){ int dx=i3-ix*R3x+2*N*R3x, dy=ir-iy*R3r+2*N*R3r; return C3I(dx,dy,kz); }

/* ---------------------------------------------------------------- node tables of T ------------------------------ */
static float *t0q,*t02; static int NQ3;        /* cube roots, lower bounds. q3 nodes: (jx 0..NT3x) x (jr 0..3NT3r) */
#define T0Q(ix,iy,iz) ((((size_t)(ix))*(2*NT+1)+((iy)+NT))*(NT+1)+(iz))
#define T02I(ix,iy,iz) ((((size_t)(ix))*(4*NT+1)+((iy)+2*NT))*(2*NT+1)+(iz))
static uint64_t fnv(const void *p,size_t n,uint64_t h){ const unsigned char *c=p; for(size_t i=0;i<n;i++){ h^=c[i]; h*=1099511628211ULL; } return h; }
static uint64_t thash=0;
static void build_T(const char *dir){
    NQ3=(NT3x+1)*(3*NT3r+1); size_t n0=(size_t)(NT+1)*(2*NT+1)*(NT+1), n2=(size_t)(NT+1)*(4*NT+1)*(2*NT+1);
    t0q=xmalloc(sizeof(float)*n0*NQ3); t02=xmalloc(sizeof(float)*n2*NQ3);
    char fn[600]; snprintf(fn,sizeof fn,"%s/Tnodes_M%d_NT%d_%d_%d_MT%d.bin",dir,M,NT,NT3x,NT3r,MT);
    FILE *f=fopen(fn,"rb"); int have=0;
    if(f){ int hd[6]; uint64_t ck=0; if(fread(hd,sizeof(int),6,f)==6 && hd[0]==M&&hd[1]==NT&&hd[2]==NT3x&&hd[3]==NT3r&&hd[4]==MT&&hd[5]==3
              && fread(t0q,sizeof(float),n0*NQ3,f)==n0*NQ3 && fread(t02,sizeof(float),n2*NQ3,f)==n2*NQ3 && fread(&ck,8,1,f)==1
              && ck==fnv(t02,sizeof(float)*n2*NQ3,fnv(t0q,sizeof(float)*n0*NQ3,1469598103934665603ULL))) have=1; fclose(f); }
    if(!have){ int fails=0; int ctq=M/NT, ctx=M/NT3x, ctr=M/NT3r; double t0=omp_get_wtime();
        #pragma omp parallel reduction(+:fails)
        { iv_init(); double O[3]={0,0,0};
          #pragma omp for schedule(dynamic,1) collapse(2)
          for(int ix=0;ix<=NT;ix++) for(int iy=-2*NT;iy<=2*NT;iy++) for(int iz=0;iz<=2*NT;iz++){
              double c[3]={pos(ix*ctq),pos(iy*ctq),pos(iz*ctq)}; int isq=(iy>=-NT&&iy<=NT&&iz<=NT);
              float *row2=t02+T02I(ix,iy,iz)*NQ3, *row0= isq? t0q+T0Q(ix,iy,iz)*NQ3 : NULL;
              for(int jx=0;jx<=NT3x;jx++) for(int jr=0;jr<=3*NT3r;jr++){ double p[3]={pos(jx*ctx),pos(jr*ctr),0.0}; float v=0;
                  double d2=(p[0]-c[0])*(p[0]-c[0])+(p[1]-c[1])*(p[1]-c[1])+c[2]*c[2], n3=p[0]*p[0]+p[1]*p[1], nc=c[0]*c[0]+c[1]*c[1]+c[2]*c[2];
                  if(ix<NT && jx<NT3x && d2<3.99 && n3<3.99 && nc<3.99){ I T={w3_T_lo(O,c,p,MT),0}; v=f_dn(w3_cbrt(T).lo); }
                  row2[jx*(3*NT3r+1)+jr]=v; if(isq) row0[jx*(3*NT3r+1)+jr]=v; } }
          fails+=iv_fail; }
        if(fails) die("undefined interval operation in the T tables");
        f=fopen(fn,"wb"); if(f){ int hd[6]={M,NT,NT3x,NT3r,MT,3}; uint64_t ck=fnv(t02,sizeof(float)*n2*NQ3,fnv(t0q,sizeof(float)*n0*NQ3,1469598103934665603ULL));
            fwrite(hd,sizeof(int),6,f); fwrite(t0q,sizeof(float),n0*NQ3,f); fwrite(t02,sizeof(float),n2*NQ3,f); fwrite(&ck,8,1,f); fclose(f); }
        fprintf(stderr,"T node tables computed in %.0f s\n",omp_get_wtime()-t0); }
    thash=fnv(t0q,sizeof(float)*n0*NQ3,1469598103934665603ULL); thash=fnv(t02,sizeof(float)*n2*NQ3,thash); }
/* Least value over each fine cell K_3 (out) and lower bound of the mean over the cell (outm) of the multilinear
   interpolation of the node values, for the fine cube with lower corner (fx, fy, fz) in coarse cells of the q grid.
   The interpolation is a lower bound of T^(1/3) on a node cell on which all 32 node values are positive (T^(1/3) is
   concave there); otherwise 0 is used.  A multilinear function has its least value on a box at a corner.  Its mean
   for a product measure is its value at the point of the coordinate means: the centre of the cube, the middle of the
   x3 cell, and rb = (2/3)(r1^3 - r0^3)/(r1^2 - r0^2) for the density r3.  mean T >= (mean T^(1/3))^3. */
static double *rb_lo,*rb_hi;    /* [ir] weight of the upper r3 node at rb, bounds */
static void T_min_cells(int which,int fx,int fy,int fz,float *out,float *outm,double *arr,unsigned char *flag){
    int nr=3*NT3r+1, cxn=fx/RTq, cyn=(fy>=0? fy/RTq : -((-fy+RTq-1)/RTq)), czn=fz/RTq;      /* node cell of the cube (floor division) */
    int limx=NT, ok=1; if(cxn>=limx) ok=0;
    const float *row[8]; if(ok) for(int c=0;c<8;c++){ int ix=cxn+(c&1), iy=cyn+((c>>1)&1), iz=czn+((c>>2)&1); row[c]= which==0? t0q+T0Q(ix,iy,iz)*NQ3 : t02+T02I(ix,iy,iz)*NQ3; }
    size_t nk3=(size_t)N3x*3*N3r; if(!ok){ for(size_t i=0;i<nk3;i++){ out[i]=0; outm[i]=0; } return; }
    for(int jx=0;jx<NT3x;jx++) for(int jr=0;jr<3*NT3r;jr++){ int g=1; for(int c=0;c<8&&g;c++) for(int e=0;e<4;e++){ if(!(row[c][(jx+(e&1))*nr+jr+(e>>1)]>0)){ g=0; break; } } flag[jx*3*NT3r+jr]=g; }
    for(size_t i=0;i<nk3;i++) out[i]=3e38f;
    for(int f=0;f<9;f++){ double w[8];                       /* f = 8: the centre of the cube */
        if(f<8){ int kx=fx+(f&1)-cxn*RTq, ky=fy+((f>>1)&1)-cyn*RTq, kz=fz+((f>>2)&1)-czn*RTq;       /* position in the node cell, 0..RTq */
            for(int c=0;c<8;c++){ double a=(c&1)? dn_div(kx,RTq):dn_div(RTq-kx,RTq), b=((c>>1)&1)? dn_div(ky,RTq):dn_div(RTq-ky,RTq), d=((c>>2)&1)? dn_div(kz,RTq):dn_div(RTq-kz,RTq); w[c]=dn_mul(dn_mul(a,b),d); } }
        else { int kx=2*(fx-cxn*RTq)+1, ky=2*(fy-cyn*RTq)+1, kz=2*(fz-czn*RTq)+1, R2=2*RTq;
            for(int c=0;c<8;c++){ double a=(c&1)? dn_div(kx,R2):dn_div(R2-kx,R2), b=((c>>1)&1)? dn_div(ky,R2):dn_div(R2-ky,R2), d=((c>>2)&1)? dn_div(kz,R2):dn_div(R2-kz,R2); w[c]=dn_mul(dn_mul(a,b),d); } }
        for(int j=0;j<NQ3;j++){ double s=0; for(int c=0;c<8;c++) s=dn_add(s,dn_mul(w[c],row[c][j])); arr[j]=s; }
        for(int i3=0;i3<N3x;i3++){ int jx=i3/RTx; for(int ir=0;ir<3*N3r;ir++){ int jr=ir/RTr; size_t k3=(size_t)i3*3*N3r+ir;
                if(!flag[jx*3*NT3r+jr]){ out[k3]=0; outm[k3]=0; continue; }
                if(f<8){ float *o=&out[k3];
                    for(int e=0;e<4;e++){ int ux=i3+(e&1)-jx*RTx, ur=ir+(e>>1)-jr*RTr;
                        double a0=dn_div(RTx-ux,RTx),a1=dn_div(ux,RTx),b0=dn_div(RTr-ur,RTr),b1=dn_div(ur,RTr);
                        double v=dn_add(dn_add(dn_mul(dn_mul(a0,b0),arr[jx*nr+jr]),dn_mul(dn_mul(a1,b0),arr[(jx+1)*nr+jr])),dn_add(dn_mul(dn_mul(a0,b1),arr[jx*nr+jr+1]),dn_mul(dn_mul(a1,b1),arr[(jx+1)*nr+jr+1])));
                        if(v<*o) *o=(float)v; } }
                else { int ux=2*(i3-jx*RTx)+1; double a1=dn_div(ux,2*RTx), a0=dn_div(2*RTx-ux,2*RTx);
                    double v0=dn_add(dn_mul(a0,arr[jx*nr+jr]),dn_mul(a1,arr[(jx+1)*nr+jr])), v1=dn_add(dn_mul(a0,arr[jx*nr+jr+1]),dn_mul(a1,arr[(jx+1)*nr+jr+1]));
                    double b0=dn_add(1.0,-rb_hi[ir]); if(b0<0) b0=0; outm[k3]=(float)dn_add(dn_mul(b0,v0),dn_mul(rb_lo[ir],v1)); } } } }
    /* 1e-9: the weights are those of the ideal grid k / M; the doubles pos(k) differ from it by less than 1e-15 */
    for(size_t i=0;i<nk3;i++){ double v=dn_add(out[i],-1e-9); out[i]= v>0? f_dn(dn_mul(dn_mul(v,v),v)) : 0; v=dn_add(outm[i],-1e-9); outm[i]= v>0? f_dn(dn_mul(dn_mul(v,v),v)) : 0; } }

/* ---------------------------------------------------------------- the cells -------------------------------------- */
typedef struct { double sum, dom; long cells, pos; } Part;
static double side_q_lo, side_x_lo;       /* lower bounds of all sides pos(k+cq)-pos(k) and pos(k+cx)-pos(k) */
static int tst_on=0,tst_iz2,tst_kq,tst_i,tst_ir,tst_hit; static double tst_out[20], tst_A[4];     /* test mode: one cell is reported */
static float **t0qmin;            /* [kq] -> array over K_3, NULL if K_q has no share in the unit ball */
static int nk3; static double TWO_PI_3_LO,TWO_PI_3_HI, FOURPI_LO;
/* upper bound of E max of uniform points in grid cells [lo, hi] (master units); cells of the coarse grid are equal or
   disjoint, the fine cell lies in one coarse cell */
static double emax_up(int nq,const int *lo,const int *hi,int f0,int f1){
    /* nq coarse cells (1 or 2), one fine cell [f0, f1] */
    int top=lo[0], cnt=1; if(nq==2){ if(lo[1]>top){ top=lo[1]; cnt=1; } else if(lo[1]==top) cnt=2; }
    if(f0>=top+cq) return up_mul(0.5,up_add(pos(f0),pos(f1)));                                       /* the fine cell is above */
    I a=ip(pos(top)); I h=isub(ip(pos(top+cq)),a);
    if(f1<=top){ I r= cnt==1? iadd(a,iscale(h,0.5)) : iadd(a,idiv(iscale(h,2.0),ip(3.0))); return r.hi; }   /* the fine cell is below */
    /* the fine cell lies in the top coarse cell: tau = x3 - a uniform in [t0, t1] */
    I t0=isub(ip(pos(f0)),a), t1=isub(ip(pos(f1)),a); if(t0.lo<0) t0.lo=0;
    if(cnt==1){ I e2=idiv(iadd(iadd(isqr(t0),imul(t0,t1)),isqr(t1)),ip(3.0)); I r=iadd(iadd(a,iscale(h,0.5)),idiv(e2,iscale(h,2.0))); return r.hi; }      /* a + h/2 + E tau^2/(2h) */
    I e3=iscale(imul(iadd(t0,t1),iadd(isqr(t0),isqr(t1))),0.25); I r=iadd(iadd(a,idiv(iscale(h,2.0),ip(3.0))),idiv(e3,iscale(isqr(h),3.0))); return r.hi; } /* a + 2h/3 + E tau^3/(3h^2) */

typedef struct { float *t02min,*t02bar; double *arr; unsigned char *flag; double *Abar,*Alo,*Ahi; } Work;
static float **t0qbar; static float *q_W0max;      /* [kq]: lower means of T(0,q,q3) over the cells K_3; largest WL(0,q) on K_q */
/* WL(c, q3) over K_c x K_3 (cube with first index ix, second coordinate in the coarse cell iy, least |z| cell kz):
   largest value, least value, upper bound of the mean (uniform in the cube and in x3, density r3) */
static inline void pair3(int ix,int iy,int kz,int i3,int ir,double *Wmax,double *Wmin,double *Wbar){
    int a=ir*cr-(iy+1)*cq, b=(ir+1)*cr-iy*cq;                  /* r3 - y_c ranges over [a, b] (master units) */
    int lo= a>=0? a : (b<=0? -b : 0), hi= (-a>b)? -a : b; lo/=cr; hi/=cr;       /* least and largest |r3 - y_c| in fine cells */
    if(ix>=N || lo>2*N3r){ *Wmax=0; *Wmin=0; *Wbar=0; return; }
    size_t n=JMX(ix,i3,lo,kz); double Mf=jfh[n], wm=jmax[n]; *Wmax=wm;
    double m= hi<=2*N3r? jfl[JMX(ix+1,i3+1,hi,kz+1)] : 0;
    int kc=2*ir+1-(2*iy+1)*R3r; if(kc<0) kc=-kc; double fc= kc<=4*N3r? jcen[JCN(ix,i3,kc,kz)] : 0;
    *Wmin=w3_cube_lo(m); double u=mean_up(m,Mf,fc,wr8[ir]); *Wbar= u<wm? u : wm; }
/* The rule for one cell C = K_q x K_2 x K_3 (README, section "cell rule"):
     A3 <= A^ and L3 >= L+ = max(L^, 0) on the domain;  A_lo <= A^ <= A_hi, l0 <= L+ <= l1 on C;  mean of A^ over C <= Abar,
     mean of L^ over C >= Lbar;  share of the domain in C >= p.  Phi(A, L) = G3(A) - G3(A + L) falls in A, rises in L, is
     convex in A and concave in L.  With s = [G3(A_hi + l0) - G3(A_hi + l1)] / (l1 - l0):
       Phi(A^, L+) >= Phi(A^, l0) + s (L+ - l0),
       mean over C of [domain] Phi >= p Phi(A~, l0) + s max(0, (Lbar - l0) - (1 - p)(l1 - l0)),   A~ = min(A_hi, A_lo + (Abar - A_lo)/p). */
static void do_part(int ix2,int iy2,Part *P,Work *W){
    P->sum=0; P->dom=0; P->cells=0; P->pos=0; int nr3=3*N3r;
    double s2=dn_mul(side_q_lo,side_q_lo), vol6=dn_mul(dn_mul(s2,s2),s2);                 /* lower bound of the volume of K_q x K_2 */
    for(int iz2=-N;iz2<2*N;iz2++){ if(tst_on && iz2!=tst_iz2) continue;
        int k2z=amin_of(iz2), ay2=amin_of(iy2);
        /* K_2 alone */
        double in2=ball_share_cube(ix2*cq,iy2*cq,iz2*cq,cq,1), out2=ball_share_cube(ix2*cq,iy2*cq,iz2*cq,cq,0);
        I cm2=capmean(ix2*cq,(ix2+1)*cq), c2lo=cap_pt((ix2+1)*cq), c2hi=cap_pt(ix2*cq);
        /* WL(0,q2), WR(0,q2;x3): corner values */
        int ayc[2]={iy2<0?-iy2:iy2,(iy2+1)<0?-(iy2+1):(iy2+1)}, azc[2]={iz2<0?-iz2:iz2,(iz2+1)<0?-(iz2+1):(iz2+1)}; int sc[4]; for(int u=0;u<2;u++) for(int v=0;v<2;v++) sc[u*2+v]=SYM(ayc[u],azc[v]);
        int s2min=SYM(ay2,k2z), s2max=SYM(ayc[0]>ayc[1]?ayc[0]:ayc[1],azc[0]>azc[1]?azc[0]:azc[1]);
        double j0mean=0,j0max=0,j0A_hi=0,j0A_lo=0;        /* WL(0,q2): lower mean, largest; for A: value at (x2 hi, least distance) above, at (x2 lo, largest distance) below */
        if(ix2<N){ double sum=0,mn=1e30; for(int e=0;e<2;e++) for(int c=0;c<4;c++){ double f=wl0lo[WL0(ix2+e,sc[c])]; sum=dn_add(sum,f); if(f<mn) mn=f; }
            j0mean=cube_of_mean(sum,8,mn); j0max=wl0hi[WL0(ix2,s2min)]; j0A_hi=wl0hi[WL0(ix2+1,s2min)]; j0A_lo=w3_cube_lo(wl0lo[WL0(ix2,s2max)]); }
        double j0p[N3x],j0pmin[N3x],s23mean[N3x],s23max[N3x],s23min[N3x];
        for(int i=0;i<N3x;i++){ double sum=0,mn=1e30,mn0=1e30; for(int e=0;e<2;e++) for(int g=0;g<2;g++) for(int c=0;c<4;c++){ double f=wr0lo[WR0(ix2+e,sc[c],i+g)]; sum=dn_add(sum,f); if(f<mn) mn=f; if(g==0 && f<mn0) mn0=f; }
            j0p[i]=cube_of_mean(sum,16,mn); j0pmin[i]=w3_cube_lo(mn0);
            s23mean[i]=s_mean_up(ix2*cq,(ix2+1)*cq,i*cx,(i+1)*cx); s23max[i]=s_max(ix2*cq,(ix2+1)*cq,(i+1)*cx);
            s23min[i]=fmin(w3_slab_point(pos(ix2*cq),pos(i*cx)).lo,w3_slab_point(pos((ix2+1)*cq),pos(i*cx)).lo); }
        /* T(0,q2,q3) on the cells K_3 */
        if(ix2<N) T_min_cells(1,ix2,iy2,k2z,W->t02min,W->t02bar,W->arr,W->flag); else { memset(W->t02min,0,sizeof(float)*nk3); memset(W->t02bar,0,sizeof(float)*nk3); }
        for(int ixq=0;ixq<N;ixq++){
            double po= ix2>ixq? 1.0 : (ix2==ixq? 0.5 : 0.0);
            for(int iyq=-N;iyq<N;iyq++) for(int izq=0;izq<N;izq++){ int kq=KQ(ixq,iyq,izq); if(!t0qmin[kq]) continue; if(tst_on && kq!=tst_kq) continue;
                double cq0=up_add(1.0,-q_inp[kq]);                               /* share of K_q outside the ball, upper bound */
                int dxc=ix2-ixq, dyc=iy2-iyq, dzc=iz2-izq; int adx=dxc<0?-dxc:dxc, ady=dyc<0?-dyc:dyc, adz=dzc<0?-dzc:dzc;
                double pb= (adx<=2*N+1&&ady<=2*N+1&&adz<=2*N+1)? pqq_in[PQQ(adx,ady,adz)] : 0;
                double ca=up_add(up_add(cq0,up_add(1.0,-in2)),up_add(1.0,-po)), cb=up_add(up_add(cq0,up_add(1.0,-out2)),up_add(1.0,-pb));   /* complements of the two cases for q2 */
                if(ca>=1.0 && cb>=1.0) continue;
                /* ---- A^ on K_q x K_2 x (x3 cell):
                   A^ = 2pi/3 + P(q) + [cap(x2) - max(WL(0,q2), WL(q,q2))] + V(min(m_1,1)) + layer2(q, m_2) + [s(x2,x3) - max(WR(0,q2;x3), WR(q,q2;x3))] ---- */
                const St *Pq=&q_P[kq];
                int near=(ady<NB&&adz<NB), far=(ady+1<NA&&adz+1<NA);            /* offsets within the tables */
                int sqmin= SYM(ady>0?ady-1:0,adz>0?adz-1:0), sqmax= far? SYM(ady+1,adz+1) : 0, clos=(ady-1<NA&&adz-1<NA);
                double jqmean=0, jqA_hi=0, jqA_lo=0;
                if(ix2<N){ if(near) jqmean=jqm[JQM(ixq,ix2,SYM(ady,adz))].mean; if(clos) jqA_hi=wlqhi[WLQ(ixq,ix2+1,sqmin)]; if(far) jqA_lo=w3_cube_lo(wlqlo[WLQ(ixq+1,ix2,sqmax)]); }
                double p2mean=up_add(cm2.hi,-fmax(j0mean,jqmean)); if(p2mean<0) p2mean=0;
                double p2min=fmax(0.0,dn_add(c2lo.lo,-fmax(j0A_hi,jqA_hi))), p2max=up_add(c2hi.hi,-fmax(j0A_lo,jqA_lo)); if(p2max<0) p2max=0;
                double base_mean=up_add(up_add(TWO_PI_3_HI,Pq->mean),p2mean), base_lo=dn_add(dn_add(TWO_PI_3_LO,Pq->min),p2min), base_hi=up_add(up_add(TWO_PI_3_HI,Pq->max),p2max);
                int clo[2]={ixq*cq,ix2*cq}, chi[2]={(ixq+1)*cq,(ix2+1)*cq};
                for(int i=0;i<N3x;i++){ int f0=i*cx, f1=(i+1)*cx;
                    /* layer 1 */
                    int mlo=clo[0]>clo[1]?clo[0]:clo[1]; if(f0>mlo) mlo=f0; int mhi=chi[0]>chi[1]?chi[0]:chi[1]; if(f1>mhi) mhi=f1;
                    I vlo=w3_V(ip(pos(mlo))), vhi=w3_V(ip(pos(mhi)));
                    double l1mean; { int dom=-1;       /* one cell above all others: exact mean */
                        if(clo[0]>=chi[1]&&clo[0]>=f1) dom=0; else if(clo[1]>=chi[0]&&clo[1]>=f1) dom=1; else if(f0>=chi[0]&&f0>=chi[1]) dom=2;
                        if(dom==0) l1mean=Vmean(clo[0],chi[0]).hi; else if(dom==1) l1mean=Vmean(clo[1],chi[1]).hi; else if(dom==2) l1mean=Vmean(f0,f1).hi;
                        else { double em=emax_up(2,clo,chi,f0,f1); l1mean=w3_V(ip(em)).hi; } if(l1mean>vhi.hi) l1mean=vhi.hi; }
                    /* layer 2: m_2 = max(x2, x3) */
                    const St *L2;
                    if(clo[1]>=f1) L2=&q_L2c[(size_t)kq*2*N+ix2]; else if(f0>=chi[1]) L2=&q_L2f[(size_t)kq*N3x+i]; else L2=&q_L2n[(size_t)kq*(2*N+1)+ix2+1];   /* overlap: m_2 <= x2_hi, layer 2 rises in m */
                    int hlo= ix2*R3x>i? ix2*R3x : i; double l2min=q_L2min[(size_t)kq*(2*N3x+1)+hlo];                 /* m_2 >= max(x2_lo, x3_lo) */
                    /* layer 3 */
                    double jp=j0p[i]; if(near){ double v=jqp[JQP(ixq,ix2,SYM(ady,adz),i)]; if(v>jp) jp=v; }
                    double l3mean=up_add(s23mean[i],-jp); if(l3mean<0) l3mean=0;
                    double l3max=up_add(s23max[i],-j0pmin[i]); if(l3max<0) l3max=0;
                    double wu=wr0up[WR0U(ix2,s2min,i+1)]; if(clos){ double v=wrqup[WRQU(ixq,ix2,sqmin,i+1)]; if(v>wu) wu=v; }
                    double l3min=fmax(0.0,dn_add(s23min[i],-wu));
                    if(DAMAGE==4) l3mean=0;
                    W->Abar[i]=up_add(up_add(base_mean,l1mean),up_add(L2->mean,l3mean));
                    if(tst_on && i==tst_i){ tst_A[0]=base_mean; tst_A[1]=l1mean; tst_A[2]=L2->mean; tst_A[3]=l3mean; }
                    W->Alo[i]=dn_add(dn_add(base_lo,vlo.lo),dn_add(l2min,l3min));
                    W->Ahi[i]=up_add(up_add(base_hi,vhi.hi),up_add(L2->max,l3max)); if(W->Abar[i]>W->Ahi[i]) W->Abar[i]=W->Ahi[i]; }
                /* ---- the cells K_3 ---- */
                const float *tq=t0qmin[kq], *tqb=t0qbar[kq], *t2=W->t02min, *t2b=W->t02bar; int kqz=izq; double w0q=q_W0max[kq];
                /* range of r3 cells that can meet B(0) u B(q) u B(q2) */
                double rtop=1.0; { double a=pos((iyq+1)*cq)+1.0, b=pos((iy2+1)*cq)+1.0; if(a>rtop) rtop=a; if(b>rtop) rtop=b; } int irmax=(int)ceil(rtop*N3r)+1; if(irmax>nr3) irmax=nr3;
                double psum=0, dsum=0; long nc=0,np=0;
                for(int i=0;i<N3x;i++){
                    double o3q, o32; { int a=ixq*cq, f0=i*cx; if(f0>=a+cq) o3q=1; else if(f0+cx<=a) o3q=0; else o3q=dn_add(dn_div((double)(2*(f0-a)+cx),(double)(2*cq)),-1e-12); }
                    { int a=ix2*cq, f0=i*cx; if(f0>=a+cq) o32=1; else if(f0+cx<=a) o32=0; else o32=dn_add(dn_div((double)(2*(f0-a)+cx),(double)(2*cq)),-1e-12); }
                    double co3q=up_add(1.0,-o3q), co32=up_add(1.0,-o32); double Abar=W->Abar[i], Alo=W->Alo[i], Ahi=W->Ahi[i], dA=up_add(Abar,-Alo); if(dA<0) dA=0;
                    for(int ir=0;ir<irmax;ir++){ int k3=i*nr3+ir; nc++;
                        double rfac=up_div(pos((ir+1)*cr),dn_mul(0.5,dn_add(pos(ir*cr),pos((ir+1)*cr))));          /* r_hi / (mean of r3) <= r_hi / midpoint */
                        size_t iq=c3idx(ixq,iyq,kqz,i,ir), i2=c3idx(ix2,iy2,k2z,i,ir);
                        double nq_in=fmin(1.0,up_mul(rfac,up_add(1.0,-c3_in[iq]))), nq_out=fmin(1.0,up_mul(rfac,up_add(1.0,-c3_out[iq]))), n2_in=fmin(1.0,up_mul(rfac,up_add(1.0,-c3_in[i2])));
                        double n0_in=in3c[k3], n0_out=out3c[k3];
                        double ya1=up_add(up_add(n0_in,co3q),co32), ya2=up_add(up_add(n0_out,nq_in),co32), yb=up_add(up_add(n0_out,nq_out),n2_in);
                        double p=0; double t;
                        #define ADDP(cx_,cy_) t=dn_add(1.0,-up_add(cx_,cy_)); if(t>0) p=dn_add(p,t);
                        ADDP(ca,ya1) ADDP(ca,ya2) ADDP(ca,yb) ADDP(cb,ya1) ADDP(cb,ya2) ADDP(cb,yb)
                        if(DAMAGE==2){ p=0; ADDP(up_add(ca,-cq0),ya1) ADDP(up_add(ca,-cq0),ya2) ADDP(up_add(ca,-cq0),yb) ADDP(up_add(cb,-cq0),ya1) ADDP(up_add(cb,-cq0),ya2) ADDP(up_add(cb,-cq0),yb) }   /* the ball condition for q left out */
                        if(p>1) p=1; double L0=0,L1=0,Lbar=0,At=0,val=0,Jq=0,J2=0,Jqn,Jqb,J2n,J2b;
                        if(p>0 || (tst_on && i==tst_i && ir==tst_ir)){ if(p>0) dsum=dn_add(dsum,dn_mul(m3[ir],p));
                            pair3(ixq,iyq,kqz,i,ir,&Jq,&Jqn,&Jqb); pair3(ix2,iy2,k2z,i,ir,&J2,&J2n,&J2b);
                            if(DAMAGE==1){ Jqb=Jqn; J2b=J2n; }                 /* least values in place of upper means */
                            L0=dn_add(dn_add(dn_add(DAMAGE==3? n0max[k3] : n0min[k3],-Jq),-J2),dn_add(tq[k3],t2[k3])); if(L0<0) L0=0;
                            Lbar=dn_add(dn_add(dn_add(n0bar[k3],-Jqb),-J2b),dn_add(tqb[k3],t2b[k3]));
                            /* upper end: WL(c,q3) - T(0,c,q3) >= max(0, WL(c,q3) - WL(0,q3), WL(c,q3) - WL(0,c)) */
                            double w03=w03max[k3], eq=dn_add(Jqn,-fmin(w03,w0q)), e2=dn_add(J2n,-fmin(w03,j0max)); if(eq<0) eq=0; if(e2<0) e2=0;
                            L1=up_add(up_add(n0max[k3],-eq),-e2); if(L1<L0) L1=L0;
                            if(p>0){ At=up_add(Alo,up_div(dA,p)); if(At>Ahi) At=Ahi;
                                if(L0>0){ val=dn_mul(p,dn_add(w3_Glo(At),-w3_Ghi(dn_add(At,L0)))); if(val<0) val=0; }
                                if(Lbar>L0 && L1>L0){ double u=dn_add(dn_add(Lbar,-L0),-up_mul(up_add(1.0,-p),up_add(L1,-L0)));
                                    if(u>0){ double num=dn_add(w3_Glo(up_add(Ahi,L0)),-w3_Ghi(dn_add(Ahi,L1))); if(num>0) val=dn_add(val,dn_mul(dn_div(num,up_add(L1,-L0)),u)); } }
                                if(DAMAGE==5) val*=1.5;
                                if(val>0){ psum=dn_add(psum,dn_mul(m3[ir],val)); np++; } } }
                        if(tst_on && i==tst_i && ir==tst_ir){ tst_hit=1; tst_out[0]=p; tst_out[1]=Abar; tst_out[2]=Alo; tst_out[3]=Ahi; tst_out[4]=L0; tst_out[5]=At; tst_out[6]=val;
                            tst_out[7]=n0min[k3]; tst_out[8]=Jq; tst_out[9]=J2; tst_out[10]=tq[k3]; tst_out[11]=t2[k3]; for(int u=0;u<4;u++) tst_out[12+u]=tst_A[u]; tst_out[16]=Lbar; tst_out[17]=L1; } } }
                P->sum=dn_add(P->sum,psum); P->dom=dn_add(P->dom,dsum); P->cells+=nc; P->pos+=np; } } }
    /* factor 4 pi * (volume of K_q x K_2) * (side of the x3 cell) */
    double fac=dn_mul(dn_mul(FOURPI_LO,vol6),side_x_lo); P->sum=dn_mul(P->sum,fac); P->dom=dn_mul(P->dom,fac); }

static void round_selftest(void){ volatile double a=1.0,b=1e-30; fesetround(FE_DOWNWARD); volatile double c=a+b, d=-((-a)-b); volatile float g=(float)(volatile double)0.1; volatile double e=a/3.0;
    if(!(c==1.0 && d>1.0 && (double)g<0.1 && e*3.0<1.0)) die("the rounding guard: this build does not round as required (use -frounding-math -ffp-contract=off)"); }
int main(int argc,char **argv){
    if(argc<8){ fprintf(stderr,"usage: w3cert N N3x N3r M NT NT3x NT3r\n"); return 1; }
    N=atoi(argv[1]); N3x=atoi(argv[2]); N3r=atoi(argv[3]); M=atoi(argv[4]); NT=atoi(argv[5]); NT3x=atoi(argv[6]); NT3r=atoi(argv[7]);
    if(getenv("MT")) MT=atoi(getenv("MT"));
    if(N<2||N3x%N||N3r%N3x||M%(2*N3r)||N%NT||N3x%NT3x||N3r%NT3r||M>W3_MMAX||M%MT||MT<4) die("need N | N3x | N3r, 2 N3r | M <= 256, NT | N, NT3x | N3x, NT3r | N3r, MT | M");
    cq=M/N; cx=M/N3x; cr=M/N3r; R3x=N3x/N; R3r=N3r/N; RTq=N/NT; RTx=N3x/NT3x; RTr=N3r/NT3r; nk3=N3x*3*N3r;
    round_selftest(); iv_init();
    side_q_lo=1; side_x_lo=1;
    for(int k=-2*M;k<3*M;k+=cq){ double t=dn_add(pos(k+cq),-pos(k)); if(t<side_q_lo) side_q_lo=t; }
    for(int k=0;k<M;k+=cx){ double t=dn_add(pos(k+cx),-pos(k)); if(t<side_x_lo) side_x_lo=t; }
    if(!(side_q_lo>0.999999/N && side_x_lo>0.999999/N3x)) die("cell sides");
    TWO_PI_3_LO=dn_div(dn_mul(2.0,IPI.lo),3.0); TWO_PI_3_HI=up_div(up_mul(2.0,IPI.hi),3.0); FOURPI_LO=dn_mul(4.0,IPI.lo);
    double t0=omp_get_wtime();
    w3_G3_build(16384,24); build_pair_nodes(); fprintf(stderr,"pair nodes %.0f s\n",omp_get_wtime()-t0);
    build_q_stats(); build_pair_stats(); fprintf(stderr,"pair statistics %.0f s\n",omp_get_wtime()-t0);
    build_L_tables(); build_shares(); fprintf(stderr,"L tables and shares %.0f s\n",omp_get_wtime()-t0);
    build_T(getenv("TDIR")?getenv("TDIR"):"."); fprintf(stderr,"T nodes %.0f s\n",omp_get_wtime()-t0);
    /* T(0,q,q3) on the fine cells, for every K_q with a share in the ball */
    t0qmin=xmalloc(sizeof(float*)*NKQ); t0qbar=xmalloc(sizeof(float*)*NKQ); q_W0max=xmalloc(sizeof(float)*NKQ);
    rb_lo=xmalloc(sizeof(double)*3*N3r); rb_hi=xmalloc(sizeof(double)*3*N3r);
    for(int ir=0;ir<3*N3r;ir++){ int jr=ir/RTr; I rho=idiv(iscale(ip(3.0*ir*ir+3.0*ir+1.0),2.0),ip(3.0*(2.0*ir+1.0)));      /* rb in fine cells: (2/3)(3 ir^2 + 3 ir + 1)/(2 ir + 1) */
        I b=idiv(isub(rho,ip((double)jr*RTr)),ip((double)RTr)); rb_lo[ir]=fmax(0.0,b.lo-1e-12); rb_hi[ir]=fmin(1.0,b.hi+1e-12); }
    #pragma omp parallel
    { iv_init(); double *arr=xmalloc(sizeof(double)*NQ3); unsigned char *flag=xmalloc(NT3x*3*NT3r);
      #pragma omp for schedule(dynamic,8)
      for(int k=0;k<NKQ;k++){ int iz=k%N, iy=(k/N)%(2*N)-N, ix=k/(2*N*N); t0qmin[k]=NULL; t0qbar[k]=NULL; q_W0max[k]=wl0hi[WL0(ix,SYM(amin_of(iy),iz))]; if(!(q_inp[k]>0)) continue;
          t0qmin[k]=xmalloc(sizeof(float)*nk3); t0qbar[k]=xmalloc(sizeof(float)*nk3); T_min_cells(0,ix,iy,iz,t0qmin[k],t0qbar[k],arr,flag); }
      free(arr); free(flag); }
    fprintf(stderr,"tables ready %.0f s\n",omp_get_wtime()-t0);
    if(DAMAGE && !getenv("TEST")) die("a damaged build runs in test mode only");
    if(getenv("TEST")){ /* test mode: the bounds of random cells, one line each, for the check against random points (w3cellchk) */
        int nt=atoi(getenv("TEST")); unsigned long sd=getenv("SEED")?strtoul(getenv("SEED"),0,10):1; sd=sd*2654435761UL+88172645463325252UL;
        #define RND() (sd^=sd<<13, sd^=sd>>7, sd^=sd<<17, (sd>>11)*(1.0/9007199254740992.0))
        Work W; W.t02min=xmalloc(sizeof(float)*nk3); W.t02bar=xmalloc(sizeof(float)*nk3); W.arr=xmalloc(sizeof(double)*NQ3); W.flag=xmalloc(NT3x*3*NT3r); W.Abar=xmalloc(sizeof(double)*N3x*3); W.Alo=W.Abar+N3x; W.Ahi=W.Abar+2*N3x;
        printf("grid %d %d %d\n",N,N3x,N3r); tst_on=1;
        for(int n=0;n<nt;){ double q[3],q2[3],x3,r3;       /* a random point of the domain (floating point; only the choice of the cell depends on it) */
            q[0]=RND(); q[1]=2*RND()-1; q[2]=RND(); if(q[0]*q[0]+q[1]*q[1]+q[2]*q[2]>1) continue;
            q2[0]=2*RND(); q2[1]=4*RND()-2; q2[2]=3*RND()-1; x3=RND(); r3=3*sqrt(RND());
            double n20=q2[0]*q2[0]+q2[1]*q2[1]+q2[2]*q2[2], n2q=(q2[0]-q[0])*(q2[0]-q[0])+(q2[1]-q[1])*(q2[1]-q[1])+(q2[2]-q[2])*(q2[2]-q[2]);
            int a2= n20<=1 && q2[0]>q[0], b2= n20>1 && n2q<=1; if(!a2&&!b2) continue;
            double n30=x3*x3+r3*r3, n3q=(x3-q[0])*(x3-q[0])+(r3-q[1])*(r3-q[1])+q[2]*q[2], n32=(x3-q2[0])*(x3-q2[0])+(r3-q2[1])*(r3-q2[1])+q2[2]*q2[2];
            int in3= (n30<=1 && x3>q[0] && x3>q2[0]) || (n30>1 && n3q<=1 && x3>q2[0]) || (n30>1 && n3q>1 && n32<=1); if(!in3) continue;
            int ixq=(int)floor(q[0]*N), iyq=(int)floor(q[1]*N), izq=(int)floor(q[2]*N), ix2=(int)floor(q2[0]*N), iy2=(int)floor(q2[1]*N), iz2=(int)floor(q2[2]*N);
            tst_kq=KQ(ixq,iyq,izq); tst_iz2=iz2; tst_i=(int)floor(x3*N3x); tst_ir=(int)floor(r3*N3r); tst_hit=0; for(int k=0;k<20;k++) tst_out[k]=0; Part P; do_part(ix2,iy2,&P,&W);
            printf("cell %d %d %d  %d %d %d  %d %d  hit %d  p %.9g Abar %.9g Alo %.9g Ahi %.9g L %.9g At %.9g val %.9g",ixq,iyq,izq,ix2,iy2,iz2,tst_i,tst_ir,tst_hit,tst_out[0],tst_out[1],tst_out[2],tst_out[3],tst_out[4],tst_out[5],tst_out[6]);
            printf(" parts"); for(int k=7;k<18;k++) printf(" %.7g",tst_out[k]); printf("\n"); n++; }
        if(iv_fail) die("undefined interval operation in the test"); return 0; }
    /* identity of the run */
    uint64_t id=fnv(VERSION,strlen(VERSION),1469598103934665603ULL); int prm[8]={N,N3x,N3r,M,NT,NT3x,NT3r,MT}; id=fnv(prm,sizeof prm,id); id=fnv(&thash,8,id);
    #define HF(p,n) id=fnv(p,sizeof(*(p))*(size_t)(n),id)
    { size_t nj=(size_t)(N+1)*(N3x+1)*(2*N3r+1)*(2*N+1), n3=(size_t)N3x*3*N3r;
      HF(wl0lo,(size_t)(N+1)*NS); HF(wl0hi,(size_t)(N+1)*NS); HF(wr0lo,(size_t)(2*N+1)*NS*(2*N3x+1)); HF(wlqlo,(size_t)(N+1)*(N+1)*NS); HF(wlqhi,(size_t)(N+1)*(N+1)*NS);
      HF(wrqlo,(size_t)(N+1)*(2*N+1)*NS*(N3x+1)); HF(wr0up,(size_t)(2*N)*NS*(2*N3x+1)); HF(wrqup,(size_t)N*(2*N)*NS*(N3x+1));
      HF(q_inp,NKQ); HF(q_P,NKQ); HF(q_L2c,(size_t)NKQ*2*N); HF(q_L2f,(size_t)NKQ*N3x); HF(q_L2n,(size_t)NKQ*(2*N+1)); HF(q_L2min,(size_t)NKQ*(2*N3x+1)); HF(q_W0max,NKQ);
      HF(jqm,(size_t)N*N*NSB); HF(jqp,(size_t)N*2*N*NSB*N3x); HF(jmax,nj); HF(jfh,nj); HF(jfl,nj); HF(jcen,(size_t)N*N3x*(4*N3r+1)*(2*N));
      HF(n0min,n3); HF(n0max,n3); HF(n0bar,n3); HF(w03max,n3); HF(in3c,n3); HF(out3c,n3); HF(m3,3*N3r); HF(wr8,3*N3r); HF(rb_lo,3*N3r); HF(rb_hi,3*N3r);
      HF(pqq_in,(size_t)(2*N+2)*(2*N+2)*(2*N+2)); HF(c3_in,(size_t)NDX*NDY*2*N); HF(c3_out,(size_t)NDX*NDY*2*N); HF(W3_GLO,W3_JG+1); HF(W3_GHI,W3_JG+1); }
    int nparts=2*N*4*N; Part *res=xmalloc(sizeof(Part)*nparts); char *done=calloc(nparts,1);
    int pa=0,pb=nparts; if(getenv("PARTS")) sscanf(getenv("PARTS"),"%d:%d",&pa,&pb); if(pa<0) pa=0; if(pb>nparts) pb=nparts;
    const char *logn=getenv("LOG"); FILE *lg=NULL; int taken=0;
    if(logn){ lg=fopen(logn,"r"); if(lg){ char line[400]; while(fgets(line,sizeof line,lg)){ int pn; unsigned long long lid; double s,d; long c,p;
                  if(sscanf(line,"part %d %llx %la %la %ld %ld",&pn,&lid,&s,&d,&c,&p)==6){ if(lid!=id) continue; if(pn<0||pn>=nparts) die("bad line in the progress file"); if(done[pn]) die("a part twice in the progress file");
                      res[pn].sum=s; res[pn].dom=d; res[pn].cells=c; res[pn].pos=p; done[pn]=1; taken++; } } fclose(lg); }
        lg=fopen(logn,"a"); if(!lg) die("cannot open the progress file"); }
    printf("%s  N %d N3x %d N3r %d M %d NT %d %d %d MT %d  identity %016llx  parts %d (taken over %d)\n",VERSION,N,N3x,N3r,M,NT,NT3x,NT3r,MT,(unsigned long long)id,nparts,taken); fflush(stdout);
    long amb=0;
    #pragma omp parallel reduction(+:amb)
    { iv_init(); Work W; W.t02min=xmalloc(sizeof(float)*nk3); W.t02bar=xmalloc(sizeof(float)*nk3); W.arr=xmalloc(sizeof(double)*NQ3); W.flag=xmalloc(NT3x*3*NT3r); W.Abar=xmalloc(sizeof(double)*N3x*3); W.Alo=W.Abar+N3x; W.Ahi=W.Abar+2*N3x;
      #pragma omp for schedule(dynamic,1)
      for(int pn=pa;pn<pb;pn++){ if(done[pn]) continue; int ix2=pn/(4*N), iy2=pn%(4*N)-2*N; Part P; do_part(ix2,iy2,&P,&W);
          if(fegetround()!=FE_DOWNWARD || iv_fail) die("rounding mode or undefined interval operation in the loop (the part is not written)");
          #pragma omp critical
          { res[pn]=P; done[pn]=1; if(lg){ fprintf(lg,"part %d %016llx %a %a %ld %ld\n",pn,(unsigned long long)id,P.sum,P.dom,P.cells,P.pos); fflush(lg); } } }
      amb+=w3_amb; }
    if(lg) fclose(lg);
    double tot=0,dom=0; long cells=0,posc=0; int nd=0; for(int pn=0;pn<nparts;pn++) if(done[pn]){ tot=dn_add(tot,res[pn].sum); dom=dn_add(dom,res[pn].dom); cells+=res[pn].cells; posc+=res[pn].pos; nd++; }
    printf("parts done %d of %d, cells %ld, cells with a positive bound %ld, lens calls without a decision %ld\n",nd,nparts,cells,posc,amb);
    printf("measure of the domain covered (lower bound) %.6f\n",dom);
    if(nd==nparts) printf("CERTIFIED Gain_3 >= %.10f\n",tot); else printf("PARTIAL sum over the finished parts %.10f (not a result for the whole integral unless all parts are done; it is a valid lower bound of Gain_3 all the same)\n",tot);
    printf("time %.0f s\n",omp_get_wtime()-t0); return 0; }
