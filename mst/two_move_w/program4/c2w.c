/* c2w.c: a second-order lower bound of Gain_W (rule W of PROOF_W.md), written from PROOF_W.md (sections 2 to 7)
   and PROOF_D.md (Lemmas V, S, I-type slice rules, T, R, B and section 9) only.

   Gain_W = 4 pi Int rho_q f(p) dp over D_W,  p = (x_q, rho_q, x2, y2, z2), z2 >= 0,
   f = G(c_W) - G(c_W + L),
   c_W = 4 pi/3 - J0(x_q, rho_q) + slab(x_q, x2) - J2(x_q, rho_q, x2) + max(0, V(x2) - V(x_q)),
   L   = cap(x2) - I0 - (Jq - T3),   0 <= Jq - T3 <= cap(x_q) - J0(x_q, rho_q).

   Mesh: cells of side h = HM/2^HK in all five variables, centres at odd multiples of h/2.  On a cell the program
   forms linear bounds  c <= C + a.d,  L >= Lam_k + b_k.d  (k = A, B0, B) from secant bounds of cube roots of
   volumes at mesh nodes (Lemma S), and integrates with the cell rule (Lemma R).  Lemma S is used on each side of
   the cell centre separately, so every cell is cut once at its centre and the forms are built per box.  Boxes cut by
   the boundary of the domain can be split further in (x_q, rho_q, x2, y2) (up to depth DMAX, while the estimated
   loss is above LTOL); a box Q x [z0, z1] inside the domain gets the cell rule, and the rest of a leaf gets
   (lower bound of f on the band) x (lower bound of the rho-weighted measure of its allowed part).

   All arithmetic that enters the result is interval arithmetic of iv.h (rounding mode FE_DOWNWARD, upper ends by
   negation).  Floating point guesses (supports, node positions, choice of branch) do not affect validity.

   usage: c2w HM HK [DMAX=2]      env: TEST=1..5, MUT=n (deliberate errors), NT3S, NT3Y, NPJ, XD, LTOL, SEED, NTEST, NEAR
   compile: gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o c2w c2w.c -lm */
#include "iv.h"
#include <omp.h>
#include <string.h>
#include <stdint.h>

static int MUT=0, TEST=0;
static double h, eta; static int NX, DMAX=2;
static int NPJ=24, NT3S=10, NT3Y=16, XD=3; static double LTOL=1e-12;
static int LY, AY, LT;
static int anyfail=0;

static inline double xn(int i){ return (2*i+1)*eta; }            /* exact: odd multiple of h/2 */
static inline double sq_dn(double v){ return v>0? sqrt(v):0; }
static inline double sq_up(double v){ return v>0? nextafter(sqrt(v),INFINITY):0; }
static double cbrt_dn(double v){ if(!(v>0)) return 0; double y=cbrt(v); for(;;){ if(up_mul(up_mul(y,y),y)<=v) return y; y=nextafter(y,0); } }
static double cbrt_up(double v){ if(!(v>0)) return 0; double y=cbrt(v); for(;;){ if(dn_mul(dn_mul(y,y),y)>=v) return y; y=nextafter(y,INFINITY); } }

/* ================= lens area of two discs ================= */
static I lens2(double a, double b, double d){          /* exact doubles a, b, d >= 0: enclosure */
    if(a<=0 || b<=0) return ip(0.0);
    if(d>=up_add(a,b)) return ip(0.0);                  /* d >= a + b for certain: disjoint */
    double m=fmin(a,b), mx=fmax(a,b);
    I full=imul(IPI,isqr(ip(m)));
    if(d<=dn_add(mx,-m)) return full;                   /* d <= |a - b| for certain: the smaller disc */
    I A=ip(a), B=ip(b), D=ip(d);
    I c1=idiv(iadd(isqr(D), isub(isqr(A),isqr(B))), imul(ip(2.0),imul(D,A)));
    I c2=idiv(iadd(isqr(D), isub(isqr(B),isqr(A))), imul(ip(2.0),imul(D,B)));
    I K=imul(imul(isub(iadd(A,B),D), iadd(D,isub(A,B))), imul(iadd(D,isub(B,A)), iadd(D,iadd(A,B))));
    if(K.lo<0) K.lo=0;
    I r=isub(iadd(imul(isqr(A),iacos(c1)), imul(isqr(B),iacos(c2))), iscale(isqrt(K),0.5));
    if(r.lo<0) r.lo=0; if(r.hi>full.hi) r.hi=full.hi; if(r.lo>r.hi) r.lo=r.hi;
    /* the two thin gaps where rounding does not decide the case: the area is 0 or the formula value, resp. the
       formula value or the smaller disc */
    if(d>=dn_add(a,b)){ r.lo=0; if(r.hi<0) r.hi=0; }
    if(d<=up_add(mx,-m)){ r.hi=full.hi; if(r.lo>full.lo) r.lo=full.lo; }
    return r;
}
static double lensf(double a,double b,double d){       /* floating point, for guesses and for the reference values */
    if(a<=0||b<=0) return 0; if(d>=a+b) return 0; double m=a<b?a:b; if(d<=fabs(a-b)) return M_PI*m*m;
    double c1=(d*d+a*a-b*b)/(2*d*a), c2=(d*d+b*b-a*a)/(2*d*b);
    if(c1>1)c1=1; if(c1<-1)c1=-1; if(c2>1)c2=1; if(c2<-1)c2=-1;
    double K=(a+b-d)*(d+a-b)*(d+b-a)*(d+a+b); if(K<0)K=0;
    return a*a*acos(c1)+b*b*acos(c2)-0.5*sqrt(K);
}
static double areaf(double s,double x1,double x2,double d){ double u=1-(s-x1)*(s-x1), v=1-(s-x2)*(s-x2); if(u<=0||v<=0) return 0; return lensf(sqrt(u),sqrt(v),d); }
/* enclosure of the slice area at the exact double s, for a distance in [dlo, dhi] */
static void area_enc(double s,double x1,double x2,double dlo,double dhi,double *lo,double *hi){
    I u=isub(ip(1.0),isqr(isub(ip(s),ip(x1)))), v=isub(ip(1.0),isqr(isub(ip(s),ip(x2))));
    if(u.hi<=0||v.hi<=0){ *lo=*hi=0; return; }
    double a1=sq_dn(u.lo), a2=sq_up(u.hi), b1=sq_dn(v.lo), b2=sq_up(v.hi);
    *lo=(a1>0&&b1>0)? lens2(a1,b1,dhi).lo : 0; *hi=lens2(a2,b2,dlo).hi;
}
/* largest radius sqrt(1-u^2) for u in [u0,u1], rounded up */
static double crad_hi(double u0,double u1){ double m=(u0<=0&&u1>=0)? 0 : fmin(fabs(u0),fabs(u1));
    I v=isub(ip(1.0),isqr(ip(m))); if(v.hi<=0) return 0; return sq_up(v.hi); }
static double first_up(double a,double b,double x1,double x2,double dlo){   /* (b-a) x area for the largest radii on [a,b] */
    double r1=crad_hi(dn_add(a,-x1),up_add(b,-x1)), r2=crad_hi(dn_add(a,-x2),up_add(b,-x2));
    if(r1<=0||r2<=0) return 0; return up_mul(up_add(b,-a), lens2(r1,r2,dlo).hi);
}
/* Enclosure of Int_{sa}^{sb} A(s) ds, A(s) = area of the slice {p1 = s} of B((x1,0,0)) n B((x2,d,0)), d in [dlo,dhi].
   g = sqrt(A) is concave on its support (V5).  On a piece [a,b] with midpoint c, all three in the support:
     lower:  chord rule on [a,c] and [c,b]:  len (g0^2 + g0 g1 + g1^2)/3;
     upper:  g(s) <= g(c) + k (s - c) for a supergradient k in [kR, kL] (the two secant slopes), hence
             Int <= g(c)^2 (l1+l2) + g(c) |k| |l2^2 - l1^2| + k^2 (l1^3 + l2^3)/3;
   and always Int <= (b-a) x (area for the largest radii on the piece).  The smaller upper bound is used. */
static I slice_int(double x1,double x2,double dlo,double dhi,double sa,double sb){
    double xm=fmax(x1,x2), xl=fmin(x1,x2);
    double lo=fmax(sa, xm-1.0), hi=fmin(sb, up_add(xl,1.0));
    if(!(lo<hi) || dlo>=2.0) return ip(0.0);
    enum{K=32}; double pts[K], d=0.5*(dlo+dhi); int first=-1,last=-1;
    for(int t=0;t<K;t++){ pts[t]=lo+(hi-lo)*(t+0.5)/K; if(areaf(pts[t],x1,x2,d)>0){ if(first<0) first=t; last=t; } }
    double U=0, L=0;
    if(first<0){ for(int t=0;t<K;t++){ double a=lo+(hi-lo)*t/K, b=(t==K-1)?hi:lo+(hi-lo)*(t+1)/K; U=up_add(U,first_up(a,b,x1,x2,dlo)); } I r={0,U}; return r; }
    double uL, uR, amax=0;
    for(int t=first;t<=last;t++){ double v=areaf(pts[t],x1,x2,d); if(v>amax) amax=v; }
    int cl=1, cr=1;
    if(areaf(lo,x1,x2,d)>0){ uL=lo; if(areaf(lo,x1,x2,d)>0.02*amax) cl=0; }
    else { double a=(first==0)?lo:pts[first-1], b=pts[first]; for(int it=0;it<44;it++){ double m=0.5*(a+b); if(areaf(m,x1,x2,d)>0) b=m; else a=m; } uL=b; }
    if(areaf(hi,x1,x2,d)>0){ uR=hi; if(areaf(hi,x1,x2,d)>0.02*amax) cr=0; }
    else { double a=pts[last], b=(last==K-1)?hi:pts[last+1]; for(int it=0;it<44;it++){ double m=0.5*(a+b); if(areaf(m,x1,x2,d)>0) a=m; else b=m; } uR=a; }
    if(!(uL<uR)){ uL=lo; uR=hi; }
    if(uL>lo){ uL+=1e-9*(uR-uL); enum{GP=12}; for(int t=0;t<GP;t++){ double f0=1-((double)t/GP)*((double)t/GP), f1=1-((double)(t+1)/GP)*((double)(t+1)/GP);
        double b=lo+(uL-lo)*f0, a=(t==GP-1)?lo:lo+(uL-lo)*f1; if(t==0) b=uL; if(a<lo) a=lo; if(b>uL) b=uL; if(a<b) U=up_add(U,first_up(a,b,x1,x2,dlo)); } }
    if(uR<hi){ uR-=1e-9*(uR-uL); enum{GP=12}; for(int t=0;t<GP;t++){ double f0=((double)t/GP)*((double)t/GP), f1=((double)(t+1)/GP)*((double)(t+1)/GP);
        double a=uR+(hi-uR)*f0, b=(t==GP-1)?hi:uR+(hi-uR)*f1; if(t==0) a=uR; if(b>hi) b=hi; if(a<uR) a=uR; if(a<b) U=up_add(U,first_up(a,b,x1,x2,dlo)); } }
    int n=2*NPJ; double s[2*64+1], alo[2*64+1], ahi[2*64+1];
    for(int t=0;t<=n;t++){ double u=(double)t/n, w;
        if(cl&&cr) w=0.5*(1-cos(M_PI*u)); else if(cl) w=u*u; else if(cr) w=1-(1-u)*(1-u); else w=u;
        double v=uL+(uR-uL)*w; if(t==0) v=uL; if(t==n) v=uR; if(v<uL) v=uL; if(v>uR) v=uR; s[t]=v; }
    for(int t=0;t<=n;t++) area_enc(s[t],x1,x2,dlo,dhi,&alo[t],&ahi[t]);
    for(int p=0;p<NPJ;p++){ int a=2*p, c=2*p+1, b=2*p+2; if(!(s[a]<s[c] && s[c]<s[b])) { if(s[a]<s[b]) U=up_add(U,first_up(s[a],s[b],x1,x2,dlo)); continue; }
        double u1=first_up(s[a],s[b],x1,x2,dlo), u2=INFINITY;
        if(alo[a]>0 && alo[b]>0){
            I Ga={sq_dn(alo[a]),sq_up(ahi[a])}, Gc={sq_dn(alo[c]),sq_up(ahi[c])}, Gb={sq_dn(alo[b]),sq_up(ahi[b])};
            I L1=isub(ip(s[c]),ip(s[a])), L2=isub(ip(s[b]),ip(s[c]));
            I kL=idiv(isub(Gc,Ga),L1), kR=idiv(isub(Gb,Gc),L2); double km=fmax(fabs(kR.lo),fabs(kL.hi)); km=fmax(km,fmax(fabs(kR.hi),fabs(kL.lo)));
            I dl=isub(isqr(L2),isqr(L1)); double adl=fmax(fabs(dl.lo),fabs(dl.hi));
            I cub=iadd(imul(isqr(L1),L1),imul(isqr(L2),L2));
            double t1=up_mul(up_mul(Gc.hi,Gc.hi), iadd(L1,L2).hi), t2=up_mul(up_mul(Gc.hi,km),adl), t3=up_div(up_mul(up_mul(km,km),cub.hi),3.0);
            u2=up_add(up_add(t1,t2),t3);
        }
        U=up_add(U, u1<u2?u1:u2);
        for(int q=0;q<2;q++){ int e=a+q, f=e+1; if(alo[e]>0 && alo[f]>0){ double g0=sq_dn(alo[e]), g1=sq_dn(alo[f]);
            double len=dn_add(s[f],-s[e]); L=dn_add(L, dn_div(dn_mul(len, dn_add(dn_add(dn_mul(g0,g0),dn_mul(g0,g1)),dn_mul(g1,g1))),3.0)); } }
    }
    if(MUT==16){ double t=L; L=U; U=t; }
    I r={L,U}; return r;
}
/* cube root enclosure of Jg(x1,x2,d) = |B((x1,0,0)) n B((x2,d,0)) n {p1 <= 0}| */
static I phi_Jg(double x1,double x2,double dlo,double dhi){ I v=slice_int(x1,x2,dlo,dhi,-3.0,0.0); I r={cbrt_dn(v.lo),cbrt_up(v.hi)}; return r; }

/* ================= T3: lower bound at a node (Lemma T) ================= */
typedef struct { double xq,rq,x2,y2,z2; } P5;
/* floating point: y-extent of the intersection of the three slice discs at p1 = s; 0 if empty */
static int tri_yext(double s,const P5*p,double *ya,double *yb){
    double R[3]={1-s*s, 1-(s-p->xq)*(s-p->xq), 1-(s-p->x2)*(s-p->x2)}; if(R[0]<=0||R[1]<=0||R[2]<=0) return 0;
    double cy[3]={0,p->rq,p->y2}, cz[3]={0,0,p->z2}, r[3]={sqrt(R[0]),sqrt(R[1]),sqrt(R[2])};
    double cand[12][2]; int nc=0;
    for(int t=0;t<3;t++){ cand[nc][0]=cy[t]-r[t]; cand[nc][1]=cz[t]; nc++; cand[nc][0]=cy[t]+r[t]; cand[nc][1]=cz[t]; nc++; }
    for(int t=0;t<3;t++) for(int u=t+1;u<3;u++){ double dy=cy[u]-cy[t], dz=cz[u]-cz[t], d2=dy*dy+dz*dz, d=sqrt(d2);
        if(d<=1e-300 || d>=r[t]+r[u] || d<=fabs(r[t]-r[u])) continue;
        double a=(d2+R[t]-R[u])/(2*d), hh=R[t]-a*a; if(hh<0) hh=0; hh=sqrt(hh);
        double my=cy[t]+a*dy/d, mz=cz[t]+a*dz/d;
        cand[nc][0]=my-hh*dz/d; cand[nc][1]=mz+hh*dy/d; nc++; cand[nc][0]=my+hh*dz/d; cand[nc][1]=mz-hh*dy/d; nc++; }
    double lo=INFINITY, hi=-INFINITY;
    for(int c=0;c<nc;c++){ int ok=1; for(int t=0;t<3;t++){ double dy=cand[c][0]-cy[t], dz=cand[c][1]-cz[t]; if(dy*dy+dz*dz>R[t]*(1+1e-12)+1e-15){ ok=0; break; } }
        if(ok){ if(cand[c][0]<lo) lo=cand[c][0]; if(cand[c][0]>hi) hi=cand[c][0]; } }
    if(!(lo<hi)) return 0; *ya=lo; *yb=hi; return 1;
}
/* lower bound of the chord length of W = B(0) n B(q) n B(q2) through (s, y, .), at exact doubles s, y */
static double chord_lo(double s,double y,const P5*p){
    I S=ip(s), Y=ip(y);
    I R0=isub(isub(ip(1.0),isqr(S)),isqr(Y)); if(R0.lo<=0) return 0;
    I Rq=isub(isub(ip(1.0),isqr(isub(S,ip(p->xq)))),isqr(isub(Y,ip(p->rq)))); if(Rq.lo<=0) return 0;
    I R2=isub(isub(ip(1.0),isqr(isub(S,ip(p->x2)))),isqr(isub(Y,ip(p->y2)))); if(R2.lo<=0) return 0;
    double w0=sqrt(R0.lo), wq=sqrt(Rq.lo), w2=sqrt(R2.lo);
    double mn=w0<wq?w0:wq; double top=dn_add(p->z2,w2); if(mn<top) top=mn;
    double bot=up_add(p->z2,-w2); if(-mn>bot) bot=-mn;
    double c=dn_add(top,-bot); if(MUT==15) c=fabs(top-bot)*1.1+0.01; return c>0?c:0;
}
static double chordf(double s,double y,const P5*p){
    double R0=1-s*s-y*y, Rq=1-(s-p->xq)*(s-p->xq)-(y-p->rq)*(y-p->rq), R2=1-(s-p->x2)*(s-p->x2)-(y-p->y2)*(y-p->y2);
    if(R0<=0||Rq<=0||R2<=0) return 0; double w0=sqrt(R0), wq=sqrt(Rq), w2=sqrt(R2), mn=w0<wq?w0:wq;
    double top=p->z2+w2; if(mn<top) top=mn; double bot=p->z2-w2; if(-mn>bot) bot=-mn; return top>bot? top-bot:0;
}
static double t3_slice_lo(double s,const P5*p){          /* lower bound of the slice area: trapezoids of concave chords */
    double ya,yb; if(!tri_yext(s,p,&ya,&yb)) return 0;
    double A=0, yp=0, cp=0;
    for(int m=0;m<=NT3Y;m++){ double y=ya+(yb-ya)*0.5*(1-cos(M_PI*m/NT3Y)); double c=chord_lo(s,y,p);
        if(m>0 && c>0 && cp>0 && y>yp) A=dn_add(A, dn_mul(dn_add(y,-yp), dn_mul(0.5,dn_add(c,cp))));
        yp=y; cp=c; }
    return A;
}
static double t3_lo(const P5*p){
    if(p->xq>=1||p->x2>=1) return 0;
    double dy=p->y2-p->rq; if((p->xq-p->x2)*(p->xq-p->x2)+dy*dy+p->z2*p->z2>=4) return 0;
    if(p->x2*p->x2+p->y2*p->y2+p->z2*p->z2>=4) return 0; if(p->xq*p->xq+p->rq*p->rq>=4) return 0;
    double sL0=fmax(fmax(p->xq,p->x2),0.0)-1.0, sL, sR, ya, yb; int cr=0;
    if(p->xq>=0 && p->x2>=0){ if(!tri_yext(0.0,p,&ya,&yb)) return 0; sR=0;
        double a=sL0, b=0; for(int it=0;it<30;it++){ double m=0.5*(a+b); if(tri_yext(m,p,&ya,&yb)) b=m; else a=m; } sL=b; }
    else { enum{K=24}; int first=-1,last=-1; for(int t=0;t<=K;t++){ double s=sL0*(1-(double)t/K); if(tri_yext(s,p,&ya,&yb)){ if(first<0) first=t; last=t; } }
        if(first<0) return 0;
        { double a=(first==0)?sL0:sL0*(1-(double)(first-1)/K), b=sL0*(1-(double)first/K); for(int it=0;it<30;it++){ double m=0.5*(a+b); if(tri_yext(m,p,&ya,&yb)) b=m; else a=m; } sL=b; }
        if(last==K) sR=0; else { double a=sL0*(1-(double)last/K), b=sL0*(1-(double)(last+1)/K); for(int it=0;it<30;it++){ double m=0.5*(a+b); if(tri_yext(m,p,&ya,&yb)) a=m; else b=m; } sR=a; cr=1; } }
    if(!(sL<sR)) return 0;
    double T=0, sp=0, gp=0;
    for(int n=0;n<=NT3S;n++){ double u=(double)n/NT3S, w= cr? 0.5*(1-cos(M_PI*u)) : u*u; double s=sL+(sR-sL)*w; if(n==NT3S) s=sR; if(s>0) s=0;
        double g=sq_dn(t3_slice_lo(s,p));
        if(n>0 && g>0 && gp>0 && s>sp) T=dn_add(T, dn_div(dn_mul(dn_add(s,-sp), dn_add(dn_add(dn_mul(g,g),dn_mul(g,gp)),dn_mul(gp,gp))),3.0));
        sp=s; gp=g; }
    return T;
}

/* ================= tables ================= */
static I *TJ0, *TI0, *TJq; static double *TJ2; static float *TT3;
static inline I NOTAB(void){ I z={0,INFINITY}; return z; }
static inline I j0n(int i,int j){ if(j<0) j=-j-1; if(i<-1||i>NX+1||j>NX+1) return NOTAB(); return TJ0[(size_t)(i+1)*(NX+2)+j]; }
static inline I i0n(int k,int l,int m){ if(l<0) l=-l-1; if(m<0) m=-m-1; if(k<-1||k>NX||l>=LY||m>NX+1) return NOTAB(); return TI0[((size_t)(k+1)*LY+l)*(NX+2)+m]; }
static inline I jqn(int i,int k,int a,int m){ if(a<0) a=-a; if(m<0) m=-m-1; if(i<-1||i>NX||k<-1||k>NX||a>=AY||m>NX+1) return NOTAB();
    return TJq[(((size_t)(i+1)*(NX+2)+(k+1))*AY+a)*(NX+2)+m]; }
static inline double j2n(int i,int j,int k){ if(j<0) j=-j-1; if(i<-2||i>NX+1||j>NX+1||k<-2||k>NX+1) return 0; return TJ2[((size_t)(i+2)*(NX+2)+j)*(NX+4)+(k+2)]; }
static inline double t3n(int i,int j,int k,int l,int m){ if(j<0){ j=-j-1; l=-l-1; } if(m<0) m=-m-1;
    if(i<-3||i>NX+2||j>NX+2||k<-3||k>NX+2||l<-LT/2||l>=LT/2||m>NX+2) return 0;
    return TT3[((((size_t)(i+3)*(NX+3)+j)*(NX+6)+(k+3))*LT+(l+LT/2))*(NX+3)+m]; }
static void dist_enc(double a,double b,double *lo,double *hi){ I v=iadd(isqr(ip(a)),isqr(ip(b))); *lo=sq_dn(v.lo); *hi=sq_up(v.hi); }
static void build_tables(void){
    double t0=omp_get_wtime();
    LY=2*NX+4; AY=2*NX+4; LT=4*NX+8;
    TJ0=calloc((size_t)(NX+3)*(NX+2),sizeof(I)); TI0=calloc((size_t)(NX+2)*LY*(NX+2),sizeof(I));
    TJq=calloc((size_t)(NX+2)*(NX+2)*AY*(NX+2),sizeof(I)); TJ2=calloc((size_t)(NX+4)*(NX+2)*(NX+4),sizeof(double));
    TT3=calloc((size_t)(NX+6)*(NX+3)*(NX+6)*LT*(NX+3),sizeof(float));
    if(!TJ0||!TI0||!TJq||!TJ2||!TT3){ fprintf(stderr,"out of memory\n"); exit(1); }
    #pragma omp parallel
    { iv_init();
      #pragma omp for schedule(dynamic,1) nowait
      for(int i=-1;i<=NX+1;i++) for(int j=0;j<=NX+1;j++) TJ0[(size_t)(i+1)*(NX+2)+j]=phi_Jg(0.0,xn(i),xn(j),xn(j));
      #pragma omp for schedule(dynamic,1) nowait
      for(int k=-1;k<=NX;k++) for(int l=0;l<LY;l++) for(int m=0;m<=NX+1;m++){ double dlo,dhi; dist_enc(xn(l),xn(m),&dlo,&dhi);
          TI0[((size_t)(k+1)*LY+l)*(NX+2)+m]=phi_Jg(0.0,xn(k),dlo,dhi); }
      #pragma omp for schedule(dynamic,1) nowait
      for(int i=-2;i<=NX+1;i++) for(int j=0;j<=NX+1;j++) for(int k=0;k<=NX+1;k++){ double xk=xn(k); if(xk>1) xk=1;
          I v=slice_int(0.0,xn(i),xn(j),xn(j),0.0,xk); TJ2[((size_t)(i+2)*(NX+2)+j)*(NX+4)+(k+2)]=cbrt_dn(v.lo); }
      #pragma omp for schedule(dynamic,1)
      for(int i=-1;i<=NX;i++) for(int k=i;k<=NX;k++) for(int a=0;a<AY;a++) for(int m=0;m<=NX+1;m++){ double dlo,dhi; dist_enc(a*h,xn(m),&dlo,&dhi);
          I v=phi_Jg(xn(i),xn(k),dlo,dhi);
          TJq[(((size_t)(i+1)*(NX+2)+(k+1))*AY+a)*(NX+2)+m]=v; TJq[(((size_t)(k+1)*(NX+2)+(i+1))*AY+a)*(NX+2)+m]=v; }
      if(iv_fail){
        #pragma omp critical
        anyfail=1; iv_fail=0; }
    }
    double t1=omp_get_wtime(); long nz=0;
    #pragma omp parallel reduction(+:nz)
    { iv_init();
      #pragma omp for schedule(dynamic,1) collapse(2)
      for(int i=-3;i<=NX+2;i++) for(int j=0;j<=NX+2;j++) for(int k=-3;k<=NX+2;k++) for(int l=-LT/2;l<LT/2;l++) for(int m=0;m<=NX+2;m++){
          P5 p={xn(i),xn(j),xn(k),xn(l),xn(m)}; double T=t3_lo(&p); if(T>0){ float f=(float)cbrt_dn(T); if((double)f>cbrt_dn(T)) f=nextafterf(f,0.0f);
              TT3[((((size_t)(i+3)*(NX+3)+j)*(NX+6)+(k+3))*LT+(l+LT/2))*(NX+3)+m]=f; nz++; } }
      if(iv_fail){
        #pragma omp critical
        anyfail=1; iv_fail=0; }
    }
    fprintf(stderr,"tables: Jg %.0f s, T3 %.0f s (%ld nodes > 0)\n",t1-t0,omp_get_wtime()-t1,nz);
}

/* ================= G ================= */
static const I G73={1.1906393487589988,1.1906393487589992}, G103={2.778158480437664,2.7781584804376647}, G133={9.260528268125546,9.26052826812555};
static I icbrt_pt(double x){ I r={cbrt_dn(x),cbrt_up(x)}; return r; }
/* enclosures for a double c >= 2:  G = gamma(7/3,cT)/(3 c^(7/3)), G' = -gamma(10/3,cT)/(3 c^(10/3)), G'' <= Gamma(13/3)/(3 c^(13/3)) */
static I G_pt(double c){ I C=ip(c), q=icbrt_pt(c); I pw=imul(isqr(C),q); I num={G73.lo-3e-12,G73.hi}; return idiv(num,iscale(pw,3.0)); }
static I G1_pt(double c){ I C=ip(c), q=icbrt_pt(c); I pw=imul(imul(isqr(C),C),q); I num={G103.lo-1e-10,G103.hi}; return ineg(idiv(num,iscale(pw,3.0))); }
static double G2_up(double c){ I C=ip(c), q=icbrt_pt(c); I pw=imul(isqr(isqr(C)),q); return idiv(G133,iscale(pw,3.0)).hi; }

/* ================= secant data of a cell, linear forms on a box ================= */
typedef struct { I c; I a[5]; } LF;      /* f(pc + d) <= c.hi + alpha.d (upper kind) or >= c.lo + alpha.d (lower kind), alpha_i in a[i] */
static LF lf_const(double lo,double hi){ LF r; memset(&r,0,sizeof r); r.c.lo=lo; r.c.hi=hi; return r; }
static LF lf_add(LF x,LF y){ LF r; r.c=iadd(x.c,y.c); for(int i=0;i<5;i++) r.a[i]=iadd(x.a[i],y.a[i]); return r; }
static LF lf_sub(LF x,LF y){ LF r; r.c=isub(x.c,y.c); for(int i=0;i<5;i++) r.a[i]=isub(x.a[i],y.a[i]); return r; }
/* Lemma S at a cell centre t0, for phi = cube root of a volume, nodes t0 -/+ H e_i:
   upper kind:  phi(t0+D) <= p0 + Sum_{D_i>0} sp_i D_i + Sum_{D_i<0} sm_i D_i,  p0 >= phi(t0), sp_i >= s_i^-, sm_i <= s_i^+   (U)
   lower kind:  phi(t0+D) >= p0 + Sum_{D_i>0} sp_i D_i + Sum_{D_i<0} sm_i D_i,  p0 <= phi(t0), sp_i <= s_i^+, sm_i >= s_i^-   (L)
   ok = 1 only if every node value that enters has a positive lower bound (the nodes are then in D). */
typedef struct { int ok, n, var[5]; double p0, sp[5], sm[5]; } Sec;
static void secU(Sec*S,double p0hi,const double*lm,const double*lp,const int*var,int n,double H){
    S->n=n; S->p0=p0hi; S->ok=1;
    for(int t=0;t<n;t++){ S->var[t]=var[t]; if(!(lm[t]>0 && lp[t]>0) && MUT!=1) S->ok=0;
        S->sp[t]=up_div(up_add(p0hi,-lm[t]),H); S->sm[t]=dn_div(dn_add(lp[t],-p0hi),H);
        if(MUT==3){ double x=S->sp[t]; S->sp[t]=S->sm[t]; S->sm[t]=x; } }
}
static void secL(Sec*S,double p0lo,const double*lm,const double*lp,const int*var,int n,double H){
    S->n=n; S->p0=p0lo; S->ok=(p0lo>0);
    for(int t=0;t<n;t++){ S->var[t]=var[t]; if(!(lm[t]>0 && lp[t]>0) && MUT!=2) S->ok=0;
        S->sp[t]=dn_div(dn_add(lp[t],-p0lo),H); S->sm[t]=up_div(up_add(p0lo,-lm[t]),H);
        if(MUT==5){ double x=S->sp[t]; S->sp[t]=S->sm[t]; S->sm[t]=x; } }
}
/* A box: centre pc = p0 + off (off as intervals, exact for the first four variables), half-widths hw, and for every
   variable the side of the cell centre it lies on (sg = +1: p_i >= p0_i on the box, -1: p_i <= p0_i). */
typedef struct { I off[5]; double hw[5]; int sg[5]; double pc[5]; } Box;
/* (U3) on the box: on it phi <= tau + m.d with tau = p0 + Sum s_i off_i, |m.d| <= r = Sum |s_i| hw_i, hence
   V <= tau^3 + 3 tau r^2 + r^3 + 3 tau^2 (m.d). */
static int boxU3(const Sec*S,const Box*B,LF*o){
    if(!S->ok) return 0;
    I tau=ip(S->p0); double r=0, m[5];
    for(int t=0;t<S->n;t++){ int v=S->var[t]; double s=(B->sg[v]>0)? S->sp[t] : S->sm[t]; m[t]=s;
        tau=iadd(tau,imul(ip(s),B->off[v])); r=up_add(r,up_mul(fabs(s),B->hw[v])); }
    double T0=tau.hi; if(T0<0) T0=0;
    I T=ip(T0), R=ip(r);
    I c=imul(T,isqr(T)); if(MUT!=4) c=iadd(c, iadd(imul(iscale(T,3.0),isqr(R)), imul(R,isqr(R))));
    *o=lf_const(c.hi,c.hi); I T3=iscale(isqr(T),3.0);
    for(int t=0;t<S->n;t++) o->a[S->var[t]]=imul(T3,ip(m[t]));
    return 1;
}
/* (L3) on the box: phi >= tau + m.d with tau = p0 + Sum s_i off_i > 0, hence V >= tau^3 + 3 tau^2 (m.d) */
static int boxL3(const Sec*S,const Box*B,LF*o){
    if(!S->ok) return 0;
    I tau=ip(S->p0); double m[5];
    for(int t=0;t<S->n;t++){ int v=S->var[t]; double s=(B->sg[v]>0)? S->sp[t] : S->sm[t]; m[t]=s; tau=iadd(tau,imul(ip(s),B->off[v])); }
    double T0=tau.lo; if(!(T0>0)) return 0;
    I T=ip(T0); double c=dn_mul(dn_mul(T0,T0),T0);
    *o=lf_const(c,c); I T3=iscale(isqr(T),3.0);
    for(int t=0;t<S->n;t++) o->a[S->var[t]]=imul(T3,ip(m[t]));
    return 1;
}
static I icapI(I X){ return idiv(imul(IPI, iadd(isub(ip(2.0),iscale(X,3.0)), imul(isqr(X),X))),ip(3.0)); }
static I iVI(I X){ return imul(IPI, isub(X, idiv(imul(isqr(X),X),ip(3.0)))); }
static double halflens_up(double dlo){ if(dlo>=2) return 0; I D=ip(dlo); return idiv(imul(IPI,imul(isqr(isub(ip(2.0),D)),iadd(ip(4.0),D))),ip(24.0)).hi; }

typedef struct {
    int i,j,k,l,m; double p0[5];
    Sec SJ0, SJ2, SI0, SJq, ST3;          /* J0(q), J2, T3: lower kind; I0, Jq: upper kind */
    double J0fb, I0fb, Jqfb, Amin;        /* first-order values used when a secant node is not certified; J2 >= Amin x2 */
} Cell;
typedef struct {
    LF J0L, slabU, J2L, EU, cap2L, capqU, I0U, JqU, T3L; int hT3;
    double C, a[5];                       /* c_W <= C + a.d on the box (d from the box centre) */
    int nb; double Lam[3], b[3][5]; int kind[3];
} BoxF;
static void fin_up(const LF*f,const double*hw,double*C,double*a){ double c=f->c.hi; for(int i=0;i<5;i++){ a[i]=f->a[i].lo; c=up_add(c,up_mul(up_add(f->a[i].hi,-f->a[i].lo),hw[i])); } *C=c; }
static void fin_dn(const LF*f,const double*hw,double*C,double*a){ double c=f->c.lo; for(int i=0;i<5;i++){ a[i]=f->a[i].lo; c=dn_add(c,-up_mul(up_add(f->a[i].hi,-f->a[i].lo),hw[i])); } *C=c; }

static void build_cell(Cell*c,int i,int j,int k,int l,int m){
    c->i=i; c->j=j; c->k=k; c->l=l; c->m=m;
    double xq=xn(i), rq=xn(j), x2=xn(k), y2=xn(l), z2=xn(m);
    c->p0[0]=xq; c->p0[1]=rq; c->p0[2]=x2; c->p0[3]=y2; c->p0[4]=z2;
    { double lm[2]={j0n(i-1,j).lo,j0n(i,j-1).lo}, lp[2]={j0n(i+1,j).lo,j0n(i,j+1).lo}; int var[2]={0,1};
      secL(&c->SJ0,j0n(i,j).lo,lm,lp,var,2,h);
      double v=j0n(i+1,j+1).lo; c->J0fb=dn_mul(dn_mul(v,v),v); }        /* J0 is nonincreasing in x >= 0 and in rho >= 0 */
    { double lm[3]={j2n(i-2,j,k),j2n(i,j-2,k),j2n(i,j,k-2)}, lp[3]={j2n(i+2,j,k),j2n(i,j+2,k),j2n(i,j,k+2)}; int var[3]={0,1,2};
      secL(&c->SJ2,j2n(i,j,k),lm,lp,var,3,2*h);
      double x2h=x2+eta, dm=fmax(xq+eta, x2h-(xq-eta)); c->Amin=0;
      if(x2h<=1 && dm<1){ double r0=sq_dn(isub(ip(1.0),isqr(ip(x2h))).lo), r1=sq_dn(isub(ip(1.0),isqr(ip(dm))).lo);
          c->Amin=(r0>0&&r1>0)? lens2(r0,r1,rq+eta).lo : 0; if(MUT==7) c->Amin=lens2(1.0,1.0,rq).hi; } }
    { double lm[3]={i0n(k-1,l,m).lo,i0n(k,l-1,m).lo,i0n(k,l,m-1).lo}, lp[3]={i0n(k+1,l,m).lo,i0n(k,l+1,m).lo,i0n(k,l,m+1).lo}; int var[3]={2,3,4};
      secU(&c->SI0,i0n(k,l,m).hi,lm,lp,var,3,h);
      int ly=l<0?-l-1:l; double v, dlo,dhi; dist_enc(ly*h,m*h,&dlo,&dhi);
      if(k>=1){ int l2,m2,ok=1; if(ly>=1&&m>=1){ l2=ly-1; m2=m-1; } else if(ly>=1){ l2=ly-2; m2=0; } else if(m>=1){ l2=0; m2=m-2; } else { ok=0; l2=m2=0; }
          if(ok){ double f=i0n(k-1,l2,m2).hi; v=up_mul(up_mul(f,f),f); } else v=icapI(ip(x2-eta)).hi;
          double hl=halflens_up(dlo); if(hl<v) v=hl; }
      else v=halflens_up(dlo);
      c->I0fb=v; }
    { int a=l-j;
      double lm[5]={jqn(i-1,k,a,m).lo, jqn(i,k,a+1,m).lo, jqn(i,k-1,a,m).lo, jqn(i,k,a-1,m).lo, jqn(i,k,a,m-1).lo};
      double lp[5]={jqn(i+1,k,a,m).lo, jqn(i,k,a-1,m).lo, jqn(i,k+1,a,m).lo, jqn(i,k,a+1,m).lo, jqn(i,k,a,m+1).lo}; int var[5]={0,1,2,3,4};
      secU(&c->SJq,jqn(i,k,a,m).hi,lm,lp,var,5,h);
      int aa=a<0?-a:a; double dlo,dhi, v; dist_enc((aa>=1? aa-1:0)*h,m*h,&dlo,&dhi);
      v=halflens_up(dlo); double cp=icapI(ip(fmax(xq-eta,x2-eta))).hi; if(cp<v) v=cp;
      if(i>=1 && k>=1){ int a2,m2,ok=1; if(aa>=2&&m>=1){ a2=aa-1; m2=m-1; } else if(aa>=2){ a2=aa-2; m2=0; } else if(m>=1){ a2=0; m2=m-1; } else { ok=0; a2=m2=0; }
          if(ok){ double f=jqn(i-1,k-1,a2,m2).hi; f=up_mul(up_mul(f,f),f); if(f<v) v=f; } }
      c->Jqfb=v; }
    { double lm[5]={t3n(i-3,j,k,l,m),t3n(i,j-3,k,l,m),t3n(i,j,k-3,l,m),t3n(i,j,k,l-3,m),t3n(i,j,k,l,m-3)};
      double lp[5]={t3n(i+3,j,k,l,m),t3n(i,j+3,k,l,m),t3n(i,j,k+3,l,m),t3n(i,j,k,l+3,m),t3n(i,j,k,l,m+3)}; int var[5]={0,1,2,3,4};
      secL(&c->ST3,t3n(i,j,k,l,m),lm,lp,var,5,(MUT==10? h:3*h)); }
}
/* linear bounds of c_W and of L on a box that lies on one side of the cell centre in every variable.
   type: 0 box with x2 <= x_q (E = 0), 1 box with x2 >= x_q (E = V(x2) - V(x_q)), 2 mixed (E <= max over the box of max(0,u)) */
static void box_build(const Cell*c,const Box*B,int type,BoxF*f){
    I XQ=iadd(ip(c->p0[0]),B->off[0]), X2=iadd(ip(c->p0[2]),B->off[2]);     /* exact */
    double h0=B->hw[0], h2=B->hw[2];
    if(!boxL3(&c->SJ0,B,&f->J0L)) f->J0L=lf_const(c->J0fb,c->J0fb);
    { I D=isub(X2,XQ);
      I sl=imul(IPI, isub(X2, idiv(iadd(imul(isqr(D),D), imul(isqr(XQ),XQ)), ip(3.0))));
      double mad=up_add(fmax(fabs(D.lo),fabs(D.hi)),up_add(h0,h2)), mq=up_add(up_add(XQ.hi,-X2.lo),up_add(h0,h2)); if(mq<0) mq=0;
      I rem=imul(IPI, iadd(imul(ip(mad),imul(ip(2*h0),ip(h2))), imul(ip(mq),isqr(ip(h2))))); if(MUT==6) rem=ip(0.0);
      double cc=up_add(sl.hi,rem.hi); f->slabU=lf_const(cc,cc);
      f->slabU.a[0]=imul(IPI,isub(isqr(D),isqr(XQ))); f->slabU.a[2]=imul(IPI,isub(ip(1.0),isqr(D))); }
    { LF f1,f2; int h1=boxL3(&c->SJ2,B,&f1), hh2=0;
      if(c->Amin>0){ double cc=imul(ip(c->Amin),X2).lo; f2=lf_const(cc,cc); f2.a[2]=ip(c->Amin); hh2=1; }
      if(h1 && (!hh2 || f1.c.lo>=f2.c.lo)) f->J2L=f1; else if(hh2) f->J2L=f2; else f->J2L=lf_const(0,0); }
    { I e=isub(iVI(X2),iVI(XQ)); I rem=imul(imul(IPI,ip(up_add(XQ.hi,h0))),isqr(ip(h0))); if(MUT==8) rem=ip(0.0);
      double cc=up_add(e.hi,rem.hi); f->EU=lf_const(cc,cc);
      f->EU.a[2]=imul(IPI,isub(ip(1.0),isqr(X2))); f->EU.a[0]=ineg(imul(IPI,isub(ip(1.0),isqr(XQ)))); }
    { I v=icapI(X2); f->cap2L=lf_const(v.lo,v.lo); f->cap2L.a[2]=imul(IPI,isub(isqr(X2),ip(1.0)));
      I w=icapI(XQ); I rem=imul(imul(IPI,ip(up_add(XQ.hi,h0))),isqr(ip(h0))); if(MUT==9) rem=ip(0.0);
      double cc=up_add(w.hi,rem.hi); f->capqU=lf_const(cc,cc); f->capqU.a[0]=imul(IPI,isub(isqr(XQ),ip(1.0))); }
    if(!boxU3(&c->SI0,B,&f->I0U)) f->I0U=lf_const(c->I0fb,c->I0fb);
    if(!boxU3(&c->SJq,B,&f->JqU)) f->JqU=lf_const(c->Jqfb,c->Jqfb);
    f->hT3=boxL3(&c->ST3,B,&f->T3L);
    I fourpi3=idiv(iscale(IPI,4.0),ip(3.0)); LF base=lf_const(fourpi3.lo,fourpi3.hi);
    LF Uc=lf_sub(lf_add(lf_sub(base,f->J0L),f->slabU),f->J2L);
    if(type==1 && MUT!=11) Uc=lf_add(Uc,f->EU);
    fin_up(&Uc,B->hw,&f->C,f->a);
    if(type==2 && MUT!=14){ double u0,ua[5]; fin_up(&f->EU,B->hw,&u0,ua); for(int i=0;i<5;i++) u0=up_add(u0,up_mul(fabs(ua[i]),B->hw[i])); if(u0>0) f->C=up_add(f->C,u0); }
    LF LA=lf_add(lf_sub(lf_sub(f->cap2L,f->I0U),f->capqU),f->J0L);
    LF LB0=lf_sub(lf_sub(f->cap2L,f->I0U),f->JqU);
    f->nb=0;
    fin_dn(&LA,B->hw,&f->Lam[f->nb],f->b[f->nb]); f->kind[f->nb]=0; f->nb++;
    fin_dn(&LB0,B->hw,&f->Lam[f->nb],f->b[f->nb]); f->kind[f->nb]=1; f->nb++;
    if(f->hT3){ LF LB=lf_add(LB0,f->T3L); fin_dn(&LB,B->hw,&f->Lam[f->nb],f->b[f->nb]); f->kind[f->nb]=2; f->nb++; }
}
/* the box Q x [z0,z1] as a Box of the cell; returns 0 if it is empty or not on one side of the centre */
static int make_box(const Cell*c,const double*lo,const double*hi,double z0,double z1,Box*B){
    for(int i=0;i<4;i++){ double pc=0.5*(lo[i]+hi[i]); double hw=fmin(dn_add(hi[i],-pc),dn_add(pc,-lo[i])); if(!(hw>0)) return 0;   /* [pc-hw, pc+hw] lies in [lo,hi] */
        B->pc[i]=pc; B->off[i]=isub(ip(pc),ip(c->p0[i])); B->hw[i]=hw;
        if(lo[i]>=c->p0[i]) B->sg[i]=1; else if(hi[i]<=c->p0[i]) B->sg[i]=-1; else { if(MUT==23){ B->sg[i]=1; continue; } return 0; } }
    if(!(z1>z0)) return 0;
    double zc=0.5*(z0+z1); double hw=fmin(dn_add(z1,-zc),dn_add(zc,-z0)); if(!(hw>0)) return 0;   /* [zc-hw, zc+hw] lies in [z0,z1] */
    B->pc[4]=zc; B->off[4]=isub(ip(zc),ip(c->p0[4])); B->hw[4]=hw;
    if(z0>=c->p0[4]) B->sg[4]=1; else if(z1<=c->p0[4]) B->sg[4]=-1; else { if(MUT==23) B->sg[4]=1; else return 0; }
    return 1;
}

/* ================= Lemma R ================= */
/* Int_Box rho f >= vol [ rho_c ( Phi(C,Lam) - G''(m)/2 Sum (a_i+b_i)^2 w_i^2/12 ) + (Phi_c a_2 + Phi_L b_2) w_2^2/12 ]
   for a box of widths w centred at pc on which c <= C + a.(p-pc), L >= Lam + b.(p-pc); C, Lam, a, b exact doubles. */
static double ruleR_raw(double C,const double*a,double Lam,const double*b,const double*w,double rhoc){
    if(!(Lam>0) || !(C>=2)) return 0;
    double S=dn_add(C,Lam), mm=S; I S2=ip(0.0);
    for(int i=0;i<5;i++){ I ab=iadd(ip(a[i]),ip(b[i])); double ha=fmax(fabs(ab.lo),fabs(ab.hi)); mm=dn_add(mm,-up_mul(ha,up_mul(w[i],0.5)));
        S2=iadd(S2, idiv(imul(isqr(ab),isqr(ip(w[i]))),ip(12.0))); }
    if(!(mm>2)) return 0;
    I GC=G_pt(C), GS=G_pt(S), G1C=G1_pt(C), G1S=G1_pt(S); double g2=G2_up(mm);
    I Phi=isub(GC,GS), Phic=isub(G1C,G1S), PhiL=ineg(G1S);
    I t1=isub(Phi, iscale(imul(ip(g2),S2),0.5)); if(MUT==12) t1=Phi;
    I w2=idiv(isqr(ip(w[1])),ip(12.0));
    I t2=imul(iadd(imul(Phic,ip(a[1])),imul(PhiL,ip(b[1]))),w2); if(MUT==13) t2=ineg(t2);
    I vol=ip(1.0); for(int i=0;i<5;i++) vol=imul(vol,ip(w[i]));
    I r=imul(vol, iadd(imul(ip(rhoc),t1),t2));
    return r.lo>0? r.lo:0;
}
static double fmin_box(const BoxF*f,const Box*B){           /* lower bound of f on the box: Phi(Cmax, Lmin) */
    double Cmax=f->C, Lmin=-INFINITY;
    for(int i=0;i<5;i++) Cmax=up_add(Cmax,up_mul(fabs(f->a[i]),B->hw[i]));
    if(MUT==17){ Cmax=f->C; for(int i=0;i<5;i++) Cmax-=fabs(f->a[i])*B->hw[i]; }
    for(int k=0;k<f->nb;k++){ double t=f->Lam[k]; for(int i=0;i<5;i++) t=dn_add(t,-up_mul(fabs(f->b[k][i]),B->hw[i])); if(t>Lmin) Lmin=t; }
    if(!(Lmin>0) || !(Cmax>=2)) return 0;
    double v=dn_add(G_pt(Cmax).lo, -G_pt(dn_add(Cmax,Lmin)).hi); return v>0? v:0;
}

/* ================= boxes ================= */
typedef struct { double sum; long nR, nleaf, ncell; uint64_t rng; double worst; long nchk, nbad; } Acc;
static inline double urand(Acc*A){ A->rng^=A->rng<<13; A->rng^=A->rng>>7; A->rng^=A->rng<<17; return (A->rng>>11)*(1.0/9007199254740992.0); }
static int in_DW(const double*p){       /* floating point membership test with a tolerance (domain test) */
    double xq=p[0], rq=p[1], x2=p[2], y2=p[3], z2=p[4], t=1e-12;
    if(xq<-t||rq<-t||xq*xq+rq*rq>1+t||x2<-t||x2>1+t||z2<-t) return 0;
    double n2=x2*x2+y2*y2+z2*z2, d2=(x2-xq)*(x2-xq)+(y2-rq)*(y2-rq)+z2*z2;
    if(n2>=1-t && d2<=1+t) return 1;
    if(n2<=1+t && x2>=xq-t) return 1;
    return 0;
}
static void domain_check(Acc*A,const Box*B){
    double p[5];
    for(int c=0;c<32+8;c++){ for(int i=0;i<5;i++) p[i]= c<32? B->pc[i]+((c>>i&1)? B->hw[i]:-B->hw[i]) : B->pc[i]+(2*urand(A)-1)*B->hw[i];
        A->nchk++; if(!in_DW(p)) A->nbad++; }
}
/* cell rule on Q x [z0,z1] (inside the domain); the box is cut at the cell centre in z2 if needed */
static double eval_box(Acc*A,const Cell*c,int type,const double*lo,const double*hi,double z0,double z1){
    if(!(z1>z0)) return 0;
    if(z0<c->p0[4] && z1>c->p0[4] && MUT!=23) return dn_add(eval_box(A,c,type,lo,hi,z0,c->p0[4]), eval_box(A,c,type,lo,hi,c->p0[4],z1));
    Box B; if(!make_box(c,lo,hi,z0,z1,&B)) return 0;
    BoxF f; box_build(c,&B,type,&f);
    int kb=0; for(int k=1;k<f.nb;k++) if(f.Lam[k]>f.Lam[kb]) kb=k;
    double w[5]; for(int i=0;i<5;i++) w[i]=dn_mul(2.0,B.hw[i]);
    if(TEST==3) domain_check(A,&B);
    A->nR++;
    return ruleR_raw(f.C,f.a,f.Lam[kb],f.b[kb],w,B.pc[1]);
}
static double fmin_band(const Cell*c,int type,const double*lo,const double*hi,double za,double zb,double*fc){   /* lower bound of f on Q x [za,zb]; *fc: a typical value (floating point) */
    *fc=0; if(!(zb>za)) return 0;
    if(za<c->p0[4] && zb>c->p0[4]){ double c1,c2, u=fmin_band(c,type,lo,hi,za,c->p0[4],&c1), v=fmin_band(c,type,lo,hi,c->p0[4],zb,&c2); *fc=0.5*(c1+c2); return u<v?u:v; }
    Box B; if(!make_box(c,lo,hi,za,zb,&B)) return 0;
    /* make_box takes symmetric intervals inside the box; for a bound on all of it enlarge the half-widths outward */
    for(int i=0;i<4;i++) B.hw[i]=fmax(up_add(hi[i],-B.pc[i]),up_add(B.pc[i],-lo[i]));
    B.hw[4]=fmax(up_add(zb,-B.pc[4]),up_add(B.pc[4],-za));
    BoxF f; box_build(c,&B,type,&f);
    int kb=0; for(int k=1;k<f.nb;k++) if(f.Lam[k]>f.Lam[kb]) kb=k;
    if(f.Lam[kb]>0 && f.C>=2) *fc=G_pt(f.C).lo-G_pt(f.C+f.Lam[kb]).hi;
    return fmin_box(&f,&B);
}
/* rho-weighted measure of the allowed part of Q x [zl,zh]: lower bounds (Lemma B and its variants for right boxes) */
static double zB_corner_lo(const double*lo,const double*hi,int cidx,double zh){
    double xq=(cidx&1)?hi[0]:lo[0], rq=(cidx&2)?hi[1]:lo[1], x2=(cidx&4)?hi[2]:lo[2], y2=(cidx&8)?hi[3]:lo[3];
    I r=isub(isub(ip(1.0),isqr(isub(ip(x2),ip(xq)))),isqr(isub(ip(y2),ip(rq)))); double z=sq_dn(r.lo); return z<zh? z:zh;
}
static double leaf_measure(int type,const double*lo,const double*hi,double zl,double zh,int allB,int allA){
    I vol=ip(1.0); for(int i=0;i<4;i++) vol=imul(vol,isub(ip(hi[i]),ip(lo[i])));
    double rl=lo[1], rh=hi[1]; I Wlo=iadd(idiv(ip(rl),ip(3.0)),idiv(ip(rh),ip(6.0))), Whi=iadd(idiv(ip(rl),ip(6.0)),idiv(ip(rh),ip(3.0)));
    I rc=iscale(iadd(ip(rl),ip(rh)),0.5);
    I Blo=ip(0.0), Bhi=ip(0.0);
    if(allB){ for(int c=0;c<16;c++){ double z=zB_corner_lo(lo,hi,c,zh); if(c&2) Bhi=iadd(Bhi,ip(z)); else Blo=iadd(Blo,ip(z)); }
        Blo=iscale(Blo,0.125); Bhi=iscale(Bhi,0.125); if(MUT==18){ Blo=ip(zh); Bhi=ip(zh); } }
    if(type!=1){        /* left: [max(zl,zA), min(zh,zB)] */
        if(!allB) return 0;
        double cx=0.5*(lo[2]+hi[2]), cy=0.5*(lo[3]+hi[3]), n3=1-cx*cx-cy*cy; n3= n3<0.0025? 0.05 : sqrt(n3);
        I nn=isqrt(iadd(iadd(isqr(ip(cx)),isqr(ip(cy))),isqr(ip(n3)))); I Ab=ip(0.0);
        for(int c=0;c<4;c++){ double x2=(c&1)?hi[2]:lo[2], y2=(c&2)?hi[3]:lo[3];
            I v=idiv(isub(isub(nn,imul(ip(cx),ip(x2))),imul(ip(cy),ip(y2))),ip(n3)); double z=v.hi>zl? v.hi:zl; Ab=iadd(Ab,ip(z)); }
        Ab=iscale(Ab,0.25);
        I M=imul(vol, iadd(imul(Wlo,isub(Blo,Ab)),imul(Whi,isub(Bhi,Ab)))); return M.lo>0? M.lo:0;
    }
    double Ma=0, Mb=0;
    if(allA){ I s=ip(0.0); for(int c=0;c<4;c++){ double x2=(c&1)?hi[2]:lo[2], y2=(c&2)?hi[3]:lo[3];
            I r=isub(isub(ip(1.0),isqr(ip(x2))),isqr(ip(y2))); double z=sq_dn(r.lo); if(z>zh) z=zh; s=iadd(s,ip(z)); }
        s=iscale(s,0.25); I M=imul(vol,imul(rc,isub(s,ip(zl)))); Ma=M.lo; }
    if(allB){ I M=imul(vol, isub(iadd(imul(Wlo,Blo),imul(Whi,Bhi)),imul(rc,ip(zl)))); Mb=M.lo; }
    double M=Ma>Mb?Ma:Mb; return M>0?M:0;
}
/* ranges over Q of zA = sqrt(max(0, 1 - x2^2 - y2^2)) and zB = sqrt(1 - (x2-x_q)^2 - (y2-rho_q)^2); zB = -1 where it is not real */
static void zranges(const double*lo,const double*hi,double*zAmin,double*zAmax,double*zBmin,double*zBmax,int*allA,int*allB,int*someB){
    double ymin=(lo[3]<=0&&hi[3]>=0)? 0 : fmin(fabs(lo[3]),fabs(hi[3])), ymax=fmax(fabs(lo[3]),fabs(hi[3]));
    double aMax=up_add(up_add(1.0,-dn_mul(lo[2],lo[2])),-dn_mul(ymin,ymin)), aMin=dn_add(dn_add(1.0,-up_mul(hi[2],hi[2])),-up_mul(ymax,ymax));
    *zAmax=sq_up(aMax); *zAmin=sq_dn(aMin);
    double dxl=dn_add(lo[2],-hi[0]), dxh=up_add(hi[2],-lo[0]), dyl=dn_add(lo[3],-hi[1]), dyh=up_add(hi[3],-lo[1]);
    double dxmin=(dxl<=0&&dxh>=0)?0:fmin(fabs(dxl),fabs(dxh)), dxmax=fmax(fabs(dxl),fabs(dxh));
    double dymin=(dyl<=0&&dyh>=0)?0:fmin(fabs(dyl),fabs(dyh)), dymax=fmax(fabs(dyl),fabs(dyh));
    double bMax=up_add(up_add(1.0,-dn_mul(dxmin,dxmin)),-dn_mul(dymin,dymin)), bMin=dn_add(dn_add(1.0,-up_mul(dxmax,dxmax)),-up_mul(dymax,dymax));
    *allB=(bMin>=0); *someB=(bMax>=0); *allA=(aMin>=0);
    *zBmin=*allB? sq_dn(bMin) : -1; *zBmax=*someB? sq_up(bMax) : -1;
}
/* a second lower bound of the same measure, by a 4 x 4 x 4 x 4 grid on Q: on each part the allowed length is at least
   (min(zh, zBmin) - max(zl, zAmax))^+ (left) or (min(zh, max(zAmin, zBmin)) - zl)^+ (right), with the extremes over the part */
static double grid_measure(int type,const double*lo,const double*hi,double zl,double zh){
    enum{NG=4}; double e[4][NG+1];
    for(int i=0;i<4;i++){ for(int t=0;t<=NG;t++) e[i][t]=lo[i]+(hi[i]-lo[i])*t/NG; e[i][0]=lo[i]; e[i][NG]=hi[i]; }
    double s=0, l2[4], h2[4];
    for(int a=0;a<NG;a++){ l2[0]=e[0][a]; h2[0]=e[0][a+1]; for(int b=0;b<NG;b++){ l2[1]=e[1][b]; h2[1]=e[1][b+1];
        I wq=imul(isub(ip(h2[0]),ip(l2[0])), imul(isub(ip(h2[1]),ip(l2[1])), iscale(iadd(ip(l2[1]),ip(h2[1])),0.5)));     /* Int rho dq over the part */
        if(!(wq.lo>0)) continue;
        for(int c=0;c<NG;c++){ l2[2]=e[2][c]; h2[2]=e[2][c+1]; for(int d=0;d<NG;d++){ l2[3]=e[3][d]; h2[3]=e[3][d+1];
            double zAmin,zAmax,zBmin,zBmax,len; int aA,aB,sB; zranges(l2,h2,&zAmin,&zAmax,&zBmin,&zBmax,&aA,&aB,&sB);
            if(type==1){ double ct=zAmin>zBmin? zAmin:zBmin; len=dn_add(ct<zh?ct:zh,-zl); }
            else { if(!aB) continue; len=dn_add(zBmin<zh?zBmin:zh, -(zAmax>zl?zAmax:zl)); }
            if(!(len>0)) continue;
            double w2=dn_mul(dn_add(h2[2],-l2[2]),dn_add(h2[3],-l2[3])); if(!(w2>0)) continue;
            s=dn_add(s, dn_mul(dn_mul(wq.lo,w2),len)); } } } }
    return s;
}
static double leaf_measure_ref(int type,const double*lo,const double*hi,double zl,double zh){   /* floating point estimate (test 3) */
    enum{NG=6}; double s=0;
    for(int a=0;a<NG;a++) for(int b=0;b<NG;b++) for(int c=0;c<NG;c++) for(int d=0;d<NG;d++){
        double xq=lo[0]+(hi[0]-lo[0])*(a+0.5)/NG, rq=lo[1]+(hi[1]-lo[1])*(b+0.5)/NG, x2=lo[2]+(hi[2]-lo[2])*(c+0.5)/NG, y2=lo[3]+(hi[3]-lo[3])*(d+0.5)/NG;
        double ra=1-x2*x2-y2*y2, rb=1-(x2-xq)*(x2-xq)-(y2-rq)*(y2-rq); double zA=ra>0?sqrt(ra):0, len;
        if(type!=1){ if(rb<0) len=0; else { double t=fmin(zh,sqrt(rb))-fmax(zl,zA); len=t>0?t:0; } }
        else { double zm=zA; if(rb>=0 && sqrt(rb)>zm) zm=sqrt(rb); double t=fmin(zh,zm)-zl; len=t>0?t:0; }
        s+=rq*len; }
    return s/(NG*NG*NG*NG)*(hi[0]-lo[0])*(hi[1]-lo[1])*(hi[2]-lo[2])*(hi[3]-lo[3]);
}
static double proc(Acc*A,Cell*c,int*built,const double*lo,const double*hi,int depth,int xd){
    /* q in R */
    double n2max=up_add(up_mul(hi[0],hi[0]),up_mul(hi[1],hi[1])), n2min=dn_add(dn_mul(lo[0],lo[0]),dn_mul(lo[1],lo[1]));
    if(n2min>=1) return 0;
    int split=0, type;
    if(n2max>1 && !(MUT==25 && xd>=XD)) split=1;      /* MUT 25: a box cut by the circle |q| = 1 is used whole */
    if(lo[2]>=hi[0]) type=1; else if(hi[2]<=lo[0]) type=0; else type=2;
    /* every cell is cut once, at its centre; a mixed box is split in (x_q, x2), at most XD times, before any test on z2
       (its parts with x2 > x_q are right boxes, and the tests below for a mixed box look at the part |q2| >= 1 only) */
    if(depth<1){ double s=0, mid[4]; for(int i=0;i<4;i++) mid[i]=0.5*(lo[i]+hi[i]);
        for(int ch=0;ch<16;ch++){ double l2[4],h2[4]; for(int i=0;i<4;i++){ if(ch>>i&1){ l2[i]=mid[i]; h2[i]=hi[i]; } else { l2[i]=lo[i]; h2[i]=mid[i]; } }
            s=dn_add(s,proc(A,c,built,l2,h2,depth+1,0)); }
        return s; }
    if(type==2 && !split && xd<XD){ double s=0;
        for(int ch=0;ch<4;ch++){ double l2[4],h2[4]; memcpy(l2,lo,sizeof l2); memcpy(h2,hi,sizeof h2);
            double m0=0.5*(lo[0]+hi[0]), m1=0.5*(lo[2]+hi[2]);
            if(ch&1) l2[0]=m0; else h2[0]=m0;
            if(ch&2) l2[2]=m1; else h2[2]=m1;
            s=dn_add(s,proc(A,c,built,l2,h2,depth,xd+1)); }
        return s; }
    double zl=c->p0[4]-eta, zh=c->p0[4]+eta;
    double zAmin,zAmax,zBmin,zBmax; int allA,allB,someB; zranges(lo,hi,&zAmin,&zAmax,&zBmin,&zBmax,&allA,&allB,&someB);
    double z0, z1; int full;
    if(type==1){        /* allowed z2: [0, max(zA, zB)] */
        double top=zAmax>zBmax? zAmax:zBmax; if(top<=zl) return 0;
        double ct=zAmin>zBmin? zAmin:zBmin; if(MUT==20) ct=top;
        z0=zl; z1=ct<zh? ct:zh; full=(z1>=zh);
    } else {            /* allowed z2: [zA, zB] (for mixed boxes only this part is used) */
        if(!someB) return 0;
        double hl=zAmin>zl? zAmin:zl, hh=zBmax<zh? zBmax:zh; if(hl>=hh) return 0;
        z0=zAmax>zl? zAmax:zl; z1=allB? (zBmin<zh? zBmin:zh) : -1; if(MUT==19) z0=zAmin>zl? zAmin:zl;
        full=(z0<=zl && z1>=zh);
    }
    if(split){
        /* a box cut by the circle |q| = 1 is split in (x_q, rho_q) only, at most XD times */
        if(xd<XD){ int d0=0, d1=1; double s=0;
            for(int ch=0;ch<4;ch++){ double l2[4],h2[4]; memcpy(l2,lo,sizeof l2); memcpy(h2,hi,sizeof h2);
                double m0=0.5*(lo[d0]+hi[d0]), m1=0.5*(lo[d1]+hi[d1]);
                if(ch&1) l2[d0]=m0; else h2[d0]=m0;
                if(ch&2) l2[d1]=m1; else h2[d1]=m1;
                s=dn_add(s,proc(A,c,built,l2,h2,depth,xd+1)); }
            return s; }
        {   /* still cut by the circle: two rectangles inside the disc, [xl,xh] x [rl,r1] and [xl,x1] x [r1,rh], are kept */
            double r1=sq_dn(dn_add(1.0,-up_mul(hi[0],hi[0]))), s=0; while(r1>0 && up_add(up_mul(hi[0],hi[0]),up_mul(r1,r1))>1) r1=nextafter(r1,0);
            if(r1>hi[1]) r1=hi[1];
            if(r1>lo[1]){ double l2[4],h2[4]; memcpy(l2,lo,sizeof l2); memcpy(h2,hi,sizeof h2); h2[1]=r1; s=dn_add(s,proc(A,c,built,l2,h2,depth,xd)); }
            double rb=r1>lo[1]? r1:lo[1];
            double x1=sq_dn(dn_add(1.0,-up_mul(hi[1],hi[1]))); while(x1>0 && up_add(up_mul(x1,x1),up_mul(hi[1],hi[1]))>1) x1=nextafter(x1,0);
            if(x1>hi[0]) x1=hi[0];
            if(x1>lo[0] && rb<hi[1]){ double l2[4],h2[4]; memcpy(l2,lo,sizeof l2); memcpy(h2,hi,sizeof h2); l2[1]=rb; h2[0]=x1; s=dn_add(s,proc(A,c,built,l2,h2,depth,xd)); }
            return s; }
    }
    if(!*built){ build_cell(c,c->i,c->j,c->k,c->l,c->m); *built=1; A->ncell++; }
    if(full && type!=2) return eval_box(A,c,type,lo,hi,zl,zh);
    /* leaf: cell rule on the core Q x [z0,z1], and (lower bound of f) x (lower bound of the weighted measure) on the bands
       of the leaf below and above the core (Lemma B applied to each band).  If the estimated loss on the bands is large
       and the depth allows it, the box is split into 16 instead (a floating point decision). */
    double tot=0, loss=0;
    int hascore=(z1>z0); if(hascore) tot=eval_box(A,c,type,lo,hi,z0,z1);
    double band[2][2]; int nband=0;
    if(type==1){ double top=zAmax>zBmax? zAmax:zBmax; double ht=top<zh? top:zh; band[0][0]=hascore? z1:zl; band[0][1]=ht; nband=1; }
    else { double hl=zAmin>zl? zAmin:zl, hh=zBmax<zh? zBmax:zh;
        if(hascore){ band[0][0]=hl; band[0][1]=z0; band[1][0]=z1; band[1][1]=hh; nband=2; } else { band[0][0]=hl; band[0][1]=hh; nband=1; } }
    for(int t=0;t<nband;t++){ double za=band[t][0], zb=band[t][1]; if(!(zb>za)) continue;
        double M=leaf_measure(type,lo,hi,za,zb,allB,allA);
        if(!(M>0) || !allB || (type==1 && !allA)){ double M2=grid_measure(type,lo,hi,za,zb); if(MUT==24) M2=grid_measure(1,lo,hi,za,zb); if(M2>M) M=M2; }
        double fc, fm=fmin_band(c,type,lo,hi,za,zb,&fc);
        /* without Lemma B the band is lost: estimate its weight by rho_c vol (zb - za) */
        double Mest=0.5*(lo[1]+hi[1])*(hi[0]-lo[0])*(hi[1]-lo[1])*(hi[2]-lo[2])*(hi[3]-lo[3])*(zb-za);
        if(!(M>0)){ loss+=0.5*fc*Mest; continue; }
        if(TEST==3){ double ref=leaf_measure_ref(type,lo,hi,za,zb); A->nchk++; if(M>ref*(1+2e-3)+1e-18){ A->nbad++; if(M/ref>A->worst) A->worst=M/ref; } }
        if(fm>0) tot=dn_add(tot,dn_mul(fm,M));
        loss+=M*(fc-fm); }
    if(depth<DMAX && type!=2 && loss>LTOL){ double s=0, mid[4]; for(int i=0;i<4;i++) mid[i]=0.5*(lo[i]+hi[i]);
        for(int ch=0;ch<16;ch++){ double l2[4],h2[4]; for(int i=0;i<4;i++){ if(ch>>i&1){ l2[i]=mid[i]; h2[i]=hi[i]; } else { l2[i]=lo[i]; h2[i]=mid[i]; } }
            s=dn_add(s,proc(A,c,built,l2,h2,depth+1,xd)); }
        return s; }
    A->nleaf++;
    return tot;
}

/* ================= reference values (floating point, round to nearest) for the tests ================= */
static double asimp(double (*f)(double,void*),void*ctx,double a,double b,double fa,double fm,double fb,double tol,int depth){
    double m=0.5*(a+b), l=0.5*(a+m), r=0.5*(m+b), fl=f(l,ctx), fr=f(r,ctx);
    double S1=(b-a)*(fa+4*fm+fb)/6, S2=(b-a)*(fa+4*fl+2*fm+4*fr+fb)/12;
    if(depth<=0 || fabs(S2-S1)<=15*tol) return S2+(S2-S1)/15;
    return asimp(f,ctx,a,m,fa,fl,fm,tol/2,depth-1)+asimp(f,ctx,m,b,fm,fr,fb,tol/2,depth-1);
}
static double quad(double (*f)(double,void*),void*ctx,double a,double b,double tol){ if(!(a<b)) return 0; int n=16; double s=0;
    for(int t=0;t<n;t++){ double u=a+(b-a)*t/n, v=a+(b-a)*(t+1)/n; s+=asimp(f,ctx,u,v,f(u,ctx),f(0.5*(u+v),ctx),f(v,ctx),tol/n,40); } return s; }
typedef struct { double x1,x2,d; } LensCtx;
static double f_area(double s,void*c){ LensCtx*L=c; return areaf(s,L->x1,L->x2,L->d); }
static double ref_slice(double x1,double x2,double d,double sa,double sb){ LensCtx L={x1,x2,d}; double lo=fmax(sa,fmax(x1,x2)-1), hi=fmin(sb,fmin(x1,x2)+1); return quad(f_area,&L,lo,hi,1e-12); }
typedef struct { const P5*p; double s; } T3Ctx;
static double f_chord(double y,void*c){ T3Ctx*t=c; return chordf(t->s,y,t->p); }
static double f_t3area(double s,void*c){ T3Ctx t=*(T3Ctx*)c; t.s=s; double ya,yb; if(!tri_yext(s,t.p,&ya,&yb)) return 0; return quad(f_chord,&t,ya,yb,1e-10); }
static double ref_T3(const P5*p){ T3Ctx t={p,0}; double lo=fmax(fmax(p->xq,p->x2),0.0)-1; return quad(f_t3area,&t,lo,0.0,1e-9); }
static double capf(double x){ return x>=1?0: M_PI*(2-3*x+x*x*x)/3; }
static double Vf(double x){ return M_PI*(x-x*x*x/3); }
static double Gf(double c,int der){ int n=4000; double s=0, T=2.5; for(int t=0;t<=n;t++){ double r=T*t/n, w=(t==0||t==n)?1:(t&1?4:2); double v=pow(r,6+3*der)*exp(-c*r*r*r); s+=w*v; } s*=T/n/3; return (der&1)? -s:s; }
typedef struct { double J0,slab,J2,E,cap2,capq,I0,Jq,T3,c,L; } Ref;
static void ref_all(const double*p,Ref*r){
    double xq=p[0], rq=p[1], x2=p[2], y2=p[3], z2=p[4]; P5 P={xq,rq,x2,y2,z2};
    r->J0=ref_slice(0,xq,fabs(rq),-3,0); r->slab=M_PI*(x2-((x2-xq)*(x2-xq)*(x2-xq)+xq*xq*xq)/3);
    r->J2=ref_slice(0,xq,fabs(rq),0,x2); r->E=Vf(x2)-Vf(xq); r->cap2=capf(x2); r->capq=capf(xq);
    r->I0=ref_slice(0,x2,sqrt(y2*y2+z2*z2),-3,0); r->Jq=ref_slice(xq,x2,sqrt((y2-rq)*(y2-rq)+z2*z2),-3,0); r->T3=ref_T3(&P);
    r->c=4*M_PI/3-r->J0+r->slab-r->J2+(r->E>0?r->E:0); r->L=r->cap2-r->I0-r->Jq+r->T3;
}
static double lf_val(const LF*f,const double*d,int upper){ double s=upper? f->c.hi : f->c.lo; for(int i=0;i<5;i++) s+=f->a[i].lo*d[i]+(upper?1:-1)*(f->a[i].hi-f->a[i].lo)*fabs(d[i]); return s; }

/* TEST 1: pointwise.  Every linear form of a random box of a random cell against the reference at random points of the box.
   NEAR=1: only cells in which a secant node of I0, Jq, J0, J2 or T3 is not certified (lower bound 0) while the centre value is positive */
static int test_pointwise(long NTEST,uint64_t seed){
    long bad=0, done=0; double worst=0; const char*wname="-"; long cnt[16]={0}; double slack[16]={0}; int NEAR=getenv("NEAR")? atoi(getenv("NEAR")):0;
    #pragma omp parallel
    { iv_init(); Acc A; memset(&A,0,sizeof A); A.rng=seed*2654435761u+omp_get_thread_num()*7919+1;
      #pragma omp for schedule(dynamic,8)
      for(long t=0;t<NTEST;t++){
          int i,j,k,l,m; double p0[5]; Cell c;
          for(;;){ i=(int)(urand(&A)*NX); j=(int)(urand(&A)*NX); k=(int)(urand(&A)*NX); l=(int)(urand(&A)*3*NX)-NX; m=(int)(urand(&A)*NX);
              p0[0]=xn(i); p0[1]=xn(j); p0[2]=xn(k); p0[3]=xn(l); p0[4]=xn(m);
              if((k+1)*h>1) continue;
              if(p0[0]*p0[0]+p0[1]*p0[1]>1.1) continue;
              double n2=p0[2]*p0[2]+p0[3]*p0[3]+p0[4]*p0[4], d2=(p0[2]-p0[0])*(p0[2]-p0[0])+(p0[3]-p0[1])*(p0[3]-p0[1])+p0[4]*p0[4];
              if(!(d2<1.2 || n2<1.1)) continue;
              build_cell(&c,i,j,k,l,m);
              if(NEAR){ int z=0; const Sec*S[5]={&c.SI0,&c.SJq,&c.SJ0,&c.SJ2,&c.ST3};
                  for(int q=0;q<5;q++){ if(!(S[q]->p0>0)) continue; for(int u=0;u<S[q]->n;u++){ double H=(q==3)?2*h:(q==4)?3*h:h;
                      /* a node value 0 shows as slope p0/H (upper kind: sp; lower kind: sm) or -p0/H */
                      if(fabs(fabs(S[q]->sp[u])*H-S[q]->p0)<1e-12*S[q]->p0 || fabs(fabs(S[q]->sm[u])*H-S[q]->p0)<1e-12*S[q]->p0) z=1; } }
                  if(!z) continue; }
              break; }
          for(int rep=0;rep<3;rep++){
              /* a random box of the cell: 1 or 2 halvings in the first four variables, half of the cell or less in z2 */
              double lo[4],hi[4]; for(int u=0;u<4;u++){ lo[u]=p0[u]-eta; hi[u]=p0[u]+eta; int nd=1+(int)(urand(&A)*2);
                  for(int q=0;q<nd;q++){ double md=0.5*(lo[u]+hi[u]); if(urand(&A)<0.5) hi[u]=md; else lo[u]=md; } }
              double z0,z1; if(urand(&A)<0.5){ z0=p0[4]-eta*urand(&A); z1=p0[4]; if(urand(&A)<0.5) z0=p0[4]-eta; } else { z0=p0[4]; z1=p0[4]+eta*urand(&A); if(urand(&A)<0.5) z1=p0[4]+eta; }
              if(MUT==23){ for(int u=0;u<4;u++){ lo[u]=p0[u]-eta; hi[u]=p0[u]+eta; } z0=p0[4]-eta; z1=p0[4]+eta; }
              int type= lo[2]>=hi[0]? 1 : hi[2]<=lo[0]? 0 : 2;
              Box B; if(!make_box(&c,lo,hi,z0,z1,&B)) continue;
              BoxF f; box_build(&c,&B,type,&f);
              double d[5], p[5]; for(int u=0;u<5;u++){ double r=urand(&A); d[u]= (rep==0? (r<0.5?-1:1) : (2*r-1))*B.hw[u]; p[u]=B.pc[u]+d[u]; }
              fesetround(FE_TONEAREST); Ref R; ref_all(p,&R); fesetround(FE_DOWNWARD);
              double Epos=R.E>0?R.E:0, cref= type==1? R.c-Epos+R.E : type==0? R.c-Epos : R.c;
              struct { const char*name; double bound, ref; int upper; int on; } T[]={
                  {"J0 lower",lf_val(&f.J0L,d,0),R.J0,0,1}, {"slab upper",lf_val(&f.slabU,d,1),R.slab,1,1}, {"J2 lower",lf_val(&f.J2L,d,0),R.J2,0,1},
                  {"E upper",lf_val(&f.EU,d,1),R.E,1,1}, {"cap(x2) lower",lf_val(&f.cap2L,d,0),R.cap2,0,1}, {"cap(xq) upper",lf_val(&f.capqU,d,1),R.capq,1,1},
                  {"I0 upper",lf_val(&f.I0U,d,1),R.I0,1,1}, {"Jq upper",lf_val(&f.JqU,d,1),R.Jq,1,1}, {"T3 lower",f.hT3? lf_val(&f.T3L,d,0):0,R.T3,0,f.hT3},
                  {"c_W upper",f.C+f.a[0]*d[0]+f.a[1]*d[1]+f.a[2]*d[2]+f.a[3]*d[3]+f.a[4]*d[4], cref,1,1},
                  {"L branch 1",0,R.L,0,0},{"L branch 2",0,R.L,0,0},{"L branch 3",0,R.L,0,0}, {"f lower on the box",0,0,0,0} };
              if(R.L>0 && cref>=2){ double fc, fm=fmin_band(&c,type,lo,hi,z0,z1,&fc); fesetround(FE_TONEAREST); T[13].ref=Gf(cref,0)-Gf(cref+R.L,0); fesetround(FE_DOWNWARD); T[13].bound=fm; T[13].on=1; }
              for(int b=0;b<f.nb;b++){ double s=f.Lam[b]; for(int u=0;u<5;u++) s+=f.b[b][u]*d[u]; T[10+b].bound=s; T[10+b].on=1; }
              for(int q=0;q<14;q++) if(T[q].on){ double viol= T[q].upper? T[q].ref-T[q].bound : T[q].bound-T[q].ref;
                  #pragma omp critical
                  { cnt[q]++; slack[q]-=viol; if(viol>2e-8){ bad++; if(viol>worst){ worst=viol; wname=T[q].name; } } } }
          }
          #pragma omp atomic
          done++;
      } }
    printf("TEST 1 pointwise%s: %ld cells x 3 boxes, 13 linear forms and the lower bound of f each; violations above 2e-8: %ld (worst %.3e in \"%s\")\n",NEAR?" (cells with an uncertified node)":"",done,bad,worst,wname);
    printf("   comparisons per form:"); for(int q=0;q<14;q++) printf(" %ld",cnt[q]); printf("\n");
    printf("   mean slack per form :"); for(int q=0;q<14;q++) printf(" %.2e",cnt[q]? slack[q]/cnt[q]:0); printf("\n");
    return bad==0;
}
/* TEST 2: Lemma R against Gauss-Legendre quadrature of rho Phi(chat, Lhat), random data */
static int test_rule(long NTEST,uint64_t seed){
    static const double gx[5]={-0.9061798459386640,-0.5384693101056831,0,0.5384693101056831,0.9061798459386640}, gw[5]={0.2369268850561891,0.4786286704993665,0.5688888888888889,0.4786286704993665,0.2369268850561891};
    Acc A; memset(&A,0,sizeof A); A.rng=seed*77+5; long bad=0; double worst=0, minratio=1e9, maxratio=0;
    for(long t=0;t<NTEST;t++){ double C=2.2+3*urand(&A), Lam=0.01+0.4*urand(&A), a[5], b[5], w[5]; for(int i=0;i<5;i++){ a[i]=3*(2*urand(&A)-1); b[i]=2*(2*urand(&A)-1); w[i]=h*pow(0.25,(int)(3*urand(&A))); }
        double rhoc=w[1]/2+urand(&A);
        double v=ruleR_raw(C,a,Lam,b,w,rhoc);
        fesetround(FE_TONEAREST); double q=0; int ix[5];
        for(ix[0]=0;ix[0]<5;ix[0]++) for(ix[1]=0;ix[1]<5;ix[1]++) for(ix[2]=0;ix[2]<5;ix[2]++) for(ix[3]=0;ix[3]<5;ix[3]++) for(ix[4]=0;ix[4]<5;ix[4]++){
            double cc=C, ll=Lam, wt=1; for(int i=0;i<5;i++){ double dd=0.5*w[i]*gx[ix[i]]; cc+=a[i]*dd; ll+=b[i]*dd; wt*=0.5*w[i]*gw[ix[i]]; }
            double rho=rhoc+0.5*w[1]*gx[ix[1]]; double c7=pow(cc,-7.0/3), s7=pow(cc+ll,-7.0/3); q+=wt*rho*1.190639348758999/3*(c7-s7); }
        fesetround(FE_DOWNWARD);
        if(v>0 && v>q*(1+1e-9)){ bad++; if(q>0 && v/q>worst) worst=v/q; }   /* v = 0 means: the bracket was negative, the box counts 0 */ if(v>0){ if(v/q<minratio) minratio=v/q; if(v/q>maxratio) maxratio=v/q; } }
    printf("TEST 2 cell rule: %ld random boxes; rule above quadrature: %ld (worst ratio %.9f); ratio rule/quadrature in [%.6f, %.9f]\n",NTEST,bad,worst,minratio,maxratio);
    return bad==0;
}
/* TEST 5: G enclosures against Simpson quadrature of the definition */
static int test_G(void){ int bad=0; double w=0;
    for(double c=2.0;c<=8.0;c+=0.37){ I g=G_pt(c), g1=G1_pt(c); double g2=G2_up(c); fesetround(FE_TONEAREST); double r0=Gf(c,0), r1=Gf(c,1), r2=Gf(c,2); fesetround(FE_DOWNWARD);
        if(MUT==21){ g.lo*=1.001; }
        if(!(g.lo<=r0*(1+1e-10) && g.hi>=r0*(1-1e-10))) bad++; if(!(g1.lo<=r1*(1-1e-10) && g1.hi>=r1*(1+1e-10))) bad++; if(!(g2>=r2*(1-1e-10))) bad++;
        if(fabs(g.hi-g.lo)/r0>w) w=fabs(g.hi-g.lo)/r0; }
    printf("TEST 5 G, G', G'' enclosures against quadrature at 17 values of c: failures %d (largest relative width of G %.2e)\n",bad,w); return bad==0; }
/* TEST 4: the formulas for c_W and L against Monte Carlo volumes of the sets of the definition (PROOF_W.md, sections 2, 4, 5) */
static int test_defs(long NS,uint64_t seed){
    Acc A; memset(&A,0,sizeof A); A.rng=seed*1234567+99; int bad=0; double worst=0;
    fesetround(FE_TONEAREST);
    for(int t=0;t<10;t++){ double p[5];
        for(;;){ p[0]=urand(&A); p[1]=urand(&A); p[2]=urand(&A); p[3]=3*urand(&A)-1; p[4]=urand(&A); if(in_DW(p)) break; }
        double xq=p[0], rq=p[1], x2=p[2], y2=p[3], z2=p[4]; Ref R; ref_all(p,&R);
        long nc=0, nL=0; double bx0=-1, bx1=2, by0=-2, by1=3, bz0=-1, bz1=2, vol=(bx1-bx0)*(by1-by0)*(bz1-bz0);
        for(long s=0;s<NS;s++){ double a=bx0+(bx1-bx0)*urand(&A), b=by0+(by1-by0)*urand(&A), c=bz0+(bz1-bz0)*urand(&A);
            int in0=(a*a+b*b+c*c<=1), inq=((a-xq)*(a-xq)+(b-rq)*(b-rq)+c*c<=1), in2=((a-x2)*(a-x2)+(b-y2)*(b-y2)+(c-z2)*(c-z2)<=1);
            /* regions of Lemma W2: H, R_{<x_q}, P(q), W(q)_{<x2};  and P2 */
            int inH=(in0&&a<0), inR=(in0&&a>=0&&a<xq), inP=(inq&&a<0&&!in0), inW=(a>=0&&a<x2&&((in0&&a>xq)||(inq&&!in0)));
            if(inH||inR||inP||inW) nc++; if(in2&&a<0&&!in0&&!inq) nL++; }
        double cmc=vol*nc/NS, Lmc=vol*nL/NS, sc=vol*sqrt((double)nc/NS*(1-(double)nc/NS)/NS), sL=vol*sqrt((double)nL/NS/NS)+1e-9;
        double e1=fabs(cmc-R.c)/sc, e2=fabs(Lmc-R.L)/sL; if(MUT==22){ e1=fabs(cmc-(R.c-(R.E>0?R.E:0)))/sc; }
        printf("   p = (%.3f %.3f %.3f %+.3f %.3f)  c_W formula %.5f  Monte Carlo %.5f (%.1f sigma)   L formula %.5f  Monte Carlo %.5f (%.1f sigma)\n",xq,rq,x2,y2,z2,R.c,cmc,e1,R.L,Lmc,e2);
        if(e1>4.5||e2>4.5) bad++; if(e1>worst) worst=e1; if(e2>worst) worst=e2; }
    fesetround(FE_DOWNWARD);
    printf("TEST 4 formulas against Monte Carlo of the definitions at 10 points, %ld samples each: deviations above 4.5 sigma: %d (largest %.1f sigma)\n",NS,bad,worst);
    return bad==0;
}

int main(int argc,char**argv){
    if(argc<3){ fprintf(stderr,"usage: c2w HM HK [DMAX]\n"); return 1; }
    int HM=atoi(argv[1]), HK=atoi(argv[2]); if(argc>3) DMAX=atoi(argv[3]);
    if(getenv("MUT")) MUT=atoi(getenv("MUT")); if(getenv("TEST")) TEST=atoi(getenv("TEST"));
    if(getenv("NPJ")) NPJ=atoi(getenv("NPJ")); if(getenv("XD")) XD=atoi(getenv("XD")); if(getenv("LTOL")) LTOL=atof(getenv("LTOL")); if(getenv("NT3S")) NT3S=atoi(getenv("NT3S")); if(getenv("NT3Y")) NT3Y=atoi(getenv("NT3Y"));
    long NTEST=getenv("NTEST")? atol(getenv("NTEST")):(TEST==4? 4000000:2000); uint64_t seed=getenv("SEED")? (uint64_t)atol(getenv("SEED")):1;
    if(HM<1||HM>7||HK<2||HK>8||NPJ>64||NT3S>60||NT3Y>60||DMAX<0||DMAX>4){ fprintf(stderr,"bad arguments\n"); return 1; }
    iv_init();
    h=ldexp((double)HM,-HK); eta=h/2; NX=0; while(NX*h<1) NX++;
    printf("c2w: h = %d/2^%d = %.6f, cells per unit %d, DMAX = %d, NPJ = %d, T3 nodes %d x %d, MUT = %d, TEST = %d\n",HM,HK,h,NX,DMAX,NPJ,NT3S,NT3Y,MUT,TEST);
    if(TEST==2){ int ok=test_rule(NTEST,seed); printf(ok? "TEST PASSED\n":"TEST FAILED\n"); return ok?0:2; }
    if(TEST==5){ int ok=test_G(); printf(ok? "TEST PASSED\n":"TEST FAILED\n"); return ok?0:2; }
    if(TEST==4){ int ok=test_defs(NTEST,seed); printf(ok? "TEST PASSED\n":"TEST FAILED\n"); return ok?0:2; }
    build_tables();
    if(TEST==1){ int ok=test_pointwise(NTEST,seed); if(anyfail) ok=0; printf(ok? "TEST PASSED\n":"TEST FAILED\n"); return ok?0:2; }
    double t0=omp_get_wtime(); double total=0; long nR=0,nleaf=0,ncell=0,nchk=0,nbad=0; double worst=0;
    int lmin=-NX-1, lmax=2*NX+1; long stride=(TEST==3)? 37:1;
    #pragma omp parallel
    { iv_init(); Acc A; memset(&A,0,sizeof A); A.rng=seed*1000003+omp_get_thread_num()*101+7;
      #pragma omp for schedule(dynamic,1) collapse(2)
      for(int i=0;i<NX;i++) for(int j=0;j<NX;j++){
          double xl=i*h, rl=j*h; if(xl*xl+rl*rl>=1) continue;
          for(int k=0;k<NX;k++){ if((k+1)*h>1) continue;
              for(int l=lmin;l<=lmax;l++) for(int m=0;m<NX;m++){
                  if(stride>1 && ((long)i*7+j*11+k*13+l*17+m*19)%stride) continue;
                  Cell c; c.i=i; c.j=j; c.k=k; c.l=l; c.m=m; c.p0[4]=xn(m); int built=0;
                  double lo[4]={i*h,j*h,k*h,l*h}, hi[4]={(i+1)*h,(j+1)*h,(k+1)*h,(l+1)*h};
                  A.sum=dn_add(A.sum, proc(&A,&c,&built,lo,hi,0,0)); } } }
      #pragma omp critical
      { total=dn_add(total,A.sum); nR+=A.nR; nleaf+=A.nleaf; ncell+=A.ncell; nchk+=A.nchk; nbad+=A.nbad; if(A.worst>worst) worst=A.worst; if(iv_fail) anyfail=1; }
    }
    double gain=dn_mul(dn_mul(4.0,IPI.lo),total);
    printf("cells used %ld, boxes given to the cell rule %ld, leaves with a left-out part %ld, wall %.0f s\n",ncell,nR,nleaf,omp_get_wtime()-t0);
    if(TEST==3){ printf("TEST 3 domain and left-out measure (every %ldth cell): checks %ld, failures %ld (worst ratio %.4f)\n",stride,nchk,nbad,worst);
        int ok=(nbad==0); printf(ok? "TEST PASSED\n":"TEST FAILED\n"); return ok?0:2; }
    if(anyfail){ printf("FAILED: an interval operation was undefined; no bound\n"); return 1; }
    if(MUT){ printf("deliberate error %d: gain value %.10f is NOT a bound\n",MUT,gain); return 0; }
    printf("CERTIFIED: Gain_W >= %.10f\n",gain);         /* printed in round-down mode: the digits are cut */
    fesetround(FE_UPWARD);                               /* the bound of beta and its digits are rounded up */
    { volatile double b0=0.6721159872, g0=gain; double beta=b0-g0; printf("beta_MST(3) <= 0.6721159872 - Gain_W <= %.7f\n",beta); }
    return 0;
}
