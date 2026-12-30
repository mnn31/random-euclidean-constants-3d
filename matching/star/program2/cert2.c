/* Second program for the 113b lower bound (3D minimum matching), written from SPEC.md alone.

       beta >= (E r / 2) (1 + I1 - I2 + I3 + J),      a = 3/4,  b0 = 8/25.

   Interval arithmetic of iv.h (rounding downward, upper ends by negation); volumes of balls from ball3.h.
   Modes:
       test                         the test values of SPEC.md section 7, as enclosures
       er                           E r / 2 from below
       i1 KX NSUB                   I1 from below, one line for each x cell (width 2^-KX)
       i2 KX SX KS NU J0 J1         I2 from above for the x cells J0 <= j < J1 (NU = 0: with Vcut = 0)
       c2 KX SX KS NU J0 J1         the gain of Vcut in I2 from below (I2 = I2 with Vcut = 0, minus C2)
       i3 KX R NU NV M J0 J1        I3' from below for the x cells J0 <= j < J1
       jj KS KT NU P0 P1            J from below for the sigma cells P0 <= p < P1
       mc N SEED                    floating point Monte Carlo value of I3' (no certificate, for comparison only)
       sum FILE...                  adds part lines again and prints the final bound
   README.md states every inequality that is used. */
#include "ball3.h"
#include "ivexp.h"
#include <string.h>
#include <stdint.h>
#include <time.h>

static I B0c, IK;                               /* b0 = 8/25 and K = 4 pi / 3 */
static inline I ione(void){ return ip(1.0); }
static void consts(void){ B0c=idiv(ip(8.0),ip(25.0)); IK=idiv(iscale(IPI,4.0),ip(3.0)); }
/* b(x) = 1 - 4x/3,  c(x,s) = b(x) + 4(s-1)/3 */
static inline I ib(I x){ return isub(ione(), idiv(iscale(x,4.0),ip(3.0))); }
static inline I ic(I x,I s){ return iadd(ib(x), idiv(iscale(isub(s,ione()),4.0),ip(3.0))); }
static inline I imax2(I a,I b){ I r={fmax(a.lo,b.lo),fmax(a.hi,b.hi)}; return r; }
static inline I imin2(I a,I b){ I r={fmin(a.lo,b.lo),fmin(a.hi,b.hi)}; return r; }
/* cube root of a double y > 0: the library value is only a first guess, both ends are checked by multiplication */
static inline double cbrt_lo(double y){ double c=cbrt(y)*(1.0-0x1p-51); while(up_mul(up_mul(c,c),c)>y) c=c*(1.0-0x1p-50); return c; }
static inline double cbrt_hi(double y){ double c=up_mul(cbrt(y),1.0+0x1p-51); while(dn_mul(dn_mul(c,c),c)<y) c=up_mul(c,1.0+0x1p-50); return c; }
/* y^(-(n + 1/3)) = 1/(y^n cbrt y) for a double y > 0, n = 1, 2, 3: lower and upper value */
static inline double pw_lo(double y,int n){ double p=y; for(int k=1;k<n;k++) p=up_mul(p,y); return dn_div(1.0,up_mul(p,cbrt_hi(y))); }
static inline double pw_hi(double y,int n){ double p=y; for(int k=1;k<n;k++) p=dn_mul(p,y); return up_div(1.0,dn_mul(p,cbrt_lo(y))); }
static inline I ipw(I y,int n){ I r={pw_lo(y.hi,n),pw_hi(y.lo,n)}; return r; }      /* decreasing in y */
static inline I icube(I a){ return imul(a,isqr(a)); }
/* Bt(b) = b^3 (8 + 3b)/16, increasing in b >= 0 */
static inline I iBt(I b){ return iscale(imul(icube(b),iadd(ip(8.0),iscale(b,3.0))),0.0625); }
/* | A n B minus C | / K for three balls: radii rA, rB, rC, distances dAB, dAC, dBC of a real triangle */
static I vABnotC(I rA,I rB,I rC,I dAB,I dAC,I dBC){
    I l=b3_lens(rA,rB,dAB); if(l.hi<=0) return IZERO;
    I t=b3_T3(rA,rB,rC,dAB,dAC,dBC); I v=isub(l,t); if(v.lo<0) v.lo=0; if(v.hi>l.hi) v.hi=l.hi; if(v.lo>v.hi) v.lo=v.hi;
    return idiv(v,IK); }
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }
static I irat(double p,double q){ return idiv(ip(p),ip(q)); }
static void pr(const char *n,I v){ char a[64],b[64]; snprintf(a,sizeof a,"%.10f",v.lo); fesetround(FE_UPWARD); snprintf(b,sizeof b,"%.10f",v.hi); fesetround(FE_DOWNWARD); printf("  %-26s [%s, %s]\n",n,a,b); }
/* asin of a double in [-1, 1] */
static I iasin_pt(double v){ I h=iscale(IPI,0.5); if(v>=1) return h; if(v<=-1) return ineg(h);
    I V=ip(v); I s=isqrt(isub(ione(),isqr(V))); return iatan(idiv(V,s)); }

/* ---------- self check (mode chk): the bound of a cell against the integrand at a random point of the cell ---------- */
static long chk_every=0, chk_n=0, chk_bad=0, chk_dom=0; static double chk_worst=1e300;
static uint64_t rs=88172645463325252ull; static double rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return ((rs>>11)+0.5)/9007199254740992.0; }
static double mid(I a){ return 0.5*(a.lo+a.hi); }
static double f3_point(double x,double sq,double sz,double uq,double uz,double v,int *dom){   /* integrand of I3' without 7/pi s_q^2 s_z^2 */
    double b=1-4*x/3, cq=b+4*(sq-1)/3, cz=b+4*(sz-1)/3; *dom=1;
    double d2=sq*sq+sz*sz-2*sq*sz*(uq*uz+sqrt((1-uq*uq)*(1-uz*uz))*v), dq2=sq*sq+1-2*sq*uq, dz2=sz*sz+1-2*sz*uz;
    if(d2<cz*cz*(1-1e-12)||dq2<cq*cq*(1-1e-12)||dz2<cz*cz*(1-1e-12)||sq>sz||sz>1+4*x) *dom=0;
    double d=sqrt(d2), dq=sqrt(dq2), dz=sqrt(dz2);
    double U=mid(idiv(b3_U3(ip(sq),ip(cq),ip(cz),ip(sq),ip(sz),ip(d)),IK))-1;
    double Pq=mid(vABnotC(ip(b),ip(cq),ip(sq),ip(dq),ione(),ip(sq))), Pz=mid(vABnotC(ip(b),ip(cz),ip(sq),ip(dz),ione(),ip(sz)));
    double V=b*b*b-mid(idiv(b3_lens(ip(b),ip(sq),ione()),IK))-Pq-Pz; if(V<0) V=0;
    return pow(1+U,-10.0/3)-pow(1+U+V,-10.0/3); }

/* ---------- E r / 2 from below ----------
   Gamma(4/3) >= gamma(4/3, X) = X^(4/3) e^(-X) sum_{n>=0} X^n / (s (s+1) ... (s+n)),  s = 4/3  (all terms > 0,
   so every partial sum is a lower bound).  E r = Gamma(4/3) K^(-1/3). */
static double er_half_lo(void){
    double X=40.0; I s=irat(4.0,3.0); I term=idiv(ione(),s); double sum=0;
    for(int n=0;n<400;n++){ sum=sum+term.lo; term=idiv(iscale(term,X),iadd(s,ip(n+1.0))); }
    double g=dn_mul(dn_mul(dn_mul(X,cbrt_lo(X)),iexpneg_pt(X).lo),sum);
    double kinv=dn_div(1.0,cbrt_hi(IK.hi));
    return dn_mul(dn_mul(g,kinv),0.5); }

/* ---------- I1 from below ----------  integrand 1 - (1 + Bt(b(x)))^(-4/3) falls in x: value at the right end */
static double i1_xcell(int kx,int nsub,int j){
    double hx=ldexp(1.0,-kx), x0=j*hx, x1=x0+hx; double sum=0;
    for(int t=0;t<nsub;t++){ double a=x0+hx*t/nsub, b=x0+hx*(t+1)/nsub;      /* exact when nsub is a power of 2 */
        if(a>=B0c.lo) break; if(b>B0c.lo) b=B0c.lo;
        I y=iadd(ione(),iBt(ib(ip(b)))); double f=1.0-pw_hi(y.lo,1); if(f>0) sum=sum+(b-a)*f; }
    (void)x1; return sum; }

/* ---------- I2 from above ----------
   cell x in [xa, xb], s in [s0, s1], u in [u0, u1]:
   At >= At(c_lo, s0), c_lo = c(xb, s0);  Bt <= Bt(b(xa));  Vcut >= value at radii (b(xb), c_lo, 1) and
   distances (|z - e_1| largest, 1, s0);  u <= Ucap from above. */
static double i2_xcell(int kx,int sx,int ks,int nu,int j,long *cells){
    double hx=ldexp(1.0,-kx), X0=j*hx, X1=X0+hx; if(X0>=B0c.hi) return 0.0; if(X1>B0c.hi) X1=B0c.hi;
    double hs=ldexp(1.0,-ks), sum=0;
    for(int t=0;t<sx;t++){ double xa=X0+hx*t/sx, xb=X0+hx*(t+1)/sx; if(xa>=X1) break; if(xb>X1) xb=X1;
        double wx=up_add(xb,-xa); I bA=ib(ip(xa)), bB=ib(ip(xb)); double Bthi=iBt(ip(bA.hi)).hi, blo=bB.lo;
        double m1=up_add(1.0,up_mul(4.0,xb));
        for(int k=0;;k++){ double s0=1.0+k*hs, s1=s0+hs; if(s0>=m1) break;
            I S={s0,s1}; double clo=ic(ip(xb),ip(s0)).lo, chi=ic(ip(xa),ip(s1)).hi; if(clo<0) clo=0;
            I C={clo,chi};
            I Clo=ip(clo); I At=isub(icube(Clo),idiv(b3_lens(ione(),Clo,ip(s0)),IK)); double y1=1.0+At.lo; if(y1<1.0) y1=1.0;
            I uc=idiv(isub(iadd(isqr(S),ione()),isqr(C)),iscale(S,2.0)); double uhi=uc.hi; if(uhi>1) uhi=1; if(uhi<=-1) continue;
            double g1=pw_hi(y1,2), s2=up_mul(s1,s1), val;
            if(nu<=0){ double g2=pw_lo(up_add(y1,Bthi),2); val=up_mul(up_add(uhi,1.0),up_add(g1,-g2)); (*cells)++; }
            else { /* for u <= ut the balls B(e_1, b_lo) and B(z, c_lo) are apart on the whole cell, the bound of Vcut is 0: one block */
                I tt=idiv(isub(iadd(isqr(ip(s1)),ione()),isqr(iadd(ip(blo),Clo))),iscale(ip(s1),2.0)); double ut=tt.lo; if(ut<-1.0) ut=-1.0; if(ut>uhi) ut=uhi;
                { double g2=pw_lo(up_add(y1,Bthi),2); val=up_mul(up_add(ut,1.0),up_add(g1,-g2)); (*cells)++; }
                double wd=up_div(up_add(uhi,-ut),(double)nu);
                for(int i=0;i<nu;i++){ double u0=ut+i*wd, u1=up_add(ut,up_mul(i+1.0,wd)); if(u0>=uhi) break; if(u1>uhi) u1=uhi;
                    /* largest |z - e_1| on the cell: s = s1, u = u0 */
                    I d2=isub(iadd(isqr(ip(s1)),ione()),iscale(imul(ip(s1),ip(u0)),2.0)); double dhi=isqrt(d2).hi;
                    double vc=0;
                    if(dhi<=s0+1.0 && dhi>=s0-1.0 && dhi>0){ I D=ip(dhi); vc=vABnotC(ip(blo),Clo,ione(),D,ione(),ip(s0)).lo; if(vc<0) vc=0; }
                    double W=up_add(Bthi,-vc); if(W<0) W=0;
                    double g2=pw_lo(up_add(y1,W),2);
                    val=up_add(val,up_mul(up_add(u1,-u0),up_add(g1,-g2))); (*cells)++;
                    if(chk_every && (*cells)%chk_every==0){ double x=xa+(xb-xa)*rnd(), s=s0+hs*rnd(), u=u0+(u1-u0)*rnd(); double b=1-4*x/3, c=b+4*(s-1)/3;
                        if(s<1+4*x && s*s+1-2*s*u>=c*c){ double At=c*c*c-mid(idiv(b3_lens(ione(),ip(c),ip(s)),IK)), Bt=b*b*b*(8+3*b)/16;
                            double vcp=mid(vABnotC(ip(b),ip(c),ione(),ip(sqrt(s*s+1-2*s*u)),ione(),ip(s)));
                            double fp=pow(1+At,-7.0/3)-pow(1+At+Bt-vcp,-7.0/3); chk_n++; double mg=(g1-g2)-fp; if(mg<chk_worst) chk_worst=mg; if(mg<-1e-9) chk_bad++; } } } }
            sum=up_add(sum,up_mul(up_mul(up_mul(2.0*s2,val),hs),wx)); } }
    return sum; }

/* ---------- the gain of Vcut in I2, from below ----------
   I2 = I2(Vcut = 0) - C2,   C2 = integral of 2 s^2 ( g(Y - Vcut) - g(Y) ),  Y = 1 + At + Bt,  g(y) = y^(-7/3).
   g(y - v) - g(y) grows in v and falls in y (g is convex): Y from above, Vcut from below, cells inside the domain. */
static double c2_xcell(int kx,int sx,int ks,int nu,int j,long *cells){
    double hx=ldexp(1.0,-kx), X0=j*hx, hs=ldexp(1.0,-ks), sum=0;
    for(int t=0;t<sx;t++){ double xa=X0+hx*t/sx, xb=X0+hx*(t+1)/sx; if(xb>B0c.lo) xb=B0c.lo; if(!(xb>xa)) break;
        double wx=xb-xa; I bA=ib(ip(xa)), bB=ib(ip(xb)); double Bthi=iBt(ip(bA.hi)).hi, blo=bB.lo;
        long nsc=(long)floor(4.0*xa/hs);                                   /* s1 <= 1 + 4 xa */
        for(long k=0;k<nsc;k++){ double s0=1.0+k*hs, s1=s0+hs;
            double clo=ic(ip(xb),ip(s0)).lo, chi=ic(ip(xa),ip(s1)).hi; I Clo=ip(clo), Chi=ip(chi);
            I AtH=isub(icube(Chi),idiv(b3_lens(ione(),Chi,ip(s1)),IK)); double Yhi=up_add(up_add(1.0,AtH.hi),Bthi), gY=pw_hi(Yhi,2);
            I S={s0,s1}; I cm=ic(ip(xa),S); I uc=idiv(isub(iadd(isqr(S),ione()),isqr(cm)),iscale(S,2.0)); double ucap=uc.lo; if(ucap>1.0) ucap=1.0;
            I tt=idiv(isub(iadd(isqr(ip(s1)),ione()),isqr(iadd(ip(blo),Clo))),iscale(ip(s1),2.0)); double ut=tt.lo; if(ut<-1.0) ut=-1.0;
            if(!(ucap>ut)) continue;
            double wd=(ucap-ut)/nu, acc=0;
            for(int i=0;i<nu;i++){ double u0=ut+i*wd, u1=ut+(i+1)*wd;
                I d2=isub(iadd(isqr(ip(s1)),ione()),iscale(imul(ip(s1),ip(u0)),2.0)); double dhi=isqrt(d2).hi, vc=0, D=0;
                if(dhi<=s0+1.0 && dhi>=s0-1.0 && dhi>0) vc=vABnotC(ip(blo),Clo,ione(),ip(dhi),ione(),ip(s0)).lo;
                if(vc>0){ D=pw_lo(up_add(Yhi,-vc),2)-gY; if(D>0) acc=acc+(u1-u0)*D; else D=0; } (*cells)++;
                if(chk_every && (*cells)%chk_every==0){ double x=xa+wx*rnd(), s=s0+hs*rnd(), u=u0+(u1-u0)*rnd(); double b=1-4*x/3, c=b+4*(s-1)/3;
                    if(!(s<1+4*x && s*s+1-2*s*u>=c*c*(1-1e-12))) chk_dom++;
                    double At=c*c*c-mid(idiv(b3_lens(ione(),ip(c),ip(s)),IK)), Bt=b*b*b*(8+3*b)/16, vcp=mid(vABnotC(ip(b),ip(c),ione(),ip(sqrt(s*s+1-2*s*u)),ione(),ip(s)));
                    double fp=pow(1+At+Bt-vcp,-7.0/3)-pow(1+At+Bt,-7.0/3); chk_n++; double mg=fp-D; if(mg<chk_worst) chk_worst=mg; if(mg<-1e-9) chk_bad++; } }
            sum=sum+2.0*(s0*s0)*hs*wx*acc; } }
    return sum; }

/* ---------- I3' from below ---------- */
static double i3_xcell(int kx,int r,int nu,int nv,int M,int j,long *cells,long *boxes){
    double hx=ldexp(1.0,-kx), x0=j*hx, x1=x0+hx; if(x1>B0c.lo) x1=B0c.lo; if(!(x1>x0)||j==0) return 0.0;
    double wx=x1-x0, hs=4.0*hx/r; int ns=j*r;                 /* s cells on [1, 1 + 4 x0], all exact doubles */
    double b_hi=ib(ip(x0)).hi, b_lo=ib(ip(x1)).lo;
    double *v=malloc((nv+1)*sizeof(double)), *Wv=malloc(nv*sizeof(double));
    for(int l=0;l<=nv;l++) v[l]=-cos(3.14159265358979*l/nv); v[0]=-1.0; v[nv]=1.0;
    for(int l=0;l<nv;l++){ if(!(v[l+1]>v[l])){ fprintf(stderr,"v grid\n"); exit(1); } double w=iasin_pt(v[l+1]).lo-iasin_pt(v[l]).hi; Wv[l]=w>0?w:0; }
    double *uq=malloc((nu+1)*sizeof(double)), *uz=malloc((nu+1)*sizeof(double));
    double *wql=malloc(nu*sizeof(double)), *wqh=malloc(nu*sizeof(double)), *wzl=malloc(nu*sizeof(double)), *wzh=malloc(nu*sizeof(double));
    double *Pq=malloc(nu*sizeof(double)), *Pz=malloc(nu*sizeof(double));
    double *D2=malloc((M+1)*sizeof(double)), *Y1=malloc((M+1)*sizeof(double)), *Tk=malloc((M+1)*sizeof(double));
    double total=0;
    for(int a=0;a<ns;a++){ double q0=1.0+a*hs, q1=q0+hs;
        double cq_lo=ic(ip(x1),ip(q0)).lo, cq_hi=ic(ip(x0),ip(q1)).hi;
        /* u_q <= Ucap for every (x, s_q) of the box: x = x0 gives the largest c; s in 8 pieces */
        double ucq=1.0; for(int e=0;e<8;e++){ I S={q0+hs*e/8,q0+hs*(e+1)/8}; I cm=ic(ip(x0),S);
            I uc=idiv(isub(iadd(isqr(S),ione()),isqr(cm)),iscale(S,2.0)); if(uc.lo<ucq) ucq=uc.lo; }
        if(!(ucq>-1.0)) continue;
        double wdq=(ucq+1.0)/nu; for(int i=0;i<=nu;i++) uq[i]=-1.0+i*wdq;
        for(int i=0;i<nu;i++){ I U={uq[i],uq[i+1]}; I t=isub(ione(),isqr(U)); if(t.lo<0) t.lo=0; if(t.hi<0) t.hi=0; I w=isqrt(t); wql[i]=w.lo; wqh[i]=w.hi;
            /* P_q from above: radii (b_hi, cq_hi, q0), distances (|q - e_1| smallest, 1, q1) */
            I d2=isub(iadd(isqr(ip(q0)),ione()),iscale(imul(ip(q0),ip(uq[i+1])),2.0)); double dl=d2.lo>0?sqrt(d2.lo):0; if(dl<cq_lo) dl=cq_lo;
            if(dl>=q1-1.0 && dl<=q1+1.0 && dl>0) Pq[i]=vABnotC(ip(b_hi),ip(cq_hi),ip(q0),ip(dl),ione(),ip(q1)).hi;
            else Pq[i]=idiv(b3_lens(ip(b_hi),ip(cq_hi),ip(dl)),IK).hi; }
        I bl=ip(b_lo); double base=isub(icube(bl),idiv(b3_lens(bl,ip(q1),ione()),IK)).lo;
        if(!(base>0)) continue;
        for(int b=a;b<ns;b++){ double z0=1.0+b*hs, z1=z0+hs; (*boxes)++;
            double cz_lo=ic(ip(x1),ip(z0)).lo, cz_hi=ic(ip(x0),ip(z1)).hi;
            double ucz=1.0; for(int e=0;e<8;e++){ I S={z0+hs*e/8,z0+hs*(e+1)/8}; I cm=ic(ip(x0),S);
                I uc=idiv(isub(iadd(isqr(S),ione()),isqr(cm)),iscale(S,2.0)); if(uc.lo<ucz) ucz=uc.lo; }
            if(!(ucz>-1.0)) continue;
            double wdz=(ucz+1.0)/nu; for(int i=0;i<=nu;i++) uz[i]=-1.0+i*wdz;
            for(int i=0;i<nu;i++){ I U={uz[i],uz[i+1]}; I t=isub(ione(),isqr(U)); if(t.lo<0) t.lo=0; if(t.hi<0) t.hi=0; I w=isqrt(t); wzl[i]=w.lo; wzh[i]=w.hi;
                I d2=isub(iadd(isqr(ip(z0)),ione()),iscale(imul(ip(z0),ip(uz[i+1])),2.0)); double dl=d2.lo>0?sqrt(d2.lo):0; if(dl<cz_lo) dl=cz_lo;
                if(dl>=z1-1.0 && dl<=z1+1.0 && dl>0) Pz[i]=vABnotC(ip(b_hi),ip(cz_hi),ip(q0),ip(dl),ione(),ip(z1)).hi;
                else Pz[i]=idiv(b3_lens(ip(b_hi),ip(cz_hi),ip(dl)),IK).hi; }
            /* table of the union from above as a function of |q - z|^2 */
            double D2min=dn_mul(cz_lo,cz_lo), e12=z1-q1, e2=up_mul(e12,e12); if(D2min<e2) D2min=e2;   /* sqrt(D2min) >= z1 - q1: a real triangle */
            double stop=q1+z1; double D2top=dn_mul(stop,stop); double dD=(D2top-D2min)/M; if(!(dD>0)) dD=0;
            I R1=ip(q1), R2=ip(cq_hi), R3=ip(cz_hi), E12=ip(q1), E13=ip(z1);
            for(int k=0;k<=M;k++){ I Dk; if(k<M){ D2[k]=D2min+k*dD; Dk=isqrt(ip(D2[k])); } else { D2[k]=INFINITY; Dk.lo=q1+z1; Dk.hi=up_add(q1,z1); }
                Y1[k]=idiv(b3_U3(R1,R2,R3,E12,E13,Dk),IK).hi; Tk[k]=pw_lo(Y1[k],3); }
            for(int k=M-1;k>=0;k--) if(Y1[k]>Y1[k+1]){ Y1[k]=Y1[k+1]; Tk[k]=Tk[k+1]; }   /* the union grows with the distance: a later entry is also a bound */
            double S2hi=up_add(up_mul(q1,q1),up_mul(z1,z1)), S2lo=q0*q0+z0*z0, p00=q0*z0, p11=up_mul(q1,z1), cz2hi=up_mul(cz_hi,cz_hi);
            double inv=dD>0? 1.0/dD : 0, boxsum=0;
            for(int i=0;i<nu;i++){ double a0=uq[i], a1=uq[i+1], hq=a1-a0;
                for(int jz=0;jz<nu;jz++){ double V=base-Pq[i]-Pz[jz]; if(!(V>0)) continue;
                    double c0=uz[jz], c1=uz[jz+1];
                    double uul=fmin(fmin(a0*c0,a0*c1),fmin(a1*c0,a1*c1));
                    double uuh=fmax(fmax(up_mul(a0,c0),up_mul(a0,c1)),fmax(up_mul(a1,c0),up_mul(a1,c1)));
                    double wwl=wql[i]*wzl[jz], wwh=up_mul(wqh[i],wzh[jz]), acc=0;
                    for(int l=0;l<nv;l++){ double vl=v[l], vh=v[l+1];
                        double gl=uul+((vl>=0)? wwl*vl : wwh*vl); if(gl<-1.0) gl=-1.0;
                        double gh=up_add(uuh,(vh>=0)? up_mul(wwh,vh) : up_mul(wwl,vh)); if(gh>1.0) gh=1.0;
                        double mx=(gh>=0)? up_mul(p11,gh) : up_mul(p00,gh);
                        double d2lo=S2lo-2.0*mx; if(d2lo<cz2hi) continue;          /* |q - z| >= c_z on the whole cell */
                        double mn=(gl>=0)? p00*gl : p11*gl;
                        double d2hi=up_add(S2hi,-2.0*mn);
                        int k=0; if(dD>0){ double kf=(d2hi-D2min)*inv; k= kf<=0? 0 : (kf>=M? M : (int)kf); } else k=M;
                        while(k<M && D2[k]<d2hi) k++;
                        while(k>0 && D2[k-1]>=d2hi) k--;
                        double F=Tk[k]-pw_hi(Y1[k]+V,3);
                        if(F>0) acc=acc+Wv[l]*F; (*cells)++;
                        if(chk_every && (*cells)%chk_every==0){ int dom; double sq=q0+hs*rnd(), sz=z0+hs*rnd(); if(a==b && sq>sz){ double tt=sq; sq=sz; sz=tt; }
                            double fp=f3_point(x0+wx*rnd(),sq,sz,a0+hq*rnd(),c0+(c1-c0)*rnd(),vl+(vh-vl)*rnd(),&dom);
                            chk_n++; if(!dom) chk_dom++; double mg=fp-(F>0?F:0); if(mg<chk_worst) chk_worst=mg; if(mg<-1e-9) chk_bad++; } }
                    boxsum=boxsum+hq*(c1-c0)*acc; } }
            double wgt=(a==b)? 0.5 : 1.0;
            total=total+((q0*q0)*(z0*z0))*(hs*hs*wgt)*boxsum; } }
    free(v); free(Wv); free(uq); free(uz); free(wql); free(wqh); free(wzl); free(wzh); free(Pq); free(Pz); free(D2); free(Y1); free(Tk);
    double c7=dn_div(7.0,IPI.hi);
    return dn_mul(dn_mul(total,wx),c7); }

/* ---------- J from below ---------- */
static double sig_at(int ks,int p){ double h=ldexp(1.0,-ks); int n1=1<<ks, n2=1<<(ks-1);   /* [1,2) step h, [2,3) step 2h, [3,5] step 4h */
    if(p<=n1) return 1.0+p*h; if(p<=n1+n2) return 2.0+(p-n1)*2*h; return 3.0+(p-n1-n2)*4*h; }
static int sig_n(int ks){ return (1<<ks)+(1<<(ks-1))+(1<<(ks-1)); }
static double tau_at(int kt,int p){ double h=ldexp(1.0,-kt); int n1=1<<(kt-2), n2=3*(1<<(kt-4));   /* [0,1/4) step h, [1/4,1) step 4h, [1,3] step 16h */
    if(p<=n1) return p*h; if(p<=n1+n2) return 0.25+(p-n1)*4*h; return 1.0+(p-n1-n2)*16*h; }
static int tau_n(int kt){ return (1<<(kt-2))+3*(1<<(kt-4))+2*(1<<(kt-4)); }
static void rho(double sg,double ta,double *rx,double *rz){   /* upper ends of rho_x, rho_z at exact doubles sg, ta */
    I S=ip(sg), T=ip(ta), one=ione();
    I Yz=imin2(isub(iscale(S,0.875),ip(0.375)), idiv(iscale(S,33.0),ip(50.0)));
    I t1=iadd(one,iscale(T,2.0));
    I X=imax2(imax2(S,t1), imin2(idiv(iscale(t1,25.0),ip(17.0)), iadd(one,iscale(T,8.0))));
    I w=iscale(iadd(Yz,T),2.0);
    I Z=imax2(imax2(S,w), imin2(idiv(iscale(w,25.0),ip(17.0)), isub(iscale(w,4.0),iscale(S,3.0))));
    *rx=X.hi; *rz=Z.hi; }
static double jj_cell(int ks,int kt,int nu,int p,long *cells){
    double s0=sig_at(ks,p), s1=sig_at(ks,p+1), ws=s1-s0; int nt=tau_n(kt);
    double umax=dn_div(1.0,2.0*s1), wd=(umax+1.0)/nu, sum=0;
    for(int t=0;t<nt;t++){ double t0=tau_at(kt,t), t1=tau_at(kt,t+1), rx, rz; rho(s1,t1,&rx,&rz);
        double acc=0;
        for(int i=0;i<nu;i++){ double u0=-1.0+i*wd, u1=-1.0+(i+1)*wd;
            I d2=isub(iadd(isqr(ip(s1)),ione()),iscale(imul(ip(s1),ip(u0)),2.0)); I D=isqrt(d2);
            double V=idiv(b3_U3(ip(rx),ip(rx),ip(rz),ione(),ip(s1),D),IK).hi;
            acc=acc+(u1-u0)*pw_lo(V,2); (*cells)++;
            if(chk_every && (*cells)%chk_every==0){ double sg=s0+ws*rnd(), ta=t0+(t1-t0)*rnd(), u=u0+(u1-u0)*rnd(), px, pz; rho(sg,ta,&px,&pz);
                double Vp=mid(idiv(b3_U3(ip(px),ip(px),ip(pz),ione(),ip(sg),ip(sqrt(sg*sg+1-2*sg*u))),IK)); chk_n++; if(u>=1/(2*sg)) chk_dom++;
                double mg=pow(Vp,-7.0/3)-pw_lo(V,2); if(mg<chk_worst) chk_worst=mg; if(mg<-1e-9) chk_bad++; } }
        sum=sum+(t1-t0)*acc; }
    return dn_mul(dn_mul(dn_mul(4.0*(s0*s0),ws),sum),1.0); }

/* ---------- Monte Carlo for I3' (floating point, no certificate) ---------- */
static void mc(long n,uint64_t seed,double xa,double xb){ rs=seed*2654435761u+88172645463325252ull; double s1=0,s2=0,sv=0; double b0=xb-xa;
    for(long t=0;t<n;t++){ double x=xa+b0*rnd(), m=1+4*x, sa=1+(m-1)*rnd(), sb=1+(m-1)*rnd(), sq=fmin(sa,sb), sz=fmax(sa,sb);
        double b=1-4*x/3, cq=b+4*(sq-1)/3, cz=b+4*(sz-1)/3, Uq=(sq*sq+1-cq*cq)/(2*sq), Uz=(sz*sz+1-cz*cz)/(2*sz);
        double uq=-1+(Uq+1)*rnd(), uz=-1+(Uz+1)*rnd(), ph=3.14159265358979*rnd();
        double w=b0*(m-1)*(m-1)/2*(Uq+1)*(Uz+1)*7.0*sq*sq*sz*sz, f=0, f2=0;
        double d2=sq*sq+sz*sz-2*sq*sz*(uq*uz+sqrt((1-uq*uq)*(1-uz*uz))*cos(ph));
        if(d2>=cz*cz){ double d=sqrt(d2), dq=sqrt(sq*sq+1-2*sq*uq), dz=sqrt(sz*sz+1-2*sz*uz);
            double U=mid(idiv(b3_U3(ip(sq),ip(cq),ip(cz),ip(sq),ip(sz),ip(d)),IK))-1;
            double Pq=mid(vABnotC(ip(b),ip(cq),ip(sq),ip(dq),ione(),ip(sq))), Pz=mid(vABnotC(ip(b),ip(cz),ip(sq),ip(dz),ione(),ip(sz)));
            double base=b*b*b-mid(idiv(b3_lens(ip(b),ip(sq),ione()),IK)), V=base-Pq-Pz; if(V<0) V=0;
            f=pow(1+U,-10.0/3)-pow(1+U+V,-10.0/3); sv+=w*f*x; }
        s1+=w*f; s2+=w*w*f*f; (void)f2; }
    double mean=s1/n, sd=sqrt((s2/n-mean*mean)/n);
    printf("MC I3' = %.6f +- %.6f   (E r/2) I3' = %.6f +- %.6f   mean level x = %.4f   (floating point, no certificate)\n",mean,sd,0.276980139183*mean,0.276980139183*sd,sv/s1); }

/* ---------- test values of SPEC.md section 7 ---------- */
static void test(void){
    printf("TEST E r / 2 >= %.12f   (SPEC: 0.276980139183)\n",er_half_lo());
    { I x=irat(1,10), s=irat(6,5), u=irat(-1,5); I b=ib(x), c=ic(x,s);
      I At=isub(icube(c),idiv(b3_lens(ione(),c,s),IK)); I Bt=iBt(b);
      I d=isqrt(isub(iadd(isqr(s),ione()),iscale(imul(s,u),2.0)));
      I vc=vABnotC(b,c,ione(),d,ione(),s);
      I g=isub(ipw(iadd(ione(),At),2),ipw(iadd(ione(),isub(iadd(At,Bt),vc)),2)); I f=iscale(imul(isqr(s),g),2.0);
      I g0=isub(ipw(iadd(ione(),At),2),ipw(iadd(ione(),iadd(At,Bt)),2)); I f0=iscale(imul(isqr(s),g0),2.0);
      printf("TEST A\n"); pr("b",b); pr("c",c); pr("Ucap",idiv(isub(iadd(isqr(s),ione()),isqr(c)),iscale(s,2.0))); pr("Bt",Bt); pr("At",At); pr("Vcut",vc); pr("integrand of I2",f); pr("with Vcut = 0",f0); }
    for(int w=0;w<2;w++){ I x=irat(1,5), sq=irat(6,5), sz=irat(3,2), uq= w? irat(2,5):irat(-3,10), uz= w? irat(1,5):irat(-1,2);
      I b=ib(x), cq=ic(x,sq), cz=ic(x,sz);
      I wq=isqrt(isub(ione(),isqr(uq))), wz=isqrt(isub(ione(),isqr(uz)));
      I d=isqrt(isub(iadd(isqr(sq),isqr(sz)),iscale(imul(imul(sq,sz),imul(uq,uz)),2.0)));     /* phi = pi/2 */
      I dq=isqrt(isub(iadd(isqr(sq),ione()),iscale(imul(sq,uq),2.0))), dz=isqrt(isub(iadd(isqr(sz),ione()),iscale(imul(sz,uz),2.0)));
      I U=isub(idiv(b3_U3(sq,cq,cz,sq,sz,d),IK),ione()); I ln=idiv(b3_lens(b,sq,ione()),IK);
      I Pq=vABnotC(b,cq,sq,dq,ione(),sq), Pz=vABnotC(b,cz,sq,dz,ione(),sz);
      I V=isub(isub(isub(icube(b),ln),Pq),Pz); if(V.lo<0) V.lo=0;
      I F=isub(ipw(iadd(ione(),U),3),ipw(iadd(ione(),iadd(U,V)),3));
      I f=imul(idiv(ip(7.0),IPI),imul(imul(isqr(sq),isqr(sz)),F)); (void)wq; (void)wz;
      printf("TEST %s\n",w?"B2":"B"); pr("|q - z|",d); pr("U",U); pr("lens(b, s_q; 1)/K",ln); pr("P_q",Pq); pr("P_z",Pz); pr("Vlo",V); pr("integrand of I3'",f); }
    { double rx,rz; rho(1.25,0.05,&rx,&rz); I s=ip(1.25), u=ip(-0.25);
      I d=isqrt(isub(iadd(isqr(s),ione()),iscale(imul(s,u),2.0))); I V=idiv(b3_U3(ip(rx),ip(rx),ip(rz),ione(),s,d),IK);
      fesetround(FE_UPWARD); printf("TEST C\n  rho_x <= %.10f  rho_z <= %.10f\n",rx,rz); fesetround(FE_DOWNWARD); pr("|z - e_1|",d); pr("V3",V); pr("integrand of J",iscale(imul(isqr(s),ipw(V,2)),4.0)); }
    printf("TEST inconsistencies of ball3.h: %ld (must be 0)\n",b3_incons); }

/* ---------- adding part lines again ---------- */
#define MAXP 4096
static void sum_files(int nf,char **f){
    static double v1[MAXP],v2[MAXP],v3[MAXP],vc[MAXP]; static int h1[MAXP],h2[MAXP],h3[MAXP],hc[MAXP]; int k1=-1,k2=-1,k3=-1,kc=-1; double J=0; long nJ=0; char key3[256]="",key2[256]="",keyJ[256]="",keyc[256]="";
    for(int i=0;i<nf;i++){ FILE *fp=fopen(f[i],"r"); if(!fp){ fprintf(stderr,"cannot open %s\n",f[i]); exit(1); } char line[1024];
        while(fgets(line,sizeof line,fp)){ char tag[16],key[256]; int kx,j,used=0; double val,dec;
            if(strncmp(line,"PART ",5)) continue;
            /* a part line must be whole: hex value, the same value in decimal, and (all terms but I1) "incons 0" at its end */
            if(sscanf(line,"PART %15s %255s %d %d %la %le%n",tag,key,&kx,&j,&val,&dec,&used)!=6 || j<0 || j>=MAXP || !(val>=0) || !isfinite(val) || fabs(dec-val)>1e-9*fabs(val)+1e-300){ fprintf(stderr,"bad part line in %s: %s",f[i],line); exit(1); }
            { size_t L=strlen(line); if(L==0||line[L-1]!='\n'){ fprintf(stderr,"part line without end in %s: %s\n",f[i],line); exit(1); }
              if(!strcmp(tag,"I1")){ if(strcmp(line+used,"\n")){ fprintf(stderr,"bad I1 line in %s: %s",f[i],line); exit(1); } }
              else if(L<10||strcmp(line+L-10," incons 0\n")){ fprintf(stderr,"part line without \"incons 0\" in %s: %s",f[i],line); exit(1); } }
            if(!strcmp(tag,"I1")){ if(k1<0) k1=kx; if(kx!=k1||h1[j]){ fprintf(stderr,"I1: mixed or repeated part %d\n",j); exit(1); } v1[j]=val; h1[j]=1; }
            else if(!strcmp(tag,"I2")){ if(k2<0){ k2=kx; strcpy(key2,key); } if(kx!=k2||strcmp(key,key2)||h2[j]){ fprintf(stderr,"I2: mixed or repeated part %d\n",j); exit(1); } v2[j]=val; h2[j]=1; }
            else if(!strcmp(tag,"C2")){ if(kc<0){ kc=kx; strcpy(keyc,key); } if(kx!=kc||strcmp(key,keyc)||hc[j]){ fprintf(stderr,"C2: mixed or repeated part %d\n",j); exit(1); } vc[j]=val; hc[j]=1; }
            else if(!strcmp(tag,"I3")){ if(k3<0){ k3=kx; strcpy(key3,key); } if(kx!=k3||strcmp(key,key3)||h3[j]){ fprintf(stderr,"I3: mixed or repeated part %d\n",j); exit(1); } v3[j]=val; h3[j]=1; }
            else if(!strcmp(tag,"J")){ static int hJ[MAXP]; if(!keyJ[0]) strcpy(keyJ,key); if(strcmp(key,keyJ)||hJ[j]){ fprintf(stderr,"J: mixed or repeated part %d\n",j); exit(1); } hJ[j]=1; J=J+val; nJ++; } }
        fclose(fp); }
    if(k1<0||k2<0){ fprintf(stderr,"I1 and I2 are needed\n"); exit(1); }
    /* C2 is the gain of Vcut over I2 with Vcut = 0: it may only be added to an I2 file made with NU = 0 */
    if(kc>=0){ size_t L=strlen(key2); if(L<4||strcmp(key2+L-4,"_nu0")){ fprintf(stderr,"C2 can only be used with I2 computed with NU = 0 (found %s)\n",key2); exit(1); } }
    /* I2 is an upper bound: every x cell of [0, b0] must be there */
    int n2=(int)ceil(ldexp(B0c.hi,k2)); for(int j=0;j<n2;j++) if(!h2[j]){ fprintf(stderr,"I2: part %d is missing, no bound\n",j); exit(1); }
    double I1=0,I2=0,I3=0,C2=0; long n1=0,n3=0,nc=0; int n3max=0;
    for(int j=0;j<MAXP;j++){ if(h1[j]){ I1=I1+v1[j]; n1++; } if(h2[j]) I2=up_add(I2,v2[j]); if(h3[j]){ I3=I3+v3[j]; n3++; if(j>n3max) n3max=j; } if(hc[j]){ C2=C2+vc[j]; nc++; } }
    double er=er_half_lo();
    printf("SUM I1 >= %.12f  %a   (%ld parts, x cells 2^-%d)\n",I1,I1,n1,k1);
    fesetround(FE_UPWARD); printf("SUM I2 <= %.12f  %a   (%d parts, x cells 2^-%d, %s)\n",I2,I2,n2,k2,key2); fesetround(FE_DOWNWARD);   /* decimals of an upper bound are rounded up */
    printf("SUM C2 >= %.12f  %a   (%ld parts, x cells 2^-%d, %s; the gain of Vcut, taken off I2)\n",C2,C2,nc,kc<0?0:kc,keyc);
    printf("SUM I3 >= %.12f  %a   (%ld parts, x cells 2^-%d, %s)\n",I3,I3,n3,k3<0?0:k3,key3);
    printf("SUM J  >= %.12f  %a   (%ld parts, %s)\n",J,J,nJ,keyJ);
    printf("SUM E r / 2 >= %.15f  %a\n",er,er);
    double br=(((1.0+I1)-I2)+C2)+I3+J;                             /* rounded down, I2 from above */
    printf("SUM plain: 1 + I1 - (I2 - C2) + I3 + J >= %.12f\n",br);
    double beta=dn_mul(er,br);
    /* layer by layer: the bracket of one level x is the mean of an indicator, so each layer may be cut at 0 */
    if(k1==k2 && (k3<0||k3==k1) && (kc<0||kc==k1)){ double L=0; int cut=0; for(int j=0;j<n2;j++){ double l=(((h1[j]?v1[j]:0.0)-v2[j])+(hc[j]?vc[j]:0.0))+(h3[j]?v3[j]:0.0); if(l>0) L=L+l; else cut++; }
        double br2=(1.0+L)+J; printf("SUM by layers (%d layers cut at 0): 1 + sum of max(0, I1_j - I2_j + C2_j + I3_j) + J >= %.12f\n",cut,br2);
        if(br2>br){ br=br2; beta=dn_mul(er,br); } }
    printf("SUM beta >= %.10f   (hex %a)\n",floor(beta*1e10)/1e10,beta);
    printf("SUM parts in beta units: first moment %.7f, star %.7f, blossoms %.7f\n",er*(((1.0+I1)-I2)+C2),er*I3,er*J); }

int main(int argc,char **argv){
    iv_init(); consts(); setvbuf(stdout,NULL,_IOLBF,0);
    if(argc>3 && !strcmp(argv[1],"chk")){ chk_every=atol(argv[2]); argv+=2; argc-=2; }      /* chk EVERY mode args... */
    if(argc<2){ fprintf(stderr,"mode?\n"); return 1; }
    double t0=now();
    if(!strcmp(argv[1],"test")) test();
    else if(!strcmp(argv[1],"er")){ double e=er_half_lo(); printf("ER E r / 2 >= %.15f  %a\n",e,e); }
    else if(!strcmp(argv[1],"i1")&&argc==4){ int kx=atoi(argv[2]), ns=atoi(argv[3]); int n=(int)ceil(ldexp(B0c.hi,kx)); double tot=0;
        for(int j=0;j<n;j++){ double v=i1_xcell(kx,ns,j); tot=tot+v; printf("PART I1 nsub%d %d %d %a %.12e\n",ns,kx,j,v,v); }
        printf("INFO I1 >= %.12f\n",tot); }
    else if(!strcmp(argv[1],"i2")&&argc==8){ int kx=atoi(argv[2]), sx=atoi(argv[3]), ks=atoi(argv[4]), nu=atoi(argv[5]), j0=atoi(argv[6]), j1=atoi(argv[7]);
        for(int j=j0;j<j1;j++){ long c=0; double t=now(); double v=i2_xcell(kx,sx,ks,nu,j,&c); double dt=now()-t; fesetround(FE_UPWARD); printf("PART I2 sx%d_ks%d_nu%d %d %d %a %.12e cells %ld sec %.2f incons %ld\n",sx,ks,nu,kx,j,v,v,c,dt,b3_incons); fesetround(FE_DOWNWARD); } }
    else if(!strcmp(argv[1],"c2")&&argc==8){ int kx=atoi(argv[2]), sx=atoi(argv[3]), ks=atoi(argv[4]), nu=atoi(argv[5]), j0=atoi(argv[6]), j1=atoi(argv[7]);
        for(int j=j0;j<j1;j++){ long c=0; double t=now(); double v=c2_xcell(kx,sx,ks,nu,j,&c); printf("PART C2 sx%d_ks%d_nu%d %d %d %a %.12e cells %ld sec %.2f incons %ld\n",sx,ks,nu,kx,j,v,v,c,now()-t,b3_incons); } }
    else if(!strcmp(argv[1],"i3")&&argc==9){ int kx=atoi(argv[2]), r=atoi(argv[3]), nu=atoi(argv[4]), nv=atoi(argv[5]), M=atoi(argv[6]), j0=atoi(argv[7]), j1=atoi(argv[8]);
        for(int j=j0;j<j1;j++){ long c=0,bx=0; double t=now(); double v=i3_xcell(kx,r,nu,nv,M,j,&c,&bx); printf("PART I3 r%d_nu%d_nv%d_M%d %d %d %a %.12e boxes %ld cells %ld sec %.2f incons %ld\n",r,nu,nv,M,kx,j,v,v,bx,c,now()-t,b3_incons); } }
    else if(!strcmp(argv[1],"jj")&&argc==7){ int ks=atoi(argv[2]), kt=atoi(argv[3]), nu=atoi(argv[4]), p0=atoi(argv[5]), p1=atoi(argv[6]); int n=sig_n(ks); if(p1>n) p1=n;
        for(int p=p0;p<p1;p++){ long c=0; double t=now(); double v=jj_cell(ks,kt,nu,p,&c); printf("PART J ks%d_kt%d_nu%d 0 %d %a %.12e cells %ld sec %.2f incons %ld\n",ks,kt,nu,p,v,v,c,now()-t,b3_incons); } }
    else if(!strcmp(argv[1],"mc")&&argc>=4) mc(atol(argv[2]),(uint64_t)atol(argv[3]),argc>=6?atof(argv[4]):0.0,argc>=6?atof(argv[5]):0.32);
    else if(!strcmp(argv[1],"sum")) sum_files(argc-2,argv+2);
    else { fprintf(stderr,"unknown mode or wrong number of arguments\n"); return 1; }
    if(chk_every) printf("CHECK %ld points compared, %ld outside the domain (must be 0), %ld violations (must be 0), smallest margin %.3e\n",chk_n,chk_dom,chk_bad,chk_worst);
    if(b3_incons){ fprintf(stderr,"inconsistent enclosures in ball3.h: %ld\n",b3_incons); return 2; }
    (void)t0; return 0; }
