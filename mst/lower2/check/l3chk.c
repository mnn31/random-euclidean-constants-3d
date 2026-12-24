/* Independent second program for section 3b of mst/NOTE.md, written from the text only.
   beta_3 >= R - I0 + S + C1 + C2 + C3,  R = 7/8, where
     I0 = int_0^R (R-s) 2 pi s^2 e^{-lam s^3} ds, lam = 5 pi/12,
     S  = 2 pi int_{A_u} D(lam + a(w), b(w)) dw   (search 1; D(c,b) = E(c) - E(c+b), E(c) = int_0^R (R-s) s^5 e^{-c s^3} ds),
     C1 = int_R^{5/2} e^{-omega r^3} dr,  C2 = int_R^{5/2} 2 pi r^3 int_0^1 u^2 e^{-r^3 V(u)} du dr,
     C3 = (1/6) int int_{|y1|,|y2|<=1} (1 + 2*1{|y1-y2|>1}) G3(|U(0,y1,y2)|) dy1 dy2,  G3(c) = int_R^{5/2} r^6 e^{-c r^3} dr.
   Own methods: every r-integral in closed form by the series
     int_0^X r^p e^{-c r^3} dr = (1/3) X^{p+1} e^{-cX^3} sum_k (cX^3)^k / prod_{i<=k} (sigma+i),  sigma = (p+1)/3,
   with a geometric tail bound; search cells in (d = |wv|, z = cos angle(w-v, u-v)), where A_u = {1 < d <= 2z} exactly,
   and b by slices perpendicular to the line vw (there B(v), B(w) are concentric); C3 rooted at the middle point of a
   path (mass transport), |U| = 2 omega - J(a) + |B2 \ (B0 u B1)| with the last term by exact slices perpendicular to
   0y1 (B0, B1 concentric there); z = (1-t^2)/(1+t^2) with t-cells, so sin is rational.
   usage: l3chk ND NZ MS NA NT MC NUC2 */
#include "ugeo.h"
#include <string.h>
static I iexpm(double y){ int k=0; double z=y; while(z>1.0/1024){ z*=0.5; k++; }
    I Z=ip(z), s=ip(1.0), term=ip(1.0);
    for(int n=1;n<=8;n++){ term=idiv(imul(term,Z),ip((double)n)); s=(n&1)?isub(s,term):iadd(s,term); }
    I rem=idiv(imul(term,Z),ip(9.0)); s.lo=s.lo-rem.hi; s.hi=up_add(s.hi,rem.hi);
    for(int j=0;j<k;j++) s=isqr(s); if(s.lo<0) s.lo=0; return s; }
static I iexpI(I v){ I a=iexpm(v.hi), b=iexpm(v.lo); I r={a.lo,b.hi}; return r; }   /* e^{-v}, v >= 0 */
/* int_0^X r^p e^{-c r^3} dr; X3 = X^3 exact, XP1 = X^{p+1} exact */
static I Fp(int p, double XP1, double X3, I c){
    I x=imul(c,ip(X3)); I term=idiv(ip(3.0),ip(p+1.0)), s=term; int k;
    for(k=1;;k++){ term=imul(term, idiv(iscale(x,3.0), ip(p+1.0+3.0*k))); s=iadd(s,term);
        if(k>2*x.hi+20 && term.hi<1e-30*s.lo) break; }
    double rho=up_div(up_mul(3.0,x.hi),p+1.0+3.0*(k+1)); s.hi=up_add(s.hi,up_div(up_mul(term.hi,rho),dn_add(1.0,-rho)));
    return idiv(imul(imul(ip(XP1),iexpI(x)),s),ip(3.0)); }
static const double R=0.875, R3=343.0/512, X3=15.625;
static double pw(double x,int n){ double r=1; for(int i=0;i<n;i++) r*=x; return r; }   /* exact for these dyadics */
static I LAM,OMG;
#define KG 4096
#define JG (16*KG)
static double ELO[JG+1],EHI[JG+1],GLO[JG+1],GHI[JG+1];
static inline double tlo(const double* T,double c){ long j=(long)ceil(up_mul(c,(double)KG)); return j>JG?0:T[j]; }       /* table decreasing: node >= c */
static inline double thi(const double* T,double c){ long j=(long)floor(dn_mul(c,(double)KG)); if(j>JG) j=JG; if(j<0) j=0; return T[j]; } /* node <= c */
static double rad_lo(double u){ u=fabs(u); if(u>=1) return 0; return isqrt(isub(ip(1.0),isqr(ip(u)))).lo; }
static double rad_hi(double u){ u=fabs(u); if(u>=1) return 0; return isqrt(isub(ip(1.0),isqr(ip(u)))).hi; }
static long NAMB=0;
#pragma omp threadprivate(NAMB)
static I lens_pt(double a,double b,double d){   /* enclosure of the lens area of discs with point radii a, b at point distance d */
    if(a<=0||b<=0){ I z={0,0}; return z; }
    double mn=fmin(a,b); I full=imul(imul(IPI,ip(mn)),ip(mn));
    double shi=up_add(a,b), slo=dn_add(a,b), dd1=fabs(a-b), dd2=fabs(up_add(a,-b)); double dlo=fmin(dd1,dd2), dhi=fmax(dd1,dd2);
    if(shi<=d){ I z={0,0}; return z; }
    if(d<=dlo) return full;
    if(slo>d && d>dhi){ I L=ilens(ip(a),ip(b),ip(d)); if(L.lo<0) L.lo=0; if(L.hi>full.hi) L.hi=full.hi; return L; }
    NAMB++; I r={0,full.hi}; return r; }
static int ND,NZ,MS,NA,NT,MC,NUC;
int main(int argc,char**argv){
    ND=atoi(argv[1]); NZ=atoi(argv[2]); MS=atoi(argv[3]); NA=atoi(argv[4]); NT=atoi(argv[5]); MC=atoi(argv[6]); NUC=atoi(argv[7]);
    iv_init(); LAM=idiv(iscale(IPI,5.0),ip(12.0)); OMG=idiv(iscale(IPI,4.0),ip(3.0)); int fails=0;
    /* ---- tables E(c) and G3(c) at nodes j/KG ---- */
    #pragma omp parallel reduction(+:fails)
    { iv_init();
      #pragma omp for schedule(dynamic,64)
      for(int j=0;j<=JG;j++){ I c=ip((double)j/KG);
          I E=isub(imul(ip(R),Fp(5,pw(R,6),R3,c)), Fp(6,pw(R,7),R3,c));
          I G=isub(Fp(6,pw(2.5,7),X3,c), Fp(6,pw(R,7),R3,c));
          ELO[j]=E.lo; EHI[j]=E.hi; GLO[j]=G.lo; GHI[j]=G.hi; }
      fails+=iv_fail; }
    /* ---- I0, C1, C2 ---- */
    I I0=iscale(isub(imul(ip(R),Fp(2,pw(R,3),R3,LAM)), Fp(3,pw(R,4),R3,LAM)),1.0); I0=imul(iscale(IPI,2.0),I0);
    I C1=isub(Fp(0,2.5,X3,OMG), Fp(0,R,R3,OMG));
    double c2=0;
    #pragma omp parallel reduction(+:fails)
    { iv_init(); double loc=0;
      #pragma omp for schedule(dynamic,256)
      for(int k=0;k<NUC;k++){ double u0=(double)k/NUC, u1=(double)(k+1)/NUC;   /* exact */
          I U1=ip(u1); I V=imul(IPI,isub(idiv(ip(8.0),ip(3.0)), idiv(imul(iadd(ip(4.0),U1),isqr(isub(ip(2.0),U1))),ip(12.0))));
          I K=isub(Fp(3,pw(2.5,4),X3,V), Fp(3,pw(R,4),R3,V));
          double w=dn_div(dn_add(pw(u1,3),-pw(u0,3)),3.0); if(K.lo>0) loc=dn_add(loc,dn_mul(w,K.lo)); }
      #pragma omp critical
      { c2=dn_add(c2,loc); }
      fails+=iv_fail; }
    c2=dn_mul(c2,iscale(IPI,2.0).lo);
    /* ---- search sum S: cells d in [1,2] (ND), z in [1/2,1] (NZ); slices xi = k/MS along v->w ---- */
    double S=0;
    #pragma omp parallel reduction(+:fails)
    { iv_init(); double loc=0;
      #pragma omp for schedule(dynamic)
      for(int i=0;i<ND;i++) for(int j=0;j<NZ;j++){
          double d0=1+(double)i/ND, d1=1+(double)(i+1)/ND, z0=0.5+0.5*j/NZ, z1=0.5+0.5*(j+1)/NZ;   /* exact */
          /* measure of {1<d<=2z} n cell with weight d^2: int_{z0}^{z1} (min(d1,2z)^3 - d0^3)_+/3 dz, exact pieces */
          if(2*z1<=d0) continue;
          I m=ip(0.0);
          { double za=fmax(z0,0.5*d0), zb=fmin(z1,0.5*d1);   /* on [za,zb]: upper limit 2z */
            if(zb>za){ I A=ip(za),B=ip(zb); I t=isub(iscale(isub(imul(isqr(B),isqr(B)),imul(isqr(A),isqr(A))),2.0), imul(ip(pw(d0,3)),isub(B,A))); m=iadd(m,idiv(t,ip(3.0))); }  /* int (8z^3 - d0^3)/3 = (2z^4 - d0^3 z)/3 */
            double zc=fmax(z0,0.5*d1); if(z1>zc){ I t=imul(isub(ip(pw(d1,3)),ip(pw(d0,3))),isub(ip(z1),ip(zc))); m=iadd(m,idiv(t,ip(3.0))); } }
          if(m.lo<=0) continue;
          /* a <= a(d1) = pi (d^3 (8 - 3d) - 5)/12 */
          I D1=ip(d1); I a=idiv(imul(IPI,isub(imul(imul(isqr(D1),D1),isub(ip(8.0),iscale(D1,3.0))),ip(5.0))),ip(12.0));
          double c=up_add(LAM.hi,a.hi);
          /* b >= sum over slices xi in [k/MS,(k+1)/MS] within [d1-1, 1] of pi r^2 - lens(r, r_u, rho), r = min(r_v, r_w) lower */
          double rho=isqrt(isub(ip(1.0),isqr(ip(z1)))).lo;   /* sin(phi) >= sqrt(1 - z1^2) */
          double b=0; int k0=(int)ceil((d1-1)*MS);
          for(int k=k0;k<MS;k++){ double x0=(double)k/MS, x1=(double)(k+1)/MS;
              double rv=rad_lo(x1), rw=rad_lo(up_add(d1,-x0)); double r=fmin(rv,rw); if(r<=0) continue;
              /* r_u upper: min |xi - z| over slice and cell */
              double gap= (x1<z0)? dn_add(z0,-x1) : (x0>z1? dn_add(x0,-z1) : 0); double ru=rad_hi(gap);
              double area=dn_add(dn_mul(dn_mul(IPI.lo,r),r), -lens_pt(r,ru,rho).hi); if(area>0) b=dn_add(b,dn_mul(area,1.0/MS)); }
          if(b<=0) continue;
          double g=dn_add(tlo(ELO,c), -thi(EHI,dn_add(c,b))); if(g<=0) continue;
          loc=dn_add(loc,dn_mul(m.lo,g)); }
      #pragma omp critical
      { S=dn_add(S,loc); }
      fails+=iv_fail; }
    S=dn_mul(S,isqr(iscale(IPI,2.0)).lo);   /* 2 pi (search) x 2 pi (azimuth of w) */
    /* ---- C3: cells a, b in [0,1] (NA), t in [0,1] (NT) for z >= 0 and z <= 0; slices xi = k/MC along 0->y1 ---- */
    double c3=0;
    #pragma omp parallel reduction(+:fails)
    { iv_init(); double loc=0;
      #pragma omp for schedule(dynamic)
      for(int ia=0;ia<NA;ia++) for(int ib=0;ib<NA;ib++){
          double a0=(double)ia/NA,a1=(double)(ia+1)/NA,b0=(double)ib/NA,b1=(double)(ib+1)/NA;
          I wa=idiv(isub(ip(pw(a1,3)),ip(pw(a0,3))),ip(3.0)), wb=idiv(isub(ip(pw(b1,3)),ip(pw(b0,3))),ip(3.0));
          I A1=ip(a1); I J=idiv(imul(imul(IPI,iadd(ip(4.0),A1)),isqr(isub(ip(2.0),A1))),ip(12.0));   /* J(a) decreasing: lower at a1 */
          double u01=up_add(iscale(OMG,2.0).hi,-J.lo);   /* |B0 u B1| <= 2 omega - J(a1) */
          for(int sg=0;sg<2;sg++) for(int it=0;it<NT;it++){
              I T0=ip((double)it/NT), T1=ip((double)(it+1)/NT);
              /* z = (1-t^2)/(1+t^2) decreasing in t, s = 2t/(1+t^2) increasing on [0,1] */
              I zA=idiv(isub(ip(1.0),isqr(T0)),iadd(ip(1.0),isqr(T0))), zB=idiv(isub(ip(1.0),isqr(T1)),iadd(ip(1.0),isqr(T1)));
              I sA=idiv(iscale(T0,2.0),iadd(ip(1.0),isqr(T0))), sB=idiv(iscale(T1,2.0),iadd(ip(1.0),isqr(T1)));
              I Z={zB.lo,zA.hi}; if(sg){ Z=ineg(Z); } I Sn={sA.lo,sB.hi};
              double dz=dn_add(zA.lo,-zB.hi); if(dz<=0) continue;
              I B={b0,b1}; I X2=imul(B,Z), RH=imul(B,Sn);   /* x2 = b z, rho2 = b s */
              /* weight 3 if |y1-y2|^2 = (a - x2)^2 + rho2^2 > 1 on the whole cell */
              I Aa={a0,a1}; I c2v=iadd(isqr(isub(Aa,X2)),isqr(RH)); double w=(c2v.lo>1.0)?3.0:1.0;
              /* Q = |B2 \ (B0 u B1)| upper, slices along the 0->y1 axis */
              double q=0; int k0=(int)floor((X2.lo-1)*MC), k1=(int)ceil((X2.hi+1)*MC);
              for(int k=k0;k<k1;k++){ double x0=(double)k/MC, x1=(double)(k+1)/MC;
                  double g2=(x1<X2.lo)? dn_add(X2.lo,-x1) : (x0>X2.hi? dn_add(x0,-X2.hi) : 0); double r2=rad_hi(g2); if(r2<=0) continue;
                  double m0=fmax(fabs(x0),fabs(x1)), m1=fmax(fmax(fabs(up_add(x0,-a0)),fabs(up_add(x1,-a0))),fmax(fabs(up_add(x0,-a1)),fabs(up_add(x1,-a1))));
                  double rm=fmax(rad_lo(m0),rad_lo(m1));
                  double area=up_add(up_mul(up_mul(IPI.hi,r2),r2), -lens_pt(r2,rm,RH.hi).lo); if(area<0) area=0;
                  q=up_add(q,up_mul(area,1.0/MC)); }
              double U=up_add(u01,q);
              double g=tlo(GLO,U); if(g<=0) continue;
              loc=dn_add(loc, dn_mul(dn_mul(dn_mul(dn_mul(wa.lo,wb.lo),dz),w),g)); } }
      #pragma omp critical
      { c3=dn_add(c3,loc); }
      fails+=iv_fail; }
    c3=dn_mul(c3,dn_div(dn_mul(8.0,isqr(IPI).lo),6.0));
    double beta=dn_add(dn_add(dn_add(dn_add(dn_add(R,-I0.hi),S),C1.lo),c2),c3);
    long amb=0;
    #pragma omp parallel reduction(+:amb)
    amb+=NAMB;
    amb+=NAMB;
    printf("ND=%d NZ=%d MS=%d NA=%d NT=%d MC=%d NUC2=%d\n",ND,NZ,MS,NA,NT,MC,NUC);
    printf("  I0 <= %.10f   S >= %.10f   I = I0 - S <= %.10f\n",I0.hi,S,up_add(I0.hi,-S));
    printf("  C1 >= %.10f   C2 >= %.10f   C3 >= %.10f\n",C1.lo,c2,c3);
    printf("  CERTIFIED beta_3 >= %.10f    (ambiguous lens decisions %ld, iv_fail %d)\n",beta,amb,fails+iv_fail);
    return 0; }
