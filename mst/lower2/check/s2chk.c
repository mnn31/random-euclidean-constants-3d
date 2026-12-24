/* Independent second program for search 2 of mst/NOTE.md section 3b,
   written from the text only.  Scaled s = 1, u = 0, v = e1.
   Gain (subtracted from I):  2 pi SS2,  SS2 = int_{A_u} dw1 int_E db D2(lam + a + |P1| + e, |P2|),
   D2(c,p) = E11(c) - E11(c+p),  E11(c) = int_0^R (R-s) s^8 e^{-c s^3} ds (exact series, tabulated).
   Own scheme:
   - w1 in (d1 = |w1 v|, z1 = cos angle(w1-v, u-v)), A_u = {1 < d1 <= 2 z1} measured exactly, dw1 = 2 pi d1^2 dd dz.
   - b in spherical coordinates about v: (db = |bv|, zb = cos angle(b-v, u-v), psi = azimuth relative to w1),
     psi in [0, pi] doubled, psi = 2 atan(t) or pi - 2 atan(t), t-cells in [0,1] (cos, sin rational in t);
     {|b - u| > 1} = {db > 2 zb} measured exactly; |b - w1| <= 1 required on the whole pair of cells.
   - a <= a(d1_hi) (closed form).  e <= |B(v,db) \ (B(u) u B(v))| = (4pi/3)(db^3 - 1) - a(db)  (closed form, db <= 2;
     (4pi/3)(db^3-1) - 11pi/12 for db > 2), nondecreasing, at db_hi.
   - |P1| <= slices perpendicular to v w1 (B(v), B(w1) concentric there).
   - |P2| = |B(b) n A_v| - |B(b) n P1| >= |B(b) n A_v|_lo - min(J(|b-w1|_lo), |P1|_up), with |B(b) n A_v| by slices
     perpendicular to v b, and J(x) = pi (4+x)(2-x)^2/12.
   usage: s2chk N1D N1Z NBD NBZ NT MS */
#include "ugeo.h"
#include <string.h>
static I iexpm(double y){ int k=0; double z=y; while(z>1.0/1024){ z*=0.5; k++; }
    I Z=ip(z), s=ip(1.0), term=ip(1.0);
    for(int n=1;n<=8;n++){ term=idiv(imul(term,Z),ip((double)n)); s=(n&1)?isub(s,term):iadd(s,term); }
    I rem=idiv(imul(term,Z),ip(9.0)); s.lo=s.lo-rem.hi; s.hi=up_add(s.hi,rem.hi);
    for(int j=0;j<k;j++) s=isqr(s); if(s.lo<0) s.lo=0; return s; }
static I iexpI(I v){ I a=iexpm(v.hi), b=iexpm(v.lo); I r={a.lo,b.hi}; return r; }
static I Fp(int p, double XP1, double X3, I c){
    I x=imul(c,ip(X3)); I term=idiv(ip(3.0),ip(p+1.0)), s=term; int k;
    for(k=1;;k++){ term=imul(term, idiv(iscale(x,3.0), ip(p+1.0+3.0*k))); s=iadd(s,term);
        if(k>2*x.hi+20 && term.hi<1e-30*s.lo) break; }
    double rho=up_div(up_mul(3.0,x.hi),p+1.0+3.0*(k+1)); s.hi=up_add(s.hi,up_div(up_mul(term.hi,rho),dn_add(1.0,-rho)));
    return idiv(imul(imul(ip(XP1),iexpI(x)),s),ip(3.0)); }
static const double R=0.875, R3=343.0/512;
static double pw(double x,int n){ double r=1; for(int i=0;i<n;i++) r*=x; return r; }
#define KG 4096
#define JG (16*KG)
static double ELO[JG+1],EHI[JG+1];
static inline double tlo(const double* T,double c){ long j=(long)ceil(up_mul(c,(double)KG)); return j>JG?0:T[j]; }
static inline double thi(const double* T,double c){ long j=(long)floor(dn_mul(c,(double)KG)); if(j>JG) j=JG; if(j<0) j=0; return T[j]; }
static double rad_lo(double u){ u=fabs(u); if(u>=1) return 0; return isqrt(isub(ip(1.0),isqr(ip(u)))).lo; }
static double rad_hi(double u){ u=fabs(u); if(u>=1) return 0; return isqrt(isub(ip(1.0),isqr(ip(u)))).hi; }
static long NAMB=0;
static I lens_pt(double a,double b,double d){
    if(a<=0||b<=0){ I z={0,0}; return z; }
    double mn=fmin(a,b); I full=imul(imul(IPI,ip(mn)),ip(mn));
    double shi=up_add(a,b), slo=dn_add(a,b), dd1=fabs(a-b), dd2=fabs(up_add(a,-b)); double dlo=fmin(dd1,dd2), dhi=fmax(dd1,dd2);
    if(shi<=d){ I z={0,0}; return z; }
    if(d<=dlo) return full;
    if(slo>d && d>dhi){ I L=ilens(ip(a),ip(b),ip(d)); if(L.lo<0) L.lo=0; if(L.hi>full.hi) L.hi=full.hi; return L; }
    #pragma omp atomic
    NAMB++;
    I r={0,full.hi}; return r; }
static I LAM;
/* a(d) = pi (d^3 (8 - 3d) - 5)/12 for 1 <= d <= 2 */
static I a_of(I D){ return idiv(imul(IPI,isub(imul(imul(isqr(D),D),isub(ip(8.0),iscale(D,3.0))),ip(5.0))),ip(12.0)); }
/* |B(x) n B(v) \ B(u)| for x at distance d from v, cos angle z: slices perpendicular to vx on the k/MS grid.
   lower (up=0) or upper (up=1) bound over the cell [d0,d1] x [z0,z1] (d >= 1). */
static int MS;
static double slab(double d0,double d1,double z0,double z1,int up){
    double zm2=fmax(z0*z0,z1*z1), zn2=(z0<=0&&z1>=0)?0:fmin(z0*z0,z1*z1);
    double rho_lo=isqrt(isub(ip(1.0),ip(up_mul(zm2,1.0)))).lo, rho_hi=isqrt(isub(ip(1.0),ip(dn_mul(zn2,1.0)))).hi;
    if(!(rho_lo>=0)) rho_lo=0;
    double tot=0; int k0= up? (int)floor((d0-1)*MS) : (int)ceil((d1-1)*MS);
    for(int k=k0;k<MS;k++){ double x0=(double)k/MS, x1=(double)(k+1)/MS;
        double r, ru, rho;
        if(!up){ r=fmin(rad_lo(x1),rad_lo(up_add(d1,-x0))); double gap=(x1<z0)? dn_add(z0,-x1) : (x0>z1? dn_add(x0,-z1):0); ru=rad_hi(gap); rho=rho_lo; }
        else { r=fmin(rad_hi(fmax(x0,0)),rad_hi(fmax(dn_add(d0,-x1),0))); double far=fmax(fabs(up_add(x0,-z1)),fabs(up_add(x1,-z0))); ru=rad_lo(far); rho=rho_hi; }
        if(r<=0) continue;
        double area;
        if(!up) area=dn_add(dn_mul(dn_mul(IPI.lo,r),r), -lens_pt(r,ru,rho).hi);
        else area=up_add(up_mul(up_mul(IPI.hi,r),r), -lens_pt(r,ru,rho).lo);
        if(area<0) area=0;
        tot= up? up_add(tot,up_mul(area,1.0/MS)) : dn_add(tot,dn_mul(area,1.0/MS)); }
    return tot; }
/* lower bound of int int_{cell n {d > 2z}} d^2 dd dz (exact pieces; requires d >= 1) */
static double meas_out(double d0,double d1,double z0,double z1){
    /* region d > 2z  <=>  z < d/2 */
    I m=ip(0.0);
    double za=z0, zb=fmin(z1,0.5*d0); if(zb>za){ m=iadd(m,imul(idiv(isub(ip(pw(d1,3)),ip(pw(d0,3))),ip(3.0)),isub(ip(zb),ip(za)))); }   /* z < d0/2: full d range */
    double zc=fmax(z0,0.5*d0), zd=fmin(z1,0.5*d1);   /* d from 2z to d1: int (d1^3 - 8 z^3)/3 dz */
    if(zd>zc){ I A=ip(zc),B=ip(zd); I t=isub(imul(ip(pw(d1,3)),isub(B,A)), iscale(isub(imul(isqr(B),isqr(B)),imul(isqr(A),isqr(A))),2.0)); m=iadd(m,idiv(t,ip(3.0))); }
    return m.lo>0?m.lo:0; }
/* lower bound of int int_{cell n {1 < d <= 2z}} d^2 dd dz */
static double meas_in(double d0,double d1,double z0,double z1){
    I m=ip(0.0);
    double za=fmax(z0,0.5*d0), zb=fmin(z1,0.5*d1);
    if(zb>za){ I A=ip(za),B=ip(zb); I t=isub(iscale(isub(imul(isqr(B),isqr(B)),imul(isqr(A),isqr(A))),2.0), imul(ip(pw(d0,3)),isub(B,A))); m=iadd(m,idiv(t,ip(3.0))); }
    double zc=fmax(z0,0.5*d1); if(z1>zc){ I t=imul(isub(ip(pw(d1,3)),ip(pw(d0,3))),isub(ip(z1),ip(zc))); m=iadd(m,idiv(t,ip(3.0))); }
    return m.lo>0?m.lo:0; }
int main(int argc,char**argv){
    int N1D=atoi(argv[1]),N1Z=atoi(argv[2]),NBD=atoi(argv[3]),NBZ=atoi(argv[4]),NT=atoi(argv[5]); MS=atoi(argv[6]);
    iv_init(); LAM=idiv(iscale(IPI,5.0),ip(12.0)); int fails=0;
    #pragma omp parallel reduction(+:fails)
    { iv_init();
      #pragma omp for schedule(dynamic,64)
      for(int j=0;j<=JG;j++){ I c=ip((double)j/KG); I E=isub(imul(ip(R),Fp(8,pw(R,9),R3,c)), Fp(9,pw(R,10),R3,c)); ELO[j]=E.lo; EHI[j]=E.hi; }
      fails+=iv_fail; }
    /* b-cell data: db in [1,3] (NBD), zb in [-1,1] (NBZ) */
    int nb=NBD*NBZ; double *BAV=malloc(sizeof(double)*nb), *BM=malloc(sizeof(double)*nb), *EQ=malloc(sizeof(double)*NBD);
    #pragma omp parallel reduction(+:fails)
    { iv_init();
      #pragma omp for schedule(dynamic)
      for(int c=0;c<nb;c++){ int i=c/NBZ, j=c%NBZ; double d0=1+2.0*i/NBD, d1=1+2.0*(i+1)/NBD, z0=-1+2.0*j/NBZ, z1=-1+2.0*(j+1)/NBZ;
          BM[c]=meas_out(d0,d1,z0,z1); BAV[c]= (d1<=2)? slab(d0,d1,z0,z1,0) : 0; }
      #pragma omp for
      for(int i=0;i<NBD;i++){ I D=ip(1+2.0*(i+1)/NBD); I vol=iscale(isub(imul(isqr(D),D),ip(1.0)),1.0); vol=imul(idiv(iscale(IPI,4.0),ip(3.0)),vol);
          I a= (D.hi<=2)? a_of(D) : idiv(iscale(IPI,11.0),ip(12.0)); EQ[i]=isub(vol,a).hi; }
      fails+=iv_fail; }
    /* t-cells: cos, sin, measure of psi */
    int nt=2*NT; I *CP=malloc(sizeof(I)*nt), *SP=malloc(sizeof(I)*nt); double *MP=malloc(sizeof(double)*nt);
    for(int h=0;h<2;h++) for(int k=0;k<NT;k++){ I T0=ip((double)k/NT), T1=ip((double)(k+1)/NT);
        I c0=idiv(isub(ip(1.0),isqr(T0)),iadd(ip(1.0),isqr(T0))), c1=idiv(isub(ip(1.0),isqr(T1)),iadd(ip(1.0),isqr(T1)));
        I s0=idiv(iscale(T0,2.0),iadd(ip(1.0),isqr(T0))), s1=idiv(iscale(T1,2.0),iadd(ip(1.0),isqr(T1)));
        I C={c1.lo,c0.hi}; if(h) C=ineg(C); I S={s0.lo,s1.hi};
        I dpsi=iscale(isub(iatan(T1),iatan(T0)),2.0);   /* psi = 2 atan t (h=0) or pi - 2 atan t (h=1): same length */
        CP[h*NT+k]=C; SP[h*NT+k]=S; MP[h*NT+k]=dpsi.lo; }
    double SS=0; long kept=0;
    #pragma omp parallel reduction(+:fails,kept)
    { iv_init(); double loc=0;
      #pragma omp for schedule(dynamic)
      for(int w=0;w<N1D*N1Z;w++){ int i=w/N1Z, j=w%N1Z;
          double d0=1+(double)i/N1D, d1=1+(double)(i+1)/N1D, z0=0.5+0.5*j/N1Z, z1=0.5+0.5*(j+1)/N1Z;
          double mw=meas_in(d0,d1,z0,z1); if(mw<=0) continue;
          double a=a_of(ip(d1)).hi, p1=slab(d0,d1,z0,z1,1);
          double base=up_add(up_add(LAM.hi,a),p1);
          I D1={d0,d1}, Z1={z0,z1}; I S1=isqrt(isub(ip(1.0),isqr(Z1))); if(S1.lo<0) S1.lo=0;
          I W1x=imul(D1,Z1), W1y=imul(D1,S1);   /* w1 - v = (x along v->u, y, 0) */
          for(int ib=0;ib<NBD;ib++){ double e0=1+2.0*ib/NBD, e1=1+2.0*(ib+1)/NBD; if(e0>d1+1) break; if(e1<d0-1) continue; if(e0>=2) break;   /* |P2| = 0 for db >= 2 */
              double c=up_add(base,EQ[ib]); double glo=tlo(ELO,c); if(glo<=0) continue;
              for(int jb=0;jb<NBZ;jb++){ int cb=ib*NBZ+jb; if(BM[cb]<=0 || BAV[cb]<=0) continue;
                  double y0=-1+2.0*jb/NBZ, y1=-1+2.0*(jb+1)/NBZ; I DB={e0,e1}, ZB={y0,y1};
                  I SB=isqrt(isub(ip(1.0),isqr(ZB))); if(SB.lo<0) SB.lo=0;
                  I Bx=imul(DB,ZB), Bs=imul(DB,SB);
                  double dx2lo=isqr(isub(Bx,W1x)).lo;
                  for(int k=0;k<nt;k++){
                      I by=imul(Bs,CP[k]), bz=imul(Bs,SP[k]);
                      I dist2=iadd(iadd(isqr(isub(Bx,W1x)),isqr(isub(by,W1y))),isqr(bz));
                      if(dist2.lo>1.0) continue; if(dist2.hi>1.0) continue;   /* need |b - w1| <= 1 on the whole pair */
                      (void)dx2lo;
                      double dlo=sqrt(dist2.lo); I X=ip(dlo); double J=idiv(imul(imul(IPI,iadd(ip(4.0),X)),isqr(isub(ip(2.0),X))),ip(12.0)).hi;
                      double p2=dn_add(BAV[cb],-fmin(J,p1)); if(p2<=0) continue;
                      double g=dn_add(glo,-thi(EHI,dn_add(c,p2))); if(g<=0) continue;
                      loc=dn_add(loc,dn_mul(dn_mul(dn_mul(mw,BM[cb]),MP[k]),g)); kept++; } } } }
      #pragma omp critical
      { SS=dn_add(SS,loc); }
      fails+=iv_fail; }
    /* 2 pi (pair density) x 2 pi (azimuth of w1) x 2 (psi reflection) */
    double tot=dn_mul(SS,dn_mul(isqr(iscale(IPI,2.0)).lo,2.0));
    printf("N1D=%d N1Z=%d NBD=%d NBZ=%d NT=%d MS=%d  pairs %ld  CERTIFIED 2 pi SS2 >= %.10f  (ambiguous lens %ld, iv_fail %d)\n",
           N1D,N1Z,NBD,NBZ,NT,MS,kept,tot,NAMB,fails+iv_fail);
    return 0; }
