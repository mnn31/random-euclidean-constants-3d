/* Certified lower bound for the expected saving per point of rule R1 in 3D (see NOTE sections 4 and 5).
   S >= P_lo - Rej_hi, with (c = cos theta, t = d1/d2, z in units of d2)
   P   = 8 pi^2 Gamma(7/3)/3  int_0^1 dt int_{-1/2}^{t/2} dc  t^2 sigma(t,c) a(t)^{-7/3}
   Rej <= 8 pi^2 Gamma(10/3)/3 int dt dc t^2 sigma 2 int_{Z, z3>=0} U^{-10/3} dz
   a(t) = 2 omega - J(t), J(d) = pi (4+d)(2-d)^2/12 (two unit balls at distance d <= 2), U = a + E2 + Ez,
   E2 = max(0, omega - J(1) - J(|y1 y2|)), Ez = max(0, omega - J(|z|) - J(|z y1|) - J(|z y2|)).
   usage: r1cert3 NT NC NZ   (P uses 64*NT x 64*NC cells; Rej uses NT x NC x (2NZ x 2NZ x NZ) cells)
   Build: gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -o r1cert3 r1cert3.c -lm */
#include "../../mst/interval/iv.h"
#include <omp.h>
static I OMEGA, J1, G43; static int anyfail=0;
static I iJ(I d){ /* J decreasing on [0,2]; d >= 0; J = 0 for d >= 2 */
    double lo=d.lo<0?0:d.lo, hi=d.hi; I r;
    I A=ip(lo), B=ip(hi>2?2:hi);
    I ja=idiv(imul(IPI,imul(iadd(ip(4.0),A),isqr(isub(ip(2.0),A)))),ip(12.0));
    I jb=idiv(imul(IPI,imul(iadd(ip(4.0),B),isqr(isub(ip(2.0),B)))),ip(12.0));
    r.lo=(hi>=2)?0:(jb.lo<0?0:jb.lo); r.hi=ja.hi; return r; }
static I icbrt_pt(double x){ /* x > 0: float guess in round-to-nearest, then widened until verified by cubing */
    fesetround(FE_TONEAREST); double c=cbrt(x); fesetround(FE_DOWNWARD);
    I r={c,c};
    for(int k=0;k<64;k++){ r.lo=nextafter(r.lo,0); r.hi=nextafter(r.hi,INFINITY);
        I l3=imul(ip(r.lo),isqr(ip(r.lo))), h3=imul(ip(r.hi),isqr(ip(r.hi)));
        if(l3.hi<=x && h3.lo>=x) return r; }
    iv_fail=1; r.lo=0; r.hi=INFINITY; return r; }
static I ipow_m(I x,int num){ /* x^{-num/3}, x > 0, num = 7 or 10 */
    I c={icbrt_pt(x.lo).lo, icbrt_pt(x.hi).hi};   /* cbrt increasing */
    I p= (num==7)? imul(isqr(x),c) : imul(imul(x,isqr(x)),c);
    return idiv(ip(1.0),p); }
/* sigma(t,c) for scalars, with cos(theta+pi/3) = c/2 - (sqrt3/2) sqrt(1-c^2); 0 if c <= -1/2 */
static I isig(double t,double c){ if(c<=-0.5){ I z={0,0}; return z; }
    I C=ip(c), T=ip(t), S3=isqrt(ip(3.0));
    I cc=isub(idiv(C,ip(2.0)), imul(idiv(S3,ip(2.0)), isqrt(isub(ip(1.0),isqr(C)))));
    I q=isqrt(isub(iadd(ip(1.0),isqr(T)), iscale(imul(T,cc),2.0)));
    I s=isub(iadd(ip(1.0),T),q); if(s.lo<0) s.lo=0; return s; }
static I idist(I a0,I a1,I a2,I b0,I b1,I b2){ return isqrt(iadd(iadd(isqr(isub(a0,b0)),isqr(isub(a1,b1))),isqr(isub(a2,b2)))); }
int main(int argc,char**argv){
    iv_init(); int NT=atoi(argv[1]), NC=atoi(argv[2]), NZ=atoi(argv[3]);
    OMEGA=idiv(iscale(IPI,4.0),ip(3.0)); J1=iJ(ip(1.0));
    G43.lo=0.8929795115692491; G43.hi=0.8929795115692493;   /* Gamma(4/3) = 0.89297951156924921122..., checked in arb */
    I G73=imul(idiv(ip(4.0),ip(3.0)),G43), G103=imul(idiv(ip(7.0),ip(3.0)),G73);
    I K7=idiv(imul(imul(iscale(isqr(IPI),8.0),ip(1.0)),G73),ip(3.0)), K10=idiv(iscale(imul(isqr(IPI),G103),8.0),ip(3.0));
    /* ---- P lower ---- */
    int pt=64*NT, pc=64*NC; double Ps=0;
    #pragma omp parallel
    { iv_init(); double loc=0;
    #pragma omp for schedule(dynamic,16)
    for(int i=0;i<pt;i++){ double t0=(double)i/pt, t1=(double)(i+1)/pt;      /* exact: pt power of 2 */
      I a=isub(iscale(OMEGA,2.0), iJ(ip(t1)));            /* a increasing in t: upper at t1 */
      double am=ipow_m(ip(a.hi),7).lo; double w=dn_mul(t0,t0);
      for(int j=0;j<pc;j++){ double dc=1.0/pc, c0=-0.5+(double)j/pc, c1=c0+dc;   /* c in [-1/2, 1/2], exact */
        if(c1>t0/2) continue;                              /* need c <= t/2 on the whole cell */
        double s=isig(t0,c0).lo;                           /* sigma increasing in t and c */
        loc+=dn_mul(dn_mul(dn_mul(w,s),am),dn_mul(1.0/pt,dc)); } }
    #pragma omp critical
    { Ps=dn_add(Ps,loc); anyfail|=iv_fail; } }
    double Plo=dn_mul(K7.lo,Ps);
    /* ---- Rejection upper ---- */
    double Rs=0; long nz=0;
    #pragma omp parallel reduction(+:nz)
    { iv_init(); double loc=0;
    #pragma omp for schedule(dynamic,1) collapse(2)
    for(int i=0;i<NT;i++) for(int j=0;j<NC;j++){
      double t0=(double)i/NT, t1=(double)(i+1)/NT, c0=-0.5+(double)j/NC, c1=c0+1.0/NC;
      if(c0>t1/2) continue;                               /* cell has no c <= t/2 */
      double sh=isig(t1,c1).hi; if(sh<=0) continue;
      double th=up_mul(t1,t1);
      I T={t0,t1}, C={c0,c1};
      I y1x=imul(T,C), y1y=imul(T,isqrt(isub(ip(1.0),isqr(C)))), Z0=ip(0.0);
      I a=isub(iscale(OMEGA,2.0), iJ(ip(t0)));            /* lower at t0 */
      I d12=isqrt(isub(iadd(ip(1.0),isqr(T)), iscale(imul(T,C),2.0)));
      I e2=isub(isub(OMEGA,J1), iJ(d12)); double E2=e2.lo>0?e2.lo:0;
      double hz=1.0/NZ; double cellsum=0;
      for(int p=0;p<2*NZ;p++) for(int q=0;q<2*NZ;q++) for(int r=0;r<NZ;r++){
        I zx={p*hz,(p+1)*hz}, zy={-1+q*hz,-1+(q+1)*hz}, zz={r*hz,(r+1)*hz};    /* box [0,2]x[-1,1]x[0,1] */
        I d0=idist(zx,zy,zz,Z0,Z0,Z0), d1=idist(zx,zy,zz,y1x,y1y,Z0), d2=idist(zx,zy,zz,ip(1.0),Z0,Z0);
        if(!(d2.lo<1 && d2.hi>t0 && d0.hi>=1 && d1.hi>=1)) continue;     /* cell cannot meet Z */
        nz++;
        I ez=isub(isub(isub(OMEGA,iJ(d0)),iJ(d1)),iJ(d2)); double Ez=ez.lo>0?ez.lo:0;
        double U=dn_add(dn_add(a.lo,E2),Ez);
        double v=ipow_m(ip(U),10).hi;
        cellsum=up_add(cellsum, up_mul(v, up_mul(hz,up_mul(hz,hz))));
      }
      loc=up_add(loc, up_mul(up_mul(th,sh), up_mul(cellsum, up_mul(2.0, up_mul(1.0/NT,1.0/NC)))));
    }
    #pragma omp critical
    { Rs=up_add(Rs,loc); anyfail|=iv_fail; } }
    double Rhi=up_mul(K10.hi,Rs);
    printf("R1 3D: P cells %dx%d, Rej cells %dx%dx(%d^2 x %d), z-cells used %ld\n",pt,pc,NT,NC,2*NZ,NZ,nz);
    printf("  proposals saving >= %.8f\n  rejected saving <= %.8f\n  CERTIFIED saving s* >= %.8f  (iv_fail=%d)\n",Plo,Rhi,dn_add(Plo,-Rhi),anyfail|iv_fail);
    return 0; }
