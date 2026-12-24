/* Rigorous lower bound for beta_3 (MST, d = 3): edge exclusion by a 3-edge search below R, components of 1, 2, 3
   points above R.  See mst/NOTE.md, section 3b.  Interval arithmetic with directed rounding (../interval/iv.h, ivexp.h).
     beta_3 >= R - I + C_1 + C_2 + C_3,
     I   = int_0^R (R-s) 2 pi s^2 e^{-lam s^3} ds - 2 pi int_{A} dw D(lam + a(w), b(w)),   lam = 5 pi/12,
     D(c,b) = int_0^R (R-s) s^5 e^{-c s^3} (1 - e^{-b s^3}) ds  (decreasing in c, increasing in b),
     A = B(u,1) \ B(v,1), u = 0, v = (1,0,0) (unit scale), a(w) = |A n B(v,|wv|)|, b(w) = |B(w,1) n B(v,1) \ B(u,1)|,
     C_1 = int_R^{5/2} e^{-omega r^3} dr,  C_2 = 2 pi int_0^1 u^2 K(V(u)) du,  K(c) = int_R^{5/2} r^3 e^{-c r^3} dr,
     C_3 = (1/6) int int 1{connected} G3(|U(0,y1,y2)|) dy1 dy2,  G3(c) = int_R^{5/2} r^6 e^{-c r^3} dr.
   Usage: lower3 NX NR NS NA NZ [R]   (R = switch radius, default 0.875; search cells x, rho; slices; C_3 cells in a, b and z = cos angle) */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <fenv.h>
#include "ivexp.h"
#pragma omp threadprivate(iv_fail)
static int anyfail=0;
#define FLUSHFAIL() do{ if(iv_fail){ _Pragma("omp critical") anyfail=1; iv_fail=0; } }while(0)
static inline double lo_(I a){ return a.lo; }
static inline double hi_(I a){ return a.hi; }
static I lens2(double a, double b, double d){
    if(a<=0 || b<=0) return ip(0.0);
    if(d>=a+b) return ip(0.0);
    double m=fmin(a,b);
    if(d<=fabs(a-b)) return imul(IPI, isqr(ip(m)));
    I A=ip(a), B=ip(b), D=ip(d);
    I c1=idiv(iadd(isqr(D), isub(isqr(A),isqr(B))), imul(ip(2.0),imul(D,A)));
    I c2=idiv(iadd(isqr(D), isub(isqr(B),isqr(A))), imul(ip(2.0),imul(D,B)));
    I K=imul(imul(isub(iadd(A,B),D), iadd(D,isub(A,B))), imul(iadd(D,isub(B,A)), iadd(D,iadd(A,B))));
    if(K.lo<0) K.lo=0;
    I r=isub(iadd(imul(isqr(A),iacos(c1)), imul(isqr(B),iacos(c2))), iscale(isqrt(K),0.5));
    I full=imul(IPI,isqr(ip(m)));
    if(r.lo<0) r.lo=0; if(r.hi>full.hi) r.hi=full.hi;
    return r;
}
static double crad_hi(double u0,double u1){ double m = (u0<=0 && u1>=0)? 0 : fmin(fabs(u0),fabs(u1));
    I v=isub(ip(1.0),isqr(ip(m))); if(v.hi<=0) return 0; return hi_(isqrt(ip(v.hi))); }
static double crad_lo(double u0,double u1){ double m=fmax(fabs(u0),fabs(u1));
    I v=isub(ip(1.0),isqr(ip(m))); if(v.lo<=0) return 0; return lo_(isqrt(ip(v.lo))); }
/* lens volume of two unit balls at distance d (decreasing in d): pi (4+d)(2-d)^2/12, 0 for d >= 2; lower bound at d */
static double Jlo(double d){ if(d>=2) return 0; I D=ip(d); return lo_(iscale(imul(IPI,imul(iadd(ip(4.0),D),isqr(isub(ip(2.0),D)))),1.0/12)); }

static double RR=0.875;
int main(int argc,char**argv){
    if(argc<6){ fprintf(stderr,"usage: NX NR NS NA NZ\n"); return 1; }
    int NX=atoi(argv[1]), NR=atoi(argv[2]), NS=atoi(argv[3]), NA=atoi(argv[4]), NZ=atoi(argv[5]); if(argc>6) RR=atof(argv[6]);
    iv_init();
    #pragma omp parallel
    { iv_init(); }
    I PI=IPI, R=ip(RR), LAM=iscale(imul(PI,ip(5.0)),1.0/12), OM=iscale(imul(PI,ip(4.0)),1.0/3);
    /* ---- tables: H8(c) = int_0^R (R-s) s^8 e^{-c s^3} ds = -dH/dc, H(c) = int_0^R (R-s) s^5 e^{-c s^3} ds and G3(c) = int_R^{5/2} r^6 e^{-c r^3} dr ---- */
    const int NH=7000; int NQ=getenv("NQT")?atoi(getenv("NQT")):40000; const double HC0=1.25, HDC=0.001;      /* c in [1.25, 8.25] */
    const int NG=13000; int NQG=NQ; const double GDC=0.001;              /* c in [0, 13] */
    double *Hlo=malloc(sizeof(double)*(NH+1)), *Hhi=malloc(sizeof(double)*(NH+1));
    double *Glo=malloc(sizeof(double)*(NG+1)), *Ghi=malloc(sizeof(double)*(NG+1));
    #pragma omp parallel for schedule(dynamic)
    for(int g=0; g<=NH; g++){ I c=ip(HC0+g*HDC); double lo=0, hi=0;   /* grid values are exact doubles? use interval */
        c=iadd(ip(HC0),imul(ip((double)g),ip(HDC)));
        for(int j=0;j<NQ;j++){ I s0=iscale(imul(R,ip((double)j)),1.0/NQ), s1=iscale(imul(R,ip((double)(j+1))),1.0/NQ), ds=isub(s1,s0);
            I s03=imul(isqr(s0),s0), s13=imul(isqr(s1),s1);
            I lw=imul(imul(isub(R,s1), imul(isqr(s03),isqr(s0))), iexpneg(imul(c,s13)));
            I up=imul(imul(isub(R,s0), imul(isqr(s13),isqr(s1))), iexpneg(imul(c,s03)));
            if(lw.lo>0) lo+=lo_(imul(lw,ds)); hi=up_add(hi,hi_(imul(up,ds))); }
        Hlo[g]=lo; Hhi[g]=hi; FLUSHFAIL(); }
    #pragma omp parallel for schedule(dynamic)
    for(int g=0; g<=NG; g++){ I c=imul(ip((double)g),ip(GDC)); double lo=0, hi=0; I W=isub(ip(2.5),R);
        for(int j=0;j<NQG;j++){ I r0=iadd(R,iscale(imul(W,ip((double)j)),1.0/NQG)), r1=iadd(R,iscale(imul(W,ip((double)(j+1))),1.0/NQG)), dr=isub(r1,r0);
            I r03=imul(isqr(r0),r0), r13=imul(isqr(r1),r1);
            lo+=lo_(imul(imul(isqr(r03),iexpneg(imul(c,r13))),dr));
            hi=up_add(hi,hi_(imul(imul(isqr(r13),iexpneg(imul(c,r03))),dr))); }
        Glo[g]=lo; Ghi[g]=hi; FLUSHFAIL(); }
    /* lookups: H decreasing; H(c) >= Hlo[ceil], H(c) <= Hhi[floor] */
    #define HLO(cu) ({ double _c=(cu); int _k=(int)ceil((_c-HC0)/HDC); while(_k>0 && lo_(iadd(ip(HC0),imul(ip((double)(_k-1)),ip(HDC))))>=_c) _k--; \
        while(lo_(iadd(ip(HC0),imul(ip((double)_k),ip(HDC))))<_c) _k++; (_k>NH)? 0.0 : Hlo[_k]; })
    #define HHI(cl) ({ double _c=(cl); int _k=(int)floor((_c-HC0)/HDC); if(_k>NH) _k=NH; \
        while(_k>=0 && hi_(iadd(ip(HC0),imul(ip((double)_k),ip(HDC))))>_c) _k--; if(_k<0){ iv_fail=1; _k=0;} Hhi[_k]; })
    /* ---- I0 upper: int_0^R (R-s) 2 pi s^2 e^{-lam s^3} ds ---- */
    double I0=0; { const int N0=2000000;
        #pragma omp parallel for reduction(+:I0)
        for(int j=0;j<N0;j++){ I s0=iscale(imul(R,ip((double)j)),1.0/N0), s1=iscale(imul(R,ip((double)(j+1))),1.0/N0);
            I up=imul(imul(isub(R,s0),isqr(s1)),iexpneg(imul(LAM,imul(isqr(s0),s0))));
            I0+= hi_(imul(up,isub(s1,s0)))*(1+1e-15)+1e-300; FLUSHFAIL(); }
        I0=hi_(imul(iscale(PI,2.0),ip(I0)))*(1+1e-12); }
    /* ---- search sum: int_A dw D(lam + a, b) ---- */
    double SS=0; long ncell=0;
    const double hx=1.5/NX, hr=1.0/NR, hs=1.5/NS;
    #pragma omp parallel for schedule(dynamic) reduction(+:SS,ncell)
    for(int i=0;i<NX;i++){ double x0=-1.0+i*hx, x1=-1.0+(i+1)*hx;
      for(int k=0;k<NR;k++){ double r0=k*hr, r1=(k+1)*hr;
        I X0=ip(x0), X1=ip(x1), R0=ip(r0), R1=ip(r1);
        I wmax=iadd(isqr(ip(fmax(fabs(x0),fabs(x1)))),isqr(R1)); if(wmax.hi>1) continue;          /* inside B(u,1) */
        I vmin=iadd(isqr(isub(ip(1.0),X1)),isqr(R0)); if(vmin.lo<1) continue;                       /* outside B(v,1) */
        I dmax=isqrt(iadd(isqr(isub(ip(1.0),X0)),isqr(R1))); double dh=fmin(dmax.hi,2.0);
        I D=ip(dh); I a=iscale(imul(PI,isub(imul(imul(isqr(D),D),isub(ip(8.0),iscale(D,3.0))),ip(5.0))),1.0/12);
        double cup=hi_(iadd(LAM,ip(a.hi)));
        I bsum=ip(0.0);
        for(int j=0;j<NS;j++){ double s0=0.5+j*hs, s1=0.5+(j+1)*hs; if(s0>=x1+1) break; if(s1<=x0-1) continue;
            /* F = |D_w n D_v \ D_u| = lens(rw,rv,rho) - lens(rw,ru,rho) (D_u inside D_v, concentric, for x' >= 1/2).
               F >= G(rho) = lens(rwl,rvl,rho) - lens(rwl,ruh,rho) if ruh <= rvl (G increasing in the first radius
               when the subtracted disc is inside), and G is Lipschitz in rho with constant <= 2 rwl (common chords). */
            double rwl=crad_lo(s0-x1,s1-x0), rvl=crad_lo(s0-1,s1-1), ruh=crad_hi(s0,s1);
            if(ruh>rvl || rwl<=0) continue;
            double rm=0.5*(r0+r1); I Lip=imul(ip(rwl),isub(ip(r1),ip(r0)));   /* 2 rwl * (h/2) */
            double dl=lo_(isub(isub(lens2(rwl,rvl,rm),lens2(rwl,ruh,rm)),Lip));
            if(dl>0) bsum=iadd(bsum, ip(lo_(imul(ip(dl),isub(ip(s1),ip(s0)))))); }
        double blo=bsum.lo; if(getenv("DBG") && i==NX*8/15 && k==NR*3/5) printf("DBGb a<=%g blo=%g\n",a.hi,blo); if(blo<=0) continue;
        /* D(c,b) = H(c) - H(c+b) = int_c^{c+b} H8 >= sum_{j=1..MB} (b/MB) H8(c + j b/MB)  (H8 decreasing) */
        const int MB=16; double Dl=0; double bm=lo_(iscale(ip(blo),1.0/MB));
        for(int j=1;j<=MB;j++){ double arg=hi_(iadd(ip(cup),imul(ip((double)j),ip(bm)))); Dl+=lo_(imul(ip(bm),ip(HLO(arg)))); }
        Dl*= (1-1e-15); if(Dl<=0) continue;
        double hl=0, hh=0;
        double vol=lo_(imul(imul(PI,isub(isqr(R1),isqr(R0))),isub(X1,X0)));
        if(getenv("DBG") && i==NX*8/15 && k==NR*3/5) printf("DBG x=[%g,%g] rho=[%g,%g] a<=%g b>=%g cup=%g Hlo=%g Hhi=%g D>=%g vol=%g\n",x0,x1,r0,r1,a.hi,blo,cup,hl,hh,Dl,vol);
        SS+=lo_(imul(ip(vol),ip(Dl)))*(1-1e-15); ncell++; FLUSHFAIL(); } }
    double Iup=hi_(isub(ip(I0),imul(iscale(PI,2.0),ip(SS))));
    /* ---- C_1 and C_2 lower ---- */
    double C1=0; { const int N1=200000; I W=isub(ip(2.5),R);
        for(int j=0;j<N1;j++){ I r0=iadd(R,iscale(imul(W,ip((double)j)),1.0/N1)), r1=iadd(R,iscale(imul(W,ip((double)(j+1))),1.0/N1));
            C1+=lo_(imul(iexpneg(imul(OM,imul(isqr(r1),r1))),isub(r1,r0))); } }
    double C2=0; { const int NU=2048, N2=20000; I W=isub(ip(2.5),R);
        #pragma omp parallel for reduction(+:C2)
        for(int m=0;m<NU;m++){ I u0=ip((double)m/NU), u1=ip((double)(m+1)/NU);
            I V=imul(PI,isub(ip(8.0/3.0),iscale(imul(iadd(ip(4.0),u1),isqr(isub(ip(2.0),u1))),1.0/12)));   /* V(u1) upper end used */
            I Vc=imul(PI,isub(iscale(ip(8.0),1.0/3.0),iscale(imul(iadd(ip(4.0),u1),isqr(isub(ip(2.0),u1))),1.0/12)));
            double cv=hi_(Vc); double K=0;
            for(int j=0;j<N2;j++){ I r0=iadd(R,iscale(imul(W,ip((double)j)),1.0/N2)), r1=iadd(R,iscale(imul(W,ip((double)(j+1))),1.0/N2));
                I r03=imul(isqr(r0),r0), r13=imul(isqr(r1),r1);
                K+=lo_(imul(imul(r03,iexpneg(imul(ip(cv),r13))),isub(r1,r0))); }
            I du=iscale(isub(imul(isqr(u1),u1),imul(isqr(u0),u0)),1.0/3);
            C2+=lo_(imul(du,ip(K))); (void)V; FLUSHFAIL(); }
        C2=lo_(imul(iscale(PI,2.0),ip(C2))); }
    /* ---- C_3 lower ---- */
    double C3=0; { const double ha=2.0/NA, hz=2.0/NZ; double om3=hi_(iscale(OM,3.0));
        #pragma omp parallel for schedule(dynamic) reduction(+:C3)
        for(int ia=0;ia<NA;ia++){ double a0=ia*ha, a1=(ia+1)*ha;
          for(int ib=0;ib<NA;ib++){ double b0=ib*ha, b1=(ib+1)*ha;
            for(int iz=0;iz<NZ;iz++){ double z0=-1+iz*hz, z1=-1+(iz+1)*hz;
              /* d23^2 = a^2 + b^2 - 2 a b z: max over the box at a vertex (convex in (a,b) for |z|<=1, linear in z) */
              double dm=0; double av[2]={a0,a1}, bv[2]={b0,b1}, zv[2]={z0,z1};
              for(int p=0;p<2;p++)for(int q=0;q<2;q++)for(int r=0;r<2;r++){ I A=ip(av[p]),B=ip(bv[q]);
                  I d2=isub(iadd(isqr(A),isqr(B)),iscale(imul(imul(A,B),ip(zv[r])),2.0)); if(d2.hi>dm) dm=d2.hi; }
              double d23=hi_(isqrt(ip(fmax(dm,0))));
              int conn=(a1<=1 && b1<=1) || (a1<=1 && d23<=1) || (b1<=1 && d23<=1); if(!conn) continue;
              double j1=Jlo(a1), j2=Jlo(b1), j3=Jlo(d23); double mn=fmin(j1,fmin(j2,j3));
              double two=lo_(isub(iadd(iadd(ip(j1),ip(j2)),ip(j3)),ip(mn)));
              double Uup=hi_(isub(ip(om3),ip(two)));
              int k=(int)ceil(Uup/GDC); while(k>0 && lo_(imul(ip((double)(k-1)),ip(GDC)))>=Uup) k--; while(lo_(imul(ip((double)k),ip(GDC)))<Uup) k++;
              if(k>NG) continue;
              I m=iscale(imul(imul(isub(imul(isqr(ip(a1)),ip(a1)),imul(isqr(ip(a0)),ip(a0))),isub(imul(isqr(ip(b1)),ip(b1)),imul(isqr(ip(b0)),ip(b0)))),isub(ip(z1),ip(z0))),1.0/9);
              C3+=lo_(imul(m,ip(Glo[k])))*(1-1e-15); FLUSHFAIL(); } } }
        C3=lo_(iscale(imul(isqr(PI),ip(C3)),8.0/6.0)); }
    /* ---- C_3, second evaluation: y1 = (a,0,0) on the axis, y2 = (x2, rho2) in cylindrical coordinates,
       dy1 dy2 = 8 pi^2 a^2 rho2 da drho2 dx2.  In a slice p1 = x' the discs of B(0,1) and B(y1,1) are concentric,
       so the slice of the union has area pi Rm^2 + pi r2^2 - lens(r2, Rm, rho2), Rm = larger of the two radii; this is
       increasing in Rm, r2 and rho2 (d/dRm = 2 pi Rm - arc inside D2 >= 0), so corner values bound it above. ---- */
    double C3b=0; { const int NA2=NA, NX2=2*NA, NR2=NA; const double ha=2.0/NA2, hx2=4.0/NX2, hr2=2.0/NR2; const int NS3=2*NS; const double hs3=6.0/NS3;
        #pragma omp parallel for schedule(dynamic) reduction(+:C3b)
        for(int ia=0;ia<NA2;ia++){ double a0=ia*ha, a1=(ia+1)*ha;
          for(int ix=0;ix<NX2;ix++){ double x0=-2+ix*hx2, x1=-2+(ix+1)*hx2;
            for(int ir=0;ir<NR2;ir++){ double q0=ir*hr2, q1=(ir+1)*hr2;
              double mx2=fmax(fabs(x0),fabs(x1)); double d02=hi_(iadd(isqr(ip(mx2)),isqr(ip(q1))));
              double m12=fmax(fabs(hi_(isub(ip(x1),ip(a0)))),fabs(lo_(isub(ip(x0),ip(a1))))); double d12=hi_(iadd(isqr(ip(m12)),isqr(ip(q1))));
              int c01=(a1<=1), c02=(d02<=1), c12=(d12<=1);
              if(c01+c02+c12<2) continue;
              double lo3=fmin(-1.0, x0-1), hi3=fmax(a1+1, x1+1); I U=ip(0.0);
              for(int j=0;j<NS3;j++){ double s0=-3+j*hs3, s1=-3+(j+1)*hs3; if(s1<=lo3||s0>=hi3) continue;
                  double Rm=fmax(crad_hi(s0,s1), crad_hi(lo_(isub(ip(s0),ip(a1))), hi_(isub(ip(s1),ip(a0)))));
                  double r2=crad_hi(lo_(isub(ip(s0),ip(x1))), hi_(isub(ip(s1),ip(x0))));
                  I ar=isub(iadd(imul(IPI,isqr(ip(Rm))),imul(IPI,isqr(ip(r2)))), ip(lo_(lens2(r2,Rm,q1))));
                  U=iadd(U, imul(ip(ar.hi), isub(ip(s1),ip(s0)))); }
              double Uup=U.hi;
              int k=(int)ceil(Uup/GDC); while(k>0 && lo_(imul(ip((double)(k-1)),ip(GDC)))>=Uup) k--; while(lo_(imul(ip((double)k),ip(GDC)))<Uup) k++;
              if(k>NG) continue;
              I m=imul(imul(iscale(isub(imul(isqr(ip(a1)),ip(a1)),imul(isqr(ip(a0)),ip(a0))),1.0/3), iscale(isub(isqr(ip(q1)),isqr(ip(q0))),0.5)), isub(ip(x1),ip(x0)));
              C3b+=lo_(imul(m,ip(Glo[k])))*(1-1e-15); FLUSHFAIL(); } } }
        C3b=lo_(iscale(imul(isqr(PI),ip(C3b)),8.0/6.0)); }
    printf("  C3 (second evaluation, slices) >= %.10f\n", C3b);
    if(C3b>C3) C3=C3b;
    I beta=iadd(iadd(iadd(isub(R,ip(Iup)),ip(C1)),ip(C2)),ip(C3));
    printf("lower3 NX=%d NR=%d NS=%d NA=%d NZ=%d R=%.17g  cells %ld\n",NX,NR,NS,NA,NZ,RR,ncell);
    printf("  I0 <= %.10f  search sum >= %.10f  I <= %.10f\n  C1 >= %.10f  C2 >= %.10f  C3 >= %.10f\n",I0,SS,Iup,C1,C2,C3);
    printf("  CERTIFIED beta_3 >= %.10f   (iv_fail=%d)\n", beta.lo, anyfail|iv_fail);
    return 0; }
