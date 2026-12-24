/* Search 2 for the 3D MST lower bound (see mst/NOTE.md, section 3b).  Adds to the search sum of lower3.c the term
     SS2 = int_{A_u} dw int_{E(w)} db D2(lam + a(w) + P1(w) + e(w,b), P2(w,b)),
   D2(c,p) = int_0^R (R-s) s^8 e^{-c s^3} (1 - e^{-p s^3}) ds = int_c^{c+p} H11,  H11(c) = int_0^R (R-s) s^11 e^{-c s^3} ds,
   where (unit scale, u = 0, v = (1,0,0)):
     A_u = B(u,1) \ B(v,1), A_v = B(v,1) \ B(u,1), w = first-step point (closest to v in A_u),
     P1(w) = |B(w,1) n A_v| (empty: step 1 failed),  E(w) = B(w,1) \ (B(u,1) u B(v,1)),
     b = point of E(w) closest to v,  e(w,b) = |E(w) n B(v,|bv|)|,  P2 = |B(b,1) n A_v \ B(w,1)|.
   The four regions A_u n B(v,|wv|), P1, E n B(v,|bv|) and P2 are pairwise disjoint.  I of lower3.c may be lowered
   by 2 pi SS2.  Pairs whose whole possible contribution is below 1e-15 are dropped (dropping only lowers SS2).
   Usage: s2 NX NR NBX NBR NPHI NS [R]  */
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
static double RR=0.875;
/* F = lens(rw,rout,rho) - lens(rw,rin,rho) for concentric discs rin <= rout (area of D_w in the annulus).
   Increasing in rw, rout; decreasing in rin; Lipschitz in rho with constant <= 2 rw (hr = full rho cell width). */
static double Fup(double rwh,double routh,double rinl,double rm,double hr){ if(rwh<=0||routh<=0) return 0; if(rinl>routh) return 0;
    I v=isub(lens2(rwh,routh,rm),lens2(rwh,rinl,rm)); return hi_(iadd(v,imul(ip(rwh),ip(hr)))); }
static double Flo(double rwl,double routl,double rinh,double rm,double hr){ if(rwl<=0||routl<=0) return 0; if(rinh>routl) return 0;
    I v=isub(isub(lens2(rwl,routl,rm),lens2(rwl,rinh,rm)),imul(ip(rwl),ip(hr))); return v.lo>0? v.lo:0; }
static double crad_d_hi(double d,double u0,double u1){ double m=(u0<=0&&u1>=0)?0:fmin(fabs(u0),fabs(u1)); I v=isub(isqr(ip(d)),isqr(ip(m))); if(v.hi<=0) return 0; return hi_(isqrt(ip(v.hi))); }
int main(int argc,char**argv){
    if(argc<7){ fprintf(stderr,"usage: NX NR NBX NBR NPHI NS [R]\n"); return 1; }
    int NX=atoi(argv[1]), NR=atoi(argv[2]), NBX=atoi(argv[3]), NBR=atoi(argv[4]), NPHI=atoi(argv[5]), NS=atoi(argv[6]); if(argc>7) RR=atof(argv[7]);
    iv_init();
    #pragma omp parallel
    { iv_init(); }
    I PI=IPI, R=ip(RR), LAM=iscale(imul(PI,ip(5.0)),1.0/12);
    const int NH=11000; const int NQ=40000; const double HC0=1.25, HDC=0.001;   /* c in [1.25, 12.25] */
    double *Hlo=malloc(sizeof(double)*(NH+1)), *Hhi=malloc(sizeof(double)*(NH+1));
    #pragma omp parallel for schedule(dynamic)
    for(int g=0; g<=NH; g++){ I c=iadd(ip(HC0),imul(ip((double)g),ip(HDC))); double lo=0, hi=0;
        for(int j=0;j<NQ;j++){ I s0=iscale(imul(R,ip((double)j)),1.0/NQ), s1=iscale(imul(R,ip((double)(j+1))),1.0/NQ);
            I s03=imul(isqr(s0),s0), s13=imul(isqr(s1),s1);
            I p0=imul(imul(isqr(s03),s03),isqr(s0)), p1=imul(imul(isqr(s13),s13),isqr(s1));   /* s^9 s^2 = s^11 */
            I v=imul(imul(isub(R,s1),p0),iexpneg(imul(c,s13)));
            I w=imul(imul(isub(R,s0),p1),iexpneg(imul(c,s03)));
            if(v.lo>0) lo+=lo_(imul(v,isub(s1,s0))); hi=up_add(hi,hi_(imul(w,isub(s1,s0)))); }
        Hlo[g]=lo; Hhi[g]=hi; FLUSHFAIL(); }
    #define HLO(cu) ({ double _c=(cu); int _k=(int)ceil((_c-HC0)/HDC); if(_k<0)_k=0; while(_k>0 && lo_(iadd(ip(HC0),imul(ip((double)(_k-1)),ip(HDC))))>=_c) _k--; \
        while(_k<=NH && lo_(iadd(ip(HC0),imul(ip((double)_k),ip(HDC))))<_c) _k++; (_k>NH)? 0.0 : Hlo[_k]; })
    /* upper value of H11 at c (decreasing): grid point <= c; used only to skip negligible pairs */
    #define HHI(cl) ({ double _c=(cl); int _k=(int)floor((_c-HC0)/HDC); if(_k>NH)_k=NH; if(_k<0)_k=0; Hhi[_k]; })
    const double hx=1.5/NX, hr=1.0/NR, hs=1.5/NS;
    const double hbx=3.5/NBX, hbr=2.0/NBR, hph=M_PI/NPHI;
    const int ND=160; const double hd=2.0/ND;   /* d grid on [1,3] for e */
    double SS2=0; long npairs=0, nskip=0;
    #pragma omp parallel for schedule(dynamic) reduction(+:SS2,npairs,nskip)
    for(int i=0;i<NX;i++){ double x0=-1.0+i*hx, x1=-1.0+(i+1)*hx;
      double *P1s=malloc(sizeof(double)*NS); double *et=malloc(sizeof(double)*(ND+1));
      for(int k=0;k<NR;k++){ double r0=k*hr, r1=(k+1)*hr, rm=0.5*(r0+r1);
        I X0=ip(x0), X1=ip(x1), R0=ip(r0), R1=ip(r1);
        I wmax=iadd(isqr(ip(fmax(fabs(x0),fabs(x1)))),isqr(R1)); if(wmax.hi>1) continue;
        I vmin=iadd(isqr(isub(ip(1.0),X1)),isqr(R0)); if(vmin.lo<1) continue;
        I dmax=isqrt(iadd(isqr(isub(ip(1.0),X0)),isqr(R1))); double dh=fmin(dmax.hi,2.0);
        I D=ip(dh); I a=iscale(imul(PI,isub(imul(imul(isqr(D),D),isub(ip(8.0),iscale(D,3.0))),ip(5.0))),1.0/12);
        double P1=0;
        for(int j=0;j<NS;j++){ double s0=0.5+j*hs, s1=0.5+(j+1)*hs; P1s[j]=0; if(s0>=x1+1||s1<=x0-1) continue;
            double rwh=crad_hi(s0-x1,s1-x0), rvh=crad_hi(s0-1,s1-1), rul=crad_lo(s0,s1);
            P1s[j]=Fup(rwh,rvh,rul,rm,r1-r0); P1=up_add(P1,hi_(imul(ip(P1s[j]),ip(hs)))); }
        for(int kd=0;kd<=ND;kd++){ double d=1+kd*hd; double e=0; const int NSE=2*NS; const double hse=3.0/NSE;
            for(int j=0;j<NSE;j++){ double s0=-1.0+j*hse, s1=-1.0+(j+1)*hse; if(s0>=x1+1||s1<=x0-1) continue;
                double rwh=crad_hi(s0-x1,s1-x0), routh=crad_d_hi(d,s0-1,s1-1);
                double rinl=fmax(crad_lo(s0,s1),crad_lo(s0-1,s1-1));
                double f=Fup(rwh,routh,rinl,rm,r1-r0); e=up_add(e,hi_(imul(ip(f),ip(hse)))); }
            et[kd]=e; }
        double c1=hi_(iadd(iadd(LAM,ip(a.hi)),ip(P1)));
        double vw=lo_(imul(imul(PI,isub(isqr(R1),isqr(R0))),isub(X1,X0)));
        double inner=0;
        for(int ib=0;ib<NBX;ib++){ double b0=-2.0+ib*hbx, b1=-2.0+(ib+1)*hbx; if(b0>=x1+1||b1<=x0-1) continue;
          double mdx=fmax(fabs(hi_(isub(ip(b1),ip(x0)))),fabs(lo_(isub(ip(b0),ip(x1)))));
          for(int jb=0;jb<NBR;jb++){ double q0=jb*hbr, q1=(jb+1)*hbr, qm=0.5*(q0+q1);
            double mxb=(b0<=0&&b1>=0)?0:fmin(fabs(b0),fabs(b1)); if(lo_(iadd(isqr(ip(mxb)),isqr(ip(q0))))<=1) continue;
            double mxv=(b0<=1&&b1>=1)?0:fmin(fabs(b0-1),fabs(b1-1)); if(lo_(iadd(isqr(ip(mxv)),isqr(ip(q0))))<=1) continue;
            double dvb=hi_(isqrt(iadd(isqr(ip(fmax(fabs(hi_(isub(ip(b1),ip(1.0)))),fabs(lo_(isub(ip(b0),ip(1.0))))))),isqr(ip(q1)))));
            int kd=(int)ceil((dvb-1)/hd); if(kd<0) kd=0; while(kd<=ND && lo_(iadd(ip(1.0),imul(ip((double)kd),ip(hd))))<dvb) kd++; if(kd>ND) continue;
            double eup=et[kd]; double c=hi_(iadd(ip(c1),ip(eup)));
            double vb1=(q1*q1-q0*q0)*0.5*(b1-b0)*2*hph;
            if(vw*vb1*NPHI*2.9*HHI(c)<1e-15){ nskip++; continue; }        /* whole phi row negligible: drop */
            for(int kp=0;kp<NPHI;kp++){ double f0=kp*hph, f1=(kp+1)*hph;
              /* cos bounds from libm with a 1e-12 margin (phi cell ends are the doubles f0, f1) */
              I cf0={fmax(-1,cos(f0)-1e-12),fmin(1,cos(f0)+1e-12)}, cf1={fmax(-1,cos(f1)-1e-12),fmin(1,cos(f1)+1e-12)};
              /* perpendicular distance^2 g = rho^2 + rhob^2 - 2 rho rhob cos phi; convex in (rho,rhob), so max at a vertex, phi = f1 */
              double gmax=0; double rv2[2]={r0,r1}, qv2[2]={q0,q1};
              for(int p=0;p<2;p++)for(int q=0;q<2;q++){ I g=isub(iadd(isqr(ip(rv2[p])),isqr(ip(qv2[q]))),iscale(imul(imul(ip(rv2[p]),ip(qv2[q])),ip(cf1.lo)),2.0)); if(g.hi>gmax) gmax=g.hi; }
              if(hi_(iadd(isqr(ip(mdx)),ip(gmax)))>1) continue;                      /* b within 1 of w */
              /* g >= (gap of the rho intervals)^2 + 2 rho0 q0 (1 - cos phi0) */
              double gap=fmax(0,fmax(q0-r1,r0-q1)); I gl=iadd(isqr(ip(gap)),iscale(imul(imul(ip(r0),ip(q0)),isub(ip(1.0),ip(cf0.hi))),2.0));
              double dperp=gl.lo>0? lo_(isqrt(ip(gl.lo))):0;
              double P2=0;
              for(int j=0;j<NS;j++){ double s0=0.5+j*hs, s1=0.5+(j+1)*hs; if(s0>=b1+1||s1<=b0-1) continue;
                  double rbl=crad_lo(s0-b1,s1-b0), rvl=crad_lo(s0-1,s1-1), ruh=crad_hi(s0,s1);
                  double A=Flo(rbl,rvl,ruh,qm,q1-q0); if(A<=0) continue;
                  double T=P1s[j]; if(T>0){ double rbh=crad_hi(s0-b1,s1-b0), rwh=crad_hi(s0-x1,s1-x0); double L=hi_(lens2(rbh,rwh,dperp)); if(L<T) T=L; }
                  double dl=lo_(isub(ip(A),ip(T))); if(dl>0) P2+=lo_(imul(ip(dl),ip(hs))); }
              if(P2<=0) continue;
              const int MB=8; double Dl=0; double pm=lo_(iscale(ip(P2),1.0/MB));
              for(int j=1;j<=MB;j++){ double arg=hi_(iadd(ip(c),imul(ip((double)j),ip(pm)))); Dl+=lo_(imul(ip(pm),ip(HLO(arg)))); }
              if(Dl<=0) continue;
              double vb=lo_(imul(imul(iscale(isub(isqr(ip(q1)),isqr(ip(q0))),0.5),isub(ip(b1),ip(b0))),iscale(isub(ip(f1),ip(f0)),2.0)));
              inner+=lo_(imul(ip(vb),ip(Dl)))*(1-1e-15); npairs++; } } }
        SS2+=lo_(imul(ip(vw),ip(inner)))*(1-1e-15); FLUSHFAIL(); }
      free(P1s); free(et); }
    printf("s2 NX=%d NR=%d NBX=%d NBR=%d NPHI=%d NS=%d R=%.17g  pairs %ld  skipped rows %ld\n",NX,NR,NBX,NBR,NPHI,NS,RR,npairs,nskip);
    printf("  search-2 sum SS2 >= %.10f   2 pi SS2 >= %.10f   (iv_fail=%d)\n",SS2,lo_(imul(iscale(PI,2.0),ip(SS2))),anyfail|iv_fail);
    return 0; }
