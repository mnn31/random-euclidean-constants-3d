/* Rigorous LOWER bound on the gain of the two-move search over the one-move search (3D MST upper bound).
   See mst/NOTE.md, section 4b.  Threshold rescaled to 1, intensity t = r^3, v = origin.
     H = {|p|<=1, p1<0},  R = {|p|<=1, p1>=0},  q = leftmost point of R \ {v},  P(q) = B(q,1) n {p1<0} \ H,
     S(q) = B(q,1) n {p1>=0} \ B(0,1),  q2 = leftmost point of S(q),  P2 = B(q2,1) n {p1<0} \ (B(0,1) u B(q,1)).
   gain = int_0^{5/2} dr e^{-t 2pi/3} t int_R dq e^{-t V(x_q) - t|P(q)|}
                                     t int_{S(q)} dq2 e^{-t|S(q)_{<x2}|} (1 - e^{-t|P2|}),
   and beta_3 <= (certified one-move bound) - gain.
   Every factor is >= 0, so dropping cells or using lower bounds of each factor gives a lower bound.
   Volumes are cell sums over slices p1 = s of 2D disk areas; the disk-intersection area lens2(a,b,d) is increasing
   in a and b and decreasing in d, so it is evaluated at the extreme corner of each slice/cell.
   Usage: two_move_rel NQ NUX NUR NPSI NSL
   Version with q2 = q + u in coordinates relative to q (u = (ux, urho, psi)); see mst/NOTE.md.  */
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
/* enclosure of the area of D(0,a) n D(d,b) at exact doubles a, b, d >= 0 */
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
    /* clamp to the trivial range [0, pi m^2] */
    I full=imul(IPI,isqr(ip(m)));
    if(r.lo<0) r.lo=0; if(r.hi>full.hi) r.hi=full.hi;
    return r;
}
/* chord radius sqrt(1-u^2) bounds for u in [u0,u1] (any signs): max and min, outward */
static double crad_hi(double u0,double u1){ double m = (u0<=0 && u1>=0)? 0 : fmin(fabs(u0),fabs(u1));
    I v=isub(ip(1.0),isqr(ip(m))); if(v.hi<=0) return 0; return hi_(isqrt(ip(v.hi))); }
static double crad_lo(double u0,double u1){ double m=fmax(fabs(u0),fabs(u1));
    I v=isub(ip(1.0),isqr(ip(m))); if(v.lo<=0) return 0; return lo_(isqrt(ip(v.lo))); }


int main(int argc,char**argv){
    if(argc<6){ fprintf(stderr,"usage: NQ NUX NUR NPSI NSL\n"); return 1; }
    int NQ=atoi(argv[1]), NUX=atoi(argv[2]), NUR=atoi(argv[3]), NPSI=atoi(argv[4]), NSL=atoi(argv[5]);
    iv_init();
    #pragma omp parallel
    { iv_init(); }
    /* ---- G(c) = int_0^{5/2} r^6 e^{-c r^3} dr, lower/upper on a c-grid ---- */
    const int NG=6000, NRG=20000; const double CG0=2.0, DG=0.002;
    double *Glo=malloc(sizeof(double)*(NG+1)), *Ghi=malloc(sizeof(double)*(NG+1));
    #pragma omp parallel for schedule(dynamic)
    for(int g=0; g<=NG; g++){ double c=CG0+g*DG; double lo=0, hi=0;
        for(int j=0;j<NRG;j++){ double r0=2.5*j/NRG, r1=2.5*(j+1)/NRG, dr=r1-r0;
            I R0=ip(r0), R1=ip(r1); I R03=imul(isqr(R0),R0), R13=imul(isqr(R1),R1);
            I eA=iexpneg(imul(ip(c),R13)), eB=iexpneg(imul(ip(c),R03));
            lo += lo_(imul(imul(isqr(R03),eA),ip(dr)));
            hi = up_add(hi, hi_(imul(imul(isqr(R13),eB),ip(dr)))); }
        Glo[g]=lo; Ghi[g]=hi; FLUSHFAIL(); }
    const double hq=1.0/NQ, hux=2.0/NUX, hur=1.0/NUR, hpsi=M_PI/NPSI;
    const int NT=512; const double ht=2.0/NT;      /* table grid for x2 and rho2 in [0,2] */
    /* I0 upper at (x2 >= x2g, rho2 >= rho2g):  |B(q2,1) n B(0,1) n {p1<0}| */
    double *I0t=malloc(sizeof(double)*(NT+1)*(NT+1));
    #pragma omp parallel for schedule(dynamic)
    for(int k=0;k<=NT;k++){ double x2=k*ht;
        for(int l=0;l<=NT;l++){ double r2=l*ht; I s=ip(0.0);
            for(int j=0;j<NSL;j++){ double s1=-1.0+(double)(j+1)/NSL;
                double a=crad_hi(s1-x2,s1-x2), b=crad_hi(s1,s1);
                s=iadd(s, iscale(lens2(a,b,r2),1.0/NSL)); }
            I0t[k*(NT+1)+l]=hi_(s); }
        FLUSHFAIL(); }
    /* Iq upper at (x2 >= x2g, xq >= xqlo(i), d >= urho_lo(m)):  |B(q2,1) n B(q,1) n {p1<0}| */
    double *Iqt=malloc(sizeof(double)*(NT+1)*NQ*NUR);
    #pragma omp parallel for schedule(dynamic)
    for(int k=0;k<=NT;k++){ double x2=k*ht;
        for(int i=0;i<NQ;i++){ double xq=i*hq;
            for(int m=0;m<NUR;m++){ double d=m*hur; I s=ip(0.0);
                for(int j=0;j<NSL;j++){ double s1=-1.0+(double)(j+1)/NSL;
                    double a=crad_hi(s1-x2,s1-x2), b=crad_hi(s1-xq,s1-xq);
                    s=iadd(s, iscale(lens2(a,b,d),1.0/NSL)); }
                Iqt[((size_t)k*NQ+i)*NUR+m]=hi_(s); } }
        FLUSHFAIL(); }
    double total=0; long npairs=0, outrange=0;
    #pragma omp parallel for schedule(dynamic) reduction(+:npairs,outrange)
    for(int ij=0; ij<NQ*NQ; ij++){
        int i=ij/NQ, jq=ij%NQ; double xlo=i*hq, xhi=(i+1)*hq, plo=jq*hq, phi_=(jq+1)*hq;
        I in=iadd(isqr(ip(xhi)),isqr(ip(phi_))); if(in.hi>1) continue;            /* q-cell inside R */
        double Vhi=hi_(imul(IPI, isub(ip(xhi), iscale(imul(isqr(ip(xhi)),ip(xhi)),1.0/3.0))));
        I u=isub(ip(1.0),ip(xlo)); double capq=hi_(iscale(imul(IPI,imul(isqr(u),iadd(ip(2.0),ip(xlo)))),1.0/3.0));
        I s=ip(0.0);
        for(int j=0;j<NSL;j++){ double s0=-1.0+(double)j/NSL;
            double a=crad_lo(s0-xhi,s0-xhi), b=crad_lo(s0,s0);
            s=iadd(s, iscale(lens2(a,b,phi_),1.0/NSL)); }
        double Phi=up_add(capq,-lo_(s)); if(Phi<0) Phi=0;
        /* US[k] >= |B(q,1) n {0 <= p1 < k ht} \ B(0,1)|, k = 0..NT, for all q in the cell */
        double *US=malloc(sizeof(double)*(NT+1)); double acc=0; US[0]=0; int ms=4;
        for(int k=0;k<NT;k++){
            for(int j=0;j<ms;j++){ double s0=k*ht+j*ht/ms, s1=k*ht+(j+1)*ht/ms;
                double dlo = (s1<xlo)? xlo-s1 : (s0>xhi? s0-xhi : 0);
                double dhi = fmax(fabs(s0-xhi),fabs(s1-xlo));
                double amax=crad_hi(dlo,dlo), amin=crad_lo(dhi,dhi), bmin=crad_lo(s1,s1);
                I area=isub(imul(IPI,isqr(ip(amax))), ip(lo_(lens2(amin,bmin,phi_))));
                double ar=hi_(area); if(ar<0) ar=0;
                acc=up_add(acc, up_mul(ar, ht/ms)); }
            US[k+1]=acc; }
        double volq=lo_(imul(IPI, iscale(isub(isqr(ip(phi_)),isqr(ip(plo))), hq)));
        double part=0;
        for(int a=0;a<NUX;a++){ double uxlo=-1.0+a*hux, uxhi=-1.0+(a+1)*hux;
            double x2lo=xlo+uxlo, x2hi=up_add(xhi,uxhi);
            if(x2lo<0 || x2lo>=1) continue;                                          /* need x2 >= 0; cap = 0 beyond 1 */
            double uxm=fmax(fabs(uxlo),fabs(uxhi));
            for(int m=0;m<NUR;m++){ double urlo=m*hur, urhi=(m+1)*hur;
                I un=iadd(isqr(ip(uxm)),isqr(ip(urhi))); if(un.hi>1) continue;       /* |u| <= 1 on the cell */
                for(int p=0;p<NPSI;p++){
                    I F={ p*hpsi*(1-1e-15), (p+1)*hpsi*(1+1e-15) }; if(p==0) F.lo=0;
                    I cosF=ihull(ip(cos(F.lo)),ip(cos(F.hi))); cosF.lo-=1e-15; cosF.hi+=1e-15; if(cosF.lo<-1) cosF.lo=-1; if(cosF.hi>1) cosF.hi=1;
                    I RQ={plo,phi_}, UR={urlo,urhi};
                    I r2sq=iadd(iadd(isqr(RQ),isqr(UR)), iscale(imul(imul(RQ,UR),cosF),2.0));
                    if(r2sq.lo<0) r2sq.lo=0;
                    I n2=iadd(isqr(ip(x2lo)), ip(r2sq.lo)); if(!(n2.lo>1)) continue;     /* |q2| > 1 on the cell */
                    double r2lo=lo_(isqrt(ip(r2sq.lo)));
                    int kx=(int)floor(x2lo/ht); while(kx>0 && kx*ht>x2lo) kx--;        /* table points <= true values */
                    int kr=(int)floor(r2lo/ht); while(kr>0 && kr*ht>r2lo) kr--; if(kr>NT) kr=NT;
                    int ku=(int)ceil(x2hi/ht); while(ku*ht<x2hi) ku++; if(ku>NT){ outrange++; continue; }
                    double i0=I0t[kx*(NT+1)+kr], iq=Iqt[((size_t)kx*NQ+i)*NUR+m];
                    double capLo = (x2hi>=1)? 0 : lo_(iscale(imul(IPI,imul(isqr(isub(ip(1.0),ip(x2hi))),iadd(ip(2.0),ip(x2hi)))),1.0/3.0));
                    double L=capLo-up_add(i0,iq); if(L<=0) continue;
                    double A=up_add(up_add(Vhi,Phi),US[ku]);
                    I cu=iadd(iscale(IPI,2.0/3.0), ip(A)); double c=cu.hi, cl=dn_add(c,L);
                    int g1=(int)ceil((c-CG0)/DG); while(CG0+g1*DG<c) g1++;
                    int g2=(int)floor((cl-CG0)/DG); while(g2>0 && CG0+g2*DG>cl) g2--;
                    if(g1<0 || g1>NG){ outrange++; continue; }
                    if(g2>NG) g2=NG; if(g2<=g1) continue;
                    double D=Glo[g1]-Ghi[g2]; if(D<=0) continue;
                    /* u-cell volume, psi in [0,pi] doubled by symmetry: (urhi^2-urlo^2) * hpsi * hux */
                    double vol2=lo_(imul(iscale(isub(isqr(ip(urhi)),isqr(ip(urlo))), hux), ip(hpsi*(1-1e-15))));
                    part += D*volq*vol2; npairs++;
                } } }
        free(US);
        FLUSHFAIL();
        #pragma omp critical
        total += part;
    }
    printf("two-move gain (relative coordinates): NQ=%d NUX=%d NUR=%d NPSI=%d NSL=%d, pairs %ld, out of range %ld\n",NQ,NUX,NUR,NPSI,NSL,npairs,outrange);
    printf("  CERTIFIED gain >= %.10f   (iv_fail=%d)\n", total, anyfail);
    printf("  beta_MST(3) <= 0.6721159872 - gain <= %.10f\n", up_add(0.6721159872,-total));
    return 0;
}
