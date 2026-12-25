/* Corner rule in 3D, program 1, part A: certified lower bound of the main term (PROOF.md sections 5 and 6).
   usage: main3 n [nb out]   (cells of side 1/n over x in [-1/2,1/2], rho in [0,1]).  One rounding mode (downward).
   With nb and out: also writes, per block of side 1/nb, the lower bounds of the three class main terms and the
   number of cells that may meet the domain (lines: bx br E1 E2 E3 count; bx = floor(x nb) + nb/2, br = floor(rho nb)).
   compile: gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o main3 main3.c -lm */
#include "geo3.h"
#include <omp.h>
int main(int argc,char**argv){ int n=atoi(argv[1]); double h=1.0/n; if(n&(n-1)){ fprintf(stderr,"n must be a power of two\n"); return 1; }
    iv_init();
    I K1=iscale(imul(isqr(IPI),iscale(IG43,4.0)),8.0); K1=idiv(K1,ip(9.0));      /* 8 pi^2 Gamma(7/3)/3, Gamma(7/3) = (4/3) Gamma(4/3) */
    int nb=argc>3?atoi(argv[2]):0; double*BS=0; long*BC=0; int q=nb?n/nb:1;
    if(nb){ if(n%nb){ fprintf(stderr,"nb must divide n\n"); return 1; } BS=calloc((size_t)nb*nb*3,sizeof(double)); BC=calloc((size_t)nb*nb,sizeof(long)); }
    double S[3]={0,0,0}; long used=0, fails=0;
    #pragma omp parallel
    { iv_init(); double s[3]={0,0,0}; long u=0,f=0;
      #pragma omp for schedule(dynamic,1) nowait
      for(int bx=0; bx<n/q; bx++) for(int k=0;k<q;k++){ int ix=bx*q+k-n/2;   /* a block column is owned by one thread */
       for(int ir=0; ir<n; ir++){
        iv_fail=0;
        I x={ix*h,(ix+1)*h}, rho={ir*h,(ir+1)*h};
        I t=isqrt(iadd(isqr(x),isqr(rho)));
        double*bs=nb? BS+((size_t)bx*nb+ir/q)*3 : 0;
        /* may the cell meet the domain? (it does not if one test fails for sure) */
        if(nb){ I t2a=iadd(isqr(x),isqr(rho)); I ga=isub(iadd(t,ip(1.0)), isqrt(iadd(isub(t2a,x),iadd(ip(1.0),imul(ISQ3,rho)))));
            int out = (t.lo>=1) || (x.hi <= -up_mul(t.hi,0.5)) || (x.lo > up_mul(up_mul(t.hi,t.hi),0.5)) || (ga.hi<=0);
            if(!out) BC[(size_t)bx*nb+ir/q]++; }
        if(ir==0) continue;
        if(!(t.hi<1)) continue;
        if(!(x.lo > -t.lo/2)) continue;                       /* x > -t/2 on the whole cell (t.lo/2 exact) */
        if(!(x.hi <= dn_mul(t.lo,t.lo)/2)) continue;          /* x <= t^2/2 on the whole cell */
        I t2=iadd(isqr(x),isqr(rho));
        I g=isub(iadd(t,ip(1.0)), isqrt(iadd(isub(t2,x),iadd(ip(1.0),imul(ISQ3,rho)))));
        if(!(g.lo>0)) continue;
        I sig=isqrt(iadd(isub(t2,iscale(x,2.0)),ip(1.0)));
        I th=ip(t.hi), tl=ip(t.lo), one=ip(1.0);
        /* E1: V1 at (t.hi, sig.hi) */
        I V1=isub(imul(IOM,iadd(icube(th),one)), ilens3(th,one,ip(sig.hi)));
        I V2=isub(imul(IOM,iadd(icube(th),one)), ilens3(th,one,one));
        I V3=isub(iscale(IOM,2.0), ilens3(one,one,th));
        double P1=ipow73(ip(V1.hi)).lo, P2=0, P3=0;
        double xs=(ix+0.5)*h, rs=(ir+0.5)*h; double del=up_mul(h,0.70710678118654757);   /* half diagonal, rounded up */
        double cx[3]={0.0,1.0,xs}, cy[3]={0.0,0.0,rs}; double Vl,Vh;
        if(t.lo-del>0){ I r[3]={tl,one,ip(t.lo-del)}; union3(cx,cy,r,&Vl,&Vh);
            if(Vl>V2.hi) P2=dn_add(ipow73(ip(V2.hi)).lo, -ipow73(ip(Vl)).hi); if(P2<0) P2=0; }
        { I rr[3]={one,one,ip(1.0-del)}; union3(cx,cy,rr,&Vl,&Vh);                    /* B(0,1), B(e1,1), B(a*,1-del) */
          if(Vl>V3.hi) P3=dn_add(ipow73(ip(V3.hi)).lo, -ipow73(ip(Vl)).hi); if(P3<0) P3=0; }
        if(iv_fail){ f++; continue; }
        double w=dn_mul(dn_mul(dn_mul(K1.lo,rho.lo),g.lo),dn_mul(h,h));
        s[0]=dn_add(s[0],dn_mul(w,P1)); s[1]=dn_add(s[1],dn_mul(w,P2)); s[2]=dn_add(s[2],dn_mul(w,P3)); u++;
        if(nb){ bs[0]=dn_add(bs[0],dn_mul(w,P1)); bs[1]=dn_add(bs[1],dn_mul(w,P2)); bs[2]=dn_add(bs[2],dn_mul(w,P3)); } } }
      #pragma omp critical
      { for(int j=0;j<3;j++) S[j]=dn_add(S[j],s[j]); used+=u; fails+=f; } }
    if(nb){ FILE*o=fopen(argv[3],"w"); fprintf(o,"# n %d nb %d NSL %d\n",n,nb,NSL);
        for(int bx=0;bx<nb;bx++) for(int br=0;br<nb;br++) if(BC[(size_t)bx*nb+br]) fprintf(o,"%d %d %.17g %.17g %.17g %ld\n",bx,br,BS[((size_t)bx*nb+br)*3],BS[((size_t)bx*nb+br)*3+1],BS[((size_t)bx*nb+br)*3+2],BC[(size_t)bx*nb+br]);
        fclose(o); }
    printf("n %d NSL %d | main >= E1 %.9f E2 %.9f E3 %.9f | total %.9f | cells %ld fails %ld\n",n,NSL,S[0],S[1],S[2],dn_add(S[0],dn_add(S[1],S[2])),used,fails);
    return 0; }
