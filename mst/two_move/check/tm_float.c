/* Float evaluation of the two-move gain (not part of the proof).
   Gain integral = int_R dq int_{S(q)} dq2 [G(c) - G(c+L)],  c = 2pi/3 + V(xq) + |P(q)| + |S(q)_{<x2}|,  L = |P2|,
   G(c) = int_0^{5/2} r^6 e^{-c r^3} dr.  Monte Carlo over (q, q2); volumes by slice quadrature.
   Prints the gain with L exact, L = cap - I0 - Iq (union bound), and L = cap - I0 - min(|P(q)|, Iq).  */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define NS 160
static double G(double c){ /* (1/3) 2.5^7 e^{-Uc} sum_k (Uc)^k / prod_{i<=k} (7/3+i), U = 2.5^3 */
    double U=15.625, x=U*c, term=1.0/(7.0/3), s=term; for(int k=1;k<2000;k++){ term*=x/(7.0/3+k); s+=term; if(term<1e-18*s && k>x) break; }
    return pow(2.5,7)/3*exp(-x)*s; }
static double lens(double a,double b,double d){ if(a<=0||b<=0) return 0; if(d>=a+b) return 0; if(d<=fabs(a-b)){ double m=fmin(a,b); return M_PI*m*m; }
    double c1=(d*d+a*a-b*b)/(2*d*a), c2=(d*d+b*b-a*a)/(2*d*b); double k=(-d+a+b)*(d+a-b)*(d-a+b)*(d+a+b); if(k<0)k=0;
    return a*a*acos(c1)+b*b*acos(c2)-0.5*sqrt(k); }
static double rad(double u){ return fabs(u)<1? sqrt(1-u*u):0; }          /* slice radius of a unit ball at offset u */
static double Vr(double x){ return M_PI*(x-x*x*x/3); }
static double volP(double xq,double rq){ double lo=xq-1,hi=0,h=(hi-lo)/NS,s=0; if(lo>=hi) return 0;
    for(int i=0;i<NS;i++){ double u=lo+(i+.5)*h, a=rad(u-xq), b=rad(u); s+=M_PI*a*a-lens(a,b,rq); } return s*h; }
static double volS(double xq,double rq,double x2){ double lo=fmax(0,xq-1),hi=x2,h=(hi-lo)/NS,s=0; if(lo>=hi) return 0;
    for(int i=0;i<NS;i++){ double u=lo+(i+.5)*h, a=rad(u-xq), b=rad(u); s+=M_PI*a*a-lens(a,b,rq); } return s*h; }
static double cap(double x2){ double h=1-x2; return h>0? M_PI*h*h*(3-h)/3:0; }
static double volI(double x2,double xq,double d){ double lo=fmax(x2,xq)-1,hi=0,h=(hi-lo)/NS,s=0; if(lo>=hi) return 0;
    for(int i=0;i<NS;i++){ double u=lo+(i+.5)*h; s+=lens(rad(u-x2),rad(u-xq),d); } return s*h; }
/* exact |P2|: slices u in [x2-1,0], lines y; chord of D2 minus union of chords of B0, Bq */
static double volP2(double xq,double rq,double x2,double y2,double z2){
    double lo=x2-1,hi=0,h=(hi-lo)/NS,s=0; if(lo>=hi) return 0; int NY=160;
    for(int i=0;i<NS;i++){ double u=lo+(i+.5)*h, a=rad(u-x2), b=rad(u), aq=rad(u-xq); double hy=2*a/NY, sa=0;
        for(int j=0;j<NY;j++){ double y=y2-a+(j+.5)*hy; double w=sqrt(fmax(0,a*a-(y-y2)*(y-y2))); double z0=z2-w,z1=z2+w;
            double bw=b*b-y*y, b0lo=1,b0hi=-1; if(bw>0){ bw=sqrt(bw); b0lo=-bw; b0hi=bw; }
            double qw=aq*aq-(y-rq)*(y-rq), qlo=1,qhi=-1; if(qw>0){ qw=sqrt(qw); qlo=-qw; qhi=qw; }
            /* length of [z0,z1] minus ([b0lo,b0hi] u [qlo,qhi]) */
            double L=z1-z0; double A0=fmax(z0,b0lo),A1=fmin(z1,b0hi), Q0=fmax(z0,qlo),Q1=fmin(z1,qhi);
            double la=A1>A0?A1-A0:0, lq=Q1>Q0?Q1-Q0:0, lb=0; double C0=fmax(A0,Q0),C1=fmin(A1,Q1); if(la>0&&lq>0&&C1>C0) lb=C1-C0;
            sa+=L-la-lq+lb; }
        s+=sa*hy; } return s*h; }
static double volP2s(double xq,double rq,double x2,double r2,double d){ /* per-slice min bound */
    double lo=x2-1,hi=0,h=(hi-lo)/NS,s=0; if(lo>=hi) return 0;
    for(int i=0;i<NS;i++){ double u=lo+(i+.5)*h, a=rad(u-x2), b=rad(u), aq=rad(u-xq);
        double v=M_PI*a*a-lens(a,b,r2)-fmin(M_PI*aq*aq-lens(aq,b,rq), lens(a,aq,d)); s+=fmax(0,v); } return s*h; }
static double urand(unsigned long long* s){ *s^=*s<<13; *s^=*s>>7; *s^=*s<<17; return (*s>>11)*(1.0/9007199254740992.0); }
int main(int argc,char**argv){ long N=atol(argv[1]); unsigned long long sd=88172645463325252ULL+atol(argv[2])*7919;
    double S[4]={0},S2[4]={0}; long acc=0;
    for(long n=0;n<N;n++){ double xq,yq,zq; do{ xq=urand(&sd); yq=2*urand(&sd)-1; zq=2*urand(&sd)-1; }while(xq*xq+yq*yq+zq*zq>1);
        double rq=sqrt(yq*yq+zq*zq); double ux,uy,uz; do{ ux=2*urand(&sd)-1; uy=2*urand(&sd)-1; uz=2*urand(&sd)-1; }while(ux*ux+uy*uy+uz*uz>1);
        /* frame: q = (xq, rq, 0); q2 = q + u */
        double x2=xq+ux,y2=rq+uy,z2=uz; double f[4]={0,0,0,0};
        if(x2>=0 && x2<1 && x2*x2+y2*y2+z2*z2>1){ acc++;
            double c=2*M_PI/3+Vr(xq)+volP(xq,rq)+volS(xq,rq,x2); double r2=sqrt(y2*y2+z2*z2), d=sqrt((y2-rq)*(y2-rq)+z2*z2);
            double cp=cap(x2), I0=volI(x2,0,r2), Iq=volI(x2,xq,d), Pq=volP(xq,rq);
            double Lx=volP2(xq,rq,x2,y2,z2), Lu=fmax(0,cp-I0-Iq), Lm=fmax(0,cp-I0-fmin(Pq,Iq)); double gc=G(c);
            f[0]=gc-G(c+Lx); f[1]=gc-G(c+Lu); f[2]=gc-G(c+Lm); f[3]=gc-G(c+volP2s(xq,rq,x2,r2,d)); }
        for(int k=0;k<4;k++){ S[k]+=f[k]; S2[k]+=f[k]*f[k]; } }
    double W=(2*M_PI/3)*(4*M_PI/3);
    const char* nm[4]={"exact |P2|","union bound","min bound","slice min"};
    for(int k=0;k<4;k++){ double m=S[k]/N, sd2=sqrt((S2[k]/N-m*m)/N); printf("%-12s gain = %.6f +- %.6f\n",nm[k],W*m,W*sd2); }
    printf("accepted %ld of %ld\n",acc,N); return 0; }
