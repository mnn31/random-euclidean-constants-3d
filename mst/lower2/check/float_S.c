/* Float value of the search sum S (midpoint rule in (d,z), b by fine slices); not part of the proof */
#include <stdio.h>
#include <math.h>
static double R=0.875;
static double rad(double u){ return fabs(u)<1? sqrt(1-u*u):0; }
static double lens(double a,double b,double d){ if(a<=0||b<=0||d>=a+b) return 0; if(d<=fabs(a-b)){ double m=fmin(a,b); return M_PI*m*m; }
    double c1=(d*d+a*a-b*b)/(2*d*a), c2=(d*d+b*b-a*a)/(2*d*b), k=(-d+a+b)*(d+a-b)*(d-a+b)*(d+a+b); return a*a*acos(c1)+b*b*acos(c2)-0.5*sqrt(k>0?k:0); }
static double E(double c){ int n=4000; double h=R/n,s=0; for(int i=0;i<n;i++){ double x=(i+.5)*h; s+=(R-x)*pow(x,5)*exp(-c*x*x*x); } return s*h; }
int main(){ int N=400; double lam=5*M_PI/12, S=0;
    for(int i=0;i<N;i++) for(int j=0;j<N;j++){ double d=1+(i+.5)/N, z=0.5+0.5*(j+.5)/N; if(d>2*z) continue;
        double a=M_PI*(d*d*d*(8-3*d)-5)/12, rho=sqrt(1-z*z), b=0; int M=400; double h=(2-d)/M;
        for(int k=0;k<M;k++){ double x=d-1+(k+.5)*h; double r=fmin(rad(x),rad(d-x)); b+=(M_PI*r*r-lens(r,rad(x-z),rho))*h; }
        S+=d*d*(E(lam+a)-E(lam+a+b))*(1.0/N)*(0.5/N); }
    printf("S float = %.7f\n",S*4*M_PI*M_PI); }
