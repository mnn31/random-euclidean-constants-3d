/* Same check for the FE_UPWARD primitives of steiner/ball/rej_final.c (lower ends by negation). */
#include <stdio.h>
#include <math.h>
#include <fenv.h>
#include <stdlib.h>
static inline double add_dn(double a, double b) { return -((-a) - b); }
static inline double sub_dn(double a, double b) { return -(b - a); }
static inline double mul_dn(double a, double b) { return -((-a) * b); }
static inline double div_dn(double a, double b) { return -((-a) / b); }
#define N 2000000
static double X[N], Y[N];
int main(){ srand(7); for(int i=0;i<N;i++){ X[i]=1+rand()/(RAND_MAX+1.0); Y[i]=1+rand()/(RAND_MAX+1.0); }
  fesetround(FE_UPWARD); long nb=0, ni=0;
  for(int i=0;i<N;i++){ volatile double vx=X[i], vy=Y[i]; double x=vx, y=vy;
    double sl=add_dn(x,y), sh=x+y, dl=sub_dn(x,y), dh=x-y, pl=mul_dn(x,y), ph=x*y, ql=div_dn(x,y), qh=x/y;
    long double es=(long double)x+y, ed=(long double)x-y;
    if(!(sl<=es && es<=sh)) nb++; if(!(dl<=ed && ed<=dh)) nb++;
    if(!(fma(x,y,-pl)>=0 && fma(x,y,-ph)<=0)) nb++; if(!(fma(ql,y,-x)<=0 && fma(qh,y,-x)>=0)) nb++;
    if(pl<ph) ni++; }
  printf("  serial (FE_UPWARD): violations %ld, inexact products %ld of %d\n", nb, ni, N); return nb?1:0; }
