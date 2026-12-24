/* Checks that the interval primitives of IVH enclose the exact result, inside an OpenMP parallel region and
   serially, built with the certificate flags.  Points in [1,2): sums are exact in long double; products, squares,
   quotients are checked with exact fma residuals. */
#include IVH
#include <omp.h>
#define N 2000000
static double X[N], Y[N];
static long bad(int par){ long nb=0, ninexact=0;
  #pragma omp parallel for reduction(+:nb,ninexact) if(par)
  for(int i=0;i<N;i++){ iv_init(); volatile double vx=X[i], vy=Y[i]; double x=vx, y=vy;
    I s=iadd(ip(x),ip(y)), d=isub(ip(x),ip(y)), p=imul(ip(x),ip(y)), q=idiv(ip(x),ip(y)), r=isqr(ip(x)), c=iscale(ip(x),y);
    long double es=(long double)x+y, ed=(long double)x-y;
    if(!((long double)s.lo<=es && es<=(long double)s.hi)) nb++;
    if(!((long double)d.lo<=ed && ed<=(long double)d.hi)) nb++;
    if(!(fma(x,y,-p.lo)>=0 && fma(x,y,-p.hi)<=0)) nb++;
    if(!(fma(x,y,-c.lo)>=0 && fma(x,y,-c.hi)<=0)) nb++;
    if(!(fma(x,x,-r.lo)>=0 && fma(x,x,-r.hi)<=0)) nb++;
    if(!(fma(q.lo,y,-x)<=0 && fma(q.hi,y,-x)>=0)) nb++;
    if(p.lo<p.hi) ninexact++; }
  printf("  %s: violations %ld, inexact products %ld of %d\n", par?"parallel":"serial", nb, ninexact, N); return nb; }
int main(){ srand(7); for(int i=0;i<N;i++){ X[i]=1+rand()/(RAND_MAX+1.0); Y[i]=1+rand()/(RAND_MAX+1.0); }
  long b=bad(1)+bad(0); return b?1:0; }
