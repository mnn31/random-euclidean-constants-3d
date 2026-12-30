/* tgeom.c: prints enclosures of the volumes of geom.h at given triangles, for a comparison with numbers computed
   another way (tgeom.py).  usage: tgeom < cases.txt   each line: a b c rho r1 r2 r3   (exact decimal doubles)
   TG_W=w in the environment: the sides and rho are the intervals [value - w, value + w] */
#include "geom.h"
int main(void){ iv_init(); geom_init(); double a,b,c,rho,r1,r2,r3;
    while(scanf("%lf %lf %lf %lf %lf %lf %lf",&a,&b,&c,&rho,&r1,&r2,&r3)==7){ iv_fail=0;
        double hw=getenv("TG_W")? atof(getenv("TG_W")) : 0;      /* half width of the boxes of the sides and of rho (a test of the interval inputs) */
        I A={a-hw,-((-a)-hw)},B={b-hw,-((-b)-hw)},C={c-hw,-((-c)-hw)},RHO={rho-hw,-((-rho)-hw)},R1=ip(r1),R2=ip(r2),R3=ip(r3);
        I t=V3r(A,B,C,R1,R2,R3), u=union3(A,B,C,R1,R2,R3), m=lens_minus_balls(A,B,C,RHO,R1,R2,R3), w=union3_lens(A,B,C,RHO,R1,R2,R3);
        printf("%.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %d\n",t.lo,t.hi,u.lo,u.hi,m.lo,m.hi,w.lo,w.hi,iv_fail); }
    return 0; }
