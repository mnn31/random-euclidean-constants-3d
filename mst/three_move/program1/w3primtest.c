/* w3primtest.c: the bounds of w3prim.h against the float quadrature of w3mc.c on random centres (unit radii), and
   against themselves for other radii (monotone in the radii).  build: gcc -O2 -fopenmp -ffp-contract=off w3primtest.c -lm */
#define main w3mc_main
#include "w3mc.c"
#undef main
#include "w3prim.h"
int main(int argc,char**argv){ int M=argc>1?atoi(argv[1]):20,NS3=argc>2?atoi(argv[2]):14,NY3=argc>3?atoi(argv[3]):14;
    Rng g={777}; long n2=0,n3=0,bad=0; double w2l=0,w2u=0,w3=0,s3u=0,w3u=0,r2l=0,r2u=0,r3=0,s2=0,s3=0,s2l=0,s2u=0,s3l=0; NS=1024; const double q1[3]={1,1,1};
    for(int t=0;t<20000;t++){ double a[3],b[3],c[3]; for(int k=0;k<3;k++){ a[k]=2*unif(&g)-1; b[k]=a[k]+1.6*(2*unif(&g)-1); c[k]=a[k]+1.6*(2*unif(&g)-1); }
        double sa,sb; if(t&1){ sa=-10; sb=0; } else { sa=0; sb=unif(&g); }
        double d=hypot(a[1]-b[1],a[2]-b[2]),lo,up,v=(t&1)?jleft(a,b):jslab(a,b,0,sb); v2_bounds(a[0],1,b[0],1,d,sa,sb,M,&lo,&up);
        if(lo>v+1e-4||up<v-1e-4){ bad++; if(bad<10) printf("v2 violation: %.6f not in [%.6f, %.6f]\n",v,lo,up); }
        { double l2,u2,l3,u3; v2_bounds(a[0],1.1,b[0],1.2,d,sa,sb,M,&l2,&u2); v2_bounds(a[0],0.9,b[0],0.8,d,sa,sb,M,&l3,&u3); if(u2<v-1e-4||l3>v+1e-4||l3>u2+1e-9||lo>u2+1e-9||l3>up+1e-9){ bad++; if(bad<10) printf("v2 radii violation\n"); } }
        if(v>1e-3){ n2++; s2+=v; s2l+=lo; s2u+=up; if(v-lo>w2l)w2l=v-lo; if(up-v>w2u)w2u=up-v; if((v-lo)/v>r2l)r2l=(v-lo)/v; if((up-v)/v>r2u)r2u=(up-v)/v; }
        if(t<6000){ double cc[3][3]; for(int k=0;k<3;k++){ cc[0][k]=a[k]; cc[1][k]=b[k]; cc[2][k]=c[k]; } double tv=(t&1)?tleft(a,b,c):tslab(a,b,c,0,sb),tl=v3_lower(cc,q1,sa,sb,NS3,NY3);
            const double q9[3]={0.9,0.85,0.95}; double t9=v3_lower(cc,q9,sa,sb,NS3,NY3);
            { double bl,bu; v3_bounds(cc,q1,sa,sb,NS3,NY3,&bl,&bu); if(bl>tv+1e-4||bu<tv-1e-4){ bad++; if(bad<10) printf("v3 two-sided violation: %.6f not in [%.6f, %.6f]\n",tv,bl,bu); } if(tv>1e-3){ s3u+=bu; if(bu-tv>w3u) w3u=bu-tv; if(bu-tv>0.03&&getenv("SHOW")) printf("loose: value %.4f in [%.4f, %.4f] slab %.3f %.3f centres %.17g %.17g %.17g | %.17g %.17g %.17g | %.17g %.17g %.17g\n",tv,bl,bu,sa,sb,a[0],a[1],a[2],b[0],b[1],b[2],c[0],c[1],c[2]); } }
            if(tl>tv+1e-4||t9>tv+1e-4){ bad++; if(bad<10) printf("v3 violation: lower %.6f above %.6f\n",tl,tv); }
            if(tv>1e-3){ n3++; s3+=tv; s3l+=tl; if(tv-tl>w3)w3=tv-tl; if((tv-tl)/tv>r3)r3=(tv-tl)/tv; } } }
    printf("panels %d; slices and chords of the triple %d, %d\n",M,NS3,NY3);
    printf("two balls: %ld cases above 1e-3; violations (all tests together) %ld; largest gap below %.2e (relative %.4f), above %.2e (relative %.4f); sums: lower %.4f, value %.4f, upper %.4f\n",n2,bad,w2l,r2l,w2u,r2u,s2l,s2,s2u);
    printf("three balls: %ld cases above 1e-3; largest gap below %.2e (relative %.4f), above %.2e; sums: lower %.4f, value %.4f, upper %.4f\n",n3,w3,r3,w3u,s3l,s3,s3u);
    { double t0=omp_get_wtime(),acc=0; Rng h={5}; for(int t=0;t<50000;t++){ double lo,up; v2_bounds(unif(&h),1,unif(&h),1,1.5*unif(&h),-10,0,M,&lo,&up); acc+=lo+up; } double t1=omp_get_wtime();
      double cc[3][3]={{0,0,0},{0.3,0.5,0},{0.4,-0.3,0.6}}; for(int t=0;t<5000;t++){ cc[2][1]=-0.3+0.4*unif(&h); acc+=v3_lower(cc,q1,-10,0,NS3,NY3); } double t2=omp_get_wtime();
      printf("time per call: two balls %.2f microseconds, three balls %.2f microseconds (%g)\n",(t1-t0)/50000*1e6,(t2-t1)/5000*1e6,acc); }
    return bad!=0; }
