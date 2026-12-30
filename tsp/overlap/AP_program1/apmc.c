/* apmc.c: float test of ap.c from the definition. Simulates the Poisson process around o = 0 and y = (d, 0, 0),
   takes the true classes of o and y in Pi + o + y (three nearest other points) and averages (f + f - d)_+.
   It shares no formula with ap.c (no volumes, no laws). It proves nothing.
   usage: apmc TABLE j NSAMPLES SEED      (d = middle of the cell j of ap.c)
   Compile: gcc -O2 -fopenmp -o apmc apmc.c -lm */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <omp.h>
#define KMAX 24
static int K; static double rho[KMAX+2]; static double ftab[KMAX+2][KMAX+2][KMAX+2];
static void read_table(const char*fn){ FILE*F=fopen(fn,"r"); char line[4096]; int den=1; if(!F){ fprintf(stderr,"table\n"); exit(1); }
    while(fgets(line,sizeof line,F)){ if(line[0]=='#') continue;
        if(line[0]=='K'){ sscanf(line,"K %d",&K); continue; }
        if(line[0]=='R'){ int off; sscanf(line,"RHO%d%n",&den,&off); char*p=line+off; for(int i=1;i<=K;i++) rho[i]=strtol(p,&p,10)/(double)den; continue; }
        int a,b,c; long v; if(sscanf(line,"%d %d %d %ld",&a,&b,&c,&v)==4) ftab[a][b][c]=v/1000.0; } fclose(F); }
static inline int shell(double r){ for(int k=1;k<=K;k++) if(r<=rho[k]) return k; return K+1; }
static inline double rnd(uint64_t*s){ *s^=*s<<13; *s^=*s>>7; *s^=*s<<17; return ((*s>>11)+0.5)*(1.0/9007199254740992.0); }
static inline void put(int*t,int s){ if(s<t[0]){ t[2]=t[1]; t[1]=t[0]; t[0]=s; } else if(s<t[1]){ t[2]=t[1]; t[1]=s; } else if(s<t[2]) t[2]=s; }
int main(int argc,char**argv){ if(argc<5) return 1; read_table(argv[1]); int j=atoi(argv[2]); long N=atol(argv[3]); uint64_t seed=strtoull(argv[4],0,10);
    double d=(j+0.5)/1000.0, R=rho[K], L=d+2*R, W=2*R, vol=L*W*W; double s1=0,s2=0,sa=0,sa2=0;
    #pragma omp parallel reduction(+:s1,s2,sa,sa2)
    { uint64_t st=seed*2654435761ull+0x9E3779B97F4A7C15ull*(omp_get_thread_num()+1); for(int i=0;i<20;i++) rnd(&st);
      #pragma omp for
      for(long n=0;n<N;n++){ int to[3]={K+1,K+1,K+1}, ty[3]={K+1,K+1,K+1}, ta[3]={K+1,K+1,K+1};
          put(to,shell(d)); put(ty,shell(d));
          double acc=-log(rnd(&st)); 
          while(acc<vol){ double x=-R+L*rnd(&st), y=-R+W*rnd(&st), z=-R+W*rnd(&st);
              double ro=sqrt(x*x+y*y+z*z), ry=sqrt((x-d)*(x-d)+y*y+z*z); int so=shell(ro); put(to,so); put(ta,so); put(ty,shell(ry));
              acc+=-log(rnd(&st)); }
          double g=ftab[to[0]][to[1]][to[2]]+ftab[ty[0]][ty[1]][ty[2]]-d; if(g<0) g=0; s1+=g; s2+=g*g;
          double a=ftab[ta[0]][ta[1]][ta[2]]; sa+=a; sa2+=a*a; } }
    double m=s1/N, se=sqrt((s2/N-m*m)/N), ma=sa/N, sea=sqrt((sa2/N-ma*ma)/N);
    printf("cell %d d %.4f samples %ld: e(d) = %.7f +- %.7f     A = %.6f +- %.6f\n",j,d,N,m,se,2*ma,2*sea); return 0; }
