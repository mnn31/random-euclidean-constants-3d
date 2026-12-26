/* sim.c -- the three terms from simulated points on a torus (float, a test that uses only the points and the table; none of the formulas).
   usage: sim TABLE L tori seed     Poisson points of intensity 1 on the torus [0, L)^3 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include "tab.h"
static unsigned long long sx; static double rnd(void){ sx+=0x9E3779B97F4A7C15ULL; unsigned long long z=sx; z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL; z=(z^(z>>27))*0x94D049BB133111EBULL; z^=z>>31; return (z>>11)*(1.0/9007199254740992.0); }
static int pois(double lam){ double p=exp(-lam), u=rnd(), c=p; int n=0; while(u>c && n<200){ n++; p*=lam/n; c+=p; } return n; }
int main(int argc,char** argv){ if(argc<5) return 2; read_table(argv[1]); double L=atof(argv[2]); int tori=atoi(argv[3]); sx=strtoull(argv[4],0,10)*0x2545F4914F6CDD1DULL+1;
    double rho[KMAX+2]; for(int k=0;k<=K;k++) rho[k]=RHO20[k]/20.0; double RNG=2.0*FMAX1000/1000.0; if(rho[K]>RNG) RNG=rho[K]; RNG+=1e-9;
    int nc=(int)floor(L/RNG); if(nc<4) return 2; double cs=L/nc; long ncell=(long)nc*nc*nc;
    double s1=0,s2=0, p1=0,p2=0, g1=0,g2=0, v1=0,v2=0; long ntri=0, npos=0;
    for(int T=0;T<tori;T++){ long cap=(long)(L*L*L*1.2)+1000, n=0; double* X=malloc(sizeof(double)*3*cap); long* start=malloc(sizeof(long)*(ncell+1));
        for(long c=0;c<ncell;c++){ start[c]=n; int k=pois(cs*cs*cs); long cx=c%nc, cy=(c/nc)%nc, cz=c/((long)nc*nc);
            for(int q=0;q<k && n<cap;q++){ X[3*n]=(cx+rnd())*cs; X[3*n+1]=(cy+rnd())*cs; X[3*n+2]=(cz+rnd())*cs; n++; } }
        start[ncell]=n;
        double* fx=malloc(sizeof(double)*n); long* n1=malloc(sizeof(long)*n); long* n2=malloc(sizeof(long)*n); double* dd=malloc(sizeof(double)*2*n);
        for(long c=0;c<ncell;c++){ long cx=c%nc, cy=(c/nc)%nc, cz=c/((long)nc*nc);
            for(long a=start[c];a<start[c+1];a++){ double d[3]={1e30,1e30,1e30}; long id[3]={-1,-1,-1};
                for(int ox=-1;ox<=1;ox++) for(int oy=-1;oy<=1;oy++) for(int oz=-1;oz<=1;oz++){ long bx=(cx+ox+nc)%nc, by=(cy+oy+nc)%nc, bz=(cz+oz+nc)%nc, b=bx+nc*(by+(long)nc*bz);
                    for(long e=start[b];e<start[b+1];e++){ if(e==a) continue; double dx=fabs(X[3*a]-X[3*e]), dy=fabs(X[3*a+1]-X[3*e+1]), dz=fabs(X[3*a+2]-X[3*e+2]);
                        if(dx>L/2) dx=L-dx; if(dy>L/2) dy=L-dy; if(dz>L/2) dz=L-dz; double r=sqrt(dx*dx+dy*dy+dz*dz); if(r>RNG) continue;
                        if(r<d[2]){ d[2]=r; id[2]=e; if(d[2]<d[1]){ double t=d[1]; d[1]=d[2]; d[2]=t; long u=id[1]; id[1]=id[2]; id[2]=u; } if(d[1]<d[0]){ double t=d[0]; d[0]=d[1]; d[1]=t; long u=id[0]; id[0]=id[1]; id[1]=u; } } } }
                int s[3]; for(int q=0;q<3;q++){ s[q]=K+1; for(int k=K;k>=1;k--) if(d[q]<=rho[k]) s[q]=k; }
                fx[a]=FT1000[CIDX[s[0]][s[1]][s[2]]]/1000.0; n1[a]=id[0]; n2[a]=id[1]; dd[2*a]=d[0]; dd[2*a+1]=d[1]; } }
        double sf=0, sp=0, sg=0;
        for(long a=0;a<n;a++) sf+=fx[a];
        for(long c=0;c<ncell;c++){ long cx=c%nc, cy=(c/nc)%nc, cz=c/((long)nc*nc);
            for(long a=start[c];a<start[c+1];a++)
                for(int ox=-1;ox<=1;ox++) for(int oy=-1;oy<=1;oy++) for(int oz=-1;oz<=1;oz++){ long bx=(cx+ox+nc)%nc, by=(cy+oy+nc)%nc, bz=(cz+oz+nc)%nc, b=bx+nc*(by+(long)nc*bz);
                    for(long e=start[b];e<start[b+1];e++){ if(e<=a) continue; double dx=fabs(X[3*a]-X[3*e]), dy=fabs(X[3*a+1]-X[3*e+1]), dz=fabs(X[3*a+2]-X[3*e+2]);
                        if(dx>L/2) dx=L-dx; if(dy>L/2) dy=L-dy; if(dz>L/2) dz=L-dz; double r=sqrt(dx*dx+dy*dy+dz*dz); double v=fx[a]+fx[e]-r; if(v>0) sp+=v; } } }
        for(long a=0;a<n;a++){ long b=n1[a], c=n2[a]; if(b<0 || c<0 || a>b || a>c) continue;
            if(!((n1[b]==a && n2[b]==c) || (n1[b]==c && n2[b]==a))) continue; if(!((n1[c]==a && n2[c]==b) || (n1[c]==b && n2[c]==a))) continue;
            double ab=dd[2*a], ac=dd[2*a+1], bc= n1[b]==c? dd[2*b] : dd[2*b+1]; double g=fx[a]+fx[b]-ab, w=fx[a]+fx[c]-ac, x=fx[b]+fx[c]-bc; if(w<g) g=w; if(x<g) g=x; ntri++; if(g>0){ sg+=g; npos++; } }
        double vol=L*L*L, A=2*sf/vol, P=sp/vol, Gv=sg/vol, V=A-P+Gv; s1+=A; s2+=A*A; p1+=P; p2+=P*P; g1+=Gv; g2+=Gv*Gv; v1+=V; v2+=V*V;
        free(X); free(start); free(fx); free(n1); free(n2); free(dd); }
    double n=tori; 
    #define SE(a,b) sqrt(fmax((b)/n-((a)/n)*((a)/n),0)/(n>1? n-1:1))
    printf("%d tori of side %g: 2 sum pi f = %.6f +- %.6f, Pair = %.6f +- %.6f, G = %.6f +- %.6f, V = %.6f +- %.6f; closed triples per point %.5f, with g > 0: %.5f\n",
        tori,L,s1/n,SE(s1,s2),p1/n,SE(p1,p2),g1/n,SE(g1,g2),v1/n,SE(v1,v2),ntri/(n*L*L*L),npos/(n*L*L*L)); return 0; }
