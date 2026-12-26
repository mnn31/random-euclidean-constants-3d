/* sim2.c - float simulation of the rule on a real Poisson column, real coordinates. Not part of any proof.
 * sim2 dump npoints_per_thread seed ;  also Monte Carlo of table entries: sim2 dump -mc N */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>
typedef struct{uint64_t s[2];} R;
static uint64_t nx(R*r){uint64_t a=r->s[0],b=r->s[1],o=a+b;b^=a;r->s[0]=((a<<24)|(a>>40))^b^(b<<16);r->s[1]=(b<<37)|(b>>27);return o;}
static double un(R*r){return ((nx(r)>>11)+0.5)*0x1p-53;}
static R seed(uint64_t x){R r;for(int i=0;i<2;i++){x+=0x9e3779b97f4a7c15ull;uint64_t z=x;z=(z^(z>>30))*0xbf58476d1ce4e5b9ull;z=(z^(z>>27))*0x94d049bb133111ebull;r.s[i]=z^(z>>31);}return r;}
static int hd[8],C,B,DM,NB,nms,*cm,*mk; static double xb[8],*F,w,lam,X[40],Y[40]; static float*h; static long off[256];
static long ip(long b,int e){long r=1;while(e--)r*=b;return r;}
/* place a uniform point of the union of cells: rejection from a box, nearest lattice centre */
static int place(R*r,double*x,double*y){ double L=w*(sqrt(3)*3+1.01);
  for(;;){ double u=(2*un(r)-1)*L,v=(2*un(r)-1)*L; double m0=u/(1.5*w), m1=(v/w-sqrt(3)/2*m0)/sqrt(3); int a0=floor(m0),b0=floor(m1),ba=0,bb=0; double bd=1e9;
    for(int a=a0-1;a<=a0+2;a++)for(int b=b0-1;b<=b0+2;b++){double p=1.5*w*a,q=w*sqrt(3)*(b+a*0.5),d=(u-p)*(u-p)+(v-q)*(v-q);if(d<bd){bd=d;ba=a;bb=b;}}
    for(int c=0;c<C;c++) if(cm[2*c]==ba&&cm[2*c+1]==bb){*x=u;*y=v;return c;} } }
static double fb(int ci,int cj,const int*bins,int l){ int k[8]={0}; for(int i=0;i<l;i++)k[bins[i]]++;
  static int key[60000],init=0; 
  #pragma omp critical
  if(!init){ for(int u=0;u<nms;u++){int s=0;for(int b=0;b<NB;b++)s=s*(DM+1)+mk[u*NB+b];key[s]=u;} init=1; }
  int s=0;for(int b=0;b<NB;b++)s=s*(DM+1)+k[b]; return F[((long)key[s]*C+ci)*40+cj]; }
static double (*FT)(int,int,const int*,int)=fb;
/* value of h: list of (rank,cell), sorted by rank, at time t; bin[] = bins by rank mod 64 */
static double hv(const long*rk,const int*c,int k,long t,const int*bin){ int s=0;long x=0,wd=0; for(int i=0;i<k;i++){s|=1<<(t-rk[i]);x=x*C+c[i];}
  if(k) for(long q=rk[0]+1;q<=t;q++) wd=wd*NB+bin[q&63]; return h[off[s]+wd*ip(C,k)+x]; }
int main(int ac,char**av){ FILE*f=fopen(av[1],"rb"); if(!f||fread(hd,4,8,f)!=8)return 1; C=hd[3];B=hd[4];DM=hd[5];NB=hd[6];nms=hd[7];
  if(fread(xb,8,NB,f)!=NB)return 1; cm=malloc(8*C); if(fread(cm,4,2*C,f)!=2*C)return 1; mk=malloc(4*NB*nms); F=malloc((long)nms*C*320);
  for(int u=0;u<nms;u++) if(fread(mk+u*NB,4,NB,f)!=NB||fread(F+(long)u*C*40,8,C*40,f)!=C*40)return 1;
  long ns; if(fread(&ns,8,1,f)!=1)return 1; h=malloc(ns*4); if(fread(h,4,ns,f)!=ns)return 1; fclose(f);
  double a=(double)hd[0]/hd[1]; lam=a*a; w=sqrt(a*a/(C*1.5*sqrt(3))); long o=0;
  for(int s=0;s<1<<DM;s++){ int k=__builtin_popcount(s); if(k>B)continue; off[s]=o; int mu=k?31-__builtin_clz(s):0; o+=ip(C,k)*ip(NB,mu); } if(o!=ns){puts("layout");return 1;}
  long N=atol(av[strcmp(av[2],"-mc")?2:3]);
  if(!strcmp(av[2],"-mc")){ int t[8][8]={{1,0},{1,1},{1,NB-1},{2,0,0},{2,0,NB-1},{3,0,1,NB-1},{3,1,1,1},{3,NB-1,NB-1,0}};
    int c0=0; for(int c=0;c<C;c++) if(!cm[2*c]&&!cm[2*c+1]) c0=c;
    for(int e=0;e<8;e++) for(int ii=0;ii<3;ii++){ int l=t[e][0],*b=t[e]+1,ci=ii<2?c0:0,cj=ii==0?c0:C-1; double s=0,s2=0;
      #pragma omp parallel reduction(+:s,s2)
      { R r=seed(77+1000*e+100*ii+omp_get_thread_num());
      #pragma omp for
      for(long i=0;i<N;i++){ double x[2],y[2],z=0; int cc[2]={ci,cj}; for(int g=0;g<2;g++){ double u,v; for(;;){u=2*un(&r)-1;v=(2*un(&r)-1)*sqrt(3)/2; if(fabs(v)<=sqrt(3)*(1-fabs(u)))break;}
            x[g]=w*(1.5*cm[2*cc[g]]+u); y[g]=w*(sqrt(3)*(cm[2*cc[g]+1]+.5*cm[2*cc[g]])+v);} 
          for(int g=0;g<l;g++){ double p=exp(-xb[b[g]]),q=b[g]+1<NB?exp(-xb[b[g]+1]):0; z+=-log(p-un(&r)*(p-q))/lam; }
          double d=sqrt((x[0]-x[1])*(x[0]-x[1])+(y[0]-y[1])*(y[0]-y[1])+z*z); s+=d;s2+=d*d; } }
      s/=N;s2=sqrt((s2/N-s*s)/N); double T=FT(ci,cj,b,l); printf("cells (%d,%d)-(%d,%d) bins",cm[2*ci],cm[2*ci+1],cm[2*cj],cm[2*cj+1]);for(int g=0;g<l;g++)printf(" %d",b[g]); printf(": MC %.7f +- %.7f  Fbar %.7f  (Fbar-MC)/se %.2f\n",s,s2,T,(T-s)/s2); }
    return 0; }
  int sd=atoi(av[3]); FT(0,0,(int[]){0},1); double S=0,S2=0; long nb=0,un_=0;
  #pragma omp parallel reduction(+:S,S2,nb,un_)
  { R r=seed(sd*1000+omp_get_thread_num()); long rk[8]; int c[8],bin[64]={0},k=0; double px[8],py[8],pz[8],H=0; double bs=0;
    for(long t=1;t<=N;t++){ double g=-log(un(&r))/lam; H+=g; int b=0; while(b+1<NB&&g*lam>=xb[b+1])b++; bin[t&63]=b;
      rk[k]=t; pz[k]=H; c[k]=place(&r,&px[k],&py[k]); k++;
      int late=t-rk[0]==DM; double best=1e300; int bi=-1,bj=-1; if(k<=B&&!late) best=hv(rk,c,k,t,bin);
      for(int i=0;i<(late?1:k);i++)for(int j=i+1;j<k;j++){ long q[8];int d[8],m=0,bb[16],l=0; for(int e=0;e<k;e++)if(e!=i&&e!=j){q[m]=rk[e];d[m++]=c[e];}
        for(long e=rk[i]+1;e<=rk[j];e++)bb[l++]=bin[e&63]; double v=FT(c[i],c[j],bb,l)+hv(q,d,m,t,bin); if(v<best){best=v;bi=i;bj=j;} }
      if(bi>=0){ bs+=sqrt((px[bi]-px[bj])*(px[bi]-px[bj])+(py[bi]-py[bj])*(py[bi]-py[bj])+(pz[bi]-pz[bj])*(pz[bi]-pz[bj]));
        int m=0; for(int e=0;e<k;e++)if(e!=bi&&e!=bj){rk[m]=rk[e];c[m]=c[e];px[m]=px[e];py[m]=py[e];pz[m]=pz[e];m++;} k=m; }
      if(k>B){puts("invariant");exit(1);}
      if(t%10000==0){ bs/=10000; S+=bs;S2+=bs*bs;nb++;bs=0; } } un_+=k; }
  double m=S/nb; printf("simulated cost per point %.6f +- %.6f (%ld points)\n",m,sqrt((S2/nb-m*m)/(nb-1)),nb*10000); }
