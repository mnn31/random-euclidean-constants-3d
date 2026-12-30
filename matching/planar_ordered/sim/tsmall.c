/* tsmall.c: tests of two small parts of program 2 (built on top of ord2.c, its main renamed).
   (1) lens_up(R1, R2, delta) against the area of the intersection of two discs with radii r1 <= R1, r2 <= R2 and
       r1 + r2 - d <= delta (area of a union by free arcs, separate code): never below.
   (2) hs_prob_lo(a, t) against the sampled share of { sum_k s_k a_k x_k >= t } in the cube [-1, 1]^5: never above.
   build: gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -Dmain=ord2_main -include ord2.c tsmall.c -o tsmall -lm
   usage: tsmall cases points seed */
#define MYPI 3.14159265358979323846
/* area of the union of n discs */
static double my_uni(int n,const double*cx,const double*cy,const double*r){
  double tot=0;
  for(int i=0;i<n;i++){ if(r[i]<=0) continue; double lo[8],hi[8]; int m=0,cov=0;
    for(int j=0;j<n&&!cov;j++){ if(j==i||r[j]<=0) continue; double dx=cx[j]-cx[i],dy=cy[j]-cy[i],d=sqrt(dx*dx+dy*dy);
      if(d>=r[i]+r[j]) continue;
      if(d<=r[j]-r[i]){ if(d==0&&r[i]==r[j]&&j>i) continue; cov=1; break; }
      if(d<=r[i]-r[j]) continue;
      double c=(d*d+r[i]*r[i]-r[j]*r[j])/(2*d*r[i]); if(c>1)c=1; if(c<-1)c=-1; double ph=acos(c),th=atan2(dy,dx);
      double l=th-ph,h=th+ph; while(l<0){ l+=2*MYPI; h+=2*MYPI; } while(l>=2*MYPI){ l-=2*MYPI; h-=2*MYPI; }
      if(h>2*MYPI){ lo[m]=l; hi[m]=2*MYPI; m++; lo[m]=0; hi[m]=h-2*MYPI; m++; } else { lo[m]=l; hi[m]=h; m++; } }
    if(cov) continue;
    for(int p=1;p<m;p++){ double l=lo[p],h=hi[p]; int q=p-1; while(q>=0&&lo[q]>l){ lo[q+1]=lo[q]; hi[q+1]=hi[q]; q--; } lo[q+1]=l; hi[q+1]=h; }
    double cur=0;
    for(int p=0;p<=m;p++){ double t1=cur,t2=(p<m)?lo[p]:2*MYPI;
      if(t2>t1) tot+=0.5*(r[i]*r[i]*(t2-t1)+r[i]*cx[i]*(sin(t2)-sin(t1))-r[i]*cy[i]*(cos(t2)-cos(t1)));
      if(p<m&&hi[p]>cur) cur=hi[p]; } }
  return tot; }
static unsigned long long TS;
static double tr(void){ TS+=0x9E3779B97F4A7C15ULL; unsigned long long z=TS; z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL; z=(z^(z>>27))*0x94D049BB133111EBULL; z^=z>>31; return ((z>>11)+0.5)*(1.0/9007199254740992.0); }
#undef main
int main(int argc,char** argv){ iv_init(); consts(); int cases=atoi(argv[1]); long n=atol(argv[2]); TS=strtoull(argv[3],0,10)*7919ULL+3;
    long used=0, bad=0, refused=0; double closest=1e9;
    for(int c=0;c<cases*50;c++){ double R1=0.05+3*tr(), R2=0.05+3*tr(), de=(R1<R2?R1:R2)*2*tr()*tr(); double L=lens_up(R1,R2,de); if(L<0){ refused++; continue; }
        for(int t=0;t<20;t++){ double r1=R1*(1-0.3*tr()*tr()), r2=R2*(1-0.3*tr()*tr()), d2=de*(1-tr()*tr()); if(t==0){ r1=R1; r2=R2; d2=de; }
            double d=r1+r2-d2, cx[2]={0,d}, cy[2]={0,0}, rr[2]={r1,r2}; double ar=MYPI*(r1*r1+r2*r2)-my_uni(2,cx,cy,rr);
            used++; if(ar>L+1e-12){ bad++; } if(t==0 && L-ar<closest) closest=L-ar; } }
    printf("lens_up: %ld pairs of discs, area above lens_up: %ld (refused sets of ends: %ld); at the ends themselves lens_up - area is at least %.2e\n",used,bad,refused,closest);
    long hb=0, hu=0; double rmin=1e9, rsum=0, tsum=0;
    for(int c=0;c<cases;c++){ double a[NV], sc=tr(); int nz=0; for(int k=0;k<NV;k++){ double u=tr(); a[k]= u<0.15? 0 : (u<0.3? 1e-7*tr() : sc*tr()*tr()+0.01*tr()); if(a[k]>0) nz++; }
        double tot=0; for(int k=0;k<NV;k++) tot+=a[k]; double t=tot*(2.2*tr()-1.1); double lo=hs_prob_lo(a,t); long in=0;
        #pragma omp parallel for reduction(+:in)
        for(long it=0;it<n;it++){ unsigned long long z=TS+0x632BE59BD9B4E019ULL*(unsigned long long)(it+1); double lin=0;
            for(int k=0;k<NV;k++){ z^=z>>12; z^=z<<25; z^=z>>27; unsigned long long y=z*0x2545F4914F6CDD1DULL; lin+=a[k]*(2*((y>>11)+0.5)*(1.0/9007199254740992.0)-1); }
            if(lin>=t) in++; }
        TS+=977*(unsigned long long)n; double sh=(double)in/n, er=sqrt(sh*(1-sh)/n)+1e-9; hu++; if(lo>sh+5*er) hb++;
        if(sh>0.01){ rsum+=lo; tsum+=sh; if(lo/sh<rmin) rmin=lo/sh; } }
    printf("hs_prob_lo: %ld half spaces, %ld points each; bound above the sampled share (by more than 5 errors): %ld; sum of bounds / sum of shares %.4f, least ratio %.4f\n",hu,n,hb,rsum/tsum,rmin);
    return 0; }
