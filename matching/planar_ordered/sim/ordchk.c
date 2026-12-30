/* ordchk.c -- FLOATS ONLY, no bound. Test of sections 7A and 7B of the text (plane, a = 17/20, b0 = 1/2), written from its text:
   the event {T is a cluster and the charge is above tau}, with the charge computed from the definition of 1.1
   (with the slack) or of the text section 1 (without), in samples of a Poisson process round T = {0, e_1, z};
   against the bounds (i), (ii), (iii) of Z4 and Lemma O2, computed from the regions with exact union areas.
   Also, sample by sample, the event against its form by regions (Lemma S3: no point in U u D, no point of W unserved).
   usage: ordchk sigma phi tau lam slack nsamples NG seed   (slack: 0 none, 1 section 1.1, 2 the finer rooms of 1.6)      (lam = v A, so that P(no point in U u D) = exp(-lam);
   a negative lam gives the size itself: v = -lam)
   gcc -O2 -fopenmp -o ordchk ordchk.c -lm */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
static const double A_=0.85,B0=0.5;
typedef struct{double x,y,r;} disc;
static int cmpd(const void*p,const void*q){double a=((const double*)p)[0],b=((const double*)q)[0];return a<b?-1:a>b;}
static double uni(int n,const disc*D){            /* area of the union of n <= 4 discs, from the free arcs */
  double tot=0; const double TP=2*M_PI;
  for(int i=0;i<n;i++){ if(D[i].r<=0) continue;
    double iv[16][2]; int k=0, covered=0;
    for(int j=0;j<n&&!covered;j++){ if(j==i||D[j].r<=0) continue;
      double dx=D[j].x-D[i].x, dy=D[j].y-D[i].y, dd=sqrt(dx*dx+dy*dy);
      if(dd>=D[i].r+D[j].r) continue;
      if(dd+D[i].r<=D[j].r){ if(dd+D[i].r<D[j].r||j<i||D[j].r>D[i].r){covered=1;} continue; }
      if(dd+D[j].r<=D[i].r) continue;
      double c=(dd*dd+D[i].r*D[i].r-D[j].r*D[j].r)/(2*dd*D[i].r); if(c>1)c=1; if(c<-1)c=-1;
      double hw=acos(c), mid=atan2(dy,dx), lo=mid-hw, hi=mid+hw;
      while(lo<0){lo+=TP;hi+=TP;} while(lo>=TP){lo-=TP;hi-=TP;}
      if(hi>TP){ iv[k][0]=lo; iv[k][1]=TP; k++; iv[k][0]=0; iv[k][1]=hi-TP; k++; } else { iv[k][0]=lo; iv[k][1]=hi; k++; }
    }
    if(covered) continue;
    qsort(iv,k,sizeof iv[0],cmpd);
    double cur=0, x=D[i].x, y=D[i].y, r=D[i].r, s=0;
    for(int q=0;q<=k;q++){ double lo=(q<k)?iv[q][0]:TP, hi=(q<k)?iv[q][1]:TP;
      if(lo>cur){ double al=cur, be=lo; s+=r*r*(be-al)+r*x*(sin(be)-sin(al))-r*y*(cos(be)-cos(al)); }
      if(hi>cur) cur=hi; }
    tot+=0.5*s; }
  return tot; }
/* the triple */
static double T[3][2], ru[3], Y[3], Yp[3], cu[3], su[3], Ru[3], sg, ta, sl, sl0;   /* sl: slack of xz (for y = e_1); sl0: slack used for x = 0 */
static void setup(double sigma,double phi,double tau,int slack){
  sg=sigma; ta=tau; T[0][0]=0;T[0][1]=0;T[1][0]=1;T[1][1]=0;T[2][0]=sigma*cos(phi);T[2][1]=sigma*sin(phi);
  double Yz=fmin((1+B0)*sigma/2,((1+A_)*sigma-A_)/2); ru[0]=1;ru[1]=1;ru[2]=sigma; Y[0]=0.5;Y[1]=0.5;Y[2]=Yz;
  sl=slack?sigma-0.5-Yz:0; sl0=(slack==2)?hypot(T[2][0]-1,T[2][1])-0.5-Yz:sl;   /* slack 2: the finer rooms of 1.6 */
  Yp[0]=0.5-sl0;Yp[1]=0.5-sl;Yp[2]=Yz;
  for(int u=0;u<3;u++){ cu[u]=2*(Yp[u]+tau); su[u]=fmax(sigma,cu[u]); Ru[u]=fmax(su[u],fmin(cu[u]/(1-B0),(cu[u]-A_*ru[u])/(1-A_))); } }
static inline void dist3(double x,double y,double*d){ for(int u=0;u<3;u++){double dx=x-T[u][0],dy=y-T[u][1]; d[u]=sqrt(dx*dx+dy*dy);} }
/* level rho at the place (x, y) by Lemma S3; returns 0 if the place is not in W */
static int place(double x,double y,double*rho){ double d[3]; dist3(x,y,d); double g=1e300,H=1e300,de=1e300;
  for(int u=0;u<3;u++){ if(d[u]<su[u]) return 0; g=fmin(g,d[u]-Yp[u]); H=fmin(H,d[u]-A_*ru[u]); de=fmin(de,d[u]); }
  *rho=fmax(2*(g-ta)/(1+B0),(2*(g-ta)-H)/A_); return *rho<de; }
static unsigned long long rs;
#pragma omp threadprivate(rs)
static inline double rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return ((rs>>11)+0.5)*(1.0/9007199254740992.0); }
int main(int argc,char**argv){
  double sigma=atof(argv[1]),phi=atof(argv[2]),tau=atof(argv[3]),lam=atof(argv[4]); int slack=atoi(argv[5]); long ns=atol(argv[6]); int NG=atoi(argv[7]); unsigned long long seed=atoll(argv[8]);
  if(!(sigma>1&&cos(phi)<1/(2*sigma)&&phi<=M_PI)){ fprintf(stderr,"shape outside the domain\n"); return 1; }
  setup(sigma,phi,tau,slack);
  disc P[4],Ed[3]; for(int u=0;u<3;u++){ P[u].x=T[u][0];P[u].y=T[u][1];P[u].r=su[u]; Ed[u]=P[u]; Ed[u].r=Ru[u]; }
  double A=uni(3,P), E=uni(3,Ed), v=(lam<0)?-lam:lam/A; lam=v*A;
  /* ---- the bounds: grid of NG x NG places over the box of the three larger discs */
  double x0=1e300,x1=-1e300,y0=1e300,y1=-1e300; for(int u=0;u<3;u++){x0=fmin(x0,T[u][0]-Ru[u]);x1=fmax(x1,T[u][0]+Ru[u]);y0=fmin(y0,T[u][1]-Ru[u]);y1=fmax(y1,T[u][1]+Ru[u]);}
  double hx=(x1-x0)/NG,hy=(y1-y0)/NG; long nw=0; double*wx=malloc(sizeof(double)*NG*NG),*wy=malloc(sizeof(double)*NG*NG),*wr=malloc(sizeof(double)*NG*NG);
  for(int i=0;i<NG;i++)for(int j=0;j<NG;j++){ double x=x0+(i+0.5)*hx,y=y0+(j+0.5)*hy,rho; if(place(x,y,&rho)){wx[nw]=x;wy[nw]=y;wr[nw]=rho;nw++;} }
  double Q1=0,Q2=0,Q2m=0,sumS=0,sumO=0,sumOm=0,worst=1e300; long viol=0,npair=0;
  #pragma omp parallel for schedule(dynamic,64) reduction(+:Q1,Q2,Q2m,sumS,sumO,sumOm,viol,npair) reduction(min:worst)
  for(long k=0;k<nw;k++){ disc D4[4]; for(int u=0;u<3;u++)D4[u]=P[u]; D4[3].x=wx[k];D4[3].y=wy[k];D4[3].r=wr[k];
    double S=uni(4,D4)-A;
    /* omega: S minus the places of W inside the ball with a lower level (counted on the grid) */
    long low=0; double r2=wr[k]*wr[k]; for(long m=0;m<nw;m++){ if(wr[m]<wr[k]){ double dx=wx[m]-wx[k],dy=wy[m]-wy[k]; if(dx*dx+dy*dy<r2){ low++;
        /* the claim of 2.5: a place of a lower level lies in one of the three balls of omega- */
        double dd[3]; dist3(wx[m],wy[m],dd); int in=0; for(int u=0;u<3;u++) if(dd[u]<cu[u]/2+(1+B0)*wr[k]/2+1e-12) in=1;   /* 1e-12: places of equal level up to rounding */ if(!in) viol++; } } }
    double om=S-low*hx*hy; if(om<0) om=0; npair+=low;
    /* omega-: the ball minus three discs of the radii max(sigma, c_u, c_u/2 + (1 + b0) rho/2) */
    disc M4[4]; for(int u=0;u<3;u++){ M4[u]=P[u]; M4[u].r=fmax(su[u],cu[u]/2+(1+B0)*wr[k]/2); } M4[3]=D4[3];
    double omm=uni(4,M4)-uni(3,M4);
    Q1+=exp(-v*S); Q2+=exp(-v*om); Q2m+=exp(-v*omm); sumS+=S; sumO+=om; sumOm+=omm; worst=fmin(worst,om-omm); }
  double cell=hx*hy; Q1*=cell;Q2*=cell;Q2m*=cell;
  double bi=exp(-v*E), bii=exp(-v*A)*(1-v*Q1), biii=exp(-v*A-v*Q2), biiim=exp(-v*A-v*Q2m);
  /* ---- the simulation: Poisson points of intensity v in a window that holds every point that can matter */
  double Rrel[3],wx0=1e300,wx1=-1e300,wy0=1e300,wy1=-1e300;
  for(int u=0;u<3;u++){ Rrel[u]=fmax(sigma,cu[u]/(1-B0))*1.0000001; double W2=2*Rrel[u]+1e-6; wx0=fmin(wx0,T[u][0]-W2);wx1=fmax(wx1,T[u][0]+W2);wy0=fmin(wy0,T[u][1]-W2);wy1=fmax(wy1,T[u][1]+W2); }
  double warea=(wx1-wx0)*(wy1-wy0), mean=v*warea; long hit=0,hit2=0,mism=0,cempty=0; double npts=0;
  #pragma omp parallel reduction(+:hit,hit2,mism,cempty,npts)
  { int cap=(int)(mean*4+200); double*px=malloc(sizeof(double)*cap),*py=malloc(sizeof(double)*cap);
    #pragma omp for schedule(dynamic,1000)
    for(long it=0;it<ns;it++){ { unsigned long long z=seed*0x9E3779B97F4A7C15ULL+(unsigned long long)it*0xD1B54A32D192ED03ULL+0x632BE59BD9B4E019ULL; z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL; z=(z^(z>>27))*0x94D049BB133111EBULL; z^=z>>31; rs=z?z:1; }
      int n=0; double acc=-log(rnd()); while(acc<mean&&n<cap-1){ n++; acc-=log(rnd()); }
      for(int k=0;k<n;k++){ px[k]=wx0+rnd()*(wx1-wx0); py[k]=wy0+rnd()*(wy1-wy0); } npts+=n;
      /* (1) from the definition of 1.1 */
      int cluster=1; double charge=1e300; int ce=1,bad=0;
      for(int k=0;k<n;k++){ double d[3]; dist3(px[k],py[k],d);
        for(int u=0;u<3;u++){ if(d[u]<=sigma) cluster=0; if(d[u]<su[u]) ce=0; }
        if(!(d[0]<=Rrel[0]||d[1]<=Rrel[1]||d[2]<=Rrel[2])) continue;          /* c_u(q) - Y'_u > tau for sure: (1 - b0) d_u/2 > Y'_u + tau */
        double rq=fmin(d[0],fmin(d[1],d[2]));
        for(int m=0;m<n;m++) if(m!=k){ double dx=px[m]-px[k],dy=py[m]-py[k],dd=sqrt(dx*dx+dy*dy); if(dd<rq) rq=dd; }
        double H=fmin(d[0]-A_,fmin(d[1]-A_,d[2]-A_*sigma)), Yb=fmin((1+B0)*rq/2,(A_*rq+H)/2);
        double c0=fmin(d[0]/2,d[0]-Yb), c1=fmin(d[1]/2,d[1]-Yb), c2=fmin(d[2]/2,d[2]-Yb);
        double term=fmin(c2-Y[2],fmin(sl0+c0-0.5,sl+c1-0.5)); if(term<charge) charge=term;
        /* (2) by regions: is the point in W and not served? */
        double rho; if(place(px[k],py[k],&rho)){ if(rq>=rho) bad=1; } }
      if(charge<0) charge=0;
      int ev=cluster&&charge>tau, ev2=ce&&!bad; hit+=ev; hit2+=ev2; mism+=(ev!=ev2); cempty+=ce; }
    free(px);free(py); }
  double p=(double)hit/ns, se=sqrt(p*(1-p)/ns);
  printf("{\"sigma\":%g,\"phi\":%g,\"tau\":%g,\"lam\":%g,\"v\":%.6g,\"slack\":%d,\"s\":%.5f,\"Yp0\":%.5f,\"c0\":%.5f,\"c1\":%.5f,\"A\":%.5f,\"E\":%.5f,\"W\":%.5f,\"samples\":%ld,\"points_per_sample\":%.1f,"
         "\"sim\":%.6f,\"se\":%.6f,\"sim_by_regions\":%.6f,\"mismatch\":%ld,\"sim_core_empty\":%.6f,\"exp_minus_vA\":%.6f,"
         "\"i\":%.6f,\"ii\":%.6f,\"iii\":%.6f,\"iii_minus\":%.6f,\"omega_over_S\":%.3f,\"omegaminus_over_S\":%.3f,\"least_omega_minus_omegaminus\":%.4f,\"lower_places_checked\":%ld,\"lower_places_outside_the_three_balls\":%ld}\n",
         sigma,phi,tau,lam,v,slack,sl,Yp[0],cu[0],cu[1],A,E,nw*cell,ns,npts/ns,p,se,(double)hit2/ns,mism,(double)cempty/ns,exp(-v*A),bi,bii,biii,biiim,sumO/sumS,sumOm/sumS,worst,npair,viol);
  return 0; }
