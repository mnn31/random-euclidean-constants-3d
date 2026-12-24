/* Independent certificate for tsp3/NOTE.md section 1d (period-5 blocks), written from the NOTE text only.
   Same method as tsp3_cert.c (CHECK_1c), generalised to blocks of NG+1 points (NG = 4 or 5 gaps):
   beta_TSP(3) <= E[block cost]/NG, block p0..p_NG, interior visited in an order ord(tau) depending only on
   tau = (cells of p0..p_NG in an m x m grid, bins of the rescaled gaps).  ord(tau) = argmin of the certified sums.
   F(offset; bins) = E[sqrt(s^2 + t^2 + (U/lam)^2) 1{bins}] bounded on sets B = (lateral piece) x (union of gap-piece
   boxes with nearby U range) by E[sqrt W | B] <= sqrt(mu) - Var(W|B) / (2 sqrt(mu) (sqrt(Wmax) + sqrt(mu))^2);
   moments are additive over the boxes of a union, so grouping is exact.
   Dihedral reduction: the tables are made exactly D4-invariant (F(dx,dy) := max(F(dx,dy),F(dy,dx))), so the sum over
   c0 in an orbit equals the orbit size times the sum with c0 = representative.
   usage: tsp5_cert NG A_NUM A_DEN M NS NU NL BW "edges" */
#include "iv.h"
#include <string.h>
#define MAXB 6
#define MAXM 6
static I iexpm(double y){ int k=0; double z=y; while(z>1.0/1024){ z*=0.5; k++; }
    I Z=ip(z), s=ip(1.0), term=ip(1.0);
    for(int n=1;n<=8;n++){ term=idiv(imul(term,Z),ip((double)n)); s=(n&1)?isub(s,term):iadd(s,term); }
    I rem=idiv(imul(term,Z),ip(9.0)); s.lo=s.lo-rem.hi; s.hi=up_add(s.hi,rem.hi);
    for(int j=0;j<k;j++) s=isqr(s); if(s.lo<0) s.lo=0; return s; }
static I iexpI(I v){ I a=iexpm(v.hi), b=iexpm(v.lo); I r={a.lo,b.hi}; return r; }
static I ipow(I x,int k){ I r=ip(1.0); for(int i=0;i<k;i++) r=imul(r,x); return r; }
static int NG, M, NS, NU, NL, NB; static double BW; static I A, LAM, H, EDGE[MAXB+1];
typedef struct { I P,E1,E2; double amax; } Lat;
static Lat LP[MAXM][128];
static I tri_mom(double s0,double s1,double d,int k){
    I al,be; if(s1<=d){ al=ip(1.0-d); be=ip(1.0); } else { al=ip(1.0+d); be=ip(-1.0); }
    I S0=ip(s0),S1=ip(s1);
    I t1=idiv(isub(ipow(S1,k+1),ipow(S0,k+1)),ip(k+1.0)), t2=idiv(isub(ipow(S1,k+2),ipow(S0,k+2)),ip(k+2.0));
    return iadd(imul(al,t1),imul(be,t2)); }
static void build_lat(void){ I H2=isqr(H), H4=isqr(H2);
    for(int d=0;d<M;d++) for(int j=0;j<NS;j++){ double s0=d-1+2.0*j/NS, s1=d-1+2.0*(j+1)/NS;
        Lat L; L.P=tri_mom(s0,s1,d,0); L.E1=imul(H2,tri_mom(s0,s1,d,2)); L.E2=imul(H4,tri_mom(s0,s1,d,4));
        L.amax=up_mul(H2.hi,fmax(s0*s0,s1*s1)); LP[d][j]=L; } }
typedef struct { I mom[5]; double vlo,vhi; } Gp;
static Gp GP[MAXB][160]; static int NGP[MAXB];
static I pk(I v,int k){ switch(k){ case 0: return ip(1.0); case 1: return iadd(v,ip(1.0));
    case 2: return iadd(imul(v,iadd(v,ip(2.0))),ip(2.0));
    case 3: return iadd(imul(v,iadd(imul(v,iadd(v,ip(3.0))),ip(6.0))),ip(6.0));
    default: return iadd(imul(v,iadd(imul(v,iadd(imul(v,iadd(v,ip(4.0))),ip(12.0))),ip(24.0))),ip(24.0)); } }
static void build_gaps(void){
    for(int b=0;b<NB;b++){ I lo=EDGE[b]; int last=(b==NB-1); int np= last? NL:NU; int n= last? NL+1:NU; I hi= last? iadd(lo,ip(6.0)) : EDGE[b+1];
        I pts[160]; for(int j=0;j<=np;j++) pts[j]=iadd(lo,idiv(imul(isub(hi,lo),ip((double)j)),ip((double)np)));
        if(!last) pts[NU]=EDGE[b+1];
        for(int j=0;j<n;j++){ Gp g; I v0=pts[j]; int inf=(last && j==NL); I e0=iexpI(v0);
            for(int k=0;k<5;k++){ I a=imul(e0,pk(v0,k)); if(!inf){ I v1=pts[j+1]; a=isub(a,imul(iexpI(v1),pk(v1,k))); } if(a.lo<0) a.lo=0; g.mom[k]=a; }
            g.vlo=v0.lo; g.vhi= inf? INFINITY : pts[j+1].hi; GP[b][j]=g; }
        NGP[b]=n; } }
/* grouped u-sets: moments of U^0..U^4 summed over gap-piece boxes, U range */
#define NBK 4096
typedef struct { I R[5]; double umax; int used; } Grp;
static double F_hi(int dx,int dy,const int* bs,int k,Grp* grp){
    int idx[4]={0,0,0,0}; I L2=isqr(LAM), L4=isqr(L2);
    for(int g=0;g<2*NBK;g++){ grp[g].used=0; for(int p=0;p<5;p++) grp[g].R[p]=ip(0.0); grp[g].umax=0; }
    static const double C[5][5]={{1},{1,1},{1,2,1},{1,3,3,1},{1,4,6,4,1}};
    while(1){ I R[5]; for(int p=0;p<5;p++) R[p]=GP[bs[0]][idx[0]].mom[p]; double vs=GP[bs[0]][idx[0]].vhi, vl=GP[bs[0]][idx[0]].vlo;
        for(int g=1;g<k;g++){ const Gp* Y=&GP[bs[g]][idx[g]]; I Q[5];
            for(int p=0;p<5;p++){ I s=ip(0.0); for(int i=0;i<=p;i++) s=iadd(s,iscale(imul(R[i],Y->mom[p-i]),C[p][i])); Q[p]=s; }
            memcpy(R,Q,sizeof Q); vs=up_add(vs,Y->vhi); vl=dn_add(vl,Y->vlo); }
        int inf=isinf(vs); long b=(long)floor(vl/BW); if(b>=NBK) b=NBK-1; if(inf) b+=NBK;
        Grp* G=&grp[b]; G->used=1; for(int p=0;p<5;p++) G->R[p]=iadd(G->R[p],R[p]); if(vs>G->umax) G->umax=vs;
        int g=k-1; while(g>=0 && ++idx[g]==NGP[bs[g]]){ idx[g]=0; g--; } if(g<0) break; }
    double tot=0;
    for(int gi=0;gi<2*NBK;gi++){ Grp* G=&grp[gi]; if(!G->used) continue;
        I Pu=G->R[0], E1u=idiv(G->R[2],L2), E2u=idiv(G->R[4],L4);
        double cmax= isinf(G->umax)? INFINITY : up_div(up_mul(G->umax,G->umax),dn_mul(LAM.lo,LAM.lo));
        if(Pu.hi<=0) continue;
        for(int i=0;i<NS;i++) for(int j=0;j<NS;j++){ const Lat *X=&LP[dx][i], *Yl=&LP[dy][j];
            I Pl=imul(X->P,Yl->P), E1l=iadd(imul(X->E1,Yl->P),imul(X->P,Yl->E1));
            I E2l=iadd(iadd(imul(X->E2,Yl->P),iscale(imul(X->E1,Yl->E1),2.0)),imul(X->P,Yl->E2));
            I P=imul(Pl,Pu); if(P.hi<=0) continue;
            I m1=iadd(imul(E1l,Pu),imul(Pl,E1u)), m2=iadd(iadd(imul(E2l,Pu),iscale(imul(E1l,E1u),2.0)),imul(Pl,E2u));
            double val;
            if(P.lo<=0) val=isqrt(imul(P,m1)).hi;
            else { I mu=idiv(m1,P); I V=isub(idiv(m2,P),isqr(mu)); double Vlo=V.lo>0?V.lo:0;
                double wmax=up_add(up_add(X->amax,Yl->amax),cmax); double smu=isqrt(mu).hi, corr=0;
                if(Vlo>0 && !isinf(wmax) && mu.lo>0){ double sw=isqrt(ip(wmax)).hi; double den=up_mul(up_mul(2.0,smu),up_mul(up_add(sw,smu),up_add(sw,smu))); corr=dn_div(Vlo,den); }
                val=up_mul(P.hi,up_add(smu,-corr)); }
            tot=up_add(tot,val); } }
    return tot; }
static double (*FT)[MAXM][MAXM];   /* [string index over k=1..4][dx][dy] */
static int SOFF[5];                 /* offset of strings of length k */
static double PH[MAXB];
int main(int argc,char**argv){
    if(argc<10){ fprintf(stderr,"usage\n"); return 1; } iv_init();
    NG=atoi(argv[1]); A=idiv(ip(atof(argv[2])),ip(atof(argv[3]))); M=atoi(argv[4]); NS=atoi(argv[5]); NU=atoi(argv[6]); NL=atoi(argv[7]); BW=atof(argv[8]);
    LAM=isqr(A); H=idiv(A,ip((double)M));
    EDGE[0]=ip(0.0); NB=1; { char buf[256]; strcpy(buf,argv[9]); for(char* t=strtok(buf,","); t; t=strtok(NULL,",")){ double n,d=1; if(sscanf(t,"%lf/%lf",&n,&d)<2) d=1; EDGE[NB++]=idiv(ip(n),ip(d)); } }
    build_lat(); build_gaps();
    for(int b=0;b<NB;b++){ I p= b<NB-1? isub(iexpI(EDGE[b]),iexpI(EDGE[b+1])) : iexpI(EDGE[b]); PH[b]=p.hi; }
    int KM=NG-1; int nstr=0; for(int k=1;k<=KM;k++){ SOFF[k]=nstr; int c=1; for(int g=0;g<k;g++) c*=NB; nstr+=c; }
    FT=malloc(sizeof(double)*MAXM*MAXM*nstr);
    #pragma omp parallel
    { iv_init(); Grp* grp=malloc(sizeof(Grp)*2*NBK);
      #pragma omp for schedule(dynamic)
      for(int s=0;s<nstr;s++){ int k=1; while(k<KM && s>=SOFF[k+1]) k++; int r=s-SOFF[k], bs[4]; for(int g=k-1;g>=0;g--){ bs[g]=r%NB; r/=NB; }
          for(int dx=0;dx<M;dx++) for(int dy=0;dy<M;dy++) FT[s][dx][dy]=F_hi(dx,dy,bs,k,grp);
          for(int dx=0;dx<M;dx++) for(int dy=0;dy<dx;dy++){ double v=fmax(FT[s][dx][dy],FT[s][dy][dx]); FT[s][dx][dy]=v; FT[s][dy][dx]=v; } }
      free(grp); }
    /* D4 orbits of cells */
    int NC=M*M, rep[64], osz[64], nrep=0;
    { int seen[64]={0}; for(int c=0;c<NC;c++){ if(seen[c]) continue; int x=c/M,y=c%M, cnt=0; int im[8][2]={{x,y},{y,x},{M-1-x,y},{y,M-1-x},{x,M-1-y},{M-1-y,x},{M-1-x,M-1-y},{M-1-y,M-1-x}};
        for(int g=0;g<8;g++){ int cc=im[g][0]*M+im[g][1]; if(!seen[cc]){ seen[cc]=1; cnt++; } } rep[nrep]=c; osz[nrep]=cnt; nrep++; } }
    /* pairs (i,j), 0<=i<j<=NG, not (0,NG) */
    int PIx[32],PJx[32],np=0, pidx[8][8]; for(int i=0;i<=NG;i++) for(int j=i+1;j<=NG;j++){ if(i==0&&j==NG) continue; pidx[i][j]=pidx[j][i]=np; PIx[np]=i; PJx[np]=j; np++; }
    int NI=NG-1; /* interior points 1..NI */
    /* middle permutations: for ordered (a,d), the orders of the remaining interior points */
    int nmid=1; for(int i=2;i<=NI-2;i++) nmid*=i;   /* (NI-2)! */
    if(getenv("MC")){ /* float Monte Carlo of the SAME rule; argmin by brute force over all (NG-1)! orders (independent of the
                         middle-path shortcut used in the certified sum); not part of the proof */
        fesetround(FE_TONEAREST); long N=atol(getenv("MC")); double a=(A.lo+A.hi)/2, h=a/M, lam=a*a, e[MAXB+1];
        for(int b=0;b<NB;b++) e[b]=(EDGE[b].lo+EDGE[b].hi)/2; e[NB]=INFINITY;
        unsigned long long sd=0x9E3779B97F4A7C15ULL^(unsigned long long)atol(getenv("SEED")?getenv("SEED"):"1");
        #define UR() (sd^=sd<<13, sd^=sd>>7, sd^=sd<<17, (sd>>11)*(1.0/9007199254740992.0))
        int perm[24][4], nperm=0, NI=NG-1; { int p[4]={1,2,3,4}; /* enumerate permutations of 1..NI */
            int c[4]={0,0,0,0}; for(int i=0;i<NI;i++) p[i]=i+1; memcpy(perm[nperm++],p,sizeof p); int i=0;
            while(i<NI){ if(c[i]<i){ int j=(i%2==0)?0:c[i]; int t=p[j]; p[j]=p[i]; p[i]=t; memcpy(perm[nperm++],p,sizeof p); c[i]++; i=0; } else { c[i]=0; i++; } } }
        double S=0,S2=0;
        for(long n=0;n<N;n++){ double x[8],y[8],z[8]; int cx[8],cy[8],b[8]; z[0]=0;
            for(int i=0;i<=NG;i++){ cx[i]=(int)(UR()*M); cy[i]=(int)(UR()*M); x[i]=(cx[i]+UR())*h; y[i]=(cy[i]+UR())*h; }
            for(int i=1;i<=NG;i++){ double u=-log(1-UR()); int bb=0; while(bb<NB-1 && u>=e[bb+1]) bb++; b[i]=bb; z[i]=z[i-1]+u/lam; }
            double best=1e300; int bo=0;
            for(int o=0;o<nperm;o++){ int p[8]; p[0]=0; for(int i=0;i<NI;i++) p[i+1]=perm[o][i]; p[NG]=NG; double c=0;
                for(int t=0;t<NG;t++){ int i=p[t]<p[t+1]?p[t]:p[t+1], j=p[t]<p[t+1]?p[t+1]:p[t]; int k=j-i, s2=0; for(int g=i+1;g<=j;g++) s2=s2*NB+b[g]; s2+=SOFF[k];
                    double w=1; for(int g=1;g<=NG;g++) if(g<=i||g>j) w*=PH[b[g]]; c+=FT[s2][abs(cx[i]-cx[j])][abs(cy[i]-cy[j])]*w; }
                if(c<best){ best=c; bo=o; } }
            int p[8]; p[0]=0; for(int i=0;i<NI;i++) p[i+1]=perm[bo][i]; p[NG]=NG; double L=0;
            for(int t=0;t<NG;t++){ int i=p[t],j=p[t+1]; L+=sqrt((x[i]-x[j])*(x[i]-x[j])+(y[i]-y[j])*(y[i]-y[j])+(z[i]-z[j])*(z[i]-z[j])); }
            S+=L; S2+=L*L; }
        double mu=S/N, se=sqrt((S2/N-mu*mu)/N); printf("MC of the same rule (%d orders): beta-estimate %.6f +- %.6f (%ld blocks)\n",nperm,mu/NG,se/NG,N); return 0; }
    int NT=1; for(int g=0;g<NG;g++) NT*=NB; long ncell=1; for(int i=0;i<NI;i++) ncell*=NC;
    double total=0, plain=0;
    #pragma omp parallel
    { fesetround(FE_UPWARD); double tl=0, pl=0; double (*G)[MAXM][MAXM]=malloc(sizeof(double)*32*MAXM*MAXM);
      #pragma omp for schedule(dynamic)
      for(int bt=0;bt<NT;bt++){ int b[8]; { int r=bt; for(int g=NG;g>=1;g--){ b[g]=r%NB; r/=NB; } }
          for(int q=0;q<np;q++){ int i=PIx[q], j=PJx[q], k=j-i, s=0; for(int g=i+1;g<=j;g++) s=s*NB+b[g]; s+=SOFF[k];
              double w=1; for(int g=1;g<=NG;g++) if(g<=i||g>j) w=w*PH[b[g]];
              for(int dx=0;dx<M;dx++) for(int dy=0;dy<M;dy++) G[q][dx][dy]=FT[s][dx][dy]*w; }
          double sb=0, sp=0; int cx[8],cy[8];
          for(long ci=0;ci<ncell;ci++){ long r=ci; for(int i=NI;i>=1;i--){ int c=r%NC; r/=NC; cx[i]=c/M; cy[i]=c%M; }
              #define GG(i,j) G[pidx[i][j]][abs(cx[i]-cx[j])][abs(cy[i]-cy[j])]
              double Mad[8][8];
              for(int a=1;a<=NI;a++) for(int d=1;d<=NI;d++){ if(a==d) continue;
                  int rest[6],nr=0; for(int e=1;e<=NI;e++) if(e!=a&&e!=d) rest[nr++]=e;
                  double best=INFINITY;
                  if(nr==0) best=GG(a,d);
                  else if(nr==1) best=GG(a,rest[0])+GG(rest[0],d);
                  else if(nr==2){ double t1=GG(a,rest[0])+GG(rest[0],rest[1])+GG(rest[1],d), t2=GG(a,rest[1])+GG(rest[1],rest[0])+GG(rest[0],d); best=fmin(t1,t2); }
                  Mad[a][d]=best; }
              double plmid=0; for(int i=1;i<NI;i++) plmid+=GG(i,i+1);
              for(int ri=0;ri<nrep;ri++){ cx[0]=rep[ri]/M; cy[0]=rep[ri]%M; double Ad[8];
                  for(int d=1;d<=NI;d++){ double v=INFINITY; for(int a=1;a<=NI;a++){ if(a==d) continue; double t=GG(0,a)+Mad[a][d]; if(t<v) v=t; } Ad[d]=v; }
                  double s5=0, p5=0;
                  for(int c5=0;c5<NC;c5++){ cx[NG]=c5/M; cy[NG]=c5%M; double v=INFINITY;
                      for(int d=1;d<=NI;d++){ double t=Ad[d]+GG(d,NG); if(t<v) v=t; }
                      s5+=v; p5+=GG(0,1)+plmid+GG(NI,NG); }
                  sb+=s5*osz[ri]; sp+=p5*osz[ri]; } }
          tl+=sb; pl+=sp; }
      #pragma omp critical
      { total+=tl; plain+=pl; }
      free(G); }
    fesetround(FE_UPWARD); double mm=1; for(int i=0;i<2*(NG+1);i++) mm*=M;
    double beta=total/mm/NG, fpl=plain/mm/NG;
    printf("NG=%d a=%s/%s m=%d edges=%s NS=%d NU=%d NL=%d BW=%g  orbits=%d  CERTIFIED beta_TSP(3) <= %.10f   (plain order: %.10f)  iv_fail=%d\n",
           NG,argv[2],argv[3],M,argv[9],NS,NU,NL,BW,nrep,beta,fpl,iv_fail);
    return 0; }
