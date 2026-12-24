/* Independent certificate for the period-4 block bound of tsp3/NOTE.md section 1c (written from the NOTE text only).
   beta_TSP(3) <= E[block cost]/4, block = 5 consecutive column points p0..p4, the interior visited in an order
   ord(tau) that depends only on tau = (cells of p0..p4 in an m x m grid, bins of the rescaled gaps u1..u4).
   E[block cost] = m^-10 sum_{bins} sum_{cells} sum_{edges (i,j) of ord} F(offset_ij; b_{i+1..j}) prod_{k not in (i,j]} P(b_k).
   Here ord(tau) = the order with the smallest certified upper bound (any fixed map is valid).

   F upper bound (own method): F = E[ sqrt(W) 1{bins} ],  W = s^2 + t^2 + (U/lam)^2,  U = u_{i+1}+..+u_j,
   s, t independent triangular lateral differences, u's iid Exp(1).  The (s, t, u_{i+1}, .., u_j) space is cut into
   product boxes B; on each box, with mu = E[W|B], V = Var(W|B), Wmax = sup_B W, concavity gives
       E[sqrt W | B] <= sqrt(mu) - V / (2 sqrt(mu) (sqrt(Wmax) + sqrt(mu))^2)
   (from sqrt W - sqrt mu = (W-mu)/(2 sqrt mu) - (W-mu)^2 / (2 sqrt mu (sqrt W + sqrt mu)^2)).  All moments are closed
   forms: polynomials for the triangular law, e^{-v} p_k(v) for Exp(1) pieces.  Interval arithmetic with directed
   rounding (iv.h); exp(-x) by halving, Taylor with remainder, squaring.
   usage: tsp3_cert A_NUM A_DEN M NS NU NL "e1n/e1d,e2n/e2d,..." */
#include "iv.h"
#include <string.h>
#define MAXB 8
static I iexpm(double y){ int k=0; double z=y; while(z>1.0/1024){ z*=0.5; k++; }
    I Z=ip(z), s=ip(1.0), term=ip(1.0);
    for(int n=1;n<=8;n++){ term=idiv(imul(term,Z),ip((double)n)); s=(n&1)?isub(s,term):iadd(s,term); }
    I rem=idiv(imul(term,Z),ip(9.0)); s.lo=s.lo-rem.hi; s.hi=up_add(s.hi,rem.hi);
    for(int j=0;j<k;j++) s=isqr(s); if(s.lo<0) s.lo=0; return s; }
static I iexpI(I v){ I a=iexpm(v.hi), b=iexpm(v.lo); I r={a.lo,b.hi}; return r; }   /* e^{-v} */
static I ipow(I x,int k){ I r=ip(1.0); for(int i=0;i<k;i++) r=imul(r,x); return r; }
static int M, NS, NU, NL, NB; static I A, LAM, H, EDGE[MAXB+1];
/* ---- lateral pieces: sigma = s/h, density 1 - |sigma - d| on [d-1, d+1] ---- */
typedef struct { I P,E1,E2; double amax; } Lat;    /* E1 = E[s^2 1], E2 = E[s^4 1], amax >= sup s^2 */
static Lat LP[8][64];
static I tri_mom(double s0,double s1,double d,int k){   /* int_{s0}^{s1} sigma^k (1 - |sigma - d|) dsigma, piece on one side of d */
    I al,be; if(s1<=d){ al=ip(1.0-d); be=ip(1.0); } else { al=ip(1.0+d); be=ip(-1.0); }   /* exact: d integer */
    I S0=ip(s0),S1=ip(s1);
    I t1=idiv(isub(ipow(S1,k+1),ipow(S0,k+1)),ip(k+1.0)), t2=idiv(isub(ipow(S1,k+2),ipow(S0,k+2)),ip(k+2.0));
    return iadd(imul(al,t1),imul(be,t2)); }
static void build_lat(void){
    I H2=isqr(H), H4=isqr(H2);
    for(int d=0;d<M;d++) for(int j=0;j<NS;j++){ double s0=d-1+2.0*j/NS, s1=d-1+2.0*(j+1)/NS;   /* exact dyadics */
        Lat L; L.P=tri_mom(s0,s1,d,0); L.E1=imul(H2,tri_mom(s0,s1,d,2)); L.E2=imul(H4,tri_mom(s0,s1,d,4));
        double sm=fmax(s0*s0,s1*s1); L.amax=up_mul(H2.hi,sm); LP[d][j]=L; } }
/* ---- gap pieces ---- */
typedef struct { I mom[5]; double vhi; } Gp;       /* mom[k] = int u^k e^{-u} over the piece; vhi = upper end (INF) */
static Gp GP[MAXB][128]; static int NGP[MAXB];
static I pk(I v,int k){ switch(k){ case 0: return ip(1.0); case 1: return iadd(v,ip(1.0));
    case 2: return iadd(imul(v,iadd(v,ip(2.0))),ip(2.0));
    case 3: return iadd(imul(v,iadd(imul(v,iadd(v,ip(3.0))),ip(6.0))),ip(6.0));
    default: return iadd(imul(v,iadd(imul(v,iadd(imul(v,iadd(v,ip(4.0))),ip(12.0))),ip(24.0))),ip(24.0)); } }
static void build_gaps(void){
    for(int b=0;b<NB;b++){ I lo=EDGE[b]; int last=(b==NB-1); int n= last? NL+1 : NU; I hi= last? iadd(lo,ip(6.0)) : EDGE[b+1];
        I pts[130]; for(int j=0;j<=(last?NL:NU);j++) pts[j]=iadd(lo,idiv(imul(isub(hi,lo),ip((double)j)),ip((double)(last?NL:NU))));
        if(!last) pts[NU]=EDGE[b+1];
        for(int j=0;j<n;j++){ Gp g; I v0=pts[j]; int inf=(last && j==NL);
            I e0=iexpI(v0);
            for(int k=0;k<5;k++){ I a=imul(e0,pk(v0,k)); if(!inf){ I v1=pts[j+1]; a=isub(a,imul(iexpI(v1),pk(v1,k))); } if(a.lo<0) a.lo=0; g.mom[k]=a; }
            g.vhi= inf? INFINITY : pts[j+1].hi; GP[b][j]=g; }
        NGP[b]=n; } }
/* ---- F upper bound for offset (dx,dy) and a bin string bs[0..k-1] ---- */
static double F_hi(int dx,int dy,const int* bs,int k){
    /* enumerate gap-piece combos: moments of U by convolution */
    int idx[3]={0,0,0}; double tot=0; I L2=isqr(LAM), L4=isqr(L2);
    while(1){
        I R[5]; double vs=0; for(int p=0;p<5;p++) R[p]=GP[bs[0]][idx[0]].mom[p]; vs=GP[bs[0]][idx[0]].vhi;
        for(int g=1;g<k;g++){ const Gp* Y=&GP[bs[g]][idx[g]]; I Q[5]; static const double C[5][5]={{1},{1,1},{1,2,1},{1,3,3,1},{1,4,6,4,1}};
            for(int p=0;p<5;p++){ I s=ip(0.0); for(int i=0;i<=p;i++) s=iadd(s,iscale(imul(R[i],Y->mom[p-i]),C[p][i])); Q[p]=s; }
            memcpy(R,Q,sizeof Q); vs=up_add(vs,Y->vhi); }
        I Pu=R[0], E1u=idiv(R[2],L2), E2u=idiv(R[4],L4);
        double cmax= isinf(vs)? INFINITY : up_div(up_mul(vs,vs),dn_mul(LAM.lo,LAM.lo));
        if(Pu.hi>0) for(int i=0;i<NS;i++) for(int j=0;j<NS;j++){ const Lat *X=&LP[dx][i], *Yl=&LP[dy][j];
            I Pl=imul(X->P,Yl->P), E1l=iadd(imul(X->E1,Yl->P),imul(X->P,Yl->E1));
            I E2l=iadd(iadd(imul(X->E2,Yl->P),iscale(imul(X->E1,Yl->E1),2.0)),imul(X->P,Yl->E2));
            I P=imul(Pl,Pu); if(P.hi<=0) continue;
            I m1=iadd(imul(E1l,Pu),imul(Pl,E1u)), m2=iadd(iadd(imul(E2l,Pu),iscale(imul(E1l,E1u),2.0)),imul(Pl,E2u));
            double val;
            if(P.lo<=0){ /* only Jensen: E[sqrt W 1] <= sqrt(P m1) */ val=isqrt(imul(P,m1)).hi; }
            else { I mu=idiv(m1,P); I V=isub(idiv(m2,P),isqr(mu)); double Vlo=V.lo>0?V.lo:0;
                double wmax=up_add(up_add(X->amax,Yl->amax),cmax);
                double smu=isqrt(mu).hi, corr=0;
                if(Vlo>0 && !isinf(wmax) && mu.lo>0){ double den=up_mul(up_mul(2.0,smu), up_mul(up_add(isqrt(ip(wmax)).hi,smu),up_add(isqrt(ip(wmax)).hi,smu)));
                    corr=dn_div(Vlo,den); }
                double e=up_add(smu,-corr); val=up_mul(P.hi,e); }
            tot=up_add(tot,val); }
        int g=k-1; while(g>=0 && ++idx[g]==NGP[bs[g]]){ idx[g]=0; g--; } if(g<0) break; }
    return tot; }
static double FT[3][125][8][8];   /* [k-1][bin string index][dx][dy] */
static double PH[MAXB];            /* upper bound of P(bin) */
int main(int argc,char**argv){
    if(argc<8){ fprintf(stderr,"usage\n"); return 1; } iv_init();
    A=idiv(ip(atof(argv[1])),ip(atof(argv[2]))); M=atoi(argv[3]); NS=atoi(argv[4]); NU=atoi(argv[5]); NL=atoi(argv[6]);
    LAM=isqr(A); H=idiv(A,ip((double)M));
    EDGE[0]=ip(0.0); NB=1; { char buf[256]; strcpy(buf,argv[7]); for(char* t=strtok(buf,","); t; t=strtok(NULL,",")){ double n,d=1; if(sscanf(t,"%lf/%lf",&n,&d)<2) d=1; EDGE[NB++]=idiv(ip(n),ip(d)); } }
    build_lat(); build_gaps();
    for(int b=0;b<NB;b++){ I p= b<NB-1? isub(iexpI(EDGE[b]),iexpI(EDGE[b+1])) : iexpI(EDGE[b]); PH[b]=p.hi; }
    int nstr[3]={NB,NB*NB,NB*NB*NB};
    #pragma omp parallel
    { iv_init();
      #pragma omp for schedule(dynamic) collapse(2)
      for(int k=1;k<=3;k++) for(int s=0;s<125;s++){ if(s>=nstr[k-1]) continue; int bs[3]; int r=s; for(int g=k-1;g>=0;g--){ bs[g]=r%NB; r/=NB; }
          for(int dx=0;dx<M;dx++) for(int dy=0;dy<M;dy++) FT[k-1][s][dx][dy]=F_hi(dx,dy,bs,k); } }
    if(getenv("DBG")){ for(int k=1;k<=3;k++){ double t=0; for(int s=0;s<nstr[k-1];s++) for(int c=0;c<M*M;c++) for(int e=0;e<M*M;e++) t+=FT[k-1][s][abs(c/M-e/M)][abs(c%M-e%M)]; printf("k=%d  E|p_k - p_0| <= %.6f\n",k,t/(M*M*M*M)); }
        for(int b=0;b<NB;b++){ I s=ip(0); for(int j=0;j<NGP[b];j++) s=iadd(s,GP[b][j].mom[0]); printf("bin %d P=%.6f mom0sum=%.6f\n",b,PH[b],s.hi); }
        for(int d=0;d<M;d++){ I s=ip(0); for(int j=0;j<NS;j++) s=iadd(s,LP[d][j].P); printf("lat d=%d mass %.6f\n",d,s.hi);} }
    if(getenv("MC")){ /* float Monte Carlo of the SAME rule (argmin of the certified G sums); not part of the proof */
        fesetround(FE_TONEAREST); long N=atol(getenv("MC")); double a=(A.lo+A.hi)/2, h=a/M, lam=a*a, e[MAXB+1];
        for(int b=0;b<NB;b++) e[b]=(EDGE[b].lo+EDGE[b].hi)/2; e[NB]=INFINITY;
        double S=0,S2=0; unsigned long long sd=0x9E3779B97F4A7C15ULL^(unsigned long long)atol(getenv("SEED")?getenv("SEED"):"1");
        #define UR() (sd^=sd<<13, sd^=sd>>7, sd^=sd<<17, (sd>>11)*(1.0/9007199254740992.0))
        static const int PI_[9]={0,0,0,1,2,3,1,1,2}, PJ_[9]={1,2,3,4,4,4,2,3,3};
        static const int ORD[6][3]={{1,2,3},{3,2,1},{1,3,2},{2,3,1},{2,1,3},{3,1,2}};
        for(long n=0;n<N;n++){ double x[5],y[5],z[5]; int cx[5],cy[5],b[5]; z[0]=0;
            for(int i=0;i<5;i++){ cx[i]=(int)(UR()*M); cy[i]=(int)(UR()*M); x[i]=(cx[i]+UR())*h; y[i]=(cy[i]+UR())*h; }
            for(int i=1;i<5;i++){ double u=-log(1-UR()); int bb=0; while(bb<NB-1 && u>=e[bb+1]) bb++; b[i]=bb; z[i]=z[i-1]+u/lam; }
            double best=1e300; int bo=0;
            for(int o=0;o<6;o++){ int p[5]={0,ORD[o][0],ORD[o][1],ORD[o][2],4}; double c=0;
                for(int t=0;t<4;t++){ int i=p[t]<p[t+1]?p[t]:p[t+1], j=p[t]<p[t+1]?p[t+1]:p[t]; int q=0; while(!(PI_[q]==i&&PJ_[q]==j)) q++;
                    int k=j-i, s=0; for(int g=i+1;g<=j;g++) s=s*NB+b[g]; double w=1; for(int g=1;g<=4;g++) if(g<=i||g>j) w*=PH[b[g]];
                    c+=FT[k-1][s][abs(cx[i]-cx[j])][abs(cy[i]-cy[j])]*w; }
                if(c<best){ best=c; bo=o; } }
            int p[5]={0,ORD[bo][0],ORD[bo][1],ORD[bo][2],4}; double L=0;
            for(int t=0;t<4;t++){ int i=p[t],j=p[t+1]; L+=sqrt((x[i]-x[j])*(x[i]-x[j])+(y[i]-y[j])*(y[i]-y[j])+(z[i]-z[j])*(z[i]-z[j])); }
            S+=L; S2+=L*L; }
        double mu=S/N, se=sqrt((S2/N-mu*mu)/N); printf("MC of the same rule: beta-estimate %.6f +- %.6f (%ld blocks)\n",mu/4,se/4,N); return 0; }
    /* ---- the sum: FE_UPWARD, all terms >= 0 ---- */
    int NC=M*M, NT=NB*NB*NB*NB; double total=0, plain=0;
    #pragma omp parallel
    { fesetround(FE_UPWARD); double tl=0, pl=0;
      #pragma omp for schedule(dynamic)
      for(int bt=0;bt<NT;bt++){ int b[5]; { int r=bt; for(int g=4;g>=1;g--){ b[g]=r%NB; r/=NB; } }
          /* G[pair][dx][dy] = F(offset; b_{i+1..j}) * prod_{k not in (i,j]} P(b_k) */
          static const int PI_[9]={0,0,0,1,2,3,1,1,2}, PJ_[9]={1,2,3,4,4,4,2,3,3};
          double G[9][8][8];
          for(int q=0;q<9;q++){ int i=PI_[q], j=PJ_[q], k=j-i, s=0; for(int g=i+1;g<=j;g++) s=s*NB+b[g];
              double w=1; for(int g=1;g<=4;g++) if(g<=i||g>j) w=w*PH[b[g]];
              for(int dx=0;dx<M;dx++) for(int dy=0;dy<M;dy++) G[q][dx][dy]=FT[k-1][s][dx][dy]*w; }
          double sb=0, sp=0;
          for(int c1=0;c1<NC;c1++) for(int c2=0;c2<NC;c2++) for(int c3=0;c3<NC;c3++){
              int x1=c1/M,y1=c1%M,x2=c2/M,y2=c2%M,x3=c3/M,y3=c3%M;
              double g12=G[6][abs(x1-x2)][abs(y1-y2)], g13=G[7][abs(x1-x3)][abs(y1-y3)], g23=G[8][abs(x2-x3)][abs(y2-y3)];
              double X=g12+g23, Y=g13+g23, Z=g12+g13; double s3=0, p3=0;
              for(int c0=0;c0<NC;c0++){ int x0=c0/M,y0=c0%M;
                  double k1=G[0][abs(x0-x1)][abs(y0-y1)], k2=G[1][abs(x0-x2)][abs(y0-y2)], k3=G[2][abs(x0-x3)][abs(y0-y3)];
                  double a1=k1+X, a3=k3+X, b1=k1+Y, b2=k2+Y, z2=k2+Z, z3=k3+Z;
                  for(int c4=0;c4<NC;c4++){ int x4=c4/M,y4=c4%M;
                      double h1=G[3][abs(x1-x4)][abs(y1-y4)], h2=G[4][abs(x2-x4)][abs(y2-y4)], h3=G[5][abs(x3-x4)][abs(y3-y4)];
                      double v=a1+h3, t;   /* 0-1-2-3-4 */
                      t=a3+h1; if(t<v) v=t;  /* 0-3-2-1-4 */
                      t=b1+h2; if(t<v) v=t;  /* 0-1-3-2-4 */
                      t=b2+h1; if(t<v) v=t;  /* 0-2-3-1-4 */
                      t=z2+h3; if(t<v) v=t;  /* 0-2-1-3-4 */
                      t=z3+h2; if(t<v) v=t;  /* 0-3-1-2-4 */
                      s3+=v; p3+=a1+h3; } }
              sb+=s3; sp+=p3; }
          tl+=sb; pl+=sp; }
      #pragma omp critical
      { total+=tl; plain+=pl; } }
    double mm=1; for(int i=0;i<10;i++) mm*=M;    /* exact */
    double beta=total/mm/4.0, fpl=plain/mm/4.0;   /* FE_UPWARD still set in master? set explicitly */
    fesetround(FE_UPWARD); beta=total/mm/4.0; fpl=plain/mm/4.0;
    printf("a=%s/%s m=%d edges=%s NS=%d NU=%d NL=%d  CERTIFIED beta_TSP(3) <= %.10f   (plain order, = f(a) from above: %.10f)  iv_fail=%d\n",
           argv[1],argv[2],M,argv[7],NS,NU,NL,beta,fpl,iv_fail);
    return 0; }
