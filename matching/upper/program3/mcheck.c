/* mcheck.c -- second program for the column MATCHING bound with a buffer rule (cells = hexagons, cross-section = cluster of
   7, 19 or 37 hexagons).  Written from the proof text only (sections 1 to 8 of the matching note); the interval routines and
   the height lattice are taken from my program for the column TOUR bound (colcert.c), which was written from the tour text.
   Rounding: the whole program runs in rounding mode UPWARD; lower ends are obtained by negation.

   usage: mcheck AN AD RHO B DM NLAT T ZT NB E_1 .. E_{NB-1} [tol [maxsweeps]]
     a = AN/AD, lam = a^2 the area of the cross-section;  RHO = 1, 2, 3: cluster of C = 3 RHO^2 + 3 RHO + 1 hexagons
     B, DM    buffer size and largest lag
     NLAT     grid 1/NLAT for the lateral variables X_0, X_1, X_2 (unit: side of a hexagon)
     T        height lattice: step 1/(T lam);  E_b  bin edges in units 1/(T lam) (integers, increasing)
     ZT       the last bin is cut ZT lattice steps above its edge
   env DUMPF=file  write the table Fbar (text);  env TABLEONLY=1  stop after the table
   env NOSYM=1     store h on all states (no use of the 12 isometries in the storage rule)
   env SIGMAWISE=1 coarser but also valid lateral law: two-point step for sigma, tau, sigma', tau' one by one
   env THETA=x     damping of the value iteration (default 0.5; not part of the proof)
   env BUG=1..6    deliberate errors (tests); the program then prints no bound
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <fenv.h>
#include <omp.h>
#pragma STDC FENV_ACCESS ON

/* ---------- intervals of nonnegative numbers, rounding mode upward ---------- */
typedef struct { double lo, hi; } I;
static int BADROUND=0;
static int BUG=0;
static inline double dn_add(double a,double b){ return -((-a)+(-b)); }
static inline double dn_mul(double a,double b){ return -((-a)*b); }     /* a, b >= 0 */
static inline double dn_div(double a,double b){ return -((-a)/b); }     /* a >= 0, b > 0 */
static inline double dn_sub(double a,double b){ return -(b-a); }
static I iv(double x){ I r={x,x}; return r; }
static I iadd(I a,I b){ I r={dn_add(a.lo,b.lo),a.hi+b.hi}; return r; }
static I isub(I a,I b){ I r={dn_sub(a.lo,b.hi),a.hi-b.lo}; return r; }          /* may go below 0: caller checks */
static I imul(I a,I b){ I r={dn_mul(a.lo,b.lo),a.hi*b.hi}; return r; }
static I idiv(I a,I b){ I r={dn_div(a.lo,b.hi),a.hi/b.lo}; return r; }
static I isqrt(I a){ I r; r.hi=sqrt(a.hi); double s=sqrt(a.lo); r.lo= s>0? nextafter(s,-1.0) : 0; return r; }
/* e^{-x} for an interval x >= 0: halve x until x <= 1/16, alternating Taylor sums, then square */
static I iexpm(I x){
    int j=0; I y=x; while(y.hi>0.0625){ y.lo=dn_mul(y.lo,0.5); y.hi=y.hi*0.5; j++; }
    I r;
    { double yl=y.lo; double s=0; double tlo=1.0, thi=1.0;
      for(int k=0;k<=12;k++){ if(k%2==0) s=s+thi; else s=s-tlo;
          thi=thi*yl/(k+1); tlo=dn_div(dn_mul(tlo,yl),(double)(k+1)); }
      r.hi=s; }
    { double yh=y.hi; double s=0; double tlo=1.0, thi=1.0;
      for(int k=0;k<=13;k++){ if(k%2==0) s=dn_add(s,tlo); else s=dn_sub(s,thi);
          thi=thi*yh/(k+1); tlo=dn_div(dn_mul(tlo,yh),(double)(k+1)); }
      r.lo= s>0? s : 0; }
    for(int i=0;i<j;i++) r=imul(r,r);
    return r; }
static void check_round(void){ volatile double one=1.0, tiny=1e-30; volatile double s=one+tiny; volatile double d=-((-one)+(-tiny));
    if(!(s>1.0) || !(d==1.0) || fegetround()!=FE_UPWARD){
        #pragma omp atomic
        BADROUND++; } }

/* ---------- parameters ---------- */
#define MAXC 37
#define MAXNB 4
#define MAXB 5
#define MAXDM 6
#define MAXD 200
static int RHO, NC, NB, B, DM, NLAT, TT, ZT, EDGE[MAXNB+1];
static int CM[MAXC][2];              /* the cells m = (m_0, m_1) of the cluster */
static I LAM, W2;                    /* lam = a^2; w^2 = 2 sqrt(3) a^2 / (9 C) */
static I PB[MAXNB];
static double QBAR, PBAR[MAXNB], QP[MAXNB];
static int ND, DL[MAXD][2], DIDX[MAXC][MAXC];          /* the differences d = m - m' and their index */

/* ---------- table Fbar(d; multiset of bins) ---------- */
static int MSB; static long NMS, STEP[MAXNB]; static double* FT;      /* FT[did*NMS + code], code = sum cnt[b] MSB^b */
static inline long mscode(const int* cnt){ long c=0; for(int b=NB-1;b>=0;b--) c=c*MSB+cnt[b]; return c; }

static void build_table(void){
    /* heights: lattice laws of the single bins (weights are upper bounds), in units 1/(T lam) */
    I tau=idiv(iv(1.0),iv((double)TT));
    I ex=iexpm(tau);
    I one=iv(1.0);
    I th1; { I a=isub(one,imul(ex,iadd(one,tau))); if(a.lo<0) a.lo=0; th1=idiv(a,tau); }      /* int_0^tau (x/tau) e^{-x} dx */
    I th0; { I a=isub(isub(one,ex),th1); if(a.lo<0) a.lo=0; th0=a; }
    int len[MAXNB]; double* wb[MAXNB]; double eps[MAXNB];
    for(int b=0;b<NB;b++){
        int k0=EDGE[b], k1= (b<NB-1)? EDGE[b+1] : EDGE[b]+ZT;
        I e0=iexpm(idiv(iv((double)k0),iv((double)TT)));
        if(b<NB-1){ I e1=iexpm(idiv(iv((double)k1),iv((double)TT))); PB[b]=isub(e0,e1); } else PB[b]=e0;
        if(!(PB[b].lo>0)){ fprintf(stderr,"bin probability not positive\n"); exit(1); }
        PBAR[b]=PB[b].hi;
        len[b]=k1-k0+1; wb[b]=calloc(len[b],sizeof(double));
        I ek=e0;
        for(int k=k0;k<k1;k++){ wb[b][k-k0]+= (ek.hi*th0.hi)/PB[b].lo; wb[b][k-k0+1]+= (ek.hi*th1.hi)/PB[b].lo; ek=imul(ek,ex); }
        eps[b]=0;
        if(b==NB-1){ wb[b][k1-k0]+= ek.hi/PB[b].lo; eps[b]= (BUG==5)? 0 : (ek.hi/PB[b].lo)/LAM.lo; } }
    /* lateral variables: the two-point step on the grid 1/N.
       U = uniform on [0,1]: weights 1/(2N), 1/N, ..., 1/N, 1/(2N).
       Tr = difference of two independent uniforms (density 1 - |x| on [-1,1]): weight of the grid point k/N is the
       integral of the hat function of that point against the density: (N-|k|)/N^2 inside, (3N-1)/(3N^2) at 0, 1/(6N^2) at +-1 */
    int N=NLAT; int M=2*N+1;
    double* wU=calloc(N+1,sizeof(double)); for(int i=0;i<=N;i++) wU[i]= (i==0||i==N)? 1.0/(2.0*N) : 1.0/(double)N;
    double* LT=calloc(M,sizeof(double)), *LUp=calloc(M,sizeof(double)), *LUm=calloc(M,sizeof(double)), *L0=calloc(M,sizeof(double));
    for(int k=-N;k<=N;k++){ int ak=abs(k); double v;
        if(ak==0) v=(3.0*N-1.0)/(3.0*N*N); else if(ak==N) v=1.0/(6.0*N*N); else v=(double)(N-ak)/((double)N*N);
        LT[k+N]=v; }
    if(getenv("SIGMAWISE")){ for(int k=-N;k<=N;k++){ double s=0; for(int i=0;i<=N;i++){ int j=i-k; if(j>=0&&j<=N) s+=wU[i]*wU[j]; } LT[k+N]=s; } }
    if(BUG==3){ for(int k=-N;k<=N;k++) LT[k+N]= (k==0)? 1.0 : 0.0; }
    for(int i=0;i<=N;i++){ LUp[N+i]=wU[i]; LUm[N-i]=wU[i]; }
    L0[N]=1.0;
    /* law of (a, b) = N (X_0 - X_2, X_1 - X_2) for d = 0, mean over the nine pairs (kap, kap') */
    int S=4*N+1; double* LA=calloc((long)S*S,sizeof(double));
    for(int kap=0;kap<3;kap++) for(int cs=0;cs<3;cs++){
        const double* law[3];                              /* laws of Y_kap, Y_{kap+1}, Y_{kap+2} */
        if(cs==0){ law[0]=LT; law[1]=LT; law[2]=L0; }      /* kap' = kap:    sigma - sigma', tau - tau', 0 */
        else if(cs==1){ law[0]=LUp; law[1]=LT; law[2]=LUm; }   /* kap' = kap+1:  sigma, tau - sigma', -tau' */
        else { law[0]=LT; law[1]=LUp; law[2]=LUm; }        /* kap' = kap+2:  sigma - tau', tau, -sigma' */
        const double* lx[3]; for(int q=0;q<3;q++) lx[(kap+q)%3]=law[q];      /* laws of Y_0, Y_1, Y_2 */
        for(int y0=-N;y0<=N;y0++){ double v0=lx[0][y0+N]; if(v0==0) continue;
          for(int y1=-N;y1<=N;y1++){ double v1=lx[1][y1+N]; if(v1==0) continue; double v01=v0*v1;
            for(int y2=-N;y2<=N;y2++){ double v2=lx[2][y2+N]; if(v2==0) continue;
                int a=y0-y2, b=y1-y2; LA[(long)(a+2*N)*S+(b+2*N)]+=v01*v2; } } } }
    double ninth=1.0/9.0; long nsup=0; double tot=0;
    for(long i=0;i<(long)S*S;i++){ LA[i]=LA[i]*ninth; if(LA[i]>0){ nsup++; tot+=LA[i]; } }
    int* sa=malloc(sizeof(int)*nsup), *sb=malloc(sizeof(int)*nsup); double* sw=malloc(sizeof(double)*nsup); long ns=0;
    for(int a=-2*N;a<=2*N;a++) for(int b=-2*N;b<=2*N;b++){ double v=LA[(long)(a+2*N)*S+(b+2*N)]; if(v>0){ sa[ns]=a; sb[ns]=b; sw[ns]=v; ns++; } }
    /* differences of cells */
    ND=0; for(int A=0;A<NC;A++) for(int Bc=0;Bc<NC;Bc++){ int d0=CM[A][0]-CM[Bc][0], d1=CM[A][1]-CM[Bc][1]; int f=-1;
        for(int i=0;i<ND;i++) if(DL[i][0]==d0&&DL[i][1]==d1){ f=i; break; }
        if(f<0){ if(ND>=MAXD){ fprintf(stderr,"too many differences\n"); exit(1); } DL[ND][0]=d0; DL[ND][1]=d1; f=ND++; }
        DIDX[A][Bc]=f; }
    /* |Delta|^2 = (w/N)^2 q,  q = A^2 - A B + B^2,  A = a + (2 d_0 + d_1) N,  B = b + (d_0 + 2 d_1) N */
    long qmax=0; long* qv=malloc(sizeof(long)*ND*ns);
    for(int i=0;i<ND;i++){ long ha=(long)(2*DL[i][0]+DL[i][1])*N, hb=(long)(DL[i][0]+2*DL[i][1])*N;
        for(long s=0;s<ns;s++){ long A=sa[s]+ha, Bq=sb[s]+hb; long q=A*A-A*Bq+Bq*Bq; qv[(long)i*ns+s]=q; if(q>qmax) qmax=q; } }
    int* mpos=malloc(sizeof(int)*(qmax+1)); for(long q=0;q<=qmax;q++) mpos[q]=-1;
    for(long i=0;i<(long)ND*ns;i++) mpos[qv[i]]=0;
    long nm=0; for(long q=0;q<=qmax;q++) if(mpos[q]==0) mpos[q]=(int)nm++;
    int* qi=malloc(sizeof(int)*ND*ns); for(long i=0;i<(long)ND*ns;i++) qi[i]=mpos[qv[i]];
    I d2=idiv(W2,iv((double)N*N));
    double* r2=malloc(sizeof(double)*nm); for(long q=0;q<=qmax;q++) if(mpos[q]>=0) r2[mpos[q]]=(double)q*d2.hi;
    free(qv); free(mpos);
    /* multisets of bins of size 1..DM; law of the sum of the gaps by convolution; H(q) for all needed q; then the table */
    MSB=DM+1; NMS=1; for(int b=0;b<NB;b++){ STEP[b]=NMS; NMS*=MSB; }
    FT=malloc(sizeof(double)*ND*NMS); for(long i=0;i<(long)ND*NMS;i++) FT[i]=NAN;
    long nms=0; int (*MS)[MAXNB]=malloc(sizeof(int[MAXNB])*NMS);
    for(long c=0;c<NMS;c++){ int cnt[MAXNB]; long x=c; int t=0; for(int b=0;b<NB;b++){ cnt[b]=x%MSB; x/=MSB; t+=cnt[b]; }
        if(t>=1 && t<=DM){ for(int b=0;b<NB;b++) MS[nms][b]=cnt[b]; nms++; } }
    double zs=1.0/((double)TT*LAM.lo);
    #pragma omp parallel
    { fesetround(FE_UPWARD);
      double* H=malloc(sizeof(double)*nm);
      #pragma omp for schedule(dynamic,1)
      for(long q=0;q<nms;q++){ int* cnt=MS[q];
          int L=1; long off=0; double* P=malloc(sizeof(double)); P[0]=1.0; double epsum=0;
          for(int b=0;b<NB;b++) for(int r=0;r<cnt[b];r++){ int L2=L+len[b]-1; double* Q=calloc(L2,sizeof(double));
              for(int i=0;i<L;i++){ double v=P[i]; if(v==0) continue; for(int k=0;k<len[b];k++) Q[i+k]+=v*wb[b][k]; }
              free(P); P=Q; L=L2; off+=EDGE[b]; epsum+=eps[b]; }
          for(long i=0;i<nm;i++){ double s=0; double rr=r2[i];
              for(int k=0;k<L;k++){ double z=(double)(off+k)*zs; s+=P[k]*sqrt(rr+z*z); }
              H[i]=s; }
          free(P);
          long code=mscode(cnt);
          for(int i=0;i<ND;i++){ const int* ix=qi+(long)i*ns; double s=0; for(long t=0;t<ns;t++) s+=sw[t]*H[ix[t]]; FT[(long)i*NMS+code]=s+epsum; }
      }
      check_round(); free(H); }
    QBAR=1.0/NC; for(int b=0;b<NB;b++) QP[b]=QBAR*PBAR[BUG==2? NB-1-b : b];
    printf("table: %d differences, %ld multisets, %ld lattice radii, support of the lateral law %ld points (total weight %.15f), grid 1/%d, height step 1/(%d lam), last bin cut at +%d steps\n",ND,nms,nm,ns,tot,N,TT,ZT);
    printf("bins:"); for(int b=0;b<NB;b++) printf(" p_%d in [%.17g, %.17g]",b,PB[b].lo,PB[b].hi); printf("\n");
    free(qi); free(r2); free(LA); free(sa); free(sb); free(sw);
}

/* ---------- the 12 isometries and the storage rule of section 7 ---------- */
static int NG, PERM[12][MAXC], GSEL[MAXC], REPI[MAXC], REPCELL[MAXC], NR;
static int cellidx(int m0,int m1){ for(int c=0;c<NC;c++) if(CM[c][0]==m0&&CM[c][1]==m1) return c; return -1; }
static void build_sym(void){
    NG=0;
    int ng= getenv("NOSYM")? 1 : 12;
    for(int g=0;g<ng;g++){ int e=g/6, j=g%6;
        for(int c=0;c<NC;c++){ int m0=CM[c][0], m1=CM[c][1];
            if(e){ int t=-m0-m1; m1=t; }                       /* reflection in the first axis: (m0, m1) -> (m0, -m0-m1) */
            for(int r=0;r<j;r++){ int t0=-m1, t1=m0+m1; m0=t0; m1=t1; }       /* rotation by 60 degrees: (m0, m1) -> (-m1, m0+m1) */
            int im=cellidx(m0,m1); if(im<0){ fprintf(stderr,"isometry leaves the cluster\n"); exit(1); } PERM[g][c]=im; }
        int seen[MAXC]={0}; for(int c=0;c<NC;c++){ if(seen[PERM[g][c]]){ fprintf(stderr,"not a permutation\n"); exit(1); } seen[PERM[g][c]]=1; }
        NG++; }
    /* representatives: the cell of smallest index in each orbit */
    int isrep[MAXC]; NR=0;
    for(int c=0;c<NC;c++){ int mn=c; for(int g=0;g<NG;g++) if(PERM[g][c]<mn) mn=PERM[g][c]; isrep[c]=(mn==c); }
    int ridx[MAXC]; for(int c=0;c<NC;c++) if(isrep[c]){ ridx[c]=NR; REPCELL[NR++]=c; }
    for(int c=0;c<NC;c++){ GSEL[c]=-1; for(int g=0;g<NG;g++) if(isrep[PERM[g][c]]){ GSEL[c]=g; REPI[c]=ridx[PERM[g][c]]; break; }
        if(GSEL[c]<0){ fprintf(stderr,"no representative\n"); exit(1); } }
}

/* ---------- discrete states ---------- */
/* pattern = the set Lam of lags (bits 0..DM-1), at most B of them.  lag[] decreasing, mu = lag[0] (0 if empty).
   index of a state inside its pattern:  ((Bhi * R1 + first) * C^(k-1) + other cells, by decreasing lag) * NB_or_1 + bin[1],
   bin[j] = bin of the gap between the ranks of lag j and lag j-1 (j = 1..mu),  Bhi = sum_{j=2..mu} bin[j] NB^(j-2),
   first = cell of the largest lag: one of all C cells (R1 = C, list of all states) or a representative (R1 = NR, table of h) */
typedef struct { int mask, k, mu, lag[MAXB]; long cntT, cntF, offT; } Pat;
static Pat PT[1<<MAXDM]; static int PL[1<<MAXDM], NPAT; static long NTAB, NFULL; static long POWC[MAXB+1], POWB[MAXDM+1];
static void build_patterns(void){
    POWC[0]=1; for(int i=1;i<=MAXB;i++) POWC[i]=POWC[i-1]*NC; POWB[0]=1; for(int i=1;i<=MAXDM;i++) POWB[i]=POWB[i-1]*NB;
    NPAT=0; NTAB=0; NFULL=0;
    for(int mask=0;mask<(1<<DM);mask++){ Pat* p=&PT[mask]; p->mask=mask; p->k=__builtin_popcount(mask); p->cntT=p->cntF=0; p->offT=-1;
        if(p->k>B) continue;
        int n=0; for(int l=DM-1;l>=0;l--) if((mask>>l)&1) p->lag[n++]=l;
        p->mu= p->k? p->lag[0] : 0;
        long bb=POWB[p->mu];
        p->cntF= POWC[p->k]*bb; p->cntT= p->k? (long)NR*POWC[p->k-1]*bb : 1;
        p->offT=NTAB; NTAB+=p->cntT; NFULL+=p->cntF; PL[NPAT++]=mask; }
}
static inline void decode(const Pat* p,long idx,int full,int* cell,int* bin){
    if(p->k==0) return;
    long x=idx; if(p->mu>=1){ bin[1]=x%NB; x/=NB; }
    for(int i=p->k-1;i>=1;i--){ cell[i]=x%NC; x/=NC; }
    int R1= full? NC : NR; int f=x%R1; x/=R1; cell[0]= full? f : REPCELL[f];
    for(int j=2;j<=p->mu;j++){ bin[j]=x%NB; x/=NB; } }
/* place in the table of h of the state (pattern q; cells cell[0..ncell-1] by decreasing lag; Bhi = bhi), with the digits of the
   cells that are not given, and of bin[1], set to 0.  Storage rule: apply the first isometry g that brings the cell of the
   largest lag to a representative */
static inline long tbase(const Pat* q,const int* cell,int ncell,long bhi,int* gout){
    int g=GSEL[cell[0]]; long x=bhi*NR+REPI[cell[0]];
    for(int i=1;i<q->k;i++) x=x*NC+(i<ncell? PERM[g][cell[i]] : 0);
    if(q->mu>=1) x*=NB;
    *gout=g; return q->offT+x; }
static long OFF0, OFF1;              /* places of the empty state and of the states ({0}; m) */

enum { T_NEW, T_SINGLE, T_OLD, T_EMPTY };
typedef struct { int type; double cost; long base; const int* perm; const int* drow; long fcode; } Ch;
/* next state when the old members i1, i2 (or -1) leave; withnew: the new point stays (lag 0) */
static inline void nexts(const Pat* p,const int* cell,const int* bin,int i1,int i2,int withnew,Ch* c){
    int rc[MAXB], nrem=0, mask2= withnew? 1:0, mu2=0;
    for(int i=0;i<p->k;i++) if(i!=i1&&i!=i2){ int l=p->lag[i]+1; if(l>=DM){ fprintf(stderr,"lag too large\n"); exit(1); }
        if(nrem==0) mu2=l; rc[nrem++]=cell[i]; mask2|=1<<l; }
    if(nrem==0){ c->type= withnew? T_SINGLE : T_EMPTY; c->base=0; c->perm=NULL; return; }
    /* new bins: bin'[1] = bin of the new gap, bin'[j+1] = bin[j];  Bhi' = sum_{y=1..mu2-1} bin[y] NB^(y-1) */
    long bhi=0; for(int y=mu2-1;y>=1;y--) bhi=bhi*NB+bin[BUG==6? (y%p->mu)+1 : y];
    int g; c->base=tbase(&PT[mask2],rc,nrem,bhi,&g); c->perm=PERM[g]; c->type= withnew? T_NEW : T_OLD; }

/* left side of (6.1) at the state (p, cell, bin) for the table T, rounded up */
static inline double evalT(const Pat* p,const int* cell,const int* bin,const double* T){
    int k=p->k; int forced=(k>=1 && p->lag[0]+1==DM);
    Ch ch[1+MAXB*(MAXB+1)/2]; int nch=0;
    if(k<=B-1 && !forced){ Ch* c=&ch[nch++]; nexts(p,cell,bin,-1,-1,1,c); c->cost=0; }                       /* wait */
    for(int i=0;i<k;i++){ if(forced && i>0 && BUG!=4) break;
        for(int j=i+1;j<k;j++){ Ch* c=&ch[nch++];                                                          /* match two old ranks */
            int cnt[MAXNB]={0}; for(int y=p->lag[j]+1;y<=p->lag[i];y++) cnt[bin[BUG==1? p->mu+1-y : y]]++;
            c->cost=FT[(long)DIDX[cell[i]][cell[j]]*NMS+mscode(cnt)]; nexts(p,cell,bin,i,j,1,c); }
        { Ch* c=&ch[nch++];                                                                                /* match an old rank with the new one */
            int cnt[MAXNB]={0}; for(int y=1;y<=p->lag[i];y++) cnt[bin[y]]++;
            c->fcode=mscode(cnt); c->drow=DIDX[cell[i]]; c->cost=0; nexts(p,cell,bin,i,-1,0,c); } }
    double acc=0;
    for(int m=0;m<NC;m++) for(int b=0;b<NB;b++){ double h=INFINITY;
        for(int q=0;q<nch;q++){ const Ch* c=&ch[q]; double v;
            switch(c->type){
              case T_NEW:    v=c->cost+T[c->base+(long)c->perm[m]*NB+b]; break;
              case T_SINGLE: v=c->cost+T[OFF1+REPI[m]]; break;
              case T_OLD:    v=FT[(long)c->drow[m]*NMS+c->fcode+STEP[b]]+T[c->base+b]; break;
              default:       v=FT[(long)c->drow[m]*NMS+c->fcode+STEP[b]]+T[OFF0]; }
            if(v<h) h=v; }
        acc+=QP[b]*h; }
    return acc; }
/* the value h(s) of the stored table at a state of the full list */
static inline double hval(const Pat* p,const int* cell,const int* bin,const double* T){
    if(p->k==0) return T[OFF0];
    long bhi=0; for(int j=p->mu;j>=2;j--) bhi=bhi*NB+bin[j];
    int g; long x=tbase(p,cell,p->k,bhi,&g); if(p->mu>=1) x+=bin[1];
    return T[x]; }

int main(int argc,char** argv){
    if(argc<10){ fprintf(stderr,"usage: mcheck AN AD RHO B DM NLAT T ZT NB E_1 .. E_{NB-1} [tol [maxsweeps]]\n"); return 2; }
    fesetround(FE_UPWARD);
    if(getenv("BUG")){ BUG=atoi(getenv("BUG")); printf("DELIBERATE ERROR %d\n",BUG); }
    double an=atof(argv[1]), ad=atof(argv[2]); RHO=atoi(argv[3]); B=atoi(argv[4]); DM=atoi(argv[5]); NLAT=atoi(argv[6]); TT=atoi(argv[7]); ZT=atoi(argv[8]); NB=atoi(argv[9]);
    if(NB<1||NB>MAXNB||argc<10+NB-1){ fprintf(stderr,"bad number of bins, or bin edges missing\n"); return 2; }
    EDGE[0]=0; for(int b=1;b<NB;b++){ EDGE[b]=atoi(argv[9+b]); if(EDGE[b]<=EDGE[b-1]){ fprintf(stderr,"bin edges must increase\n"); return 2; } }
    double tol= argc>9+NB? atof(argv[9+NB]) : 1e-10; int maxsw= argc>10+NB? atoi(argv[10+NB]) : 300;
    if(RHO<1||RHO>3||B<1||B>MAXB||DM<1||DM>MAXDM||NLAT<1||NLAT>512||an!=floor(an)||ad!=floor(ad)||an<1||ad<1||an>1e6||ad>1e6){ fprintf(stderr,"bad parameters\n"); return 2; }
    NC=0; for(int m0=-RHO;m0<=RHO;m0++) for(int m1=-RHO;m1<=RHO;m1++) if(m0*m0+m0*m1+m1*m1<=RHO*RHO){ CM[NC][0]=m0; CM[NC][1]=m1; NC++; }
    if(NC!=3*RHO*RHO+3*RHO+1){ fprintf(stderr,"wrong number of cells\n"); return 1; }
    LAM=idiv(iv(an*an),iv(ad*ad));                                         /* lam = a^2 */
    W2=idiv(imul(imul(iv(2.0),isqrt(iv(3.0))),LAM),iv(9.0*NC));            /* w^2 = 2 sqrt(3) a^2 / (9 C) */
    printf("mcheck  a=%g/%g  cells %d  B=%d DM=%d  bins %d edges(x1/(T lam)):",an,ad,NC,B,DM,NB); for(int b=1;b<NB;b++) printf(" %d",EDGE[b]); printf("  T=%d\n",TT);
    double t0=omp_get_wtime();
    build_table();
    printf("table time %.1f s\n",omp_get_wtime()-t0); fflush(stdout);
    if(getenv("DUMPF")){ FILE* f=fopen(getenv("DUMPF"),"w"); fprintf(f,"%d %d %d %d\n",NC,NB,DM,ND);
        for(int c=0;c<NC;c++) fprintf(f,"%d %d ",CM[c][0],CM[c][1]); fprintf(f,"\n");
        for(int b=0;b<NB;b++) fprintf(f,"%.17g ",PBAR[b]); fprintf(f,"%.17g\n",QBAR);
        for(int i=0;i<ND;i++) for(long c=0;c<NMS;c++) if(!isnan(FT[(long)i*NMS+c])){ fprintf(f,"F %d %d",DL[i][0],DL[i][1]); long x=c; for(int b=0;b<NB;b++){ fprintf(f," %ld",x%MSB); x/=MSB; } fprintf(f," %.17g\n",FT[(long)i*NMS+c]); }
        fclose(f); }
    if(getenv("TABLEONLY")) return 0;
    build_sym(); build_patterns();
    OFF0=PT[0].offT; OFF1=PT[1].offT;
    printf("discrete states: %ld in %d patterns; table of h: %ld places (%d isometries, %d representatives, %.2f GB)\n",NFULL,NPAT,NTAB,NG,NR,NTAB*8.0/1e9);
    double* T=malloc(sizeof(double)*NTAB), *T2=malloc(sizeof(double)*NTAB); if(!T||!T2){ fprintf(stderr,"no memory\n"); return 1; }
    #pragma omp parallel for schedule(static)
    for(long i=0;i<NTAB;i++) T[i]=1.0;
    /* value iteration on the table (not part of the proof: any table h >= 0 will do).
       The number of waiting points changes its parity at every step, so the plain iteration h <- T h - const runs into a
       cycle of length two; the damped iteration h <- h + THETA (T h - h) - const has the same fixed points and converges */
    double THETA= getenv("THETA")? atof(getenv("THETA")) : 0.5;
    int sw;
    for(sw=1;sw<=maxsw;sw++){ double lo=INFINITY, hi=-INFINITY, tmin=INFINITY;
        #pragma omp parallel reduction(min:lo,tmin) reduction(max:hi)
        { fesetround(FE_UPWARD);
          for(int ip=0;ip<NPAT;ip++){ const Pat* p=&PT[PL[ip]];
            #pragma omp for schedule(static) nowait
            for(long i=0;i<p->cntT;i++){ int cell[MAXB], bin[MAXDM+1]; decode(p,i,0,cell,bin);
                double h=T[p->offT+i]; double t=evalT(p,cell,bin,T); double r=t-h; if(r<lo) lo=r; if(r>hi) hi=r;
                t=h+THETA*(t-h); T2[p->offT+i]=t; if(t<tmin) tmin=t; } } }
        double sh=tmin-1.0;
        #pragma omp parallel for schedule(static)
        for(long i=0;i<NTAB;i++) T[i]=T2[i]-sh;
        if(sw%5==0 || hi-lo<tol) { printf("sweep %d: residual in [%.12f, %.12f]  (%.0f s)\n",sw,lo,hi,omp_get_wtime()-t0); fflush(stdout); }
        if(hi-lo<tol) break; }
    free(T2);
    /* shift to min h = 0 (x - min >= 0 in every rounding mode) */
    { double mn=INFINITY;
      #pragma omp parallel for schedule(static) reduction(min:mn)
      for(long i=0;i<NTAB;i++) if(T[i]<mn) mn=T[i];
      #pragma omp parallel for schedule(static)
      for(long i=0;i<NTAB;i++) T[i]=T[i]-mn; }
    long bad=0; double hmax=0;
    #pragma omp parallel for schedule(static) reduction(+:bad) reduction(max:hmax)
    for(long i=0;i<NTAB;i++){ if(!(T[i]>=0) || !isfinite(T[i])) bad++; else if(T[i]>hmax) hmax=T[i]; }
    /* the certificate: the check (6.1) at EVERY discrete state, with the table fixed */
    double gst=-INFINITY, glo=INFINITY; long nst=0;
    #pragma omp parallel reduction(max:gst) reduction(min:glo) reduction(+:bad,nst)
    { fesetround(FE_UPWARD);
      for(int ip=0;ip<NPAT;ip++){ const Pat* p=&PT[PL[ip]];
        #pragma omp for schedule(static) nowait
        for(long i=0;i<p->cntF;i++){ int cell[MAXB], bin[MAXDM+1]; decode(p,i,1,cell,bin);
            double h=hval(p,cell,bin,T); double t=evalT(p,cell,bin,T); nst++;
            if(!isfinite(t) || !(h>=0)){ bad++; continue; }
            double r=t-h; if(r>gst) gst=r; double rl=dn_sub(t,h); if(rl<glo) glo=rl; } }
      check_round(); }
    check_round();
    printf("final pass: %ld states checked, residual in [%.12f, %.12f], largest h %.6f, bad entries %ld, threads in a wrong rounding mode %d, sweeps %d, time %.0f s\n",nst,glo,gst,hmax,bad,BADROUND,sw>maxsw?maxsw:sw,omp_get_wtime()-t0);
    if(bad||BADROUND||!isfinite(gst)||nst!=NFULL){ printf("NO BOUND\n"); return 1; }
    if(BUG){ printf("NOT A CERTIFICATE (deliberate error %d): value %.10f\n",BUG,gst); } else printf("CERTIFIED  g* <= %.10f\n",gst);
    return 0; }
