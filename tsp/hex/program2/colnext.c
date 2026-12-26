/* colnext.c -- colsym.c with a set of allowed states and storage by multisets (see "post-decision states"). FLOAT STAGE TOOL.
   colsym.c -- colcert.c with a storage rule for the table e (see below); otherwise unchanged.
   colcert.c -- second program for the column tour bound with a buffer rule, for columns whose cross-section is cut
   into equal parallelogram cells (squares, or rhombi of a hexagon).
   Written from the proof text (sections 1 to 6 of the buffer note, and the note on hexagonal columns).
   Rounding: the whole program runs in rounding mode UPWARD; lower ends are obtained by negation.

   usage: colcert GEOM LAMNUM LAMDEN B DM NLAT T ZT NB E_1 .. E_{NB-1} [tol [maxsweeps]]
     GEOM     s<G>  square cross-section cut into G x G squares;   h<G>  regular hexagon cut into 3 G^2 rhombi (G <= 3)
     lam = LAMNUM/LAMDEN   area of the cross-section
     B, DM    buffer size (>= 2) and largest lag
     NLAT     lattice of the two-point laws on a cell edge (power of two)
     T        height lattice: step 1/(T lam);   E_b  bin edges in units 1/(T lam) (integers, increasing)
     ZT       the last bin is cut ZT lattice steps above its edge
   env DUMPF=file  write the table Fbar;  env DUMPE=file  write the final table e (small settings only)
   env BUG=1..5    deliberate errors (tests); the program then prints no bound

   STORAGE RULE (new in colsym.c).  The proof allows any table e >= 0 on the post-decision states.  Here
   e(p) = E[g_p . p], where g_p is the first map (in a fixed list of maps of the set of cells onto itself) that brings the
   pair (cell of the oldest member, cell of the second oldest member) of p to the smallest pair that the maps reach from
   it, and g_p is applied to all cells of p.  E is stored only for the states whose pair is such a smallest pair.  (B >= 3.)  The check is made at EVERY post-decision state.  The proof does
   not use that the maps are symmetries of the cross-section; that they are is the reason why the choice loses nothing.
   env NOSYM=1     list of maps = identity only (then the program does what colcert.c does)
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
static int BUG=0;                    /* env BUG=1..5: deliberate errors for the tests; then no bound is printed */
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
    /* upper end from y.lo with an even number of terms after 1 (sum ends with a + term), lower end from y.hi (ends with a - term) */
    I r;
    { double yl=y.lo; /* upper bound of sum_{k=0}^{12} (-yl)^k/k! : pair terms (t_{2m} - t_{2m+1}) >= 0 */
      double s=0; double tlo=1.0, thi=1.0;                 /* t_k in [tlo, thi] */
      for(int k=0;k<=12;k++){ if(k%2==0) s=s+thi; else s=s-tlo;       /* upward: s is an upper bound */
          thi=thi*yl/(k+1); tlo=dn_div(dn_mul(tlo,yl),(double)(k+1)); }
      r.hi=s; }
    { double yh=y.hi; double s=0; double tlo=1.0, thi=1.0;            /* lower bound of sum_{k=0}^{13} */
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
#define MAXC 32
#define MAXNB 5
#define MAXB 6
#define MAXDM 8
static int NC, NB, B, DM, NLAT, TT, ZT, EDGE[MAXNB+1];
static int QF;                       /* quadratic form of the lattice: |i u1 + j u2|^2 = i^2 + QF i j + j^2 (0 square, 1 hexagonal) */
static int CO[MAXC][2], CE1[MAXC][2], CE2[MAXC][2];     /* cell: origin and the two edge vectors, in lattice coordinates (unit: one cell edge) */
static I LAM, W2;                    /* area of the cross-section; square of the cell edge */
static I PB[MAXNB];                  /* bin probabilities */
static double QBAR, PBAR[MAXNB];

/* ---------- table Fbar ---------- */
static int MSB;                      /* radix of the multiset code: DM + 2 */
static long NMS;                     /* MSB^NB */
static double *FT;                   /* FT[(cA*NC + cB)*NMS + code] */
static inline long mscode(const int* cnt){ long c=0; for(int b=NB-1;b>=0;b--) c=c*MSB+cnt[b]; return c; }

static void build_table(void){
    /* height lattice laws of the single bins (weights are upper bounds), in units 1/(T lam) */
    I tau=idiv(iv(1.0),iv((double)TT));                    /* lattice step of lam*z */
    I ex=iexpm(tau);                                      /* e^{-tau} */
    I one=iv(1.0);
    I th1; { I a=isub(one,imul(ex,iadd(one,tau))); if(a.lo<0) a.lo=0; th1=idiv(a,tau); }
    I th0; { I a=isub(isub(one,ex),th1); if(a.lo<0) a.lo=0; th0=a; }
    int len[MAXNB]; double* wb[MAXNB]; double eps[MAXNB];
    for(int b=0;b<NB;b++){
        int k0=EDGE[b], k1= (b<NB-1)? EDGE[b+1] : EDGE[b]+ZT;
        I e0=iexpm(idiv(iv((double)k0),iv((double)TT)));
        if(b<NB-1){ I e1=iexpm(idiv(iv((double)k1),iv((double)TT))); PB[b]=isub(e0,e1); } else PB[b]=e0;
        if(!(PB[b].lo>0)){ fprintf(stderr,"bin probability not positive\n"); exit(1); }
        PBAR[b]=PB[b].hi;
        len[b]=k1-k0+1; wb[b]=calloc(len[b],sizeof(double));
        I ek=e0;                                           /* e^{-k tau} for k = k0, k0+1, ... (interval, by repeated product) */
        for(int k=k0;k<k1;k++){ if(BUG==5){ wb[b][k-k0]+= (ek.hi*(th0.hi+th1.hi))/PB[b].lo; ek=imul(ek,ex); continue; }
            wb[b][k-k0]+= (ek.hi*th0.hi)/PB[b].lo; wb[b][k-k0+1]+= (ek.hi*th1.hi)/PB[b].lo; ek=imul(ek,ex); }
        eps[b]=0;
        if(b==NB-1){ wb[b][k1-k0]+= ek.hi/PB[b].lo; eps[b]= (ek.hi/PB[b].lo)/LAM.lo; } }
    /* lateral lattice: delta^2 = W2 / NLAT^2 */
    I d2=idiv(W2,iv((double)NLAT*NLAT));
    /* needed values m of the quadratic form */
    int R=0; for(int c=0;c<NC;c++) for(int k=0;k<2;k++){ int v=abs(CO[c][k])+2; if(v>R) R=v; }
    int S=(2*R+4)*NLAT;                                    /* lattice coordinates of a difference lie in [-S, S] */
    long MM=(long)3*S*S+1; char* need=calloc(MM,1);
    /* lateral law of each ordered pair of cells: weights on the lattice */
    int side=2*S+1; double* lat=malloc(sizeof(double)*side*side); double* tmp=malloc(sizeof(double)*side*side);
    double om_end=1.0/(2.0*NLAT), om_in=1.0/NLAT; if(BUG==3) om_in=om_end;          /* exact (NLAT is a power of two) */
    double** LW=malloc(sizeof(double*)*NC*NC); int (*BOX)[4]=malloc(sizeof(int[4])*NC*NC);
    for(int A=0;A<NC;A++) for(int Bc=0;Bc<NC;Bc++){
        memset(lat,0,sizeof(double)*side*side);
        int ox=(CO[A][0]-CO[Bc][0])*NLAT, oy=(CO[A][1]-CO[Bc][1])*NLAT; lat[(ox+S)*side+(oy+S)]=1.0;
        int dir[4][2]={{CE1[A][0],CE1[A][1]},{CE2[A][0],CE2[A][1]},{-CE1[Bc][0],-CE1[Bc][1]},{-CE2[Bc][0],-CE2[Bc][1]}};
        for(int q=0;q<4;q++){ memset(tmp,0,sizeof(double)*side*side);
            for(int x=0;x<side;x++) for(int y=0;y<side;y++){ double v=lat[x*side+y]; if(v==0) continue;
                for(int i=0;i<=NLAT;i++){ int xx=x+i*dir[q][0], yy=y+i*dir[q][1];
                    if(xx<0||xx>=side||yy<0||yy>=side){ fprintf(stderr,"lattice box too small\n"); exit(1); }
                    tmp[xx*side+yy]+= v*((i==0||i==NLAT)? om_end : om_in); } }
            double* t=lat; lat=tmp; tmp=t; }
        int x0=side,x1=-1,y0=side,y1=-1; for(int x=0;x<side;x++) for(int y=0;y<side;y++) if(lat[x*side+y]>0){ if(x<x0)x0=x; if(x>x1)x1=x; if(y<y0)y0=y; if(y>y1)y1=y; }
        int bw=x1-x0+1, bh=y1-y0+1; double* keep=malloc(sizeof(double)*bw*bh);
        for(int x=x0;x<=x1;x++) for(int y=y0;y<=y1;y++){ double v=lat[x*side+y]; keep[(x-x0)*bh+(y-y0)]=v;
            if(v>0){ long i=x-S, j=y-S; long m=i*i+QF*i*j+j*j; if(m<0||m>=MM){ fprintf(stderr,"m out of range\n"); exit(1); } need[m]=1; } }
        LW[A*NC+Bc]=keep; BOX[A*NC+Bc][0]=x0-S; BOX[A*NC+Bc][1]=y0-S; BOX[A*NC+Bc][2]=bw; BOX[A*NC+Bc][3]=bh; }
    long nm=0; long* mlist=malloc(sizeof(long)*MM); int* mpos=malloc(sizeof(int)*MM);
    for(long m=0;m<MM;m++) if(need[m]){ mpos[m]=(int)nm; mlist[nm++]=m; } else mpos[m]=-1;
    double* r2=malloc(sizeof(double)*nm); for(long i=0;i<nm;i++) r2[i]=(double)mlist[i]*d2.hi;      /* upper bound of the squared lateral distance */
    /* multisets of bins by depth-first search; law of the sum by convolution; H(m) for all needed m; then the table */
    MSB=DM+2; NMS=1; for(int b=0;b<NB;b++) NMS*=MSB;
    FT=malloc(sizeof(double)*NC*NC*NMS); for(long i=0;i<(long)NC*NC*NMS;i++) FT[i]=NAN;
    /* list of multisets with 1 <= size <= DM+1 */
    long nms=0; int (*MS)[MAXNB]=malloc(sizeof(int[MAXNB])*NMS);
    for(long c=0;c<NMS;c++){ int cnt[MAXNB]; long x=c; int tot=0; for(int b=0;b<NB;b++){ cnt[b]=x%MSB; x/=MSB; tot+=cnt[b]; }
        if(tot>=1 && tot<=DM+1){ for(int b=0;b<NB;b++) MS[nms][b]=cnt[b]; nms++; } }
    double zs=1.0/((double)TT*LAM.lo);                     /* upper bound of the height lattice step 1/(T lam) */
    #pragma omp parallel
    { fesetround(FE_UPWARD);
      double* H=malloc(sizeof(double)*nm);
      #pragma omp for schedule(dynamic,1)
      for(long q=0;q<nms;q++){ int* cnt=MS[q];
          /* convolution */
          int L=1; long off=0; double* P=malloc(sizeof(double)); P[0]=1.0; double epsum=0;
          for(int b=0;b<NB;b++) for(int r=0;r<cnt[b];r++){ int L2=L+len[b]-1; double* Q=calloc(L2,sizeof(double));
              for(int i=0;i<L;i++){ double v=P[i]; if(v==0) continue; for(int k=0;k<len[b];k++) Q[i+k]+=v*wb[b][k]; }
              free(P); P=Q; L=L2; off+=EDGE[b]; epsum+=eps[b]; }
          for(long i=0;i<nm;i++){ double s=0; double rr=r2[i];
              for(int k=0;k<L;k++){ double z=(double)(off+k)*zs; s+=P[k]*sqrt(rr+z*z); }
              H[i]=s; }
          free(P);
          long code=mscode(cnt);
          for(int ab=0;ab<NC*NC;ab++){ double* w=LW[ab]; int x0=BOX[ab][0], y0=BOX[ab][1], bw=BOX[ab][2], bh=BOX[ab][3]; double s=0;
              for(int x=0;x<bw;x++) for(int y=0;y<bh;y++){ double v=w[x*bh+y]; if(v==0) continue; long i=x+x0, j=y+y0; s+=v*H[mpos[i*i+QF*i*j+j*j]]; }
              FT[(long)ab*NMS+code]=s+epsum; }
      }
      check_round(); free(H); }
    QBAR=1.0/NC;
    printf("table: %ld multisets, %ld lattice radii, lateral lattice %d, height step 1/(%d lam), last bin cut at +%d steps\n",nms,nm,NLAT,TT,ZT);
    printf("bins:"); for(int b=0;b<NB;b++) printf(" p_%d in [%.17g, %.17g]",b,PB[b].lo,PB[b].hi); printf("\n");
}

/* ---------- post-decision states ---------- */
/* a pattern: the set M of the lags of the B members (current point and the B-1 buffered points; 0 in M), and the lag of the
   current point; buffered points have lag <= DM-1.
   A word of a pattern: the bins b[0..Lmax-1], b[j] = bin of the gap between the ranks of lag j+1 and lag j; number sum b[j] NB^j.
   ALLOWED SET (new in colnext.c).  A set A0 of (pattern, word) is given by the options below.  K = the largest subset of A0
   in which every state has, for every bin of the next gap, a choice whose next state is in K again (states without such a
   choice are removed until nothing changes).  A = the states of K that can be reached from the start states.  The rule may
   only take choices whose next state lies in A.  The table e and the check live on A.
   STORAGE BY MULTISETS (LUMP=1).  The stretches of a word are the runs of positions between two neighbouring lags of M.
   e is read at the word whose bins are sorted inside every stretch.  A choice of e only. */
#include <limits.h>
#include <fcntl.h>
#include <unistd.h>
#include <sys/mman.h>

typedef struct { int mask, cur; int lag[MAXB]; int icur; int Lmax, lold, lsec; long off; long nw, ncl; int nW; int *WR, *REPW, *AW; char *ok; } Pat;
static Pat* PT; static int NPAT; static int PIDX[1<<(MAXDM+1)][MAXDM+1];
static long NPOST, NFULL; static long POWC[MAXB+1], POWB[MAXDM+2];
static int NG, PERM[12][MAXC], GSEL[MAXC][MAXC], REPI[MAXC][MAXC], REPCELL[MAXC*MAXC][2], NR;     /* NR = number of smallest pairs */
static float* E;
static int WTB[MAXNB], SBC[MAXDM+2], SECC[MAXDM+2], LUMP=0;
static const char* ALLOWF=NULL; static int BASEL=-1;     /* ALLOW=file: A0 = the listed (mask, cur, sorted word), and all words of patterns whose oldest buffered lag is <= BASE */
static long CSP, CSF;                /* cell tuples of a word: places (NR C^(B-2)) and states (C^B) */

static int next_mask(const Pat* p){ int m2=1; for(int k=0;k<B;k++) if(k!=p->icur) m2|=1<<(p->lag[k]+1); return m2; }
static int canon(const Pat* p,int word){ int b[MAXDM+1]; int x=word; for(int j=0;j<p->Lmax;j++){ b[j]=x%NB; x/=NB; }
    for(int k=0;k+1<B;k++){ int hi=p->lag[k], lo=p->lag[k+1];               /* stretch: positions lo .. hi-1 */
        for(int a=lo+1;a<hi;a++){ int v=b[a], c=a-1; while(c>=lo && b[c]>v){ b[c+1]=b[c]; c--; } b[c+1]=v; } }
    int w=0; for(int j=p->Lmax-1;j>=0;j--) w=w*NB+b[j]; return w; }
static void build_patterns(void){
    POWC[0]=1; for(int i=1;i<=MAXB;i++) POWC[i]=POWC[i-1]*NC; POWB[0]=1; for(int i=1;i<=MAXDM+1;i++) POWB[i]=POWB[i-1]*NB;
    for(int m=0;m<(1<<(MAXDM+1));m++) for(int c=0;c<=MAXDM;c++) PIDX[m][c]=-1;
    NPAT=0; PT=malloc(sizeof(Pat)*(1<<(DM+1))*(DM+1)); NPOST=0; NFULL=0;
    for(int mask=1;mask<(1<<(DM+1));mask+=2){ if(__builtin_popcount(mask)!=B) continue;
        for(int cur=0;cur<=DM;cur++){ if(!((mask>>cur)&1)) continue; if(((mask>>DM)&1) && cur!=DM) continue;
            Pat p; p.mask=mask; p.cur=cur; int k=0; for(int l=DM;l>=0;l--) if((mask>>l)&1){ if(l==cur) p.icur=k; p.lag[k++]=l; }
            p.Lmax=p.lag[0]; p.lold= p.icur==0? p.lag[1] : p.lag[0]; p.lsec= p.icur<=1? p.lag[2] : p.lag[1];      /* oldest and second oldest buffered */
            p.nW=(int)POWB[p.Lmax]; p.WR=malloc(sizeof(int)*p.nW); p.ok=malloc(p.nW); p.REPW=NULL; p.AW=NULL; p.nw=p.ncl=0; p.off=0;
            PIDX[mask][cur]=NPAT; PT[NPAT++]=p; } }
    /* A0 */
    for(int ip=0;ip<NPAT;ip++){ Pat* p=&PT[ip];
        for(int w=0;w<p->nW;w++){ int x=w, wt=0; for(int j=0;j<p->lold;j++){ wt+=WTB[x%NB]; x/=NB; }
            p->ok[w]= (wt<=SBC[p->lold]) && (p->lsec<=SECC[p->lold]); } }
    if(ALLOWF){ if(!LUMP){ fprintf(stderr,"ALLOW needs LUMP=1\n"); exit(1); }
        char** in=malloc(sizeof(char*)*NPAT); for(int ip=0;ip<NPAT;ip++) in[ip]=calloc(PT[ip].nW,1);
        FILE* f=fopen(ALLOWF,"r"); if(!f){ fprintf(stderr,"cannot read %s\n",ALLOWF); exit(1); } int m,c,w; long nl=0;
        while(fscanf(f,"%d %d %d",&m,&c,&w)==3){ if(m<0||m>=(1<<(DM+1))||c<0||c>DM||PIDX[m][c]<0){ fprintf(stderr,"bad line in %s\n",ALLOWF); exit(1); }
            Pat* p=&PT[PIDX[m][c]]; if(w<0||w>=p->nW||canon(p,w)!=w){ fprintf(stderr,"bad word in %s\n",ALLOWF); exit(1); } in[PIDX[m][c]][w]=1; nl++; }
        fclose(f);
        for(int ip=0;ip<NPAT;ip++){ Pat* p=&PT[ip]; for(int w=0;w<p->nW;w++) p->ok[w]= p->ok[w] && (p->lold<=BASEL || in[ip][canon(p,w)]); free(in[ip]); } free(in);
        printf("allowed list %s: %ld lines; all words kept for oldest buffered lag <= %d\n",ALLOWF,nl,BASEL); }
    /* K: remove states without an allowed choice for some bin of the next gap */
    for(int ch=1;ch;){ ch=0;
        for(int ip=0;ip<NPAT;ip++){ Pat* p=&PT[ip]; int m2=next_mask(p), Lm2=p->lold+1;
            for(int w=0;w<p->nW;w++){ if(!p->ok[w]) continue; int good=1;
                for(int bn=0;bn<NB && good;bn++){ int w2=bn+NB*(int)(w%POWB[Lm2-1]), f=0;
                    for(int u=0;u<=DM && !f;u++) if((m2>>u)&1){ int q=PIDX[m2][u]; if(q>=0 && PT[q].ok[w2]) f=1; }
                    if(!f) good=0; }
                if(!good){ p->ok[w]=0; ch=1; } } } }
    /* A: the states of K that can be reached from the start states (lags B-1 .. 0, any current member, any word).
       With LUMP, together with a reached word all words with the same sorted word are taken (K is a union of such classes,
       because A0 is one and the next states of two words of a class lie in one class).  A is closed under allowed choices. */
    { char** re=malloc(sizeof(char*)*NPAT); long tot=0; int** CAN=malloc(sizeof(int*)*NPAT); int** ORD=malloc(sizeof(int*)*NPAT); int** FST=malloc(sizeof(int*)*NPAT);
      for(int ip=0;ip<NPAT;ip++){ Pat* p=&PT[ip]; re[ip]=calloc(p->nW,1); tot+=p->nW; CAN[ip]=malloc(sizeof(int)*p->nW); ORD[ip]=malloc(sizeof(int)*p->nW); FST[ip]=malloc(sizeof(int)*(p->nW+1));
          for(int w=0;w<p->nW;w++) CAN[ip][w]= LUMP? canon(p,w) : w;
          int* c=calloc(p->nW+1,sizeof(int)); for(int w=0;w<p->nW;w++) c[CAN[ip][w]+1]++; for(int w=0;w<p->nW;w++) c[w+1]+=c[w];
          memcpy(FST[ip],c,sizeof(int)*(p->nW+1)); for(int w=0;w<p->nW;w++) ORD[ip][c[CAN[ip][w]]++]=w; free(c);
          for(int w=0;w<p->nW;w++) if(p->ok[w]!=p->ok[CAN[ip][w]]){ fprintf(stderr,"K is not a union of classes\n"); exit(1); } }
      int (*st)[2]=malloc(sizeof(int[2])*(tot+1)); long ns=0; int m0=(1<<B)-1;
      /* start (H3): current rank 1, buffer {2..B}, newest rank B: members with lags B-1..0, the current one is the oldest; any word */
      for(int w=0;w<(int)POWB[B-1];w++){ int q=PIDX[m0][B-1]; if(q<0 || !PT[q].ok[w]){ fprintf(stderr,"a start state is not allowed\n"); exit(1); }
          int cw=CAN[q][w]; if(!re[q][cw]){ re[q][cw]=1; st[ns][0]=q; st[ns][1]=cw; ns++; } }
      while(ns>0){ ns--; int ip=st[ns][0], cw0=st[ns][1]; Pat* p=&PT[ip]; int m2=next_mask(p), Lm2=p->lold+1;
          for(int t=FST[ip][cw0];t<FST[ip][cw0+1];t++){ int w=ORD[ip][t];
          for(int bn=0;bn<NB;bn++){ int w2=bn+NB*(int)(w%POWB[Lm2-1]);
              for(int u=0;u<=DM;u++) if((m2>>u)&1){ int q=PIDX[m2][u]; if(q>=0 && PT[q].ok[w2]){ int cw=CAN[q][w2]; if(!re[q][cw]){ re[q][cw]=1; st[ns][0]=q; st[ns][1]=cw; ns++; } } } } } }
      for(int ip=0;ip<NPAT;ip++){ Pat* p=&PT[ip]; for(int w=0;w<p->nW;w++) p->ok[w]= p->ok[w] && re[ip][CAN[ip][w]]; free(re[ip]); free(CAN[ip]); free(ORD[ip]); free(FST[ip]); }
      free(re); free(st); free(CAN); free(ORD); free(FST); }
    /* every state of A has, for every bin of the next gap, a choice that stays in A (checked again here) */
    for(int ip=0;ip<NPAT;ip++){ Pat* p=&PT[ip]; int m2=next_mask(p), Lm2=p->lold+1;
        for(int w=0;w<p->nW;w++){ if(!p->ok[w]) continue;
            for(int bn=0;bn<NB;bn++){ int w2=bn+NB*(int)(w%POWB[Lm2-1]), f=0;
                for(int u=0;u<=DM;u++) if((m2>>u)&1){ int q=PIDX[m2][u]; if(q>=0 && PT[q].ok[w2]) f=1; }
                if(!f){ fprintf(stderr,"a state of A has no allowed choice\n"); exit(1); } } } }
    /* ranks of the words (classes when LUMP) */
    CSP=NR*POWC[B-3]*NC; CSF=POWC[B];
    for(int ip=0;ip<NPAT;ip++){ Pat* p=&PT[ip]; long nw=0, ncl=0;
        for(int w=0;w<p->nW;w++){ p->WR[w]=-1; if(p->ok[w]){ nw++; int cw= LUMP? canon(p,w) : w; if(!p->ok[cw]){ fprintf(stderr,"sorted word not allowed\n"); exit(1); } if(cw==w) ncl++; } }
        p->nw=nw; p->ncl=ncl; p->AW=malloc(sizeof(int)*(nw+1)); p->REPW=malloc(sizeof(int)*(ncl+1)); nw=0; ncl=0;
        for(int w=0;w<p->nW;w++) if(p->ok[w]){ p->AW[nw++]=w; int cw= LUMP? canon(p,w) : w; if(cw==w){ p->WR[w]=(int)ncl; p->REPW[ncl++]=w; } }
        for(int w=0;w<p->nW;w++) if(p->ok[w]){ int cw= LUMP? canon(p,w) : w; p->WR[w]=p->WR[cw]; }
        p->off=NPOST; NPOST+=p->ncl*CSP; NFULL+=p->nw*CSF; }
}
/* place of a state inside a pattern: (rank of the word * NR * NC^(B-3) + cells of the members with lag > 0, oldest first, the two
   oldest together as the index of their smallest pair) * NC + cell of the lag-0 member */

/* test hook: for one new point (bin TRbn, cell TRcn) eval_post notes the places of the table it reads, one for each allowed choice */
static __thread int TRon=0, TRbn, TRcn, TRn, TRk[MAXB+1]; static __thread long TRidx[MAXB+1];
/* one evaluation of  T(p) = sum_d qbar pbar_b h(p.d),  h(s) = min over allowed u of [ Fbar(s,u) + e(p(s,u)) ]  (rounded up) */
static inline double eval_post(const Pat* p,int word,const int* cell,long* self){
    int b[MAXDM+1]; { int x=word; for(int j=0;j<p->Lmax;j++){ b[j]=x%NB; x/=NB; } }
    int ic=p->icur, lu=p->cur, cc=cell[ic];
    /* the other members, oldest first, with the lags after the shift */
    int nl[MAXB], ncell[MAXB], no=0, m2=1; for(int k=0;k<B;k++) if(k!=ic){ nl[no]=p->lag[k]+1; ncell[no]=cell[k]; m2|=1<<nl[no]; no++; }
    int Lm2=nl[0];                                         /* largest lag of the next post-decision state (B >= 2) */
    long wh=(long)(word%POWB[Lm2-1])*NB;                   /* the next word is wh + (bin of the new gap) */
    if(BUG==7 && Lm2>=3) wh=(long)(word%POWB[Lm2-2])*NB;     /* deliberate error: the oldest kept bin is dropped */
    const int* pg=PERM[BUG==6? 0 : GSEL[ncell[0]][ncell[1]]];             /* storage rule for the next states: their two oldest members are ncell[0], ncell[1] */
    long cr=REPI[ncell[0]][ncell[1]]; for(int k=2;k<no;k++) cr=cr*NC+pg[ncell[k]];
    { /* the place of the state itself */
      const int* ps=PERM[GSEL[cell[0]][cell[1]]]; long c0=REPI[cell[0]][cell[1]]; for(int k=2;k<B-1;k++) c0=c0*NC+ps[cell[k]];
      int rk=p->WR[word]; *self= rk<0? -1 : p->off+(((long)rk*NR*POWC[B-3]+c0)*NC+ps[cell[B-1]]); }
    /* choices: an old buffered point k (cost does not depend on the new point), or the new point */
    double cost[MAXB]; const Pat* Pu[MAXB]; int ko[MAXB]; int nu=0;
    for(int k=0;k<no;k++){ int q=PIDX[m2][nl[k]]; if(q<0) continue;
        int la=lu, lb=nl[k]-1; int lo= la<lb? la:lb, hi= la<lb? lb:la; int cnt[MAXNB]={0}; for(int j=lo;j<hi;j++) cnt[b[BUG==1? p->Lmax-1-j : j]]++;
        cost[nu]=FT[((long)cc*NC+ncell[k])*NMS+mscode(cnt)]; Pu[nu]=&PT[q]; ko[nu]=k; nu++; }
    const Pat* Pn= PIDX[m2][0]>=0? &PT[PIDX[m2][0]] : NULL; const double* Fn=FT+(long)cc*NC*NMS; long cbase=0, step[MAXNB];
    { int cnt[MAXNB]={0}; for(int j=0;j<lu;j++) cnt[b[j]]++; cbase=mscode(cnt); long s=1; for(int bb=0;bb<NB;bb++){ step[bb]=s; s*=MSB; } }
    double acc=0;
    for(int bn=0;bn<NB;bn++){ const float* Eu[MAXB]; double cu[MAXB]; int n2=0; const float* En=NULL;
        int kk[MAXB];
        for(int k=0;k<nu;k++){ int rk=Pu[k]->WR[wh+bn]; if(rk<0) continue; Eu[n2]=E+Pu[k]->off+((long)rk*NR*POWC[B-3]+cr)*NC; cu[n2]=cost[k]; kk[n2]=ko[k]; n2++; }
        if(Pn){ int rk=Pn->WR[wh+bn]; if(rk>=0) En=E+Pn->off+((long)rk*NR*POWC[B-3]+cr)*NC; }
        if(TRon && bn==TRbn){ int o=pg[TRcn]; TRn=0; for(int k=0;k<n2;k++){ TRidx[TRn]=(Eu[k]+o)-E; TRk[TRn]=kk[k]; TRn++; } if(En){ TRidx[TRn]=(En+o)-E; TRk[TRn]=-1; TRn++; } }
        double w8=QBAR*PBAR[BUG==2? NB-1-bn : bn]; const double* Fb=Fn+cbase+step[bn];
        for(int cn=0;cn<NC;cn++){ int o=pg[cn]; double h=INFINITY;
            for(int k=0;k<n2;k++){ double v=cu[k]+(double)Eu[k][o]; if(v<h) h=v; }
            if(En){ double v=Fb[(long)cn*NMS]+(double)En[o]; if(v<h) h=v; }
            acc+= w8*h; } }
    return acc; }
/* one step of the rule that takes a minimising choice (float table E): from the post-decision state (p, word, cell) and the new point
   (cell cn, bin bn) to the next post-decision state.  Used only to count how often the words occur (SIM). */
static const Pat* sim_step(const Pat* p,int* word,int* cell,int cn,int bn,double* paid){
    int b[MAXDM+1]; { int x=*word; for(int j=0;j<p->Lmax;j++){ b[j]=x%NB; x/=NB; } }
    int ic=p->icur, lu=p->cur, cc=cell[ic];
    int nl[MAXB], ncell[MAXB+1], no=0, m2=1; for(int k=0;k<B;k++) if(k!=ic){ nl[no]=p->lag[k]+1; ncell[no]=cell[k]; m2|=1<<nl[no]; no++; }
    int Lm2=nl[0]; int w2=(int)(*word%POWB[Lm2-1])*NB+bn;
    const int* pg=PERM[GSEL[ncell[0]][ncell[1]]]; long cr=REPI[ncell[0]][ncell[1]]; for(int k=2;k<no;k++) cr=cr*NC+pg[ncell[k]];
    double best=INFINITY, bc=0; int bq=-1;
    for(int k=0;k<no;k++){ int q=PIDX[m2][nl[k]]; if(q<0) continue; int rk=PT[q].WR[w2]; if(rk<0) continue;
        int la=lu, lb=nl[k]-1; int lo= la<lb? la:lb, hi= la<lb? lb:la; int cnt[MAXNB]={0}; for(int j=lo;j<hi;j++) cnt[b[j]]++;
        double c=FT[((long)cc*NC+ncell[k])*NMS+mscode(cnt)], v=c+(double)E[PT[q].off+((long)rk*NR*POWC[B-3]+cr)*NC+pg[cn]]; if(v<best){ best=v; bq=q; bc=c; } }
    { int q=PIDX[m2][0]; if(q>=0 && PT[q].WR[w2]>=0){ int cnt[MAXNB]={0}; for(int j=0;j<lu;j++) cnt[b[j]]++; cnt[bn]++;
        double c=FT[((long)cc*NC+cn)*NMS+mscode(cnt)], v=c+(double)E[PT[q].off+((long)PT[q].WR[w2]*NR*POWC[B-3]+cr)*NC+pg[cn]]; if(v<best){ best=v; bq=q; bc=c; } } }
    *paid+=bc;
    if(bq<0){ fprintf(stderr,"SIM: no allowed choice\n"); exit(1); }
    ncell[no]=cn; for(int k=0;k<B;k++) cell[k]=ncell[k]; *word=w2; return &PT[bq]; }
static inline void dec_place(const Pat* p,long i,int* word,int* cell){
    long x=i; cell[B-1]=x%NC; x/=NC; for(int k=B-2;k>=2;k--){ cell[k]=x%NC; x/=NC; }
    int f=x%NR; x/=NR; cell[0]=REPCELL[f][0]; cell[1]=REPCELL[f][1]; *word=p->REPW[x]; }
static inline void dec_state(const Pat* p,long i,int* word,int* cell){
    long x=i; for(int k=B-1;k>=0;k--){ cell[k]=x%NC; x/=NC; } *word=p->AW[x]; }

/* INDEX TEST.  eval_post reads e of the next state at a place that it computes from the old state.  Here the next state is
   built member by member, eval_post is called on it, and the place it reports for the state itself must be the place read before. */
static long index_test(long ntest,long* nlook){ long bad=0, look=0; unsigned long long x=0x9E3779B97F4A7C15ULL;
    for(long t=0;t<ntest;t++){ const Pat* p; do{ x^=x<<13; x^=x>>7; x^=x<<17; p=&PT[(x>>20)%NPAT]; } while(p->nw==0);
        x^=x<<13; x^=x>>7; x^=x<<17; int word=p->AW[(x>>20)%p->nw]; int cell[MAXB+1]; for(int k=0;k<B;k++){ x^=x<<13; x^=x>>7; x^=x<<17; cell[k]=(int)((x>>20)%NC); }
        x^=x<<13; x^=x>>7; x^=x<<17; int cn=(int)((x>>20)%NC); x^=x<<13; x^=x>>7; x^=x<<17; int bn=(int)((x>>20)%NB);
        long self; TRon=1; TRbn=bn; TRcn=cn; double tv=eval_post(p,word,cell,&self); TRon=0; if(!isfinite(tv)) bad++;
        int n=TRn, tk[MAXB+1]; long ti[MAXB+1]; for(int k=0;k<n;k++){ tk[k]=TRk[k]; ti[k]=TRidx[k]; }
        if(n==0) bad++;                                     /* an allowed state without an allowed choice */
        int nl[MAXB], nc[MAXB+1], no=0, m2=1; for(int k=0;k<B;k++) if(k!=p->icur){ nl[no]=p->lag[k]+1; nc[no]=cell[k]; m2|=1<<nl[no]; no++; }
        nc[no]=cn; int w2=(int)(word%POWB[nl[0]-1])*NB+bn;
        for(int k=0;k<n;k++){ int q=PIDX[m2][ tk[k]>=0? nl[tk[k]] : 0 ]; look++; if(q<0 || PT[q].WR[w2]<0 || !PT[q].ok[w2]){ bad++; continue; }
            long self2; eval_post(&PT[q],w2,nc,&self2); if(self2!=ti[k]) bad++; } }
    *nlook=look; return bad; }
static unsigned long long mix64(unsigned long long z){ z+=0x9E3779B97F4A7C15ULL; z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL; z=(z^(z>>27))*0x94D049BB133111EBULL; return z^(z>>31); }

int main(int argc,char** argv){
    if(argc<10){ fprintf(stderr,"usage: colcert GEOM LAMNUM LAMDEN B DM NLAT T ZT NB E_1 .. E_{NB-1} [tol [maxsweeps]]\n"); return 2; }
    fesetround(FE_UPWARD);
    if(getenv("BUG")){ BUG=atoi(getenv("BUG")); printf("DELIBERATE ERROR %d\n",BUG); }
    const char* geom=argv[1]; double ln=atof(argv[2]), ld=atof(argv[3]); B=atoi(argv[4]); DM=atoi(argv[5]); NLAT=atoi(argv[6]); TT=atoi(argv[7]); ZT=atoi(argv[8]); NB=atoi(argv[9]);
    if(argc<10+NB-1){ fprintf(stderr,"bin edges missing\n"); return 2; }
    EDGE[0]=0; for(int b=1;b<NB;b++){ EDGE[b]=atoi(argv[9+b]); if(EDGE[b]<=EDGE[b-1]){ fprintf(stderr,"bin edges must increase\n"); return 2; } }
    double tol= argc>9+NB? atof(argv[9+NB]) : 1e-6; int maxsw= argc>10+NB? atoi(argv[10+NB]) : 400;
    if(B<2||B>MAXB||DM<B||DM>MAXDM||NB<1||NB>MAXNB||(NLAT&(NLAT-1))||NLAT<1){ fprintf(stderr,"bad parameters\n"); return 2; }
    LAM=idiv(iv(ln),iv(ld));
    if(geom[0]=='s'){ int G=atoi(geom+1); if(G<1||G*G>MAXC) return 2; NC=G*G; QF=0;
        for(int i=0;i<G;i++) for(int j=0;j<G;j++){ int c=i*G+j; CO[c][0]=i; CO[c][1]=j; CE1[c][0]=1; CE1[c][1]=0; CE2[c][0]=0; CE2[c][1]=1; }
        W2=idiv(LAM,iv((double)NC)); }                     /* cell edge^2 = lam / G^2 */
    else if(geom[0]=='h'){ int G= geom[1]? atoi(geom+1) : 2; if(G<1||3*G*G>MAXC) return 2; NC=3*G*G; QF=1;
        /* lattice basis u1 = e_0 and u2 = -e_2 (at 60 degrees), so e_0 = (1,0), e_1 = (-1,1), e_2 = (0,-1) and
           |i u1 + j u2|^2 = i^2 + i j + j^2.  cell (k, i, j) = { w ((i + sigma) e_k + (j + tau) e_{k+1}) }, index k G^2 + i G + j */
        int ed[3][2][2]={{{1,0},{-1,1}},{{-1,1},{0,-1}},{{0,-1},{1,0}}}; int c=0;
        for(int r=0;r<3;r++) for(int i=0;i<G;i++) for(int j=0;j<G;j++){ CO[c][0]=i*ed[r][0][0]+j*ed[r][1][0]; CO[c][1]=i*ed[r][0][1]+j*ed[r][1][1];
            CE1[c][0]=ed[r][0][0]; CE1[c][1]=ed[r][0][1]; CE2[c][0]=ed[r][1][0]; CE2[c][1]=ed[r][1][1]; c++; }
        if(BUG==4) for(int k=2*G*G;k<NC;k++){ CE2[k][0]=1; CE2[k][1]=-1; }
        /* a cell has area w^2 sqrt(3)/2 = lam / C:  w^2 = 2 lam / (sqrt(3) C) */
        W2=idiv(imul(iv(2.0),LAM),imul(iv((double)NC),isqrt(iv(3.0)))); }
    else { fprintf(stderr,"unknown geometry\n"); return 2; }
    printf("colcert  geometry %s  cells %d  lam=%g/%g  B=%d DM=%d  bins %d edges(x1/(T lam)):",geom,NC,ln,ld,B,DM,NB); for(int b=1;b<NB;b++) printf(" %d",EDGE[b]); printf("  T=%d\n",TT);
    double t0=omp_get_wtime();
    build_table();
    printf("table time %.1f s\n",omp_get_wtime()-t0);
    if(getenv("DUMPF")){ FILE* f=fopen(getenv("DUMPF"),"w"); fprintf(f,"%d %d %d %d %ld\n",NC,NB,DM,MSB,NMS);
        for(int b=0;b<NB;b++) fprintf(f,"%.17g ",PBAR[b]); fprintf(f,"\n");
        for(long i=0;i<(long)NC*NC*NMS;i++) if(!isnan(FT[i])) fprintf(f,"%ld %ld %.17g\n",i/NMS,i%NMS,FT[i]); fclose(f); }
    if(getenv("TABLEONLY")) return 0;
    /* the maps of the storage rule: for the hexagon, the linear maps of the lattice generated by the rotation by 60 degrees
       (x, y) -> (-y, x + y) and a reflection (x, y) -> (-x, x + y) that map every cell onto a cell */
    NG=0;
    for(int g=0;g<12;g++){ if(g>0 && (geom[0]!='h' || getenv("NOSYM"))) break; int pm[MAXC], ok=1;
        for(int c=0;c<NC && ok;c++){ int v[3][2]={{2*CO[c][0]+CE1[c][0]+CE2[c][0],2*CO[c][1]+CE1[c][1]+CE2[c][1]},{CE1[c][0],CE1[c][1]},{CE2[c][0],CE2[c][1]}};
            for(int q=0;q<3;q++){ int x=v[q][0], y=v[q][1]; if(g>=6){ int t=x+y; x=-x; y=t; } for(int r=0;r<g%6;r++){ int t0=-y, t1=x+y; x=t0; y=t1; } v[q][0]=x; v[q][1]=y; }
            int f=-1; for(int d=0;d<NC;d++){ if(2*CO[d][0]+CE1[d][0]+CE2[d][0]!=v[0][0] || 2*CO[d][1]+CE1[d][1]+CE2[d][1]!=v[0][1]) continue;
                /* same centre: the image must have the same pair of edges up to order and sign */
                int m1=0,m2=0; for(int q=1;q<3;q++){ if((v[q][0]==CE1[d][0]&&v[q][1]==CE1[d][1])||(v[q][0]==-CE1[d][0]&&v[q][1]==-CE1[d][1])) m1++;
                    if((v[q][0]==CE2[d][0]&&v[q][1]==CE2[d][1])||(v[q][0]==-CE2[d][0]&&v[q][1]==-CE2[d][1])) m2++; }
                if(m1==1&&m2==1) f=d; }
            if(f<0) ok=0; else pm[c]=f; }
        if(ok){ int seen[MAXC]={0}; for(int c=0;c<NC;c++){ if(seen[pm[c]]) ok=0; seen[pm[c]]=1; } }
        if(ok){ for(int c=0;c<NC;c++) PERM[NG][c]=pm[c]; NG++; } }
    if(B<3){ fprintf(stderr,"colsym needs B >= 3\n"); return 2; }
    { static int ridx[MAXC*MAXC]; NR=0;                          /* pairs (c0, c1) as numbers c0 NC + c1 */
      for(int c=0;c<NC*NC;c++){ int c0=c/NC, c1=c%NC, mn=c, gm=0; for(int g=0;g<NG;g++){ int v=PERM[g][c0]*NC+PERM[g][c1]; if(v<mn){ mn=v; gm=g; } }
          GSEL[c0][c1]=gm; if(mn==c){ ridx[c]=NR; REPCELL[NR][0]=c0; REPCELL[NR][1]=c1; NR++; } }
      for(int c=0;c<NC*NC;c++){ int c0=c/NC, c1=c%NC, g=GSEL[c0][c1]; REPI[c0][c1]=ridx[PERM[g][c0]*NC+PERM[g][c1]]; } }
    for(int b=0;b<MAXNB;b++) WTB[b]=0; for(int l=0;l<MAXDM+2;l++){ SBC[l]=INT_MAX; SECC[l]=INT_MAX; }
    if(getenv("WT")){ char* t=strdup(getenv("WT")); int b=0; for(char* q=strtok(t,",");q&&b<MAXNB;q=strtok(NULL,",")) WTB[b++]=atoi(q); }
    if(getenv("SB")){ char* t=strdup(getenv("SB")); for(char* q=strtok(t,",");q;q=strtok(NULL,",")){ int l,v; if(sscanf(q,"%d:%d",&l,&v)==2 && l>=0 && l<MAXDM+2) SBC[l]=v; } }
    if(getenv("SEC")){ char* t=strdup(getenv("SEC")); for(char* q=strtok(t,",");q;q=strtok(NULL,",")){ int l,v; if(sscanf(q,"%d:%d",&l,&v)==2 && l>=0 && l<MAXDM+2) SECC[l]=v; } }
    if(getenv("LUMP")) LUMP=atoi(getenv("LUMP"));
    ALLOWF=getenv("ALLOW"); if(getenv("BASE")) BASEL=atoi(getenv("BASE"));
    build_patterns();
    { int np=0; for(int ip=0;ip<NPAT;ip++) if(PT[ip].nw) np++;
      printf("allowed set: WT=%s SB=%s SEC=%s LUMP=%d\n",getenv("WT")?getenv("WT"):"-",getenv("SB")?getenv("SB"):"-",getenv("SEC")?getenv("SEC"):"-",LUMP);
      printf("post-decision states: %ld in %d patterns (%d not empty); places of the table e: %ld (%d maps, %d smallest pairs of cells, %.2f GB)\n",NFULL,NPAT,np,NPOST,NG,NR,NPOST*4.0/1e9);
      if(getenv("COUNT")){ double uF=0,uP=0; for(int ip=0;ip<NPAT;ip++){ uF+=PT[ip].nw; uP+=PT[ip].ncl; }
          printf("words: %.0f allowed, %.0f stored\n",uF,uP);
          for(int L=1;L<=DM;L++){ double a=0,c=0; int n=0; for(int ip=0;ip<NPAT;ip++) if(PT[ip].Lmax==L){ a+=PT[ip].nw; c+=PT[ip].ncl; if(PT[ip].nw) n++; } if(n) printf("  largest lag %d: %d patterns, %.0f words, %.0f stored\n",L,n,a,c); }
          return 0; }
      fflush(stdout); }
    E=malloc(sizeof(float)*NPOST); if(!E){ fprintf(stderr,"no memory\n"); return 1; }
    #pragma omp parallel for schedule(static)
    for(long i=0;i<NPOST;i++) E[i]=1.0f;
    /* value iteration with two tables (not part of the proof: any table e >= 0 will do).
       new table = T(old table) - constant; the constant keeps the smallest entry at 1 while iterating */
    int INPL= getenv("INPLACE")? atoi(getenv("INPLACE")) : 0; double shin=0.9;       /* INPLACE=1: one table, each entry overwritten at once */
    float* E2=NULL; int dfd=-1;                 /* DISK=file: the second table lives in a file (mapped), so only one table needs memory */
    if(INPL) E2=E;
    else if(getenv("DISK")){ dfd=open(getenv("DISK"),O_RDWR|O_CREAT|O_TRUNC,0600); if(dfd<0 || ftruncate(dfd,(off_t)sizeof(float)*NPOST)){ fprintf(stderr,"cannot make %s\n",getenv("DISK")); return 1; }
        E2=mmap(NULL,sizeof(float)*NPOST,PROT_READ|PROT_WRITE,MAP_SHARED,dfd,0); if(E2==MAP_FAILED){ fprintf(stderr,"cannot map %s\n",getenv("DISK")); return 1; } }
    else E2=malloc(sizeof(float)*NPOST);
    if(!E2){ fprintf(stderr,"no memory for the second table\n"); return 1; }
    if(getenv("LOADE")){ FILE* f=fopen(getenv("LOADE"),"rb"); if(!f || fread(E,sizeof(float),NPOST,f)!=(size_t)NPOST || fgetc(f)!=EOF){ fprintf(stderr,"cannot read the table %s (wrong size?)\n",getenv("LOADE")); return 1; } fclose(f); printf("table read from %s\n",getenv("LOADE")); }
    int sw, nsw=0; long selfbad=0; double lastlo=0, lasthi=0;
    for(sw=1;sw<=maxsw;sw++){ nsw++; double lo=INFINITY, hi=-INFINITY, tmin=INFINITY;
        #pragma omp parallel reduction(min:lo,tmin) reduction(max:hi)
        { fesetround(FE_UPWARD);
          for(int ip=0;ip<NPAT;ip++){ const Pat* p=&PT[ip];
            #pragma omp for schedule(static) nowait
            for(long i=0;i<p->ncl*CSP;i++){ long self; int word, cell[MAXB]; dec_place(p,i,&word,cell); double t=eval_post(p,word,cell,&self); double e=(double)E[p->off+i]; double r=t-e; if(r<lo) lo=r; if(r>hi) hi=r;
                if(self!=p->off+i){
                    #pragma omp atomic
                    selfbad++; }
                E2[p->off+i]= INPL? (float)(t-shin) : (float)t; if(t<tmin) tmin=t; } } }
        if(INPL){ shin=0.5*(lo+hi); if(sw%8==0){ float mn=INFINITY;                 /* keep the table near 1 */
              #pragma omp parallel for schedule(static) reduction(min:mn)
              for(long i=0;i<NPOST;i++) if(E[i]<mn) mn=E[i];
              float d=mn-1.0f;
              #pragma omp parallel for schedule(static)
              for(long i=0;i<NPOST;i++) E[i]=E[i]-d; } }
        else { float sh=(float)(tmin-1.0); double QS= getenv("QSTEP")? atof(getenv("QSTEP")) : 0;       /* QSTEP: table on a grid (test of a 16-bit table) */
        #pragma omp parallel for schedule(static)
        for(long i=0;i<NPOST;i++){ float v=E2[i]-sh; if(QS>0) v=(float)(1.0+QS*ceil((v-1.0)/QS)); E[i]=v; } }
        if(dfd>=0){ msync(E2,sizeof(float)*NPOST,MS_SYNC); madvise(E2,sizeof(float)*NPOST,MADV_DONTNEED); posix_fadvise(dfd,0,0,POSIX_FADV_DONTNEED); }
        if(sw%5==0 || hi-lo<tol) { printf("sweep %d: residual in [%.9f, %.9f]  (%.0f s)\n",sw,lo,hi,omp_get_wtime()-t0); fflush(stdout); }
        lastlo=lo; lasthi=hi; if(hi-lo<tol) break; }
    if(dfd>=0){ munmap(E2,sizeof(float)*NPOST); close(dfd); unlink(getenv("DISK")); } else if(!INPL) free(E2);
    { float mn=INFINITY, mx=-INFINITY;
      #pragma omp parallel for schedule(static) reduction(min:mn) reduction(max:mx)
      for(long i=0;i<NPOST;i++){ if(E[i]<mn) mn=E[i]; if(E[i]>mx) mx=E[i]; }
      printf("table e: smallest %.6f, largest %.6f\n",mn,mx); }
    if(getenv("SIM")){ long NS=atol(getenv("SIM")); double simpaid=0; int nt=omp_get_max_threads(); long** CT=malloc(sizeof(long*)*NPAT); for(int ip=0;ip<NPAT;ip++) CT[ip]=calloc(PT[ip].ncl+1,sizeof(long));
        double cum[MAXNB]; { double t=0; for(int bb=0;bb<NB;bb++) t+=PBAR[bb]; double c=0; for(int bb=0;bb<NB;bb++){ c+=PBAR[bb]/t; cum[bb]=c; } }
        #pragma omp parallel num_threads(nt)
        { unsigned long long x=88172645463325252ULL*(omp_get_thread_num()+1)+12345; long** ct=malloc(sizeof(long*)*NPAT); for(int ip=0;ip<NPAT;ip++) ct[ip]=calloc(PT[ip].ncl+1,sizeof(long));
          const Pat* p=&PT[PIDX[(1<<B)-1][B-1]]; int word=0, cell[MAXB+1]; for(int k=0;k<B;k++) cell[k]=0;
          double paid=0;
          for(long t=0;t<NS+1000;t++){ if(t==1000) paid=0; x^=x<<13; x^=x>>7; x^=x<<17; int cn=(int)((x>>11)%NC); x^=x<<13; x^=x>>7; x^=x<<17; double u=(x>>11)*(1.0/9007199254740992.0);
              int bn=0; while(bn<NB-1 && u>=cum[bn]) bn++;
              p=sim_step(p,&word,cell,cn,bn,&paid); if(t>=1000) ct[p-PT][p->WR[word]]++; }
          #pragma omp critical
          { for(int ip=0;ip<NPAT;ip++) for(long r=0;r<PT[ip].ncl;r++) CT[ip][r]+=ct[ip][r]; simpaid+=paid; } }
        FILE* f=fopen(getenv("SIMOUT")?getenv("SIMOUT"):"sim_counts.txt","w");
        for(int ip=0;ip<NPAT;ip++) for(long r=0;r<PT[ip].ncl;r++) fprintf(f,"%d %d %d %ld\n",PT[ip].mask,PT[ip].cur,PT[ip].REPW[r],CT[ip][r]);
        fclose(f); printf("SIM: %ld steps in each of %d threads; mean table cost per step %.6f (with the sampling weights p_b/sum, 1/C); counts written\n",NS,nt,simpaid/((double)NS*nt)); }
    if(selfbad){ printf("NO BOUND: %ld places decoded to another place\n",selfbad); return 1; }
    if(getenv("NOFINAL") && getenv("DUMPE")){ FILE* f=fopen(getenv("DUMPE"),"wb"); if(!f || fwrite(E,sizeof(float),NPOST,f)!=(size_t)NPOST){ fprintf(stderr,"cannot write the table\n"); return 1; } fclose(f); printf("table written to %s\n",getenv("DUMPE")); }
    if(getenv("NOFINAL")){ printf("FLOAT VALUE (no final pass, not a bound): residual in [%.9f, %.9f] after %d sweeps, %ld states, %ld places, time %.0f s\n",lastlo,lasthi,nsw,NFULL,NPOST,omp_get_wtime()-t0); return 0; }
    /* shift to min e = 0 (x - min >= 0 in every rounding mode) */
    { float mn=INFINITY;
      #pragma omp parallel for schedule(static) reduction(min:mn)
      for(long i=0;i<NPOST;i++) if(E[i]<mn) mn=E[i];
      #pragma omp parallel for schedule(static)
      for(long i=0;i<NPOST;i++) E[i]=E[i]-mn; }
    /* the certificate: one pass with the table fixed.
       The states are cut into blocks (BLOCK states, default 1e9; a block lies in one pattern).  With CKPT=file each finished block
       is written to the file (count, bad entries, largest and smallest residual as hexadecimal floats), and a run that finds the
       file takes the blocks listed there as done.  The first line of the file fixes the setting, the allowed set and the table. */
    double gst=-INFINITY, glo=INFINITY; long bad=0, nst=0;
    #pragma omp parallel for schedule(static) reduction(+:bad)
    for(long i=0;i<NPOST;i++) if(!(E[i]>=0) || !isfinite(E[i])) bad++;
    unsigned long long tck=0, sck=0;
    #pragma omp parallel for schedule(static) reduction(+:tck)
    for(long i=0;i<NPOST;i++){ unsigned int u; memcpy(&u,&E[i],4); tck+=mix64(((unsigned long long)i<<32)^u^(((unsigned long long)i>>32)*0x9E3779B1ULL)); }
    for(int ip=0;ip<NPAT;ip++) for(int w=0;w<PT[ip].nW;w++) if(PT[ip].ok[w]) sck+=mix64(((unsigned long long)PT[ip].mask<<44)^((unsigned long long)PT[ip].cur<<36)^(unsigned long long)w);
    { long nlook=0; fesetround(FE_UPWARD); long ib=index_test(getenv("ITEST")? atol(getenv("ITEST")) : 1000000, &nlook);
      printf("index test: %ld places read for next states, %ld errors\n",nlook,ib); if(ib){ printf("NO BOUND\n"); return 1; } }
    long BLK= getenv("BLOCK")? atol(getenv("BLOCK")) : 1000000000L; if(BLK<1) BLK=1;
    long nblk=0; for(int ip=0;ip<NPAT;ip++) nblk+=(PT[ip].nw*CSF+BLK-1)/BLK;
    int* bip=malloc(sizeof(int)*(nblk+1)); long* bi0=malloc(sizeof(long)*(nblk+1)); long* bi1=malloc(sizeof(long)*(nblk+1)); char* bdone=calloc(nblk+1,1);
    { long b=0; for(int ip=0;ip<NPAT;ip++) for(long i=0;i<PT[ip].nw*CSF;i+=BLK){ bip[b]=ip; bi0[b]=i; bi1[b]= i+BLK<PT[ip].nw*CSF? i+BLK : PT[ip].nw*CSF; b++; } }
    char hdr[1024]; { int o=snprintf(hdr,sizeof hdr,"H"); for(int a=1;a<=9+NB-1 && a<argc;a++) o+=snprintf(hdr+o,sizeof hdr-o," %s",argv[a]);
        snprintf(hdr+o,sizeof hdr-o," LUMP=%d BUG=%d states=%ld places=%ld set=%016llx table=%016llx block=%ld blocks=%ld",LUMP,BUG,NFULL,NPOST,sck,tck,BLK,nblk); }
    printf("%s\n",hdr);
    FILE* ck=NULL; long ndone=0; int badr0=BADROUND;
    if(getenv("CKPT")){ FILE* f=fopen(getenv("CKPT"),"r");
        if(f){ char line[2048]; if(!fgets(line,sizeof line,f) || strncmp(line,hdr,strlen(hdr)) || line[strlen(hdr)]!='\n'){ printf("NO BOUND: the file %s belongs to another run\n",getenv("CKPT")); return 1; }
            while(fgets(line,sizeof line,f)){ size_t L=strlen(line); if(L==0 || line[L-1]!='\n') break;                 /* a cut-off last line is not used */
                long id,i0,i1,n,bd; int ip,br; char sx[64],sn[64],end[8];
                if(sscanf(line,"B %ld %d %ld %ld %ld %ld %d %63s %63s %7s",&id,&ip,&i0,&i1,&n,&bd,&br,sx,sn,end)!=10 || strcmp(end,"E")){ printf("NO BOUND: bad line in %s\n",getenv("CKPT")); return 1; }
                if(id<0 || id>=nblk || ip!=bip[id] || i0!=bi0[id] || i1!=bi1[id] || bdone[id]){ printf("NO BOUND: a block in %s does not fit\n",getenv("CKPT")); return 1; }
                double mx=strtod(sx,NULL), mn=strtod(sn,NULL); bdone[id]=1; ndone++; nst+=n; bad+=bd; BADROUND+=br; if(mx>gst) gst=mx; if(mn<glo) glo=mn; }
            fclose(f); printf("%ld of %ld blocks taken from %s (%ld states, largest residual so far %.10f)\n",ndone,nblk,getenv("CKPT"),nst,gst); }
        ck=fopen(getenv("CKPT"),"a"); if(!ck){ fprintf(stderr,"cannot write %s\n",getenv("CKPT")); return 1; }
        if(ndone==0 && ftell(ck)==0){ fprintf(ck,"%s\n",hdr); fflush(ck); fsync(fileno(ck)); } }
    fflush(stdout);
    for(long b=0;b<nblk;b++){ if(bdone[b]) continue; const Pat* p=&PT[bip[b]]; double bx=-INFINITY, bn_=INFINITY; long bb=0, bnst=0; int br0=BADROUND;
        #pragma omp parallel reduction(max:bx) reduction(min:bn_) reduction(+:bb,bnst)
        { fesetround(FE_UPWARD);
          #pragma omp for schedule(static)
          for(long i=bi0[b];i<bi1[b];i++){ long self; int word, cell[MAXB]; dec_state(p,i,&word,cell); double t=eval_post(p,word,cell,&self); bnst++;
            if(self<p->off || self>=p->off+p->ncl*CSP){ bb++; continue; }
            float e=E[self]; if(!(e>=0) || !isfinite(e)){ bb++; continue; }
            if(!isfinite(t)){ bb++; continue; } double r=t-(double)e; if(r>bx) bx=r; double rl=dn_sub(t,(double)e); if(rl<bn_) bn_=rl; }
          check_round(); }
        if(bnst!=bi1[b]-bi0[b]) bb++;
        nst+=bnst; bad+=bb; if(bx>gst) gst=bx; if(bn_<glo) glo=bn_; ndone++;
        if(ck){ fprintf(ck,"B %ld %d %ld %ld %ld %ld %d %a %a E\n",b,bip[b],bi0[b],bi1[b],bnst,bb,BADROUND-br0,bx,bn_); fflush(ck); fsync(fileno(ck)); }
        printf("block %ld of %ld done (pattern %d): %ld states so far, bad %ld, largest residual so far %.10f, time %.0f s\n",b+1,nblk,bip[b],nst,bad,gst,omp_get_wtime()-t0); fflush(stdout); }
    if(ck) fclose(ck);
    (void)badr0;
    check_round();
    printf("final pass: %ld states checked, residual in [%.10f, %.10f], bad entries %ld, threads in a wrong rounding mode %d, sweeps %d, time %.0f s\n",nst,glo,gst,bad,BADROUND,nsw,omp_get_wtime()-t0);
    if(bad||BADROUND||!isfinite(gst)||nst!=NFULL||ndone!=nblk){ printf("NO BOUND\n"); return 1; }
    if(BUG){ printf("NOT A CERTIFICATE (deliberate error %d): value %.10f\n",BUG,gst); } else printf("CERTIFIED  g* <= %.10f\n",gst);
    if(getenv("DUMPE")){ FILE* f=fopen(getenv("DUMPE"),"wb"); fwrite(E,sizeof(float),NPOST,f); fclose(f); }
    return 0; }
