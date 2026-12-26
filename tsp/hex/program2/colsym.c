/* colsym.c -- colcert.c with a storage rule for the table e (see below); otherwise unchanged.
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
   current point; buffered points have lag <= DM-1 */
typedef struct { int mask, cur; int lag[MAXB]; int icur; int Lmax; long off, cnt, cntF; } Pat;   /* cnt: places of E; cntF: states */
//   /* lag[] decreasing; lag[B-1] = 0 */
static Pat* PT; static int NPAT; static int PIDX[1<<(MAXDM+1)][MAXDM+1];
static long NPOST, NFULL; static long POWC[MAXB+1], POWB[MAXDM+2];
static int NG, PERM[12][MAXC], GSEL[MAXC][MAXC], REPI[MAXC][MAXC], REPCELL[MAXC*MAXC][2], NR;     /* NR = number of smallest pairs */
static float* E;

static void build_patterns(void){
    POWC[0]=1; for(int i=1;i<=MAXB;i++) POWC[i]=POWC[i-1]*NC; POWB[0]=1; for(int i=1;i<=MAXDM+1;i++) POWB[i]=POWB[i-1]*NB;
    for(int m=0;m<(1<<(MAXDM+1));m++) for(int c=0;c<=MAXDM;c++) PIDX[m][c]=-1;
    NPAT=0; PT=malloc(sizeof(Pat)*(1<<(DM+1))*(DM+1)); NPOST=0; NFULL=0;
    for(int mask=1;mask<(1<<(DM+1));mask+=2){ if(__builtin_popcount(mask)!=B) continue;
        for(int cur=0;cur<=DM;cur++){ if(!((mask>>cur)&1)) continue; if(((mask>>DM)&1) && cur!=DM) continue;
            Pat p; p.mask=mask; p.cur=cur; int k=0; for(int l=DM;l>=0;l--) if((mask>>l)&1){ if(l==cur) p.icur=k; p.lag[k++]=l; }
            p.Lmax=p.lag[0]; p.cntF=POWB[p.Lmax-1]*POWC[B-1]*NC*NB; p.cnt=POWB[p.Lmax-1]*NR*POWC[B-3]*NC*NB; p.off=NPOST; NPOST+=p.cnt; NFULL+=p.cntF;
            PIDX[mask][cur]=NPAT; PT[NPAT++]=p; } }
}
/* index inside a pattern: ((Whigh * R2 * NC^(B-3) + cells of the members with lag > 0, oldest first) * NC + cell of the lag-0 member) * NB + b[0],
   the two oldest cells together with radix R2 = NC^2 (list of all states) or R2 = NR (places of E: index of the smallest pair),
   Whigh = sum_{j=1}^{Lmax-1} b[j] NB^(j-1);  b[j] = bin of the gap between the ranks of lag j+1 and lag j */

/* one evaluation of  T(p) = sum_d qbar pbar_b h(p.d),  h(s) = min over allowed u of [ Fbar(s,u) + e(p(s,u)) ]  (rounded up) */
static inline double eval_post(const Pat* p,long idx,int full,long* self){
    int b[MAXDM+1], cell[MAXB];
    long x=idx; b[0]=x%NB; x/=NB; cell[B-1]=x%NC; x/=NC;
    for(int k=B-2;k>=2;k--){ cell[k]=x%NC; x/=NC; }
    if(full){ cell[1]=x%NC; x/=NC; cell[0]=x%NC; x/=NC; } else { int f=x%NR; x/=NR; cell[0]=REPCELL[f][0]; cell[1]=REPCELL[f][1]; }
    for(int j=1;j<p->Lmax;j++){ b[j]=x%NB; x/=NB; }
    int ic=p->icur, lu=p->cur, cc=cell[ic];
    /* the other members, oldest first, with the lags after the shift */
    int nl[MAXB], ncell[MAXB], no=0, m2=1; for(int k=0;k<B;k++) if(k!=ic){ nl[no]=p->lag[k]+1; ncell[no]=cell[k]; m2|=1<<nl[no]; no++; }
    int Lm2=nl[0];                                         /* largest lag of the next post-decision state (B >= 2) */
    /* r' = Whigh' * NC^(B-1) + cells of the B-1 old buffered points (oldest first);  Whigh' = b[0..Lm2-2] */
    long wh=0; for(int j=Lm2-2;j>=0;j--) wh=wh*NB+b[j];
    const int* pg=PERM[GSEL[ncell[0]][ncell[1]]];             /* storage rule for the next states: their two oldest members are ncell[0], ncell[1] */
    long cr=REPI[ncell[0]][ncell[1]]; for(int k=2;k<no;k++) cr=cr*NC+pg[ncell[k]];
    long rbase=(wh*NR*POWC[B-3]+cr)*NC*NB;
    { /* the place of the state itself */
      const int* ps=PERM[GSEL[cell[0]][cell[1]]]; long w0=0; for(int j=p->Lmax-1;j>=1;j--) w0=w0*NB+b[j];
      long c0=REPI[cell[0]][cell[1]]; for(int k=2;k<B-1;k++) c0=c0*NC+ps[cell[k]];
      *self=p->off+((w0*NR*POWC[B-3]+c0)*NC+ps[cell[B-1]])*NB+b[0]; }
    int forced=(nl[0]==DM);
    /* choices: an old buffered point k (cost does not depend on the new point), or the new point */
    double cost[MAXB]; const float* Eu[MAXB]; int nu=0;
    for(int k=0;k<no;k++){ if(forced && k!=0) break;
        int la=lu, lb=nl[k]-1; int lo= la<lb? la:lb, hi= la<lb? lb:la; int cnt[MAXNB]={0}; for(int j=lo;j<hi;j++) cnt[b[BUG==1? p->Lmax-1-j : j]]++;
        cost[nu]=FT[((long)cc*NC+ncell[k])*NMS+mscode(cnt)]; Eu[nu]=E+PT[PIDX[m2][nl[k]]].off+rbase; nu++; }
    const float* En=NULL; const double* Fn=NULL; long cbase=0, step[MAXNB];
    if(!forced){ int cnt[MAXNB]={0}; for(int j=0;j<lu;j++) cnt[b[j]]++; cbase=mscode(cnt); long s=1; for(int bb=0;bb<NB;bb++){ step[bb]=s; s*=MSB; }
        En=E+PT[PIDX[m2][0]].off+rbase; Fn=FT+(long)cc*NC*NMS; }
    double acc=0;
    for(int cn=0;cn<NC;cn++) for(int bn=0;bn<NB;bn++){ int o=pg[cn]*NB+bn; double h=INFINITY;
        for(int k=0;k<nu;k++){ double v=cost[k]+(double)Eu[k][o]; if(v<h) h=v; }
        if(!forced){ double v=Fn[(long)cn*NMS+cbase+step[bn]]+(double)En[o]; if(v<h) h=v; }
        acc+= (QBAR*PBAR[BUG==2? NB-1-bn : bn])*h; }
    return acc; }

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
    build_patterns();
    printf("post-decision states: %ld in %d patterns; places of the table e: %ld (%d maps, %d smallest pairs of cells, %.2f GB)\n",NFULL,NPAT,NPOST,NG,NR,NPOST*4.0/1e9); fflush(stdout);
    E=malloc(sizeof(float)*NPOST); if(!E){ fprintf(stderr,"no memory\n"); return 1; }
    #pragma omp parallel for schedule(static)
    for(long i=0;i<NPOST;i++) E[i]=1.0f;
    /* value iteration with two tables (not part of the proof: any table e >= 0 will do).
       new table = T(old table) - constant; the constant keeps the smallest entry at 1 while iterating */
    float* E2=malloc(sizeof(float)*NPOST); if(!E2){ fprintf(stderr,"no memory for the second table\n"); return 1; }
    int sw;
    for(sw=1;sw<=maxsw;sw++){ double lo=INFINITY, hi=-INFINITY, tmin=INFINITY;
        #pragma omp parallel reduction(min:lo,tmin) reduction(max:hi)
        { fesetround(FE_UPWARD);
          for(int ip=0;ip<NPAT;ip++){ const Pat* p=&PT[ip];
            #pragma omp for schedule(static) nowait
            for(long i=0;i<p->cnt;i++){ long self; double t=eval_post(p,i,0,&self); double e=(double)E[p->off+i]; double r=t-e; if(r<lo) lo=r; if(r>hi) hi=r;
                E2[p->off+i]=(float)t; if(t<tmin) tmin=t; } } }
        float sh=(float)(tmin-1.0);
        #pragma omp parallel for schedule(static)
        for(long i=0;i<NPOST;i++) E[i]=E2[i]-sh;
        if(sw%5==0 || hi-lo<tol) { printf("sweep %d: residual in [%.9f, %.9f]  (%.0f s)\n",sw,lo,hi,omp_get_wtime()-t0); fflush(stdout); }
        if(hi-lo<tol) break; }
    free(E2);
    /* shift to min e = 0 (x - min >= 0 in every rounding mode) */
    { float mn=INFINITY;
      #pragma omp parallel for schedule(static) reduction(min:mn)
      for(long i=0;i<NPOST;i++) if(E[i]<mn) mn=E[i];
      #pragma omp parallel for schedule(static)
      for(long i=0;i<NPOST;i++) E[i]=E[i]-mn; }
    /* the certificate: one pass with the table fixed */
    double gst=-INFINITY, glo=INFINITY; long bad=0, nst=0;
    #pragma omp parallel for schedule(static) reduction(+:bad)
    for(long i=0;i<NPOST;i++) if(!(E[i]>=0) || !isfinite(E[i])) bad++;
    #pragma omp parallel reduction(max:gst) reduction(min:glo) reduction(+:bad,nst)
    { fesetround(FE_UPWARD);
      for(int ip=0;ip<NPAT;ip++){ const Pat* p=&PT[ip];
        #pragma omp for schedule(static) nowait
        for(long i=0;i<p->cntF;i++){ long self; double t=eval_post(p,i,1,&self); nst++;
            if(self<p->off || self>=p->off+p->cnt){ bad++; continue; }
            float e=E[self]; if(!(e>=0) || !isfinite(e)){ bad++; continue; }
            if(!isfinite(t)){ bad++; continue; } double r=t-(double)e; if(r>gst) gst=r; double rl=dn_sub(t,(double)e); if(rl<glo) glo=rl; } }
      check_round(); }
    check_round();
    printf("final pass: %ld states checked, residual in [%.10f, %.10f], bad entries %ld, threads in a wrong rounding mode %d, sweeps %d, time %.0f s\n",nst,glo,gst,bad,BADROUND,sw,omp_get_wtime()-t0);
    if(bad||BADROUND||!isfinite(gst)||nst!=NFULL){ printf("NO BOUND\n"); return 1; }
    if(BUG){ printf("NOT A CERTIFICATE (deliberate error %d): value %.10f\n",BUG,gst); } else printf("CERTIFIED  g* <= %.10f\n",gst);
    if(getenv("DUMPE")){ FILE* f=fopen(getenv("DUMPE"),"wb"); fwrite(E,sizeof(float),NPOST,f); fclose(f); }
    return 0; }
