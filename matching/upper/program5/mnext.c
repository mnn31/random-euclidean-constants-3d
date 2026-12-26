/* mnext.c - the column buffer rule for matching (3D matching constant, upper side) with a restricted set of
 * allowed states and with storage by symmetry.
 * Derived from the second program cert2.c of the bound 0.4062451 (same table code, same choices, same value
 * iteration).
 * WHAT IS CLAIMED: with FULL=1 (and without OLD) the last line "g* <= x" gives an upper bound of the left side of
 *   (6.1) minus h over ALL allowed states, every operation rounded up, for a table h >= 0 of finite numbers. Then
 *   beta_MM(3) <= x by the note. Without FULL=1 the program prints only the range over the stored states (the line
 *   "FLOAT STAGE"), which is not a bound.
 *
 * usage: mnext AN AD RHO B DM n sweeps x_1 ... x_{NB-1} [-t]
 *   a = AN/AD, RHO = 1,2,3,4 (7, 19, 37, 61 hexagonal cells), bin edges x_b in mean gaps, n = mesh of the hexagon.
 * What is new against cert2.c:
 *   (N1) RHO = 4 (61 cells; the program tests that the 61 cells lie in 61 classes of the lattice of the tiling).
 *   (N2) h is stored only for states whose OLDEST cell is a representative of its class under the 12 isometries
 *        of the cluster (the storage rule of the first program and of mcheck.c). A state is read through the
 *        isometry that brings its oldest cell to the representative.
 *   (N3) env KMAX="k_0,k_1,..": a lag set with largest lag mu is allowed only if it has at most k_mu points
 *        (a restriction of the rule: fewer states, still a rule).
 *   (N4) env OLD="L:m_0,m_1,..": when a state is stored, the bin b of a gap of lag >= L is replaced by m_b >= b
 *        (the rule forgets, and later the table entry of the largest bin of the class is charged: Fbar is
 *        nondecreasing in each bin). The states with other old bins are still swept but never reached.
 *   -DH16: h in two bytes (step 1/8192).
 *   (N5) env WCAP="k:mu:b": states with k or more waiting points and largest lag >= mu only with all bins <= b.
 *        Only the allowed states have a place in the table.
 *   env HOUT=file: write the table h (single precision, shifted to min 0) in the order of the interval program
 *        mcertr.c (its HFILE), so that its certified final sweep can use it.
 *   env TOL=x: stop the sweeps when both ranges are below x (default 5e-7; near 1e-6 the ranges stop shrinking).
 *   env FULL=1: at the end also evaluate the left side at ALL states (every oldest cell; h of a state is read
 *        through its isometry and must be finite and >= 0). This is the final check of cert2.c with the new
 *        storage. The count of the states visited must equal the number of allowed states. FULL=1 with OLD stops.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <fenv.h>
#include <float.h>
#include <omp.h>
#ifdef __AVX512F__
#include <immintrin.h>
#endif
#ifdef __FAST_MATH__
#error "no fast math"
#endif
#define UP fesetround(FE_UPWARD)
#define NEAR fesetround(FE_TONEAREST)
typedef __float128 Q;
typedef double v8d __attribute__((vector_size(64)));
typedef float v8f __attribute__((vector_size(32)));
/* storage of h: float, or with -DH16 two bytes: h = u/8192 - 2 (step 1.2e-4, range [-2, 6)); any table h is allowed */
#ifdef H16
typedef uint16_t hT;
#define HS 0x1p-13
static double HOFF=2.0;          /* h = u*HS - HOFF; both terms are multiples of HS below 2^53 HS, so h is exact */
#define HV(u) ((double)(u)*HS-HOFF)
static long nclamp;
static inline hT hput(double x){ double u=(x+HOFF)/HS+0.5; if(!(u>=0)){ u=0;
  #pragma omp atomic
  nclamp++; } if(u>65535){ u=65535;
  #pragma omp atomic
  nclamp++; } return (hT)u; }
#else
typedef float hT;
#define HV(u) ((double)(u))
static inline hT hput(double x){ return (float)x; }
#endif
#ifdef __AVX512F__
static inline v8d vmin(v8d a, v8d b){ return (v8d)_mm512_min_pd((__m512d)a,(__m512d)b); }
static inline v8d vsqrt(v8d a){ return (v8d)_mm512_sqrt_pd((__m512d)a); }
#ifdef H16
static inline v8d vcv16(__m128i x){ return (v8d)_mm512_cvtepi32_pd(_mm256_cvtepu16_epi32(x))*HS-HOFF; }
static inline v8d vload(const hT*p){ return vcv16(_mm_loadu_si128((const __m128i*)p)); }
#else
static inline v8d vload(const hT*p){ return (v8d)_mm512_cvtps_pd(_mm256_loadu_ps(p)); }
#endif
#else
static inline v8d vmin(v8d a, v8d b){ for(int i=0;i<8;i++) if(b[i]<a[i]) a[i]=b[i]; return a; }
static inline v8d vsqrt(v8d a){ for(int i=0;i<8;i++) a[i]=sqrt(a[i]); return a; }
static inline v8d vload(const hT*p){ v8d a; for(int i=0;i<8;i++) a[i]=HV(p[i]); return a; }
#endif
static inline v8d vset(double x){ return (v8d){x,x,x,x,x,x,x,x}; }
/* The compiler could in principle move arithmetic on local variables across fesetround (GCC has no FENV_ACCESS);
 * so values that cross a mode change go through volatile or through the heap, and each thread tests the mode. */
static void die(const char*s){ fprintf(stderr,"STOP: %s\n",s); exit(1); }
#define CK(c) do{ if(!(c)) die(#c); }while(0)

enum { MAXB=6, MAXDM=8, MAXNB=6, MAXC=61, PAD=64 };
static int AN,AD,RHO,B,DM,NB,C,n;
static Q xe[MAXNB+1];                 /* bin edges times lam (exact binary numbers) */
static double pq[MAXNB];              /* >= p_b / C */
static int cm[MAXC][2];

static void testup(void){       /* scalar and vector instructions must round up in this thread */
  volatile double one=1,e=1e-30; volatile double t=one+e; if(!(t>1)) die("rounding mode");
  volatile v8d a=vset(one),b=vset(e),two=vset(2),tiny; v8d x=a+b,y=vsqrt(two),z=a*b; tiny=x; (void)z; v8d w=tiny;
  for(int i=0;i<8;i++) if(!(w[i]>1)||y[i]!=0x1.6a09e667f3bcdp+0) die("vector rounding mode");
  volatile double m=-one; t=m-e; if(t!=-1) die("rounding mode"); }
/* ---------- quad part (round to nearest) ---------- */
static Q qexpm(Q y){                  /* e^{-y}, 0<=y<=64; relative error < 1e-28 */
  Q x=y/16384; Q s=1,t=1;             /* x <= 2^-8 */
  for(int k=1;k<=16;k++){ t=t*(-x)/k; s+=t; }
  for(int i=0;i<14;i++) s=s*s;
  return s;
}
static double q2up(Q x){ double d=(double)x; return nextafter(nextafter(d,INFINITY),INFINITY); }

/* multisets of bins */
static int nms; static int msk[4000][MAXNB]; static int msid[60000];
static int mskey(const int*k){ int s=0; for(int b=0;b<NB;b++) s=s*(DM+1)+k[b]; return s; }
static void genms(int b,int left,int*k){
  if(b==NB){ int l=0; for(int i=0;i<NB;i++) l+=k[i]; if(l==0) return;
    CK(nms<4000); memcpy(msk[nms],k,sizeof(int)*NB); msid[mskey(k)]=nms++; return; }
  for(int c=0;c<=left;c++){ k[b]=c; genms(b+1,left-c,k);} k[b]=0;
}
/* signed terms of the truncated power sum */
typedef struct { int nt; Q s[4000], c[4000], es[4000]; Q norm; int l; } Law;
static void mklaw(Law*L,const int*k){
  L->nt=1; L->s[0]=0; L->c[0]=1; L->norm=1; L->l=0;
  for(int b=0;b<NB;b++) L->l+=k[b];
  for(int b=0;b<NB-1;b++){ Q len=xe[b+1]-xe[b]; Q u=1-qexpm(len);
    for(int r=0;r<k[b];r++) L->norm*=u;
    if(!k[b]) continue;
    int nt=L->nt; Q bin=1; CK(nt*(k[b]+1)<=4000);
    for(int j=1;j<=k[b];j++){ bin=bin*(k[b]-j+1)/j;
      for(int i=0;i<nt;i++){ L->s[j*nt+i]=L->s[i]+j*len; L->c[j*nt+i]=L->c[i]*((j&1)?-bin:bin);} }
    L->nt=nt*(k[b]+1);
  }
  for(int i=0;i<L->nt;i++) L->es[i]=qexpm(L->s[i]);
}
/* T(y) = E (Y-y)_+ ; *err = bound for the error */
static Q stoploss(const Law*L,Q y,Q ey,Q*err){
  Q s=0,sa=0; int nn=L->l-1;
  for(int i=0;i<L->nt;i++){ Q t;
    if(y>=L->s[i]){ Q d=y-L->s[i],p=1,sum=0;       /* sum_m d^{nn-m}/(nn-m)! (m+1) */
      for(int e=0;e<=nn;e++){ sum+=p*(nn-e+1); p=p*d/(e+1); }
      t=ey*sum; }
    else t=L->es[i]*((L->s[i]-y)+L->l);
    t*=L->c[i]; s+=t; sa+=t<0?-t:t; }
  s/=L->norm; sa/=L->norm; *err=(Q)1e-24*sa;       /* norm: each factor has relative error < 1e-26 since len >= 0.01 */
  return s;
}

/* ---------- table F ---------- */
#define RG 2048
static int nd, dlist[220][2], did[17][17];
static double (*Fd)[220];             /* Fd[ms][d] */
static double *Fm;                    /* Fm[ms*C*PAD + c*PAD + c'] */
static int hexw(int p,int q){ int s=p+q; int ap=abs(p),aq=abs(q),as=abs(s);
  if(ap>n||aq>n||as>n) return 0;
  int e=(ap==n)+(aq==n)+(as==n); return e==0?6:e==1?3:2; }
static void mktable(void){
  /* cells and differences */
  C=0; for(int i=-4;i<=4;i++) for(int j=-4;j<=4;j++) if(i*i+i*j+j*j<=RHO*RHO){ cm[C][0]=i; cm[C][1]=j; C++; }
  CK(C==3*RHO*RHO+3*RHO+1);
  memset(did,-1,sizeof did); nd=0;
  for(int i=0;i<C;i++) for(int j=0;j<C;j++){ int a=cm[i][0]-cm[j][0],b=cm[i][1]-cm[j][1];
    if(did[a+8][b+8]<0){ CK(nd<220); did[a+8][b+8]=nd; dlist[nd][0]=a; dlist[nd][1]=b; nd++; } }
  { /* the cluster tiles the plane: its C cells lie in C different classes modulo the lattice spanned by
       (RHO+1, RHO) and its rotation (-RHO, 2 RHO+1), which has index C */
    int u0=RHO+1,u1=RHO,v0=-RHO,v1=2*RHO+1; CK(u0*v1-u1*v0==C);
    for(int i=0;i<C;i++) for(int j=0;j<i;j++){ int a=cm[i][0]-cm[j][0],b=cm[i][1]-cm[j][1];
      /* (a,b) = x u + y v  <=>  x = (a v1 - b v0)/C, y = (b u0 - a u1)/C */
      if((a*v1-b*v0)%C==0&&(b*u0-a*u1)%C==0) die("cells in one class: no tiling"); } }
  /* lateral law: autocorrelation of the vertex weights */
  int S=2*n+1, S2=4*n+1; int32_t*wt=calloc(S*(size_t)S,4),*W=calloc(S2*(size_t)S2,4);
  long tot=0; for(int p=-n;p<=n;p++) for(int q=-n;q<=n;q++){ int v=hexw(p,q); wt[(p+n)*S+q+n]=v; tot+=v; }
  CK(tot==18L*n*n);
  #pragma omp parallel for schedule(dynamic)
  for(int P=-2*n;P<=2*n;P++) for(int p1=-n;p1<=n;p1++){ int p2=p1-P; if(p2<-n||p2>n) continue;
    const int32_t*a=wt+(p1+n)*S,*b=wt+(p2+n)*S; int32_t*o=W+(P+2*n)*(size_t)S2;
    for(int q2=-n;q2<=n;q2++){ int32_t bb=b[q2+n]; if(!bb) continue; int32_t*oo=o+(-n-q2+2*n);
      for(int t=0;t<S;t++) oo[t]+=a[t]*bb; } }
  long t2=0; for(long i=0;i<(long)S2*S2;i++) t2+=W[i]; CK(t2==tot*tot);
  /* radii: s^2 = (w/n)^2 = 2 sqrt3 a^2/(9 C n^2) */
  UP;
  volatile double three=3; double s2=2*sqrt(three)*((double)AN*AN)/(9.0*C*n*(double)n*AD*(double)AD);
  double s=sqrt(s2);                 /* the denominator is an integer < 2^53, exact */
  double rmax=(2*sqrt(three)*RHO+2)*s*n; int NR=(int)(rmax*RG)+3;
  printf("w<=%.12f dK<=%.9f  r-nodes %d\n",s*n,rmax,NR+1);
  double*wr=calloc((size_t)nd*(NR+1),8); double totd=(double)tot*(double)tot; CK(totd<9e15);
  int bad=0;
  #pragma omp parallel
  { UP; testup();
  #pragma omp for schedule(dynamic)
  for(int d=0;d<nd;d++){ int zp=n*(dlist[d][0]-dlist[d][1]), zq=n*(dlist[d][0]+2*dlist[d][1]);
    double*w=wr+(size_t)d*(NR+1);
    for(int p=-2*n;p<=2*n;p++) for(int q=-2*n;q<=2*n;q++){ int32_t c=W[(p+2*n)*(size_t)S2+q+2*n]; if(!c) continue;
      long P=p+zp,QQ=q+zq; double N=(double)(P*P+P*QQ+QQ*QQ);
      double R=s*sqrt(N)*RG; int i=(int)R; if(i>=NR){
        #pragma omp atomic write
        bad=1;
        continue; }
      double th=R-i;                   /* exact: fractional part */
      w[i]+=c*(1-th); w[i+1]+=c*th; } }
  }
  if(bad) die("radius outside grid");
  free(wt); free(W);
  /* heights and G(r) for each multiset */
  int kk[MAXNB]={0}; nms=0; genms(0,DM,kk);
  int J1=8*512, J=J1+40*64; double*y=malloc((J+1)*8);
  for(int j=0;j<=J;j++) y[j]= j<=J1 ? j/512.0 : 8+(j-J1)/64.0;
  NEAR; Q*ey=malloc((J+1)*sizeof(Q)); for(int j=0;j<=J;j++) ey[j]=qexpm(y[j]);
  Fd=calloc(nms,sizeof *Fd); Fm=aligned_alloc(64,(size_t)nms*C*PAD*8);
  #pragma omp parallel
  { Law*L=malloc(sizeof(Law)); Q*T=malloc((J+1)*sizeof(Q)),*E=malloc((J+1)*sizeof(Q));
    int J8=(J+8)/8*8; double*q=aligned_alloc(64,J8*8),*z2=aligned_alloc(64,J8*8),*G=malloc((NR+1)*8);
    #pragma omp for schedule(dynamic)
    for(int u=0;u<nms;u++){
      NEAR; mklaw(L,msk[u]); Q c=0; for(int b=0;b<NB;b++) c+=msk[u][b]*xe[b];
      for(int j=0;j<=J;j++) T[j]=stoploss(L,y[j],ey[j],&E[j]);
      double cu=q2up(c); volatile double tv=q2up(T[J]+E[J]);
      for(int j=0;j<J8;j++) q[j]=z2[j]=0;
      for(int j=0;j<=J;j++){ Q Dl=1,el=0,Dr=0,er=0;
        if(j>0){ Q h=(Q)y[j]-y[j-1]; Dl=(T[j-1]-T[j])/h; el=(E[j-1]+E[j])/h; }
        if(j<J){ Q h=(Q)y[j+1]-y[j]; Dr=(T[j]-T[j+1])/h; er=(E[j]+E[j+1])/h; }
        Q v=Dl-Dr+2*(el+er)+(Q)1e-30; if(v<0) die("negative hat mass"); q[j]=q2up(v); }
      UP; testup(); double A2=(double)AD*AD, N2=(double)AN*AN;       /* z = x AD^2/AN^2 */
      double tail=tv*A2/N2;
      for(int j=0;j<=J;j++){ double z=(cu+y[j])*A2/N2; z2[j]=z*z; }
      for(int i=0;i<=NR;i++){ double r=(double)i/RG; v8d r2=vset(r*r), a[4]={{0}};
        for(int j=0;j<J8;j+=8) a[(j>>3)&3]+= *(v8d*)(q+j) * vsqrt(r2+ *(v8d*)(z2+j));
        a[0]+=a[1]; a[2]+=a[3]; a[0]+=a[2]; double t=tail; for(int e=0;e<8;e++) t+=a[0][e]; G[i]=t; }
      for(int d=0;d<nd;d++){ const double*w=wr+(size_t)d*(NR+1); double t=0;
        for(int i=0;i<=NR;i++) t+=w[i]*G[i];
        Fd[u][d]=t/totd; }
      double*M=Fm+(size_t)u*C*PAD;
      for(int i=0;i<C;i++) for(int j=0;j<PAD;j++)
        M[i*PAD+j]= j<C ? Fd[u][did[cm[i][0]-cm[j][0]+8][cm[i][1]-cm[j][1]+8]] : 0;
    }
    free(L);free(T);free(E);free(q);free(z2);free(G);
  }
  free(wr);free(y);free(ey);
}

/* ---------- discrete states ----------
 * block = lag set Lam (bit q = lag q), cells listed from the oldest rank to the newest (newest = fastest index);
 * word = sum over lags q < mu of (bin of g_{t-q}) NB^q.
 * STORED: index = off[Lam] + (word*NREP + ridx[oldest cell])*C^(k-1) + other cells   (k >= 1; one place for k = 0). */
static int nbl, blk[256], bk[256], bmu[256], blag[256][MAXB]; static long boff[256], bnw[256];
static int blid[512]; static long powC[MAXB+2], powN[MAXDM+2], nstates, nfull; static hT*h;
static int KMAX[MAXDM+1], OLDL=99, OMAP[MAXNB];
static int gperm[12][MAXC], rep[MAXC], toG[MAXC], ridx[MAXC], repcell[MAXC], NREP;
static int GIX[12][64] __attribute__((aligned(64))), RIX[64] __attribute__((aligned(64)));
static uint16_t GIW[12][64] __attribute__((aligned(64)));
static void mksym(void){
  for(int c=0;c<C;c++) for(int g=0;g<12;g++){ int a=cm[c][0],b=cm[c][1],t; if(g>=6){t=a;a=b;b=t;}
    for(int i=0;i<g%6;i++){ t=a; a=-b; b=t+b; } int f=-1; for(int e=0;e<C;e++) if(cm[e][0]==a&&cm[e][1]==b) f=e; CK(f>=0); gperm[g][c]=f; }
  NREP=0;
  for(int c=0;c<C;c++){ int best=C,bg=0; for(int g=0;g<12;g++) if(gperm[g][c]<best){best=gperm[g][c];bg=g;} toG[c]=bg; rep[c]=best==c;
    if(rep[c]){ CK(bg==0); repcell[NREP]=c; ridx[c]=NREP++; } }
  for(int c=0;c<C;c++) CK(rep[gperm[toG[c]][c]]);
  for(int g=0;g<12;g++) for(int m=0;m<64;m++) GIW[g][m]=GIX[g][m]= m<C ? gperm[g][m] : 0;
  for(int m=0;m<64;m++) RIX[m]= m<C ? ridx[gperm[toG[m]][m]] : 0;
}
static int nwr, WK[8], WM[8], WBN[8], beff[256];
/* allowed words of a block are those with all digits < beff; they are stored by their rank (digits read in base beff) */
static inline long torank(int id,long w){ if(beff[id]==NB) return w; long r=0,p=1; for(int q=0;q<bmu[id];q++){ r+=(w%NB)*p; p*=beff[id]; w/=NB; } return r; }
static inline long fromrank(int id,long r){ if(beff[id]==NB) return r; long w=0,p=1; for(int q=0;q<bmu[id];q++){ w+=(r%beff[id])*p; p*=NB; r/=beff[id]; } return w; }
static void mkblocks(void){
  powC[0]=powN[0]=1; for(int i=1;i<MAXB+2;i++) powC[i]=powC[i-1]*C; for(int i=1;i<MAXDM+2;i++) powN[i]=powN[i-1]*NB;
  for(int s=0;s<(1<<(DM+1));s++){ blid[s]=-1; int k=__builtin_popcount(s); if(k>B||(s>>DM&1)) continue;
    int mu=0; for(int q=0;q<DM;q++) if(s>>q&1) mu=q;
    if(k>KMAX[mu]) continue;
    int id=nbl++; CK(id<256); blid[s]=id; blk[id]=s; bk[id]=k; int j=0; for(int q=DM-1;q>=0;q--) if(s>>q&1) blag[id][j++]=q;
    bmu[id]= k?blag[id][0]:0; beff[id]=NB; for(int r=0;r<nwr;r++) if(k>=WK[r]&&bmu[id]>=WM[r]&&WBN[r]+1<beff[id]) beff[id]=WBN[r]+1;
    bnw[id]=1; for(int q=0;q<bmu[id];q++) bnw[id]*=beff[id];
    boff[id]=nstates;
    nstates+= k? bnw[id]*NREP*powC[k-1] : 1; nfull+=bnw[id]*powC[k]; }
}
static inline v8d vgath(const hT*f,const int*ix){
#if defined(__AVX512F__) && !defined(H16)
  return (v8d)_mm512_cvtps_pd(_mm256_i32gather_ps(f,_mm256_loadu_si256((const __m256i*)ix),4));
#else
  v8d a; for(int i=0;i<8;i++) a[i]=HV(f[ix[i]]); return a;
#endif
}
/* value of h at a state without a new point: block base, cells o[0..n-1] from the oldest */
static inline double scnext(const hT*base,const int*o,int n,int CC){
  if(n==0) return HV(base[0]);
  const int*gp=gperm[toG[o[0]]]; long off=ridx[gp[o[0]]]; for(int z=1;z<n;z++) off=off*CC+gp[o[z]];
  return HV(base[off]); }
/* values of h at the states (old cells o[0..n-1], new cell m) for all m */
static inline void ldnext(const hT*base,const int*o,int n,int CC,int V,v8d*t){
  if(n==0){ for(int v=0;v<V;v++) t[v]=vgath(base,RIX+8*v); return; }
  int g=toG[o[0]]; const int*gp=gperm[g]; long off=ridx[gp[o[0]]]; for(int z=1;z<n;z++) off=off*CC+gp[o[z]];
  const hT*f=base+off*CC;
  if(g==0){ for(int v=0;v<V;v++) t[v]=vload(f+8*v); return; }
#if defined(__AVX512BW__) && defined(H16)
  { __m512i a0=_mm512_loadu_si512((const void*)f), a1=_mm512_loadu_si512((const void*)(f+32));
    for(int u=0;4*u<V;u++){ __m512i r=_mm512_permutex2var_epi16(a0,_mm512_load_si512((const void*)(GIW[g]+32*u)),a1);
      __m256i r0=_mm512_castsi512_si256(r), r1=_mm512_extracti64x4_epi64(r,1);
      t[4*u]=vcv16(_mm256_castsi256_si128(r0)); if(4*u+1<V) t[4*u+1]=vcv16(_mm256_extracti128_si256(r0,1));
      if(4*u+2<V) t[4*u+2]=vcv16(_mm256_castsi256_si128(r1)); if(4*u+3<V) t[4*u+3]=vcv16(_mm256_extracti128_si256(r1,1)); } }
#elif defined(__AVX512F__) && !defined(H16)
  /* the row f[0..C) permuted by g: load 64 places, permute inside the registers (faster than a gather) */
  __m512 a0=_mm512_loadu_ps(f),a1=_mm512_loadu_ps(f+16),a2=a0,a3=a1; if(CC>32){ a2=_mm512_loadu_ps(f+32); a3=_mm512_loadu_ps(f+48); }
  for(int u=0;2*u<V;u++){ __m512i ix=_mm512_load_si512((const void*)(GIX[g]+16*u));
    __m512 r=_mm512_permutex2var_ps(a0,ix,a1);
    if(CC>32){ __m512 r2=_mm512_permutex2var_ps(a2,ix,a3); r=_mm512_mask_blend_ps(_mm512_test_epi32_mask(ix,_mm512_set1_epi32(32)),r,r2); }
    t[2*u]=(v8d)_mm512_cvtps_pd(_mm512_castps512_ps256(r));
    if(2*u+1<V) t[2*u+1]=(v8d)_mm512_cvtps_pd(_mm256_castpd_ps(_mm512_extractf64x4_pd(_mm512_castps_pd(r),1))); }
#else
  for(int v=0;v<V;v++) t[v]=vgath(f,GIX[g]+8*v);
#endif
}
/* one choice list for a fixed (Lam, word, b) */
typedef struct { const hT*wait; int nn; struct{const hT*h; const double*F; int i;} nw[MAXB];
                 int no; struct{const hT*h; const double*F; int i,j;} od[MAXB*(MAXB-1)/2]; } Ch;
/* env WCAP="k:mu:b[,k:mu:b..]": a state with at least k waiting points and largest lag >= mu is allowed only if
   all its stored bins are <= b (a restriction of the rule, like KMAX) */
static inline int wok(int set,long wc){ int id=blid[set]; if(id<0) return 0;
  for(int r=0;r<nwr;r++) if(bk[id]>=WK[r]&&bmu[id]>=WM[r]){ long t=wc%powN[bmu[id]]; for(int q=0;q<bmu[id];q++){ if(t%NB>WBN[r]) return 0; t/=NB; } }
  return 1; }
static long coarsen(long w){ long r=0,p=1; for(int q=0;w;q++){ int d=w%NB; w/=NB; if(q>=OLDL) d=OMAP[d]; r+=d*p; p*=NB; } return r; }
static void mkchoices(int id,long word,int b,Ch*c){
  int k=bk[id], L[MAXB+1]; for(int i=0;i<k;i++) L[i]=blag[id][i]+1; L[k]=0;   /* lags in W */
  int full=0; for(int i=0;i<=k;i++) full|=1<<L[i];
  long w2=word*NB+b, w2c= OLDL<99 ? coarsen(w2) : w2;   /* costs of this step use w2, the next state keeps w2c */
  #define NEXT(set) (h+boff[blid[set]]+torank(blid[set],w2c%powN[bmu[blid[set]]])*(bk[blid[set]]?NREP*powC[bk[blid[set]]-1]:1))
  c->wait = wok(full,w2c) ? NEXT(full) : NULL;
  c->nn=c->no=0;
  for(int i=0;i<=k;i++) for(int j=i+1;j<=k;j++){
    int set=full&~(1<<L[i])&~(1<<L[j]); if(!wok(set,w2c)) continue;      /* not allowed (oldest must go, or KMAX) */
    int cnt[MAXNB]={0}; long t=w2/powN[L[j]]; for(int q=L[j];q<L[i];q++){ cnt[t%NB]++; t/=NB; }
    const double*F=Fm+(size_t)msid[mskey(cnt)]*C*PAD;
    if(j==k){ c->nw[c->nn].h=NEXT(set); c->nw[c->nn].F=F; c->nw[c->nn++].i=i; }
    else { c->od[c->no].h=NEXT(set); c->od[c->no].F=F; c->od[c->no].i=i; c->od[c->no++].j=j; } }
  if(!c->wait&&c->nn+c->no==0) die("a state without a decision (KMAX too tight)");
}
/* left side of (6.1) for all states of (Lam, word) with oldest cell c0, results in out[0..C^{k-1}) */
static inline __attribute__((always_inline)) void kern(const int CC,const int k,const Ch*ch,int c0,double*restrict out){
  const int V=(CC+7)/8; int c[MAXB+1]={c0}; long cnt=1; for(int i=1;i<k;i++) cnt*=CC;
  v8d last; { v8d t={0}; int r=CC-8*(V-1); for(int e=0;e<r;e++) t[e]=1; last=t; }  /* mask by factor 0/1, exact */
  for(long r=0;r<cnt;r++){
    double tot=0;
    for(int b=0;b<NB;b++){ const Ch*q=ch+b; v8d m[8],t[8]; int o[MAXB+1];
      if(q->wait) ldnext(q->wait,c,k,CC,V,m);
      else for(int v=0;v<V;v++) m[v]=vset(INFINITY);
      for(int e=0;e<q->nn;e++){ int i=q->nw[e].i; int n=0; for(int z=0;z<k;z++) if(z!=i) o[n++]=c[z];
        v8d x=vset(scnext(q->nw[e].h,o,n,CC)); const v8d*F=(const v8d*)(q->nw[e].F+c[i]*PAD);
        for(int v=0;v<V;v++) m[v]=vmin(m[v],x+F[v]); }
      for(int e=0;e<q->no;e++){ int i=q->od[e].i,j=q->od[e].j; v8d x=vset(q->od[e].F[c[i]*PAD+c[j]]);
        int n=0; for(int z=0;z<k;z++) if(z!=i&&z!=j) o[n++]=c[z];
        ldnext(q->od[e].h,o,n,CC,V,t); for(int v=0;v<V;v++) m[v]=vmin(m[v],x+t[v]); }
      v8d s=m[V-1]*last; for(int v=0;v<V-1;v++) s+=m[v];
      double tt=0; for(int e=0;e<8;e++) tt+=s[e];
      tot+=pq[b]*tt; }
    out[r]=tot;
    for(int i=k-1;i>0;i--){ if(++c[i]<CC) break; c[i]=0; }
  }
}
static void lhs(int k,const Ch*ch,int c0,double*out){
  #define K1(CC,kk) case kk: kern(CC,kk,ch,c0,out); return;
  #define KS(CC) switch(k){ K1(CC,0) K1(CC,1) K1(CC,2) K1(CC,3) K1(CC,4) K1(CC,5) K1(CC,6) }
  if(C==7) KS(7) else if(C==19) KS(19) else if(C==37) KS(37) else if(C==61) KS(61)
  die("kernel");
}
/* mode 0: update parity class par (stored states), h = LHS - g0, returns min/max of LHS-h_old
 * mode 1: no update, stored states; mode 2: no update, ALL states (every oldest cell) */
static void sweep(int mode,int par,double g0,double*mn,double*mx,long*count){
  double lo=INFINITY,hi=-INFINITY; long cn=0;
  for(int id=0;id<nbl;id++){ int k=bk[id]; if(mode==0&&(k&1)!=par) continue;
    int nc=k?(mode==2?C:NREP):1; long R=k?powC[k-1]:1;
    #pragma omp parallel reduction(min:lo) reduction(max:hi) reduction(+:cn)
    { UP; testup(); double*out=malloc(R*8); Ch ch[MAXNB];
      #pragma omp for collapse(2) schedule(dynamic,1)
      for(long w=0;w<bnw[id];w++) for(int ci=0;ci<nc;ci++){ int c0= k? (mode==2?ci:repcell[ci]) : 0;
        long word=fromrank(id,w);                          /* w is the rank of the word among the allowed ones */
        for(int b=0;b<NB;b++) mkchoices(id,word,b,ch+b);
        lhs(k,ch,c0,out);
        if(mode==2){ const hT*base=h+boff[id]+w*(k?NREP*R:1); int c[MAXB+1]={c0};
          for(long r=0;r<R;r++){ double x=scnext(base,c,k,C); if(!(x>=0)) die("h<0"); if(!(x<=3e38)) die("h not finite"); double d=out[r]-x; if(!(d<1e9)) die("bad value");
            if(d<lo) lo=d; if(d>hi) hi=d; for(int i=k-1;i>0;i--){ if(++c[i]<C) break; c[i]=0; } } }
        else { hT*H=h+boff[id]+(k?(w*NREP+ci)*R:0);
          for(long r=0;r<R;r++){ double x=HV(H[r]); double d=out[r]-x;
            if(!(d<1e9)) die("bad value");
            if(d<lo) lo=d; if(d>hi) hi=d; if(mode==0) H[r]=hput(out[r]-g0); } }
        cn+=R; }
      free(out); } }
  *mn=lo;*mx=hi;*count=cn;
}
static void shiftmin(double slack){
#ifndef H16
  float m=INFINITY;
  #pragma omp parallel for reduction(min:m)
  for(long i=0;i<nstates;i++) if(h[i]<m) m=h[i];
  double s=m-slack;
  #pragma omp parallel for
  for(long i=0;i<nstates;i++){ float x=(float)(h[i]-s); h[i]=x<0?0:x; }
#endif
}
int main(int ac,char**av){
  int tonly=0,na=0; char*ar[32];
  for(int i=1;i<ac;i++){ if(!strcmp(av[i],"-t")) tonly=1; else if(na<32) ar[na++]=av[i]; }
  if(na<7) die("usage: mnext AN AD RHO B DM n sweeps x_1 .. [-t]");
  AN=atoi(ar[0]);AD=atoi(ar[1]);RHO=atoi(ar[2]);B=atoi(ar[3]);DM=atoi(ar[4]);n=atoi(ar[5]); int sweeps=atoi(ar[6]);
  NB=na-7+1; CK(NB<=MAXNB&&B>=1&&B<=MAXB&&DM>=1&&DM<=MAXDM-1&&RHO>=1&&RHO<=4&&AN>0&&AN<1000&&AD>0&&AD<1000&&n>=1&&n<=400);
  { long s=1; for(int i=0;i<NB;i++) s*=DM+1; CK(s<=60000); }
  for(int q=0;q<=MAXDM;q++) KMAX[q]=B;
  if(getenv("KMAX")){ char*p=getenv("KMAX"); for(int q=0;q<DM&&*p;q++){ KMAX[q]=(int)strtol(p,&p,10); if(*p==',') p++; } }
  if(getenv("WCAP")){ char*p=getenv("WCAP"); while(*p&&nwr<8){ WK[nwr]=(int)strtol(p,&p,10); CK(*p==':'); p++; WM[nwr]=(int)strtol(p,&p,10); CK(*p==':'); p++; WBN[nwr]=(int)strtol(p,&p,10); nwr++; if(*p==',') p++; } }
  for(int b=0;b<MAXNB;b++) OMAP[b]=b;
  if(getenv("OLD")){ char*p=getenv("OLD"); OLDL=(int)strtol(p,&p,10); CK(*p==':'&&OLDL>=1); p++;
    for(int b=0;b<NB;b++){ OMAP[b]=(int)strtol(p,&p,10); if(*p==',') p++; CK(OMAP[b]>=b&&OMAP[b]<NB); } }
  NEAR; xe[0]=0; for(int b=1;b<NB;b++){ xe[b]=strtod(ar[6+b],NULL); CK(xe[b]-xe[b-1]>=(Q)0.01&&xe[b]<=8); }
  double t0=omp_get_wtime(); mktable(); NEAR;
  for(int b=0;b<NB;b++){ Q p=qexpm(xe[b])-(b<NB-1?qexpm(xe[b+1]):0); volatile double pu=q2up(p+(Q)1e-26); UP; volatile double z=pu/C; pq[b]=z; NEAR; }
  printf("a=%d/%d RHO=%d C=%d B=%d DM=%d NB=%d mesh n=%d; %d differences, %d multisets; table %.1fs\n",AN,AD,RHO,C,B,DM,NB,n,nd,nms,omp_get_wtime()-t0);
  if(getenv("DUMPT")){ FILE*f=fopen(getenv("DUMPT"),"w"); CK(f); UP;       /* the whole table, for check_kmax.py */
    for(int c=0;c<C;c++) fprintf(f,"C %d %d\n",cm[c][0],cm[c][1]);
    for(int u=0;u<nms;u++) for(int d=0;d<nd;d++){ fprintf(f,"F %d %d",dlist[d][0],dlist[d][1]); for(int b=0;b<NB;b++) fprintf(f," %d",msk[u][b]); fprintf(f," %.17g\n",Fd[u][d]); }
    fclose(f); NEAR; }
  if(tonly) return 0;
  mksym(); mkblocks();
  printf("KMAX:"); for(int q=0;q<DM;q++) printf(" %d",KMAX[q]); if(OLDL<99){ printf("  OLD from lag %d:",OLDL); for(int b=0;b<NB;b++) printf(" %d",OMAP[b]); } for(int r=0;r<nwr;r++) printf("  WCAP: %d or more points and lag >= %d only with bins <= %d;",WK[r],WM[r],WBN[r]); printf("\n");
  printf("lag sets %d, allowed discrete states %ld, stored %ld (%d of %d oldest cells), table h %.2f GB\n",nbl,nfull,nstates,NREP,C,nstates*1e-9*sizeof(hT)); fflush(stdout);
  h=calloc(nstates+128,sizeof(hT)); CK(h!=NULL);
#ifdef H16
  #pragma omp parallel for
  for(long i=0;i<nstates+128;i++) h[i]=hput(0);
#endif
  double lo[2],hi[2],g0=0.4; long cn; double tol=getenv("TOL")?atof(getenv("TOL")):5e-7;
  for(int s=1;s<=sweeps;s++){
    int end = s==sweeps;
    if(end) shiftmin(1e-3);
    for(int par=1;par>=0;par--) sweep(0,par,g0,&lo[par],&hi[par],&cn);
    if(s<=3||s%5==0||end||getenv("VERB")){ printf("sweep %d g0=%.10f  odd [%.9f,%.9f] even [%.9f,%.9f] %.0fs\n",s,g0,lo[1],hi[1],lo[0],hi[0],omp_get_wtime()-t0); fflush(stdout); }
    if(!end) g0=0.5*(g0+0.5*(lo[0]+hi[0]));
    if(!end&&s>3&&hi[0]-lo[0]<tol&&hi[1]-lo[1]<tol) sweeps=s+1;
  }
#ifndef H16
  { float m=INFINITY; for(long i=0;i<nstates;i++) if(h[i]<m) m=h[i]; if(m<0) shiftmin(0); }
#else
  { hT m=65535; for(long i=0;i<nstates;i++) if(h[i]<m) m=h[i]; HOFF=m*HS; }      /* a shift of h: now min h = 0 */
#endif
  for(int id=0;id<nbl;id++) for(long w=0;w<bnw[id];w++) CK(wok(blk[id],fromrank(id,w))&&torank(id,fromrank(id,w))==w);
  double mn,mx; sweep(1,0,0,&mn,&mx,&cn); CK(cn==nstates);
#ifdef H16
  printf("two-byte table: %ld values cut to the range\n",nclamp);
#endif
#ifndef H16
  { long bad=0;
    #pragma omp parallel for reduction(+:bad)
    for(long i=0;i<nstates;i++) if(!(h[i]>=0&&h[i]<=3e38f)) bad++;
    if(bad) die("a stored h is not a finite number >= 0"); }
#endif
  UP; printf("FLOAT STAGE (no certificate): %ld stored allowed states, LHS-h in [%.10f, %.10f]   %.0fs\n",cn,mn,mx,omp_get_wtime()-t0);
#ifndef H16
  if(getenv("HOUT")){     /* the table in the order of the interval program mcertr.c: lag sets by increasing mask;
                             inside a lag set (cells part) * (number of words) + rank of the word */
    FILE*f=fopen(getenv("HOUT"),"wb"); CK(f); long tot=0;
    for(int id=0;id<nbl;id++){ int k=bk[id]; long ncs=k?NREP*powC[k-1]:1, nw=bnw[id], step=(1L<<24)/nw+1; float*buf=malloc(step*nw*sizeof(float)); CK(buf);
      for(long c0=0;c0<ncs;c0+=step){ long c1=c0+step<ncs?c0+step:ncs;
        #pragma omp parallel for
        for(long w=0;w<nw;w++){ const hT*src=h+boff[id]+w*ncs; for(long cs=c0;cs<c1;cs++) buf[(cs-c0)*nw+w]=src[cs]; }
        CK(fwrite(buf,sizeof(float),(c1-c0)*nw,f)==(size_t)((c1-c0)*nw)); tot+=(c1-c0)*nw; }
      free(buf); }
    CK(fclose(f)==0&&tot==nstates); printf("HOUT: %ld numbers written\n",tot); fflush(stdout); }
#endif
  if(getenv("FULL")){ if(OLDL<99) die("FULL=1 is not defined together with OLD");
    sweep(2,0,0,&mn,&mx,&cn); CK(cn==nfull); CK(mn>-1e9&&mx<1e9);
    printf("ALL %ld allowed states: LHS-h in [%.10f, %.10f]   %.0fs\ng* <= %.10f  (%a)\n",cn,mn,mx,omp_get_wtime()-t0,mx,mx); }
  NEAR;
  return 0;
}
