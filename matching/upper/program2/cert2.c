/* cert2.c - second, independent program for the finite check of NOTE.md (sections 4-8).
 *
 * usage: cert2 AN AD RHO B DM n sweeps x_1 ... x_{NB-1} [-d dumpfile] [-p] [-t]
 *   a = AN/AD, RHO = 1,2,3, bin edges E_b = x_b/lam (x_b decimal), n = mesh of the hexagon (see TABLE),
 *   -d: dump tables for sim2, -p: print all Fbar with one or two gaps, -t: stop after the table.
 *
 * ROUNDING CONVENTION
 *   (R1) All double arithmetic that enters the result runs with fesetround(FE_UPWARD) in every thread
 *        (macro UP), on sums, products, quotients and square roots of numbers >= 0; so every value is >= the
 *        exact one. A difference x - y is formed only where the upper bound of x and the exact stored y are
 *        used.  Flags: -frounding-math -ffp-contract=off -fno-fast-math.
 *   (R2) __float128 is used, in round-to-nearest, only for the law of the heights (stop-loss function) and for
 *        p_b. An a posteriori error bound 1e-24 * (sum of absolute values of terms) is added; then the number
 *        is converted to double and moved two steps up with nextafter.
 *   (R3) Lateral weights are exact integers.
 *
 * TABLE  Fbar >= F(d; word),  F = E sqrt(|Delta|^2 + Z^2).   lam-units: x = lam z, so gaps are Exp(1).
 *   (T1) Lateral. Cut the hexagon Hx (side w) into 6 n^2 equilateral triangles of side w/n. For a convex f and
 *        a triangle with vertices V_1,V_2,V_3: mean of f over it <= (f(V_1)+f(V_2)+f(V_3))/3 (write v by
 *        barycentric coordinates, each of mean 1/3). So a uniform point v of Hx may be replaced by a random
 *        mesh vertex with weight (number of triangles at the vertex)/(18 n^2): 6 inside, 3 on a side, 2 at a
 *        corner. Do this first for v, then for v' (f = sqrt(|v-v'+z(d)|^2+Z^2) is convex in each). The
 *        law of v - v' is then the autocorrelation of an integer array on the triangular lattice, computed
 *        exactly, and |v - v' + z(d)|^2 = (w/n)^2 (P^2+PQ+Q^2) with integers P, Q. No rhombi, no X_0,X_1,X_2.
 *   (T2) Heights. Z = c + Y, c = sum of lower bin edges, Y >= 0. phi(y) = sqrt(r^2+(c+y)^2) is convex, increasing,
 *        with slope <= 1. For a grid 0 = y_0 < ... < y_J it is below its chords on [0,y_J] and below
 *        phi(y_J)+(y-y_J) beyond. With the stop-loss function T(y) = E (Y-y)_+ and D_j=(T(y_{j-1})-T(y_j))/(y_j-y_{j-1})
 *        the mean of the hat function at y_j is q_0 = 1-D_1, q_j = D_j-D_{j+1}, q_J = D_J. So
 *            E phi(Y) <= sum_j q_j phi(y_j) + T(y_J).
 *        T has a closed form: Y has density e^{-y} P(y)/norm where P is the inverse Laplace transform of
 *        prod_b ((1-e^{-len_b s})/s)^{k_b} (1/s)^{k_last}, i.e. a signed sum of truncated powers (y-s)_+^{l-1}/(l-1)!.
 *        The whole word is treated at once; bin edges need not be on the grid.
 *   (T3) G(r) = bound of (T2) is convex and nondecreasing in r (nonnegative combination of norms), so it is below its
 *        chords on the grid r_i = i/2048; the lateral law is pushed on that grid with weights (1-th), th.
 *        A radius beyond the grid stops the program.
 *   All 1+6*... differences d = m-m' are computed separately; no symmetry of F is used except that F depends only
 *   on d and on the multiset of the bins (Z is a sum of independent variables).
 *
 * TABLE h: stored as float for ALL discrete states (no symmetry is used in the final check). Value iteration
 *   uses that |U| changes parity at every step: the states with |U| odd are updated from those with |U| even and
 *   vice versa, so no damping is needed. Sweeps only treat states whose oldest cell is an orbit
 *   representative and copy to the others; that is a choice of h only.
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
#ifdef __AVX512F__
static inline v8d vmin(v8d a, v8d b){ return (v8d)_mm512_min_pd((__m512d)a,(__m512d)b); }
static inline v8d vsqrt(v8d a){ return (v8d)_mm512_sqrt_pd((__m512d)a); }
static inline v8d vload(const float*p){ return (v8d)_mm512_cvtps_pd(_mm256_loadu_ps(p)); }
#else
static inline v8d vmin(v8d a, v8d b){ for(int i=0;i<8;i++) if(b[i]<a[i]) a[i]=b[i]; return a; }
static inline v8d vsqrt(v8d a){ for(int i=0;i<8;i++) a[i]=sqrt(a[i]); return a; }
static inline v8d vload(const float*p){ v8d a; for(int i=0;i<8;i++) a[i]=p[i]; return a; }
#endif
static inline v8d vset(double x){ return (v8d){x,x,x,x,x,x,x,x}; }
/* The compiler could in principle move arithmetic on local variables across fesetround (GCC has no FENV_ACCESS);
 * so values that cross a mode change go through volatile or through the heap, and each thread tests the mode. */
static void die(const char*s){ fprintf(stderr,"STOP: %s\n",s); exit(1); }
#define CK(c) do{ if(!(c)) die(#c); }while(0)

enum { MAXB=5, MAXDM=8, MAXNB=6, MAXC=37, PAD=40 };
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
static int nd, dlist[200][2], did[13][13];
static double (*Fd)[200];             /* Fd[ms][d] */
static double *Fm;                    /* Fm[ms*C*PAD + c*PAD + c'] */
static int hexw(int p,int q){ int s=p+q; int ap=abs(p),aq=abs(q),as=abs(s);
  if(ap>n||aq>n||as>n) return 0;
  int e=(ap==n)+(aq==n)+(as==n); return e==0?6:e==1?3:2; }
static void mktable(void){
  /* cells and differences */
  C=0; for(int i=-3;i<=3;i++) for(int j=-3;j<=3;j++) if(i*i+i*j+j*j<=RHO*RHO){ cm[C][0]=i; cm[C][1]=j; C++; }
  CK(C==3*RHO*RHO+3*RHO+1);
  memset(did,-1,sizeof did); nd=0;
  for(int i=0;i<C;i++) for(int j=0;j<C;j++){ int a=cm[i][0]-cm[j][0],b=cm[i][1]-cm[j][1];
    if(did[a+6][b+6]<0){ did[a+6][b+6]=nd; dlist[nd][0]=a; dlist[nd][1]=b; nd++; } }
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
        M[i*PAD+j]= j<C ? Fd[u][did[cm[i][0]-cm[j][0]+6][cm[i][1]-cm[j][1]+6]] : 0;
    }
    free(L);free(T);free(E);free(q);free(z2);free(G);
  }
  free(wr);free(y);free(ey);
}

/* ---------- discrete states ----------
 * block = lag set Lam (bit q = lag q), cells listed from the oldest rank to the newest (newest = fastest index);
 * word = sum over lags q < mu of (bin of g_{t-q}) NB^q.  index = off[Lam] + word*C^k + cells. */
static int nbl, blk[256], bk[256], bmu[256], blag[256][MAXB]; static long boff[256], bnw[256];
static int blid[256]; static long powC[MAXB+2], powN[MAXDM+2], nstates; static float*h;
static void mkblocks(void){
  powC[0]=powN[0]=1; for(int i=1;i<MAXB+2;i++) powC[i]=powC[i-1]*C; for(int i=1;i<MAXDM+2;i++) powN[i]=powN[i-1]*NB;
  for(int s=0;s<(1<<DM);s++){ blid[s]=-1; int k=__builtin_popcount(s); if(k>B) continue;
    int id=nbl++; blid[s]=id; blk[id]=s; bk[id]=k; int j=0; for(int q=DM-1;q>=0;q--) if(s>>q&1) blag[id][j++]=q;
    bmu[id]= k?blag[id][0]:0; bnw[id]=powN[bmu[id]]; boff[id]=nstates; nstates+=bnw[id]*powC[k]; }
}
/* one choice list for a fixed (Lam, word, b) */
typedef struct { const float*wait; int nn; struct{const float*h; const double*F; int i;} nw[MAXB];
                 int no; struct{const float*h; const double*F; int i,j;} od[MAXB*(MAXB-1)/2]; } Ch;
static void mkchoices(int id,long word,int b,Ch*c){
  int k=bk[id], L[MAXB+1]; for(int i=0;i<k;i++) L[i]=blag[id][i]+1; L[k]=0;   /* lags in W */
  int full=0; for(int i=0;i<=k;i++) full|=1<<L[i];
  long w2=word*NB+b; int forced = full>>DM&1;
  #define NEXT(set) (h+boff[blid[set]]+(w2%powN[bmu[blid[set]]])*powC[bk[blid[set]]])
  c->wait = (!forced && k+1<=B) ? NEXT(full) : NULL;
  c->nn=c->no=0;
  for(int i=0;i<=k;i++) for(int j=i+1;j<=k;j++){ if(forced&&i!=0) continue;     /* oldest is number 0 */
    int cnt[MAXNB]={0}; long t=w2/powN[L[j]]; for(int q=L[j];q<L[i];q++){ cnt[t%NB]++; t/=NB; }
    const double*F=Fm+(size_t)msid[mskey(cnt)]*C*PAD; int set=full&~(1<<L[i])&~(1<<L[j]); CK(blid[set]>=0);
    if(j==k){ c->nw[c->nn].h=NEXT(set); c->nw[c->nn].F=F; c->nw[c->nn++].i=i; }
    else { c->od[c->no].h=NEXT(set); c->od[c->no].F=F; c->od[c->no].i=i; c->od[c->no++].j=j; } }
}
/* left side of (6.1) for all states of (Lam, word) with oldest cell c0, results in out[0..C^{k-1}) */
static inline __attribute__((always_inline)) void kern(const int CC,const int k,const Ch*ch,int c0,double*restrict out){
  const int V=(CC+7)/8; int c[MAXB+1]={c0}; long cnt=1; for(int i=1;i<k;i++) cnt*=CC;
  v8d last; { v8d t={0}; int r=CC-8*(V-1); for(int e=0;e<r;e++) t[e]=1; last=t; }  /* mask by factor 0/1, exact */
  for(long r=0;r<cnt;r++){
    long full=0; for(int i=0;i<k;i++) full=full*CC+c[i];
    long wo[MAXB+1]={0}; long hi=0,p=cnt; /* index without digit i */
    for(int i=0;i<k;i++){ long lo=full%p; wo[i]=hi*p+lo; hi=hi*CC+c[i]; p/=CC; if(p<1)p=1; }
    double tot=0;
    for(int b=0;b<NB;b++){ const Ch*q=ch+b; v8d m[5];
      if(q->wait){ const float*f=q->wait+full*CC; for(int v=0;v<V;v++) m[v]=vload(f+8*v); }
      else for(int v=0;v<V;v++) m[v]=vset(INFINITY);
      for(int e=0;e<q->nn;e++){ int i=q->nw[e].i; v8d x=vset(q->nw[e].h[wo[i]]); const v8d*F=(const v8d*)(q->nw[e].F+c[i]*PAD);
        for(int v=0;v<V;v++) m[v]=vmin(m[v],x+F[v]); }
      for(int e=0;e<q->no;e++){ int i=q->od[e].i,j=q->od[e].j; v8d x=vset(q->od[e].F[c[i]*PAD+c[j]]);
        long ix=0; for(int z=0;z<k;z++) if(z!=i&&z!=j) ix=ix*CC+c[z];
        const float*f=q->od[e].h+ix*CC; for(int v=0;v<V;v++) m[v]=vmin(m[v],x+vload(f+8*v)); }
      v8d s=m[V-1]*last; for(int v=0;v<V-1;v++) s+=m[v];
      double t=0; for(int e=0;e<8;e++) t+=s[e];
      tot+=pq[b]*t; }
    out[r]=tot;
    for(int i=k-1;i>0;i--){ if(++c[i]<CC) break; c[i]=0; }
  }
}
static void lhs(int k,const Ch*ch,int c0,double*out){
  #define K1(CC,kk) case kk: kern(CC,kk,ch,c0,out); return;
  #define KS(CC) switch(k){ K1(CC,0) K1(CC,1) K1(CC,2) K1(CC,3) K1(CC,4) K1(CC,5) }
  if(C==7) KS(7) else if(C==19) KS(19) else if(C==37) KS(37)
  die("kernel");
}
/* symmetry (for the choice of h only) */
static int gperm[12][MAXC], rep[MAXC], toG[MAXC];
static void mksym(void){
  for(int c=0;c<C;c++) for(int g=0;g<12;g++){ int a=cm[c][0],b=cm[c][1],t; if(g>=6){t=a;a=b;b=t;}
    for(int i=0;i<g%6;i++){ t=a; a=-b; b=t+b; } int f=-1; for(int e=0;e<C;e++) if(cm[e][0]==a&&cm[e][1]==b) f=e; CK(f>=0); gperm[g][c]=f; }
  for(int c=0;c<C;c++){ int best=C,bg=0; for(int g=0;g<12;g++) if(gperm[g][c]<best){best=gperm[g][c];bg=g;} toG[c]=bg; rep[c]=best==c; }
}
static void expand(int par){
  for(int id=0;id<nbl;id++) if(bk[id]&&(bk[id]&1)==par){ int k=bk[id]; long R=powC[k-1];
    #pragma omp parallel for collapse(2) schedule(static)
    for(long w=0;w<bnw[id];w++) for(int c0=0;c0<C;c0++){ if(rep[c0]) continue; const int*g=gperm[toG[c0]];
      float*base=h+boff[id]+w*powC[k]; float*D=base+c0*R; const float*S=base+g[c0]*R;
      if(k==1){ D[0]=S[0]; continue; }
      for(long r=0;r<R/C;r++){ long t=r,x=0,p=1; for(int i=0;i<k-2;i++){ x+=g[t%C]*p; p*=C; t/=C; }
        for(int m=0;m<C;m++) D[r*C+m]=S[x*C+g[m]]; } } }
}
/* mode 0: update parity class par (representatives), h = LHS - g0, returns min/max of LHS-h_old
 * mode 1: check all states; returns max of LHS-h, counts states */
static void sweep(int mode,int par,double g0,double*mn,double*mx,long*count){
  double lo=INFINITY,hi=-INFINITY; long cn=0;
  for(int id=0;id<nbl;id++){ int k=bk[id]; if(mode==0&&(k&1)!=par) continue;
    int nc=k?C:1; long R=k?powC[k-1]:1;
    #pragma omp parallel reduction(min:lo) reduction(max:hi) reduction(+:cn)
    { UP; testup(); double*out=malloc(R*8); Ch ch[MAXNB];
      #pragma omp for collapse(2) schedule(dynamic,1)
      for(long w=0;w<bnw[id];w++) for(int c0=0;c0<nc;c0++){ if(mode==0&&k&&!rep[c0]) continue;
        for(int b=0;b<NB;b++) mkchoices(id,w,b,ch+b);
        lhs(k,ch,c0,out); float*H=h+boff[id]+w*powC[k]+c0*R;
        for(long r=0;r<R;r++){ double x=H[r]; if(mode==1&&!(x>=0)) die("h<0"); double d=out[r]-x;   /* rounded up */
          if(!(d<1e9)) die("bad value");
          if(d<lo) lo=d; if(d>hi) hi=d; if(mode==0) H[r]=(float)(out[r]-g0); }
        cn+=R; }
      free(out); } }
  *mn=lo;*mx=hi;*count=cn;
}
static void shiftmin(double slack){
  float m=INFINITY;
  #pragma omp parallel for reduction(min:m)
  for(long i=0;i<nstates;i++) if(h[i]<m) m=h[i];
  double s=m-slack;
  #pragma omp parallel for
  for(long i=0;i<nstates;i++){ float x=(float)(h[i]-s); h[i]=x<0?0:x; }
}
int main(int ac,char**av){
  char*dump=NULL; int pr=0,tonly=0,na=0; char*ar[32];
  for(int i=1;i<ac;i++){ if(!strcmp(av[i],"-d")&&i+1<ac) dump=av[++i]; else if(!strcmp(av[i],"-p")) pr=1; else if(!strcmp(av[i],"-t")) tonly=1;
    else if(na<32) ar[na++]=av[i]; }
  if(na<7) die("usage: cert2 AN AD RHO B DM n sweeps x_1 .. [-d file] [-p] [-t]");
  AN=atoi(ar[0]);AD=atoi(ar[1]);RHO=atoi(ar[2]);B=atoi(ar[3]);DM=atoi(ar[4]);n=atoi(ar[5]); int sweeps=atoi(ar[6]);
  NB=na-7+1; CK(NB<=MAXNB&&B>=1&&B<=MAXB&&DM>=1&&DM<=MAXDM-1&&RHO>=1&&RHO<=3&&AN>0&&AN<1000&&AD>0&&AD<1000&&n>=1&&n<=400);
  { long s=1; for(int i=0;i<NB;i++) s*=DM+1; CK(s<=60000); }
  NEAR; xe[0]=0; for(int b=1;b<NB;b++){ xe[b]=strtod(ar[6+b],NULL); CK(xe[b]-xe[b-1]>=(Q)0.01&&xe[b]<=8); }
  double t0=omp_get_wtime(); mktable(); NEAR;
  for(int b=0;b<NB;b++){ Q p=qexpm(xe[b])-(b<NB-1?qexpm(xe[b+1]):0); volatile double pu=q2up(p+(Q)1e-26); UP; volatile double z=pu/C; pq[b]=z; NEAR; }
  printf("a=%d/%d RHO=%d C=%d B=%d DM=%d NB=%d mesh n=%d; %d differences, %d multisets; table %.1fs\n",AN,AD,RHO,C,B,DM,NB,n,nd,nms,omp_get_wtime()-t0);
  if(pr){ UP; for(int u=0;u<nms;u++){ int l=0; for(int b=0;b<NB;b++) l+=msk[u][b]; if(l>2) continue;
    for(int d=0;d<nd;d++){ printf("F %d  %d %d  ",l,dlist[d][0],dlist[d][1]); for(int b=0;b<NB;b++) for(int e=0;e<msk[u][b];e++) printf("%d ",b); printf(" %.10f\n",Fd[u][d]); } } NEAR; }
  if(tonly) return 0;
  mkblocks(); mksym(); printf("discrete states %ld, table h %.2f GB\n",nstates,nstates*4e-9); fflush(stdout);
  h=calloc(nstates+64,4); CK(h!=NULL);
  double lo[2],hi[2],g0=0.4; long cn;
  for(int s=1;s<=sweeps;s++){
    int end = s==sweeps;
    if(end) shiftmin(1e-3);
    for(int par=1;par>=0;par--){ sweep(0,par,g0,&lo[par],&hi[par],&cn); expand(par); }
    if(s<=3||s%5==0||end){ printf("sweep %d g0=%.10f  odd [%.9f,%.9f] even [%.9f,%.9f] %.0fs\n",s,g0,lo[1],hi[1],lo[0],hi[0],omp_get_wtime()-t0); fflush(stdout); }
    if(!end) g0=0.5*(g0+0.5*(lo[0]+hi[0]));
    if(!end&&s>3&&hi[0]-lo[0]<5e-7&&hi[1]-lo[1]<5e-7) sweeps=s+1;
  }
  { float m=INFINITY; for(long i=0;i<nstates;i++) if(h[i]<m) m=h[i]; if(m<0) shiftmin(0); }
  double mn,mx; sweep(1,0,0,&mn,&mx,&cn); CK(cn==nstates);
  UP; printf("CHECK: %ld states visited, LHS-h in [%.10f, %.10f]\ng* <= %.10f  (%a)   %.0fs\n",cn,mn,mx,mx,mx,omp_get_wtime()-t0); NEAR;
  if(dump){ FILE*f=fopen(dump,"wb"); CK(f); int hd[8]={AN,AD,RHO,C,B,DM,NB,nms}; fwrite(hd,4,8,f); double xd[MAXNB]; for(int b=0;b<NB;b++) xd[b]=(double)xe[b]; fwrite(xd,8,NB,f);
    fwrite(cm,4,2*C,f); for(int u=0;u<nms;u++){ fwrite(msk[u],4,NB,f); fwrite(Fm+(size_t)u*C*PAD,8,C*PAD,f);} fwrite(&nstates,8,1,f); fwrite(h,4,nstates,f); fclose(f); }
  return 0;
}
