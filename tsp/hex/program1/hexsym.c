/* Certified upper bound g* for the buffer rule in columns of HEXAGONAL cross-section (HEXNOTE.md), post-decision
   form.  beta_TSP(3) <= g*.   One rounding mode: FE_DOWNWARD everywhere (iv.h); upper ends by negation.

   usage: hexsym AN AD G B DM UN UD NT ZT sweeps E_1 ... E_{NB-1}
     a = AN/AD, lam = a^2 = area of the hexagon.  Side of the hexagon s with s^2 = 2 sqrt(3) a^2 / 9.
     The hexagon is cut into 3 rhombi, each into G x G small rhombi of side w = s/G: C = 3 G^2 cells.
     Cell (k,i,j), k = 0,1,2, 0 <= i,j < G, index k G^2 + i G + j: the points w ((i+s') e_k + (j+t') e_{k+1}),
     0 <= s',t' <= 1, with e_0 = (1,0), e_1 = (-1/2, sqrt(3)/2), e_2 = -e_0 - e_1 (indices mod 3).
     u = UN/UD is the lattice step for heights; the bin edges are e_b = E_b * u (integers E_b), e_NB = infinity.
     NT: sub-intervals per cell side for the lateral coordinates.  ZT: lattice cells used above the last edge.
   Steps (HEXNOTE.md, sections H4 to H6):
     1. Fbar(c,c'; bins) >= F for every ordered pair of cells.
        Heights: as in the square case, each gap is replaced by its two-point lattice law (the function is convex in
        each gap), with the atom and the additive constant for the unbounded part of the last bin.  This gives a
        discrete measure nu >= 0 and Hlat(r) = sum_z nu(z) sqrt(r^2 + z^2), convex and increasing in r >= 0.
        Lateral: the difference of the two points is w (X_0 e_0 + X_1 e_1 + X_2 e_2) with X_0, X_1, X_2 independent;
        X_m is 0, or o + U, or -(o' + U'), or o - o' + (U - U') (U, U' uniform on [0,1], o, o' the cell offsets along
        e_m).  r^2 = w^2 (A^2 + B^2 - A B), A = X_0 - X_2, B = X_1 - X_2.  Hlat(r) is a convex function of the
        difference vector, which is affine in each X_m, so each X_m may be replaced on each sub-interval of length
        1/NT by the two-point law with the same mass and mean (weights rounded up).
        r-grid: r_k = k/1024.  Hlat(r) <= Hlat(rup) <= (1-th) Hlat(r_k) + th Hlat(r_k+1) for rup >= r in
        [r_k, r_k+1] (increasing, convex).  So Fbar = sum_k W(c,c')[k] Hbar[k] + (constants of the last bin),
        where W collects the lateral weights times (1-th), th, and Hbar[k] >= Hlat(r_k).  All rounded up.
     2. pbar_b >= p_b, qbar >= 1/C.
     3. h: float value iteration, shifted to min 0 (not part of the proof).
     4. g* by the post-decision form below, rounded up.
   Post-decision form (the same inequality as (5.1) at the policy's choice):
     a table e >= 0 is stored on the post-decision states p = (state after the choice of u, before the new point);
     h(s) := min over allowed u of [ Fbar(s,u) + e(p(s,u)) ]   (computed with upward rounding; h >= 0);
     g*   := max over all p of [ sum_d qbar pbar_b h(p.d) - e(p) ]   (p.d = the state after the new data d).
     For the minimising u:  Fbar(s,u) + sum_d qbar pbar_b h(s'(s,u,d)) <= Fbar(s,u) + e(p(s,u)) + g* <= h(s) + g*.
   THIS FILE is hexcert.c with two changes, both in the part after the table Fbar:
   (a) Storage by pairs of cells.  e is ANY table >= 0.  We take e(p) = T[g_p . p], where g_p is the first of the 6
   maps of the cell pattern (rotations by 0, 120, 240 degrees; then the reflection (k,i,j) -> (-k,j,i) followed by
   the same rotations) for which the pair (g c, g c1) is smallest (as the number g c * C + g c1), c the cell of the
   current point of p and c1 the cell of its newest unvisited point; g_p is applied to all cells of p, and T is a
   single-precision table on the post-decision states whose pair (c, c1) is the smallest of its orbit.  This is a
   choice of e, nothing else: the inequality is checked at EVERY post-decision state p, and through p.d at every
   state.  (The proof does not use that the maps are symmetries.)  NOSYM=1 in the environment uses the identity
   only, so that every post-decision state has its own place (for tests).
   (b) Fewer configurations.  A configuration is (lags of the B unvisited points, among them lag 0; lag f of the
   current point).  hexcert.c takes all of them.  Here only those with lag 1 among the unvisited lags or f = 1 are
   taken: the point of lag 1 was the newest point at the last decision, so it is unvisited or it is the point just
   visited.  This set contains the start configuration (lags 0..B-1, f = B) and is closed under the steps: after a
   step the point that had lag 0 has lag 1, and it is unvisited or current.  The program looks up every allowed
   step and stops if a target is missing.  ALLCFG=1 takes all configurations as hexcert.c does (for tests).
   The float iteration and all guards are those of hexcert.c.
   CKPT=file in the environment: the table T is read from the file if it exists and written to it every 5 sweeps.
     The file starts with a header (all arguments and the table length); a file with another header is not used.
     Entries that are not finite numbers >= 0 are set to 0 on reading.
   Guard: the table must consist of finite numbers >= 0 when the final sweep starts (nothing writes to it during
     that sweep), and every residual of the final sweep must be a finite number; otherwise the program prints
     FAILED and no bound.  SELFTEST_INF=1 in the environment puts +infinity into the table before the final sweep,
     to test this guard: the run must then end with FAILED.
   EVAL=n in the environment: direct simulation of the policy on n points (float check, not part of the proof).
   TABLEONLY=1: print the table entries with at most 2 gaps and stop (for outside checks). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <fenv.h>
#include <omp.h>
#include "ivexp.h"
#pragma omp threadprivate(iv_fail)
static int anyfail=0;
static int G,B,DM,NB,C,NT,ZT; static long Ed[16];
static I Ia,Ilam,Iu; static double pbar[16],pflo[16],edgef[16],af,lamf;
static long pw[16],cp[8]; static double *E[16];
#define MAXCFG 4096
static int ncfg,cfgU[MAXCFG][8],cfgF[MAXCFG],cfgL[MAXCFG]; static long off[MAXCFG];
/* the 6 symmetries of the pattern of 3 G^2 rhombic cells: g = m + 3 eps; first the reflection (if eps), then m rotations */
static int NSYMU=6, NPR, perm[6][64]; static int pgof[64*64], pidx[64*64];   /* per ordered pair of cells: the map, and the place of a smallest pair */
static void sym_setup(void){
    int GG=G*G;
    for(int g=0;g<6;g++) for(int c=0;c<C;c++){ int k=c/GG,i=(c%GG)/G,j=c%G; if(g>=3){ k=(3-k)%3; int t=i;i=j;j=t; } k=(k+g%3)%3; perm[g][c]=k*GG+i*G+j; }
    NPR=0; for(int a=0;a<C;a++) for(int b=0;b<C;b++){ int best=a*C+b, bg=0; for(int g=1;g<NSYMU;g++){ int v=perm[g][a]*C+perm[g][b]; if(v<best){ best=v; bg=g; } }
        pgof[a*C+b]=bg; pidx[a*C+b]=(bg==0)? NPR++ : -1; }
}
/* place in T of the post-decision state of configuration q with current cell c, the other cells o[0..B-2] (o[0] the newest) and bins word gc */
static inline long place(int q,int c,const int *o,long gc,long L1){ int g=pgof[c*C+o[0]]; long r=pidx[perm[g][c]*C+perm[g][o[0]]];
    for(int i=1;i<B-1;i++) r=r*C+perm[g][o[i]]; return off[q]+r*L1+gc; }
static int findcfg(int *U,int f){ for(int q=0;q<ncfg;q++){ if(cfgF[q]!=f) continue; int ok=1; for(int k=0;k<B;k++) if(cfgU[q][k]!=U[k]) ok=0; if(ok) return q; } return -1; }
static inline double up_sqrt(double x){ return nextafter(sqrt(x),INFINITY); }

/* lattice law of one gap in bin b: weights wz[b][k] at height k*u, k = 0..nz[b]-1 (upper bounds), and eps[b] */
static double *wz[16]; static long nz[16]; static double epsb[16];
/* lateral nodes: t_i = -1 + i/NT, i = 0..2NT, weights wt[i] (upper bounds) of the triangular law of U - U';
   nodes i/NT, i = 0..NT, weights wu[i] (upper bounds) of the two-point laws of a uniform variable on [0,1] */
static double *wt,*wu;
#define RSC 1024.0                                      /* r-grid: r_k = k / RSC, k = 0..NR */
static long NR; static double *Wp;                      /* Wp[(c*C+c')*(NR+1) + k] */
static double *RG2,*Z2; static long nZ2;                /* r_k^2 (exact), upper bounds of (k u)^2 */
static I Iw2;                                           /* enclosure of w^2 */
/* multiset tables */
static double *Fms[16]; static long nms[16];           /* Fms[len][ (c*C+c')*nms[len] + rank ] */
static long msrank(int len,const int *srt){ /* rank of a nondecreasing word in lexicographic order */
    long r=0; int prev=0; for(int i=0;i<len;i++){ for(int v=prev;v<srt[i];v++){ /* count words with this digit v at position i */
            long cnt=1; int rem=len-i-1, m=NB-v; /* multisets of size rem from m symbols: C(rem+m-1, rem) */
            for(int j=1;j<=rem;j++){ cnt=cnt*(m-1+j)/j; }
            r+=cnt; } prev=srt[i]; } return r; }
/* lateral weights of one ordered pair of cells, put on the r-grid */
static int lateral_pair(int c,int cq,double *W){
    int GG=G*G, k1=c/GG, o1[3]={0,0,0}, h1[3]={0,0,0}, k2=cq/GG, o2[3]={0,0,0}, h2[3]={0,0,0}, bad=0;
    h1[k1]=1; o1[k1]=(c%GG)/G; h1[(k1+1)%3]=1; o1[(k1+1)%3]=c%G;
    h2[k2]=1; o2[k2]=(cq%GG)/G; h2[(k2+1)%3]=1; o2[(k2+1)%3]=cq%G;
    long nn[3]; long *val[3]; const double *wg[3]; static const double one=1.0;
    for(int m=0;m<3;m++){                                 /* X_m in units of 1/NT: integer nodes val[m][.], weights wg[m][.] */
        if(h1[m]&&h2[m]){ nn[m]=2*NT+1; val[m]=malloc(sizeof(long)*nn[m]); wg[m]=wt; for(long q=0;q<nn[m];q++) val[m][q]=(long)NT*(o1[m]-o2[m])+(q-NT); }
        else if(h1[m]){ nn[m]=NT+1; val[m]=malloc(sizeof(long)*nn[m]); wg[m]=wu; for(long q=0;q<nn[m];q++) val[m][q]=(long)NT*o1[m]+q; }
        else if(h2[m]){ nn[m]=NT+1; val[m]=malloc(sizeof(long)*nn[m]); wg[m]=wu; for(long q=0;q<nn[m];q++) val[m][q]=-((long)NT*o2[m]+q); }
        else { nn[m]=1; val[m]=malloc(sizeof(long)); val[m][0]=0; wg[m]=&one; } }
    for(long k=0;k<=NR;k++) W[k]=0;
    I inv=idiv(Iw2,isqr(ip((double)NT)));                 /* w^2 / NT^2 */
    for(long q0=0;q0<nn[0];q0++) for(long q1=0;q1<nn[1];q1++){ double w01=up_mul(wg[0][q0],wg[1][q1]);
        for(long q2=0;q2<nn[2];q2++){ long A=val[0][q0]-val[2][q2], Bq=val[1][q1]-val[2][q2]; long Q=A*A+Bq*Bq-A*Bq;   /* exact integers */
            if(Q<0){ bad=1; continue; }
            double rup=isqrt(imul(inv,ip((double)Q))).hi;                           /* >= the lateral distance at this node */
            double t=rup*RSC; long k=(long)floor(t); double th=t-(double)k;             /* exact: scaling by 2^10, and t - floor(t) */
            if(!(th>=0&&th<1)||k<0||k+1>NR){ bad=1; continue; }
            double om=up_mul(w01,wg[2][q2]);
            W[k]=up_add(W[k],up_mul(om,up_add(1.0,-th))); W[k+1]=up_add(W[k+1],up_mul(om,th)); } }
    for(int m=0;m<3;m++) free(val[m]);
    return bad;
}
static void fill_entry(int len,const int *word,const double *pm,long npm){
    long rk=msrank(len,word); double *Hb=malloc(sizeof(double)*(NR+1)); int bad=0;
    if(npm>nZ2){ fprintf(stderr,"height table too short\n"); exit(1); }
    #pragma omp parallel for schedule(static) reduction(|:bad)
    for(long k=0;k<=NR;k++){ if(fegetround()!=FE_DOWNWARD) bad=1; double r2=RG2[k], s=0;       /* Hbar[k] >= Hlat(r_k) */
        for(long z=0;z<npm;z++){ if(pm[z]>0) s=up_add(s, up_mul(pm[z], up_sqrt(up_add(r2,Z2[z])))); }
        Hb[k]=s; }
    double add=0; for(int i=0;i<len;i++) if(word[i]==NB-1) add=up_add(add,epsb[NB-1]);
    #pragma omp parallel for schedule(static) reduction(|:bad)
    for(int pr=0;pr<C*C;pr++){ if(fegetround()!=FE_DOWNWARD) bad=1; const double *W=Wp+(long)pr*(NR+1); double tot=0;
        for(long k=0;k<=NR;k++) if(W[k]>0) tot=up_add(tot,up_mul(W[k],Hb[k]));
        Fms[len][(long)pr*nms[len]+rk]=up_add(tot,add); }
    if(bad) anyfail=1;
    free(Hb);
}
static void rec(int len,int *word,const double *pm,long npm){
    if(len>=1) fill_entry(len,word,pm,npm);
    if(len==DM+1) return;
    for(int b=(len?word[len-1]:0); b<NB; b++){ long n2=npm+nz[b]-1; if(len==0) n2=nz[b];
        double *q=calloc(n2,sizeof(double));
        if(len==0){ memcpy(q,wz[b],sizeof(double)*nz[b]); }
        else{ for(long i=0;i<npm;i++){ if(pm[i]<=0) continue; double pi=pm[i]; const double *wb=wz[b];
                for(long j=0;j<nz[b];j++){ if(wb[j]>0) q[i+j]=up_add(q[i+j], up_mul(pi,wb[j])); } } }
        word[len]=b; rec(len+1,word,q,n2); free(q); }
}
int main(int argc,char**argv){
    if(argc<12){ fprintf(stderr,"usage: hexsym AN AD G B DM UN UD NT ZT sweeps E_1 ...\n"); return 1; }
    int AN=atoi(argv[1]),AD=atoi(argv[2]); G=atoi(argv[3]); B=atoi(argv[4]); DM=atoi(argv[5]); int UN=atoi(argv[6]),UD=atoi(argv[7]);
    NT=atoi(argv[8]); ZT=atoi(argv[9]); int sweeps=atoi(argv[10]); NB=argc-11+1; Ed[0]=0; for(int b=1;b<NB;b++) Ed[b]=atol(argv[10+b]);
    if(G<1||G>4||B<2||B>6||DM<B||DM>14||NB<1||NB>16||AN<1||AD<1||UN<1||UD<1||NT<1||ZT<1||sweeps<0){ fprintf(stderr,"argument out of range\n"); return 1; }
    { double t=1; for(int k=0;k<=DM;k++) t*=NB; if(t>=2147483648.0){ fprintf(stderr,"too many bin words\n"); return 1; } }
    for(int b=1;b<NB;b++) if(Ed[b]<=Ed[b-1]){ fprintf(stderr,"bin edges must increase\n"); return 1; }
    iv_init();
    #pragma omp parallel
    { iv_init(); }
    C=3*G*G; Ia=idiv(ip(AN),ip(AD)); Ilam=isqr(Ia); Iu=idiv(ip(UN),ip(UD));
    I Is2=idiv(imul(iscale(isqrt(ip(3.0)),2.0),Ilam),ip(9.0));           /* s^2 = 2 sqrt(3) a^2 / 9: the hexagon of side s has area a^2 */
    Iw2=idiv(Is2,isqr(ip((double)G)));                                    /* w = s/G */
    if(!(Iw2.lo>0)){ fprintf(stderr,"cell side\n"); return 1; }
    af=(double)AN/AD; lamf=af*af; double uf=(double)UN/UD;
    pw[0]=1; for(int k=1;k<16;k++) pw[k]=pw[k-1]*NB; cp[0]=1; for(int k=1;k<8;k++) cp[k]=cp[k-1]*C;
    /* ---- bin probabilities ---- */
    I x=imul(Ilam,Iu);                                  /* lam u */
    I ex=iexpneg(x);                                    /* e^{-lam u} */
    I Ipb[16];
    for(int b=0;b<NB;b++){ I lo=iexpneg(imul(x,ip((double)Ed[b]))); I hi=(b==NB-1)? ip(0.0) : iexpneg(imul(x,ip((double)Ed[b+1])));
        Ipb[b]=isub(lo,hi); pbar[b]=Ipb[b].hi; pflo[b]=Ipb[b].lo; edgef[b]=Ed[b]*uf;
        if(!(Ipb[b].lo>0)){ fprintf(stderr,"bin %d has no certified positive probability\n",b); return 1; } }
    /* ---- lattice law of a gap in each bin ---- */
    I th1=idiv(isub(ip(1.0),imul(ex,iadd(ip(1.0),x))),x);  /* (1 - e^{-x}(1+x))/x : weight at the upper node, per e^{-lam k u} */
    I th0=isub(isub(ip(1.0),ex),th1);                      /* weight at the lower node */
    if(th1.lo<0||th0.lo<0){ fprintf(stderr,"theta enclosure too wide\n"); return 1; }
    for(int b=0;b<NB;b++){ long k0=Ed[b], k1=(b==NB-1)? Ed[b]+ZT : Ed[b+1]; nz[b]=k1+1; wz[b]=calloc(nz[b],sizeof(double));
        for(long k=k0;k<k1;k++){ I A0=iexpneg(imul(x,ip((double)k)));
            wz[b][k]  =up_add(wz[b][k],   up_div(up_mul(A0.hi,th0.hi),pflo[b]));
            wz[b][k+1]=up_add(wz[b][k+1], up_div(up_mul(A0.hi,th1.hi),pflo[b])); }
        epsb[b]=0;
        if(b==NB-1){ I A=iexpneg(imul(x,ip((double)k1)));            /* P(z > zc) and E(z - zc)_+ = e^{-lam zc}/lam */
            wz[b][k1]=up_add(wz[b][k1], up_div(A.hi,pflo[b]));
            epsb[b]=up_div(up_div(A.hi,Ilam.lo),pflo[b]); } }
    /* ---- lateral laws: T = U - U', density 1 - |t|, nodes t_i = -1 + i/NT; and U uniform, nodes i/NT ---- */
    wt=calloc(2*NT+1,sizeof(double)); wu=calloc(NT+1,sizeof(double));
    for(int i=0;i<NT;i++){ /* cell [p,q] in s = t + 1 in [0,1], density s */
        I p=idiv(ip(i),ip(NT)), q=idiv(ip(i+1),ip(NT));
        I mu=iscale(isub(isqr(q),isqr(p)),0.5);
        I m1=idiv(isub(imul(isqr(q),q),imul(isqr(p),p)),ip(3.0));
        I wq=idiv(isub(m1,imul(p,mu)),isub(q,p)), wp=idiv(isub(imul(q,mu),m1),isub(q,p));
        double a1=wq.hi<0?0:wq.hi, a0=wp.hi<0?0:wp.hi;
        wt[i]=up_add(wt[i],a0); wt[i+1]=up_add(wt[i+1],a1);
        wt[2*NT-i]=up_add(wt[2*NT-i],a0); wt[2*NT-i-1]=up_add(wt[2*NT-i-1],a1);     /* mirror image t -> -t */
        double hw=up_div(1.0,2.0*NT);                                               /* uniform: half of the mass 1/NT at each end */
        wu[i]=up_add(wu[i],hw); wu[i+1]=up_add(wu[i+1],hw); }
    { double sw=0,su=0; for(int i=0;i<=2*NT;i++) sw=up_add(sw,wt[i]); for(int i=0;i<=NT;i++) su=up_add(su,wu[i]); fprintf(stderr,"lateral weights sum <= %.15f (difference), %.15f (uniform)\n",sw,su);
      for(int b=0;b<NB;b++){ double s=0; for(long k=0;k<nz[b];k++) s=up_add(s,wz[b][k]); fprintf(stderr,"bin %d: p in [%.15g, %.15g], lattice weights sum <= %.15f, eps %.3e\n",b,pflo[b],pbar[b],s,epsb[b]); } }
    /* r-grid up to the diameter 2 s of the hexagon; weights of all ordered pairs of cells */
    NR=(long)(isqrt(iscale(Is2,4.0)).hi*RSC)+3; RG2=malloc(sizeof(double)*(NR+1)); for(long k=0;k<=NR;k++){ double r=(double)k/RSC; RG2[k]=r*r; if(RG2[k]!=up_mul(r,r)){ fprintf(stderr,"r grid not exact\n"); return 1; } }
    { long mz=0; for(int b=0;b<NB;b++) if(nz[b]>mz) mz=nz[b]; nZ2=(DM+1)*mz+1; Z2=malloc(sizeof(double)*nZ2); for(long k=0;k<nZ2;k++) Z2[k]=isqr(imul(ip((double)k),Iu)).hi; }
    Wp=malloc(sizeof(double)*(size_t)C*C*(NR+1)); if(!Wp){ fprintf(stderr,"no memory\n"); return 1; }
    { int bad=0; double wmax=0;
      #pragma omp parallel for schedule(dynamic) reduction(|:bad) reduction(max:wmax)
      for(int pr=0;pr<C*C;pr++){ iv_init(); if(fegetround()!=FE_DOWNWARD) bad=1; bad|=lateral_pair(pr/C,pr%C,Wp+(long)pr*(NR+1)); if(iv_fail) bad=1;
          double sw=0; for(long k=0;k<=NR;k++) sw=up_add(sw,Wp[(long)pr*(NR+1)+k]); if(sw>wmax) wmax=sw; }
      if(bad){ fprintf(stderr,"lateral table failed\n"); return 1; }
      fprintf(stderr,"r-grid: %ld nodes, step 1/%.0f; lateral weights of a pair sum <= %.12f\n",NR+1,RSC,wmax);
      if(!(wmax<1.000001)){ fprintf(stderr,"lateral weights too large\n"); return 1; } }
    /* ---- table Fbar over multisets, then by words ---- */
    for(int len=1;len<=DM+1;len++){ long cnt=1; for(int j=1;j<=len;j++) cnt=cnt*(NB-1+j)/j; nms[len]=cnt; Fms[len]=calloc((size_t)C*C*cnt,sizeof(double)); }
    { int word[16]; double t0=omp_get_wtime(); rec(0,word,NULL,0); fprintf(stderr,"table done in %.0f s\n",omp_get_wtime()-t0); }
    for(int len=1;len<=DM+1;len++){ E[len]=malloc(sizeof(double)*C*C*pw[len]);
        for(long code=0;code<pw[len];code++){ int d[16]; long c=code; for(int k=0;k<len;k++){ d[k]=c%NB; c/=NB; }
            for(int i=1;i<len;i++){ int v=d[i],j=i-1; while(j>=0&&d[j]>v){ d[j+1]=d[j]; j--; } d[j+1]=v; }
            long rk=msrank(len,d); for(int dxy=0;dxy<C*C;dxy++) E[len][dxy*pw[len]+code]=Fms[len][(long)dxy*nms[len]+rk]; } }
    printf("parameters: hexagon of area a^2, a = %d/%d, 3 x %d x %d rhombic cells, B = %d, DM = %d, u = %d/%d, edges (in u):",AN,AD,G,G,B,DM,UN,UD); for(int b=1;b<NB;b++) printf(" %ld",Ed[b]); printf(", NT = %d, ZT = %d\n",NT,ZT);
    printf("sample table entries Fbar(c,c'; bins): (0,0;0) %.9f  (0,0;%d) %.9f  (0,1;0) %.9f  (0,%d;0) %.9f  (%d,%d;0) %.9f\n",E[1][0],NB-1,E[1][NB-1],E[1][(0*C+1)*pw[1]],C-1,E[1][(0*C+C-1)*pw[1]],G*G-1,2*G*G-1,E[1][((G*G-1)*C+2*G*G-1)*pw[1]]);
    if(getenv("TABLEONLY")){ /* print all entries of length <= 2 for outside checks */
        for(int len=1;len<=2&&len<=DM+1;len++) for(int pr=0;pr<C*C;pr++) for(long code=0;code<pw[len];code++) printf("F %d %d %d %ld %.12f\n",len,pr/C,pr%C,code,E[len][pr*pw[len]+code]);
        return 0; }
    /* ---- states ---- */
    if(C>64){ fprintf(stderr,"G too large\n"); return 1; }
    if(anyfail||iv_fail){ fprintf(stderr,"table failed\n"); return 1; }
    if(getenv("NOSYM")) NSYMU=1;
    sym_setup(); for(int c=0;c<C;c++) if(perm[0][c]!=c){ fprintf(stderr,"symmetry table\n"); return 1; }
    for(int pr=0;pr<C*C;pr++){ int g=pgof[pr]; if(pidx[perm[g][pr/C]*C+perm[g][pr%C]]<0){ fprintf(stderr,"pair table\n"); return 1; } }
    int allcfg=getenv("ALLCFG")!=NULL;
    long NS=0, NP=0, NT_=0; ncfg=0;
    for(int mask=0;mask<(1<<DM);mask++){ if(__builtin_popcount(mask)!=B-1) continue; int U[8]; U[0]=0; int k=1; for(int l=1;l<=DM;l++) if(mask>>(l-1)&1) U[k++]=l;
        for(int f=1;f<=DM+1;f++){ if(f<=DM&&(mask>>(f-1)&1)) continue; if(!allcfg && !((mask&1)||f==1)) continue;   /* (b) */
            if(ncfg>=MAXCFG){ fprintf(stderr,"too many configs\n"); return 1; }
            int q=ncfg++; memcpy(cfgU[q],U,sizeof(U)); cfgF[q]=f; int L=f>U[B-1]?f:U[B-1]; cfgL[q]=L; off[q]=NT_;
            NS+=cp[B+1]*pw[L]; NP+=cp[B]*pw[L-1]; NT_+=(long)NPR*cp[B-2]*pw[L-1]; } }
    fprintf(stderr,"configs %d, states %ld, post-decision states %ld, bins %d; table T: %ld entries, %.2f GB (%d maps, %d smallest pairs of %d)\n",ncfg,NS,NP,NB,NT_,NT_*4e-9,NSYMU,NPR,C*C);
    /* the state set contains the start states (lags 0..B-1 in U, f = B, all cells and bins) and is closed under the
       steps: every allowed step is looked up with findcfg below and the program stops if a target is missing. */
    { int U0[8]; for(int i=0;i<B;i++) U0[i]=i; if(findcfg(U0,B)<0){ fprintf(stderr,"start configuration missing\n"); return 1; } }
    static int TQ[MAXCFG][8],TL[MAXCFG][8],LO[MAXCFG][8],LN[MAXCFG][8];
    for(int q=0;q<ncfg;q++){ int *U=cfgU[q], f=cfgF[q], any=0;
        for(int j=0;j<B;j++){ int U2[8]; U2[0]=0; int k=1; for(int i=0;i<B;i++) if(i!=j) U2[k++]=U[i]+1; int ok=U2[B-1]<=DM;
            TQ[q][j]=ok?findcfg(U2,U[j]+1):-1; if(ok&&TQ[q][j]<0){ fprintf(stderr,"config missing\n"); return 1; }
            TL[q][j]=ok?cfgL[TQ[q][j]]:0; LO[q][j]=U[j]<f?U[j]:f; LN[q][j]=(U[j]<f?f:U[j])-LO[q][j]; any|=ok;
            if(ok && (TL[q][j]-1>cfgL[q] || LO[q][j]+LN[q][j]>cfgL[q] || LN[q][j]<1)){ fprintf(stderr,"window error\n"); return 1; } }
        if(!any){ fprintf(stderr,"state without allowed step\n"); return 1; } }
    const char *ck=getenv("CKPT");
    float *e=calloc(NT_,sizeof(float)), *e2=malloc(sizeof(float)*NT_); if(!e||!e2){ fprintf(stderr,"no memory\n"); return 1; }
    long hdr[32]; memset(hdr,0,sizeof(hdr)); hdr[0]=0x68657873796d31L+NSYMU+16*allcfg; hdr[1]=AN; hdr[2]=AD; hdr[3]=G; hdr[4]=B; hdr[5]=DM; hdr[6]=UN; hdr[7]=UD; hdr[8]=NT; hdr[9]=ZT;
    hdr[10]=NB; for(int b=1;b<NB;b++) hdr[10+b]=Ed[b]; hdr[27]=NT_;
    if(ck){ FILE *fp=fopen(ck,"rb"); if(fp){ long h2[32]; fseek(fp,0,SEEK_END); long sz=ftell(fp); rewind(fp);
            if(sz==(long)(sizeof(hdr)+NT_*sizeof(float)) && fread(h2,sizeof(long),32,fp)==32 && memcmp(h2,hdr,sizeof(hdr))==0 && fread(e,sizeof(float),NT_,fp)==(size_t)NT_){
                long cleaned=0; for(long i=0;i<NT_;i++) if(!(e[i]>=0) || e[i]>3e38f){ e[i]=0; cleaned++; }
                fprintf(stderr,"table read from checkpoint %s (entries set to 0: %ld)\n",ck,cleaned); }
            else { memset(e,0,NT_*sizeof(float)); fprintf(stderr,"checkpoint not used (size or header differs)\n"); }
            fclose(fp); } }
    double qbar=up_div(1.0,(double)C);
    double gstar=0; int certified=0, badmode=0; long nonfin=0, badtab=0; double t00=omp_get_wtime();
    for(int sw=0;sw<=sweeps;sw++){ int last=(sw==sweeps);
        double mx=-1e300,mn=1e300;
        if(last){ if(getenv("SELFTEST_INF")){ e[0]=INFINITY; e[NT_-1]=INFINITY; e[NT_/2]=INFINITY; fprintf(stderr,"SELFTEST_INF: +infinity put into the table\n"); }
            #pragma omp parallel for reduction(+:badtab)
            for(long i=0;i<NT_;i++) if(!(e[i]>=0 && e[i]<=3e38f)) badtab++;                 /* table finite and >= 0 */
        }
        for(int q=0;q<ncfg;q++){ int L=cfgL[q]; long nrest=cp[B-1];
            int *SUB[8],*GCP[8]; for(int j=0;j<B;j++){ SUB[j]=GCP[j]=NULL; if(TQ[q][j]<0) continue; SUB[j]=malloc(sizeof(int)*pw[L]); GCP[j]=malloc(sizeof(int)*pw[L]);
                for(long code=0;code<pw[L];code++){ SUB[j][code]=(int)((code/pw[LO[q][j]])%pw[LN[q][j]]); GCP[j][code]=(int)(code%pw[TL[q][j]-1]); } }
            #pragma omp parallel reduction(max:mx) reduction(min:mn) reduction(+:badmode,nonfin)
            { double *A=malloc(sizeof(double)*pw[L]);
              #pragma omp for schedule(dynamic,8)
              for(long cr=0;cr<C*nrest;cr++){ int cc=(int)(cr/nrest); long rest=cr%nrest; int c1=(int)(rest/cp[B-2]); if(!last && pidx[cc*C+c1]<0) continue;   /* iteration on the table; final check on all p */
                if(fegetround()!=FE_DOWNWARD) badmode++;
                int cell[8]; { long t=rest; for(int i=B-1;i>=1;i--){ cell[i]=(int)(t%C); t/=C; } }
                long pb=place(q,cc,cell+1,0,pw[L-1]);                                         /* e(p) = T[g_p . p] */
                for(long code=0;code<pw[L];code++) A[code]=0;
                for(int k=0;k<C;k++){ cell[0]=k;                                             /* the new point has cell k */
                    const double *Ej[8]; const float *ej[8]; int nj=0, jj[8];
                    for(int j=0;j<B;j++){ if(TQ[q][j]<0) continue; int cu=cell[j];
                        int dj=cc*C+cu; int oth[8],no=0; for(int i=0;i<B;i++) if(i!=j) oth[no++]=cell[i];
                        Ej[nj]=E[LN[q][j]]+(long)dj*pw[LN[q][j]]; ej[nj]=e+place(TQ[q][j],cu,oth,0,pw[TL[q][j]-1]); jj[nj]=j; nj++; }
                    for(long code=0;code<pw[L];code++){ double best=1e300;
                        for(int m=0;m<nj;m++){ int j=jj[m]; double v=up_add(Ej[m][SUB[j][code]],(double)ej[m][GCP[j][code]]); if(v<best) best=v; }   /* h(p.d) */
                        A[code]=up_add(A[code],best); } }
                for(long gc=0;gc<pw[L-1];gc++){ double acc=0; for(int t=0;t<NB;t++) acc=up_add(acc,up_mul(up_mul(pbar[t],qbar),A[gc*NB+t]));
                    double res=up_add(acc,-(double)e[pb+gc]); if(res>mx) mx=res; if(res<mn) mn=res;
                    if(!(res>-1e300 && res<1e300)) nonfin++;                                 /* also catches NaN */
                    if(!last) e2[pb+gc]=(float)acc; } }
              free(A); }
            for(int j=0;j<B;j++){ free(SUB[j]); free(GCP[j]); } }
        if(last){ gstar=mx; certified=1; fprintf(stderr,"final sweep: residual in [%.9f, %.9f]  (%.0f s)\n",mn,mx,omp_get_wtime()-t00); break; }
        /* e := e2 - min e2  (>= 0) */
        float hm=e2[0];
        #pragma omp parallel for reduction(min:hm)
        for(long i=0;i<NT_;i++) if(e2[i]<hm) hm=e2[i];
        #pragma omp parallel for
        for(long i=0;i<NT_;i++){ float v=e2[i]-hm; e[i]=v>0?v:0.0f; }
        fprintf(stderr,"sweep %d residual in [%.7f, %.7f]  (%.0f s)\n",sw,mn,mx,omp_get_wtime()-t00);
        if(ck && (sw%5==4 || sw==sweeps-1)){ char tmp[1024]; snprintf(tmp,sizeof(tmp),"%s.tmp",ck); FILE *fp=fopen(tmp,"wb");
            if(fp){ size_t w0=fwrite(hdr,sizeof(long),32,fp), w=fwrite(e,sizeof(float),NT_,fp); fclose(fp); if(w0==32 && w==(size_t)NT_) rename(tmp,ck); } }
        if(mx-mn<2e-7 && sw<sweeps-1){ fprintf(stderr,"converged; going to the final sweep\n"); sw=sweeps-1; }
    }
    free(e2);
    { float hmin=e[0],hmax=e[0]; for(long i=0;i<NT_;i++){ if(e[i]<hmin) hmin=e[i]; if(e[i]>hmax) hmax=e[i]; }
      if(!(hmin>=0) || !(hmax<=3e38f)){ printf("ERROR: table not finite and >= 0\n"); anyfail=1; }
      printf("e in [%.6f, %.6f], states %ld, post-decision states %ld\n",hmin,hmax,NS,NP); }
    if(iv_fail||badmode) anyfail=1;
    if(badtab||nonfin||!certified||!(gstar>0 && gstar<1e6)){ anyfail=1; printf("ERROR: table entries not finite: %ld, residuals not finite: %ld\n",badtab,nonfin); }
    if(anyfail){ printf("FAILED: no bound (interval failures or guards: %d, wrong rounding mode seen: %d)\n",anyfail,badmode); return 1; }
    fesetround(FE_UPWARD);                                   /* glibc printf rounds in the current mode: print upper values */
    printf("CERTIFIED: g* <= %.10f   (interval failures: %d, wrong rounding mode seen: %d, final sweep done: %d)\n",gstar,anyfail,badmode,certified);
    printf("beta_TSP(3) <= %.7f\n", gstar);
    fesetround(FE_DOWNWARD);
    /* ---- direct simulation of the policy (float check) ---- */
    { long NE=atol(getenv("EVAL")?getenv("EVAL"):"0"); if(NE>0){ fesetround(FE_TONEAREST);
        unsigned long long s0=88172645463325252ULL,s1=0x9E3779B97F4A7C15ULL;
        #define RND ({ unsigned long long xx=s0,yy=s1; s0=yy; xx^=xx<<23; s1=xx^yy^(xx>>17)^(yy>>26); ((s1+yy)>>11)*(1.0/9007199254740992.0); })
        double *px=malloc(sizeof(double)*(NE+B+4)),*py=malloc(sizeof(double)*(NE+B+4)),*pz=malloc(sizeof(double)*(NE+B+4)); int *pc=malloc(sizeof(int)*(NE+B+4)),*pg=malloc(sizeof(int)*(NE+B+4));
        long K=-1; double z=0; const double EX[3]={1,-0.5,-0.5}, EY[3]={0,sqrt(3.0)/2,-sqrt(3.0)/2}, wf=sqrt(2*sqrt(3.0)*lamf/9)/G;
        #define REVEAL { K++; double gp=-log(1-RND)/lamf; z+=gp; int b=0; while(b<NB-1&&gp>=edgef[b+1]) b++; pg[K]=b; int kk=(int)(3*RND); if(kk>2)kk=2; double al=G*RND, be=G*RND; int i=(int)al; if(i>=G)i=G-1; int j=(int)be; if(j>=G)j=G-1; pc[K]=kk*G*G+i*G+j; px[K]=wf*(al*EX[kk]+be*EX[(kk+1)%3]); py[K]=wf*(al*EY[kk]+be*EY[(kk+1)%3]); pz[K]=z; }
        for(int i=0;i<=B;i++) REVEAL
        long cr=0; long U[8]; for(int i=0;i<B;i++) U[i]=K-i;
        double tot=0; long steps=0;
        for(long it=0;it<NE;it++){ int Ul[8]; for(int i=0;i<B;i++) Ul[i]=(int)(K-U[i]); int f=(int)(K-cr); int q=findcfg(Ul,f); if(q<0){ fprintf(stderr,"eval: config missing\n"); return 1; }
            int L=cfgL[q]; long code=0; for(int k=L;k>=1;k--) code=code*NB+pg[K-k+1];
            double best=1e300; int bj=-1; int cc=pc[cr];
            for(int j=0;j<B;j++){ if(TQ[q][j]<0) continue; int cu=pc[U[j]]; int dj=cc*C+cu; int oth[8],no=0; for(int i=0;i<B;i++) if(i!=j) oth[no++]=pc[U[i]];
                long sub=(code/pw[LO[q][j]])%pw[LN[q][j]];
                double v=E[LN[q][j]][(long)dj*pw[LN[q][j]]+sub]+e[place(TQ[q][j],cu,oth,code%pw[TL[q][j]-1],pw[TL[q][j]-1])]; if(v<best){best=v;bj=j;} }
            long tr=U[bj]; double dx=px[tr]-px[cr],dy=py[tr]-py[cr],dz=pz[tr]-pz[cr]; tot+=sqrt(dx*dx+dy*dy+dz*dz); steps++; cr=tr;
            for(int i=bj;i>0;i--){ U[i]=U[i-1]; }
            REVEAL; U[0]=K; }
        printf("direct simulation of the policy on %ld points (float, not part of the proof): cost per point %.5f\n",steps,tot/steps); } }
    return anyfail;
}
