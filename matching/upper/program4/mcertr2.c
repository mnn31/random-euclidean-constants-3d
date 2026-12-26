/* Certified upper bound g* for the buffer rule for MATCHING in columns whose cross-section is a cluster of
   hexagonal cells (NOTE.md), with a restricted set of allowed states and with the storage rule of NOTE.md,
   section 7.  beta_MM(3) <= g*.   One rounding mode: FE_DOWNWARD everywhere (iv.h); upper ends by negation.
   The table Fbar (everything up to "states and choices") is the text of mcert.c.

   usage: [KMAX=k_0,...,k_{DM-1}] [WCAP=k:mu:b[,k:mu:b...]] mcertr AN AD RHO B DM UN UD NT ZT sweeps E_1 ... E_{NB-1}
     a = AN/AD, lam = a^2 = area of the cross-section K.  RHO = 1, 2, 3: K is the union of the C = 7, 19, 37 hexagonal
     cells Hx + z(m), m = (m0, m1) integers with N(m) = m0^2 + m0 m1 + m1^2 <= RHO^2  (NOTE.md, section 2).
     Side of a cell w with w^2 = 2 sqrt(3) a^2 / (9 C).  With e_0 = (1,0), e_1 = (-1/2, sqrt(3)/2), e_2 = -e_0 - e_1:
     z(m) = w (m0 e_0 + m1 e_1 - (m0+m1) e_2), and Hx is the union of the rhombi { al e_k + be e_{k+1}, 0 <= al, be <= w }.
     u = UN/UD is the lattice step for heights; the bin edges are E_b * u (integers E_b), the last bin is unbounded.
     NT: sub-intervals per rhombus side for the lateral coordinates.  ZT: lattice cells used above the last edge.
   Discrete state: a set of lags in {0..DM-1} (bit l of the mask = an unmatched point at lag l), a cell for each
     point, and the bins word: digit j = bin of the gap between lag j+1 and lag j, for j < largest lag.
   ALLOWED STATES (the set A).  A state is allowed if
     (K) its lag set is empty or has at most k_mu points, mu its largest lag (KMAX; default k_mu = B for all mu;
         every k_mu must be <= B), and
     (W) for every entry k:mu:b of WCAP: if it has at least k points and largest lag at least mu, then all digits
         of its bins word are <= b.
     Both conditions depend on the lag set and the bins word only, not on the cells.
     With the defaults A is the state set of mcert.c (at most B points, lags below DM).
   Step: the new point gets lag 0 and an old lag l becomes l+1; positions 0..n-1 are the new point and the old
     points by increasing lag.  A decision is "wait" or "match positions i < j".  A decision is allowed if the
     state after it is in A.  The program stops without a bound if some state of A has, for some bin of the new
     gap, no allowed decision (this does not depend on the cells).
   Check (6.1) over A:  g* = max over all states s of A of
            sum over (cell m, bin b) of qbar pbar_b min over allowed decisions of [ Fbar + h(next state) ]  -  h(s),
     every operation rounded up.
   STORAGE RULE (NOTE.md, section 7).  A single-precision table T holds one number for every state of A whose
     oldest cell is in the fundamental set (the cells c with c <= g c in the cell order for all 12 isometries g of
     the cluster), and one number for the empty state.  h(s) = T[g_s s], g_s the first isometry (order: rotations
     by 0, 60, ..., 300 degrees, then the same after the reflection) that moves the oldest cell of s into the
     fundamental set.  The final sweep runs over EVERY state of A (every oldest cell) and reads h through this rule.
     Order of T: lag sets by increasing mask; inside a lag set with p points and largest lag m the index is
       ( fidx(oldest cell) C^(p-1) + sum over the other points, k-th smallest lag (k = 1..p-1), of cell C^(k-1) ) W^m
       + sum_j digit_j W^j,   W = the number of bins allowed for this lag set (NB, or b+1 under WCAP).
     Cells are numbered in the order of the loops "m0 = -RHO..RHO, m1 = -RHO..RHO, N(m) <= RHO^2"; fidx numbers the
     fundamental cells in that order.
   T comes from damped float value iteration (two arrays of the stored size), shifted to min 0, or from a file:
     HFILE=file: T is read from the file (raw single-precision numbers in the order above, exactly that many;
       the program stops if an entry is not a finite number >= 0).  With sweeps = 0 only the final sweep is run.
     HOUT=file: T is written to the file before the final sweep.
     HLIST=file: T is also written as text, one line per stored state (for small settings; to compare the order
       with another program): index, lag set (mask), the cells (m0,m1) by increasing lag, the bins digits, the number.
     CKPT=file: as in mcert.c (own header; read if it fits, written every 10 sweeps).
   Guard: T must consist of finite numbers >= 0 when the final sweep starts, every residual of the final sweep
     must be finite, the number of checked states must equal the number of states of A, no interval operation may
     have failed and the rounding mode must be FE_DOWNWARD in every thread; otherwise FAILED and no bound.
     SELFTEST_INF=1 puts +infinity into the table before the final sweep: the run must then end with FAILED.
   PATHCHECK=1: every table index of the sweep is computed a second time by the slow general function (small runs).
   EVAL=n: direct simulation of the rule on n points (float check, not part of the proof).
   TABLEONLY=1: print the table entries with at most TABLELEN (default 2) gaps and stop (for outside checks).
   compile: gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o mcertr mcertr.c -lm */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <fenv.h>
#include <stdint.h>
#include <omp.h>
#include "ivexp.h"
_Static_assert(sizeof(long)==8 && sizeof(float)==4 && sizeof(double)==8,"needs 64-bit long, 4-byte float, 8-byte double");
#define MAXDM 8
static int anyfail=0;
static int RHO,C,B,DM,NB,NT,ZT; static long Ed[16];
static I Ia,Ilam,Iu,Iw2; static double pbar[16],pflo[16],edgef[16],af,lamf;
static int cm0[64],cm1[64];                              /* the cells: integer coordinates of the centres */
static int ND,dd0[512],dd1[512],didx[64][64];            /* the differences m - m' that occur, and their index */
static int NSYM,NF,perm[12][64],fidx[64],gof[64];
static inline double up_sqrt(double x){ return nextafter(sqrt(x),INFINITY); }
/* lattice law of one gap in bin b: weights wz[b][k] at height k*u, k = 0..nz[b]-1 (upper bounds), and eps[b] */
static double *wz[16]; static long nz[16]; static double epsb[16];
/* lateral nodes: t_i = -1 + i/NT, i = 0..2NT, weights wt[i] (upper bounds) of the law of U - U';
   nodes i/NT, i = 0..NT, weights wu[i] (upper bounds) of the two-point laws of a uniform variable on [0,1] */
static double *wt,*wu;
#define RSC 1024.0                                      /* r-grid: r_k = k / RSC, k = 0..NR */
static long NR; static double *Wd;                      /* Wd[d*(NR+1) + k] */
static double *RG2,*Z2; static long nZ2;                /* r_k^2 (exact), upper bounds of (k u)^2 */
static double *Fms[16]; static long nms[16];            /* Fms[len][ d*nms[len] + rank of the multiset ] */
static long msrank(int len,const int *srt){ /* rank of a nondecreasing word in lexicographic order */
    long r=0; int prev=0; for(int i=0;i<len;i++){ for(int v=prev;v<srt[i];v++){
            long cnt=1; int rem=len-i-1, m=NB-v;         /* multisets of size rem from m symbols: C(rem+m-1, rem) */
            for(int j=1;j<=rem;j++){ cnt=cnt*(m-1+j)/j; }
            r+=cnt; } prev=srt[i]; } return r; }
/* lateral weights of one difference d, put on the r-grid: the mean over the 9 pairs of rhombi */
static int lateral_diff(int d0,int d1,double *W){
    long Dv[3]={d0,d1,-(long)(d0+d1)}; int bad=0; static const double one=1.0;
    double *S=calloc(NR+1,sizeof(double));
    I inv=idiv(Iw2,isqr(ip((double)NT)));                 /* w^2 / NT^2 */
    for(int k1=0;k1<3;k1++) for(int k2=0;k2<3;k2++){
        int h1[3]={0,0,0},h2[3]={0,0,0}; h1[k1]=1; h1[(k1+1)%3]=1; h2[k2]=1; h2[(k2+1)%3]=1;
        long nn[3]; long *val[3]; const double *wg[3];
        for(int m=0;m<3;m++){                             /* X_m in units of 1/NT: integer nodes val[m][.], weights wg[m][.] */
            if(h1[m]&&h2[m]){ nn[m]=2*NT+1; val[m]=malloc(sizeof(long)*nn[m]); wg[m]=wt; for(long q=0;q<nn[m];q++) val[m][q]=(long)NT*Dv[m]+(q-NT); }
            else if(h1[m]){ nn[m]=NT+1; val[m]=malloc(sizeof(long)*nn[m]); wg[m]=wu; for(long q=0;q<nn[m];q++) val[m][q]=(long)NT*Dv[m]+q; }
            else if(h2[m]){ nn[m]=NT+1; val[m]=malloc(sizeof(long)*nn[m]); wg[m]=wu; for(long q=0;q<nn[m];q++) val[m][q]=(long)NT*Dv[m]-q; }
            else { nn[m]=1; val[m]=malloc(sizeof(long)); val[m][0]=(long)NT*Dv[m]; wg[m]=&one; } }
        for(long q0=0;q0<nn[0];q0++) for(long q1=0;q1<nn[1];q1++){ double w01=up_mul(wg[0][q0],wg[1][q1]);
            for(long q2=0;q2<nn[2];q2++){ long A=val[0][q0]-val[2][q2], Bq=val[1][q1]-val[2][q2]; long Q=A*A+Bq*Bq-A*Bq;   /* exact integers */
                if(Q<0){ bad=1; continue; }
                double rup=isqrt(imul(inv,ip((double)Q))).hi;                           /* >= the lateral distance at this node */
                double t=rup*RSC; long k=(long)floor(t); double th=t-(double)k;             /* exact: scaling by 2^10, and t - floor(t) */
                if(!(th>=0&&th<1)||k<0||k+1>NR){ bad=1; continue; }
                double om=up_mul(w01,wg[2][q2]);
                S[k]=up_add(S[k],up_mul(om,up_add(1.0,-th))); S[k+1]=up_add(S[k+1],up_mul(om,th)); } }
        for(int m=0;m<3;m++) free(val[m]); }
    double ninth=up_div(1.0,9.0);
    for(long k=0;k<=NR;k++) W[k]=up_mul(S[k],ninth);
    free(S); return bad;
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
    for(int d=0;d<ND;d++){ if(fegetround()!=FE_DOWNWARD) bad=1; const double *W=Wd+(long)d*(NR+1); double tot=0;
        for(long k=0;k<=NR;k++) if(W[k]>0) tot=up_add(tot,up_mul(W[k],Hb[k]));
        Fms[len][(long)d*nms[len]+rk]=up_add(tot,add); }
    if(bad) anyfail=1;
    free(Hb);
}
static void rec(int len,int *word,const double *pm,long npm){
    if(len>=1) fill_entry(len,word,pm,npm);
    if(len==DM) return;
    for(int b=(len?word[len-1]:0); b<NB; b++){ long n2=npm+nz[b]-1; if(len==0) n2=nz[b];
        double *q=calloc(n2,sizeof(double));
        if(len==0){ memcpy(q,wz[b],sizeof(double)*nz[b]); }
        else{ for(long i=0;i<npm;i++){ if(pm[i]<=0) continue; double pi=pm[i]; const double *wb=wz[b];
                for(long j=0;j<nz[b];j++){ if(wb[j]>0) q[i+j]=up_add(q[i+j], up_mul(pi,wb[j])); } } }
        word[len]=b; rec(len+1,word,q,n2); free(q); }
}
/* ---- states and choices ---- */
static long powC[10],powD[17]; static long *soff; static int *mtop,*mpop,*nbm; static long NSTO,NALL;
static int kmax[MAXDM+1]; static int nwc,wck[16],wcm[16],wcb[16]; static int fnew[64];
static long ipw(long base,int e){ long r=1; while(e-->0) r*=base; return r; }
static double *Fcc;                                      /* Fcc[code*C*C + ci*C + cj] = Fbar(m_cj - m_ci; multiset code), ci the newer point */
/* a decision: i < 0 wait, else match positions i < j.  mk2: lag set after it; m2: its largest lag; kq: the position
   of its oldest point (-1: none); mult[k]: weight of position k in the cell part of the index */
typedef struct{int i,j,mk2,m2,kq;long mult[MAXDM+2];}Opt;
static int options(int mask,int*L,Opt*o){int n=1;L[0]=0;for(int l=0;l<DM;l++)if(mask>>l&1)L[n++]=l+1;int no=0;
  for(int i=-1;i<n;i++)for(int j=(i<0?-1:i+1);j<(i<0?0:n);j++){
    Opt q;q.i=i;q.j=j;q.mk2=0;q.m2=0;q.kq=-1;int r=0,ok=1;
    for(int k=0;k<n;k++){q.mult[k]=0;if(k==i||k==j)continue;if(L[k]>=DM){ok=0;break;}q.mult[k]=powC[r++];q.mk2|=1<<L[k];q.m2=L[k];q.kq=k;}
    if(!ok||soff[q.mk2]<0)continue;                      /* the lag set after the decision is not allowed */
    o[no++]=q;}
  return no;}
/* index in T of the state (lag set mk, cells c[0..p-1] by increasing lag, bins digits w[0..top-1]); -1 if a digit is not allowed */
static long stidx(int mk,const int*c,const int*w){int p=mpop[mk],m=mtop[mk];long W=nbm[mk],wi=0,pw=1;
  for(int j=0;j<m;j++){if(w[j]>=W)return -1;wi+=w[j]*pw;pw*=W;}
  if(p==0)return soff[mk];
  int g=gof[c[p-1]];long cc=(long)fidx[perm[g][c[p-1]]]*powC[p-1];for(int k=0;k<p-1;k++)cc+=perm[g][c[k]]*powC[k];
  return soff[mk]+cc*pw+wi;}
int main(int argc,char**argv){
    if(argc<11){ fprintf(stderr,"usage: mcertr AN AD RHO B DM UN UD NT ZT sweeps E_1 ...\n"); return 1; }
    int AN=atoi(argv[1]),AD=atoi(argv[2]); RHO=atoi(argv[3]); B=atoi(argv[4]); DM=atoi(argv[5]); int UN=atoi(argv[6]),UD=atoi(argv[7]);
    NT=atoi(argv[8]); ZT=atoi(argv[9]); int sweeps=atoi(argv[10]); NB=argc-11+1; Ed[0]=0; for(int b=1;b<NB;b++) Ed[b]=atol(argv[10+b]);
    if(RHO<1||RHO>3||B<1||B>6||DM<1||DM>MAXDM||NB<1||NB>8||AN<1||AD<1||UN<1||UD<1||NT<1||ZT<1||sweeps<0){ fprintf(stderr,"argument out of range\n"); return 1; }
    for(int b=1;b<NB;b++) if(Ed[b]<=Ed[b-1]){ fprintf(stderr,"bin edges must increase\n"); return 1; }
    iv_init();
    #pragma omp parallel
    { iv_init(); }
    /* ---- cells and differences ---- */
    C=0; for(int m0=-RHO;m0<=RHO;m0++) for(int m1=-RHO;m1<=RHO;m1++) if(m0*m0+m0*m1+m1*m1<=RHO*RHO){ if(C>=64){ fprintf(stderr,"too many cells\n"); return 1; } cm0[C]=m0; cm1[C]=m1; C++; }
    if(C!=3*RHO*RHO+3*RHO+1){ fprintf(stderr,"cell count\n"); return 1; }
    ND=0; for(int c=0;c<C;c++) for(int e=0;e<C;e++){ int x=cm0[e]-cm0[c], y=cm1[e]-cm1[c], f=-1; for(int d=0;d<ND;d++) if(dd0[d]==x&&dd1[d]==y) f=d;
        if(f<0){ if(ND>=512){ fprintf(stderr,"too many differences\n"); return 1; } f=ND; dd0[ND]=x; dd1[ND]=y; ND++; } didx[c][e]=f; }   /* didx[c][e]: d = m_e - m_c */
    Ia=idiv(ip(AN),ip(AD)); Ilam=isqr(Ia); Iu=idiv(ip(UN),ip(UD));
    Iw2=idiv(imul(iscale(isqrt(ip(3.0)),2.0),Ilam),ip(9.0*C));            /* w^2 = 2 sqrt(3) a^2 / (9 C): C hexagons of side w have area a^2 */
    if(!(Iw2.lo>0)){ fprintf(stderr,"cell side\n"); return 1; }
    af=(double)AN/AD; lamf=af*af; double uf=(double)UN/UD;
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
    /* r-grid up to dK = 2 (sqrt(3) RHO + 1) w, a bound for the diameter of K; weights of all differences */
    { I dK=imul(iscale(iadd(iscale(isqrt(ip(3.0)),(double)RHO),ip(1.0)),2.0),isqrt(Iw2));
      NR=(long)(dK.hi*RSC)+3; RG2=malloc(sizeof(double)*(NR+1)); for(long k=0;k<=NR;k++){ double r=(double)k/RSC; RG2[k]=r*r; if(RG2[k]!=up_mul(r,r)){ fprintf(stderr,"r grid not exact\n"); return 1; } } }
    { long mz=0; for(int b=0;b<NB;b++) if(nz[b]>mz) mz=nz[b]; nZ2=DM*mz+1; Z2=malloc(sizeof(double)*nZ2); for(long k=0;k<nZ2;k++) Z2[k]=isqr(imul(ip((double)k),Iu)).hi; }
    Wd=malloc(sizeof(double)*(size_t)ND*(NR+1)); if(!Wd){ fprintf(stderr,"no memory\n"); return 1; }
    { int bad=0; double wmax=0;
      #pragma omp parallel for schedule(dynamic) reduction(|:bad) reduction(max:wmax)
      for(int d=0;d<ND;d++){ iv_init(); if(fegetround()!=FE_DOWNWARD) bad=1; bad|=lateral_diff(dd0[d],dd1[d],Wd+(long)d*(NR+1)); if(iv_fail) bad=1;
          double sw=0; for(long k=0;k<=NR;k++) sw=up_add(sw,Wd[(long)d*(NR+1)+k]); if(sw>wmax) wmax=sw; }
      if(bad){ fprintf(stderr,"lateral table failed\n"); return 1; }
      fprintf(stderr,"cells %d, differences %d; r-grid: %ld nodes, step 1/%.0f; lateral weights of a difference sum <= %.12f\n",C,ND,NR+1,RSC,wmax);
      if(!(wmax<1.000001)){ fprintf(stderr,"lateral weights too large\n"); return 1; } }
    /* ---- table Fbar over multisets of at most DM bins ---- */
    for(int len=1;len<=DM;len++){ long cnt=1; for(int j=1;j<=len;j++) cnt=cnt*(NB-1+j)/j; nms[len]=cnt; Fms[len]=calloc((size_t)ND*cnt,sizeof(double)); }
    { int word[16]; double t0=omp_get_wtime(); rec(0,word,NULL,0); fprintf(stderr,"table done in %.0f s\n",omp_get_wtime()-t0); }
    if(anyfail||iv_fail){ fprintf(stderr,"table failed\n"); return 1; }
    powC[0]=1; for(int i=1;i<10;i++) powC[i]=powC[i-1]*C;
    powD[0]=1; for(int q=1;q<=NB;q++) powD[q]=powD[q-1]*(DM+1);
    long NCODE=powD[NB]; Fcc=malloc(sizeof(double)*(size_t)NCODE*C*C);
    for(long code=0;code<NCODE;code++){ int cnt[16],tot=0,word[16]; long t=code; for(int q=0;q<NB;q++){ cnt[q]=t%(DM+1); t/=DM+1; for(int r=0;r<cnt[q];r++) if(tot<16) word[tot++]=q; else tot++; }
        for(int ci=0;ci<C;ci++) for(int cj=0;cj<C;cj++){ double v=INFINITY;                 /* codes that cannot occur keep +infinity */
            if(tot>=1&&tot<=DM) v=Fms[tot][(long)didx[ci][cj]*nms[tot]+msrank(tot,word)];
            Fcc[code*C*C+ci*C+cj]=v; } }
    printf("parameters: a = %d/%d, %d hexagonal cells (RHO = %d), B = %d, DM = %d, u = %d/%d, edges (in u):",AN,AD,C,RHO,B,DM,UN,UD); for(int b=1;b<NB;b++) printf(" %ld",Ed[b]); printf(", NT = %d, ZT = %d\n",NT,ZT);
    { int c0=0; for(int c=0;c<C;c++) if(cm0[c]==0&&cm1[c]==0) c0=c; int c1=0; for(int c=0;c<C;c++) if(cm0[c]==1&&cm1[c]==0) c1=c;
      printf("sample table entries Fbar(d; one gap in bin b): (d=0; b=0) %.9f  (d=0; b=%d) %.9f  (d=(1,0); b=0) %.9f  (d=(%d,%d); b=0) %.9f\n",
        Fcc[powD[0]*C*C+c0*C+c0],NB-1,Fcc[powD[NB-1]*C*C+c0*C+c0],Fcc[powD[0]*C*C+c0*C+c1],cm0[C-1]-cm0[0],cm1[C-1]-cm1[0],Fcc[powD[0]*C*C+0*C+C-1]); }
    if(getenv("TABLEONLY")){ /* all entries with one or two gaps: F len d0 d1 (counts per bin) value */
        int tl=atoi(getenv("TABLELEN")?getenv("TABLELEN"):"2");
        for(int len=1;len<=tl&&len<=DM;len++) for(int d=0;d<ND;d++){ int word[16]; for(int i=0;i<len;i++) word[i]=0;
            for(;;){ printf("F %d %d %d",len,dd0[d],dd1[d]); for(int i=0;i<len;i++) printf(" %d",word[i]); printf(" %.12f\n",Fms[len][(long)d*nms[len]+msrank(len,word)]);
                int p=len-1; while(p>=0&&word[p]==NB-1) p--; if(p<0) break; word[p]++; for(int i=p+1;i<len;i++) word[i]=word[p]; } }
        return 0; }
    /* ---- symmetries of the cluster ---- */
    NSYM=12; for(int g=0;g<12;g++) for(int c=0;c<C;c++){ int a0=cm0[c],a1=cm1[c]; if(g>=6){ a1=-(a0+a1); }       /* reflection (m0, m1) -> (m0, -(m0+m1)) */
        for(int r=0;r<g%6;r++){ int t=a0; a0=-a1; a1=t+a1; }                                                       /* rotation by 60 degrees: (m0, m1) -> (-m1, m0+m1) */
        int f=-1; for(int e=0;e<C;e++) if(cm0[e]==a0&&cm1[e]==a1) f=e; if(f<0){ fprintf(stderr,"cluster symmetry\n"); return 1; } perm[g][c]=f; }
    NF=0; for(int c=0;c<C;c++){ int mn=c; for(int g=0;g<NSYM;g++) if(perm[g][c]<mn) mn=perm[g][c]; fidx[c]=(mn==c)?NF++:-1; }
    for(int c=0;c<C;c++){ gof[c]=-1; for(int g=0;g<NSYM;g++) if(fidx[perm[g][c]]>=0){ gof[c]=g; break; } if(gof[c]<0||(fidx[c]>=0&&gof[c]!=0)){ fprintf(stderr,"symmetry table\n"); return 1; }
        fnew[c]=fidx[perm[gof[c]][c]]; }
    for(int c=0;c<C;c++) if(perm[0][c]!=c){ fprintf(stderr,"first isometry is not the identity\n"); return 1; }
    /* ---- the allowed set: KMAX and WCAP ---- */
    for(int l=0;l<DM;l++) kmax[l]=B;
    { const char *e=getenv("KMAX"); if(e&&*e){ int cnt=0; char buf[256]; if(strlen(e)>255){ fprintf(stderr,"KMAX: string too long\n"); return 1; } strcpy(buf,e);
          if(e[0]==','||e[strlen(e)-1]==','||strstr(e,",,")){ fprintf(stderr,"KMAX: empty field\n"); return 1; }
          for(char *t=strtok(buf,",");t;t=strtok(NULL,",")){ if(cnt>=DM){ fprintf(stderr,"KMAX: too many numbers\n"); return 1; }
              char *end; long v=strtol(t,&end,10); if(end==t||*end||v<1||v>B){ fprintf(stderr,"KMAX: bad entry (whole numbers between 1 and B)\n"); return 1; } kmax[cnt++]=(int)v; }
          if(cnt!=DM){ fprintf(stderr,"KMAX needs DM numbers\n"); return 1; } }
      for(int l=0;l<DM;l++) if(kmax[l]<1||kmax[l]>B){ fprintf(stderr,"KMAX entries must be between 1 and B\n"); return 1; } }
    nwc=0; { const char *e=getenv("WCAP"); if(e&&*e){ char buf[256]; if(strlen(e)>255){ fprintf(stderr,"WCAP: string too long\n"); return 1; } strcpy(buf,e);
          if(e[0]==','||e[strlen(e)-1]==','||strstr(e,",,")){ fprintf(stderr,"WCAP: empty field\n"); return 1; }
          for(char *t=strtok(buf,",");t;t=strtok(NULL,",")){ int used=0;                         /* k:mu:b with 1 <= k <= B, 0 <= mu < DM, 0 <= b < NB, nothing after it */
              if(nwc>=16||sscanf(t,"%d:%d:%d%n",&wck[nwc],&wcm[nwc],&wcb[nwc],&used)!=3||t[used]!=0||wck[nwc]<1||wck[nwc]>B||wcm[nwc]<0||wcm[nwc]>=DM||wcb[nwc]<0||wcb[nwc]>=NB){ fprintf(stderr,"WCAP: bad entry (k:mu:b with 1 <= k <= B, 0 <= mu < DM, 0 <= b < NB)\n"); return 1; } nwc++; } } }
    printf("allowed states: KMAX ="); for(int l=0;l<DM;l++) printf(" %d",kmax[l]); printf("; WCAP ="); if(!nwc) printf(" none"); for(int i=0;i<nwc;i++) printf(" %d:%d:%d",wck[i],wcm[i],wcb[i]); printf("\n");
    /* ---- states ---- */
    int NM=1<<DM; soff=malloc(sizeof(long)*NM); mtop=malloc(sizeof(int)*NM); mpop=malloc(sizeof(int)*NM); nbm=malloc(sizeof(int)*NM); NSTO=0; NALL=0;
    for(int mk=0;mk<NM;mk++){ soff[mk]=-1; int pop=__builtin_popcount(mk); int m=0; for(int l=0;l<DM;l++) if(mk>>l&1) m=l; mtop[mk]=m; mpop[mk]=pop; nbm[mk]=NB;
        if(pop>B || (pop>0 && pop>kmax[m])) continue;                                              /* (K) */
        for(int i=0;i<nwc;i++) if(pop>=wck[i] && m>=wcm[i] && wcb[i]+1<nbm[mk]) nbm[mk]=wcb[i]+1;      /* (W) */
        soff[mk]=NSTO; long W=ipw(nbm[mk],m); NSTO+=(pop?NF*powC[pop-1]:1)*W; NALL+=powC[pop]*W; }
    fprintf(stderr,"allowed states %ld, stored %ld (%.2f GB for the table), %d symmetries, %d of %d cells in the fundamental set\n",NALL,NSTO,NSTO*4e-9,NSYM,NF,C);
    if(soff[0]!=0){ fprintf(stderr,"start state missing\n"); return 1; }
    const char *ck=getenv("CKPT"), *hfile=getenv("HFILE"), *hout=getenv("HOUT"); int pathcheck=getenv("PATHCHECK")!=NULL;
    float *h=calloc(NSTO,sizeof(float)), *h2=sweeps>0?malloc(sizeof(float)*NSTO):NULL; if(!h||(sweeps>0&&!h2)){ fprintf(stderr,"no memory\n"); return 1; }
    long hdr[64]; memset(hdr,0,sizeof(hdr)); hdr[0]=0x6d6365727472L; hdr[1]=AN; hdr[2]=AD; hdr[3]=RHO; hdr[4]=B; hdr[5]=DM; hdr[6]=UN; hdr[7]=UD; hdr[8]=NT; hdr[9]=ZT;
    hdr[10]=NB; for(int b=1;b<NB;b++) hdr[10+b]=Ed[b]; hdr[27]=NSTO; hdr[28]=NALL; for(int l=0;l<DM;l++) hdr[30+l]=kmax[l]; hdr[39]=nwc; for(int i=0;i<nwc&&i<8;i++) hdr[40+i]=wck[i]*10000+wcm[i]*100+wcb[i];
    if(ck){ FILE *fp=fopen(ck,"rb"); if(fp){ long hd2[64]; fseek(fp,0,SEEK_END); long sz=ftell(fp); rewind(fp);
            if(sz==(long)(sizeof(hdr)+NSTO*sizeof(float)) && fread(hd2,sizeof(long),64,fp)==64 && memcmp(hd2,hdr,sizeof(hdr))==0 && fread(h,sizeof(float),NSTO,fp)==(size_t)NSTO){
                long cleaned=0; for(long i=0;i<NSTO;i++) if(!(h[i]>=0) || h[i]>3e38f){ h[i]=0; cleaned++; }
                fprintf(stderr,"table read from checkpoint %s (entries set to 0: %ld)\n",ck,cleaned); }
            else { memset(h,0,NSTO*sizeof(float)); fprintf(stderr,"checkpoint not used (size or header differs)\n"); }
            fclose(fp); } }
    if(hfile){ FILE *fp=fopen(hfile,"rb"); if(!fp){ fprintf(stderr,"HFILE cannot be opened\n"); return 1; } fseek(fp,0,SEEK_END); long sz=ftell(fp); rewind(fp);
        if(sz!=(long)(NSTO*sizeof(float)) || fread(h,sizeof(float),NSTO,fp)!=(size_t)NSTO){ fprintf(stderr,"HFILE has the wrong size (needs %ld numbers of 4 bytes)\n",NSTO); return 1; } fclose(fp);
        long cleaned=0; for(long i=0;i<NSTO;i++) if(!(h[i]>=0) || h[i]>3e38f){ h[i]=0; cleaned++; }
        printf("table read from HFILE (entries that are not finite numbers >= 0: %ld)\n",cleaned);
        if(cleaned){ fprintf(stderr,"HFILE: %ld entries are not finite numbers >= 0; no bound\n",cleaned); return 1; } }
    double qbar=up_div(1.0,(double)C), wgt[16]; for(int b=0;b<NB;b++) wgt[b]=up_mul(pbar[b],qbar);       /* >= p_b / C */
    double gstar=0; int certified=0, badmode=0; long nonfin=0, badtab=0, nchecked=0, badpath=0; double t00=omp_get_wtime();
    for(int sw=0;sw<=sweeps;sw++){ int last=(sw==sweeps);
        double mx=-1e300,mn=1e300;
        if(last){ if(hout){ FILE *fp=fopen(hout,"wb"); if(!fp||fwrite(h,sizeof(float),NSTO,fp)!=(size_t)NSTO){ fprintf(stderr,"HOUT failed\n"); return 1; } fclose(fp); }
            if(getenv("HLIST")){ FILE *fp=fopen(getenv("HLIST"),"w"); if(!fp){ fprintf(stderr,"HLIST failed\n"); return 1; }
                for(int mk=0;mk<NM;mk++){ if(soff[mk]<0) continue; int p=mpop[mk],m=mtop[mk]; long W=nbm[mk],WS=ipw(W,m),ncs=p?NF*powC[p-1]:1;
                    for(long cs=0;cs<ncs;cs++) for(long wi=0;wi<WS;wi++){ long id=soff[mk]+cs*WS+wi; fprintf(fp,"%ld %d",id,mk); long t=cs;
                        for(int k=0;k<p;k++){ int c; if(k<p-1){ c=(int)(t%C); t/=C; } else { c=-1; for(int e=0;e<C;e++) if(fidx[e]==(int)t) c=e; } fprintf(fp," (%d,%d)",cm0[c],cm1[c]); }
                        fprintf(fp," |"); t=wi; for(int j=0;j<m;j++){ fprintf(fp," %d",(int)(t%W)); t/=W; } fprintf(fp," | %.9g\n",(double)h[id]); } }
                fclose(fp); }
            if(getenv("SELFTEST_INF")){ h[0]=INFINITY; h[NSTO-1]=INFINITY; h[NSTO/2]=INFINITY; fprintf(stderr,"SELFTEST_INF: +infinity put into the table\n"); }
            #pragma omp parallel for reduction(+:badtab)
            for(long i=0;i<NSTO;i++) if(!(h[i]>=0 && h[i]<=3e38f)) badtab++;                 /* table finite and >= 0 */
        }
        for(int mk=0;mk<NM;mk++){ if(soff[mk]<0) continue; int pop=mpop[mk],m=mtop[mk],L[MAXDM+2]; Opt o[64]; int no=options(mk,L,o); int n=pop+1; long ncc=powC[pop];
            long W=nbm[mk], WS=ipw(W,m), npb=NB*WS;
            /* per decision and per bins word after the reveal (digit 0 = bin of the new gap, digits 1..m = the word of
               the state): the edge table and the part of the index from the bins; -1 if the decision is not allowed */
            const double **Fp=malloc(sizeof(double*)*no*npb); long *bs=malloc(sizeof(long)*no*npb); long str[64];
            for(int q=0;q<no;q++) str[q]=ipw(nbm[o[q].mk2],o[q].m2);
            for(long pbn=0;pbn<npb;pbn++){ int dg[MAXDM+2]; dg[0]=(int)(pbn%NB); { long t=pbn/NB; for(int j=1;j<=m;j++){ dg[j]=(int)(t%W); t/=W; } } int nav=0;
                for(int q=0;q<no;q++){ long W2=nbm[o[q].mk2], wi=0, pw=1; int ok=1; for(int j=0;j<o[q].m2;j++){ if(dg[j]>=W2){ ok=0; break; } wi+=dg[j]*pw; pw*=W2; }
                    bs[q*npb+pbn]=ok?soff[o[q].mk2]+wi:-1; Fp[q*npb+pbn]=NULL; if(ok) nav++;
                    if(ok&&o[q].i>=0){ int cnt[16]={0}; for(int g=L[o[q].i];g<L[o[q].j];g++) cnt[dg[g]]++; long code=0; for(int t=0;t<NB;t++) code+=cnt[t]*powD[t]; Fp[q*npb+pbn]=Fcc+code*C*C; } }
                if(nav==0){ fprintf(stderr,"an allowed state has no allowed decision (lag set %d as a bit mask of lags, new bin %ld, index of the bins word %ld)\n",mk,pbn%NB,pbn/NB); return 1; } }
            #pragma omp parallel for schedule(dynamic,64) reduction(max:mx) reduction(min:mn) reduction(+:badmode,nonfin,nchecked,badpath)
            for(long cc=0;cc<ncc;cc++){ int cells[MAXDM+2]; { long t=cc; for(int k=1;k<n;k++){ cells[k]=t%C; t/=C; } }
                if(!last && pop>0 && fidx[cells[pop]]<0) continue;                             /* float iteration: stored states only.  Final sweep: every state. */
                if(fegetround()!=FE_DOWNWARD) badmode++;
                static const double zero=0.0;
                long cq[64],hs[64]; const int *pt[64];
                for(int q=0;q<no;q++){ long cc2=0; int kq=o[q].kq; pt[q]=perm[0]; hs[q]=0;
                    if(kq>=1){ int g=gof[cells[kq]]; for(int k=1;k<n;k++) if(o[q].mult[k]) cc2+=(long)(k==kq?fidx[perm[g][cells[k]]]:perm[g][cells[k]])*o[q].mult[k]; pt[q]=perm[g]; hs[q]=o[q].mult[0]*str[q]; }
                    else if(kq==0){ pt[q]=fnew; hs[q]=str[q]; }
                    cq[q]=cc2*str[q]; }
                long sbase; { int g=pop?gof[cells[pop]]:0; long c2=0; for(int k=1;k<=pop;k++) c2+=(long)(k==pop?fidx[perm[g][cells[k]]]:perm[g][cells[k]])*powC[k-1]; sbase=soff[mk]+c2*WS; }
                for(long bi=0;bi<WS;bi++){ double acc=0;
                    for(int b=0;b<NB;b++){ long pbn=b+NB*bi; const float *hp[64]; const double *fp[64]; long fs[64]; int qa[64],na=0;
                        for(int q=0;q<no;q++){ long bq=bs[q*npb+pbn]; if(bq<0) continue; int a=na++; qa[a]=q; hp[a]=h+bq+cq[q]; const double *T=Fp[q*npb+pbn];
                            if(!T){ fp[a]=&zero; fs[a]=0; } else if(o[q].i==0){ fp[a]=T+cells[o[q].j]; fs[a]=C; } else { fp[a]=T+cells[o[q].i]*C+cells[o[q].j]; fs[a]=0; } }
                        for(int c=0;c<C;c++){ double best=1e300;                                 /* the new point has cell c and gap bin b */
                            for(int a=0;a<na;a++){ int q=qa[a]; double v=up_add(fp[a][c*fs[a]],(double)hp[a][pt[q][c]*hs[q]]); if(v<best) best=v; }
                            acc=up_add(acc,up_mul(wgt[b],best)); }
                        if(pathcheck){ int dg[MAXDM+2]; dg[0]=b; { long t=bi; for(int j=1;j<=m;j++){ dg[j]=(int)(t%W); t/=W; } }
                            for(int c=0;c<C;c++) for(int q=0;q<no;q++){ int cl2[MAXDM+2],p2=0; cells[0]=c; for(int k=0;k<n;k++) if(k!=o[q].i&&k!=o[q].j) cl2[p2++]=cells[k];
                                long want=stidx(o[q].mk2,cl2,dg), got=bs[q*npb+pbn]<0?-1:bs[q*npb+pbn]+cq[q]+pt[q][c]*hs[q]; if(want!=got) badpath++; } } }
                    long id=sbase+bi;
                    if(pathcheck){ int dg[MAXDM+2]; { long t=bi; for(int j=0;j<m;j++){ dg[j]=(int)(t%W); t/=W; } } if(stidx(mk,cells+1,dg)!=id) badpath++; }
                    double res=up_add(acc,-(double)h[id]); if(res>mx) mx=res; if(res<mn) mn=res;
                    if(!(res>-1e300 && res<1e300)) nonfin++;                                   /* also catches NaN */
                    if(last) nchecked++; else h2[id]=(float)acc; } }
            free(Fp); free(bs); }
        if(last){ gstar=mx; certified=1; fprintf(stderr,"final sweep: residual in [%.9f, %.9f], states checked %ld of %ld  (%.0f s)\n",mn,mx,nchecked,NALL,omp_get_wtime()-t00); break; }
        /* damped step (the chain has period 2), then shift to min 0 */
        float hm=3e38f;
        #pragma omp parallel for reduction(min:hm)
        for(long i=0;i<NSTO;i++){ float v=0.5f*h[i]+0.5f*h2[i]; h[i]=v; if(v<hm) hm=v; }
        #pragma omp parallel for
        for(long i=0;i<NSTO;i++){ float v=h[i]-hm; h[i]=v>0?v:0.0f; }
        fprintf(stderr,"sweep %d residual in [%.7f, %.7f]  (%.0f s)\n",sw,mn,mx,omp_get_wtime()-t00);
        if(ck && (sw%10==9 || sw==sweeps-1)){ char tmp[1024]; snprintf(tmp,sizeof(tmp),"%s.tmp",ck); FILE *fp=fopen(tmp,"wb");
            if(fp){ size_t w0=fwrite(hdr,sizeof(long),64,fp), w=fwrite(h,sizeof(float),NSTO,fp); fclose(fp); if(w0==64 && w==(size_t)NSTO) rename(tmp,ck); } }
        if(mx-mn<1e-6 && sw<sweeps-1){ fprintf(stderr,"converged; going to the final sweep\n"); sw=sweeps-1; }
    }
    free(h2);
    { float hmin=h[0],hmax=h[0]; for(long i=0;i<NSTO;i++){ if(h[i]<hmin) hmin=h[i]; if(h[i]>hmax) hmax=h[i]; }
      if(!(hmin>=0) || !(hmax<=3e38f)){ printf("ERROR: table not finite and >= 0\n"); anyfail=1; }
      printf("h in [%.6f, %.6f], h(start) = %.6f, allowed states %ld, stored %ld\n",hmin,hmax,h[0],NALL,NSTO); }
    if(iv_fail||badmode) anyfail=1;
    if(pathcheck){ printf("PATHCHECK: index mismatches %ld\n",badpath); if(badpath) anyfail=1; }
    if(badtab||nonfin||!certified||nchecked!=NALL||!(gstar>0 && gstar<1e6)){ anyfail=1; printf("ERROR: table entries not finite: %ld, residuals not finite: %ld, states checked: %ld of %ld\n",badtab,nonfin,nchecked,NALL); }
    if(anyfail){ printf("FAILED: no bound (interval failures or guards: %d, wrong rounding mode seen: %d)\n",anyfail,badmode); return 1; }
    fesetround(FE_UPWARD);                                   /* glibc printf rounds in the current mode: print upper values */
    printf("CERTIFIED: g* <= %.10f   (interval failures: %d, wrong rounding mode seen: %d, final sweep done: %d)\n",gstar,anyfail,badmode,certified);
    printf("beta_MM(3) <= %.7f\n", gstar);
    fesetround(FE_DOWNWARD);
    /* ---- direct simulation of the rule (float check, exact coordinates; all indices by the slow general function) ---- */
    { long NE=atol(getenv("EVAL")?getenv("EVAL"):"0"); if(NE>0){ fesetround(FE_TONEAREST);
        uint64_t s0=88172645463325252ULL,s1=0x9E3779B97F4A7C15ULL;
        #define RND ({ uint64_t xx=s0,yy=s1; s0=yy; xx^=xx<<23; s1=xx^yy^(xx>>17)^(yy>>26); ((s1+yy)>>11)*(1.0/9007199254740992.0); })
        const double EX[3]={1,-0.5,-0.5}, EY[3]={0,sqrt(3.0)/2,-sqrt(3.0)/2}; double wf=sqrt(2*sqrt(3.0)*lamf/(9.0*C));
        double X[MAXDM+2],Y[MAXDM+2],Z[MAXDM+2]; int cl[MAXDM+2],un[MAXDM+2],bn[MAXDM+2]; for(int l=0;l<=DM;l++){ un[l]=0; bn[l]=0; cl[l]=0; X[l]=Y[l]=Z[l]=0; }
        double z=0,tot=0; long edges=0; int maxpop=0;
        for(long it=0;it<NE;it++){ double gp=-log(1-RND)/lamf; int b=0; while(b<NB-1&&gp>=edgef[b+1]) b++; z+=gp;
            int c=(int)(C*RND); if(c>=C) c=C-1; int kk=(int)(3*RND); if(kk>2) kk=2; double al=RND, be=RND;
            double x1=wf*(cm0[c]*EX[0]+cm1[c]*EX[1]-(cm0[c]+cm1[c])*EX[2]+al*EX[kk]+be*EX[(kk+1)%3]), y1=wf*(cm0[c]*EY[0]+cm1[c]*EY[1]-(cm0[c]+cm1[c])*EY[2]+al*EY[kk]+be*EY[(kk+1)%3]);
            /* before the reveal: un[l] = unmatched at lag l; bn[j] = bin of the gap between lag j+1 and lag j */
            int mask=0,cells[MAXDM+2],pop=0,top=0; for(int l=0;l<DM;l++) if(un[l]){ mask|=1<<l; cells[1+pop++]=cl[l]; top=l; }
            if(soff[mask]<0){ fprintf(stderr,"eval: lag set not allowed\n"); return 1; }
            int dg[MAXDM+2]; dg[0]=b; for(int j=0;j<top;j++){ dg[j+1]=bn[j]; if(bn[j]>=nbm[mask]){ fprintf(stderr,"eval: bins word not allowed\n"); return 1; } }
            int L[MAXDM+2]; Opt o[64]; int no=options(mask,L,o), n=pop+1; cells[0]=c; double best=1e300; int ba=-1;
            for(int q=0;q<no;q++){ int cl2[MAXDM+2],p2=0; for(int k=0;k<n;k++) if(k!=o[q].i&&k!=o[q].j) cl2[p2++]=cells[k];
                long id=stidx(o[q].mk2,cl2,dg); if(id<0) continue; double v=h[id];
                if(o[q].i>=0){ int cnt[16]={0}; for(int g=L[o[q].i];g<L[o[q].j];g++) cnt[dg[g]]++; long code=0; for(int t=0;t<NB;t++) code+=cnt[t]*powD[t]; v+=Fcc[code*C*C+cells[o[q].i]*C+cells[o[q].j]]; }
                if(v<best){ best=v; ba=q; } }
            if(ba<0){ fprintf(stderr,"eval: no allowed decision\n"); return 1; }
            for(int l=DM;l>0;l--){ X[l]=X[l-1]; Y[l]=Y[l-1]; Z[l]=Z[l-1]; cl[l]=cl[l-1]; un[l]=un[l-1]; bn[l]=bn[l-1]; }
            X[0]=x1; Y[0]=y1; Z[0]=z; cl[0]=c; un[0]=1; bn[0]=b;
            if(o[ba].i>=0){ int p=L[o[ba].i],q=L[o[ba].j]; double dx=X[p]-X[q],dy=Y[p]-Y[q],dz=Z[p]-Z[q]; tot+=sqrt(dx*dx+dy*dy+dz*dz); edges++; if(!un[p]||!un[q]){ fprintf(stderr,"eval: pair\n"); return 1; } un[p]=un[q]=0; }
            if(un[DM]){ fprintf(stderr,"eval: lag DM unmatched\n"); return 1; }
            { int p=0; for(int l=0;l<DM;l++) p+=un[l]; if(p>maxpop) maxpop=p; } }
        printf("direct simulation of the rule on %ld points (float, not part of the proof): %ld edges, cost per point %.5f, largest buffer %d\n",NE,edges,tot/NE,maxpop); } }
    return anyfail;
}
