/* Certified upper bound g* for the buffer rule of ../NOTE.md, post-decision form (Remark 6.1).  beta <= g*.
   One rounding mode: FE_DOWNWARD everywhere (iv.h); upper ends by negation.

   usage: buffer_cert AN AD G B DM UN UD NT ZT sweeps E_1 ... E_{NB-1}
     a = AN/AD, lam = a^2, cell side w = a/G.
     u = UN/UD is the lattice step for heights; the bin edges are e_b = E_b * u (integers E_b), e_NB = infinity.
     NT: sub-intervals per unit for the lateral differences.  ZT: lattice cells used above the last edge.
   Steps (section 6 of NOTE.md):
     1. Fbar >= F: for a function convex in each variable separately, replacing an independent variable on a
        sub-interval [p,q] by the two-point law on {p,q} with the same mass and mean can only raise the expectation.
        sqrt(x^2 + y^2 + (z_1+...+z_l)^2) is convex in x, in y and in each z_i.  So F <= the finite sum over the
        lattice laws; all weights are rounded up (every term is >= 0).  For the unbounded part z > zc of the last
        bin: f(.., z) <= f(.., zc) + (z - zc), an atom at zc plus the additive constant E(z - zc)_+ / p_b.
     2. pbar_b >= p_b, qbar >= 1/G^2.
     3. h: float value iteration, shifted to min h = 0 (not part of the proof).
     4. g* by the post-decision form below, rounded up.
   Post-decision form (same inequality as (5.1) at the policy's choice; see NOTE.md, Remark 6.1):
     a table e >= 0 is stored on the post-decision states p = (state after the choice of u, before the new point);
     h(s) := min over allowed u of [ Fbar(s,u) + e(p(s,u)) ]   (computed with upward rounding; h >= 0);
     g*   := max over all p of [ sum_d qbar pbar_b h(p.d) - e(p) ]   (p.d = the state after the new data d).
     For the minimising u:  Fbar(s,u) + sum_d qbar pbar_b h(s'(s,u,d)) <= Fbar(s,u) + e(p(s,u)) + g* <= h(s) + g*.
   Storage: e is ANY table >= 0.  We take e(p) = T[g_p . p], where g_p is the symmetry of the square (reflections of
   the two axes, swap of the axes) that brings the cell of the current point of p into 0 <= i <= j <= (G-1)/2,
   applied to all cells of p, and T is a single-precision table on the post-decision states whose current cell lies
   in that set.  This is a choice of e, nothing else: the inequality is checked at EVERY post-decision state p, and
   through p.d at every state.
   CKPT=file in the environment: the table T is read from the file if it exists and written to it every 5 sweeps.
     The file starts with a header (all arguments and the table length); a file with another header is not used.
     Entries that are not finite numbers >= 0 are set to 0 on reading.
   Guard: the table must consist of finite numbers >= 0 when the final sweep starts (nothing writes to it during
     that sweep), and every residual of the final sweep must be a finite number; otherwise the program prints
     FAILED and no bound.  SELFTEST_INF=1 in the environment puts +infinity into the table before the final sweep,
     to test this guard: the run must then end with FAILED.
   EVAL=n in the environment: direct simulation of the policy on n points (float check, not part of the proof). */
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
static I Ia,Ilam,Iw,Iu; static double pbar[16],pflo[16],edgef[16],af,lamf;
static long pw[16],cp[8]; static double *E[16];
#define MAXCFG 4096
static int ncfg,cfgU[MAXCFG][8],cfgF[MAXCFG],cfgL[MAXCFG]; static long off[MAXCFG];
/* symmetries of the G x G grid of cells */
static int NF, gof[64], fidx[64], perm[8][64];
static void sym_setup(void){
    for(int g=0;g<8;g++) for(int i=0;i<G;i++) for(int j=0;j<G;j++){ int a=i,b=j; if(g&2) a=G-1-a; if(g&4) b=G-1-b; if(g&1){ int t=a;a=b;b=t; } perm[g][i*G+j]=a*G+b; }
    NF=0; for(int i=0;i<G;i++) for(int j=0;j<G;j++) fidx[i*G+j]=(i<=j && 2*j<=G-1)? NF++ : -1;
    for(int c=0;c<G*G;c++){ gof[c]=-1; for(int g=0;g<8;g++) if(fidx[perm[g][c]]>=0){ gof[c]=g; break; } }
}
static inline long permc(int g,long x,int n){ long r=0, m=1; for(int i=0;i<n;i++){ r+=m*perm[g][x%C]; x/=C; m*=C; } return r; }
static int findcfg(int *U,int f){ for(int q=0;q<ncfg;q++){ if(cfgF[q]!=f) continue; int ok=1; for(int k=0;k<B;k++) if(cfgU[q][k]!=U[k]) ok=0; if(ok) return q; } return -1; }
static inline double up_sqrt(double x){ return nextafter(sqrt(x),INFINITY); }

/* lattice law of one gap in bin b: weights wz[b][k] at height k*u, k = 0..nz[b]-1 (upper bounds), and eps[b] */
static double *wz[16]; static long nz[16]; static double epsb[16];
/* lateral nodes: t_i = -1 + i/NT, i = 0..2NT, weights wt[i] (upper bounds) of the triangular law of V - V' */
static double *wt;
/* multiset tables */
static double *Fms[16]; static long nms[16];           /* Fms[len][ (dx*G+dy)*nms[len] + rank ] */
static long msrank(int len,const int *srt){ /* rank of a nondecreasing word in lexicographic order */
    long r=0; int prev=0; for(int i=0;i<len;i++){ for(int v=prev;v<srt[i];v++){ /* count words with this digit v at position i */
            long cnt=1; int rem=len-i-1, m=NB-v; /* multisets of size rem from m symbols: C(rem+m-1, rem) */
            for(int j=1;j<=rem;j++){ cnt=cnt*(m-1+j)/j; }
            r+=cnt; } prev=srt[i]; } return r; }
static double **XY2; static double **XYW; static long nxy;   /* per offset pair: r^2 upper and weight upper */
static void fill_entry(int len,const int *word,const double *pm,long npm,int nlast){
    long rk=msrank(len,word);
    #pragma omp parallel for schedule(dynamic)
    for(int dxy=0;dxy<G*G;dxy++){ int dx=dxy/G, dy=dxy%G; if(dx>dy) continue; iv_init();
        if(fegetround()!=FE_DOWNWARD) iv_fail=1;
        double *z2=malloc(sizeof(double)*npm); for(long k=0;k<npm;k++){ I z=imul(ip((double)k),Iu); z2[k]=isqr(z).hi; }
        const double *r2=XY2[dxy], *ww=XYW[dxy]; double tot=0;
        for(long i=0;i<nxy;i++){ if(ww[i]<=0) continue; double s=0, r=r2[i];
            for(long k=0;k<npm;k++){ if(pm[k]>0) s=up_add(s, up_mul(pm[k], up_sqrt(up_add(r,z2[k])))); }
            tot=up_add(tot, up_mul(ww[i],s)); }
        double add=0; for(int i=0;i<len;i++) if(word[i]==NB-1) add=up_add(add,epsb[NB-1]);
        tot=up_add(tot,add);
        Fms[len][(long)(dx*G+dy)*nms[len]+rk]=tot; Fms[len][(long)(dy*G+dx)*nms[len]+rk]=tot;
        free(z2); if(iv_fail){ _Pragma("omp critical") anyfail=1; } }
    (void)nlast;
}
static void rec(int len,int *word,const double *pm,long npm){
    if(len>=1) fill_entry(len,word,pm,npm,0);
    if(len==DM+1) return;
    for(int b=(len?word[len-1]:0); b<NB; b++){ long n2=npm+nz[b]-1; if(len==0) n2=nz[b];
        double *q=calloc(n2,sizeof(double));
        if(len==0){ memcpy(q,wz[b],sizeof(double)*nz[b]); }
        else{ for(long i=0;i<npm;i++){ if(pm[i]<=0) continue; double pi=pm[i]; const double *wb=wz[b];
                for(long j=0;j<nz[b];j++){ if(wb[j]>0) q[i+j]=up_add(q[i+j], up_mul(pi,wb[j])); } } }
        word[len]=b; rec(len+1,word,q,n2); free(q); }
}
int main(int argc,char**argv){
    if(argc<12){ fprintf(stderr,"usage: AN AD G B DM UN UD NT ZT sweeps E_1 ...\n"); return 1; }
    int AN=atoi(argv[1]),AD=atoi(argv[2]); G=atoi(argv[3]); B=atoi(argv[4]); DM=atoi(argv[5]); int UN=atoi(argv[6]),UD=atoi(argv[7]);
    NT=atoi(argv[8]); ZT=atoi(argv[9]); int sweeps=atoi(argv[10]); NB=argc-11+1; Ed[0]=0; for(int b=1;b<NB;b++) Ed[b]=atol(argv[10+b]);
    if(G<1||G>8||B<1||B>6||DM<B||DM>14||NB<1||NB>16||AN<1||AD<1||UN<1||UD<1||NT<1||ZT<1||sweeps<0){ fprintf(stderr,"argument out of range\n"); return 1; }
    { double t=1; for(int k=0;k<=DM;k++) t*=NB; if(t>=2147483648.0){ fprintf(stderr,"too many bin words\n"); return 1; } }
    for(int b=1;b<NB;b++) if(Ed[b]<=Ed[b-1]){ fprintf(stderr,"bin edges must increase\n"); return 1; }
    iv_init();
    #pragma omp parallel
    { iv_init(); }
    C=G*G; Ia=idiv(ip(AN),ip(AD)); Ilam=isqr(Ia); Iw=idiv(Ia,ip(G)); Iu=idiv(ip(UN),ip(UD));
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
    /* ---- lateral law: T = V - V', density 1 - |t|; nodes t_i = -1 + i/NT ---- */
    wt=calloc(2*NT+1,sizeof(double));
    for(int i=0;i<NT;i++){ /* cell [p,q] in s = t + 1 in [0,1], density s */
        I p=idiv(ip(i),ip(NT)), q=idiv(ip(i+1),ip(NT));
        I mu=iscale(isub(isqr(q),isqr(p)),0.5);
        I m1=idiv(isub(imul(isqr(q),q),imul(isqr(p),p)),ip(3.0));
        I wq=idiv(isub(m1,imul(p,mu)),isub(q,p)), wp=idiv(isub(imul(q,mu),m1),isub(q,p));
        double a1=wq.hi<0?0:wq.hi, a0=wp.hi<0?0:wp.hi;
        wt[i]=up_add(wt[i],a0); wt[i+1]=up_add(wt[i+1],a1);
        wt[2*NT-i]=up_add(wt[2*NT-i],a0); wt[2*NT-i-1]=up_add(wt[2*NT-i-1],a1); }   /* mirror image t -> -t */
    { double sw=0; for(int i=0;i<=2*NT;i++) sw=up_add(sw,wt[i]); fprintf(stderr,"lateral weights sum <= %.15f\n",sw);
      for(int b=0;b<NB;b++){ double s=0; for(long k=0;k<nz[b];k++) s=up_add(s,wz[b][k]); fprintf(stderr,"bin %d: p in [%.15g, %.15g], lattice weights sum <= %.15f, eps %.3e\n",b,pflo[b],pbar[b],s,epsb[b]); } }
    nxy=(long)(2*NT+1)*(2*NT+1); XY2=malloc(sizeof(double*)*G*G); XYW=malloc(sizeof(double*)*G*G);
    for(int dxy=0;dxy<G*G;dxy++){ int dx=dxy/G, dy=dxy%G; XY2[dxy]=malloc(sizeof(double)*nxy); XYW[dxy]=malloc(sizeof(double)*nxy);
        for(int i=0;i<=2*NT;i++) for(int j=0;j<=2*NT;j++){
            I X=imul(Iw,iadd(ip(dx),isub(idiv(ip(i),ip(NT)),ip(1.0)))), Y=imul(Iw,iadd(ip(dy),isub(idiv(ip(j),ip(NT)),ip(1.0))));
            XY2[dxy][(long)i*(2*NT+1)+j]=iadd(isqr(X),isqr(Y)).hi; XYW[dxy][(long)i*(2*NT+1)+j]=up_mul(wt[i],wt[j]); } }
    /* ---- table Fbar over multisets, then by words ---- */
    for(int len=1;len<=DM+1;len++){ long cnt=1; for(int j=1;j<=len;j++) cnt=cnt*(NB-1+j)/j; nms[len]=cnt; Fms[len]=calloc((size_t)C*cnt,sizeof(double)); }
    { int word[16]; double t0=omp_get_wtime(); rec(0,word,NULL,0); fprintf(stderr,"table done in %.0f s\n",omp_get_wtime()-t0); }
    for(int len=1;len<=DM+1;len++){ E[len]=malloc(sizeof(double)*C*pw[len]);
        for(long code=0;code<pw[len];code++){ int d[16]; long c=code; for(int k=0;k<len;k++){ d[k]=c%NB; c/=NB; }
            for(int i=1;i<len;i++){ int v=d[i],j=i-1; while(j>=0&&d[j]>v){ d[j+1]=d[j]; j--; } d[j+1]=v; }
            long rk=msrank(len,d); for(int dxy=0;dxy<C;dxy++) E[len][dxy*pw[len]+code]=Fms[len][(long)dxy*nms[len]+rk]; } }
    printf("parameters: a = %d/%d, G = %d, B = %d, DM = %d, u = %d/%d, edges (in u):",AN,AD,G,B,DM,UN,UD); for(int b=1;b<NB;b++) printf(" %ld",Ed[b]); printf(", NT = %d, ZT = %d\n",NT,ZT);
    printf("sample table entries Fbar(dx,dy; bins): (0,0;0) %.9f  (0,0;%d) %.9f  (1,0;0) %.9f  (%d,%d;0) %.9f\n",E[1][0],NB-1,E[1][NB-1],E[1][(1*G+0)*pw[1]],G-1,G-1,E[1][((G-1)*G+G-1)*pw[1]]);
    if(getenv("TABLEONLY")){ /* print all entries of length <= 2 for outside checks */
        for(int len=1;len<=2&&len<=DM+1;len++) for(int dxy=0;dxy<C;dxy++) for(long code=0;code<pw[len];code++) printf("F %d %d %d %ld %.12f\n",len,dxy/G,dxy%G,code,E[len][dxy*pw[len]+code]);
        return 0; }
    /* ---- states ---- */
    if(C>64){ fprintf(stderr,"G too large\n"); return 1; }
    sym_setup(); for(int c=0;c<C;c++) if(gof[c]<0 || (fidx[c]>=0 && gof[c]!=0)){ fprintf(stderr,"symmetry table\n"); return 1; }
    long NS=0, NP=0, NT_=0; ncfg=0;
    for(int mask=0;mask<(1<<DM);mask++){ if(__builtin_popcount(mask)!=B-1) continue; int U[8]; U[0]=0; int k=1; for(int l=1;l<=DM;l++) if(mask>>(l-1)&1) U[k++]=l;
        for(int f=1;f<=DM+1;f++){ if(f<=DM&&(mask>>(f-1)&1)) continue; if(ncfg>=MAXCFG){ fprintf(stderr,"too many configs\n"); return 1; }
            int q=ncfg++; memcpy(cfgU[q],U,sizeof(U)); cfgF[q]=f; int L=f>U[B-1]?f:U[B-1]; cfgL[q]=L; off[q]=NT_;
            NS+=cp[B+1]*pw[L]; NP+=cp[B]*pw[L-1]; NT_+=(long)NF*cp[B-1]*pw[L-1]; } }
    fprintf(stderr,"configs %d, states %ld, post-decision states %ld, bins %d; table T: %ld entries (%d of %d current cells)\n",ncfg,NS,NP,NB,NT_,NF,C);
    /* the state set contains the start states (lags 0..B-1 in U, f = B, all cells and bins) and is closed under the
       steps: every allowed step is looked up with findcfg below and the program stops if a target is missing. */
    { int U0[8]; for(int i=0;i<B;i++) U0[i]=i; if(findcfg(U0,B)<0){ fprintf(stderr,"start configuration missing\n"); return 1; } }
    { int expect=0; for(int mask=0;mask<(1<<DM);mask++) if(__builtin_popcount(mask)==B-1) expect+=DM+1-(B-1); if(expect!=ncfg){ fprintf(stderr,"config count\n"); return 1; } }
    static int TQ[MAXCFG][8],TL[MAXCFG][8],LO[MAXCFG][8],LN[MAXCFG][8];
    for(int q=0;q<ncfg;q++){ int *U=cfgU[q], f=cfgF[q], any=0;
        for(int j=0;j<B;j++){ int U2[8]; U2[0]=0; int k=1; for(int i=0;i<B;i++) if(i!=j) U2[k++]=U[i]+1; int ok=U2[B-1]<=DM;
            TQ[q][j]=ok?findcfg(U2,U[j]+1):-1; if(ok&&TQ[q][j]<0){ fprintf(stderr,"config missing\n"); return 1; }
            TL[q][j]=ok?cfgL[TQ[q][j]]:0; LO[q][j]=U[j]<f?U[j]:f; LN[q][j]=(U[j]<f?f:U[j])-LO[q][j]; any|=ok;
            if(ok && (TL[q][j]-1>cfgL[q] || LO[q][j]+LN[q][j]>cfgL[q] || LN[q][j]<1)){ fprintf(stderr,"window error\n"); return 1; } }
        if(!any){ fprintf(stderr,"state without allowed step\n"); return 1; } }
    const char *ck=getenv("CKPT");
    float *e=calloc(NT_,sizeof(float)), *e2=malloc(sizeof(float)*NT_); if(!e||!e2){ fprintf(stderr,"no memory\n"); return 1; }
    long hdr[32]; memset(hdr,0,sizeof(hdr)); hdr[0]=0x62756666657231L; hdr[1]=AN; hdr[2]=AD; hdr[3]=G; hdr[4]=B; hdr[5]=DM; hdr[6]=UN; hdr[7]=UD; hdr[8]=NT; hdr[9]=ZT;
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
              for(long cr=0;cr<C*nrest;cr++){ int cc=(int)(cr/nrest); long rest=cr%nrest; int g=gof[cc]; if(!last && g!=0) continue;   /* iteration on the table; final check on all p */
                if(fegetround()!=FE_DOWNWARD) badmode++;
                long pb=off[q]+((long)fidx[perm[g][cc]]*cp[B-1]+permc(g,rest,B-1))*pw[L-1];        /* e(p) = T[g . p] */
                int cell[8]; { long t=rest; for(int i=B-1;i>=1;i--){ cell[i]=(int)(t%C); t/=C; } }
                for(long code=0;code<pw[L];code++) A[code]=0;
                for(int k=0;k<C;k++){ cell[0]=k;                                             /* the new point has cell k */
                    const double *Ej[8]; const float *ej[8]; int nj=0, jj[8];
                    for(int j=0;j<B;j++){ if(TQ[q][j]<0) continue; int cu=cell[j];
                        int dj=abs(cc/G-cu/G)*G+abs(cc%G-cu%G); int gj=gof[cu]; long oth=0; for(int i=0;i<B;i++) if(i!=j) oth=oth*C+perm[gj][cell[i]];
                        Ej[nj]=E[LN[q][j]]+(long)dj*pw[LN[q][j]]; ej[nj]=e+off[TQ[q][j]]+((long)fidx[perm[gj][cu]]*cp[B-1]+oth)*pw[TL[q][j]-1]; jj[nj]=j; nj++; }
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
        long K=-1; double z=0;
        #define REVEAL { K++; double gp=-log(1-RND)/lamf; z+=gp; int b=0; while(b<NB-1&&gp>=edgef[b+1]) b++; pg[K]=b; px[K]=af*RND; py[K]=af*RND; pz[K]=z; int i=(int)(px[K]/af*G); if(i>=G)i=G-1; int j=(int)(py[K]/af*G); if(j>=G)j=G-1; pc[K]=i*G+j; }
        for(int i=0;i<=B;i++) REVEAL
        long cr=0; long U[8]; for(int i=0;i<B;i++) U[i]=K-i;
        double tot=0; long steps=0;
        for(long it=0;it<NE;it++){ int Ul[8]; for(int i=0;i<B;i++) Ul[i]=(int)(K-U[i]); int f=(int)(K-cr); int q=findcfg(Ul,f); if(q<0){ fprintf(stderr,"eval: config missing\n"); return 1; }
            int L=cfgL[q]; long code=0; for(int k=L;k>=1;k--) code=code*NB+pg[K-k+1];
            double best=1e300; int bj=-1; int cc=pc[cr];
            for(int j=0;j<B;j++){ if(TQ[q][j]<0) continue; int cu=pc[U[j]]; int dj=abs(cc/G-cu/G)*G+abs(cc%G-cu%G); int gj=gof[cu]; long oth=0; for(int i=0;i<B;i++) if(i!=j) oth=oth*C+perm[gj][pc[U[i]]];
                long sub=(code/pw[LO[q][j]])%pw[LN[q][j]];
                double v=E[LN[q][j]][(long)dj*pw[LN[q][j]]+sub]+e[off[TQ[q][j]]+((long)fidx[perm[gj][cu]]*cp[B-1]+oth)*pw[TL[q][j]-1]+code%pw[TL[q][j]-1]]; if(v<best){best=v;bj=j;} }
            long tr=U[bj]; double dx=px[tr]-px[cr],dy=py[tr]-py[cr],dz=pz[tr]-pz[cr]; tot+=sqrt(dx*dx+dy*dy+dz*dz); steps++; cr=tr;
            for(int i=bj;i>0;i--){ U[i]=U[i-1]; }
            REVEAL; U[0]=K; }
        printf("direct simulation of the policy on %ld points (float, not part of the proof): cost per point %.5f\n",steps,tot/steps); } }
    return anyfail;
}
