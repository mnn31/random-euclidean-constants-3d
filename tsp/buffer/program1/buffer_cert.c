/* Certified upper bound g* for the buffer rule of NOTE.md (3D TSP upper bound).  beta <= g*.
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
     4. g* = max over all states of  min_u [ Fbar + sum_d qbar pbar_b h(s') ] - h(s), rounded up.
   Storage of h: h is ANY function >= 0 on the states (NOTE.md, section 5).  We take h(s) = T[g_s . s], where g_s is
   the symmetry of the square (reflections of the two axes, swap of the axes) that brings the cell of the current
   point into the set 0 <= i <= j <= (G-1)/2, applied to all cells of s, and T is a table on the states whose
   current cell lies in that set.  This is a choice of h, nothing else: inequality (5.1) is checked at EVERY state.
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
    long NS=0, NT_=0; ncfg=0;
    for(int mask=0;mask<(1<<DM);mask++){ if(__builtin_popcount(mask)!=B-1) continue; int U[8]; U[0]=0; int k=1; for(int l=1;l<=DM;l++) if(mask>>(l-1)&1) U[k++]=l;
        for(int f=1;f<=DM+1;f++){ if(f<=DM&&(mask>>(f-1)&1)) continue; int q=ncfg++; memcpy(cfgU[q],U,sizeof(U)); cfgF[q]=f; int L=f>U[B-1]?f:U[B-1]; cfgL[q]=L; off[q]=NT_; NS+=cp[B+1]*pw[L]; NT_+=(long)NF*cp[B]*pw[L]; } }
    fprintf(stderr,"configs %d states %ld bins %d; table of h: %ld entries (%d of %d current cells)\n",ncfg,NS,NB,NT_,NF,C);
    /* the state set contains the start states (lags 0..B-1 in U, f = B, all cells and bins) and is closed under the
       steps: every allowed step is looked up with findcfg below and the program stops if a target is missing. */
    { int U0[8]; for(int i=0;i<B;i++) U0[i]=i; if(findcfg(U0,B)<0){ fprintf(stderr,"start configuration missing\n"); return 1; } }
    { int expect=0; for(int mask=0;mask<(1<<DM);mask++) if(__builtin_popcount(mask)==B-1) expect+=DM+1-(B-1); if(expect!=ncfg){ fprintf(stderr,"config count\n"); return 1; } }
    float *h=calloc(NT_,sizeof(float)); if(!h){ fprintf(stderr,"no memory\n"); return 1; }
    double **M=malloc(sizeof(double*)*ncfg); for(int q=0;q<ncfg;q++) M[q]=malloc(sizeof(double)*cp[B]*pw[cfgL[q]-1]);
    double qbar=up_div(1.0,(double)C);
    double gstar=0; int certified=0, badmode=0;
    for(int sw=0;sw<=sweeps;sw++){ int last=(sw==sweeps);
        /* marginal over the new point (cell k, bin t): M >= sum qbar pbar_t h(...)   (h >= 0; all rounded up) */
        for(int q=0;q<ncfg;q++){ int L=cfgL[q]; long nr=cp[B]*pw[L-1];
            #pragma omp parallel for schedule(static) reduction(+:badmode)
            for(long r=0;r<nr;r++){ if(fegetround()!=FE_DOWNWARD) badmode++; long cells=r/pw[L-1], gc=r%pw[L-1]; long cc=cells/cp[B-1], rest=cells%cp[B-1]; double acc=0;
                int g=gof[cc]; long cf=fidx[perm[g][cc]], restp=permc(g,rest,B-1);            /* h(s) = T[g . s] */
                for(int t=0;t<NB;t++){ double ta=0; for(int k=0;k<C;k++) ta=up_add(ta,(double)h[off[q]+((cf*C+perm[g][k])*cp[B-1]+restp)*pw[L]+gc*NB+t]); acc=up_add(acc,up_mul(up_mul(pbar[t],qbar),ta)); }
                M[q][r]=acc; } }
        double mx=-1e300,mn=1e300;
        for(int q=0;q<ncfg;q++){ int L=cfgL[q],f=cfgF[q]; int *U=cfgU[q];
            int tq[8],tl[8]; for(int j=0;j<B;j++){ int U2[8]; U2[0]=0; int k=1; for(int i=0;i<B;i++) if(i!=j) U2[k++]=U[i]+1; int ok=U2[B-1]<=DM; tq[j]=ok?findcfg(U2,U[j]+1):-1; tl[j]=ok?cfgL[tq[j]]:0; if(ok&&tq[j]<0){ fprintf(stderr,"config missing\n"); return 1; } }
            int must=(U[B-1]==DM);
            #pragma omp parallel for schedule(dynamic,16) reduction(max:mx) reduction(min:mn) reduction(+:badmode)
            for(long cs=0;cs<cp[B+1];cs++){ if(fegetround()!=FE_DOWNWARD) badmode++; int cell[8]; long t=cs; for(int i=B-1;i>=0;i--){ cell[i]=t%C; t/=C; } int cc=t;
                int g=gof[cc]; if(!last && g!=0) continue;                 /* value iteration only on the table; the final check on all states */
                long hb=off[q]+((long)fidx[perm[g][cc]]*cp[B]+permc(g,cs%cp[B],B))*pw[L];
                int dj[8]; for(int j=0;j<B;j++) dj[j]=abs(cc/G-cell[j]/G)*G+abs(cc%G-cell[j]%G);
                long restj[8]; for(int j=0;j<B;j++){ long r=cell[j]; for(int i=0;i<B;i++) if(i!=j) r=r*C+cell[i]; restj[j]=r; }
                for(long code=0;code<pw[L];code++){ double best=1e300;
                    for(int j=0;j<B;j++){ if(tq[j]<0) continue; if(must&&j!=B-1) continue; int lo=U[j]<f?U[j]:f, hi=U[j]<f?f:U[j]; int len=hi-lo; long sub=(code/pw[lo])%pw[len];
                        double v=up_add(E[len][dj[j]*pw[len]+sub], M[tq[j]][restj[j]*pw[tl[j]-1]+code%pw[tl[j]-1]]); if(v<best) best=v; }
                    long idx=hb+code; double res=up_add(best,-(double)h[idx]); if(res>mx) mx=res; if(res<mn) mn=res;
                    if(!last) h[idx]=(float)best; } } }
        if(last){ gstar=mx; certified=1; fprintf(stderr,"final sweep: residual in [%.9f, %.9f]\n",mn,mx); break; }
        /* h := h - min h  (>= 0) */
        float hm=h[0];
        #pragma omp parallel for reduction(min:hm)
        for(long i=0;i<NT_;i++) if(h[i]<hm) hm=h[i];
        #pragma omp parallel for
        for(long i=0;i<NT_;i++){ float v=h[i]-hm; h[i]=v>0?v:0.0f; }
        if(sw%10==9||sw==sweeps-1) fprintf(stderr,"sweep %d residual in [%.7f, %.7f]\n",sw,mn,mx);
    }
    { float hmin=h[0],hmax=h[0]; for(long i=0;i<NT_;i++){ if(h[i]<hmin) hmin=h[i]; if(h[i]>hmax) hmax=h[i]; }
      if(hmin<0){ printf("ERROR: h < 0\n"); anyfail=1; }
      printf("h in [%.6f, %.6f], states %ld\n",hmin,hmax,NS); }
    if(iv_fail||badmode) anyfail=1;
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
            int must=(Ul[B-1]==DM); double best=1e300; int bj=-1;
            for(int j=0;j<B;j++){ int U2[8]; U2[0]=0; int k=1; for(int i=0;i<B;i++) if(i!=j) U2[k++]=Ul[i]+1; if(U2[B-1]>DM) continue; if(must&&j!=B-1) continue; int tq=findcfg(U2,Ul[j]+1); int tl=cfgL[tq];
                int lo=Ul[j]<f?Ul[j]:f, hi=Ul[j]<f?f:Ul[j]; int len=hi-lo; long sub=(code/pw[lo])%pw[len];
                int cc=pc[cr],cu=pc[U[j]]; int dj=abs(cc/G-cu/G)*G+abs(cc%G-cu%G);
                long r=cu; for(int i=0;i<B;i++) if(i!=j) r=r*C+pc[U[i]];
                double v=E[len][dj*pw[len]+sub]+M[tq][r*pw[tl-1]+code%pw[tl-1]]; if(v<best){best=v;bj=j;} }
            long tr=U[bj]; double dx=px[tr]-px[cr],dy=py[tr]-py[cr],dz=pz[tr]-pz[cr]; tot+=sqrt(dx*dx+dy*dy+dz*dz); steps++; cr=tr;
            for(int i=bj;i>0;i--){ U[i]=U[i-1]; }
            REVEAL; U[0]=K; }
        printf("direct simulation of the policy on %ld points (float, not part of the proof): cost per point %.5f\n",steps,tot/steps); } }
    return anyfail;
}
