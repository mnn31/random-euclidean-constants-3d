/* Certified upper bound g* for the buffer rule in columns of HEXAGONAL cross-section, post-decision form, for a rule
   that is RESTRICTED to a list of classes of (lag pattern, bin word).  beta_TSP(3) <= g*.
   One rounding mode: FE_DOWNWARD everywhere (iv.h); upper ends by negation.

   usage: [ALLOW=listfile] hexlist AN AD G B DM UN UD NT ZT sweeps E_1 ... E_{NB-1}
     The arguments are those of hexcert.c / hexsym.c: a = AN/AD, the hexagon of area a^2 is cut into 3 G^2 rhombic
     cells (cell (k,i,j) has index k G^2 + i G + j), buffer B, largest lag DM, u = UN/UD the lattice step for
     heights, NT sub-intervals per cell side, ZT lattice cells above the last edge, bin edges E_b u.

   THE TABLE Fbar is computed by the text of hexcert.c / hexsym.c (functions lateral_pair, fill_entry, rec and the
   first part of main).  It is kept by multisets of bins only (Fms); a word is mapped to the rank of its multiset.

   STATES.  A pattern is (the lags of the B unvisited points before the decision, 0 among them; the lag f of the
   current point), only patterns with lag 1 unvisited or f = 1 (the others cannot occur).  A post-decision state p
   is a state without the data (cell, bin) of its newest point: pattern, the cell of the current point, the cells of
   the B - 1 older unvisited points, and the bins word gc with L - 1 digits (L = the largest lag of the pattern,
   digit i = bin of the gap between the lags i + 2 and i + 1 of the pattern).
   In the words of the list: the B "members" of p are the current point and the B - 1 older unvisited points, with
   lags one less (so lag 0 is a member), mask = sum of 2^lag over the members, cur = lag of the current point,
   Lmax = L - 1, and b[i] = digit i of gc = bin of the gap between the member lags i + 1 and i.

   CLASSES.  The member lags 0 = m_0 < m_1 < ... < m_{B-1} = Lmax cut the positions 0..Lmax-1 into the stretches
   [m_i, m_{i+1}).  Two words of a pattern are in one class if they have the same bins in every stretch up to
   order.  The sorted word of a class has every stretch in increasing order.

   THE ALLOWED SET (computed here from the list; the cells play no part).
     list:  lines "mask cur cw", cw = the sorted word of a class as the number sum_i b[i] NB^i.  Without ALLOW
            every class is in the list.
     A0  =  all (pattern, word) whose class is in the list.
     K   =  the largest subset of A0 such that every member has, for every bin of the next gap, at least one choice
            u allowed by the step rule (if an unvisited point has lag DM it must be chosen) whose next
            (pattern, word) is in K again.  Computed by removing members until nothing changes.
     A   =  the members of K that can be reached from the start (pattern: lags 0..B-1 unvisited and f = B; every
            word) by such choices, together with their whole classes.
     The program stops if a start state is not in K, if A is not inside K or not closed under the choices into K,
     or if a member of A has no allowed choice for some bin.
   THE CHECK.  e is ANY table >= 0 on the post-decision states of A.  For a state s = p.d with p in A,
            h(s) := min over the choices u allowed by the step rule whose post-decision state lies in A
                    of [ Fbar(s,u) + e(p(s,u)) ]          (rounded up),
            g*   := max over ALL p in A, all cells, of [ sum_d qbar pbar_b h(p.d) - e(p) ]   (rounded up).
     The final sweep runs over every word of A and every tuple of cells, not only over the stored places, and the
     number of post-decision states checked must be equal to (number of words of A) * C^B.
   STORAGE.  e(p) = T[pattern][cells][class]: one number for the class of the word of p, and for the cells by the
     pair rule of hexsym.c: g_p = the first of the 6 maps of the cell pattern (rotations by 0, 120, 240 degrees;
     then the reflection (k,i,j) -> (-k,j,i) followed by the same rotations) for which the pair (g c, g c1) is
     smallest (as the number g c * C + g c1), c the cell of the current point and c1 the cell of the newest of the
     older unvisited points; g_p is applied to all cells.  This is a choice of e, nothing else.
     Order of T: patterns in the order of the program (U as a bit mask increasing, then f increasing); inside a
     pattern the index is (pair index * C^(B-2) + the other cells, by increasing lag, in base C) * ncls + class
     number, where the smallest pairs are numbered by increasing c C + c1 and the classes of A of the pattern by
     increasing sorted word.  HLIST=file writes T as text: index, mask, cur | cells | sorted word | value.
   The float iteration (not part of the proof) is that of hexsym.c, on one word per class and the smallest pairs.
     DISK=file: the second table of the iteration is kept in this file, so that one table is in memory.
     HFILE=file: T is read from the file (raw single-precision numbers in the order above, exactly that many; the
       program stops if an entry is not a finite number >= 0).  With sweeps = 0 only the final sweep is run.
     HOUT=file: T is written before the final sweep.  CKPT=file: as in hexsym.c (with a header), written after every 5 sweeps (CKEVERY=n: every n).
   Guards: those of hexsym.c (table finite and >= 0 when the final sweep starts, residuals finite, rounding mode,
     SELFTEST_INF=1 must end with FAILED), and: every state of the final sweep has a choice; the count above.
   PATHCHECK=1: three addresses are computed a second time by slow general functions (pattern found by its mask,
     class found by sorting and searching, pair found by trying the 6 maps, bins between two points read from the
     word): the place of e for every choice, the place of e(p) of the state itself, and the entry of Fbar of every
     choice; a mismatch gives FAILED.  It does not test the sums over the new cell and bin or the rounding, and it
     uses the pattern list, the class list and the maps of the main program.
   FINALLOG=file: the final sweep runs in parts (one pattern and one cell of the current point each); after every
     part one line is added to the file: the number of states, the sum over the visits, the largest and smallest
     residual (exact, hexadecimal) and the guard counts of the part, and an identity of the run (a 64-bit mix of
     the parameters, the set A, every bit of the table e and of the table Fbar).  A later start with the same
     file takes the parts with the same identity from the file and computes only the missing ones; the guards at
     the end (all states counted, the sum over the visits, no flag) are applied to the whole.  So a final sweep
     that was cut off goes on where it stopped, provided the table e is the same (HFILE, or CKPT with 0 sweeps).
     FINALSTOP=n stops after n computed parts (for tests).
   Always on: a start-up test of the directed rounding with volatile operands (it fails if the program was built
     without -frounding-math), repeated in every thread before the final sweep; every cell tuple of a sweep is
     encoded back to its number; the sum over the visits of the final sweep of (tuple number + 1) * (word + 1) must
     have the value computed beforehand from A (so a word or a tuple visited twice in place of another is seen).
   Conventions that are easy to misread: the list counts the lags after the decision (one less than the lags of a
     pattern, which are counted when the next point has come); the largest lag L of a pattern includes the lag f
     of the current point, which can be DM + 1, so Fbar is needed for up to DM + 1 gaps; HLIST prints the cells in
     the order current, newest of the others, then the others by increasing lag; in a line "F len c c' code value"
     of TABLEONLY the code is the word of the len bins in base NB (the value depends on the multiset only).
   COUNTONLY=1: print the sizes and stop.  TABLEONLY=1 [TABLELEN=n]: print the table entries with at most n gaps
     (default 2) and the numbers pbar_b, and stop.  NOSYM=1: the identity is the only map.  TOL=x: the iteration
     stops when the range of the residuals is below x (default 2e-7).  EVAL=n: direct simulation of the policy. */
#include <stdio.h>
#include <unistd.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <fenv.h>
#include <omp.h>
#include "ivexp.h"
#pragma omp threadprivate(iv_fail)
/* test of the directed rounding as the compiler built it (volatile operands, so nothing is folded at compile time):
   the mode is downward, and an upper end computed by negation lies strictly above the lower end */
static int round_selftest(void){ volatile double v1=1.0, v2=1e-300, v3=3.0, v4=1.0+0x1p-52; double a=v1,b=v2,c=v3,x=v4;
    return fegetround()==FE_DOWNWARD && (a+b)==1.0 && up_add(a,b)>1.0 && up_add(a,b)==1.0+0x1p-52 && up_div(a,c)>a/c && up_mul(x,x)>x*x && up_add(-a,-b)==-1.0 && (-a-b)<-1.0; }
static int anyfail=0;
static int G,B,DM,NB,C,NT,ZT; static long Ed[16];
static I Ia,Ilam,Iu; static double pbar[16],pflo[16],edgef[16],af,lamf;
static long pw[16],cp[8]; static int *RKW[16];
#define MAXCFG 4096
static int ncfg,cfgU[MAXCFG][8],cfgF[MAXCFG],cfgL[MAXCFG]; static long off[MAXCFG];
static int TQ[MAXCFG][8],TL[MAXCFG][8],LO[MAXCFG][8],LN[MAXCFG][8];
static int cmask[MAXCFG],ccur[MAXCFG],mem[MAXCFG][8];             /* the pattern in the form of the list */
static unsigned char *inK[MAXCFG],*inA[MAXCFG]; static int *cls[MAXCFG]; static long *clsw[MAXCFG]; static int ncls[MAXCFG]; static long nwA[MAXCFG];
/* the 6 symmetries of the pattern of 3 G^2 rhombic cells: g = m + 3 eps; first the reflection (if eps), then m rotations */
static int NSYMU=6, NPR, perm[6][64]; static int pgof[64*64], pidx[64*64], REPC[64*64][2];   /* per ordered pair of cells: the map, and the place of a smallest pair */
static void sym_setup(void){
    int GG=G*G;
    for(int g=0;g<6;g++) for(int c=0;c<C;c++){ int k=c/GG,i=(c%GG)/G,j=c%G; if(g>=3){ k=(3-k)%3; int t=i;i=j;j=t; } k=(k+g%3)%3; perm[g][c]=k*GG+i*G+j; }
    NPR=0; for(int a=0;a<C;a++) for(int b=0;b<C;b++){ int best=a*C+b, bg=0; for(int g=1;g<NSYMU;g++){ int v=perm[g][a]*C+perm[g][b]; if(v<best){ best=v; bg=g; } }
        pgof[a*C+b]=bg; pidx[a*C+b]=-1; if(bg==0){ REPC[NPR][0]=a; REPC[NPR][1]=b; pidx[a*C+b]=NPR++; } }
}
/* index of the cells of a post-decision state: current cell c, the other cells o[0..B-2] by increasing lag (o[0] the newest) */
static inline long cellidx(int c,const int *o){ int g=pgof[c*C+o[0]]; long r=pidx[perm[g][c]*C+perm[g][o[0]]];
    for(int i=1;i<B-1;i++) r=r*C+perm[g][o[i]];
    return r; }
/* the sorted word of the class of the word gc of pattern q */
static long canon(int q,long gc){ int d[16]; int Lp=cfgL[q]-1; long c=gc; for(int i=0;i<Lp;i++){ d[i]=(int)(c%NB); c/=NB; }
    for(int s=0;s<B-1;s++){ int a=mem[q][s], b=mem[q][s+1]; for(int i=a+1;i<b;i++){ int v=d[i],j=i-1; while(j>=a&&d[j]>v){ d[j+1]=d[j]; j--; } d[j+1]=v; } }
    long r=0; for(int i=Lp-1;i>=0;i--) r=r*NB+d[i];
    return r; }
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
/* PATHCHECK: the table address of the post-decision state after the choice of the point j, from the definitions.
   State: pattern q, cells cell[0..B-1] of the unvisited points by increasing lag, word code (cfgL[q] digits). */
static long slow_addr(int q,int j,const int *cell,long code){
    const int *U=cfgU[q]; int mask=0; for(int i=0;i<B;i++) mask|=1<<U[i]; int cur=U[j];
    int t=-1; for(int x=0;x<ncfg;x++) if(cmask[x]==mask&&ccur[x]==cur){ if(t>=0) return -1; t=x; } if(t<0) return -1;
    int Lp=U[B-1]; if(cfgL[t]-1!=Lp) return -2;
    int d[16]; { long c=code; for(int i=0;i<Lp;i++){ d[i]=(int)(c%NB); c/=NB; } }
    for(int s=0;s<B-1;s++){ for(int a=U[s];a<U[s+1];a++) for(int b=a+1;b<U[s+1];b++) if(d[b]<d[a]){ int x=d[a]; d[a]=d[b]; d[b]=x; } }   /* sort every stretch */
    long cw=0; for(int i=Lp-1;i>=0;i--) cw=cw*NB+d[i];
    int id=-1; for(int x=0;x<ncls[t];x++) if(clsw[t][x]==cw){ id=x; break; } if(id<0) return -3;
    int c=cell[j], o[8], no=0; for(int i=0;i<B;i++) if(i!=j) o[no++]=cell[i];
    int bg=0, best=c*C+o[0]; for(int g=1;g<NSYMU;g++){ int v=perm[g][c]*C+perm[g][o[0]]; if(v<best){ best=v; bg=g; } }
    long r=-1; for(int x=0;x<NPR;x++) if(REPC[x][0]*C+REPC[x][1]==best){ r=x; break; } if(r<0) return -4;
    for(int i=1;i<B-1;i++) r=r*C+perm[bg][o[i]];
    return off[t]+r*ncls[t]+id; }
/* PATHCHECK: the table address of the post-decision state itself: pattern q, current cell cc, older cells cell[1..B-1], word gc */
static long slow_own(int q,int cc,const int *cell,long gc){
    const int *U=cfgU[q]; int f=cfgF[q]; int mask=1<<(f-1); for(int i=1;i<B;i++) mask|=1<<(U[i]-1);
    int t=-1; for(int x=0;x<ncfg;x++) if(cmask[x]==mask&&ccur[x]==f-1){ if(t>=0) return -1; t=x; } if(t!=q) return -1;
    int ml[8],n=0; for(int l=0;l<=DM;l++) if(mask>>l&1) ml[n++]=l; if(n!=B) return -2; int Lp=ml[B-1];
    int d[16]; { long c=gc; for(int i=0;i<Lp;i++){ d[i]=(int)(c%NB); c/=NB; } if(c) return -2; }
    for(int s=0;s<B-1;s++){ for(int a=ml[s];a<ml[s+1];a++) for(int b=a+1;b<ml[s+1];b++) if(d[b]<d[a]){ int x=d[a]; d[a]=d[b]; d[b]=x; } }
    long cw=0; for(int i=Lp-1;i>=0;i--) cw=cw*NB+d[i];
    int id=-1; for(int x=0;x<ncls[q];x++) if(clsw[q][x]==cw){ id=x; break; } if(id<0) return -3;
    const int *o=cell+1; int bg=0, best=cc*C+o[0]; for(int g=1;g<NSYMU;g++){ int v=perm[g][cc]*C+perm[g][o[0]]; if(v<best){ best=v; bg=g; } }
    long r=-1; for(int x=0;x<NPR;x++) if(REPC[x][0]*C+REPC[x][1]==best){ r=x; break; } if(r<0) return -4;
    for(int i=1;i<B-1;i++) r=r*C+perm[bg][o[i]];
    return off[q]+r*ncls[q]+id; }
/* PATHCHECK: the table entry Fbar of the step from the current point (cell cc, lag f) to the unvisited point j, from the definitions */
static const double *slow_F(int q,int j,int cc,const int *cell,long code){
    int lu=cfgU[q][j], lf=cfgF[q], a=lu<lf?lu:lf, b=lu<lf?lf:lu, len=b-a; if(len<1||len>DM+1) return NULL;
    int d[16],n=0; { long c=code; for(int i=0;i<b;i++){ int x=(int)(c%NB); c/=NB; if(i>=a) d[n++]=x; } }       /* the bins of the gaps between the lags a and b */
    for(int i=0;i<n;i++) for(int k=i+1;k<n;k++) if(d[k]<d[i]){ int x=d[i]; d[i]=d[k]; d[k]=x; }
    return Fms[len]+(long)(cc*C+cell[j])*nms[len]+msrank(len,d); }
/* a 64-bit mix of a block of memory (for the identity of a final sweep that runs in parts) */
static unsigned long mix64(unsigned long h,const void *p,size_t n){ const unsigned char *c=p; size_t i=0;
    for(;i+8<=n;i+=8){ unsigned long w; memcpy(&w,c+i,8); h=(h^w)*1099511628211UL; h^=h>>29; }
    for(;i<n;i++){ h=(h^c[i])*1099511628211UL; } return h; }
/* the words of one pattern that a sweep runs over, and for every word, new bin t and allowed choice m:
   RK = the rank of the multiset of bins between the two points, TG = the class of the next word (-1: not in A) */
typedef struct { int nw, nj, jj[8]; long *gcl; int *RK[8], *TG[8], *SELF; } Tab;
/* A[w*NB+t] := sum over the cells k of the new point of h(p.d), d = (k, t), for the post-decision state p of pattern q
   with current cell cc, older cells cell[1..B-1] and the w-th word of the list */
static void kernel(int q,const Tab *tb,int cc,int *cell,const float *e,double *A,int pathcheck,long *badpath,long *npath,long *noopt){
    long n=(long)tb->nw*NB; for(long i=0;i<n;i++) A[i]=0;
    for(int k=0;k<C;k++){ cell[0]=k;                                                     /* the new point has cell k */
        const double *Fj[8]; const float *ej[8];
        for(int m=0;m<tb->nj;m++){ int j=tb->jj[m]; int cu=cell[j]; int oth[8],no=0; for(int i=0;i<B;i++) if(i!=j) oth[no++]=cell[i];
            int t=TQ[q][j]; Fj[m]=Fms[LN[q][j]]+(long)(cc*C+cu)*nms[LN[q][j]]; ej[m]=e+off[t]+cellidx(cu,oth)*ncls[t]; }
        for(long i=0;i<n;i++){ double best=1e300;
            for(int m=0;m<tb->nj;m++){ int tg=tb->TG[m][i]; if(tg<0) continue; double v=up_add(Fj[m][tb->RK[m][i]],(double)ej[m][tg]); if(v<best) best=v; }   /* h(p.d) */
            if(!(best<1e300)) (*noopt)++;
            A[i]=up_add(A[i],best); }
        if(pathcheck) for(long i=0;i<n;i++){ long code=tb->gcl[i/NB]*NB+i%NB;
            for(int m=0;m<tb->nj;m++){ int tg=tb->TG[m][i]; long sa=slow_addr(q,tb->jj[m],cell,code); (*npath)+=2;
                if(tg<0){ if(sa!=-3) (*badpath)++; } else if(sa!=(ej[m]+tg)-e) (*badpath)++;
                if(slow_F(q,tb->jj[m],cc,cell,code)!=Fj[m]+tb->RK[m][i]) (*badpath)++; } } }
}
int main(int argc,char**argv){
    if(argc<12){ fprintf(stderr,"usage: [ALLOW=listfile] hexlist AN AD G B DM UN UD NT ZT sweeps E_1 ...\n"); return 1; }
    for(int i=1;i<argc;i++){ char *end; long v=strtol(argv[i],&end,10); if(end==argv[i]||*end||v<0||v>2000000000L){ fprintf(stderr,"argument %d is not a whole number in range: %s\n",i,argv[i]); return 1; } }
    int AN=atoi(argv[1]),AD=atoi(argv[2]); G=atoi(argv[3]); B=atoi(argv[4]); DM=atoi(argv[5]); int UN=atoi(argv[6]),UD=atoi(argv[7]);
    NT=atoi(argv[8]); ZT=atoi(argv[9]); int sweeps=atoi(argv[10]); NB=argc-11+1; Ed[0]=0; for(int b=1;b<NB;b++) Ed[b]=atol(argv[10+b]);
    if(G<1||G>4||B<2||B>6||DM<B||DM>14||NB<1||NB>16||AN<1||AD<1||UN<1||UD<1||NT<1||ZT<1||sweeps<0){ fprintf(stderr,"argument out of range\n"); return 1; }
    { double t=1; for(int k=0;k<=DM;k++) t*=NB; if(t>=2147483648.0){ fprintf(stderr,"too many bin words\n"); return 1; } }
    for(int b=1;b<NB;b++) if(Ed[b]<=Ed[b-1]){ fprintf(stderr,"bin edges must increase\n"); return 1; }
    iv_init();
    { int rbad=0;
      #pragma omp parallel reduction(+:rbad)
      { iv_init(); if(!round_selftest()) rbad++; }
      if(rbad||!round_selftest()){ fprintf(stderr,"rounding self-test failed (build with -frounding-math -ffp-contract=off -fno-fast-math)\n"); return 1; } }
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
    /* ---- table Fbar over multisets ---- */
    for(int len=1;len<=DM+1;len++){ long cnt=1; for(int j=1;j<=len;j++) cnt=cnt*(NB-1+j)/j; nms[len]=cnt; Fms[len]=calloc((size_t)C*C*cnt,sizeof(double)); }
    { int word[16]; double t0=omp_get_wtime(); rec(0,word,NULL,0); fprintf(stderr,"table done in %.0f s\n",omp_get_wtime()-t0); }
    /* rank of the multiset of every word (the table Fms is kept by multisets; no table by words) */
    for(int len=1;len<=DM+1;len++){ RKW[len]=malloc(sizeof(int)*pw[len]); if(!RKW[len]){ fprintf(stderr,"no memory\n"); return 1; }
        for(long code=0;code<pw[len];code++){ int d[16]; long c=code; for(int k=0;k<len;k++){ d[k]=c%NB; c/=NB; }
            for(int i=1;i<len;i++){ int v=d[i],j=i-1; while(j>=0&&d[j]>v){ d[j+1]=d[j]; j--; } d[j+1]=v; }
            RKW[len][code]=(int)msrank(len,d); } }
    #define FB(len,pr,code) (Fms[len][(long)(pr)*nms[len]+RKW[len][code]])
    printf("parameters: hexagon of area a^2, a = %d/%d, 3 x %d x %d rhombic cells, B = %d, DM = %d, u = %d/%d, edges (in u):",AN,AD,G,G,B,DM,UN,UD); for(int b=1;b<NB;b++) printf(" %ld",Ed[b]); printf(", NT = %d, ZT = %d\n",NT,ZT);
    printf("sample table entries Fbar(c,c'; bins): (0,0;0) %.9f  (0,0;%d) %.9f  (0,1;0) %.9f  (0,%d;0) %.9f  (%d,%d;0) %.9f\n",FB(1,0,0),NB-1,FB(1,0,NB-1),FB(1,0*C+1,0),C-1,FB(1,0*C+C-1,0),G*G-1,2*G*G-1,FB(1,(G*G-1)*C+2*G*G-1,0));
    if(getenv("TABLEONLY")){ /* print the entries of length <= TABLELEN (default 2) for outside checks */
        int tl=getenv("TABLELEN")?atoi(getenv("TABLELEN")):2;
        for(int len=1;len<=tl&&len<=DM+1;len++) for(int pr=0;pr<C*C;pr++) for(long code=0;code<pw[len];code++) printf("F %d %d %d %ld %.12f\n",len,pr/C,pr%C,code,FB(len,pr,code));
        for(int b=0;b<NB;b++) printf("P %d %.17g\n",b,pbar[b]);
        return 0; }
    /* ---- patterns ---- */
    if(C>64){ fprintf(stderr,"G too large\n"); return 1; }
    if(anyfail||iv_fail){ fprintf(stderr,"table failed\n"); return 1; }
    if(getenv("NOSYM")) NSYMU=1;
    sym_setup(); for(int c=0;c<C;c++) if(perm[0][c]!=c){ fprintf(stderr,"symmetry table\n"); return 1; }
    for(int pr=0;pr<C*C;pr++){ int g=pgof[pr]; int im=pidx[perm[g][pr/C]*C+perm[g][pr%C]]; if(im<0||im>=NPR||REPC[im][0]!=perm[g][pr/C]||REPC[im][1]!=perm[g][pr%C]){ fprintf(stderr,"pair table\n"); return 1; } }
    ncfg=0;
    for(int mask=0;mask<(1<<DM);mask++){ if(__builtin_popcount(mask)!=B-1) continue; int U[8]; U[0]=0; int k=1; for(int l=1;l<=DM;l++) if(mask>>(l-1)&1) U[k++]=l;
        for(int f=1;f<=DM+1;f++){ if(f<=DM&&(mask>>(f-1)&1)) continue; if(!((mask&1)||f==1)) continue;      /* lag 1 is unvisited or current */
            if(ncfg>=MAXCFG){ fprintf(stderr,"too many patterns\n"); return 1; }
            int q=ncfg++; memcpy(cfgU[q],U,sizeof(U)); cfgF[q]=f; cfgL[q]=f>U[B-1]?f:U[B-1];
            /* the same pattern in the form of the list: set of the lags of the B members after the decision, lag of the current point */
            int m2=1<<(f-1); for(int i=1;i<B;i++) m2|=1<<(U[i]-1); cmask[q]=m2; ccur[q]=f-1; int n=0; for(int l=0;l<=DM;l++) if(m2>>l&1) mem[q][n++]=l;
            if(n!=B||mem[q][0]!=0||mem[q][B-1]!=cfgL[q]-1){ fprintf(stderr,"pattern error\n"); return 1; } } }
    int q0; { int U0[8]; for(int i=0;i<B;i++) U0[i]=i; q0=findcfg(U0,B); if(q0<0){ fprintf(stderr,"start pattern missing\n"); return 1; } }
    for(int q=0;q<ncfg;q++){ int *U=cfgU[q], f=cfgF[q], any=0;
        for(int j=0;j<B;j++){ int U2[8]; U2[0]=0; int k=1; for(int i=0;i<B;i++) if(i!=j) U2[k++]=U[i]+1; int ok=U2[B-1]<=DM;
            TQ[q][j]=ok?findcfg(U2,U[j]+1):-1; if(ok&&TQ[q][j]<0){ fprintf(stderr,"pattern missing\n"); return 1; }
            TL[q][j]=ok?cfgL[TQ[q][j]]:0; LO[q][j]=U[j]<f?U[j]:f; LN[q][j]=(U[j]<f?f:U[j])-LO[q][j]; any|=ok;
            if(ok && (TL[q][j]-1>cfgL[q] || LO[q][j]+LN[q][j]>cfgL[q] || LN[q][j]<1)){ fprintf(stderr,"window error\n"); return 1; } }
        if(!any){ fprintf(stderr,"pattern without a step\n"); return 1; } }
    /* ---- the list, the sets K and A (cells play no part) ---- */
    long nlist=0, nA0=0, nK=0, nAw=0, nclsT=0;
    { const char *alw=getenv("ALLOW"); unsigned char *inl[MAXCFG];
      for(int q=0;q<ncfg;q++){ long n=pw[cfgL[q]-1]; inK[q]=calloc(n,1); inA[q]=calloc(n,1); cls[q]=malloc(sizeof(int)*n); inl[q]=calloc(n,1); if(!inK[q]||!inA[q]||!cls[q]||!inl[q]){ fprintf(stderr,"no memory\n"); return 1; } }
      if(alw){ FILE *fp=fopen(alw,"r"); if(!fp){ fprintf(stderr,"ALLOW: file cannot be opened\n"); return 1; } int m,c; long w; int r;
          while((r=fscanf(fp,"%d %d %ld",&m,&c,&w))==3){ int q=-1; for(int x=0;x<ncfg;x++) if(cmask[x]==m&&ccur[x]==c) q=x;
              if(q<0){ fprintf(stderr,"ALLOW: line %ld: no such pattern (%d %d)\n",nlist+1,m,c); return 1; }
              if(w<0||w>=pw[cfgL[q]-1]||canon(q,w)!=w){ fprintf(stderr,"ALLOW: line %ld: the word is not a sorted word of this pattern\n",nlist+1); return 1; }
              if(inl[q][w]){ fprintf(stderr,"ALLOW: line %ld: class listed twice\n",nlist+1); return 1; }
              inl[q][w]=1; nlist++; }
          if(r!=EOF||!feof(fp)){ fprintf(stderr,"ALLOW: bad line after %ld classes\n",nlist); return 1; } fclose(fp);
          for(int q=0;q<ncfg;q++) for(long gc=0;gc<pw[cfgL[q]-1];gc++) inK[q][gc]=inl[q][canon(q,gc)]; }
      else for(int q=0;q<ncfg;q++) memset(inK[q],1,pw[cfgL[q]-1]);
      for(int q=0;q<ncfg;q++){ for(long gc=0;gc<pw[cfgL[q]-1];gc++) nA0+=inK[q][gc]; free(inl[q]); }
      /* K: remove members that have, for some bin of the next gap, no choice into the set; until nothing changes */
      long removed; do{ removed=0;
          for(int q=0;q<ncfg;q++) for(long gc=0;gc<pw[cfgL[q]-1];gc++){ if(!inK[q][gc]) continue; int good=1;
              for(int t=0;t<NB&&good;t++){ long code=gc*NB+t; int ok=0; for(int j=0;j<B;j++) if(TQ[q][j]>=0 && inK[TQ[q][j]][code%pw[TL[q][j]-1]]){ ok=1; break; } if(!ok) good=0; }
              if(!good){ inK[q][gc]=0; removed++; } } }while(removed);
      for(int q=0;q<ncfg;q++) for(long gc=0;gc<pw[cfgL[q]-1];gc++) nK+=inK[q][gc];
      for(long gc=0;gc<pw[cfgL[q0]-1];gc++) if(!inK[q0][gc]){ fprintf(stderr,"a start state is not in K (word %ld of the start pattern)\n",gc); return 1; }
      /* A: reachable from the start inside K, by classes (first on the sorted words, then spread to the whole class) */
      long qcap=1024, qn=0, qh=0; int *QQ=malloc(sizeof(int)*qcap); long *QG=malloc(sizeof(long)*qcap);
      #define PUSH(q_,g_) { long cw_=canon(q_,g_); if(!inA[q_][cw_]){ inA[q_][cw_]=1; if(qn>=qcap){ qcap*=2; QQ=realloc(QQ,sizeof(int)*qcap); QG=realloc(QG,sizeof(long)*qcap); if(!QQ||!QG){ fprintf(stderr,"no memory\n"); return 1; } } QQ[qn]=q_; QG[qn]=cw_; qn++; } }
      for(long gc=0;gc<pw[cfgL[q0]-1];gc++) PUSH(q0,gc)
      while(qh<qn){ int q=QQ[qh]; long gc=QG[qh]; qh++;
          for(int t=0;t<NB;t++){ long code=gc*NB+t; for(int j=0;j<B;j++){ if(TQ[q][j]<0) continue; int q2=TQ[q][j]; long g2=code%pw[TL[q][j]-1]; if(inK[q2][g2]) PUSH(q2,g2) } } }
      free(QQ); free(QG);
      for(int q=0;q<ncfg;q++){ long n=pw[cfgL[q]-1]; unsigned char *tmp=malloc(n); for(long gc=0;gc<n;gc++) tmp[gc]=inA[q][canon(q,gc)]; memcpy(inA[q],tmp,n); free(tmp); }
      /* tests: A lies in K; every choice from A into K lands in A; every member of A has a choice for every bin */
      for(int q=0;q<ncfg;q++) for(long gc=0;gc<pw[cfgL[q]-1];gc++){ if(!inA[q][gc]) continue;
          if(!inK[q][gc]){ fprintf(stderr,"K is not a union of classes (pattern %d %d, word %ld)\n",cmask[q],ccur[q],gc); return 1; }
          for(int t=0;t<NB;t++){ long code=gc*NB+t; int any=0;
              for(int j=0;j<B;j++){ if(TQ[q][j]<0) continue; int q2=TQ[q][j]; long g2=code%pw[TL[q][j]-1]; if(!inK[q2][g2]) continue;
                  if(!inA[q2][g2]){ fprintf(stderr,"A is not closed (pattern %d %d, word %ld, bin %d)\n",cmask[q],ccur[q],gc,t); return 1; } any=1; }
              if(!any){ fprintf(stderr,"a member of A has no allowed choice (pattern %d %d, word %ld, bin %d)\n",cmask[q],ccur[q],gc,t); return 1; } } }
      for(long gc=0;gc<pw[cfgL[q0]-1];gc++) if(!inA[q0][gc]){ fprintf(stderr,"a start state is not in A\n"); return 1; }
      /* classes of A: numbered by increasing sorted word inside a pattern */
      for(int q=0;q<ncfg;q++){ long n=pw[cfgL[q]-1]; ncls[q]=0; nwA[q]=0; for(long gc=0;gc<n;gc++) if(inA[q][gc]){ nwA[q]++; if(canon(q,gc)==gc) ncls[q]++; }
          clsw[q]=malloc(sizeof(long)*(ncls[q]+1)); int id=0; for(long gc=0;gc<n;gc++){ cls[q][gc]=-1; if(inA[q][gc]&&canon(q,gc)==gc){ clsw[q][id]=gc; cls[q][gc]=id++; } }
          for(long gc=0;gc<n;gc++) if(inA[q][gc]) cls[q][gc]=cls[q][canon(q,gc)];
          for(long gc=0;gc<n;gc++) if(inA[q][gc]&&(cls[q][gc]<0||cls[q][gc]>=ncls[q])){ fprintf(stderr,"class table\n"); return 1; }
          nAw+=nwA[q]; nclsT+=ncls[q]; } }
    long NPA=0, NT_=0; int nonempty=0; unsigned long hsh=1469598103934665603UL;
    for(int q=0;q<ncfg;q++){ off[q]=NT_; NPA+=nwA[q]*cp[B]; NT_+=(long)ncls[q]*NPR*cp[B-2]; if(ncls[q]) nonempty++;
        for(int i=0;i<ncls[q];i++){ hsh=(hsh^(unsigned long)(q+1))*1099511628211UL; hsh=(hsh^(unsigned long)clsw[q][i])*1099511628211UL; } }
    printf("list: %s, %ld classes; words in A0: %ld, in K: %ld, in A: %ld; classes of A: %ld; patterns %d (%d not empty)\n",getenv("ALLOW")?getenv("ALLOW"):"none (all classes)",nlist,nA0,nK,nAw,nclsT,ncfg,nonempty);
    printf("allowed post-decision states: %ld; places of the table e: %ld (%.2f GB; %d maps, %d smallest pairs of %d)\n",NPA,NT_,NT_*4e-9,NSYMU,NPR,C*C);
    printf("hash of the classes of A (pattern and sorted word of every class): %016lx; sweeps asked: %d\n",hsh,sweeps);
    fflush(stdout);
    if(getenv("COUNTONLY")) return 0;
    /* ---- the table e ---- */
    const char *ck=getenv("CKPT"), *hfile=getenv("HFILE"), *hout=getenv("HOUT"), *disk=getenv("DISK"); int pathcheck=getenv("PATHCHECK")!=NULL;
    double tol=getenv("TOL")?atof(getenv("TOL")):2e-7;
    const char *finallog=getenv("FINALLOG"); FILE *flog=NULL; char *fdone=NULL; unsigned long runid=0; long fcomputed=0, finalstop=getenv("FINALSTOP")?atol(getenv("FINALSTOP")):-1;
    int ckev=getenv("CKEVERY")?atoi(getenv("CKEVERY")):5; if(ckev<1) ckev=1;                 /* a checkpoint after every ckev sweeps */
    { const char *o[5]={hfile,ck,hout,getenv("ALLOW"),getenv("HLIST")}; for(int i=0;i<5;i++) if(disk&&o[i]&&strcmp(disk,o[i])==0){ fprintf(stderr,"DISK names a file that another option uses\n"); return 1; } }
    /* expected sum over the visits of the final sweep of (number of the cell tuple + 1) * (word + 1), modulo 2^64 */
    unsigned long visexp=0, vis=0; { unsigned long n=(unsigned long)cp[B], sc=(n%2==0)?(n/2)*(n+1):n*((n+1)/2);
        for(int q=0;q<ncfg;q++){ unsigned long sw_=0; for(long gc=0;gc<pw[cfgL[q]-1];gc++) if(inA[q][gc]) sw_+=(unsigned long)(gc+1); visexp+=sw_*sc; } }
    long baddec=0;
    long CH=getenv("CHUNK")?atol(getenv("CHUNK")):(1L<<26); if(CH<1) CH=1;
    long rowsT=(long)NPR*cp[B-2], bufn=1; for(int q=0;q<ncfg;q++){ if(!ncls[q]) continue; long rpc=CH/ncls[q]; if(rpc<1) rpc=1; if(rpc>rowsT) rpc=rowsT; if(rpc*ncls[q]>bufn) bufn=rpc*ncls[q]; }
    float *e=calloc(NT_>0?NT_:1,sizeof(float)), *e2=NULL, *buf=NULL; FILE *dfp=NULL; if(!e){ fprintf(stderr,"no memory\n"); return 1; }
    if(sweeps>0){ buf=malloc(sizeof(float)*bufn); if(!buf){ fprintf(stderr,"no memory\n"); return 1; }
        if(disk){ dfp=fopen(disk,"w+b"); if(!dfp){ fprintf(stderr,"DISK: file cannot be opened\n"); return 1; } }
        else { e2=malloc(sizeof(float)*(NT_>0?NT_:1)); if(!e2){ fprintf(stderr,"no memory for the second table; use DISK=file\n"); return 1; } } }
    long hdr[32]; memset(hdr,0,sizeof(hdr)); hdr[0]=0x6865786c69737431L+NSYMU; hdr[1]=AN; hdr[2]=AD; hdr[3]=G; hdr[4]=B; hdr[5]=DM; hdr[6]=UN; hdr[7]=UD; hdr[8]=NT; hdr[9]=ZT;
    hdr[10]=NB; for(int b=1;b<NB;b++) hdr[10+b]=Ed[b]; hdr[27]=NT_; hdr[28]=(long)hsh;
    if(hfile){ FILE *fp=fopen(hfile,"rb"); if(!fp){ fprintf(stderr,"HFILE cannot be opened\n"); return 1; } fseek(fp,0,SEEK_END); long sz=ftell(fp); rewind(fp);
        if(sz!=(long)(NT_*sizeof(float)) || fread(e,sizeof(float),NT_,fp)!=(size_t)NT_){ fprintf(stderr,"HFILE has the wrong size (needs %ld numbers of 4 bytes)\n",NT_); return 1; } fclose(fp);
        long badin=0; for(long i=0;i<NT_;i++) if(!(e[i]>=0) || e[i]>3e38f) badin++;
        printf("table read from HFILE (entries that are not finite numbers >= 0: %ld)\n",badin);
        if(badin){ fprintf(stderr,"HFILE: %ld entries are not finite numbers >= 0; no bound\n",badin); return 1; } }
    else if(ck){ FILE *fp=fopen(ck,"rb"); if(fp){ long h2[32]; fseek(fp,0,SEEK_END); long sz=ftell(fp); rewind(fp);
            if(sz==(long)(sizeof(hdr)+NT_*sizeof(float)) && fread(h2,sizeof(long),32,fp)==32 && memcmp(h2,hdr,sizeof(hdr))==0 && fread(e,sizeof(float),NT_,fp)==(size_t)NT_){
                long cleaned=0; for(long i=0;i<NT_;i++) if(!(e[i]>=0) || e[i]>3e38f){ e[i]=0; cleaned++; }
                fprintf(stderr,"table read from checkpoint %s (entries set to 0: %ld)\n",ck,cleaned); printf("table read from a checkpoint (entries set to 0: %ld)\n",cleaned); }
            else { memset(e,0,NT_*sizeof(float)); fprintf(stderr,"checkpoint not used (size or header differs)\n"); }
            fclose(fp); } }
    double qbar=up_div(1.0,(double)C);
    double gstar=0; int certified=0, badmode=0; long nonfin=0, badtab=0, nchecked=0, badpath=0, noopt=0, npath=0; double t00=omp_get_wtime();
    for(int sw=0;sw<=sweeps;sw++){ int last=(sw==sweeps);
        double mx=-1e300,mn=1e300; float hm=3e38f;
        if(last){ if(hout){ FILE *fp=fopen(hout,"wb"); if(!fp||fwrite(e,sizeof(float),NT_,fp)!=(size_t)NT_){ fprintf(stderr,"HOUT: write failed\n"); return 1; } fclose(fp); }
            if(getenv("HLIST")){ FILE *fp=fopen(getenv("HLIST"),"w"); if(!fp){ fprintf(stderr,"HLIST: cannot open\n"); return 1; }
                for(int q=0;q<ncfg;q++) for(long r=0;r<rowsT;r++) for(int id=0;id<ncls[q];id++){ long ix=off[q]+r*ncls[q]+id; int pr=(int)(r/cp[B-2]); long t=r%cp[B-2]; int o[8]; for(int i=B-2;i>=1;i--){ o[i]=(int)(t%C); t/=C; }
                    fprintf(fp,"%ld %d %d | %d %d",ix,cmask[q],ccur[q],REPC[pr][0],REPC[pr][1]); for(int i=1;i<B-1;i++) fprintf(fp," %d",o[i]); fprintf(fp," | %ld | %.9g\n",clsw[q][id],(double)e[ix]); }
                fclose(fp); }
            if(getenv("SELFTEST_INF")){ e[0]=INFINITY; e[NT_-1]=INFINITY; e[NT_/2]=INFINITY; fprintf(stderr,"SELFTEST_INF: +infinity put into the table\n"); }
            #pragma omp parallel for reduction(+:badtab)
            for(long i=0;i<NT_;i++) if(!(e[i]>=0 && e[i]<=3e38f)) badtab++;                 /* table finite and >= 0 */
            #pragma omp parallel reduction(+:badmode)
            { if(!round_selftest()) badmode++; }
            if(finallog){
                /* identity of this final sweep: parameters, allowed set, the table e and the table Fbar, bit by bit */
                runid=mix64(1469598103934665603UL,hdr,sizeof(hdr)); runid=mix64(runid,e,sizeof(float)*(size_t)NT_);
                for(int len=1;len<=DM+1;len++) runid=mix64(runid,Fms[len],sizeof(double)*(size_t)C*C*nms[len]);
                runid=mix64(runid,pbar,sizeof(double)*NB); runid=mix64(runid,&qbar,sizeof(double)); { long pc=pathcheck; runid=mix64(runid,&pc,sizeof(long)); }
                fdone=calloc((size_t)ncfg*C,1); long nread=0,nother=0;
                FILE *fr=fopen(finallog,"r");
                if(fr){ char line[512]; while(fgets(line,sizeof(line),fr)){ int q,c0,pbm; long pnc,pnf,pbp,pno,pnp,pbd; unsigned long pvis,id; double pmx,pmn; char tail;
                        int n=sscanf(line,"part %d %d %ld %lu %la %la %d %ld %ld %ld %ld %ld %lx %c",&q,&c0,&pnc,&pvis,&pmx,&pmn,&pbm,&pnf,&pbp,&pno,&pnp,&pbd,&id,&tail);
                        if(n!=13||id!=runid){ nother++; continue; }
                        if(q<0||q>=ncfg||c0<0||c0>=C||!ncls[q]||fdone[q*C+c0]||pnc!=nwA[q]*cp[B-1]){ fprintf(stderr,"FINALLOG: a line of this run is not possible\n"); return 1; }
                        fdone[q*C+c0]=1; nread++; if(pmx>mx) mx=pmx; if(pmn<mn) mn=pmn;
                        badmode+=pbm; nonfin+=pnf; nchecked+=pnc; badpath+=pbp; noopt+=pno; npath+=pnp; vis+=pvis; baddec+=pbd; }
                    fclose(fr); }
                flog=fopen(finallog,"a"); if(!flog){ fprintf(stderr,"FINALLOG: cannot open\n"); return 1; } fputc('\n',flog);
                printf("final sweep in parts (pattern, cell of the current point): identity %016lx; parts read from FINALLOG: %ld (%ld states), other lines not used: %ld\n",runid,nread,nchecked,nother); fflush(stdout); }
        }
        if(dfp) rewind(dfp);
        for(int q=0;q<ncfg;q++){ if(!ncls[q]) continue;
            if(last && fdone){ int all=1; for(int c0=0;c0<C;c0++) if(!fdone[q*C+c0]) all=0; if(all) continue; }
            /* words of this pattern: all words of A (final sweep) or one per class (iteration), with the tables of the steps */
            Tab tb; tb.nw= last? (int)nwA[q] : ncls[q]; tb.nj=0; for(int j=0;j<B;j++) if(TQ[q][j]>=0) tb.jj[tb.nj++]=j;
            long nn=(long)tb.nw*NB; tb.gcl=malloc(sizeof(long)*tb.nw); tb.SELF=malloc(sizeof(int)*tb.nw); for(int m=0;m<tb.nj;m++){ tb.RK[m]=malloc(sizeof(int)*nn); tb.TG[m]=malloc(sizeof(int)*nn); }
            { int w=0; if(last){ for(long gc=0;gc<pw[cfgL[q]-1];gc++) if(inA[q][gc]) tb.gcl[w++]=gc; } else for(int id=0;id<ncls[q];id++) tb.gcl[w++]=clsw[q][id];
              if(w!=tb.nw){ fprintf(stderr,"word list\n"); return 1; } }
            for(int w=0;w<tb.nw;w++){ long gc=tb.gcl[w]; tb.SELF[w]=cls[q][gc];
                for(int t=0;t<NB;t++){ long code=gc*NB+t; for(int m=0;m<tb.nj;m++){ int j=tb.jj[m];
                    tb.RK[m][w*NB+t]=RKW[LN[q][j]][(code/pw[LO[q][j]])%pw[LN[q][j]]]; long g2=code%pw[TL[q][j]-1]; tb.TG[m][w*NB+t]= inA[TQ[q][j]][g2]? cls[TQ[q][j]][g2] : -1; } } }
            if(last){
              /* the final sweep runs in parts: one part = one pattern and one cell of the current point */
              for(int c0=0;c0<C;c0++){ if(fdone && fdone[q*C+c0]) continue;
                if(finalstop>=0 && fcomputed>=finalstop){ fprintf(stderr,"FINALSTOP: stopped after %ld parts\n",fcomputed); return 3; }
                double pmx=-1e300,pmn=1e300; int pbm=0; long pnf=0,pnc=0,pbp=0,pno=0,pnp=0,pbd=0; unsigned long pvis=0;
                #pragma omp parallel reduction(max:pmx) reduction(min:pmn) reduction(+:pbm,pnf,pnc,pbp,pno,pnp,pvis,pbd)
                { double *A=malloc(sizeof(double)*nn);
                  #pragma omp for schedule(dynamic,8)
                  for(long cr=c0*cp[B-1];cr<(c0+1)*cp[B-1];cr++){ int cc=(int)(cr/cp[B-1]); int cell[8]; { long t=cr%cp[B-1]; for(int i=B-1;i>=1;i--){ cell[i]=(int)(t%C); t/=C; } }
                    if(fegetround()!=FE_DOWNWARD) pbm++;
                    { long re=cc; for(int i=1;i<B;i++) re=re*C+cell[i]; if(re!=cr) pbd++; }      /* the cells are those of the tuple number cr */
                    kernel(q,&tb,cc,cell,e,A,pathcheck,&pbp,&pnp,&pno);
                    long pb=off[q]+cellidx(cc,cell+1)*ncls[q];                                  /* e(p) = T[g_p . p] */
                    if(pathcheck) for(int w=0;w<tb.nw;w++){ pnp++; if(slow_own(q,cc,cell,tb.gcl[w])!=pb+tb.SELF[w]) pbp++; }
                    for(int w=0;w<tb.nw;w++){ double acc=0; for(int t=0;t<NB;t++) acc=up_add(acc,up_mul(up_mul(pbar[t],qbar),A[(long)w*NB+t]));
                        double res=up_add(acc,-(double)e[pb+tb.SELF[w]]); if(res>pmx) pmx=res; if(res<pmn) pmn=res;
                        if(!(res>-1e300 && res<1e300)) pnf++;                                    /* also catches NaN */
                        pvis+=(unsigned long)(cr+1)*(unsigned long)(tb.gcl[w]+1); pnc++; } }
                  free(A); }
                if(pmx>mx) mx=pmx; if(pmn<mn) mn=pmn;
                badmode+=pbm; nonfin+=pnf; nchecked+=pnc; badpath+=pbp; noopt+=pno; npath+=pnp; vis+=pvis; baddec+=pbd; fcomputed++;
                if(flog){ if(fprintf(flog,"part %d %d %ld %lu %a %a %d %ld %ld %ld %ld %ld %016lx\n",q,c0,pnc,pvis,pmx,pmn,pbm,pnf,pbp,pno,pnp,pbd,runid)<0||fflush(flog)||fsync(fileno(flog))){ fprintf(stderr,"FINALLOG: write failed\n"); return 1; } } }
              fprintf(stderr,"final sweep: pattern %d of %d done, %ld of %ld states, residual so far in [%.9f, %.9f]  (%.0f s)\n",q+1,ncfg,nchecked,NPA,mn,mx,omp_get_wtime()-t00);
            } else {
                long rpc=CH/ncls[q]; if(rpc<1) rpc=1;
                for(long r0=0;r0<rowsT;r0+=rpc){ long r1=r0+rpc<rowsT?r0+rpc:rowsT;
                    #pragma omp parallel reduction(max:mx) reduction(min:mn,hm) reduction(+:badmode,nonfin,badpath,noopt,npath,baddec)
                    { double *A=malloc(sizeof(double)*nn);
                      #pragma omp for schedule(dynamic,16)
                      for(long r=r0;r<r1;r++){ int pr=(int)(r/cp[B-2]); int cc=REPC[pr][0]; int cell[8]; cell[1]=REPC[pr][1]; { long t=r%cp[B-2]; for(int i=B-1;i>=2;i--){ cell[i]=(int)(t%C); t/=C; } }
                        if(fegetround()!=FE_DOWNWARD) badmode++;
                        { long re=pidx[cc*C+cell[1]]; for(int i=2;i<B;i++) re=re*C+cell[i]; if(re!=r) baddec++; }
                        kernel(q,&tb,cc,cell,e,A,pathcheck,&badpath,&npath,&noopt);
                        long pb=off[q]+r*ncls[q]; float *bo=buf+(r-r0)*ncls[q];
                        if(pathcheck) for(int w=0;w<tb.nw;w++){ npath++; if(slow_own(q,cc,cell,tb.gcl[w])!=pb+tb.SELF[w]) badpath++; }
                        for(int w=0;w<tb.nw;w++){ double acc=0; for(int t=0;t<NB;t++) acc=up_add(acc,up_mul(up_mul(pbar[t],qbar),A[(long)w*NB+t]));
                            double res=up_add(acc,-(double)e[pb+tb.SELF[w]]); if(res>mx) mx=res; if(res<mn) mn=res;
                            if(!(res>-1e300 && res<1e300)) nonfin++;
                            float v=(float)acc; bo[tb.SELF[w]]=v; if(v<hm) hm=v; } }
                      free(A); }
                    long cnt=(r1-r0)*ncls[q];
                    if(dfp){ if(fwrite(buf,sizeof(float),cnt,dfp)!=(size_t)cnt){ fprintf(stderr,"DISK: write failed\n"); return 1; } }
                    else memcpy(e2+off[q]+r0*ncls[q],buf,sizeof(float)*cnt); } }
            free(tb.gcl); free(tb.SELF); for(int m=0;m<tb.nj;m++){ free(tb.RK[m]); free(tb.TG[m]); } }
        if(last){ gstar=mx; certified=1; fprintf(stderr,"final sweep: residual in [%.9f, %.9f]  (%.0f s)\n",mn,mx,omp_get_wtime()-t00); break; }
        /* e := e2 - min e2  (>= 0) */
        if(dfp){ if(fflush(dfp)||ftell(dfp)!=(long)(NT_*sizeof(float))){ fprintf(stderr,"DISK: wrong length\n"); return 1; } rewind(dfp);
            for(long i0=0;i0<NT_;i0+=bufn){ long n=i0+bufn<NT_?bufn:NT_-i0; if(fread(buf,sizeof(float),n,dfp)!=(size_t)n){ fprintf(stderr,"DISK: read failed\n"); return 1; }
                #pragma omp parallel for
                for(long i=0;i<n;i++){ float v=buf[i]-hm; e[i0+i]=v>0?v:0.0f; } } }
        else {
            #pragma omp parallel for
            for(long i=0;i<NT_;i++){ float v=e2[i]-hm; e[i]=v>0?v:0.0f; } }
        fprintf(stderr,"sweep %d residual in [%.7f, %.7f]  (%.0f s)\n",sw,mn,mx,omp_get_wtime()-t00);
        if(ck && (sw%ckev==ckev-1 || sw==sweeps-1)){ char tmp[1024]; snprintf(tmp,sizeof(tmp),"%s.tmp",ck); FILE *fp=fopen(tmp,"wb");
            if(fp){ size_t w0=fwrite(hdr,sizeof(long),32,fp), w=fwrite(e,sizeof(float),NT_,fp); fclose(fp); if(w0==32 && w==(size_t)NT_) rename(tmp,ck); } }
        if(mx-mn<tol && sw<sweeps-1){ fprintf(stderr,"converged; going to the final sweep\n"); sw=sweeps-1; }
    }
    if(dfp){ fclose(dfp); remove(disk); } free(e2); free(buf);
    { float hmin=e[0],hmax=e[0]; for(long i=0;i<NT_;i++){ if(e[i]<hmin) hmin=e[i]; if(e[i]>hmax) hmax=e[i]; }
      if(!(hmin>=0) || !(hmax<=3e38f)){ printf("ERROR: table not finite and >= 0\n"); anyfail=1; }
      printf("e in [%.6f, %.6f]; post-decision states checked: %ld of %ld allowed\n",hmin,hmax,nchecked,NPA); }
    if(pathcheck) printf("PATHCHECK: %ld table addresses computed a second time, mismatches %ld\n",npath,badpath);
    if(iv_fail||badmode) anyfail=1;
    if(badtab||nonfin||noopt||badpath||baddec||vis!=visexp||nchecked!=NPA||!certified||!(gstar>0 && gstar<1e6)){ anyfail=1; printf("ERROR: table entries not finite: %ld, residuals not finite: %ld, states without a choice: %ld, address mismatches: %ld, cell tuples decoded wrongly: %ld, sum over the visits %s, states checked %ld of %ld\n",badtab,nonfin,noopt,badpath,baddec,vis==visexp?"as expected":"NOT as expected",nchecked,NPA); }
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
        for(long it=0;it<NE;it++){ int Ul[8]; for(int i=0;i<B;i++) Ul[i]=(int)(K-U[i]); int f=(int)(K-cr); int q=findcfg(Ul,f); if(q<0){ fprintf(stderr,"eval: pattern missing\n"); return 1; }
            int L=cfgL[q]; long code=0; for(int k=L;k>=1;k--) code=code*NB+pg[K-k+1];
            if(!inA[q][code/NB]){ fprintf(stderr,"eval: a state outside A was reached\n"); return 1; }
            double best=1e300; int bj=-1; int cc=pc[cr];
            for(int j=0;j<B;j++){ if(TQ[q][j]<0) continue; int t=TQ[q][j]; long g2=code%pw[TL[q][j]-1]; if(!inA[t][g2]) continue;
                int cu=pc[U[j]]; int oth[8],no=0; for(int i=0;i<B;i++) if(i!=j) oth[no++]=pc[U[i]];
                long sub=(code/pw[LO[q][j]])%pw[LN[q][j]];
                double v=FB(LN[q][j],cc*C+cu,sub)+e[off[t]+cellidx(cu,oth)*ncls[t]+cls[t][g2]]; if(v<best){best=v;bj=j;} }
            if(bj<0){ fprintf(stderr,"eval: no allowed choice\n"); return 1; }
            long tr=U[bj]; double dx=px[tr]-px[cr],dy=py[tr]-py[cr],dz=pz[tr]-pz[cr]; tot+=sqrt(dx*dx+dy*dy+dz*dz); steps++; cr=tr;
            for(int i=bj;i>0;i--){ U[i]=U[i-1]; }
            REVEAL; U[0]=K; }
        printf("direct simulation of the policy on %ld points (float, not part of the proof): cost per point %.5f\n",steps,tot/steps); } }
    return anyfail;
}
