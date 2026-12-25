/* bufcert2.c: certified upper bound g* for the buffer rule (3D TSP upper bound), second program, with the table e
   stored for part of the post-decision states only.
   e is ANY function >= 0 on the post-decision states. Here e(p) = T[g_p . p], where g_p is the first symmetry of the
   square grid (reflections of the axes, swap of the axes) that brings the cell of the current point of p into the
   set {i <= j <= (G-1)/2}; it is applied to all cells of p. T is stored for the states whose current cell is in
   that set. The inequality is checked at EVERY post-decision state in the last pass.
   Compile with -DEFLOAT to store T in single precision (the check itself is always done in double, rounded up).
   BUF_Q16=1: during value iteration the second table holds 16-bit increments instead of a full copy.
   BUF_CKPT=file: T is written to the file after every 5th sweep, followed by a trailer with the settings.
   BUF_LOAD=file: T is read from it at the start; the trailer must match the settings of the run.
   A table with an entry that is negative, infinite or not a number is rejected, and so is a run in which the
   checked quantity is infinite or not a number at some state.
   Written from the proof text alone. All floating point work is done in rounding mode "upward":
   every table entry, every weight and the final number are upper bounds.

   usage: bufcert an ad G B DM tn td Kcut n sweeps threads K1 [K2 ...]
     a = an/ad, lam = a^2, grid G x G, buffer B, largest lag DM,
     tau = tn/td is the lattice step of lam*z; the bin edges are lam*e_i = K_i tau; the last (unbounded) bin is
     cut at lam*z = Kcut tau; n is the number of lattice steps of a cell side (a power of two).
*/
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <fenv.h>
#include <stdint.h>
#include <omp.h>

static long FAILS=0, BADMODE=0, NONFIN=0;
static void fail(const char*s){ fprintf(stderr,"FAIL: %s\n",s); FAILS++; }
typedef struct { double lo, hi; } I;
/* interval operations, valid in rounding mode upward (the lower end is computed as -(up(-x))) */
static I Ipt(double x){ I r={x,x}; return r; }
static I Iadd(I a,I b){ volatile double h=a.hi+b.hi; volatile double l=(-a.lo)+(-b.lo); I r={-l,h}; return r; }
static I Isub(I a,I b){ volatile double h=a.hi+(-b.lo); volatile double l=(-a.lo)+b.hi; I r={-l,h}; return r; }
static I Imul(I a,I b){ if(a.lo<0||b.lo<0) fail("Imul sign"); volatile double h=a.hi*b.hi; volatile double l=(-a.lo)*b.lo; I r={-l,h}; return r; }
static I Idiv(I a,I b){ if(a.lo<0||!(b.lo>0)) fail("Idiv sign"); volatile double h=a.hi/b.lo; volatile double l=(-a.lo)/b.hi; I r={-l,h}; return r; }
/* enclosure of exp(-y) for a double y >= 0: halve y until y <= 1/2 (exact), alternating Taylor sum, then square */
static I Iexpm_pt(double y){
    if(!(y>=0)) fail("expm arg");
    int s=0; while(y>0.5){ y*=0.5; s++; }
    I Y=Ipt(y), term=Ipt(1.0), sum=Ipt(1.0);
    for(int n=1;n<=22;n++){ term=Idiv(Imul(term,Y),Ipt((double)n)); sum=(n&1)?Isub(sum,term):Iadd(sum,term); }
    I nxt=Idiv(Imul(term,Y),Ipt(23.0)); I z={0.0,nxt.hi}; sum=Iadd(Isub(sum,z),z);   /* remainder is at most the next term */
    if(!(sum.lo>0)) fail("expm");
    for(int i=0;i<s;i++) sum=Imul(sum,sum);
    return sum; }
static I Iexpm(I y){ I a=Iexpm_pt(y.hi), b=Iexpm_pt(y.lo); I r={a.lo,b.hi}; return r; }

#define MAXB 6
#ifdef EFLOAT
typedef float ER;
#else
typedef double ER;
#endif
#define MAXNB 8
#ifndef CKEVERY
#define CKEVERY 5
#endif
#ifndef VITOL
#define VITOL 1e-9
#endif
static int G,B,DM,NB,P,NCELLD;            /* P = G*G cells, NCELLD = P*NB new-data values */
static int Kedge[MAXNB+1], Kcut, nlat;
static double pbar[MAXNB], qbar;
/* ---- multisets of bins ---- */
static int NMS, *MSID, MSBASE; static int (*MSCNT)[MAXNB];
static double **DIST; static int *DOFF,*DLEN; static double *CORR;
static double *FT;                        /* FT[ms*G*G + dx*G+dy] */
/* ---- configurations ---- */
typedef struct { int lag[MAXB]; int f, Lmax, maxU; int64_t nW, poff, soff; } Cfg;
typedef struct { int ok, ncfg, cuslot, lo, hi; int64_t mold[MAXB], mc0; uint16_t *ms; } Act;
static Cfg *CF; static Act *AC; static int NCFG; static int64_t NC, NP, NCS, NPS, PB1;
static int NF, PERM[8][64], FIDX[64], FCELL[64], GOF[64];
static int64_t ipow(int64_t b,int e){ int64_t r=1; while(e-->0) r*=b; return r; }

/* mode 0: one step of value iteration on the stored states (only to find a good T; not part of the proof). The new
           values go to out, or, if Q is given, the increments go to Q in 16 bits (range qlo + [0, 65535] qstep).
           With out = Q = NULL nothing is written (measures the increments).
   mode 1: the certified pass over ALL post-decision states; nothing is written. */
static void sweep(const ER*e,ER*out,uint16_t*Q,double qlo,double qstep,int mode,double*dmin,double*dmax,double*smin){
    double gmin=1e300,gmax=-1e300,gs=1e300;
    #pragma omp parallel
    {
        fesetround(FE_UPWARD); double lmin=1e300,lmax=-1e300,ls=1e300;
        for(int c=0;c<NCFG;c++){
            const Cfg*cf=&CF[c]; const Act*ac=&AC[c*B]; int64_t ncell=mode?NC:NCS, np=cf->nW*ncell; int64_t Wmod=ipow(NB,cf->maxU);
            #pragma omp for schedule(dynamic,4096)
            for(int64_t pi=0;pi<np;pi++){
                int64_t W=pi/ncell, cw=pi%ncell; int dg[MAXB]={0}; { int64_t x=cw; for(int i=0;i<B-1;i++){ dg[i]=(int)(x%P); x/=P; } dg[B-1]=mode?(int)x:FCELL[x]; }
                int cc=dg[B-1]; int na=0, js[MAXB]; int64_t tb[MAXB][8]; int gfix[MAXB];
                for(int j=0;j<B;j++) if(ac[j].ok){ js[na]=j;
                    if(ac[j].cuslot<0){ for(int g=0;g<8;g++){ int64_t x=0; for(int i=0;i<B;i++) if(ac[j].mold[i]) x+=PERM[g][dg[i]]*ac[j].mold[i]; tb[na][g]=x; } gfix[na]=-1; }
                    else { int cur=dg[ac[j].cuslot], g=GOF[cur]; int64_t x=(int64_t)FIDX[PERM[g][cur]]*PB1; for(int i=0;i<B;i++) if(ac[j].mold[i] && i!=ac[j].cuslot) x+=PERM[g][dg[i]]*ac[j].mold[i]; tb[na][0]=x; gfix[na]=g; }
                    na++; }
                double S=0;
                for(int b0=0;b0<NB;b0++){
                    int64_t Wf=b0+(int64_t)NB*W, Wp=Wf%Wmod; const double*frow[MAXB]; const ER*erow[MAXB]; int cu[MAXB];
                    for(int a=0;a<na;a++){ int j=js[a]; frow[a]=FT+(size_t)ac[j].ms[Wf]*P*P+(size_t)cc*P; erow[a]=e+CF[ac[j].ncfg].soff+Wp*NCS; cu[a]=ac[j].cuslot<0?-1:dg[ac[j].cuslot]; }
                    double inner=0;
                    for(int c0=0;c0<P;c0++){
                        double h=1e300;
                        for(int a=0;a<na;a++){ double v;
                            if(gfix[a]<0){ int g=GOF[c0]; v=frow[a][c0]+(double)erow[a][(int64_t)FIDX[PERM[g][c0]]*PB1+tb[a][g]]; }
                            else v=frow[a][cu[a]]+(double)erow[a][tb[a][0]+PERM[gfix[a]][c0]];
                            if(v<h) h=v; }
                        inner+=h; }
                    S+=pbar[b0]*(inner*qbar); }
                int64_t p;
                if(mode){ int g=GOF[cc]; int64_t x=(int64_t)FIDX[PERM[g][cc]]*PB1, m=1; for(int i=0;i<B-1;i++){ x+=PERM[g][dg[i]]*m; m*=P; } p=cf->soff+W*NCS+x; }
                else p=cf->soff+pi;
                volatile double d=S+(-(double)e[p]); if(d>lmax) lmax=d; if(d<lmin) lmin=d; if(S<ls) ls=S;
                if(mode && !(d>-1e30 && d<1e30)){
                    #pragma omp atomic
                    NONFIN++; }       /* NaN or infinite value: no certificate */
                if(!mode){ if(Q){ double q=(d-qlo)/qstep; Q[p]=(uint16_t)(q<0?0:(q>65535?65535:q)); } else if(out) out[p]=(ER)S; }
            }
        }
        if(fegetround()!=FE_UPWARD){
            #pragma omp atomic
            BADMODE++; }
        #pragma omp critical
        { if(lmin<gmin) gmin=lmin; if(lmax>gmax) gmax=lmax; if(ls<gs) gs=ls; }
    }
    *dmin=gmin; *dmax=gmax; *smin=gs; }

/* A checkpoint is the table T followed by a trailer with the settings it belongs to. */
#define TRL 24
static void trailer(int64_t*t,int an,int ad,int tn,int td){
    memset(t,0,TRL*sizeof(int64_t)); t[0]=0x4255464345525432LL; t[1]=(int64_t)sizeof(ER); t[2]=NPS; t[3]=an; t[4]=ad; t[5]=G; t[6]=B; t[7]=DM; t[8]=tn; t[9]=td; t[10]=Kcut; t[11]=nlat; t[12]=NB;
    for(int i=1;i<NB;i++) t[12+i]=Kedge[i]; }
static int save_T(const char*fn,const ER*e,int an,int ad,int tn,int td){
    char tmp[4096]; snprintf(tmp,sizeof tmp,"%s.tmp",fn); FILE*fo=fopen(tmp,"wb"); if(!fo) return 0; int64_t t[TRL]; trailer(t,an,ad,tn,td);
    int ok=(fwrite(e,sizeof(ER),NPS,fo)==(size_t)NPS)&&(fwrite(t,sizeof(int64_t),TRL,fo)==TRL); ok&=(fclose(fo)==0); if(ok) ok=(rename(tmp,fn)==0); return ok; }
static int load_T(const char*fn,ER*e,int an,int ad,int tn,int td){
    FILE*fi=fopen(fn,"rb"); if(!fi) return 0; int64_t t[TRL],u[TRL]; trailer(t,an,ad,tn,td);
    int ok=(fread(e,sizeof(ER),NPS,fi)==(size_t)NPS)&&(fread(u,sizeof(int64_t),TRL,fi)==TRL)&&(memcmp(t,u,sizeof t)==0)&&(fgetc(fi)==EOF); fclose(fi); return ok; }
/* number of entries of T that are not finite numbers in [0, 1e30] */
static int64_t bad_entries(const ER*e,double*emax){ int64_t bad=0; double mx=0;
    #pragma omp parallel for reduction(+:bad) reduction(max:mx)
    for(int64_t p=0;p<NPS;p++){ double v=(double)e[p]; if(!(v>=0 && v<1e30)) bad++; else if(v>mx) mx=v; }
    *emax=mx; return bad; }

int main(int argc,char**argv){
    if(argc<13){ fprintf(stderr,"usage: bufcert an ad G B DM tn td Kcut n sweeps threads K1 [K2 ...]\n"); return 1; }
    fesetround(FE_UPWARD);
    int an=atoi(argv[1]), ad=atoi(argv[2]); G=atoi(argv[3]); B=atoi(argv[4]); DM=atoi(argv[5]); int tn=atoi(argv[6]), td=atoi(argv[7]); Kcut=atoi(argv[8]); nlat=atoi(argv[9]);
    int sweeps=atoi(argv[10]); omp_set_num_threads(atoi(argv[11])); NB=argc-12+1; Kedge[0]=0; for(int i=1;i<NB;i++) Kedge[i]=atoi(argv[11+i]);
    if(B<1||B>MAXB||DM<B||NB>MAXNB||(nlat&(nlat-1))||Kcut<=Kedge[NB-1]){ fprintf(stderr,"bad parameters\n"); return 1; }
    for(int i=1;i<NB;i++) if(Kedge[i]<=Kedge[i-1]){ fprintf(stderr,"bad edges\n"); return 1; }
    P=G*G; NCELLD=P*NB; double t0=omp_get_wtime();
    /* ---- constants ---- */
    I a=Idiv(Ipt(an),Ipt(ad)), lam=Imul(a,a), tau=Idiv(Ipt(tn),Ipt(td));
    I dz=Idiv(tau,lam);                         /* lattice step of z (length) */
    I ux=Idiv(a,Ipt((double)G*nlat));           /* lattice step of x and y (length) */
    double ux2=ux.hi*ux.hi, dz2=dz.hi*dz.hi;
    { volatile double q=1.0/(double)P; qbar=q; }
    /* ---- lateral weights: V uniform on [0,1] -> lattice {0..n}/n with weights 1/(2n),1/n,...,1/(2n) (same mean in
            each cell); T = V - V' has the convolved weights tw[j], j = -n..n ---- */
    int n=nlat; double *wv=malloc((n+1)*sizeof(double)), *tw=calloc(2*n+1,sizeof(double));
    for(int i=0;i<=n;i++) wv[i]=(i==0||i==n)?0.5/n:1.0/n;
    for(int i=0;i<=n;i++) for(int k=0;k<=n;k++) tw[i-k+n]+=wv[i]*wv[k];
    { double s=0; for(int j=0;j<=2*n;j++) s+=tw[j]; printf("lateral weights: sum <= %.15f\n",s); }
    /* ---- gap atoms per bin ---- */
    I et=Iexpm(tau), one=Ipt(1.0);
    I theta=Isub(Idiv(one,tau),Idiv(et,Isub(one,et)));      /* mean position inside a lattice cell, as a fraction */
    I omth=Isub(one,theta);
    if(!(theta.lo>0&&theta.hi<1&&omth.lo>0)) fail("theta");
    double *WZ[MAXNB]; int ZLO[MAXNB], ZLEN[MAXNB]; double corrb[MAXNB];
    for(int b=0;b<NB;b++){
        int k0=Kedge[b], k1=(b==NB-1)?Kcut:Kedge[b+1]; int last=(b==NB-1);
        I E0=Iexpm(Imul(Ipt(k0),tau)), E1=last?Ipt(0.0):Iexpm(Imul(Ipt(k1),tau)); I pb=Isub(E0,E1); if(!(pb.lo>0)) fail("pb");
        pbar[b]=pb.hi; ZLO[b]=k0; ZLEN[b]=k1-k0+1; WZ[b]=calloc(ZLEN[b],sizeof(double));
        I Ek=E0;
        for(int k=k0;k<k1;k++){ I En=Iexpm(Imul(Ipt(k+1),tau)); I m=Idiv(Isub(Ek,En),pb); if(m.lo<0) m.lo=0;
            WZ[b][k-k0]+=Imul(m,omth).hi; WZ[b][k-k0+1]+=Imul(m,theta).hi; Ek=En; }
        corrb[b]=0;
        if(last){ I Ec=Iexpm(Imul(Ipt(k1),tau)); I mt=Idiv(Ec,pb); WZ[b][k1-k0]+=mt.hi; corrb[b]=Idiv(mt,lam).hi; }
        double s=0; for(int k=0;k<ZLEN[b];k++) s+=WZ[b][k];
        printf("bin %d: p in [%.15f, %.15f], atoms %d, weight sum <= %.12f, tail term %.3e\n",b,pb.lo,pb.hi,ZLEN[b],s,corrb[b]);
    }
    /* ---- multisets of bins with 1..DM+1 elements, and the lattice law of the sum of gaps ---- */
    MSBASE=DM+2; { int64_t sz=ipow(MSBASE,NB); MSID=malloc(sz*sizeof(int)); for(int64_t i=0;i<sz;i++) MSID[i]=-1; }
    { int cap=1; for(int l=1;l<=DM+1;l++){ int64_t c=1; for(int i=1;i<NB;i++) c=c*(l+i)/i; cap+=c; }
      MSCNT=malloc(cap*sizeof(*MSCNT)); DIST=malloc(cap*sizeof(double*)); DOFF=malloc(cap*sizeof(int)); DLEN=malloc(cap*sizeof(int)); CORR=malloc(cap*sizeof(double)); }
    NMS=0;
    for(int l=1;l<=DM+1;l++){
        int cnt[MAXNB]; memset(cnt,0,sizeof cnt);
        /* enumerate count vectors with sum l */
        int64_t tot=ipow(l+1,NB);
        for(int64_t code=0;code<tot;code++){ int64_t x=code; int s=0; for(int b=0;b<NB;b++){ cnt[b]=(int)(x%(l+1)); x/=(l+1); s+=cnt[b]; } if(s!=l) continue;
            int id=NMS++; int64_t key=0; for(int b=NB-1;b>=0;b--) key=key*MSBASE+cnt[b]; MSID[key]=id; memcpy(MSCNT[id],cnt,sizeof cnt);
            int bl=NB-1; while(cnt[bl]==0) bl--;
            if(l==1){ DOFF[id]=ZLO[bl]; DLEN[id]=ZLEN[bl]; DIST[id]=malloc(DLEN[id]*sizeof(double)); memcpy(DIST[id],WZ[bl],DLEN[id]*sizeof(double)); CORR[id]=corrb[bl]; }
            else { cnt[bl]--; int64_t k2=0; for(int b=NB-1;b>=0;b--) k2=k2*MSBASE+cnt[b]; cnt[bl]++; int par=MSID[k2]; if(par<0) fail("parent");
                DOFF[id]=DOFF[par]+ZLO[bl]; DLEN[id]=DLEN[par]+ZLEN[bl]-1; DIST[id]=calloc(DLEN[id],sizeof(double));
                for(int i=0;i<DLEN[par];i++){ double x=DIST[par][i]; if(x==0) continue; for(int k=0;k<ZLEN[bl];k++) DIST[id][i+k]+=x*WZ[bl][k]; }
                CORR[id]=CORR[par]+corrb[bl]; }
        }
    }
    /* ---- PHI[ms][pair(i,i')] >= E sqrt(x^2+y^2+Z^2) at lattice offsets, then the table ---- */
    int M=G*n; int64_t npair=(int64_t)(M+1)*(M+2)/2; double *PHI=malloc((size_t)NMS*npair*sizeof(double));
    FT=malloc((size_t)NMS*P*P*sizeof(double));
    #pragma omp parallel
    {
        fesetround(FE_UPWARD);
        #pragma omp for schedule(dynamic,1) collapse(2)
        for(int id=0;id<NMS;id++) for(int i2=0;i2<=M;i2++){
            const double*d=DIST[id]; int off=DOFF[id], len=DLEN[id];
            for(int i1=0;i1<=i2;i1++){
                double r2=((double)i1*i1+(double)i2*i2)*ux2, s=0;
                for(int k=0;k<len;k++){ double z=(double)(off+k); s+=d[k]*sqrt(r2+(z*z)*dz2); }
                PHI[(size_t)id*npair+(size_t)i2*(i2+1)/2+i1]=s; }
        }
        #pragma omp for schedule(dynamic,1)
        for(int id=0;id<NMS;id++) for(int dx=0;dx<G;dx++) for(int dy=dx;dy<G;dy++){
            double s=0;
            for(int j=-n;j<=n;j++){ int i=abs(dx*n+j); double sj=0;
                for(int k=-n;k<=n;k++){ int i2=abs(dy*n+k); int lo=i<i2?i:i2, hi=i<i2?i2:i; sj+=tw[k+n]*PHI[(size_t)id*npair+(size_t)hi*(hi+1)/2+lo]; }
                s+=tw[j+n]*sj; }
            s+=CORR[id];
            /* cells are numbered col*G+row; store for every ordered pair of cells */
            for(int c1=0;c1<P;c1++) for(int c2=0;c2<P;c2++){ int ax=abs(c1/G-c2/G), ay=abs(c1%G-c2%G); if((ax==dx&&ay==dy)||(ax==dy&&ay==dx)) FT[(size_t)id*P*P+(size_t)c1*P+c2]=s; }
        }
        if(fegetround()!=FE_UPWARD){
            #pragma omp atomic
            BADMODE++; }
    }
    free(PHI);
    printf("table: %d multisets, %lld lattice pairs, done at %.0f s\n",NMS,(long long)npair,omp_get_wtime()-t0);
    { int c01=(G>1)?1:0, c10=(G>1)?G:0, c11=(G>1)?G+1:0; printf("sample entries (one gap): ");
      for(int b=0;b<NB;b++){ int64_t key=ipow(MSBASE,b); int id=MSID[key]; printf(" bin %d: (0,0) %.9f (0,1) %.9f (1,1) %.9f |",b,FT[(size_t)id*P*P],FT[(size_t)id*P*P+c01],FT[(size_t)id*P*P+c11]); (void)c10; }
      printf("\n"); }
    fflush(stdout);
    if(getenv("BUF_DUMP")){ FILE*fo=fopen(getenv("BUF_DUMP"),"w"); for(int id=0;id<NMS;id++){ for(int b=0;b<NB;b++) fprintf(fo,"%d ",MSCNT[id][b]); for(int c2=0;c2<P;c2++) fprintf(fo,"%.17g ",FT[(size_t)id*P*P+c2]); fprintf(fo,"\n"); } fclose(fo); }
    /* ---- configurations: nonzero lags of U (B-1 of them, increasing, <= DM) and f in 1..DM+1 not in U ---- */
    if(P>64){ fprintf(stderr,"G too large\n"); return 1; }
    NF=0; for(int i=0;i<G;i++) for(int j=0;j<G;j++){ int c=i*G+j; if(i<=j && 2*j<=G-1){ FIDX[c]=NF; FCELL[NF]=c; NF++; } else FIDX[c]=-1; }
    for(int g=0;g<8;g++) for(int i=0;i<G;i++) for(int j=0;j<G;j++){ int x=i,y=j; if(g&2) x=G-1-x; if(g&4) y=G-1-y; if(g&1){ int t=x; x=y; y=t; } PERM[g][i*G+j]=x*G+y; }
    for(int g=0;g<8;g++){ int seen[64]={0}; for(int c=0;c<P;c++) seen[PERM[g][c]]++; for(int c=0;c<P;c++) if(seen[c]!=1) fail("symmetry is not a bijection"); }
    for(int c=0;c<P;c++){ GOF[c]=-1; for(int g=0;g<8;g++) if(FIDX[PERM[g][c]]>=0){ GOF[c]=g; break; } if(GOF[c]<0) fail("cell without symmetry"); if(FIDX[c]>=0&&GOF[c]!=0) fail("identity"); }
    PB1=ipow(P,B-1); NCS=(int64_t)NF*PB1; NPS=0;
    NC=ipow(P,B); int *cfgid=malloc(sizeof(int)*(1<<(DM+1))*(DM+2)); for(int i=0;i<(1<<(DM+1))*(DM+2);i++) cfgid[i]=-1;
    CF=malloc(sizeof(Cfg)*(1<<(DM+1))*(DM+2)); NCFG=0; NP=0;
    for(int mask=0;mask<(1<<(DM+1));mask+=2){ if(__builtin_popcount(mask)!=B-1) continue;
        for(int f=1;f<=DM+1;f++){ if(mask&(1<<f)) continue; Cfg*c=&CF[NCFG]; int k=0; c->maxU=0; for(int l=1;l<=DM;l++) if(mask&(1<<l)){ c->lag[k++]=l; c->maxU=l; }
            c->f=f; c->Lmax=c->maxU>f?c->maxU:f; c->nW=ipow(NB,c->Lmax-1); c->poff=NP; NP+=c->nW*NC; c->soff=NPS; NPS+=c->nW*NCS; cfgid[mask*(DM+2)+f]=NCFG++; } }
    AC=calloc((size_t)NCFG*B,sizeof(Act)); int startok=0;
    for(int c=0;c<NCFG;c++){ Cfg*cf=&CF[c];
        { int ok=(cf->f==B); for(int i=0;i<B-1;i++) if(cf->lag[i]!=i+1) ok=0; if(ok) startok=1; }
        for(int j=0;j<B;j++){ Act*A=&AC[c*B+j]; int u=(j==0)?0:cf->lag[j-1];
            A->ok=(cf->maxU==DM)?(u==DM):1; if(!A->ok) continue;
            /* new lags */
            int mask=0; if(j>0) mask|=2; for(int i=1;i<=B-1;i++) if(i!=j) mask|=1<<(cf->lag[i-1]+1);
            int nf=u+1; A->ncfg=cfgid[mask*(DM+2)+nf]; if(A->ncfg<0||mask>=(1<<(DM+1))){ fail("state set not closed"); A->ok=0; continue; }
            if(CF[A->ncfg].Lmax!=cf->maxU+1) fail("Lmax of the next state");
            /* cells: old slots 0..B-2 = points of U with nonzero lag (increasing), slot B-1 = current point */
            for(int i=0;i<B;i++) A->mold[i]=0;
            if(j==0){ for(int i=0;i<B-1;i++) A->mold[i]=ipow(P,i); A->mc0=ipow(P,B-1); A->cuslot=-1; }
            else { A->mc0=1; for(int i=1;i<=B-1;i++){ if(i<j) A->mold[i-1]=ipow(P,i); else if(i>j) A->mold[i-1]=ipow(P,i-1); } A->mold[j-1]=ipow(P,B-1); A->cuslot=j-1; }
            A->lo=u<cf->f?u:cf->f; A->hi=u<cf->f?cf->f:u; int64_t nwf=ipow(NB,cf->Lmax); A->ms=malloc(nwf*sizeof(uint16_t));
            for(int64_t wf=0;wf<nwf;wf++){ int cnt[MAXNB]; memset(cnt,0,sizeof cnt); int64_t x=wf; for(int i=0;i<cf->Lmax;i++){ int dgt=(int)(x%NB); x/=NB; if(i>=A->lo&&i<A->hi) cnt[dgt]++; }
                int64_t key=0; for(int b=NB-1;b>=0;b--) key=key*MSBASE+cnt[b]; int id=MSID[key]; if(id<0) fail("multiset"); A->ms[wf]=(uint16_t)id; }
        } }
    if(!startok) fail("start states missing");
    printf("configurations %d, states %lld (post-decision states %lld), start states present: %d\n",NCFG,(long long)(NP*NCELLD),(long long)NP,startok);
    printf("table T: %lld entries of %d bytes (%d of %d current cells)\n",(long long)NPS,(int)sizeof(ER),NF,P); fflush(stdout);
    /* ---- value iteration on e (floating point, only to find a good e), then the certified pass ---- */
    ER *e=calloc(NPS,sizeof(ER)); if(!e){ fprintf(stderr,"no memory\n"); return 1; } double dmin=0,dmax=0,smin=0;
    int q16=getenv("BUF_Q16")!=NULL;                 /* second table in 16 bits instead of a full copy */
    ER *o=q16?NULL:malloc(NPS*sizeof(ER)); uint16_t *Q=q16?malloc(NPS*sizeof(uint16_t)):NULL;
    if((!q16&&!o)||(q16&&!Q)){ fprintf(stderr,"no memory\n"); return 1; }
    double qlo=0, qhi=32; int loaded=0;
    if(getenv("BUF_STAMP")){      /* adds the trailer to a table file written without one (size must be exactly that of T) */
        FILE*fi=fopen(getenv("BUF_STAMP"),"rb"); if(!fi||fread(e,sizeof(ER),NPS,fi)!=(size_t)NPS||fgetc(fi)!=EOF){ fprintf(stderr,"cannot stamp: wrong size\n"); return 1; } fclose(fi);
        if(!save_T(getenv("BUF_STAMP"),e,an,ad,tn,td)){ fprintf(stderr,"cannot write\n"); return 1; } printf("stamped\n"); return 0; }
    if(getenv("BUF_LOAD")){ if(!load_T(getenv("BUF_LOAD"),e,an,ad,tn,td)){ fprintf(stderr,"cannot load T: missing file, wrong size or wrong settings\n"); return 1; } loaded=1;
        { double mx; int64_t bad=bad_entries(e,&mx); if(bad){ fprintf(stderr,"loaded T has %lld entries that are negative, infinite or not numbers\n",(long long)bad); return 1; } }
        sweep(e,NULL,NULL,0,1,0,&dmin,&dmax,&smin); printf("T loaded: increments in [%.7f, %.7f]  (%.0f s)\n",dmin,dmax,omp_get_wtime()-t0); fflush(stdout); }
    for(int it=1;it<=sweeps;it++){
        if(it>1||loaded){ double w=dmax-dmin; qlo=dmin-0.5*w-1e-7; qhi=dmax+0.5*w+1e-7; }
        double qstep=(qhi-qlo)/65535.0;
        sweep(e,o,Q,qlo,qstep,0,&dmin,&dmax,&smin);
        if(q16){ double mn=1e300;
            #pragma omp parallel for reduction(min:mn)
            for(int64_t p=0;p<NPS;p++){ double v=(double)e[p]+qlo+qstep*Q[p]; if(v<mn) mn=v; }
            #pragma omp parallel for
            for(int64_t p=0;p<NPS;p++){ double v=(double)e[p]+qlo+qstep*Q[p]-mn; e[p]=(ER)(v<0?0:v); } }
        else {
            #pragma omp parallel for
            for(int64_t p=0;p<NPS;p++){ double v=(double)o[p]-smin; e[p]=(ER)(v<0?0:v); } }
        int stop=(dmax-dmin<VITOL);
        if(it%5==0||it==sweeps||stop){ printf("sweep %d: increments in [%.7f, %.7f]  (%.0f s)\n",it,dmin,dmax,omp_get_wtime()-t0); fflush(stdout); }
        if(getenv("BUF_CKPT")&&(it%CKEVERY==0||it==sweeps||stop)){ if(!save_T(getenv("BUF_CKPT"),e,an,ad,tn,td)) fprintf(stderr,"checkpoint not written\n"); }
        if(stop) break; }
    free(o); free(Q);
    double emax=0; int64_t neg=bad_entries(e,&emax);
    if(neg) fail("T has entries that are negative, infinite or not numbers");
    printf("certified pass over all %lld post-decision states\n",(long long)NP); fflush(stdout);
    sweep(e,NULL,NULL,0,1,1,&dmin,&dmax,&smin);
    if(fegetround()!=FE_UPWARD) BADMODE++;
    printf("parameters: a = %d/%d, G = %d, B = %d, DM = %d, tau = %d/%d, edges (in tau):",an,ad,G,B,DM,tn,td); for(int i=1;i<NB;i++) printf(" %d",Kedge[i]); printf(", cut %d, n = %d\n",Kcut,nlat);
    printf("e in [0, %.6f]\n",emax);
    printf("failures %ld, wrong rounding mode %ld, states with a value that is infinite or not a number %ld\n",FAILS,BADMODE,NONFIN);
    if(!(dmax>-1e30&&dmax<1e30)) FAILS++;
    if(FAILS==0&&BADMODE==0&&NONFIN==0) printf("CERTIFIED: g* <= %.10f\n",dmax); else printf("NOT CERTIFIED\n");
    printf("total time %.0f s\n",omp_get_wtime()-t0);
    return 0; }
