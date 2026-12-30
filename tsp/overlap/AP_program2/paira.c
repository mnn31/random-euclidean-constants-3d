/* Program A (NOTE_LOW.md, section 6): a lower bound of 2 sum_c pi_c f_c - Pair(f) for a monotone table f.
   usage: paira table.txt M [SHOW j]
          paira table.txt M PROG file      the same sum with a progress file: one line per finished cell (tag with version, K, M and a sum of
                                           the table; cell; upper bound of its part of Pair in hexadecimal; the word end). Only whole lines of
                                           this table and M count; a last line without line end is removed; any other bad line stops the program.
     table.txt: lines "K k", "RHO20 n_1 .. n_K" (radii n_k/20), "s1 s2 s3 f" (f in units of 1/1000)
     M: cells per unit length; must be a multiple of 20, so that every rho_k, |rho_a - rho_b| and rho_a + rho_b is a cell end.
   Cell j is [j/M, (j+1)/M]. All bounds use iv.h (rounding mode FE_DOWNWARD, upper ends by negation).
   Compile: gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp paira.c -o paira -lm */
#include "iv.h"
#include "ivx.h"
#include <omp.h>
#include <string.h>
#include <unistd.h>
#define VERSION "paira-2k"      /* paira-2 with larger arrays (KMAX 20) and a progress file; the bound of a cell is unchanged */
#define KMAX 20
#define CMAX 1771
static int K, NCL, RHO20[KMAX+2]; static long F1000[CMAX];
static int CLS[CMAX][3], CIDX[KMAX+2][KMAX+2][KMAX+2];
static int ADD[CMAX][KMAX+2][4];          /* class after adding n points of shell a to a partial class */
static I OM;

static int cidx(int a,int b,int c){ int t; if(a>b){t=a;a=b;b=t;} if(b>c){t=b;b=c;c=t;} if(a>b){t=a;a=b;b=t;} return CIDX[a][b][c]; }
static void build_classes(void){ NCL=0;
    for(int a=1;a<=K+1;a++) for(int b=a;b<=K+1;b++) for(int c=b;c<=K+1;c++){ CLS[NCL][0]=a; CLS[NCL][1]=b; CLS[NCL][2]=c; CIDX[a][b][c]=NCL++; }
    for(int c=0;c<NCL;c++) for(int a=1;a<=K+1;a++) for(int n=0;n<4;n++){
        int v[6]={CLS[c][0],CLS[c][1],CLS[c][2],K+1,K+1,K+1}; for(int q=0;q<n;q++) v[3+q]=a;
        for(int x=0;x<6;x++) for(int y=x+1;y<6;y++) if(v[y]<v[x]){ int t=v[x]; v[x]=v[y]; v[y]=t; }
        ADD[c][a][n]=CIDX[v[0]][v[1]][v[2]]; } }
static void read_table(const char* fn){ FILE* f=fopen(fn,"r"); if(!f){ fprintf(stderr,"cannot open %s\n",fn); exit(1); }
    char line[256]; int got=0, haveK=0, haveR=0; static int seen[CMAX];
    while(fgets(line,sizeof line,f)){ if(line[0]=='#'||line[0]=='\n') continue;
        if(!strncmp(line,"K ",2)){ K=atoi(line+2); if(K<1||K>KMAX){ fprintf(stderr,"bad K\n"); exit(1); } build_classes(); haveK=1; continue; }
        if(!strncmp(line,"RHO20 ",6)){ if(!haveK){ fprintf(stderr,"K first\n"); exit(1); } char* p=line+6; RHO20[0]=0;
            for(int k=1;k<=K;k++){ RHO20[k]=(int)strtol(p,&p,10); if(RHO20[k]<=RHO20[k-1]){ fprintf(stderr,"radii not increasing\n"); exit(1); } } haveR=1; continue; }
        if(!haveR){ fprintf(stderr,"RHO20 line first\n"); exit(1); }
        int a,b,c; long v; if(sscanf(line,"%d %d %d %ld",&a,&b,&c,&v)!=4 || a<1||a>b||b>c||c>K+1){ fprintf(stderr,"bad line: %s",line); exit(1); }
        int id=CIDX[a][b][c]; if(seen[id]){ fprintf(stderr,"class twice\n"); exit(1); } seen[id]=1; F1000[id]=v; got++; }
    fclose(f); if(!haveK||!haveR){ fprintf(stderr,"table without K or RHO20 line\n"); exit(1); } if(got!=NCL){ fprintf(stderr,"table has %d of %d classes\n",got,NCL); exit(1); }
    /* monotone: raising one shell index must not lower the entry */
    for(int c=0;c<NCL;c++) for(int q=0;q<3;q++){ int v[3]={CLS[c][0],CLS[c][1],CLS[c][2]}; if(v[q]==K+1) continue; v[q]++;
        int d=cidx(v[0],v[1],v[2]); if(F1000[d]<F1000[c]){ fprintf(stderr,"TABLE NOT MONOTONE at class %d %d %d: stop\n",CLS[c][0],CLS[c][1],CLS[c][2]); exit(2); } } }

static I rho(int k){ return idiv(ip((double)RHO20[k]),ip(20.0)); }
/* Poisson probabilities P(N=0), P(1), P(2), P(>=3) for the mean v (an interval, v.lo >= 0) */
static void pois4(I v,I* p){ I e=iexp_neg(v); p[0]=e; p[1]=imul(v,e); p[2]=iscale(imul(isqr(v),e),0.5);
    I s=iadd(iadd(p[0],p[1]),p[2]); p[3]=isub(ip(1.0),s); for(int n=0;n<4;n++){ if(p[n].lo<0) p[n].lo=0; if(p[n].hi>1) p[n].hi=1; } }

/* I(a,b)(s) = |B(0,rho_a) n B(y,rho_b)|, |y| = s, on the cell j of M (s an interval inside the cell), and the
   enclosure h2 of the squared radius of the circle of intersection (0 if the spheres do not meet in the cell). */
static void lensI(int a,int b,long j,long M,I s,I* val,I* h2){
    *h2=ip(0.0);
    if(a==0||b==0){ *val=ip(0.0); return; }
    if(a==K+1){ *val=imul(OM,icube(rho(b))); return; }      /* (K+1,K+1) is never asked for */
    if(b==K+1){ *val=imul(OM,icube(rho(a))); return; }
    long na=RHO20[a], nb=RHO20[b], sum=na+nb, dif= na>nb? na-nb : nb-na;
    if(j*20>=sum*M){ *val=ip(0.0); return; }                 /* s >= rho_a + rho_b on the whole cell */
    if((j+1)*20<=dif*M){ *val=imul(OM,icube(rho(na<nb?a:b))); return; }     /* s <= |rho_a - rho_b| on the whole cell */
    if(!(j*20>=dif*M && (j+1)*20<=sum*M)){ fprintf(stderr,"cell %ld holds a breakpoint: M must be a multiple of 20\n",j); exit(1); }
    I r1=rho(a), r2=rho(b);
    if(a==b){ I t=isub(iscale(r1,2.0),s); *val=idiv(imul(IPI,imul(isqr(t),iadd(s,iscale(r1,4.0)))),ip(12.0));      /* pi (2r-s)^2 (s+4r)/12 */
        *h2=isub(isqr(r1),iscale(isqr(s),0.25)); }
    else { I sm=iadd(r1,r2), df=isub(r1,r2);
        I A=isqr(isub(sm,s)); I B=isub(iadd(isqr(s),iscale(imul(s,sm),2.0)),iscale(isqr(df),3.0));
        *val=idiv(imul(IPI,imul(A,B)),iscale(s,12.0));
        I x=idiv(iadd(isqr(s),isub(isqr(r1),isqr(r2))),iscale(s,2.0)); *h2=isub(isqr(r1),isqr(x)); }
    if(val->lo<0) val->lo=0; if(h2->lo<0) h2->lo=0; if(h2->hi<0) h2->hi=0; }

/* lower bounds VLO[a][b] of V_ab(s) over cell j (NOTE_LOW.md section 6, program A) */
static void lower_volumes(long j,long M,double VLO[KMAX+2][KMAX+2]){
    I s0=idiv(ip((double)j),ip((double)M)), s1=idiv(ip((double)(j+1)),ip((double)M)); I S={s0.lo,s1.hi}; I w=isub(s1,s0);
    static __thread I I0[KMAX+2][KMAX+2], I1[KMAX+2][KMAX+2], H2[KMAX+2][KMAX+2]; I dummy;
    for(int a=0;a<=K+1;a++) for(int b=0;b<=K+1;b++){ if(a==K+1&&b==K+1) continue;
        lensI(a,b,j,M,s0,&I0[a][b],&dummy); lensI(a,b,j,M,s1,&I1[a][b],&dummy); lensI(a,b,j,M,S,&dummy,&H2[a][b]); }
    for(int a=1;a<=K+1;a++) for(int b=1;b<=K+1;b++){ if(a==K+1&&b==K+1) continue;
        I v0=iadd(isub(isub(I0[a][b],I0[a-1][b]),I0[a][b-1]),I0[a-1][b-1]);
        I v1=iadd(isub(isub(I1[a][b],I1[a-1][b]),I1[a][b-1]),I1[a-1][b-1]);
        I D=ineg(imul(IPI,iadd(isub(isub(H2[a][b],H2[a-1][b]),H2[a][b-1]),H2[a-1][b-1])));      /* encloses V'_ab on the cell */
        double lo;
        if(D.lo>=0) lo=v0.lo; else if(D.hi<=0) lo=v1.lo;
        else { double x=dn_add(v0.lo,dn_mul(w.hi,D.lo)), y=dn_add(v1.lo,-up_mul(w.hi,D.hi)); lo= x>y? x:y; }
        VLO[a][b]= lo>0? lo : 0; } }

static int shell_of_cell(long j,long M){ for(int k=1;k<=K;k++) if((j+1)*20<=(long)RHO20[k]*M) return k; return K+1; }

/* upper bound of E psi_{s0}(N^lo) for cell j: one pass over the regions, state = (partial class of 0, partial class of y) */
static double cell_phi(long j,long M,double* nearest){
    double VLO[KMAX+2][KMAX+2]; lower_volumes(j,M,VLO);
    int ks=shell_of_cell(j,M); int c0=CIDX[ks][K+1][K+1];
    double* P=calloc((size_t)NCL*NCL,sizeof(double)); double* Q=calloc((size_t)NCL*NCL,sizeof(double));
    P[c0*NCL+c0]=1.0;
    for(int a=1;a<=K+1;a++) for(int b=1;b<=K+1;b++){ if(a==K+1&&b==K+1) continue;
        if(VLO[a][b]==0) continue;                           /* mean 0: no point */
        I p[4]; pois4(ip(VLO[a][b]),p);
        memset(Q,0,(size_t)NCL*NCL*sizeof(double));
        for(int x=0;x<NCL;x++) for(int y=0;y<NCL;y++){ double v=P[x*NCL+y]; if(v==0) continue;
            for(int n=0;n<4;n++){ int xx=ADD[x][a][n], yy=ADD[y][b][n]; double* q=&Q[xx*NCL+yy]; *q=up_add(*q,up_mul(v,p[n].hi)); } }
        double* t=P; P=Q; Q=t; }
    I s0=idiv(ip((double)j),ip((double)M)); double phi=0, tot=0;
    for(int x=0;x<NCL;x++) for(int y=0;y<NCL;y++){ double v=P[x*NCL+y]; if(v==0) continue; tot=up_add(tot,v);
        double g=up_add(up_div((double)(F1000[x]+F1000[y]),1000.0),-s0.lo);                 /* >= f + f' - s0 */
        if(g>0) phi=up_add(phi,up_mul(v,g)); }
    if(nearest) *nearest=tot;
    free(P); free(Q); return phi; }

int main(int argc,char** argv){
    if(argc<3){ fprintf(stderr,"usage: paira table.txt M [SHOW j]\n"); return 1; }
    iv_init(); read_table(argv[1]); long M=atol(argv[2]); if(M<20||M%20){ fprintf(stderr,"M must be a multiple of 20\n"); return 1; }
    OM=ipi43();
    printf("%s table %s K %d classes %d radii/20:",VERSION,argv[1],K,NCL); for(int k=1;k<=K;k++) printf(" %d",RHO20[k]); printf("  M %ld  (table is monotone)\n",M);
    /* pi_c: one pass over the shells */
    static I PI_[CMAX], NW[CMAX]; for(int c=0;c<NCL;c++) PI_[c]=ip(0.0); PI_[CIDX[K+1][K+1][K+1]]=ip(1.0);
    for(int k=1;k<=K;k++){ I v=imul(OM,isub(icube(rho(k)),icube(rho(k-1)))); I p[4]; pois4(v,p);
        for(int c=0;c<NCL;c++) NW[c]=ip(0.0);
        for(int c=0;c<NCL;c++){ if(PI_[c].hi==0) continue; for(int n=0;n<4;n++){ int d=ADD[c][k][n]; NW[d]=iadd(NW[d],imul(PI_[c],p[n])); } }
        for(int c=0;c<NCL;c++) PI_[c]=NW[c]; }
    I Ef=ip(0.0), tot=ip(0.0); long fmax=0;
    for(int c=0;c<NCL;c++){ tot=iadd(tot,PI_[c]); Ef=iadd(Ef,idiv(imul(PI_[c],ip((double)F1000[c])),ip(1000.0))); if(F1000[c]>fmax) fmax=F1000[c]; }
    printf("sum of pi_c in [%.15f, %.15f]; sum pi_c f_c in [%.12f, %.12f]\n",tot.lo,tot.hi,Ef.lo,Ef.hi);
    if(argc>=5 && !strcmp(argv[3],"SHOW")){ long j=atol(argv[4]); double t; double phi=cell_phi(j,M,&t);
        printf("cell %ld: s in [%.10f, %.10f], shell %d, upper bound of E psi = %.12f (sum of state weights %.15f)\n",j,(double)j/M,(double)(j+1)/M,shell_of_cell(j,M),phi,t);
        if(argc>=6){ double VLO[KMAX+2][KMAX+2]; lower_volumes(j,M,VLO); for(int a=1;a<=K+1;a++){ for(int b=1;b<=K+1;b++) printf(" %.12f",(a==K+1&&b==K+1)?0.0:VLO[a][b]); printf("\n"); } }
        return 0; }
    long J=(2*fmax*M+999)/1000;                                      /* cells j < J cover (0, 2F] */
    double* contrib=calloc((size_t)J,sizeof(double)); int fail=0; double T0=omp_get_wtime();
    char* done=calloc((size_t)J,1); FILE* ck=NULL; char TAG[96]; long nread=0;
    { unsigned long long h=1469598103934665603ULL;                  /* a sum of the table: K, radii, all values */
      #define HMIX(x) { h^=(unsigned long long)(x); h*=1099511628211ULL; }
      HMIX(K); for(int k=1;k<=K;k++) HMIX(RHO20[k]); for(int c=0;c<NCL;c++) HMIX(F1000[c]);
      snprintf(TAG,sizeof TAG,"%s/K%d/M%ld/T%016llx",VERSION,K,M,h); }
    if(argc>=5 && !strcmp(argv[3],"PROG")){ const char* pf=argv[4]; FILE* f=fopen(pf,"r");
        if(f){ char line[512], again[512], tag[96]; long good=0, cut=-1;
            while(fgets(line,sizeof line,f)){
                if(!strchr(line,'\n')){ if(fgetc(f)!=EOF){ fprintf(stderr,"progress file: a line is too long: stop\n"); return 4; } cut=good; break; }
                long j=-1; double v=-1; int n=0;
                if(sscanf(line,"%95s %ld %la end%n",tag,&j,&v,&n)!=3||n<=0||line[n]!='\n'||line[n+1]){ fprintf(stderr,"progress file: a line is not a cell line: stop\n"); return 4; }
                snprintf(again,sizeof again,"%s %ld %a end\n",tag,j,v);
                if(strcmp(line,again)||strcmp(tag,TAG)){ fprintf(stderr,"progress file: a line is not a cell line of this program, table and M: stop\n"); return 4; }
                if(j<0||j>=J||done[j]||!(v>=0)||!(v<1e30)){ fprintf(stderr,"progress file: bad cell, cell twice or bad value: stop\n"); return 4; }
                contrib[j]=v; done[j]=1; nread++; good=ftell(f); if(good<0){ fprintf(stderr,"progress file: cannot be read\n"); return 4; } }
            if(ferror(f)){ fprintf(stderr,"progress file: cannot be read\n"); return 4; } fclose(f);
            if(cut>=0){ if(truncate(pf,cut)){ fprintf(stderr,"progress file: the last line is not whole and cannot be removed\n"); return 4; } printf("progress file: the last line was not whole; it is removed and its cell is done again\n"); } }
        ck=fopen(pf,"a"); if(!ck){ fprintf(stderr,"cannot write the progress file\n"); return 4; }
        printf("progress file %s: %ld of %ld cells read, tag %s\n",pf,nread,J,TAG); fflush(stdout); }
    int wfail=0;
    #pragma omp parallel for schedule(dynamic,16)
    for(long j=0;j<J;j++){ if(done[j]) continue; iv_init(); double phi=cell_phi(j,M,NULL);
        I s0=idiv(ip((double)j),ip((double)M)), s1=idiv(ip((double)(j+1)),ip((double)M));
        I wgt=idiv(imul(iscale(IPI,2.0),isub(icube(s1),icube(s0))),ip(3.0));                 /* (2 pi/3)(s1^3 - s0^3) */
        contrib[j]=up_mul(wgt.hi,phi); if(iv_fail){
            #pragma omp atomic write
            fail=1; }
        else if(ck){
            #pragma omp critical
            { if(fprintf(ck,"%s %ld %a end\n",TAG,j,contrib[j])<0||fflush(ck)) wfail=1; } } }
    if(ck){ if(fsync(fileno(ck))||fclose(ck)) wfail=1; }
    if(wfail){ printf("FAILED: the progress file could not be written\n"); return 4; }
    iv_init(); double pair=0; long nb=J/10>0? J/10 : 1;
    for(long j=0;j<J;j++){ pair=up_add(pair,contrib[j]); if((j+1)%nb==0||j==J-1) printf("  cells 0..%ld (s <= %.4f): Pair <= %.12f\n",j,(double)(j+1)/M,up_add(pair,1e-12)); }   /* decimals are printed rounded down: add one unit for an upper bound */
    if(fail||iv_fail){ printf("FAILED: an interval operation was undefined\n"); return 3; }
    double A=dn_add(dn_mul(2.0,Ef.lo),-pair);
    printf("RESULT %s: 2 sum pi f >= %.12f, Pair <= %.12f, A_lo = %.10f   (M %ld, %ld cells, %.0f s, %d threads)\n",VERSION,dn_mul(2.0,Ef.lo),up_add(pair,1e-12),A,M,J,omp_get_wtime()-T0,omp_get_max_threads());
    return 0; }
