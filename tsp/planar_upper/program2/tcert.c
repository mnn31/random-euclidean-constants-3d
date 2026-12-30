/* tcert.c: second check program for the certificate on a closed set (strip rule of O. B. Kir and B. Cetin with
   the next-height bit and finer cells for the leaving height and the leaving spacing).

   Written from the text CERT.md (sections 1 to 5 and 7) and from [KC2026b] (Definition 6.1, Lemma 6.4,
   Proposition 6.5, Definition 6.7, Theorem 6.8, Corollaries 6.12, 6.13), with the parts of our own tspchk.c
   (frontier states, interval arithmetic, class data, spur areas). The first check program and the engine were
   not opened. The rule, the certificate and the formulas are those of Kir and Cetin; no code of theirs is used.

   Statement. Parameters: window 5, strip height h = sqrt(H2), NG spacing cells of equal probability and NY
   height cells of equal width at every stored age, NY*LY cells for the leaving height, NG*LG cells for the
   leaving spacing, the bit, spurs (designated index 2, extension 1, bands of KE cells, thresholds
   C0 + j STEP, j = 1..NTH). For a set A of stored classes (file P.set) and a table V' >= 0 on A (file P.tab),
   mode=check ends with a line "CHECKED: ... BOUND g" only if
     (T1) every table entry is finite and >= 0,
     (T2) every class of the start frontier state I I I I M is in A,
     (T3) at every class of A, every outcome has an allowed choice whose next class is in A,
     (T4) g >= (mean over the outcomes of the selected bracket) - V'(c) at every class c of A, where every
          input is an upper bound and every operation is rounded upward,
   and the number of classes evaluated equals the number of table entries.

   Cost bounds of the edges (COST=): M = the mesh bound of CERT.md 5.1 (two-point laws on a mesh, by convexity);
   J = Lemma 6.4 of [KC2026b] (Jensen on sub-cells) with sub-cells inside the leaving cells; MIN = the smaller of
   the two at every entry (the minimum of two upper bounds of the same mean).

   Rounding: FE_DOWNWARD in every thread (iv.h); upper bounds by up_add, up_mul, up_div (negation) and
   nextafter(sqrt); class data and spur tables by the interval arithmetic of iv.h and ivexp.h.

   Only schedules with the same cells at every stored age are implemented (ny_1 = ... = ny_5 = NY,
   ng_1 = ... = ng_4 = NG in the notation of CERT.md); this covers the runs 10,10,10,10,10 | 6,6,6,6 with
   leaving cells (20, 12) and (40, 24).

   Build: gcc -O2 -march=native -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o tcert tcert.c -lm
   Run:   ./tcert mode=count|show|selftest|vi|polset|hole|check key=value ...   (see usage()) */
#include <stdint.h>
#include <string.h>
#include <omp.h>
#include <errno.h>
#include <unistd.h>
#include "ivexp.h"

#define W 5
#define MAXF 1024
#define MAXC 16
#define MAXLAM 64
#define MAXBLK 1024
#define MAGIC 0x53503031ULL
static void die(const char*m){ fprintf(stderr,"STOP: %s\n",m); printf("NO BOUND: %s\n",m); exit(2); }

/* ---------------- parameters ---------------- */
static int NG=6,NY=10,LY=2,LG=2,KE=2,NTH=256,SPUR=1,MESH=32,SMESH=32,CUT=20,COST=0,MAXSW=400,NTHREADS=4,PARTS=1;
static int NGL,NYL,NLAM,ND; static int SELFCHK=0;
static const int DPOS=2;
/* sub-cells of Lemma 6.4 by the number of spacings of the edge: per stored spacing cell, in the last stored cell,
   per leaving spacing cell, in the last leaving cell, per leaving height cell */
static int SUB[W+1]={0,192,64,32,20,12},TAIL[W+1]={0,192,96,48,32,20},SUBL[W+1]={0,48,16,8,5,3},TAILL[W+1]={0,192,96,48,32,20},SUBY[W+1]={0,24,16,12,8,6};
static long C0N=1,C0D=10,STN=1,STD=100;
static double H2=5.25,TOL=1e-9; static uint64_t HOLE=0;
static const char *SETF=0,*TABF=0,*OUTF=0,*MODE="count",*FRONT="frontier5.txt",*PROG=0;

/* ---------------- frontier states (CERT.md section 2; [KC2026] Section 9.5) ----------------
   label: 0 closed, 1 isolated, 2 end of the path through the first point, 10+p end whose other end is at p */
typedef struct { int ne, ed[2], nx; } CH;
static int NF; static signed char LAB[MAXF][W+2]; static int nch[MAXF]; static CH chs[MAXF][MAXC]; static int sp[MAXF];
static int js[MAXF]; static uint64_t wy[MAXF][W+2], wg[MAXF][W+1], bs[MAXF], off[MAXF+1], NS;

static int join(signed char*P,int x,int y){
    int tx=P[x], ty=P[y];
    if(x==y||tx==0||ty==0) return 0;
    if(tx>=10 && tx-10==y) return 0;
    if(tx==2&&ty==2) return 0;
    if(tx==1&&ty==1){ P[x]=10+y; P[y]=10+x; return 1; }
    if(tx==1&&ty==2){ P[y]=0; P[x]=2; return 1; }
    if(tx==2&&ty==1){ P[x]=0; P[y]=2; return 1; }
    if(tx==1&&ty>=10){ int p=ty-10; P[y]=0; P[x]=10+p; P[p]=10+x; return 1; }
    if(ty==1&&tx>=10){ int p=tx-10; P[x]=0; P[y]=10+p; P[p]=10+y; return 1; }
    if(tx==2&&ty>=10){ int p=ty-10; P[x]=0; P[y]=0; P[p]=2; return 1; }
    if(ty==2&&tx>=10){ int p=tx-10; P[x]=0; P[y]=0; P[p]=2; return 1; }
    if(tx>=10&&ty>=10){ int p1=tx-10,p2=ty-10; P[x]=0; P[y]=0; P[p1]=10+p2; P[p2]=10+p1; return 1; }
    return 0;
}
static int nraw; static signed char RL[MAXF][W+2]; static int rnch[MAXF]; static CH rch[MAXF][MAXC]; static int rsp[MAXF];
static int rawid(const signed char*L){
    for(int i=0;i<nraw;i++) if(!memcmp(RL[i]+1,L+1,W)) return i;
    if(nraw>=MAXF) die("too many frontier states");
    memcpy(RL[nraw],L,W+2); rnch[nraw]=-1; return nraw++;
}
static void shift(const signed char*P,signed char*L){
    if(P[W]!=0) die("oldest present vertex not closed after a choice");
    memset(L,0,W+2);
    for(int k=0;k<W;k++){ int t=P[k]; if(t>=10){ if(t-10>=W) die("partner leaves the window"); t+=1; } L[k+1]=t; }
}
static void keyof(const signed char*L,char*s){ for(int k=1;k<=W;k++){ int t=L[k]; *s++= t==0?'C': t==1?'I': t==2?'M': (char)('0'+t-10); } *s=0; }
static void build_automaton(void){
    signed char L[W+2]; memset(L,0,sizeof L); for(int k=1;k<W;k++) L[k]=1; L[W]=2;
    nraw=0; rawid(L);
    for(int r=0;r<nraw;r++){
        signed char P[W+2],Q[W+2],N[W+2]; P[0]=1; for(int k=1;k<=W;k++) P[k]=RL[r][k];
        int n=0, t=P[W];
        if(t==0){ shift(P,N); rch[r][n].ne=0; rch[r][n].nx=rawid(N); n++; }
        else if(t==1){ for(int i=0;i<W;i++) for(int j=i+1;j<W;j++){ memcpy(Q,P,sizeof Q);
                if(!join(Q,W,i)) continue; if(!join(Q,W,j)) continue; shift(Q,N);
                rch[r][n].ne=2; rch[r][n].ed[0]=i; rch[r][n].ed[1]=j; rch[r][n].nx=rawid(N); n++; } }
        else { for(int i=0;i<W;i++){ memcpy(Q,P,sizeof Q); if(!join(Q,W,i)) continue; shift(Q,N);
                rch[r][n].ne=1; rch[r][n].ed[0]=i; rch[r][n].nx=rawid(N); n++; } }
        rnch[r]=n; rsp[r]=-1;
        if(RL[r][DPOS]==1){ memcpy(N,RL[r],sizeof N); N[DPOS]=0; rsp[r]=rawid(N); }
    }
    static int alive[MAXF],reach[MAXF],id[MAXF]; for(int r=0;r<nraw;r++) alive[r]=1;
    for(int ch=1;ch;){ ch=0; for(int r=0;r<nraw;r++) if(alive[r]){ int ok=0;
            for(int c=0;c<rnch[r];c++) if(alive[rch[r][c].nx]) ok=1; if(!ok){ alive[r]=0; ch=1; } } }
    memset(reach,0,sizeof reach); if(alive[0]) reach[0]=1;
    for(int ch=1;ch;){ ch=0; for(int r=0;r<nraw;r++) if(reach[r]){
            for(int c=0;c<rnch[r];c++){ int x=rch[r][c].nx; if(alive[x]&&!reach[x]){ reach[x]=1; ch=1; } }
            if(rsp[r]>=0 && alive[rsp[r]] && !reach[rsp[r]]){ reach[rsp[r]]=1; ch=1; } } }
    /* the order of the states is read from the list (matched by the labels only) */
    FILE*F=fopen(FRONT,"r"); if(!F) die("cannot open the list of frontier states (FRONT=file)");
    static char line[4096]; static uint64_t foff[MAXF]; static char fkey[MAXF][W+2]; static char *fch[MAXF]; static int fsp[MAXF]; int n=0; uint64_t ftot=0;
    while(fgets(line,sizeof line,F)){
        if(line[0]=='#'){ char*p=strstr(line,"stored classes in all:"); if(p) ftot=strtoull(p+22,0,10); continue; }
        char *p1=strchr(line,':'); if(!p1) continue; char *p2=strchr(p1+1,':'),*p3=p2?strchr(p2+1,':'):0,*p4=p3?strrchr(line,':'):0;
        if(!p4||p4==p3) die("list of frontier states: bad line");
        if(atoi(line)!=n||n>=MAXF) die("list of frontier states: numbers not in order");
        int k=0; for(char*q=p1+1;q<p2;q++) if(*q!=' '){ if(k>=W) die("list: too many labels"); fkey[n][k++]=*q; } if(k!=W) die("list: label count"); fkey[n][W]=0;
        foff[n]=strtoull(p2+1,0,10); *p4=0; fch[n]=strdup(p3+1); fsp[n]=atoi(p4+1); n++; }
    fclose(F);
    for(int r=0;r<nraw;r++) id[r]=-1; int nlive=0;
    for(int r=0;r<nraw;r++) if(alive[r]&&reach[r]){ nlive++; char s[W+2]; keyof(RL[r],s); int hit=-1;
        for(int i=0;i<n;i++) if(!strcmp(s,fkey[i])){ if(hit>=0) die("list: a label string occurs twice"); hit=i; }
        if(hit<0) die("a live frontier state of this program is not in the list"); id[r]=hit; }
    if(nlive!=n) die("the list has a frontier state that this program does not have");
    NF=n;
    for(int r=0;r<nraw;r++) if(id[r]>=0){ int f=id[r]; memcpy(LAB[f],RL[r],W+2); nch[f]=0;
        for(int c=0;c<rnch[r];c++) if(id[rch[r][c].nx]>=0){ if(nch[f]>=MAXC) die("too many choices"); chs[f][nch[f]]=rch[r][c]; chs[f][nch[f]].nx=id[rch[r][c].nx]; nch[f]++; }
        sp[f]=(rsp[r]>=0)? id[rsp[r]] : -1; }
    /* compare the choices and the spur states with the list */
    for(int f=0;f<NF;f++){ int cnt=0; char *tok=strtok(fch[f]," \t\n");
        while(tok){ char *gt=strchr(tok,'>'); if(!gt) die("list: bad choice"); int nx=atoi(gt+1), e0=-1,e1=-1,ne=0;
            if(tok[0]!='-'){ e0=atoi(tok); ne=1; char*pl=strchr(tok,'+'); if(pl&&pl<gt){ e1=atoi(pl+1); ne=2; } }
            int hit=0; for(int c=0;c<nch[f];c++){ CH*q=&chs[f][c]; if(q->ne!=ne) continue; if(ne>=1&&q->ed[0]!=e0) continue; if(ne==2&&q->ed[1]!=e1) continue;
                if(q->nx!=nx) die("a choice leads to another frontier state than in the list"); hit=1; }
            if(!hit) die("the list has a choice that this program does not allow"); cnt++; tok=strtok(0," \t\n"); }
        if(cnt!=nch[f]) die("this program allows a choice that the list does not have");
        if(sp[f]!=fsp[f]) die("spur state differs from the list"); }
    { const char*s0=fkey[0]; for(int k=0;k<W-1;k++) if(s0[k]!='I') die("state 0 of the list is not the start state"); if(s0[W-1]!='M') die("state 0 of the list is not the start state"); }
    /* class numbers (CERT.md section 3) */
    off[0]=0;
    for(int f=0;f<NF;f++){ if(LAB[f][1]==0) die("position 1 closed");
        js[f]=1; for(int k=2;k<=W;k++) if(LAB[f][k]!=0) js[f]=k;
        for(int k=0;k<=W+1;k++) wy[f][k]=0; for(int k=0;k<=W;k++) wg[f][k]=0;
        uint64_t w=2; wy[f][1]=w; w*=NY/2;
        for(int k=1;k<W;k++){ if(k<js[f]){ wg[f][k]=w; w*=NG; } if(LAB[f][k+1]!=0){ wy[f][k+1]=w; w*=NY; } }
        bs[f]=w; off[f+1]=off[f]+w; }
    NS=off[NF];
    if(NG==6&&NY==10){ for(int f=0;f<NF;f++) if(off[f]!=foff[f]) die("first class number of a frontier state differs from the list"); if(ftot&&ftot!=NS) die("number of stored classes differs from the list"); }
    /* what is read is stored (CERT.md 4.1) */
    for(int f=0;f<NF;f++) for(int v=0;v<2;v++){ int F=v? sp[f] : f; if(F<0) continue;
        if(v && !(wy[f][1]&&wy[f][2]&&js[f]>=2)) die("4.1: the spur row reads a cell that is not stored");
        for(int c=0;c<nch[F];c++){ CH*q=&chs[F][c];
            for(int e=0;e<q->ne;e++){ int i=q->ed[e]; if(js[f]!=W||LAB[f][W]==0) die("4.1: an edge, but position 5 is closed");
                if(i>=1 && LAB[f][i]==0) die("4.1: edge to a closed position"); }
            int n=q->nx; for(int k=2;k<=W;k++) if(wy[n][k] && !wy[f][k-1]) die("4.1: next class reads a height that is not stored");
            for(int k=2;k<W;k++) if(wg[n][k] && !wg[f][k-1]) die("4.1: next class reads a spacing that is not stored"); } }
}
static inline uint64_t code(int f,const int*y,const int*g,int l){     /* y[1] < NY/2 */
    uint64_t v=off[f]+l; for(int k=1;k<=W;k++) v+=wy[f][k]*y[k]; for(int k=1;k<W;k++) v+=wg[f][k]*g[k]; return v; }
static void decode(uint64_t idx,int*pf,int*y,int*g,int*l){
    int f; { int lo=0,hi=NF-1; while(lo<hi){ int m=(lo+hi+1)/2; if(off[m]<=idx) lo=m; else hi=m-1; } f=lo; }
    uint64_t v=idx-off[f]; for(int k=1;k<=W;k++) y[k]=0; for(int k=1;k<W;k++) g[k]=0;
    *l=v&1; v>>=1; y[1]=v%(NY/2); v/=NY/2;
    for(int k=1;k<W;k++){ if(k<js[f]){ g[k]=v%NG; v/=NG; } if(LAB[f][k+1]!=0){ y[k+1]=v%NY; v/=NY; } }
    if(v) die("decode"); *pf=f;
}
/* ---------------- the set and the table (CERT.md section 7) ---------------- */
static uint64_t *BM=0,*RK=0, NA, NWORDS; static float *Vf=0; static double *Vd=0;
static inline int inset(uint64_t i){ return (BM[i>>6]>>(i&63))&1; }
static inline uint64_t rnk(uint64_t i){ uint64_t w=i>>6, b=w>>3, r=RK[b]; for(uint64_t k=b<<3;k<w;k++) r+=__builtin_popcountll(BM[k]);
    return r+__builtin_popcountll(BM[w]&((1ULL<<(i&63))-1)); }
static void build_rank(void){ uint64_t nb=NWORDS/8; free(RK); RK=malloc(8*(nb+1)); uint64_t c=0;
    for(uint64_t w=0;w<NWORDS;w++){ if((w&7)==0) RK[w>>3]=c; c+=__builtin_popcountll(BM[w]); } NA=c; }
static uint64_t mix(uint64_t x){ x+=0x9E3779B97F4A7C15ULL; x=(x^(x>>30))*0xBF58476D1CE4E5B9ULL; x=(x^(x>>27))*0x94D049BB133111EBULL; return x^(x>>31); }
static uint64_t HSET=0,HTAB=0;
static void alloc_set(void){ NWORDS=8*((NS+511)/512); if(posix_memalign((void**)&BM,64,8*NWORDS+64)) die("memory"); memset(BM,0,8*NWORDS+64); }
static void load_set(const char*fn){
    alloc_set();
    if(!strcmp(fn,"full")){ for(uint64_t i=0;i<NS;i++) BM[i>>6]|=1ULL<<(i&63); build_rank(); return; }
    FILE*F=fopen(fn,"rb"); if(!F) die("cannot open the set file"); uint64_t h[4];
    if(fread(h,8,4,F)!=4) die("set file: no header");
    if(h[0]!=MAGIC) die("set file: wrong first word"); if(h[1]!=W) die("set file: wrong window");
    if(h[2]!=NS) die("set file: the number of classes is not that of these parameters"); if(h[3]!=NWORDS) die("set file: wrong number of words");
    if(fread(BM,8,NWORDS,F)!=NWORDS) die("set file too short"); if(fgetc(F)!=EOF) die("set file too long"); fclose(F);
    for(uint64_t i=NS;i<64*NWORDS;i++) if(inset(i)) die("set file: a bit beyond the last class is set");
    build_rank(); uint64_t hh=0;
    #pragma omp parallel for reduction(+:hh) schedule(static)
    for(uint64_t w=0;w<NWORDS;w++) hh+=mix(BM[w]^mix(w));
    HSET=hh;
}
static void save_files(const char*pre){ char fn[1024]; uint64_t h[4]={MAGIC,W,NS,NWORDS};
    snprintf(fn,sizeof fn,"%s.set",pre); FILE*F=fopen(fn,"wb"); if(!F||fwrite(h,8,4,F)!=4||fwrite(BM,8,NWORDS,F)!=NWORDS) die("cannot write the set"); fclose(F);
    if(!Vd&&!Vf) return;
    snprintf(fn,sizeof fn,"%s.tab",pre); F=fopen(fn,"wb"); h[3]=NA; if(!F||fwrite(h,8,4,F)!=4) die("cannot write the table");
    for(uint64_t i=0;i<NA;i++){ float t= Vd? (float)Vd[i] : Vf[i]; if(Vd&&t<0) t=0; if(fwrite(&t,4,1,F)!=1) die("write"); } fclose(F);
}
static void load_table(void){
    if(!TABF) die("TABLE=file is needed"); FILE*F=fopen(TABF,"rb"); if(!F) die("cannot open the table"); uint64_t h[4];
    if(fread(h,8,4,F)!=4) die("table file: no header");
    if(h[0]!=MAGIC) die("table file: wrong first word"); if(h[1]!=W) die("table file: wrong window");
    if(h[2]!=NS) die("table file: the number of classes is not that of these parameters");
    if(h[3]!=NA) die("the number of table entries is not the number of classes of the set");
    Vf=malloc(4*NA+64); if(!Vf) die("memory"); if(fread(Vf,4,NA,F)!=NA) die("table file too short"); if(fgetc(F)!=EOF) die("table file too long"); fclose(F);
    uint64_t bad=0,hh=0;
    #pragma omp parallel for reduction(+:bad,hh) schedule(static)
    for(uint64_t i=0;i<NA;i++){ if(!(Vf[i]>=0&&Vf[i]<=3e38f)) bad++; uint32_t u; memcpy(&u,&Vf[i],4); hh+=mix(u^mix(i)); }
    HTAB=hh;
    printf("(T1) table: %llu entries, negative or not finite: %llu\n",(unsigned long long)NA,(unsigned long long)bad);
    if(bad){ char m[128]; snprintf(m,sizeof m,"%llu table entries are negative or not finite",(unsigned long long)bad); die(m); }
}
/* ---------------- class data ---------------- */
static I Ih; static double hh;
static I iint(double x){ if(x!=floor(x)||fabs(x)>9e15) die("iint"); return ip(x); }
static I imx(I a,I b){ I r={fmax(a.lo,b.lo),fmax(a.hi,b.hi)}; return r; }
static I imn(I a,I b){ I r={fmin(a.lo,b.lo),fmin(a.hi,b.hi)}; return r; }
static I ilogneg(I t){                          /* encloses -ln t for t inside (0,1] */
    if(!(t.lo>0)||!(t.hi<=1)) die("ilogneg: argument outside (0,1]");
    double c, y, st; I r;
    c=-log(t.hi); if(c<0) c=0; y=c; st=c*1e-16+1e-300;       /* lower end: exp(-y) >= t.hi proves y <= -ln t.hi */
    for(int it=0;;it++){ if(y<=0){ y=0; break; } I e=iexpneg_pt(y); if(e.lo>=t.hi) break; y=c-st; st*=2; if(it>200) die("ilogneg lo"); }
    r.lo=y;
    c=-log(t.lo); if(c<0) c=0; y=c; st=c*1e-16+1e-300;       /* upper end: exp(-y) <= t.lo proves y >= -ln t.lo */
    for(int it=0;;it++){ I e=iexpneg_pt(y); if(e.hi<=t.lo) break; y=c+st; st*=2; if(it>200) die("ilogneg hi"); }
    r.hi=y; return r;
}
static I qcell(int a,int n){ if(a==0) return ip(0.0); return ilogneg(idiv(iint(n-a),iint(n))); }   /* q(a,n) = -log(1 - a/n) */
typedef struct { I mu, s2, om, q; } CELL;      /* mean and variance (as lengths), conditional probability, lower end */
/* cell of the exponential law between the survival values sn/sd > tn/sd (tn = 0: unbounded); om = (sn - tn)/pn */
static CELL cellmom(double sn,double tn,double sd,double pn){
    CELL c; I s=idiv(iint(sn),iint(sd)); I ql= sn==sd? ip(0.0) : ilogneg(s);
    I one=ip(1.0), muh, s2h;
    if(tn==0){ muh=iadd(ql,one); s2h=one; }
    else { I t=idiv(iint(tn),iint(sn)); I L=ilogneg(t); I rho=idiv(t,isub(one,t));
        muh=iadd(ql,isub(one,imul(L,rho))); s2h=isub(one,imul(isqr(L),imul(rho,iadd(one,rho)))); }
    c.mu=idiv(muh,Ih); c.s2=idiv(s2h,isqr(Ih)); if(c.s2.lo<0) c.s2.lo=0; c.q=idiv(ql,Ih);
    c.om=idiv(isub(iint(sn),iint(tn)),iint(pn)); return c;
}
static inline double up_sqrt(double x){ return nextafter(sqrt(x),INFINITY); }

/* ---------------- cost bounds: tables KAP[k], k = number of spacings of the edge ----------------
   index ((t*NGL + gl)*ND + d): t = the k-1 stored spacing cells (the one next to the leaving spacing is the highest
   digit), gl = cell of the leaving spacing in G(NGL), d = (cell of the newer height)*LY - (cell of the leaving
   height in H(NYL)) + NYL - 1 */
static double *KAP[W+1]; static uint64_t NGP[W+2];
/* --- mesh bound (CERT.md 5.1, Lemma M) --- */
typedef struct { long k0; int n, last; double *w; } MLAW;
/* enclosures of int_al^be t e^{-t} dt and int_al^be e^{-t} dt for 0 <= al, be <= 1/2 (series of the exponential,
   remainder below be^(m+2)/m! summed geometrically) */
static void psi(I al,I be,I*pt,I*p1){
    I st=ip(0.0), s1=ip(0.0), pa=al, pb=be, fact=ip(1.0);       /* pa = al^(m+1), pb = be^(m+1) */
    int M=10;
    for(int m=0;m<=M;m++){ if(m>=1) fact=imul(fact,ip((double)m));
        I d1=idiv(isub(pb,pa),imul(fact,ip((double)(m+1))));          /* (be^(m+1) - al^(m+1)) / (m! (m+1)) */
        I pa2=imul(pa,al), pb2=imul(pb,be);
        I dt=idiv(isub(pb2,pa2),imul(fact,ip((double)(m+2))));        /* (be^(m+2) - al^(m+2)) / (m! (m+2)) */
        if(m&1){ s1=isub(s1,d1); st=isub(st,dt); } else { s1=iadd(s1,d1); st=iadd(st,dt); }
        pa=pa2; pb=pb2; }
    /* tail: sum over m > M of x^(m+1)/m! <= 2 x^(M+2)/(M+1)! for x <= 1/2, with x = max(al, be) */
    double x=fmax(fmax(al.hi,be.hi),0.0); if(x>0.5) die("psi: argument above 1/2");
    double R=x; for(int i=0;i<M+1;i++) R=up_mul(R,x); double f=1; for(int i=2;i<=M+1;i++) f*=i; R=up_mul(2.0,up_div(R,f));
    st.lo-=R; st.hi=up_add(st.hi,R); s1.lo-=R; s1.hi=up_add(s1.hi,R); *pt=st; *p1=s1;
}
static MLAW mesh_law(int a,int n){
    MLAW L; I ql=qcell(a,n); L.last=(a==n-1);
    I qh= L.last? iadd(ql,iint(CUT)) : qcell(a+1,n);
    I DU=idiv(ip(1.0),iint(MESH)), nM=imul(iint(n),iint(MESH));
    long k0=(long)floor(ql.lo*MESH), k1=(long)ceil(up_mul(qh.hi,(double)MESH));
    if(a==0) k0=0; if(k1<=k0) k1=k0+1;
    L.k0=k0; L.n=(int)(k1-k0+1); L.w=calloc(L.n,8);
    for(long k=k0;k<k1;k++){ I X=idiv(iint((double)k),iint(MESH));
        I al=imx(isub(ql,X),ip(0.0)), be=imn(isub(qh,X),DU);
        I pt,p1; psi(al,be,&pt,&p1);
        I E=imul(nM,iexpneg(X));
        I whi=imul(E,pt), wlo=imul(E,isub(imul(DU,p1),pt));           /* nodes k+1 and k */
        if(iv_fail) die("interval failure in a mesh law");
        if(whi.hi>0) L.w[k+1-k0]=up_add(L.w[k+1-k0],whi.hi);
        if(wlo.hi>0) L.w[k-k0]=up_add(L.w[k-k0],wlo.hi); }
    if(L.last){ I at=iexpneg(iint(CUT)); L.w[k1-k0]=up_add(L.w[k1-k0],at.hi); }      /* the atom of mass e^-CUT, moved up */
    return L;
}
static MLAW *MLC,*MLL; static double **TD; static long XMAX; static double E20H;
typedef struct { long k0; int n; double *w; } PL;
static void fill_mesh(int k,uint64_t t,int gl,const PL*P,int nlast){
    double add=up_mul((double)nlast,E20H);
    for(int d=0;d<ND;d++){ const double *T=TD[d]+P->k0; double s=0; for(int i=0;i<P->n;i++) s=up_add(s,up_mul(P->w[i],T[i]));
        KAP[k][(t*NGL+gl)*ND+d]=up_add(s,add); }
}
static void rec_mesh(int k,uint64_t t,int gl,const PL*P,int nlast,double**buf){
    fill_mesh(k,t,gl,P,nlast); if(k==W) return;
    for(int c=0;c<NG;c++){ MLAW*m=&MLC[c]; PL Q; Q.k0=P->k0+m->k0; Q.n=P->n+m->n-1; Q.w=buf[k]; if(Q.k0+Q.n-1>XMAX) die("mesh: support too long");
        for(int i=0;i<Q.n;i++) Q.w[i]=0;
        for(int i=0;i<P->n;i++){ double p=P->w[i]; if(p==0) continue; for(int j=0;j<m->n;j++) Q.w[i+j]=up_add(Q.w[i+j],up_mul(p,m->w[j])); }
        rec_mesh(k+1,t*NG+c,gl,&Q,nlast+m->last,buf); }
}
static void build_costs_mesh(void){
    MLC=malloc(sizeof(MLAW)*NG); MLL=malloc(sizeof(MLAW)*NGL); XMAX=0; long mc=0,ml=0;
    for(int a=0;a<NG;a++){ MLC[a]=mesh_law(a,NG); long e=MLC[a].k0+MLC[a].n-1; if(e>mc) mc=e; }
    for(int a=0;a<NGL;a++){ MLL[a]=mesh_law(a,NGL); long e=MLL[a].k0+MLL[a].n-1; if(e>ml) ml=e; }
    XMAX=ml+(W-1)*mc;
    /* law of the height difference in units of st = h/(SMESH*NYL): S on [-SMESH, SMESH*LY], weights num/(6 SMESH^2 LY) */
    int ns=SMESH*(LY+1)+1; double *Qw=malloc(8*ns); long *num=calloc(ns,sizeof(long));
    for(int i=0;i<ns-1;i++){ long s=i-SMESH; long ta= s<0? s+SMESH : (s<(long)SMESH*(LY-1)? SMESH : (long)SMESH*LY-s);
        long s2=s+1; long tb= s2<0? s2+SMESH : (s2<=(long)SMESH*(LY-1)? SMESH : (long)SMESH*LY-s2);
        if(s2<=0) tb=s2+SMESH;
        num[i]+=2*ta+tb; num[i+1]+=ta+2*tb; }
    { long tot=0; for(int i=0;i<ns;i++) tot+=num[i]; if(tot!=6L*SMESH*SMESH*LY) die("law of the height difference: total weight"); }
    for(int i=0;i<ns;i++) Qw[i]=up_div((double)num[i],6.0*SMESH*SMESH*LY);
    I h2=ip(H2); double cx=idiv(ip(1.0),imul(isqr(iint(MESH)),h2)).hi, cv=idiv(h2,isqr(iint((double)SMESH*NYL))).hi;
    E20H=idiv(iexpneg(iint(CUT)),Ih).hi;
    TD=malloc(sizeof(double*)*ND);
    for(int d=0;d<ND;d++) TD[d]=malloc(8*(XMAX+1));
    #pragma omp parallel
    { iv_init();
      #pragma omp for schedule(dynamic,1)
      for(int d=0;d<ND;d++){ long dd=(long)(d-(NYL-1))*SMESH;
        for(long x=0;x<=XMAX;x++){ double xx=up_mul((double)x*(double)x,cx), s=0;
            for(int i=0;i<ns;i++){ if(Qw[i]==0) continue; double v=(double)(dd+i-SMESH); s=up_add(s,up_mul(Qw[i],up_sqrt(up_add(xx,up_mul(v*v,cv))))); }
            TD[d][x]=s; } } }
    #pragma omp parallel
    { iv_init(); double *buf[W+1]; for(int k=0;k<=W;k++) buf[k]=malloc(8*(XMAX+2));
      #pragma omp for schedule(dynamic,1)
      for(int gl=0;gl<NGL;gl++){ PL P; P.k0=MLL[gl].k0; P.n=MLL[gl].n; P.w=MLL[gl].w; rec_mesh(1,0,gl,&P,MLL[gl].last,buf); }
      for(int k=0;k<=W;k++) free(buf[k]); }
    for(int d=0;d<ND;d++) free(TD[d]); free(TD); free(Qw); free(num);
}
/* --- Jensen on sub-cells ([KC2026b] Lemma 6.4) --- */
static double *KJ[W+1];
static double *cmu[W+1][2][256],*cs2[W+1][2][256],*com[W+1][2][256]; static int cn[W+1][2][256];
static void gsum(int k,int depth,const int*cls,double M,double S,double Wt,const double*QH,int nd,double*acc){
    if(depth==k){ double b=up_add(up_mul(M,M),S); for(int d=0;d<nd;d++) acc[d]=up_add(acc[d],up_mul(Wt,up_sqrt(up_add(b,QH[d])))); return; }
    int a=cls[depth], z=(depth==0);
    for(int i=0;i<cn[k][z][a];i++) gsum(k,depth+1,cls,up_add(M,cmu[k][z][a][i]),up_add(S,cs2[k][z][a][i]),up_mul(Wt,com[k][z][a][i]),QH,nd,acc);
}
static void build_costs_jensen(void){
    for(int k=1;k<=W;k++){ int my=SUBY[k]; if(my<1||SUB[k]<1||SUBL[k]<1||TAIL[k]<1||TAILL[k]<1) die("sub-cell numbers must be >= 1");
        for(int z=0;z<2;z++){ int n=z? NGL : NG, m=z? SUBL[k] : SUB[k], T=z? TAILL[k] : TAIL[k]; if(n>256) die("too many cells");
            for(int a=0;a<n;a++){ int ns=(a==n-1)? T : m; cn[k][z][a]=ns; cmu[k][z][a]=malloc(8*ns); cs2[k][z][a]=malloc(8*ns); com[k][z][a]=malloc(8*ns);
                for(int i=0;i<ns;i++){ CELL c;
                    if(a==n-1){ double T3=(double)T*T*T, u=(double)(T-i), v=u-1; c=cellmom(u*u*u,v*v*v,n*T3,T3); }
                    else { double s=(double)(n-a)*m-i; c=cellmom(s,s-1,(double)n*m,(double)m); }
                    if(iv_fail) die("interval failure in the class data");
                    if(!(c.mu.hi>=0&&c.s2.hi>=0&&c.om.hi>0&&c.mu.hi<1e30)) die("bad class data");
                    cmu[k][z][a][i]=c.mu.hi; cs2[k][z][a][i]=c.s2.hi; com[k][z][a][i]=c.om.hi; } } }
        int nd=NYL*my; double *QH=malloc(8*nd);
        I ws=idiv(Ih,iint((double)NYL*my)); I ws2=isqr(ws); double sixth=up_div(1.0,6.0);
        for(int d=0;d<nd;d++) QH[d]=up_mul(ws2.hi,up_add((double)d*d,sixth));
        uint64_t nt=NGP[k-1]*NGL; KJ[k]=malloc(8*nt*ND); double wuv=up_div(1.0,(double)my*LY*my);
        #pragma omp parallel
        { iv_init(); double *acc=malloc(8*nd);
          #pragma omp for schedule(dynamic,1)
          for(uint64_t x=0;x<nt;x++){ int cls[W+1]; uint64_t t=x/NGL; cls[0]=(int)(x%NGL); for(int j=k-1;j>=1;j--){ cls[j]=t%NG; t/=NG; }
            /* the sum is symmetric in the stored cells: compute it for the sorted tuple only */
            int sorted=1; for(int j=2;j<k;j++) if(cls[j]<cls[j-1]) sorted=0;
            if(!sorted) continue;
            for(int d=0;d<nd;d++) acc[d]=0; gsum(k,0,cls,0,0,1.0,QH,nd,acc);
            for(int d=0;d<ND;d++){ long dd=(long)(d-(NYL-1))*my; double s=0;
                for(int u=0;u<LY*my;u++) for(int v=0;v<my;v++){ long z=dd+u-v; if(z<0) z=-z; if(z>=nd) die("height sub-cell index"); s=up_add(s,acc[z]); }
                double r=up_mul(s,wuv); if(!(r>=0&&r<1e30)) die("bad cost bound"); KJ[k][x*ND+d]=r; } }
          free(acc); }
        for(uint64_t x=0;x<nt;x++){ int cls[W+1]; uint64_t t=x/NGL; int gl=(int)(x%NGL); for(int j=k-1;j>=1;j--){ cls[j]=t%NG; t/=NG; }
            int sorted=1; for(int j=2;j<k;j++) if(cls[j]<cls[j-1]) sorted=0; if(sorted) continue;
            for(int i=1;i<k;i++) for(int j=i+1;j<k;j++) if(cls[j]<cls[i]){ int z=cls[i]; cls[i]=cls[j]; cls[j]=z; }
            uint64_t s=0; for(int j=1;j<k;j++) s=s*NG+cls[j]; memcpy(KJ[k]+x*ND,KJ[k]+(s*NGL+gl)*ND,8*ND); }
        free(QH);
    }
}
static void build_costs(void){
    NGP[0]=1; for(int k=1;k<=W+1;k++) NGP[k]=NGP[k-1]*NG;
    for(int k=1;k<=W;k++){ KAP[k]=malloc(8*NGP[k-1]*NGL*ND); if(!KAP[k]) die("memory"); }
    if(COST!=1) build_costs_mesh();
    if(COST>=1){ build_costs_jensen();
        for(int k=1;k<=W;k++){ uint64_t n=NGP[k-1]*NGL*ND, less=0, imx_=0; double mxr=0,mnr=INFINITY,mxd=-INFINITY,mnd=INFINITY;
            for(uint64_t i=0;i<n;i++){ double j=KJ[k][i];
                if(COST==2){ double r=j/KAP[k][i], d=j-KAP[k][i]; if(r>mxr) mxr=r; if(r<mnr) mnr=r; if(d>mxd){ mxd=d; imx_=i; } if(d<mnd) mnd=d; if(j<KAP[k][i]){ KAP[k][i]=j; less++; } } else KAP[k][i]=j; }
            free(KJ[k]);
            if(COST==2) printf("cost bounds, %d spacings: Jensen below mesh at %llu of %llu entries; Jensen/mesh in [%.9f, %.9f], Jensen - mesh in [%.3e, %.3e] (largest at stored cells %llu, leaving cell %d, height difference %d)\n",k,(unsigned long long)less,(unsigned long long)n,mnr,mxr,mnd,mxd,
                (unsigned long long)(imx_/ND/NGL),(int)(imx_/ND%NGL),(int)(imx_%ND)-(NYL-1)); } }
    for(int k=1;k<=W;k++){ uint64_t n=NGP[k-1]*NGL*ND; for(uint64_t i=0;i<n;i++) if(!(KAP[k][i]>=0&&KAP[k][i]<1e30)) die("bad cost bound"); }
}
/* ---------------- spur tables (CERT.md 5.2; [KC2026b] Definition 6.1 (iv), 6.7 (iv)) ---------------- */
static double *SR0,*SR1,*STH,*THD; static int NROW;
static I ipos(I a){ I r={a.lo>0?a.lo:0, a.hi>0?a.hi:0}; return r; }
static I Fformula(double t,double R2){ I T=ip(t),RR=ip(R2); I w=isqrt(isub(RR,isqr(T)));
    return iscale(iadd(imul(T,w),imul(RR,iatan(idiv(T,w)))),0.5); }
static double Fhi(double t,double R2){ if(t<=0) return 0; I d=isub(ip(R2),isqr(ip(t)));
    if(d.lo>0) return Fformula(t,R2).hi; return iscale(imul(IPI,ip(R2)),0.25).hi; }
static double Flo(double t,double R2){ if(t<=0) return 0; I d=isub(ip(R2),isqr(ip(t)));
    if(d.lo>0){ double v=Fformula(t,R2).lo; return v>0?v:0; } if(d.hi<=0) return iscale(imul(IPI,ip(R2)),0.25).lo;
    return Flo(t*(1-1e-9),R2); }
static I area(I x1,I x2,I y1,I y2,I r2){     /* area of {(x,y) in [x1,x2]x[y1,y2]: x^2+y^2 <= r2} */
    I z={0,0}; if(isub(r2,iadd(isqr(x1),isqr(y1))).hi<=0) return z;
    if(!(r2.lo>0)) die("spur area: r^2 not enclosed in (0,inf)");
    I um=imn(imx(isqrt(ipos(isub(r2,isqr(y2)))),x1),x2), up=imn(imx(isqrt(ipos(isub(r2,isqr(y1)))),x1),x2);
    I Fp={Flo(up.lo,r2.lo),Fhi(up.hi,r2.hi)}, Fm={Flo(um.lo,r2.lo),Fhi(um.hi,r2.hi)};
    I A=iadd(imul(isub(um,x1),isub(y2,y1)), isub(isub(Fp,Fm),imul(y1,isub(up,um))));
    I full=imul(isub(x2,x1),isub(y2,y1)); if(A.lo<0) A.lo=0; if(A.hi<0) A.hi=0; if(A.hi>full.hi) A.hi=full.hi; if(A.lo>A.hi) A.lo=A.hi;
    return A;
}
static inline int dirc(int b){ return b<KE? -1 : (b>=NY-KE? 1 : 0); }
static void build_spurs(void){
    NROW=KE*(NG+NG*NG); uint64_t n=(uint64_t)NROW*(NTH+1);
    SR0=malloc(8*n); SR1=malloc(8*n); STH=malloc(8*n); THD=malloc(8*(NTH+2));
    I *th=malloc(sizeof(I)*(NTH+2)); CELL *cc=malloc(sizeof(CELL)*NG);
    for(int j=0;j<=NTH;j++){ th[j]=idiv(iint((double)(C0N*STD+j*STN*C0D)),iint((double)(C0D*STD))); THD[j]=th[j].lo; }
    for(int a=0;a<NG;a++) cc[a]=cellmom((double)(NG-a),(double)(NG-a-1),(double)NG,1.0);
    I cw=idiv(Ih,iint((double)NY)); I tau2=idiv(isqr(cw),ip(12.0));
    for(int row=0;row<NROW;row++){ int e,g1,a2=0,ob;
        if(row<NG*KE){ e=0; g1=row/KE; ob=row%KE; } else { int r=row-NG*KE; e=1; ob=r%KE; r/=KE; a2=r%NG; g1=r/NG; }
        I o=imul(cw,idiv(iint(2.0*ob+1),ip(2.0)));
        I Rprev=ip(0.0), Th=ip(0.0);
        SR0[(uint64_t)row*(NTH+1)]=1.0; SR1[(uint64_t)row*(NTH+1)]=0.0; STH[(uint64_t)row*(NTH+1)]=0.0;
        for(int J=1;J<=NTH;J++){ I q4=iscale(isqr(th[J]),0.25), A=ip(0.0);
            for(int p=0;p<=e;p++){ I mp=p? cc[g1].mu : ip(0.0), vp=p? cc[g1].s2 : ip(0.0); int ap=p? a2 : g1;
                I r2=isub(isub(q4,vp),tau2); I wq=cc[ap].q; if(wq.lo<0) wq.lo=0;
                if(ap==0) continue;                                   /* lower end 0: the piece is empty */
                A=iadd(A,area(mp,iadd(mp,wq),o,iadd(o,Ih),r2)); }
            if(A.lo<0) A.lo=0;
            I E=iexpneg(A); if(E.hi>1) E.hi=1; I R=isub(ip(1.0),E); if(R.lo<0) R.lo=0;
            Th=iadd(Th,imul(isub(R,Rprev),th[J])); Rprev=R;
            if(iv_fail) die("interval failure in the spur tables");
            uint64_t x=(uint64_t)row*(NTH+1)+J; SR0[x]=E.hi; SR1[x]=R.hi; STH[x]=Th.hi>0?Th.hi:0;
            if(!(SR0[x]>=0&&SR0[x]<=1&&SR1[x]>=0&&SR1[x]<=1.0000001&&STH[x]>=0&&STH[x]<1e30)) die("bad spur table entry"); }
    }
    free(th); free(cc);
}
/* ---------------- the left side at one class ---------------- */
typedef struct { uint64_t nx[2*MAXLAM*MAXBLK]; int n; } OUTL;
static inline void fetch(uint64_t base,int n,double*v,unsigned char*ok){
    uint64_t r=rnk(base);
    for(int k=0;k<n;k++){ uint64_t i=base+k; if(inset(i)){ v[k]= Vd? Vd[r] : Vf? (double)Vf[r] : 0.0; r++; ok[k]=1; } else { v[k]=0; ok[k]=0; } }
}
/* mean over the outcomes of the selected bracket at the class (f, y, g, beta), y[1] < NY/2.
   up=1: every operation rounded upward. *bad=1: an outcome without an allowed choice inside the set (T3). */
static inline __attribute__((always_inline)) double evalcl(int f,const int*y,const int*g,int beta,const int up,int*bad,OUTL*out){
    int open=(LAB[f][W]!=0), nl=open? NLAM : 1, r=beta;
    double ec[W][MAXLAM]; uint64_t T3=0;
    if(open) for(int j=W-1;j>=1;j--){ if(j<=W-2) T3=T3*NG+g[j];
        for(int lam=0;lam<nl;lam++){ int ly=lam/LG, lg=lam%LG;
            ec[j][lam]=KAP[W-j][(T3*NGL+g[W-1]*LG+lg)*ND+(y[j]*LY-(y[W]*LY+ly)+NYL-1)]; } }
    int f1=sp[f], d2=dirc(y[DPOS]), spur=SPUR && f1>=0 && d2!=0, e=0, ob=0;
    if(spur){ e=(dirc(y[DPOS-1])!=d2); ob=d2<0? y[DPOS] : NY-1-y[DPOS]; }
    int n0=nch[f], n1=spur? nch[f1] : 0, h0[MAXC],h1[MAXC],wa0[MAXC],wa1[MAXC];
    double co0[MAXC][MAXLAM],co1[MAXC][MAXLAM]; uint64_t B0[MAXC],B1[MAXC];
    double vv0[MAXC][MAXBLK],vv1[MAXC][MAXBLK]; unsigned char ok0a[MAXC][MAXBLK],ok1a[MAXC][MAXBLK];
    for(int v=0;v<2;v++){ int F=v? f1 : f, n=v? n1 : n0;
        for(int c=0;c<n;c++){ CH*q=&chs[F][c]; int nx=q->nx, hz=0;
            uint64_t b=off[nx]; for(int k=1;k<W;k++) b+=wy[nx][k+1]*(uint64_t)(r? NY-1-y[k] : y[k]); for(int k=1;k<W-1;k++) b+=wg[nx][k+1]*(uint64_t)g[k];
            int wa=(wg[nx][1]!=0), blk=wa? NG*NY : NY;
            if(v){ B1[c]=b; wa1[c]=wa; fetch(b,blk,vv1[c],ok1a[c]); } else { B0[c]=b; wa0[c]=wa; fetch(b,blk,vv0[c],ok0a[c]); }
            for(int lam=0;lam<nl;lam++){ double cs=0; for(int z=0;z<q->ne;z++){ if(q->ed[z]==0){ hz=1; continue; } cs= up? up_add(cs,ec[q->ed[z]][lam]) : cs+ec[q->ed[z]][lam]; }
                if(v) co1[c][lam]=cs; else co0[c][lam]=cs; }
            if(v) h1[c]=hz; else h0[c]=hz; } }
    double sum=0; if(out) out->n=0;
    for(int a=0;a<NG;a++){
        uint64_t row=0; if(spur) row=(uint64_t)(e? NG*KE+(g[1]*NG+a)*KE+ob : g[1]*KE+ob)*(NTH+1);
        for(int bb=0;bb<NY/2;bb++){ int b=beta*(NY/2)+bb, t=r? NY-1-b : b;
            double e0l[MAXLAM]; if(open) for(int lam=0;lam<nl;lam++){ int ly=lam/LG, lg=lam%LG;
                e0l[lam]=KAP[W][((T3*NG+a)*NGL+g[W-1]*LG+lg)*ND+(b*LY-(y[W]*LY+ly)+NYL-1)]; }
            for(int br=0;br<2;br++){
                double v0[MAXC],v1[MAXC]; int k0[MAXC],k1[MAXC],o0[MAXC],o1[MAXC];
                for(int c=0;c<n0;c++){ int k=(wa0[c]? a*NY : 0)+2*t+br; k0[c]=k; o0[c]=ok0a[c][k]; v0[c]=vv0[c][k]; }
                for(int c=0;c<n1;c++){ int k=(wa1[c]? a*NY : 0)+2*t+br; k1[c]=k; o1[c]=ok1a[c][k]; v1[c]=vv1[c][k]; }
                if(SELFCHK){      /* the next class from its definition: shift, then the mirror image if the new height is in the upper half */
                    int bp=r? 1-br : br, my[W+2], mg[W+1], mb=bp; my[1]=b; for(int k=1;k<W;k++) my[k+1]=y[k]; mg[1]=a; for(int k=1;k<W-1;k++) mg[k+1]=g[k];
                    if(2*b>=NY){ for(int k=1;k<=W;k++) my[k]=NY-1-my[k]; mb=1-bp; }
                    for(int c=0;c<n0;c++) if(B0[c]+k0[c]!=code(chs[f][c].nx,my,mg,mb)) die("number of a next class");
                    for(int c=0;c<n1;c++) if(B1[c]+k1[c]!=code(chs[f1][c].nx,my,mg,mb)) die("number of a next class (spur)"); }
                for(int lam=0;lam<nl;lam++){
                    double e0=open? e0l[lam] : 0, t0=INFINITY, t1=INFINITY; int a0=-1,a1=-1;
                    for(int c=0;c<n0;c++) if(o0[c]){ double cs=co0[c][lam]; if(h0[c]) cs= up? up_add(cs,e0) : cs+e0;
                        double tt= up? up_add(cs,v0[c]) : cs+v0[c]; if(tt<t0){ t0=tt; a0=c; } }
                    if(a0<0){ *bad=1; return 0; }
                    double term=t0; int sel=0;
                    if(spur){ for(int c=0;c<n1;c++) if(o1[c]){ double cs=co1[c][lam]; if(h1[c]) cs= up? up_add(cs,e0) : cs+e0;
                            double tt= up? up_add(cs,v1[c]) : cs+v1[c]; if(tt<t1){ t1=tt; a1=c; } }
                        if(a1>=0){ double df=t0-t1; int J=0;
                            if(df>THD[1]){ double rr=(df-THD[0])/(THD[1]-THD[0]); J= rr>=NTH? NTH : (int)rr; if(J<1) J=1;
                                while(J<NTH && THD[J+1]<df) J++; while(J>=1 && !(THD[J]<df)) J--; }
                            if(J>=1){ double r0=SR0[row+J],r1=SR1[row+J],th=STH[row+J];
                                double ts= up? up_add(up_add(up_mul(r0,t0),up_mul(r1,t1)),th) : r0*t0+r1*t1+th;
                                if(ts<t0){ term=ts; sel=1; } } } }
                    sum= up? up_add(sum,term) : sum+term;
                    if(out){ out->nx[out->n++]=B0[a0]+k0[a0]; if(sel) out->nx[out->n++]=B1[a1]+k1[a1]; }
                } } } }
    double nout=(double)NG*NY*nl;
    return up? up_div(sum,nout) : sum/nout;
}
static double eval_up(int f,const int*y,const int*g,int l,int*bad){ return evalcl(f,y,g,l,1,bad,0); }
static double eval_fl(int f,const int*y,const int*g,int l,int*bad,OUTL*o){ return evalcl(f,y,g,l,0,bad,o); }
static void prclass(uint64_t i){ int f,y[W+2],g[W+1],l; decode(i,&f,y,g,&l); char s[W+2]; keyof(LAB[f],s);
    fprintf(stderr,"class %llu: frontier %d (%s)  y =",(unsigned long long)i,f,s); for(int k=1;k<=W;k++) fprintf(stderr," %d",y[k]);
    fprintf(stderr,"  g ="); for(int k=1;k<W;k++) fprintf(stderr," %d",g[k]); fprintf(stderr,"  bit %d\n",l); }

/* ---------------- modes ---------------- */
static void params_line(char*s,size_t n){ snprintf(s,n,"tcert 2: window %d, %d x %d, leaving %d x %d, h2 %.17g, bands %d, thresholds %ld/%ld + j %ld/%ld (j <= %d), cost %s mesh %d/%d cut %d",
    W,NG,NY,NGL,NYL,H2,KE,C0N,C0D,STN,STD,NTH,COST==0?"M":COST==1?"J":"MIN",MESH,SMESH,CUT);
    if(COST){ size_t l=strlen(s); const int*L[5]={SUB,TAIL,SUBL,TAILL,SUBY};      /* the sub-cells of the Jensen bound belong to the parameters */
        for(int q=0;q<5&&l<n;q++){ l+=snprintf(s+l,n-l,q?" /":", sub-cells"); for(int k=1;k<=W&&l<n;k++) l+=snprintf(s+l,n-l," %d",L[q][k]); }
        if(l>=n) die("parameter line too long"); } }
/* number of classes of the set in part p (the words w0 <= w < w1 of the set) */
static uint64_t words_before(uint64_t w){ return w>=NWORDS? NA : rnk(w<<6); }
static uint64_t part_count(int p){ uint64_t w0=(uint64_t)((__uint128_t)NWORDS*p/PARTS), w1=(uint64_t)((__uint128_t)NWORDS*(p+1)/PARTS); return words_before(w1)-words_before(w0); }
static void mode_check(void){
    load_table();
    /* (T2) */
    { uint64_t miss=0; for(uint64_t i=off[0];i<off[1];i++) if(!inset(i)) miss++;
      printf("(T2) classes of the start frontier state: %llu, not in the set: %llu\n",(unsigned long long)bs[0],(unsigned long long)miss);
      if(miss){ char m[128]; snprintf(m,sizeof m,"%llu classes of the start frontier state are not in the set",(unsigned long long)miss); die(m); } }
    char head[900],pl[700]; params_line(pl,sizeof pl);
    snprintf(head,sizeof head,"%s; classes %llu, in the set %llu, parts %d, files %016llx %016llx",pl,(unsigned long long)NS,(unsigned long long)NA,PARTS,(unsigned long long)HSET,(unsigned long long)HTAB);
    double *pmax=malloc(8*PARTS),*pmin=malloc(8*PARTS); uint64_t *pcnt=calloc(PARTS,8); char *done=calloc(PARTS,1);
    /* progress file: first line = parameters and files; then one line per finished part, which ends with the word
       "end". Only whole lines count. A last line without line end (the machine stopped while writing) is removed and
       its part is done again; any other line that is not exactly a part line, a part twice, a count that is not the
       count of the set in that part, or a value that is not a number stops the program. */
    if(PROG){ FILE*F=fopen(PROG,"r"); if(F){ static char line[2048],again[2048]; long good,cut=-1;
            if(!fgets(line,sizeof line,F)||!strchr(line,'\n')) die("progress file: the first line is not whole (remove the file)");
            line[strcspn(line,"\n")]=0; if(strcmp(line,head)) die("the progress file belongs to other parameters or files");
            good=ftell(F); if(good<0) die("progress file: cannot be read");
            while(fgets(line,sizeof line,F)){
                if(!strchr(line,'\n')){ if(fgetc(F)!=EOF) die("progress file: a line is too long"); cut=good; break; }
                int p=-1,n=0; unsigned long long c=0; double a=0,b=0;
                if(sscanf(line,"part %d classes %llu least %la largest %la end%n",&p,&c,&a,&b,&n)!=4||n<=0||line[n]!='\n'||line[n+1]) die("progress file: a line is not a part line");
                snprintf(again,sizeof again,"part %d classes %llu least %a largest %a end\n",p,c,a,b); if(strcmp(line,again)) die("progress file: a line is not a part line as this program writes it");
                if(p<0||p>=PARTS) die("progress file: bad part"); if(done[p]) die("progress file: a part is there twice");
                if(c!=part_count(p)) die("progress file: the count of a part is not the count of the set in that part");
                if(c? !(a>-1e30&&a<=b&&b<1e30) : !(a==INFINITY&&b==-INFINITY)) die("progress file: a value is not a number or out of range");
                done[p]=1; pcnt[p]=c; pmin[p]=a; pmax[p]=b; good=ftell(F); if(good<0) die("progress file: cannot be read"); }
            if(ferror(F)) die("progress file: cannot be read"); fclose(F);
            if(cut>=0){ if(truncate(PROG,cut)) die("progress file: the last line is not whole and cannot be removed");
                printf("progress file: the last line was not whole (no line end); it is removed and its part is done again\n"); } }
        else { F=fopen(PROG,"w"); if(!F||fprintf(F,"%s\n",head)<0||fflush(F)||fsync(fileno(F))||fclose(F)) die("cannot write the progress file"); } }
    printf("%s\n",head); fflush(stdout);
    double t0=omp_get_wtime(); int g_bad=0; uint64_t badcl=0;
    for(int p=0;p<PARTS;p++){ if(done[p]){ printf("part %d: from the progress file\n",p); continue; }
        uint64_t w0=(uint64_t)((__uint128_t)NWORDS*p/PARTS), w1=(uint64_t)((__uint128_t)NWORDS*(p+1)/PARTS);
        double gmax=-INFINITY,gmin=INFINITY; uint64_t nst=0, amax=0; int rbad=0;
        #pragma omp parallel reduction(min:gmin) reduction(+:nst) reduction(|:rbad)
        { iv_init(); double lmax=-INFINITY; uint64_t lcl=0;
          #pragma omp for schedule(dynamic,256)
          for(uint64_t w=w0;w<w1;w++){ uint64_t m=BM[w]; if(!m||g_bad) continue; uint64_t rk=rnk(w<<6);
            while(m){ int bp=__builtin_ctzll(m); m&=m-1; uint64_t i=(w<<6)+bp; double vs=(double)Vf[rk++];
                int f,y[W+2],g[W+1],l,b=0; decode(i,&f,y,g,&l); if(code(f,y,g,l)!=i) die("class number");
                double s=eval_up(f,y,g,l,&b);
                if(b){
                    #pragma omp critical
                    { if(!g_bad){ g_bad=1; badcl=i; } }
                    break; }
                double rr=up_add(s,-vs); if(!(rr==rr)||!(rr<1e30)||!(rr>-1e30)) rbad=1;
                if(rr>lmax){ lmax=rr; lcl=i; } if(rr<gmin) gmin=rr; nst++; }
            if(fegetround()!=FE_DOWNWARD) rbad=1; }
          #pragma omp critical
          { if(lmax>gmax||(lmax==gmax&&lcl<amax)){ gmax=lmax; amax=lcl; } } }
        if(g_bad){ fprintf(stderr,"(T3) fails: an outcome has no allowed choice inside the set\n"); prclass(badcl); die("(T3) fails at a class of the set: an outcome has no choice inside the set"); }
        if(rbad) die("undefined value or changed rounding mode in the pass");
        pmax[p]=gmax; pmin[p]=gmin; pcnt[p]=nst; done[p]=1;
        { char lo[64],hi[64]; snprintf(lo,sizeof lo,"%.12f",gmin); fesetround(FE_UPWARD); snprintf(hi,sizeof hi,"%.12f",gmax); fesetround(FE_DOWNWARD);    /* least value rounded downward, largest upward */
          printf("part %d of %d: classes %llu, g(s) in [%s, %s], largest at class %llu, %.0f s\n",p,PARTS,(unsigned long long)nst,lo,hi,(unsigned long long)amax,omp_get_wtime()-t0); fflush(stdout); }
        if(nst!=part_count(p)) die("the classes evaluated in a part are not the classes of the set in that part");
        if(nst? !(gmin>-1e30&&gmin<=gmax&&gmax<1e30) : !(gmin==INFINITY&&gmax==-INFINITY)) die("a value of a part is not a number or out of range");
        if(PROG){ FILE*F=fopen(PROG,"a"); if(!F||fprintf(F,"part %d classes %llu least %a largest %a end\n",p,(unsigned long long)nst,gmin,gmax)<0||fflush(F)||fsync(fileno(F))||fclose(F)) die("cannot write the progress file"); } }
    double gmax=-INFINITY,gmin=INFINITY; uint64_t nst=0;
    for(int p=0;p<PARTS;p++){ if(!done[p]) die("a part is missing"); nst+=pcnt[p];
        if(pcnt[p]){ if(!(pmin[p]>-1e30&&pmin[p]<=pmax[p]&&pmax[p]<1e30)) die("a value of a part is not a number or out of range");   /* not a number never passes */
            if(pmax[p]>gmax) gmax=pmax[p]; if(pmin[p]<gmin) gmin=pmin[p]; } }
    printf("(T3) holds at every class evaluated\n");
    if(nst!=NA){ char m[160]; snprintf(m,sizeof m,"classes evaluated %llu, table entries %llu: the counts differ",(unsigned long long)nst,(unsigned long long)NA); die(m); }
    if(!(gmax==gmax)||!(gmax<1e30)||!(gmax>-1e30)) die("undefined bound");
    char lo[64]; snprintf(lo,sizeof lo,"%.12f",gmin);      /* the least value is printed rounded downward (the mode of the program) */
    fesetround(FE_UPWARD);          /* the decimal digits of the bound are rounded upward; the hexadecimal value is exact */
    if(!(gmin<=gmax)) die("undefined bound");
    printf("CHECKED: all %llu classes of the set; g(s) in [%s, %.12f]; BOUND %.12f (%a); parameters: %s\n",(unsigned long long)nst,lo,gmax,gmax,gmax,head);
    fesetround(FE_DOWNWARD);
}
static void mode_vi(void){          /* floating point, not a bound: makes a table for tests */
    double *A=calloc(NA+1,8),*B=calloc(NA+1,8); Vd=A; int sw; double span=INFINITY,gmx=0,gmn=0; int g_bad=0;
    if(TABF){ load_table(); for(uint64_t i=0;i<NA;i++) A[i]=Vf[i]; free(Vf); Vf=0; }
    double t0=omp_get_wtime();
    for(sw=1;sw<=MAXSW;sw++){ gmx=-INFINITY; gmn=INFINITY; double vmin=INFINITY;
        #pragma omp parallel reduction(max:gmx) reduction(min:gmn) reduction(min:vmin)
        { iv_init();
          #pragma omp for schedule(dynamic,64)
          for(uint64_t w=0;w<NWORDS;w++){ uint64_t m=BM[w]; if(!m) continue; uint64_t rk=rnk(w<<6);
            while(m){ int bp=__builtin_ctzll(m); m&=m-1; uint64_t i=(w<<6)+bp; int f,y[W+2],g[W+1],l,b=0; decode(i,&f,y,g,&l);
                double s=eval_fl(f,y,g,l,&b,0); if(b){ g_bad=1; s=0; }
                double d=s-Vd[rk]; B[rk]=s; rk++; if(d>gmx) gmx=d; if(d<gmn) gmn=d; if(s<vmin) vmin=s; } } }
        if(g_bad){ printf("the set is not closed: no table\n"); exit(3); }
        #pragma omp parallel for schedule(static)
        for(uint64_t r=0;r<NA;r++) B[r]-=vmin;
        double*t=A; A=B; B=t; Vd=A; span=gmx-gmn;
        if(sw%10==0||span<TOL){ printf("sweep %d: left side minus V in [%.10f, %.10f], %.0f s\n",sw,gmn,gmx,omp_get_wtime()-t0); fflush(stdout); }
        if(span<TOL) break; }
    if(OUTF) save_files(OUTF);
    printf("value iteration (not rounded, not a bound): %d sweeps, g in [%.10f, %.10f], %llu entries\n",sw>MAXSW?MAXSW:sw,gmn,gmx,(unsigned long long)NA);
}
/* classes reached from all start classes by the selected rule of the table; writes that set with the table on it */
static void mode_polset(void){
    load_table(); uint64_t *NB; if(posix_memalign((void**)&NB,64,8*NWORDS+64)) die("memory"); memset(NB,0,8*NWORDS+64);
    uint64_t *st=malloc(8*NA+64), top=0, cnt=0; OUTL *o=malloc(sizeof(OUTL)); iv_init();
    for(uint64_t i=off[0];i<off[1];i++){ if(!inset(i)) die("a start class is not in the set"); NB[i>>6]|=1ULL<<(i&63); st[top++]=i; }
    while(top){ uint64_t i=st[--top]; cnt++; int f,y[W+2],g[W+1],l,b=0; decode(i,&f,y,g,&l); eval_fl(f,y,g,l,&b,o);
        if(b) die("the given set is not closed");
        for(int k=0;k<o->n;k++){ uint64_t x=o->nx[k]; if(!((NB[x>>6]>>(x&63))&1)){ NB[x>>6]|=1ULL<<(x&63); st[top++]=x; } } }
    float *nv=malloc(4*cnt+64); uint64_t r=0; for(uint64_t i=0;i<NS;i++) if((NB[i>>6]>>(i&63))&1) nv[r++]=Vf[rnk(i)];
    free(BM); BM=NB; build_rank(); free(Vf); Vf=nv; if(r!=NA) die("polset count");
    if(!OUTF) die("OUT=prefix is needed"); save_files(OUTF);
    printf("classes reached by the selected rule: %llu of %llu stored classes\n",(unsigned long long)NA,(unsigned long long)NS);
}
/* test input: removes from the set every class that some choice reaches at the first outcome of class HOLE */
static void mode_hole(void){
    load_table(); if(!inset(HOLE)) die("HOLE is not in the set"); OUTL *o=malloc(sizeof(OUTL)); iv_init();
    int f,y[W+2],g[W+1],l; decode(HOLE,&f,y,g,&l); int r=l; uint64_t rem=0;
    uint64_t *NB; if(posix_memalign((void**)&NB,64,8*NWORDS+64)) die("memory"); memcpy(NB,BM,8*NWORDS);
    for(int v=0;v<2;v++){ int F=v? sp[f] : f; if(F<0) continue;
        for(int c=0;c<nch[F];c++){ int nx=chs[F][c].nx; uint64_t b=off[nx]; for(int k=1;k<W;k++) b+=wy[nx][k+1]*(uint64_t)(r? NY-1-y[k] : y[k]); for(int k=1;k<W-1;k++) b+=wg[nx][k+1]*(uint64_t)g[k];
            if(v) continue; if((NB[b>>6]>>(b&63))&1){ NB[b>>6]&=~(1ULL<<(b&63)); rem++; } } }
    float *nv=malloc(4*NA+64); uint64_t k=0; for(uint64_t i=0;i<NS;i++) if((NB[i>>6]>>(i&63))&1) nv[k++]=Vf[rnk(i)];
    free(BM); BM=NB; build_rank(); free(Vf); Vf=nv; if(!OUTF) die("OUT=prefix is needed"); save_files(OUTF); (void)o;
    printf("hole at class %llu: %llu classes removed, %llu left\n",(unsigned long long)HOLE,(unsigned long long)rem,(unsigned long long)NA);
}
/* test at full size without a table: random classes of the full set with V = 0; with SELFCHK=1 every next class is
   formed twice. Prints the speed of the evaluation. Not a bound. */
static void mode_selftest(void){
    alloc_set(); for(uint64_t w=0;w<NS/64;w++) BM[w]=~0ULL; for(uint64_t i=NS&~63ULL;i<NS;i++) BM[i>>6]|=1ULL<<(i&63); build_rank();
    if(NA!=NS) die("selftest: rank"); uint64_t n=HOLE? HOLE : 1000000, bad=0; double mx=0, t0=omp_get_wtime();
    #pragma omp parallel reduction(max:mx) reduction(+:bad)
    { iv_init();
      #pragma omp for schedule(dynamic,1024)
      for(uint64_t k=0;k<n;k++){ uint64_t i=mix(k)%NS; if(rnk(i)!=i) bad++; int f,y[W+2],g[W+1],l,b=0; decode(i,&f,y,g,&l); if(code(f,y,g,l)!=i) bad++;
        double s=eval_up(f,y,g,l,&b); if(b||!(s>=0)) bad++; if(s>mx) mx=s; } }
    double dt=omp_get_wtime()-t0;
    printf("selftest: %llu random classes of %llu, failures %llu, largest mean cost %.6f, %.1f s, %.0f classes per second\n",(unsigned long long)n,(unsigned long long)NS,(unsigned long long)bad,mx,dt,n/dt);
    if(bad) die("selftest failed");
}
static void mode_one(void){         /* the value at the class HOLE, with its parts */
    load_table(); if(!inset(HOLE)) die("the class is not in the set"); iv_init();
    int f,y[W+2],g[W+1],l,b=0; decode(HOLE,&f,y,g,&l); prclass(HOLE); double vs=(double)Vf[rnk(HOLE)];
    double s=eval_up(f,y,g,l,&b); if(b) die("(T3) fails at this class"); double fl=eval_fl(f,y,g,l,&b,0);
    printf("class %llu: frontier %d, position 5 %s, spur state %d, outcomes %d\n",(unsigned long long)HOLE,f,LAB[f][W]?"open":"closed",sp[f],NG*NY*(LAB[f][W]?NLAM:1));
    printf("mean of the brackets, rounded upward: %.17g (%a); in plain arithmetic %.17g\n",s,s,fl);
    printf("table entry: %.17g (%a);  g(s) = %.17g (%a)\n",vs,vs,up_add(s,-vs),up_add(s,-vs));
}
static void mode_show(void){        /* cost bounds for the three edges of the table in CERT.md section 8, and some spur entries */
    printf("cost bound, span 1, leaving spacing cell 2, height 3, leaving height 7: %.9f\n",KAP[1][(0*NGL+2)*ND+(3*LY-7+NYL-1)]);
    printf("cost bound, span 1, leaving spacing cell %d (last), height 0, leaving height %d: %.9f\n",NGL-1,NYL-1,KAP[1][(0*NGL+NGL-1)*ND+(0*LY-(NYL-1)+NYL-1)]);
    if(NG>3) printf("cost bound, span 2, stored spacing cell 3, leaving spacing cell 5, height %d, leaving height 0: %.9f\n",NY-1,KAP[2][((uint64_t)3*NGL+5)*ND+((NY-1)*LY-0+NYL-1)]);
    if(SPUR){ int row=NG*KE+(1*NG+1)*KE+0; for(int J=32;J<=NTH;J*=2){ uint64_t x=(uint64_t)row*(NTH+1)+J; printf("spur row (e=1, g1=1, a=1, outer cell) J=%d: F0 %.17g F1 %.17g TH %.17g\n",J,SR0[x],SR1[x],STH[x]); } }
}
static void usage(void){ fprintf(stderr,
 "tcert mode=count|show|selftest|vi|polset|hole|one|check  NG=6 NY=10 LY=2 LG=2 H2=5.25 KE=2 NTH=256 C0=1/10 STEP=1/100 SPUR=1\n"
 "      COST=M|J|MIN  MESH=32 SMESH=32 CUT=20  SUB= TAIL= SUBL= TAILL= SUBY= (five numbers, spans 1..5, for COST=J|MIN)  JFINE=1 (more sub-cells)\n"
 "      FRONT=frontier5.txt  SET=file|full  TABLE=file  OUT=prefix  PARTS=1 PROG=file  THREADS=4  TOL=1e-9 MAXSW=400  HOLE=class (mode=one: the value at this class)  SELFCHK=1 (every next class also from its definition)\n"); exit(1); }
/* parameters are read strictly: a whole number (or a number) in its range and nothing after it, else the program stops */
static long getl(const char*k,const char*v,long lo,long hi){ char*e; errno=0; long x=strtol(v,&e,10);
    if(e==v||*e||errno||x<lo||x>hi){ char m[200]; snprintf(m,sizeof m,"bad value of the parameter %s (a whole number from %ld to %ld is needed)",k,lo,hi); die(m); } return x; }
static double getd(const char*k,const char*v,double lo,double hi){ char*e; errno=0; double x=strtod(v,&e);
    if(e==v||*e||errno||!(x>=lo)||!(x<=hi)){ char m[200]; snprintf(m,sizeof m,"bad value of the parameter %s (a number from %g to %g is needed)",k,lo,hi); die(m); } return x; }
static void getfrac(const char*k,const char*v,long*a,long*b){ int n=0; if(sscanf(v,"%ld/%ld%n",a,b,&n)!=2||n<=0||v[n]||*a<1||*b<1||*a>1000000||*b>1000000){ char m[200]; snprintf(m,sizeof m,"bad value of the parameter %s (a fraction a/b of whole numbers from 1 to 1000000 is needed)",k); die(m); } }
static void plist(const char*k,const char*v,int*a){ int n=0; const char*p=v;
    for(;;){ char*e; errno=0; long x=strtol(p,&e,10); if(e==p||errno||x<1||x>100000||n>=W){ char m[200]; snprintf(m,sizeof m,"bad value of the parameter %s (at most %d whole numbers from 1 to 100000 with commas)",k,W); die(m); }
        a[++n]=(int)x; if(!*e) break; if(*e!=','){ char m[200]; snprintf(m,sizeof m,"bad value of the parameter %s",k); die(m); } p=e+1; }
    for(int q=n+1;q<=W;q++) a[q]=a[n]; }
int main(int argc,char**argv){
    for(int i=1;i<argc;i++){ char*e=strchr(argv[i],'='); if(!e) usage(); *e=0; const char*k=argv[i],*v=e+1;
        if(!strcmp(k,"mode")) MODE=v; else if(!strcmp(k,"NG")) NG=(int)getl(k,v,1,32); else if(!strcmp(k,"NY")) NY=(int)getl(k,v,2,32);
        else if(!strcmp(k,"LY")) LY=(int)getl(k,v,1,64); else if(!strcmp(k,"LG")) LG=(int)getl(k,v,1,64);
        else if(!strcmp(k,"H2")) H2=getd(k,v,1e-6,1e6); else if(!strcmp(k,"KE")) KE=(int)getl(k,v,0,16); else if(!strcmp(k,"NTH")) NTH=(int)getl(k,v,1,65536);
        else if(!strcmp(k,"C0")) getfrac(k,v,&C0N,&C0D); else if(!strcmp(k,"STEP")) getfrac(k,v,&STN,&STD);
        else if(!strcmp(k,"SPUR")) SPUR=(int)getl(k,v,0,1); else if(!strcmp(k,"MESH")) MESH=(int)getl(k,v,2,4096); else if(!strcmp(k,"SMESH")) SMESH=(int)getl(k,v,1,4096); else if(!strcmp(k,"CUT")) CUT=(int)getl(k,v,1,200);
        else if(!strcmp(k,"COST")) COST= !strcmp(v,"M")?0 : !strcmp(v,"J")?1 : !strcmp(v,"MIN")?2 : (usage(),0);
        else if(!strcmp(k,"SUB")) plist(k,v,SUB); else if(!strcmp(k,"TAIL")) plist(k,v,TAIL); else if(!strcmp(k,"SUBL")) plist(k,v,SUBL);
        else if(!strcmp(k,"TAILL")) plist(k,v,TAILL); else if(!strcmp(k,"SUBY")) plist(k,v,SUBY);
        else if(!strcmp(k,"FRONT")) FRONT=v; else if(!strcmp(k,"SET")) SETF=v; else if(!strcmp(k,"TABLE")) TABF=v; else if(!strcmp(k,"OUT")) OUTF=v;
        else if(!strcmp(k,"PARTS")) PARTS=(int)getl(k,v,1,1000000); else if(!strcmp(k,"PROG")) PROG=v;
        else if(!strcmp(k,"HOLE")){ char*e; errno=0; HOLE=strtoull(v,&e,10); if(e==v||*e||errno||v[0]=='-') die("bad value of the parameter HOLE"); }
        else if(!strcmp(k,"TOL")) TOL=getd(k,v,0,1); else if(!strcmp(k,"MAXSW")) MAXSW=(int)getl(k,v,1,1000000); else if(!strcmp(k,"THREADS")) NTHREADS=(int)getl(k,v,1,1024); else if(!strcmp(k,"SELFCHK")) SELFCHK=(int)getl(k,v,0,1);
        else if(!strcmp(k,"JFINE")){ if(getl(k,v,0,1)){ plist("SUB","192,64,32,20,16",SUB); plist("TAIL","192,96,64,48,40",TAIL); plist("SUBL","48,16,8,6,6",SUBL); plist("TAILL","192,96,64,48,40",TAILL); plist("SUBY","24,16,12,8,6",SUBY); } }
        else usage(); }
    if(NG<1||NG>32||NY<2||(NY&1)||NY>32||LY<1||LG<1||KE<0||2*KE>NY||NTH<1||PARTS<1||MESH<2||SMESH<1||CUT<1) die("bad parameters (NY must be even, 2 KE <= NY)");
    if(!SPUR) KE=0; if(KE==0) SPUR=0;
    NGL=NG*LG; NYL=NY*LY; NLAM=LY*LG; ND=2*NYL-LY;
    if(NLAM>MAXLAM||NG*NY>MAXBLK||NGL>256) die("too many leaving cells");
    if(SPUR&&(C0N<=0||C0D<=0||STN<=0||STD<=0)) die("the thresholds must be positive and increasing");
    omp_set_num_threads(NTHREADS); iv_init(); Ih=isqrt(ip(H2)); hh=Ih.lo;
    build_automaton();
    { int nc=0,nsp=0; for(int f=0;f<NF;f++){ nc+=nch[f]; if(sp[f]>=0) nsp++; }
      printf("window %d: live frontier states %d, allowed choices %d, states that allow a spur %d (matched to %s by the labels)\n",W,NF,nc,nsp,FRONT);
      printf("h in [%.17g, %.17g], cells %d x %d, leaving cells %d x %d, stored classes %llu, start classes %llu\n",Ih.lo,Ih.hi,NG,NY,NGL,NYL,(unsigned long long)NS,(unsigned long long)bs[0]); }
    if(!strcmp(MODE,"count")) return 0;
    double t0=omp_get_wtime();
    build_costs(); if(SPUR) build_spurs();
    if(iv_fail) die("interval failure in the tables");
    printf("tables built: cost bounds %s, spur rows %d, %.0f s\n",COST==0?"mesh (CERT 5.1)":COST==1?"Jensen on sub-cells (Lemma 6.4)":"minimum of mesh and Jensen",SPUR?NROW:0,omp_get_wtime()-t0); fflush(stdout);
    if(!strcmp(MODE,"show")){ mode_show(); return 0; }
    if(!strcmp(MODE,"selftest")){ mode_selftest(); return 0; }
    if(!SETF) die("SET=file is needed");
    load_set(SETF); printf("set: %llu of %llu stored classes\n",(unsigned long long)NA,(unsigned long long)NS); fflush(stdout);
    if(NA==0) die("the set is empty");
    if(!strcmp(MODE,"vi")) mode_vi(); else if(!strcmp(MODE,"check")) mode_check();
    else if(!strcmp(MODE,"one")) mode_one(); else if(!strcmp(MODE,"polset")) mode_polset(); else if(!strcmp(MODE,"hole")) mode_hole(); else usage();
    if(fflush(stdout)||ferror(stdout)){ fprintf(stderr,"STOP: the output could not be written\n"); return 4; }
    return 0;
}
