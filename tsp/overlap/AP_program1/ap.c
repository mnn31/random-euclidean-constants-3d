/* ap.c: the first two terms A and P of the pair-penalty lower bound for the 3D tour constant, for a table of shells.
   Author: Manan Gupta. Computer-assisted, not peer reviewed.

   Notation (t675/anch/ovcert/SPEC.md, section 1). Radii 0 = rho_0 < rho_1 < ... < rho_K, shell k = (rho_(k-1), rho_k],
   shell K+1 beyond rho_K. Class of a point = sorted shells of its three nearest other points. f = table on classes.
   Pi = Poisson process of intensity 1 in R^3.

       A = 2 E[ f(class of o in Pi + o) ],
       P = (1/2) int_{R^3} E[ (f(class of o) + f(class of y) - |y|)_+ in Pi + o + y ] dy
         = 2 pi int_0^{2F} d^2 e(d) dd,      e(d) = E[ (f(C_o) + f(C_y) - d)_+ ],   F = max f.

   How P is computed (README.md has the proofs).
   Fix d = |y| in a cell (j/1000, (j+1)/1000], k = shell of d (the cell lies in one shell: radii are multiples of 1/1000).
   T1 <= T2 <= T3 = shells of the three nearest OUTER points of o, W = min(T3, k); then C_o = sort(T1, T2, W).
   The same for y: U1, U2, W'. For radius numbers i1 <= i2 <= i3 and j1 <= j2 <= j3 (a number i stands for rho_i):
       S = P( N_o(i1) = 0, N_o(i2) <= 1, N_o(i3) <= 2, N_y(j1) = 0, N_y(j2) <= 1, N_y(j3) <= 2 ) = exp(-U(i3,j3)) Q,
   N_o(i) = number of outer points in B(o, rho_i), U(i,j) = volume of B(o, rho_i) u B(y, rho_j), Q a polynomial in
   the volumes of the 8 cells (function qpoly). The law of (T1,T2,W,U1,U2,W') is the 64 term difference of S.
   So e(d) = sum over level pairs L of c(L; d) S(L; d), c(L; d) = (cX(L) - 1000 d cI(L))/1000 with integers cX, cI
   that are constant on the cell (table values are thousandths, so (X - d)_+ = 1{X > j/1000} (X - d) on the cell).
   S(L; d) = s0 + s1 (d - dm) + S2 (d - dm)^2 with s0 = S(dm), s1 = S'(dm) (thin enclosures at the middle dm) and
   S2 = an enclosure of S''/2 over the whole cell (Taylor with remainder); the integral over the cell is then exact
   in the moments of d - dm. All arithmetic is interval arithmetic (iv.h); every cell gives an enclosure [lo, hi].

   usage:  ap TABLE run PROGRESSFILE [j_from j_to]      certified run (THREADS in the environment, default 4)
           ap TABLE a                                    only A
           ap TABLE point j                              float value of e(d) at the middle of cell j, and tests
           ap TABLE qtest                                the polynomial Q against a brute force sum
   Compile: gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -DSRCSUM=\"...\" -o ap ap.c -lm */
#include "ivexp.h"
#include <omp.h>
#include <string.h>
#include <stdint.h>
#include <unistd.h>
#ifndef SRCSUM
#define SRCSUM "none"
#endif
#define VERSION "ap-1"
#define KMAX 24
#define NR (KMAX+1)
static void die(const char*m){ fprintf(stderr,"ap: %s\n",m); exit(1); }
static int K; static long rad[KMAX+2];                 /* radii in thousandths, rad[0] = 0 */
static long ftab[KMAX+2][KMAX+2][KMAX+2];              /* f in thousandths at s1 <= s2 <= s3 */
static long FMAX; static uint64_t TABFNV;
static uint64_t fnv(uint64_t h,const char*s,size_t n){ for(size_t i=0;i<n;i++){ h^=(unsigned char)s[i]; h*=1099511628211ull; } return h; }

static void read_table(const char*fn){
    FILE*F=fopen(fn,"rb"); if(!F) die("cannot open the table");
    char line[4096]; int haveK=0,haveR=0; long cnt=0; uint64_t h=1469598103934665603ull;
    for(int a=0;a<KMAX+2;a++) for(int b=0;b<KMAX+2;b++) for(int c=0;c<KMAX+2;c++) ftab[a][b][c]=-1;
    while(fgets(line,sizeof line,F)){
        size_t n=strlen(line); if(n==0||line[n-1]!='\n') die("table: a line is too long or has no end");
        h=fnv(h,line,n);
        if(line[0]=='#') continue;
        if(line[0]=='K'){ if(haveK||sscanf(line,"K %d",&K)!=1||K<3||K>KMAX) die("table: bad K line"); haveK=1; continue; }
        if(line[0]=='R'){ int den,off=0; if(!haveK||haveR||sscanf(line,"RHO%d%n",&den,&off)!=1||den<=0||1000%den) die("table: bad RHO line");
            char*p=line+off; rad[0]=0;
            for(int i=1;i<=K;i++){ char*q; long v=strtol(p,&q,10); if(q==p) die("table: too few radii"); p=q; rad[i]=v*(1000/den); if(rad[i]<=rad[i-1]) die("table: radii not increasing"); }
            while(*p==' ') p++; if(*p!='\n') die("table: too many radii"); haveR=1; continue; }
        int a,b,c,nn=0; long v; if(!haveR||sscanf(line,"%d %d %d %ld%n",&a,&b,&c,&v,&nn)!=4||line[nn]!='\n') die("table: bad entry line");
        if(a<1||a>b||b>c||c>K+1||v<0||v>100000) die("table: entry out of range"); if(ftab[a][b][c]>=0) die("table: class twice");
        ftab[a][b][c]=v; cnt++; if(v>FMAX) FMAX=v; }
    fclose(F); if(cnt!=(long)(K+1)*(K+2)*(K+3)/6) die("table: wrong number of classes"); TABFNV=h;
    if(rad[K]>100000) die("table: radii too large"); }
static inline long fsort(int a,int b,int c){ int t; if(a>b){t=a;a=b;b=t;} if(b>c){t=b;b=c;c=t;} if(a>b){t=a;a=b;b=t;} return ftab[a][b][c]; }

/* ---------- jets: Taylor coefficients c0 + c1 t + c2 t^2 of a function of d at a base point (or over a base interval) */
typedef struct { I c[3]; } J;
static const J JZ={{{0,0},{0,0},{0,0}}};
static inline J jc(I a){ J r=JZ; r.c[0]=a; return r; }
static inline J jadd(J a,J b){ J r; for(int i=0;i<3;i++) r.c[i]=iadd(a.c[i],b.c[i]); return r; }
static inline J jsub(J a,J b){ J r; for(int i=0;i<3;i++) r.c[i]=isub(a.c[i],b.c[i]); return r; }
static inline J jmul(J a,J b){ J r; r.c[0]=imul(a.c[0],b.c[0]); r.c[1]=iadd(imul(a.c[0],b.c[1]),imul(a.c[1],b.c[0]));
    r.c[2]=iadd(iadd(imul(a.c[0],b.c[2]),imul(a.c[1],b.c[1])),imul(a.c[2],b.c[0])); return r; }
static inline J jsc(J a,I s){ J r; for(int i=0;i<3;i++) r.c[i]=imul(a.c[i],s); return r; }
static inline J jhalf(J a){ J r; for(int i=0;i<3;i++){ r.c[i].lo=a.c[i].lo*0.5; r.c[i].hi=a.c[i].hi*0.5; } return r; }
static inline J jadd1(J a){ a.c[0]=iadd(a.c[0],ip(1.0)); return a; }

/* U[a][b] = volume of B(o, rho_a) u B(y, rho_b) as a jet in d over the base D, which lies in the cell [j, j+1]/1000;
   E[a][b] = exp(-U[a][b]). The three cases of the common part change only at multiples of 1/1000, so the cell lies in one. */
static void utab(int j,I D,J U[NR][NR],J E[NR][NR]){
    I f43=idiv(iscale(IPI,4.0),ip(3.0)), p12=idiv(IPI,ip(12.0)); J d=JZ; d.c[0]=D; d.c[1]=ip(1.0);
    for(int a=0;a<=K;a++) for(int b=a;b<=K;b++){
        long ra=rad[a], rb=rad[b]; I ra3=idiv(ip((double)(ra*ra*ra)),ip(1e9)), rb3=idiv(ip((double)(rb*rb*rb)),ip(1e9));
        J lens;
        if(ra==0||j>=ra+rb) lens=JZ;
        else if(j+1<=rb-ra) lens=jc(imul(f43,ra3));
        else if(ra==rb){ I r=idiv(ip((double)ra),ip(1000.0)); J s=JZ,p=JZ;      /* pi (2r - d)^2 (d + 4r) / 12 */
            s.c[0]=isub(iscale(r,2.0),D); s.c[1]=ip(-1.0); p.c[0]=iadd(D,iscale(r,4.0)); p.c[1]=ip(1.0);
            lens=jsc(jmul(jmul(s,s),p),p12); }
        else { I R=idiv(ip((double)(ra+rb)),ip(1000.0)), q=idiv(ip((double)(rb-ra)),ip(1000.0)); J s=JZ,p=JZ,inv; /* pi (R-d)^2 (d^2 + 2 d R - 3 q^2) / (12 d) */
            if(D.lo<=0) die("internal: 1/d at d = 0");
            s.c[0]=isub(R,D); s.c[1]=ip(-1.0);
            p.c[0]=isub(iadd(isqr(D),iscale(imul(R,D),2.0)),iscale(isqr(q),3.0)); p.c[1]=iscale(iadd(D,R),2.0); p.c[2]=ip(1.0);
            I i1=idiv(ip(1.0),D); inv.c[0]=i1; inv.c[1]=ineg(isqr(i1)); inv.c[2]=imul(i1,isqr(i1));
            lens=jsc(jmul(jmul(jmul(s,s),p),inv),p12); }
        J u=jsub(jc(imul(f43,iadd(ra3,rb3))),lens); U[a][b]=u; U[b][a]=u;
        I e0=iexpneg(u.c[0]); J e; e.c[0]=e0; e.c[1]=ineg(imul(e0,u.c[1]));
        I h=isqr(u.c[1]); h.lo*=0.5; h.hi*=0.5; e.c[2]=imul(e0,isub(h,u.c[2])); E[a][b]=e; E[b][a]=e; } }

/* Q for the nested radius numbers io[0..2] about o and iy[0..2] about y. Rows 1, 2 = shells (io0, io1], (io1, io2]
   about o, columns the same about y; cell (p, q) = row p and column q, (p, 0) = row p outside B(y, rho_iy2),
   (0, q) = column q outside B(o, rho_io2). Conditions: row 1 has at most 1 point, rows 1 and 2 at most 2, the same
   for the columns. */
static inline J vcell(J U[NR][NR],int a0,int a1,int b0,int b1){ if(a0==a1||b0==b1) return JZ;
    return jsub(jadd(U[a1][b0],U[a0][b1]),jadd(U[a0][b0],U[a1][b1])); }
static inline J vdiff(J U[NR][NR],int a0,int a1,int b,int tr){ if(a0==a1) return JZ; return tr? jsub(U[b][a1],U[b][a0]) : jsub(U[a1][b],U[a0][b]); }
static J qpoly8(J a,J b,J c,J d,J e,J f,J g,J h,int row2,int col2){
    if(!row2&&!col2) return jadd(jmul(jadd1(c),jadd1(g)),a);
    J C00,C10,C01,R00,R10,R01;
    if(col2){ C00=jadd(jadd1(jadd(h,jhalf(jmul(h,h)))),jadd(g,jmul(g,h))); C10=jadd1(h); C01=jadd1(jadd(g,h)); }
    if(row2){ R00=jadd(jadd1(jadd(f,jhalf(jmul(f,f)))),jadd(c,jmul(c,f))); R10=jadd1(f); R01=jadd1(jadd(c,f)); }
    if(!row2) return jadd(jadd(jmul(jadd1(c),C00),jmul(a,C10)),jmul(b,C01));
    if(!col2) return jadd(jadd(jmul(R00,jadd1(g)),jmul(a,R10)),jmul(d,R01));
    J q=jmul(R00,C00);
    q=jadd(q,jmul(a,jmul(R10,C10))); q=jadd(q,jmul(b,jmul(R10,C01))); q=jadd(q,jmul(d,jmul(R01,C10))); q=jadd(q,jmul(e,jmul(R01,C01)));
    q=jadd(q,jadd(jmul(a,e),jmul(b,d))); q=jadd(q,jmul(jadd(b,d),e)); q=jadd(q,jhalf(jmul(e,e))); return q; }
static inline J slevel(J U[NR][NR],J E[NR][NR],const int*io,const int*iy){
    J a=vcell(U,io[0],io[1],iy[0],iy[1]), b=vcell(U,io[0],io[1],iy[1],iy[2]), d=vcell(U,io[1],io[2],iy[0],iy[1]), e=vcell(U,io[1],io[2],iy[1],iy[2]);
    J c=vdiff(U,io[0],io[1],iy[2],0), f=vdiff(U,io[1],io[2],iy[2],0), g=vdiff(U,iy[0],iy[1],io[2],1), h=vdiff(U,iy[1],iy[2],io[2],1);
    return jmul(E[io[2]][iy[2]],qpoly8(a,b,c,d,e,f,g,h,io[2]>io[1],iy[2]>iy[1])); }

/* ---------- levels and states for a shell k of d */
typedef struct { int nlev,nst; int (*lev)[3]; int *levid; long *phi; int (*st)[3]; int (*sten)[8]; int (*sgn)[8]; int *order; } SH;
static SH sh[KMAX+2];
#define LID(s,a,b,c) (s)->levid[((a)*NR+(b))*NR+(c)]
static void build(int k){ SH*s=&sh[k]; int n=0;
    s->levid=malloc(sizeof(int)*NR*NR*NR); for(int i=0;i<NR*NR*NR;i++) s->levid[i]=-1;
    for(int pass=0;pass<2;pass++){ n=0;
        for(int a=0;a<=K;a++) for(int b=a;b<=K;b++) for(int c=b;c<=K;c++){ if(c>b&&c>k-1) continue;
            if(pass){ s->lev[n][0]=a; s->lev[n][1]=b; s->lev[n][2]=c; LID(s,a,b,c)=n; } n++; }
        if(!pass) s->lev=malloc(sizeof(int[3])*n); }
    s->nlev=n; int m=0;
    for(int pass=0;pass<2;pass++){ m=0;
        for(int t1=1;t1<=K+1;t1++) for(int t2=t1;t2<=K+1;t2++){ int w0= t2>=k? k : t2, w1=k;
            for(int w=w0;w<=w1;w++){ if(pass){ s->st[m][0]=t1; s->st[m][1]=t2; s->st[m][2]=w; s->phi[m]=fsort(t1,t2,w);
                    for(int e=0;e<8;e++){ int l1=t1+(e&1), l2=t2+((e>>1)&1), l3=w+((e>>2)&1); s->sten[m][e]=-1; s->sgn[m][e]=0;
                        if(l1>K+1||l2>K+1||l3>k) continue;
                        int i1=l1-1, i2=l2-1>i1? l2-1:i1, i3=l3-1>i2? l3-1:i2; int id=LID(s,i1,i2,i3); if(id<0) die("internal: level missing");
                        s->sten[m][e]=id; s->sgn[m][e]=(__builtin_popcount(e)&1)? -1:1; } }
                m++; } }
        if(!pass){ s->st=malloc(sizeof(int[3])*m); s->phi=malloc(sizeof(long)*m); s->sten=malloc(sizeof(int[8])*m); s->sgn=malloc(sizeof(int[8])*m); } }
    s->nst=m; }
static int shell_of_cell(int j){ for(int k=1;k<=K;k++) if(j+1<=rad[k]) return k; return K+1; }

/* ---------- one cell: enclosure of 2 pi int_cell d^2 e(d) dd; fl = float value of e at the middle */
typedef struct { I val; double emid; long nz; } CELL;
static CELL cell(int j,int64_t*cX,int64_t*cI){
    int k=shell_of_cell(j); SH*s=&sh[k]; int nl=s->nlev, ns=s->nst; CELL out; out.nz=0;
    memset(cX,0,sizeof(int64_t)*(size_t)nl*nl); memset(cI,0,sizeof(int64_t)*(size_t)nl*nl);
    for(int a=0;a<ns;a++) for(int b=0;b<ns;b++){ long X=s->phi[a]+s->phi[b]; if(X<=j) continue;
        for(int ea=0;ea<8;ea++){ int la=s->sten[a][ea]; if(la<0) continue;
            for(int eb=0;eb<8;eb++){ int lb=s->sten[b][eb]; if(lb<0) continue; int sg=s->sgn[a][ea]*s->sgn[b][eb];
                cI[(size_t)la*nl+lb]+=sg; cX[(size_t)la*nl+lb]+=sg*X; } } }
    static __thread J Up[NR][NR],Ep[NR][NR],Uc[NR][NR],Ec[NR][NR];
    I dm=idiv(ip(2.0*j+1.0),ip(2000.0)), Dc={ (double)j/1000.0, up_div((double)(j+1),1000.0) }, h=idiv(ip(1.0),ip(1000.0));
    utab(j,dm,Up,Ep); utab(j,Dc,Uc,Ec);
    I A0=ip(0),B0=ip(0),A1=ip(0),B1=ip(0),T=ip(0);
    for(int la=0;la<nl;la++) for(int lb=0;lb<nl;lb++){ int64_t x=cX[(size_t)la*nl+lb], c=cI[(size_t)la*nl+lb]; if(x==0&&c==0) continue; out.nz++;
        J sp=slevel(Up,Ep,s->lev[la],s->lev[lb]), sc=slevel(Uc,Ec,s->lev[la],s->lev[lb]);
        I ix=ip((double)x), ic=ip((double)c);
        A0=iadd(A0,imul(ix,sp.c[0])); B0=iadd(B0,imul(ic,sp.c[0])); A1=iadd(A1,imul(ix,sp.c[1])); B1=iadd(B1,imul(ic,sp.c[1]));
        double u0=(double)(x-(int64_t)j*c), u1=(double)(x-(int64_t)(j+1)*c); I co={ fmin(u0,u1), fmax(u0,u1) };
        T=iadd(T,imul(co,sc.c[2])); }
    /* moments of u = d - dm over [-h/2, h/2]: int d^2 = dm^2 h + h^3/12, int d^3 = dm^3 h + dm h^3/4,
       int d^2 u = dm h^3/6, int d^3 u = dm^2 h^3/4 + h^5/80, int d^2 u^2 = dm^2 h^3/12 + h^5/80 */
    I h3=imul(h,isqr(h)), h5=imul(h3,isqr(h)), dm2=isqr(dm), th=ip(1000.0);
    I m20=iadd(imul(dm2,h),idiv(h3,ip(12.0))), m30=iadd(imul(imul(dm2,dm),h),idiv(imul(dm,h3),ip(4.0)));
    I m21=idiv(imul(dm,h3),ip(6.0)), m31=iadd(idiv(imul(dm2,h3),ip(4.0)),idiv(h5,ip(80.0))), m22=iadd(idiv(imul(dm2,h3),ip(12.0)),idiv(h5,ip(80.0)));
    I v=isub(imul(A0,m20),imul(th,imul(B0,m30))); v=iadd(v,isub(imul(A1,m21),imul(th,imul(B1,m31)))); v=iadd(v,imul(T,m22));
    out.val=idiv(imul(iscale(IPI,2.0),v),th);
    out.emid=(0.5*(A0.lo+A0.hi)-(j+0.5)*0.5*(B0.lo+B0.hi))/1000.0;
    if(iv_fail) die("internal: an interval operation failed");
    return out; }

/* ---------- A: law of the class of o in Pi + o, by two ways */
static void compute_A(I*Adir,I*Asur){
    I f43=idiv(iscale(IPI,4.0),ip(3.0)); I V[KMAX+2], mu[KMAX+2], EV[KMAX+2];
    for(int i=0;i<=K;i++){ V[i]=imul(f43,idiv(ip((double)(rad[i]*rad[i]*rad[i])),ip(1e9))); EV[i]=iexpneg(V[i]); }
    for(int i=1;i<=K;i++){ mu[i]=imul(f43,idiv(ip((double)(rad[i]*rad[i]*rad[i]-rad[i-1]*rad[i-1]*rad[i-1])),ip(1e9))); }
    /* direct: counts of the shells are independent Poisson numbers; shell K+1 has infinitely many points */
    I ge1[KMAX+2],ge2[KMAX+2],ge3[KMAX+2];
    for(int i=1;i<=K;i++){ I e=iexpneg(mu[i]); ge1[i]=isub(ip(1.0),e); ge2[i]=isub(ip(1.0),imul(e,iadd(ip(1.0),mu[i])));
        I m2=isqr(mu[i]); m2.lo*=0.5; m2.hi*=0.5; ge3[i]=isub(ip(1.0),imul(e,iadd(iadd(ip(1.0),mu[i]),m2))); }
    ge1[K+1]=ge2[K+1]=ge3[K+1]=ip(1.0);
    I sum=ip(0), tot=ip(0);
    for(int a=1;a<=K+1;a++) for(int b=a;b<=K+1;b++) for(int c=b;c<=K+1;c++){ I p;
        if(a==b&&b==c) p=imul(EV[a-1],ge3[a]);
        else if(a==b){ I m2=isqr(mu[a]); m2.lo*=0.5; m2.hi*=0.5; p=imul(imul(EV[c-1],m2),ge1[c]); }
        else if(b==c) p=imul(imul(EV[b-1],mu[a]),ge2[b]);
        else p=imul(imul(EV[c-1],imul(mu[a],mu[b])),ge1[c]);
        if(p.lo<0) p.lo=0;
        tot=iadd(tot,p); sum=iadd(sum,imul(ip((double)ftab[a][b][c]),p)); }
    if(!(tot.lo<=1.0&&tot.hi>=1.0&&tot.hi-tot.lo<1e-9)) die("A: the class probabilities do not add up to 1");
    *Adir=idiv(iscale(sum,2.0),ip(1000.0));
    /* survival form: P(T1 >= l1, T2 >= l2, T3 >= l3) = exp(-V3)(1 + y + y^2/2 + x + x y), x = V2 - V1, y = V3 - V2 */
    I s2=ip(0);
    for(int a=1;a<=K+1;a++) for(int b=a;b<=K+1;b++) for(int c=b;c<=K+1;c++){ I p=ip(0);
        for(int e=0;e<8;e++){ int l1=a+(e&1), l2=b+((e>>1)&1), l3=c+((e>>2)&1); if(l1>K+1||l2>K+1||l3>K+1) continue;
            int i1=l1-1, i2=l2-1>i1? l2-1:i1, i3=l3-1>i2? l3-1:i2; I x=isub(V[i2],V[i1]), y=isub(V[i3],V[i2]); if(i2==i1) x=ip(0); if(i3==i2) y=ip(0);
            I y2=isqr(y); y2.lo*=0.5; y2.hi*=0.5; I q=iadd(iadd(iadd(ip(1.0),y),y2),iadd(x,imul(x,y))); q=imul(EV[i3],q);
            p= (__builtin_popcount(e)&1)? isub(p,q) : iadd(p,q); }
        s2=iadd(s2,imul(ip((double)ftab[a][b][c]),p)); }
    *Asur=idiv(iscale(s2,2.0),ip(1000.0)); }

/* ---------- test of Q against a brute force sum over the numbers of points in the 8 cells */
static double qbrute(const double*v){ double s=0; int n[8];   /* order a=11 b=12 c=10 d=21 e=22 f=20 g=01 h=02 */
    for(n[0]=0;n[0]<=4;n[0]++) for(n[1]=0;n[1]<=4;n[1]++) for(n[2]=0;n[2]<=4;n[2]++) for(n[3]=0;n[3]<=4;n[3]++)
    for(n[4]=0;n[4]<=4;n[4]++) for(n[5]=0;n[5]<=4;n[5]++) for(n[6]=0;n[6]<=4;n[6]++) for(n[7]=0;n[7]<=4;n[7]++){
        int r1=n[0]+n[1]+n[2], r2=n[3]+n[4]+n[5], c1=n[0]+n[3]+n[6], c2=n[1]+n[4]+n[7];
        if(r1>1||r1+r2>2||c1>1||c1+c2>2) continue; double t=1;
        for(int i=0;i<8;i++) for(int q=1;q<=n[i];q++) t*=v[i]/q; s+=t; }
    return s; }

int main(int argc,char**argv){
    if(argc<3) die("usage: ap TABLE run PROGRESSFILE [j_from j_to] | ap TABLE a | ap TABLE point j | ap TABLE qtest");
    iv_init(); read_table(argv[1]); int NC=(int)(2*FMAX);
    printf("%s source %s table fnv %016llx K %d radii/1000:",VERSION,SRCSUM,(unsigned long long)TABFNV,K); for(int i=1;i<=K;i++) printf(" %ld",rad[i]); printf("  max f %ld/1000, cells %d\n",FMAX,NC);
    if(!strcmp(argv[2],"qtest")){ uint64_t x=88172645463325252ull; double worst=0;
        for(int t=0;t<4000;t++){ double v[8]; J jv[8]; int row2=(t>>0)&1, col2=(t>>1)&1;
            for(int i=0;i<8;i++){ x^=x<<13; x^=x>>7; x^=x<<17; v[i]=(x>>11)*(1.0/9007199254740992.0)*1.5; if((t>>(2+i%3))&1&&t%7==0) v[i]=0; }
            if(!row2) v[3]=v[4]=v[5]=0; if(!col2) v[1]=v[4]=v[7]=0;
            for(int i=0;i<8;i++) jv[i]=jc(ip(v[i]));
            J q=qpoly8(jv[0],jv[1],jv[2],jv[3],jv[4],jv[5],jv[6],jv[7],row2,col2); double b=qbrute(v), e=fabs(0.5*(q.c[0].lo+q.c[0].hi)-b)/b; if(e>worst) worst=e; }
        printf("qtest: 4000 random volume vectors, largest relative difference of Q to the brute force sum: %.3g\n",worst); return worst<1e-12? 0:1; }
    I Ad,As; compute_A(&Ad,&As);
    printf("A (direct)   in [%.13f, %.13f]  lower end %a\n",Ad.lo,Ad.hi,Ad.lo);
    printf("A (survival) in [%.13f, %.13f]\n",As.lo,As.hi);
    if(Ad.lo>As.hi||As.lo>Ad.hi) die("the two enclosures of A do not meet");
    if(!strcmp(argv[2],"a")) return 0;
    for(int k=1;k<=K+1;k++) build(k);
    size_t maxl=0; for(int k=1;k<=K+1;k++) if((size_t)sh[k].nlev>maxl) maxl=sh[k].nlev;
    if(!strcmp(argv[2],"point")){ if(argc<4) die("point: j"); int j=atoi(argv[3]); if(j<0||j>=NC) die("point: j out of range");
        int64_t*cX=malloc(sizeof(int64_t)*maxl*maxl),*cI=malloc(sizeof(int64_t)*maxl*maxl); if(!cX||!cI) die("memory");
        double t0=omp_get_wtime(); CELL c=cell(j,cX,cI); int k=shell_of_cell(j);
        printf("cell %d: shell %d, levels %d, states %d, level pairs used %ld, e(middle) = %.10f, cell integral in [%.6e, %.6e] width %.3e, %.2f s\n",
            j,k,sh[k].nlev,sh[k].nst,c.nz,c.emid,c.val.lo,c.val.hi,c.val.hi-c.val.lo,omp_get_wtime()-t0); return 0; }
    if(strcmp(argv[2],"run")||argc<4) die("unknown mode");
    int j0=0,j1=NC-1; if(argc>=6){ j0=atoi(argv[4]); j1=atoi(argv[5]); if(j0<0||j1>=NC||j0>j1) die("run: bad range"); }
    const char*PROG=argv[3]; char head[256]; snprintf(head,sizeof head,"%s source %s table %016llx K %d cells %d",VERSION,SRCSUM,(unsigned long long)TABFNV,K,NC);
    I*val=malloc(sizeof(I)*NC); char*done=calloc(NC,1); double*em=calloc(NC,sizeof(double)); long ndone=0;
    { FILE*F=fopen(PROG,"r"); if(!F&&access(PROG,F_OK)==0) die("the progress file exists but cannot be read");
      if(F){ char line[512]; if(!fgets(line,sizeof line,F)) die("progress file: empty"); size_t n=strlen(line); if(n==0||line[n-1]!='\n') die("progress file: bad head"); line[n-1]=0;
          if(strcmp(line,head)) die("progress file: made by another program, table or parameters");
          while(fgets(line,sizeof line,F)){ int j,nn=0; double lo,hi,e; unsigned long long cs; char body[400];
              if(sscanf(line,"PART %d %la %la mid %la sum %llx end%n",&j,&lo,&hi,&e,&cs,&nn)!=5||nn<=0||line[nn]!='\n'||line[nn+1]) die("progress file: a line is not a part line");
              snprintf(body,sizeof body,"PART %d %a %a mid %a",j,lo,hi,e); if(fnv(fnv(1469598103934665603ull,head,strlen(head)),body,strlen(body))!=cs) die("progress file: a check sum is wrong");
              if(j<0||j>=NC||done[j]||!(lo<=hi)) die("progress file: bad part"); done[j]=1; val[j].lo=lo; val[j].hi=hi; em[j]=e; ndone++; }
          fclose(F); }
      else { F=fopen(PROG,"w"); if(!F||fprintf(F,"%s\n",head)<0||fflush(F)||fsync(fileno(F))||fclose(F)) die("cannot write the progress file"); } }
    int nth=4; { const char*e=getenv("THREADS"); if(e) nth=atoi(e); if(nth<1||nth>256) die("THREADS"); }
    double t0=omp_get_wtime(); int failed=0; long nfin=ndone;
    #pragma omp parallel num_threads(nth)
    { int64_t*cX=malloc(sizeof(int64_t)*maxl*maxl),*cI=malloc(sizeof(int64_t)*maxl*maxl);
      if(fesetround(FE_DOWNWARD)||!cX||!cI){
          #pragma omp critical
          failed=1; }
      else {
      #pragma omp for schedule(dynamic,1)
      for(int q=j1;q>=j0;q--){ if(done[q]||failed) continue;
          CELL c=cell(q,cX,cI);
          #pragma omp critical
          { char body[400]; snprintf(body,sizeof body,"PART %d %a %a mid %a",q,c.val.lo,c.val.hi,c.emid);
            FILE*F=fopen(PROG,"a"); if(!F||fprintf(F,"%s sum %016llx end\n",body,(unsigned long long)fnv(fnv(1469598103934665603ull,head,strlen(head)),body,strlen(body)))<0||fflush(F)||fsync(fileno(F))||fclose(F)) failed=1;
            val[q]=c.val; em[q]=c.emid; done[q]=1; nfin++;
            if(nfin%50==0||nfin==NC){ printf("cell %d done (shell %d, pairs %ld), %ld of %d cells, %.0f s\n",q,shell_of_cell(q),c.nz,nfin,NC,omp_get_wtime()-t0); fflush(stdout); } } } }
      free(cX); free(cI); }
    if(failed) die("a thread failed (rounding mode, memory or the progress file)");
    if(fesetround(FE_DOWNWARD)) die("rounding mode");
    long miss=0; for(int j=0;j<NC;j++) if(!done[j]) miss++;
    if(miss){ printf("%ld cells are still missing; no result\n",miss); return 0; }
    I P=ip(0); double pf=0; for(int j=0;j<NC;j++){ if(val[j].hi<0) die("a cell has a negative upper end"); P=iadd(P,val[j]); pf+=2*3.14159265358979*((j+0.5)/1000.0)*((j+0.5)/1000.0)*em[j]/1000.0; }
    printf("P in [%.13f, ",P.lo); fesetround(FE_UPWARD); printf("%.13f]",P.hi); fesetround(FE_DOWNWARD); printf("   upper end %a   (midpoint rule in floats %.10f)\n",P.hi,pf);
    I D=isub(Ad,P);
    printf("RESULT %s: A >= %.12f (%a)\n",VERSION,Ad.lo,Ad.lo);
    printf("RESULT %s: P <= ",VERSION); fesetround(FE_UPWARD); printf("%.12f",P.hi); fesetround(FE_DOWNWARD); printf(" (%a)\n",P.hi);
    printf("RESULT %s: A - P >= %.12f (%a)   [also A - P <= ",VERSION,D.lo,D.lo); fesetround(FE_UPWARD); printf("%.12f",D.hi); fesetround(FE_DOWNWARD); printf("]   %.0f s\n",omp_get_wtime()-t0);
    return 0; }
