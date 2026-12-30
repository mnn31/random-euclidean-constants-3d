/* ovl2.c (version ovl2-4): second program for the triangle term with triangles that may overlap.
   Lower bound of
       G = 8 pi^2 * integral over {0 < a < b < c < a + b} of a b c H(a, b, c) da db dc
   for the statement of SPEC.md, version 2 (lens rule; class rule that is exact with one outer point within the
   table radius rho_(m_v), m_v the shell of the longer side at the corner), written from SPEC.md alone.
   The rule for a box is in NOTE2.md: all volumes are taken at ONE triangle, the centre of the box, with radii
   moved by the largest displacement of a corner of the triangle inside the box. No theorem on moving balls is
   used.

   Lengths in units of 1/20, table values in units of 1/1000 (both exact in doubles). Rounding mode FE_DOWNWARD.

   Build:  gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp ovl2.c -o ovl2 -lm    (-DNT=48: slices)
   Run:    ovl2 table.txt POINT a b c                 H at one triangle (lengths in natural units), both ends
           ovl2 table.txt CELL i j k depth            one unit cell (i, j, k)/20 at a depth: bound, counts, time
           ovl2 table.txt MAP                         estimates (not bounds) of the integral per unit cell, for a plan
           ovl2 table.txt BOX a0 a1 b0 b1 c0 c1       lower bound for one box (ends in units of 1/20), with details
           ovl2 table.txt RUN depth [plan.txt] [progress.txt]
                 depth: every unit cell (side 1/20) is cut into 2^depth parts per side; plan.txt (optional, "-" for
                 none) has lines "i j k depth" for single unit cells; progress.txt is read and extended.
   Every way of cutting gives a lower bound; boxes that are cut by c = a + b, or where the rule fails, are cut
   XD more times and then left out. */
#define VERSION "ovl2-4"
#ifndef NT
#define NT 48
#endif
#include "geom.h"
#include <omp.h>

#define KMAX 22
static int K, NCL, FMAX; static int RHO20[KMAX+2]; static int F1000[KMAX+2][KMAX+2][KMAX+2]; static unsigned long long TABSUM;

static void read_table(const char* fn){
    FILE* f=fopen(fn,"rb"); if(!f){ fprintf(stderr,"cannot open %s\n",fn); exit(1); }
    static signed char seen[KMAX+2][KMAX+2][KMAX+2]; char line[4096]; K=0; int haverho=0; NCL=0; TABSUM=1469598103934665603ULL;
    while(fgets(line,sizeof line,f)){
        for(const unsigned char* p=(const unsigned char*)line;*p;p++){ TABSUM^=*p; TABSUM*=1099511628211ULL; }      /* FNV-1a of the bytes */
        if(line[0]=='#'||line[0]=='\n'||line[0]=='\r') continue;
        if(line[0]=='K'){ K=atoi(line+1); if(K<1||K>KMAX-1){ fprintf(stderr,"K out of range\n"); exit(1); } continue; }
        if(!strncmp(line,"RHO20",5)){ char* p=line+5; RHO20[0]=0; for(int k=1;k<=K;k++){ RHO20[k]=(int)strtol(p,&p,10); if(RHO20[k]<=RHO20[k-1]){ fprintf(stderr,"radii not increasing\n"); exit(1); } } haverho=1; continue; }
        int s1,s2,s3,v; if(sscanf(line,"%d %d %d %d",&s1,&s2,&s3,&v)!=4){ fprintf(stderr,"bad line: %s",line); exit(1); }
        if(!K||s1<1||s1>s2||s2>s3||s3>K+1||v<0||v>1000000||seen[s1][s2][s3]){ fprintf(stderr,"bad class line: %s",line); exit(1); }
        seen[s1][s2][s3]=1; NCL++;
        F1000[s1][s2][s3]=F1000[s1][s3][s2]=F1000[s2][s1][s3]=F1000[s2][s3][s1]=F1000[s3][s1][s2]=F1000[s3][s2][s1]=v; }
    fclose(f);
    if(!haverho||NCL!=(K+1)*(K+2)*(K+3)/6){ fprintf(stderr,"table not complete or no line of radii\n"); exit(1); }
    FMAX=0;
    for(int s1=1;s1<=K+1;s1++) for(int s2=s1;s2<=K+1;s2++) for(int s3=s2;s3<=K+1;s3++){ int v=F1000[s1][s2][s3]; if(v>FMAX) FMAX=v;
        /* (T2): raising one coordinate by one does not lower the value (F1000 is filled for every order) */
        if((s1<K+1&&F1000[s1+1][s2][s3]<v)||(s2<K+1&&F1000[s1][s2+1][s3]<v)||(s3<K+1&&F1000[s1][s2][s3+1]<v)){ fprintf(stderr,"table not monotone at %d %d %d\n",s1,s2,s3); exit(1); } } }

/* ---------------- volumes at the reference triangle ---------------- */
#define NRMAX (2*KMAX+8)
typedef struct {
    int NR, IRL, IRH, IBP, IBM;              /* indices: 0..K: rho_k + delta (up); K+1..2K+1: rho_k - delta (down); then rho_m - delta, rho_m + delta (type radius), beta+, beta- */
    double rad[3][NRMAX]; I Da, Db, Dc;
    unsigned char* uf; double* ulo; double* uhi;
    unsigned char lf[3][NRMAX][NRMAX]; I lv[3][NRMAX][NRMAX];
    long nT, nU; } Geo;
static Geo G;
#pragma omp threadprivate(G)
static void geo_alloc(void){ if(G.uf) return; long n=(long)NRMAX*NRMAX*NRMAX; G.uf=malloc(n); G.ulo=malloc(n*sizeof(double)); G.uhi=malloc(n*sizeof(double));
    if(!G.uf||!G.ulo||!G.uhi){ fprintf(stderr,"no memory\n"); exit(1); } }
static I pairL(int w,int i,int j){            /* w = 0: balls about x, y (distance a); 1: x, z (b); 2: y, z (c) */
    if(!G.lf[w][i][j]){ int u= w==2? 1:0, v= w==0? 1:2; G.lv[w][i][j]=Jlens(G.rad[u][i],G.rad[v][j], w==0? G.Da : (w==1? G.Db : G.Dc)); G.lf[w][i][j]=1; }
    return G.lv[w][i][j]; }
/* volume of B(x, r_ix) u B(y, r_iy) u B(z, r_iz) at the reference triangle */
static I Uget(int ix,int iy,int iz){
    long id=((long)ix*NRMAX+iy)*NRMAX+iz;
    if(!G.uf[id]){ double rx=G.rad[0][ix], ry=G.rad[1][iy], rz=G.rad[2][iz];
        I v=iadd(iadd(ballvol(rx),ballvol(ry)),ballvol(rz));
        I lxy=pairL(0,ix,iy), lxz=pairL(1,ix,iz), lyz=pairL(2,iy,iz);
        v=isub(isub(isub(v,lxy),lxz),lyz);
        double tl=0, th=0;
        if(rx>0 && ry>0 && rz>0 && lxy.hi>0 && lxz.hi>0 && lyz.hi>0){ T3(G.Da,G.Db,G.Dc,rx,ry,rz,3,&tl,&th); G.nT++; }
        v.lo=dn_add(v.lo,tl); v.hi=up_add(v.hi,th); if(v.lo<0) v.lo=0;
        G.ulo[id]=v.lo; G.uhi[id]=v.hi; G.uf[id]=1; G.nU++; }
    I r={G.ulo[id],G.uhi[id]}; return r; }
/* W = volume of Lam u three balls, Lam = B(y, beta) n B(z, beta), by
   W(r) = U(r_x, max(r_y, beta), r_z) + U(r_x, r_y, max(r_z, beta)) - U(r_x, max(r_y, beta), max(r_z, beta)).
   sgn > 0: beta+ (larger lens), sgn < 0: beta- (smaller lens). */
static I Wget(int sgn,int ix,int iy,int iz){ int ib= sgn>0? G.IBP : G.IBM;
    int yb= G.rad[1][iy]>=G.rad[1][ib]? iy : ib, zb= G.rad[2][iz]>=G.rad[2][ib]? iz : ib;
    if(yb==iy||zb==iz) return Uget(ix,iy,iz);
    return isub(iadd(Uget(ix,yb,iz),Uget(ix,iy,zb)),Uget(ix,yb,zb)); }
/* The seven cells. For a set C of corners (bits 1 = x, 2 = y, 4 = z):
       cell_C = { u outside Lam :  e_v <= |u - v| < m_v for v in C,   |u - v| >= x_v for v not in C }      (m_v >= e_v, x_v >= e_v)
   volume = sum over non-empty D in C of (-1)^(|D|+1) W(m on D, base elsewhere) - W(base),  base = e on C, x off C.
   up = 0: lower end, up = 1: upper end; result in units of (1/20)^3, cut at 0. */
static const int CM[7]={1,2,4,3,5,6,7};
static void cells(int sgn,const int* e,const int* m,const int* x,int up,double* q){
    for(int c=0;c<7;c++){ int C=CM[c]; int base[3], empty=0;
        for(int v=0;v<3;v++){ if(C>>v&1){ base[v]=e[v]; if(m[v]==e[v]) empty=1; } else base[v]=x[v]; }
        if(empty){ q[c]=0; continue; }
        double plus=0, minus=0;                                  /* plus: sum of the terms with sign +, minus: with sign - */
        for(int D=C;D>0;D=(D-1)&C){ int r[3]; int nb=0; for(int v=0;v<3;v++){ if(D>>v&1){ r[v]=m[v]; nb++; } else r[v]=base[v]; }
            I w=Wget(sgn,r[0],r[1],r[2]);
            if(nb&1){ plus= up? up_add(plus,w.hi) : dn_add(plus,w.lo); } else { minus= up? dn_add(minus,w.lo) : up_add(minus,w.hi); } }
        I w=Wget(sgn,base[0],base[1],base[2]); minus= up? dn_add(minus,w.lo) : up_add(minus,w.hi);
        double v= up? up_add(plus,-minus) : dn_add(plus,-minus); q[c]= v>0? v : 0; } }

/* ---------------- the law of the types from the seven cell means ---------------- */
/* E(m) = e^m - 1 - m = sum_{n >= 2} m^n / n!, from below (up = 0) or from above (up = 1); m >= 0 */
static double Efun(double m,int up){
    if(!(m>0)) return 0;
    if(m>600){ if(!up) return 0; iv_fail=1; return INFINITY; }
    I M=ip(m), t=iscale(isqr(M),0.5), s=t;                       /* m^2/2 */
    for(int n=3;n<=8;n++){ t=idiv(imul(t,M),ip((double)n)); s=iadd(s,t); }
    I ex=iexp_neg(M);                                            /* e^-m */
    if(!up){ double v=s.lo; if(ex.hi>0){ double w=dn_add(dn_add(dn_div(1.0,ex.hi),-1.0),-m); if(w>v) v=w; } return v>0? v:0; }
    if(!(ex.lo>0)){ iv_fail=1; return INFINITY; }
    double em=up_div(1.0,ex.lo);                                 /* >= e^m */
    double rem=up_mul(up_div(up_mul(t.hi,m),9.0),em);            /* sum_{n >= 9} m^n/n! <= (m^9/9!) e^m */
    double v=up_add(s.hi,rem), w=up_add(up_add(em,-1.0),-m); return w<v? w:v; }
/* Q[type] = sum over the patterns (0, 1, at least 2 points in each cell) that give the type, of the product of the
   weights 1, m, E(m). type: bit v set if N_v >= 2 (tau_v = 2). All terms are >= 0 and non-decreasing in every mean,
   so lower means give a lower bound and upper means an upper bound. */
static void qtypes(const double* q,int up,double* Q){
    double st[27]; for(int n=0;n<27;n++) st[n]=0; st[0]=1.0;
    for(int c=0;c<7;c++){ double m=q[c]; if(!(m>0)) continue; double w2=Efun(m,up), nw[27]; for(int n=0;n<27;n++) nw[n]=0;
        for(int n=0;n<27;n++){ double cur=st[n]; if(cur==0) continue; int nv[3]={n%3,(n/3)%3,n/9};
            for(int k=0;k<3;k++){ int a[3]; for(int v=0;v<3;v++){ a[v]=nv[v]; if(CM[c]>>v&1){ a[v]+=k; if(a[v]>2) a[v]=2; } }
                double w= k==0? 1.0 : (k==1? m : w2); int id=a[0]+3*a[1]+9*a[2];
                nw[id]= up? up_add(nw[id],up_mul(cur,w)) : dn_add(nw[id],dn_mul(cur,w)); } }
        for(int n=0;n<27;n++) st[n]=nw[n]; }
    for(int t=0;t<8;t++) Q[t]=0;
    for(int n=0;n<27;n++){ int t=((n%3)==2)|(((n/3)%3)==2)<<1|((n/9)==2)<<2; Q[t]= up? up_add(Q[t],st[n]) : dn_add(Q[t],st[n]); } }

/* ---------------- displacement of the corners inside a box ---------------- */
/* Triangle with sides a = |xy|, b = |xz|, c = |yz|, placed with y = (-c/2, 0), z = (c/2, 0), x = (xi, eta), then moved
   so that the centroid is at the origin: points P_v(p). Then turned about the origin by the angle
   theta(p) = g . (p - p0), g a vector of three plain doubles (ANY g gives a placement; the one used makes the corners
   move little): Q_v(p) = Rot(theta(p)) P_v(p), and Q_v(p0) = P_v(p0) is the reference triangle.
   dl[v] >= |Q_v(p) - Q_v(p0)| for every p of the box, p0 the centre: by the mean value theorem, for each coordinate,
   Q_v(p) - Q_v(p0) = M (p - p0) with a matrix M whose rows lie in the interval matrix
   Rot(theta) (J_v + P_v^perp g^T) over the box (J_v the Jacobian of P_v, P^perp = (-P_2, P_1)), and |M d| is convex
   in d, so its largest value is at a corner of the box. Returns 0 if the box touches the flat triangles.
   gout (if not NULL): the vector g. */
static int ROTATE=1;
static int disp(const double* e0,const double* e1,double* dl,double* gout){
    dl[0]=dl[1]=dl[2]=0; if(e0[0]==e1[0]&&e0[1]==e1[1]&&e0[2]==e1[2]) return 1;
    int sv=iv_fail; iv_fail=0; I A={e0[0],e1[0]}, B={e0[1],e1[1]}, C={e0[2],e1[2]};
    I her=imul(imul(iadd(iadd(A,B),C),isub(iadd(B,C),A)),imul(isub(iadd(A,C),B),isub(iadd(A,B),C)));
    if(!(her.lo>0)||!(A.lo>0)){ iv_fail=sv; return 0; }
    I xi=idiv(isub(isqr(A),isqr(B)),iscale(C,2.0)), s=iadd(xi,iscale(C,0.5)), eta=idiv(isqrt(her),iscale(C,2.0)), ce=imul(C,eta);
    if(!(eta.lo>0)){ iv_fail=sv; return 0; }
    I gx[3]={ idiv(A,C), ineg(idiv(B,C)), ineg(idiv(xi,C)) };
    I ge[3]={ idiv(imul(A,isub(C,s)),ce), idiv(imul(s,B),ce), ineg(idiv(imul(s,isub(ip(0.5),idiv(xi,C))),eta)) };
    double hw[3]; for(int m=0;m<3;m++) hw[m]=0.5*(e1[m]-e0[m]);        /* exact for the boxes used (dyadic ends) */
    I J[3][2][3]; I third=idiv(ip(1.0),ip(3.0)), half=ip(0.5);
    for(int m=0;m<3;m++){ I a=imul(gx[m],third), b=imul(ge[m],third);
        J[0][0][m]=iscale(a,2.0); J[0][1][m]=iscale(b,2.0);
        J[1][0][m]=ineg(a); J[1][1][m]=ineg(b); J[2][0][m]=ineg(a); J[2][1][m]=ineg(b);
        if(m==2){ J[1][0][m]=isub(J[1][0][m],half); J[2][0][m]=iadd(J[2][0][m],half); } }
    /* the turn */
    I P[3][2]; { I x3=imul(xi,third), e3=imul(eta,third), ch=iscale(C,0.5);
        P[0][0]=iscale(x3,2.0); P[0][1]=iscale(e3,2.0); P[1][0]=isub(ineg(ch),x3); P[1][1]=ineg(e3); P[2][0]=isub(ch,x3); P[2][1]=ineg(e3); }
    double g[3]={0,0,0};
    if(ROTATE){ double den=0, num[3]={0,0,0};                          /* plain doubles: g need not be exact */
        for(int v=0;v<3;v++){ double p0=0.5*(P[v][0].lo+P[v][0].hi), p1=0.5*(P[v][1].lo+P[v][1].hi); den+=p0*p0+p1*p1;
            for(int m=0;m<3;m++) num[m]+=p0*0.5*(J[v][1][m].lo+J[v][1][m].hi)-p1*0.5*(J[v][0][m].lo+J[v][0][m].hi); }
        for(int m=0;m<3;m++){ double t=-num[m]/den; g[m]= (t==t && fabs(t)<1e6)? t : 0; } }
    if(gout){ gout[0]=g[0]; gout[1]=g[1]; gout[2]=g[2]; }
    double th=0; for(int m=0;m<3;m++) th=up_add(th,up_mul(fabs(g[m]),hw[m]));          /* |theta| <= th on the box */
    I co={dn_add(1.0,-up_mul(0.5,up_mul(th,th))),1.0}, si={-th,th};                    /* cos theta >= 1 - theta^2/2, |sin theta| <= |theta| */
    for(int v=0;v<3;v++) for(int m=0;m<3;m++){ I gm=ip(g[m]);
        I n0=isub(J[v][0][m],imul(gm,P[v][1])), n1=iadd(J[v][1][m],imul(gm,P[v][0]));
        J[v][0][m]=isub(imul(co,n0),imul(si,n1)); J[v][1][m]=iadd(imul(si,n0),imul(co,n1)); }
    for(int v=0;v<3;v++){ double best=0;
        for(int sg=0;sg<4;sg++){ double d2=0;
            for(int k=0;k<2;k++){ I acc=ip(0.0);
                for(int m=0;m<3;m++){ I t=iscale(J[v][k][m],hw[m]); if((m==1&&(sg&1))||(m==2&&(sg&2))) t=ineg(t); acc=iadd(acc,t); }
                double mg=fmax(fabs(acc.lo),fabs(acc.hi)); d2=up_add(d2,up_mul(mg,mg)); }
            if(d2>best) best=d2; }
        dl[v]=nextafter(sqrt(best),INFINITY); }
    int ok=!iv_fail; iv_fail=sv; return ok; }

/* ---------------- one box ---------------- */
typedef struct { double lo, hi; int status; long nlev, nT, nU; double dl[3]; double hs[8]; } BoxOut;   /* status: 0 nothing there, 1 cut or failed, 2 evaluated */
static int CORNERS=1;                /* 1: the credit is taken at the eight corners of the box (multilinear weights), 0: at the upper ends only */
static int shell_of(double x0,double x1){ for(int k=1;k<=K;k++) if(x1<=RHO20[k]){ if(x0<RHO20[k-1]){ fprintf(stderr,"box side holds a radius\n"); exit(1); } return k; }
    if(x0<RHO20[K]){ fprintf(stderr,"box side holds a radius\n"); exit(1); } return K+1; }
static inline int imaxr(int v,int i,int j){ return G.rad[v][i]>=G.rad[v][j]? i : j; }
static inline double min3(double a,double b,double c){ double m= a<b? a:b; return m<c? m:c; }
/* e0 < e1: the box (e0, e1] in a, b, c (units of 1/20); e0 = e1: one triangle. both: also an upper value (hi) of the same sum; it is an
   upper bound of H for single triangles only.
   Result: lo <= integral of a b c H 8 pi^2 over the part a < b < c of the box (for a single triangle: lo <= H <= hi).
   For a box the bound is, at every triangle p of the box (NOTE2.md, sections 3 and 4), with d_k = e1_k - p_k and h_k the sides,
       H(p) >= sum over the eight sets S of sides of  hs[S] * prod_{k in S} (d_k / h_k) * prod_{k not in S} (1 - d_k / h_k),
   hs[S] the lower end of the sum with the credit of the corner S of the box. */
static void box_eval(const double* e0,const double* e1,int both,BoxOut* out){
    out->lo=0; out->hi=0; out->status=0; out->nlev=0; out->nT=0; out->nU=0; out->dl[0]=out->dl[1]=out->dl[2]=0; for(int q=0;q<8;q++) out->hs[q]=0;
    int dab=0, dbc=0;
    int point= e0[0]==e1[0]&&e0[1]==e1[1]&&e0[2]==e1[2];
    double sym=1.0;
    if(!point){
        if(e0[2]>=e1[0]+e1[1]) return;                                  /* no triangle (sums of dyadic numbers: exact) */
        if(e0[0]>=e1[1]||e0[1]>=e1[2]) return;                          /* a < b < c nowhere */
        int ab= e0[0]==e0[1]&&e1[0]==e1[1], bc= e0[1]==e0[2]&&e1[1]==e1[2];
        if((!ab&&!(e1[0]<=e0[1]))||(!bc&&!(e1[1]<=e0[2]))){ out->status=1; return; }      /* ranges that overlap partly: not used by the driver */
        sym= (ab&&bc)? 1.0/6.0 : ((ab||bc)? 0.5 : 1.0); dab=ab; dbc=bc; }
    if(50.0*e0[2]>=2.0*(double)FMAX){ return; }                         /* c >= 2F: gt = 0 */
    out->status=1;
    if(!(e0[0]>0)) return;
    if(!point && !(e1[2]<e0[0]+e0[1])) return;                          /* the box must lie inside c < a + b */
    double dl[3]; if(!disp(e0,e1,dl,NULL)) return;
    out->dl[0]=dl[0]; out->dl[1]=dl[1]; out->dl[2]=dl[2];
    int sa=shell_of(e0[0],e1[0]), sb=shell_of(e0[1],e1[1]), sc=shell_of(e0[2],e1[2]);
    /* credit in units of 1/1000 (exact: multiples of 2^-20 below 2^12). GT[S][tau][t]: the credit at the corner of the box where the
       sides of the set S (bit 0: a, 1: b, 2: c) are at their LOWER ends and the others at their upper ends, and 0 where the credit at
       the upper ends (S = 0) is 0. NS = 1: upper ends only. */
    static double GT[8][8][KMAX+2][KMAX+2][KMAX+2]; static unsigned char SAME[8][KMAX+2][KMAX+2][KMAX+2];
    #pragma omp threadprivate(GT,SAME)
    int NS= (point||!CORNERS)? 1 : 8;
    double fx[2][KMAX+2], fy[2][KMAX+2], fz[2][KMAX+2];
    for(int t=1;t<=K+1;t++){ int mn;
        fx[0][t]=F1000[sa][sb][t]; mn= sa<t? sa:t; fx[1][t]=F1000[mn][t][t];
        fy[0][t]=F1000[sa][sc][t]; fy[1][t]=F1000[mn][t][t];
        fz[0][t]=F1000[sb][sc][t]; mn= sb<t? sb:t; fz[1][t]=F1000[mn][t][t]; }
    double A1=50.0*e1[0], B1=50.0*e1[1], C1=50.0*e1[2], HA=50.0*(e1[0]-e0[0]), HB=50.0*(e1[1]-e0[1]), HC=50.0*(e1[2]-e0[2]); int any=0;
    /* The table is monotone (checked when it is read), so the credit at the upper ends is non-decreasing in the three shells, and the
       shells with positive credit lie in a block t_v >= LO[tau][v]. Only this block and a margin of zeros are filled and used. (If
       positive credits were missed by this, the function used would only be smaller: still a valid bound.) */
    int LO[8][3], lmin[3]={K+2,K+2,K+2};
    for(int tau=0;tau<8;tau++){ int ux=tau&1, uy=tau>>1&1, uz=tau>>2&1; const double *X=fx[ux], *Y=fy[uy], *Z=fz[uz];
        int* lo=LO[tau]; lo[0]=lo[1]=lo[2]=K+2;
        for(int t=1;t<=K+1;t++) if(min3(X[t]+Y[K+1]-A1,X[t]+Z[K+1]-B1,Y[K+1]+Z[K+1]-C1)>0){ lo[0]=t; break; }
        for(int t=1;t<=K+1;t++) if(min3(X[K+1]+Y[t]-A1,X[K+1]+Z[K+1]-B1,Y[t]+Z[K+1]-C1)>0){ lo[1]=t; break; }
        for(int t=1;t<=K+1;t++) if(min3(X[K+1]+Y[K+1]-A1,X[K+1]+Z[t]-B1,Y[K+1]+Z[t]-C1)>0){ lo[2]=t; break; }
        if(lo[0]>K+1||lo[1]>K+1||lo[2]>K+1){ lo[0]=lo[1]=lo[2]=K+2; continue; }
        any=1; for(int v=0;v<3;v++) if(lo[v]<lmin[v]) lmin[v]=lo[v];
        for(int tx=lo[0]-1;tx<=K+1;tx++) for(int ty=lo[1]-1;ty<=K+1;ty++) for(int tz=lo[2]-1;tz<=K+1;tz++){ double g=0, va=0, vb=0, vc=0;
            if(tx>=lo[0]&&ty>=lo[1]&&tz>=lo[2]){ va=X[tx]+Y[ty]-A1; vb=X[tx]+Z[tz]-B1; vc=Y[ty]+Z[tz]-C1; g=min3(va,vb,vc); if(g<0) g=0; }
            GT[0][tau][tx][ty][tz]=g;
            /* SAME[tau][t] = k + 1 if bracket k is the least by more than every side of the box (then it is the least at all eight
               corners), 0 otherwise or where the credit is 0 */
            int same=0;
            if(g>0 && NS>1){ double va1=va+HA, vb1=vb+HB, vc1=vc+HC;
                if(va1<vb&&va1<vc) same=1; else if(vb1<va&&vb1<vc) same=2; else if(vc1<va&&vc1<vb) same=3;
                GT[1][tau][tx][ty][tz]=min3(va1,vb,vc); GT[2][tau][tx][ty][tz]=min3(va,vb1,vc); GT[3][tau][tx][ty][tz]=min3(va1,vb1,vc); GT[4][tau][tx][ty][tz]=min3(va,vb,vc1);
                GT[5][tau][tx][ty][tz]=min3(va1,vb,vc1); GT[6][tau][tx][ty][tz]=min3(va,vb1,vc1); GT[7][tau][tx][ty][tz]=min3(va1,vb1,vc1); }
            else for(int S=1;S<NS;S++) GT[S][tau][tx][ty][tz]=0.0;
            SAME[tau][tx][ty][tz]=(unsigned char)same; } }
    out->status=2; if(!any) return;
    /* the reference triangle and the radii */
    geo_alloc(); double p0[3]; for(int q=0;q<3;q++) p0[q]= point? e0[q] : 0.5*(e0[q]+e1[q]);      /* exact */
    G.Da=ip(p0[0]); G.Db=ip(p0[1]); G.Dc=ip(p0[2]); G.NR=2*K+6; G.IRL=2*K+2; G.IRH=2*K+3; G.IBP=2*K+4; G.IBM=2*K+5; G.nT=0; G.nU=0;
    memset(G.uf,0,(size_t)NRMAX*NRMAX*NRMAX); memset(G.lf,0,sizeof G.lf);
    /* type radius of a corner: the table radius rho_(m_v), m_v = shell of its longer side (x: b; y, z: c). m_v = K + 1: the corner has
       type 2 always (forced); then both radii are 0 here, so that no cell contains the corner, and the types are moved below. */
    int mv[3]={sb,sc,sc}, forced=0; double dyz=fmax(dl[1],dl[2]);
    for(int v=0;v<3;v++){
        for(int k=0;k<=K;k++){ G.rad[v][k]=up_add((double)RHO20[k],dl[v]); double r=dn_add((double)RHO20[k],-dl[v]); G.rad[v][K+1+k]= r>0? r:0; }
        if(mv[v]<=K){ double r=dn_add((double)RHO20[mv[v]],-dl[v]); G.rad[v][G.IRL]= r>0? r:0; G.rad[v][G.IRH]=up_add((double)RHO20[mv[v]],dl[v]); }
        else { G.rad[v][G.IRL]=0; G.rad[v][G.IRH]=0; forced|=1<<v; }
        G.rad[v][G.IBP]=up_add(e1[1],dyz); double r=dn_add(e0[1],-dyz); G.rad[v][G.IBM]= r>0? r:0; }
    /* the sum over the levels, for every corner S */
    double sumlo[8]={0,0,0,0,0,0,0,0}, sumhi=0;
    for(int lx=lmin[0];lx<=K+1;lx++) for(int ly=lmin[1];ly<=K+1;ly++) for(int lz=lmin[2];lz<=K+1;lz++){
        double d[8][8]; int pos=0, neg=0, live[8];
        for(int tau=0;tau<8;tau++){ double (*g)[KMAX+2][KMAX+2]=GT[0][tau];
            if(lx<LO[tau][0]||ly<LO[tau][1]||lz<LO[tau][2]){ live[tau]=0; continue; }
            /* all eight values are >= 0; if their sum is 0, the differences of every corner S vanish here */
            double s8=g[lx][ly][lz]+g[lx-1][ly][lz]+g[lx][ly-1][lz]+g[lx][ly][lz-1]+g[lx-1][ly-1][lz]+g[lx-1][ly][lz-1]+g[lx][ly-1][lz-1]+g[lx-1][ly-1][lz-1];
            live[tau]= s8>0; if(!live[tau]) continue;
            /* one bracket is the least at all eight corners of the box for all eight neighbours: then for every S the function is
               (a sum of two functions of single shells) + constant on the block, and its third difference is 0 */
            { unsigned char (*c)[KMAX+2][KMAX+2]=SAME[tau]; int c0=c[lx][ly][lz];
              if(c0 && c[lx-1][ly][lz]==c0 && c[lx][ly-1][lz]==c0 && c[lx][ly][lz-1]==c0 && c[lx-1][ly-1][lz]==c0 && c[lx-1][ly][lz-1]==c0 && c[lx][ly-1][lz-1]==c0 && c[lx-1][ly-1][lz-1]==c0){ live[tau]=0; continue; } }
            for(int S=0;S<NS;S++){ g=GT[S][tau];
                double dd=g[lx][ly][lz]-g[lx-1][ly][lz]-g[lx][ly-1][lz]-g[lx][ly][lz-1]+g[lx-1][ly-1][lz]+g[lx-1][ly][lz-1]+g[lx][ly-1][lz-1]-g[lx-1][ly-1][lz-1];   /* exact */
                d[S][tau]=dd; if(dd>0) pos=1; else if(dd<0) neg=1; } }
        if(!pos&&!neg) continue;
        out->nlev++;
        int l[3]={lx,ly,lz}; double Slo[8], Shi[8]; for(int t=0;t<8;t++){ Slo[t]=0; Shi[t]=INFINITY; }
        if(pos||both){                                   /* lower ends: inner cells, larger lens, larger union */
            int e[3], m[3], x[3]; for(int v=0;v<3;v++){ e[v]=l[v]-1; m[v]=imaxr(v,e[v],G.IRL); x[v]=imaxr(v,e[v],G.IRH); }
            double q[7], Q[8]; cells(+1,e,m,x,0,q); for(int c=0;c<7;c++) q[c]=dn_div(q[c],8000.0);
            qtypes(q,0,Q); I w=Wget(+1,x[0],x[1],x[2]); I xx; xx.lo=xx.hi=up_div(w.hi,8000.0); double E=iexp_neg(xx).lo;
            for(int t=0;t<8;t++) Slo[t]=0;
            for(int t=0;t<8;t++) if(!(t&forced)) Slo[t|forced]=dn_mul(E,Q[t]); }          /* Q[t] = 0 for the t that meet forced */
        if(neg||both){                                   /* upper ends: outer cells, smaller lens, smaller union */
            int e[3], m[3], x[3]; for(int v=0;v<3;v++){ e[v]=K+1+l[v]-1; m[v]=imaxr(v,e[v],G.IRH); x[v]=imaxr(v,e[v],G.IRL); }
            double q[7], Q[8]; cells(-1,e,m,x,1,q); for(int c=0;c<7;c++) q[c]=up_div(q[c],8000.0);
            qtypes(q,1,Q); I w=Wget(-1,x[0],x[1],x[2]); I xx; xx.lo=xx.hi=dn_div(w.lo,8000.0); double E=iexp_neg(xx).hi;
            for(int t=0;t<8;t++) Shi[t]=0;
            for(int t=0;t<8;t++) if(!(t&forced)) Shi[t|forced]=up_mul(E,Q[t]); }
        for(int t=0;t<8;t++){ if(!live[t]) continue;
            for(int S=0;S<NS;S++){ double dd=d[S][t];
                if(dd>0){ sumlo[S]=dn_add(sumlo[S],dn_mul(dd,Slo[t])); if(both&&!S) sumhi=up_add(sumhi,up_mul(dd,Shi[t])); }
                else if(dd<0){ sumlo[S]=dn_add(sumlo[S],-up_mul(-dd,Shi[t])); if(both&&!S) sumhi=up_add(sumhi,-dn_mul(-dd,Slo[t])); } } } }
    out->nT=G.nT; out->nU=G.nU;
    double hs[8]; for(int S=0;S<8;S++){ hs[S]= (S<NS && sumlo[S]>0)? dn_div(sumlo[S],1000.0) : 0; out->hs[S]=hs[S]; }
    if(point){ out->lo=hs[0]; out->hi=up_div(sumhi,1000.0); return; }
    /* a box on a diagonal: only the part a < b (b < c) of it is in the domain; take the least value over the corners that the
       exchange of the equal sides maps to each other (NOTE2.md, section 5) */
    for(int round=0;round<3 && NS==8;round++) for(int S=0;S<8;S++){
        if(dab){ int S2=(S&4)|((S&1)<<1)|((S>>1)&1); double m=fmin(hs[S],hs[S2]); hs[S]=hs[S2]=m; }
        if(dbc){ int S2=(S&1)|((S&2)<<1)|((S>>1)&2); double m=fmin(hs[S],hs[S2]); hs[S]=hs[S2]=m; } }
    /* weights: integral over the box of a b c lambda_S, lambda_S = prod_{k in S} (e1_k - p_k)/h_k * prod_{k not in S} (1 - (e1_k - p_k)/h_k):
       per side  e1 h / 2 - h^2 / 3  (k in S)  or  e1 h / 2 - h^2 / 6  (k not in S); their sum is (e1^2 - e0^2)/2. */
    I tot=ip(0.0);
    if(NS==1){ I w=ip(1.0); for(int q=0;q<3;q++) w=imul(w,iscale(isub(isqr(ip(e1[q])),isqr(ip(e0[q]))),0.5)); tot=imul(w,ip(hs[0])); }
    else { I wk[3][2]; for(int q=0;q<3;q++){ I h=isub(ip(e1[q]),ip(e0[q])), eh=iscale(imul(ip(e1[q]),h),0.5), h2=isqr(h);
               wk[q][1]=isub(eh,idiv(h2,ip(3.0))); wk[q][0]=isub(eh,idiv(h2,ip(6.0))); }
           for(int S=0;S<8;S++){ I w=imul(imul(wk[0][S&1],wk[1][S>>1&1]),wk[2][S>>2&1]); if(w.lo<0) w.lo=0; tot=iadd(tot,imul(w,ip(hs[S]))); }
           /* the rule with the upper ends alone is also a bound: take the larger */
           I w=ip(1.0); for(int q=0;q<3;q++) w=imul(w,iscale(isub(isqr(ip(e1[q])),isqr(ip(e0[q]))),0.5)); w=imul(w,ip(hs[0])); if(w.lo>tot.lo) tot=w; }
    I c=idiv(imul(iscale(isqr(IPI),8.0),ip(sym)),ip(64000000.0));
    out->lo=dn_mul(c.lo, tot.lo>0? tot.lo : 0);
    if(both){ I w=ip(1.0); for(int q=0;q<3;q++) w=imul(w,iscale(isub(isqr(ip(e1[q])),isqr(ip(e0[q]))),0.5)); out->hi=up_mul(up_mul(c.hi,w.hi),up_div(sumhi,1000.0)); } }

/* ---------------- a unit cell ---------------- */
typedef struct { double sum; long nbox, ncut, nlev, nT; } Acc;
static int XD=2;
static void rec(const double* e0,const double* e1,int extra,Acc* acc){
    BoxOut o; box_eval(e0,e1,0,&o);
    if(o.status==0) return;
    if(o.status==2){ acc->sum=dn_add(acc->sum,o.lo); acc->nbox++; acc->nlev+=o.nlev; acc->nT+=o.nT; return; }
    if(extra<=0){ acc->ncut++; return; }
    for(int m=0;m<8;m++){ double f0[3], f1[3];
        for(int q=0;q<3;q++){ double mid=0.5*(e0[q]+e1[q]); if(m>>q&1){ f0[q]=mid; f1[q]=e1[q]; } else { f0[q]=e0[q]; f1[q]=mid; } }
        rec(f0,f1,extra-1,acc); } }
static void unit_cell(int i,int j,int k,int depth,Acc* acc){
    int n=1<<depth; double h=1.0/n;                              /* exact */
    for(int u=0;u<n;u++) for(int v=0;v<n;v++) for(int w=0;w<n;w++){
        double e0[3]={i+u*h,j+v*h,k+w*h}, e1[3]={i+(u+1)*h,j+(v+1)*h,k+(w+1)*h};
        if(i==j && u>v) continue; if(j==k && v>w) continue;      /* a < b < c nowhere in such a part */
        rec(e0,e1,XD,acc); } }

int main(int argc,char** argv){
    if(argc<3){ fprintf(stderr,"usage: see the head of the source\n"); return 1; }
    iv_init(); read_table(argv[1]); geom_init();
    if(getenv("ROTATE")) ROTATE=atoi(getenv("ROTATE"));
    if(getenv("CORNERS")) CORNERS=atoi(getenv("CORNERS"));
    if(iv_fail){ fprintf(stderr,"table of cosines failed\n"); return 3; }
    if(!strcmp(argv[2],"POINT")){ if(argc<6) return 1; double e[3]; for(int q=0;q<3;q++){ fesetround(FE_TONEAREST); e[q]=20.0*atof(argv[3+q]); iv_init(); }
        BoxOut o; box_eval(e,e,1,&o);
        printf("POINT %s: sides/20 = %.17g %.17g %.17g  status %d  H in [%.10f, %.10f]  levels %ld  triple volumes %ld  fail %d\n",VERSION,e[0],e[1],e[2],o.status,o.lo,o.hi,o.nlev,o.nT,iv_fail); return iv_fail; }
    if(!strcmp(argv[2],"BOX")){ if(argc<9) return 1; double e0[3], e1[3]; for(int q=0;q<3;q++){ e0[q]=atof(argv[3+2*q]); e1[q]=atof(argv[4+2*q]); }
        BoxOut o; double T0=omp_get_wtime(); box_eval(e0,e1,1,&o); double T1=omp_get_wtime();
        printf("BOX %s: (%.10g, %.10g] x (%.10g, %.10g] x (%.10g, %.10g] /20  status %d  displacements %.6f %.6f %.6f  integral >= %.10e  (upper value of the sum at the upper ends %.10e)  levels %ld  unions %ld  triple volumes %ld  %.4f s  fail %d\n",
            VERSION,e0[0],e1[0],e0[1],e1[1],e0[2],e1[2],o.status,o.dl[0],o.dl[1],o.dl[2],o.lo,o.hi,o.nlev,o.nU,o.nT,T1-T0,iv_fail);
        printf("PARTS"); for(int S=0;S<8;S++) printf(" %.12e",o.hs[S]); printf("\n"); return iv_fail; }
    if(!strcmp(argv[2],"DISP")){ if(argc<9) return 1; double e0[3], e1[3], dl[3], g[3]; for(int q=0;q<3;q++){ e0[q]=atof(argv[3+2*q]); e1[q]=atof(argv[4+2*q]); }
        int ok=disp(e0,e1,dl,g); printf("DISP %d %.17g %.17g %.17g %.17g %.17g %.17g\n",ok,dl[0],dl[1],dl[2],g[0],g[1],g[2]); return 0; }
    if(!strcmp(argv[2],"CELL")){ if(argc<7) return 1; if(getenv("XD")) XD=atoi(getenv("XD"));      /* one unit cell: value, counts, time */
        Acc a={0,0,0,0,0}; double T0=omp_get_wtime(); unit_cell(atoi(argv[3]),atoi(argv[4]),atoi(argv[5]),atoi(argv[6]),&a);
        printf("CELL %s: %s %s %s depth %s: >= %.10e (%a)  boxes %ld  left out %ld  levels %ld  triple volumes %ld  %.2f s  fail %d\n",VERSION,argv[3],argv[4],argv[5],argv[6],a.sum,a.sum,a.nbox,a.ncut,a.nlev,a.nT,omp_get_wtime()-T0,iv_fail); return iv_fail; }
    if(!strcmp(argv[2],"MAP")){                                           /* no bounds: midpoint values at 8 points per unit cell, to choose depths */
        int NI=(int)((2*FMAX+49)/50); if(50L*NI<2*FMAX) NI++;
        static int CJ[40000][3]; int nc2=0; for(int i=0;i<NI;i++) for(int j=i;j<NI;j++) for(int k=j;k<NI && k<i+j+2;k++){ CJ[nc2][0]=i; CJ[nc2][1]=j; CJ[nc2][2]=k; nc2++; }
        double* est=calloc(nc2,sizeof(double)); double* tim=calloc(nc2,sizeof(double));
        #pragma omp parallel for schedule(dynamic,4)
        for(int id=0;id<nc2;id++){ iv_init(); iv_fail=0; double s=0, t0=omp_get_wtime();
            for(int m=0;m<8;m++){ double e[3]; for(int q=0;q<3;q++) e[q]=CJ[id][q]+((m>>q&1)? 0.75:0.25);
                if(!(e[0]<=e[1]&&e[1]<=e[2]&&e[2]<e[0]+e[1])) continue; BoxOut o; box_eval(e,e,1,&o); if(o.status!=2||!(o.hi<1e300)) continue;
                double sy= (e[0]==e[1]&&e[1]==e[2])? 1.0/6.0 : ((e[0]==e[1]||e[1]==e[2])? 0.5 : 1.0);      /* a part on a diagonal counts half (a sixth) */
                s+=sy*78.95683520871486*e[0]*e[1]*e[2]/64000000.0*0.125*0.5*(o.lo+o.hi); }
            est[id]=s; tim[id]=omp_get_wtime()-t0; }
        double S=0; for(int id=0;id<nc2;id++){ S+=est[id]; printf("%d %d %d %.6e %.3f\n",CJ[id][0],CJ[id][1],CJ[id][2],est[id],tim[id]); }
        printf("# MAP %s: sum of the estimates %.8f (not a bound)\n",VERSION,S); return 0; }
    if(strcmp(argv[2],"RUN")||argc<4){ fprintf(stderr,"usage: see the head of the source\n"); return 1; }
    int depth0=atoi(argv[3]); const char* planf= argc>4&&strcmp(argv[4],"-")? argv[4] : NULL; const char* ckf= argc>5? argv[5] : NULL;
    if(getenv("XD")) XD=atoi(getenv("XD"));
    int NI=(int)((2*FMAX+49)/50); if(50L*NI<2*FMAX) NI++;                   /* unit cells with lower end below 2F (in units of 1/20) */
    static int CI[40000][4]; int ncell=0;
    for(int i=0;i<NI;i++) for(int j=i;j<NI;j++) for(int k=j;k<NI && k<i+j+2;k++){ CI[ncell][0]=i; CI[ncell][1]=j; CI[ncell][2]=k; CI[ncell][3]=depth0; ncell++; }
    unsigned long long plansum=1469598103934665603ULL; int nplan=0;
    if(planf){ FILE* f=fopen(planf,"r"); if(!f){ fprintf(stderr,"cannot open %s\n",planf); return 1; } char line[256];
        while(fgets(line,sizeof line,f)){ for(const unsigned char* p=(const unsigned char*)line;*p;p++){ plansum^=*p; plansum*=1099511628211ULL; }
            int i,j,k,dd; if(line[0]=='#'||sscanf(line,"%d %d %d %d",&i,&j,&k,&dd)!=4) continue;
            for(int id=0;id<ncell;id++) if(CI[id][0]==i&&CI[id][1]==j&&CI[id][2]==k){ if(dd>=0&&dd<=12){ CI[id][3]=dd; nplan++; } break; } }
        fclose(f); }
    char TAG[96]; snprintf(TAG,sizeof TAG,"%s/NT%d/XD%d/R%dC%d/T%016llx",VERSION,NT,XD,ROTATE,CORNERS,TABSUM);
    printf("%s  table %s (FNV-1a %016llx) K %d classes %d (monotone) radii/20:",VERSION,argv[1],TABSUM,K,NCL); for(int k=1;k<=K;k++) printf(" %d",RHO20[k]);
    printf("\nturn %d, corners %d, slices NT %d, arccos table MA %d, extra cuts XD %d, depth %d, plan %s (%d cells, FNV-1a %016llx), unit cells %d (sides below %d/20)\n",ROTATE,CORNERS,NT,MA,XD,depth0,planf?planf:"none",nplan,plansum,ncell,NI); fflush(stdout);
    double* val=calloc(ncell,sizeof(double)); char* done=calloc(ncell,1); long* nb=calloc(ncell,sizeof(long)); long* nc=calloc(ncell,sizeof(long)); long* nt=calloc(ncell,sizeof(long));
    if(ckf){ FILE* f=fopen(ckf,"r"); if(f){ char line[512]; int n=0;
            while(fgets(line,sizeof line,f)){ char tag[96]; int id,i,j,k,dd; double v; long b,c,t;
                if(sscanf(line,"%95s %d %d %d %d %d %la %ld %ld %ld",tag,&id,&i,&j,&k,&dd,&v,&b,&c,&t)!=10) continue;
                if(strcmp(tag,TAG)||id<0||id>=ncell||CI[id][0]!=i||CI[id][1]!=j||CI[id][2]!=k||CI[id][3]!=dd||!(v>=0)) continue;
                val[id]=v; nb[id]=b; nc[id]=c; nt[id]=t; done[id]=1; n++; }
            fclose(f); printf("progress file %s: %d cells read\n",ckf,n); fflush(stdout); } }
    int fail=0; double T0=omp_get_wtime(); FILE* ck= ckf? fopen(ckf,"a") : NULL;
    #pragma omp parallel for schedule(dynamic,1)
    for(int id=0;id<ncell;id++){ if(done[id]) continue; iv_init(); iv_fail=0;
        Acc a={0,0,0,0,0}; unit_cell(CI[id][0],CI[id][1],CI[id][2],CI[id][3],&a);
        if(iv_fail){
            #pragma omp atomic write
            fail=1; }
        val[id]=a.sum; nb[id]=a.nbox; nc[id]=a.ncut; nt[id]=a.nT;
        if(ck && !iv_fail){
            #pragma omp critical
            { fprintf(ck,"%s %d %d %d %d %d %a %ld %ld %ld\n",TAG,id,CI[id][0],CI[id][1],CI[id][2],CI[id][3],a.sum,a.nbox,a.ncut,a.nT); fflush(ck); } } }
    if(ck) fclose(ck);
    iv_init(); double S=0; long B=0,C=0,T=0;
    /* part sums: by the cell of the longest side */
    for(int k=0;k<NI;k++){ double s=0; long b=0; for(int id=0;id<ncell;id++) if(CI[id][2]==k){ s=dn_add(s,val[id]); b+=nb[id]; }
        printf("part c in (%d/20, %d/20]: >= %.12f  (%a)  boxes %ld\n",k,k+1,s,s,b); S=dn_add(S,s); }
    for(int id=0;id<ncell;id++){ B+=nb[id]; C+=nc[id]; T+=nt[id]; }
    if(fail){ printf("FAILED: an interval operation was undefined\n"); return 3; }
    printf("RESULT %s: G >= %.10f  (%a)   (depth %d, plan %s; NT %d; %ld boxes, %ld boxes left out, %ld triple volumes, ambiguous lenses %ld, %.0f s, %d threads)\n",
        VERSION,S,S,depth0,planf?planf:"none",NT,B,C,T,GEOM_AMB,omp_get_wtime()-T0,omp_get_max_threads());
    return 0; }
