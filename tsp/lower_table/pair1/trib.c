/* Program B (NOTE_LOW.md, section 6): a lower bound of G(f), the term of the closed triples.
   usage: trib table.txt LMIN LMAX TAU [checkpoint]            full sum over the unit cells
          trib table.txt UTEST d12 d13 d23 r1 r2 r3            enclosures of T and U at one triangle (lengths in units of 1/20)
          trib table.txt POINT a b c                           the rule at the box [a,a] x [b,b] x [c,c]: lower and upper value of H
          trib table.txt BOX a0 a1 b0 b1 c0 c1 LMIN LMAX TAU   the sum over one box
   Compile with -DNT=n for n slices in the intersection of three balls (default 24; 48 slices raise G_lo by 0.0000024 at 1.5 times the cost, finer boxes pay more).
   With the environment variable NOPART2=1 the second part (NOTE_LOW.md section 6: the sides inside a box) is left out.
   With the environment variable NOTHM=1 the union volumes are bounded over a box without the quoted theorem (comparison).
   Units inside the program: lengths in units of 1/20, so the radii are integers and all box ends are dyadic numbers
   (exact doubles). Volumes are then in units of 1/8000, the table in units of 1/1000.
   Sides: e[0] = a = |x2 x3|, e[1] = b = |x1 x3|, e[2] = c = |x1 x2|; vertex i has the two sides other than e[i].
   All bounds use iv.h (rounding mode FE_DOWNWARD, upper ends by negation).
   Compile: gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp trib.c -o trib -lm */
#include "iv.h"
#include "ivx.h"
#include <omp.h>
#include <string.h>
#define VERSION "trib-4"
#define KMAX 10
#define CMAX 286
static int K, NCL, RHO20[KMAX+2]; static long F1000[CMAX], FMAX=0;
static int CLS[CMAX][3], CIDX[KMAX+2][KMAX+2][KMAX+2];
static I OMEGA; static long AMB=0;

static int cidx(int a,int b,int c){ int t; if(a>b){t=a;a=b;b=t;} if(b>c){t=b;b=c;c=t;} if(a>b){t=a;a=b;b=t;} return CIDX[a][b][c]; }
static void build_classes(void){ NCL=0;
    for(int a=1;a<=K+1;a++) for(int b=a;b<=K+1;b++) for(int c=b;c<=K+1;c++){ CLS[NCL][0]=a; CLS[NCL][1]=b; CLS[NCL][2]=c; CIDX[a][b][c]=NCL++; } }
static void read_table(const char* fn){ FILE* f=fopen(fn,"r"); if(!f){ fprintf(stderr,"cannot open %s\n",fn); exit(1); }
    char line[256]; int got=0, haveK=0, haveR=0; static int seen[CMAX];
    while(fgets(line,sizeof line,f)){ if(line[0]=='#'||line[0]=='\n') continue;
        if(!strncmp(line,"K ",2)){ K=atoi(line+2); if(K<1||K>KMAX){ fprintf(stderr,"bad K\n"); exit(1); } build_classes(); haveK=1; continue; }
        if(!strncmp(line,"RHO20 ",6)){ if(!haveK){ fprintf(stderr,"K first\n"); exit(1); } char* p=line+6; RHO20[0]=0;
            for(int k=1;k<=K;k++){ RHO20[k]=(int)strtol(p,&p,10); if(RHO20[k]<=RHO20[k-1]){ fprintf(stderr,"radii not increasing\n"); exit(1); } } haveR=1; continue; }
        if(!haveR){ fprintf(stderr,"RHO20 line first\n"); exit(1); }
        int a,b,c; long v; if(sscanf(line,"%d %d %d %ld",&a,&b,&c,&v)!=4 || a<1||a>b||b>c||c>K+1){ fprintf(stderr,"bad line: %s",line); exit(1); }
        int id=CIDX[a][b][c]; if(seen[id]){ fprintf(stderr,"class twice\n"); exit(1); } seen[id]=1; F1000[id]=v; got++; if(v>FMAX) FMAX=v; }
    fclose(f); if(!haveK||!haveR){ fprintf(stderr,"table without K or RHO20 line\n"); exit(1); } if(got!=NCL){ fprintf(stderr,"table has %d of %d classes\n",got,NCL); exit(1); }
    for(int c=0;c<NCL;c++) for(int q=0;q<3;q++){ int v[3]={CLS[c][0],CLS[c][1],CLS[c][2]}; if(v[q]==K+1) continue; v[q]++;
        int d=cidx(v[0],v[1],v[2]); if(F1000[d]<F1000[c]){ fprintf(stderr,"TABLE NOT MONOTONE at class %d %d %d: stop\n",CLS[c][0],CLS[c][1],CLS[c][2]); exit(2); } } }

/* ---- arccos by a table of enclosed cosines ---- */
#define MA 262144
static double COSLO[MA+1], COSHI[MA+1], THLO[MA+1], THHI[MA+1];      /* COSLO[i] <= cos(pi i/MA) <= COSHI[i], THLO[i] <= pi i/MA <= THHI[i] */
static void icossin(I a,I* c,I* s){ I a2=isqr(a); I tc=ip(1.0), ts=a; I sc=tc, ss=ts;       /* as in corner_rej2w.c: a^2 < 12 */
    for(int k=1;k<=24;k++){ tc=idiv(imul(tc,a2),ip((double)(2*k-1)*(2*k))); ts=idiv(imul(ts,a2),ip((double)(2*k)*(2*k+1)));
        if(k&1){ sc=isub(sc,tc); ss=isub(ss,ts); } else { sc=iadd(sc,tc); ss=iadd(ss,ts); } }
    I tc2=idiv(imul(tc,a2),ip(49.0*50)), ts2=idiv(imul(ts,a2),ip(50.0*51));
    double ec=fmax(fabs(tc2.lo),fabs(tc2.hi)), es=fmax(fabs(ts2.lo),fabs(ts2.hi));
    sc.lo=dn_add(sc.lo,-ec); sc.hi=up_add(sc.hi,ec); ss.lo=dn_add(ss.lo,-es); ss.hi=up_add(ss.hi,es);
    if(sc.lo<-1) sc.lo=-1; if(sc.hi>1) sc.hi=1; if(ss.lo<-1) ss.lo=-1; if(ss.hi>1) ss.hi=1; *c=sc; *s=ss; }
static void build_acos(void){ for(int i=0;i<=MA;i++){ I th=idiv(iscale(IPI,(double)i),ip((double)MA)); I c,s; icossin(th,&c,&s);
        COSLO[i]=c.lo; COSHI[i]=c.hi; THLO[i]=th.lo; THHI[i]=th.hi; } THLO[0]=0; THHI[0]=0; }
/* lower bound of arccos(u): an angle pi i/MA whose cosine is surely >= u */
static double acos_lo(double u){ if(!(u<1)) return 0; if(u<=-1) return THLO[MA];
    int i=(int)(acos(u)/3.141592653589793*MA)-1; if(i<0) i=0; if(i>MA) i=MA;            /* only a guess */
    while(i>0 && !(COSLO[i]>=u)) i--; if(!(COSLO[i]>=u)) return 0;
    while(i<MA && COSLO[i+1]>=u) i++;
    return THLO[i]; }
/* upper bound of arccos(u): an angle pi i/MA whose cosine is surely <= u */
static double acos_hi(double u){ if(!(u>-1)) return THHI[MA]; if(u>=1) return 0;
    int i=(int)(acos(u)/3.141592653589793*MA)+2; if(i<0) i=0; if(i>MA) i=MA;
    while(i<MA && !(COSHI[i]<=u)) i++; if(!(COSHI[i]<=u)) return THHI[MA];
    while(i>0 && COSHI[i-1]<=u) i--;
    return THHI[i]; }
static I iacos_t(I u){ I r={acos_lo(u.hi),acos_hi(u.lo)}; return r; }

/* J(r1, r2, D): volume of the intersection of two balls (radii exact doubles >= 0, distance an interval); from corner_rej2w.c */
static I Jlens(double r1,double r2,I D){
    if(!(r1>0)||!(r2>0)) return ip(0.0);
    I s=iadd(ip(r1),ip(r2)), d=isub(ip(r1),ip(r2)); double ad_lo=fmax(0,fmax(d.lo,-d.hi)), ad_hi=fmax(fabs(d.lo),fabs(d.hi));
    double rm=fmin(r1,r2); I full=imul(OMEGA,icube(ip(rm)));
    if(D.lo>=s.hi) return ip(0.0);
    if(D.hi<=ad_lo) return full;
    if(D.lo>ad_hi && D.hi<s.lo && D.lo>0){
        I a=isqr(isub(s,D)); I b=isub(iadd(isqr(D),iscale(imul(D,s),2.0)),iscale(isqr(d),3.0));
        I v=idiv(imul(IPI,imul(a,b)),iscale(D,12.0));
        if(v.lo<0) v.lo=0; if(v.hi>full.hi) v.hi=full.hi; return v; }
    {
    #pragma omp atomic
    AMB++;
    }
    I r={0,full.hi}; return r; }
static I ballvol(double r){ if(!(r>0)) return ip(0.0); return imul(OMEGA,icube(ip(r))); }

/* ---- area of the intersection of two discs: squared radii al, be > 0, distance of the centres h >= 0 (intervals).
   A = al th_a + be th_b - (1/2) sqrt(Q_+), th_a = arccos(clamp((h^2 + al - be)/(2 h sqrt(al)))), th_b likewise,
   Q = 4 h^2 al - (h^2 + al - be)^2. With the clamp this one formula holds in all three cases (apart, overlapping, nested).
   Also returns the enclosures of th_a and th_b: dA/d(al) = th_a, dA/d(be) = th_b. ---- */
static I lens2(I al,I be,I h,I* tha,I* thb){
    I PIH={0,IPI.hi};
    if(!(al.lo>0)||!(be.lo>0)){ iv_fail=1; *tha=PIH; *thb=PIH; I r={0,0}; return r; }
    if(!(h.lo>0)){                                          /* h may be 0: only the monotone bounds */
        double mh=fmin(al.hi,be.hi); I r; r.hi=up_mul(IPI.hi,mh); *tha=PIH; *thb=PIH;
        if(h.hi>0){ I t1,t2; I v=lens2(al,be,ip(h.hi),&t1,&t2); r.lo=v.lo; } else r.lo=dn_mul(IPI.lo,fmin(al.lo,be.lo));
        return r; }
    I a=isqrt(al), b=isqrt(be), h2=isqr(h);
    I n1=iadd(h2,isub(al,be)), n2=iadd(h2,isub(be,al));
    I u1=idiv(n1,iscale(imul(h,a),2.0)), u2=idiv(n2,iscale(imul(h,b),2.0));
    *tha=iacos_t(u1); *thb=iacos_t(u2);
    I Q=isub(iscale(imul(h2,al),4.0),isqr(n1)); if(Q.lo<0) Q.lo=0; if(Q.hi<0) Q.hi=0;
    I rt=isqrt(Q);
    I A=isub(iadd(imul(al,*tha),imul(be,*thb)),iscale(rt,0.5));
    double mh=up_mul(IPI.hi,fmin(al.hi,be.hi)); if(A.hi>mh) A.hi=mh; if(A.lo<0) A.lo=0; if(A.hi<0) A.hi=0; return A; }

/* ---- T = |B1 n B2 n B3|: slices orthogonal to the axis x1 x2 (NOTE_LOW.md, section 6). sqrt(A(s)) is concave. ---- */
#ifndef NT
#define NT 24
#endif
static double CK[NT+1];
typedef struct { double Alo,Ahi,qlo,qhi,mlo,mhi; int pos; } Node;
static double sqint_hi(double len,double ya,double yb){ if(len==0) return 0; if(!(len>0)||ya!=ya||yb!=yb) return INFINITY; if(ya<0) ya=0; if(yb<0) yb=0;
    return up_div(up_mul(len,up_add(up_add(up_mul(ya,ya),up_mul(ya,yb)),up_mul(yb,yb))),3.0); }
/* upper bound of m * w for a slope m of either sign and a width w in [wlo, whi], 0 <= wlo <= whi */
static double mw_hi(double m,double wlo,double whi){ return m>=0? up_mul(m,whi) : up_mul(m,wlo); }
/* upper bound of the largest value of R2 - (s - c)^2 for s in [x0, x1], c in [c.lo, c.hi] */
static double parmax(double R2hi,I c,double x0,double x1){ double d=0; if(c.hi<x0) d=dn_add(x0,-c.hi); else if(c.lo>x1) d=dn_add(c.lo,-x1); return up_add(R2hi,-dn_mul(d,d)); }
/* The distances are intervals: the bounds hold for every triangle with sides in them (point intervals in the main rule). */
static void T3(I D12,I D13,I D23,double r1,double r2,double r3,int want,double* Tlo,double* Thi){
    /* want: 1 = lower bound only, 2 = upper bound only, 3 = both */
    *Tlo=0; I mn=ballvol(fmin(r1,fmin(r2,r3))); *Thi=mn.hi;
    if(!(D12.lo>0)||!(D13.lo>=0)||!(D23.lo>=0)||!(r1>0)||!(r2>0)||!(r3>0)){ if(!(r1>0)||!(r2>0)||!(r3>0)) *Thi=0; return; }
    /* a ball inside another one: if d_ij + r_j <= r_i then B_j lies in B_i and T = |B_j n B_k|, a lens in closed form */
    { const I* Dm[3][3]={{0,&D12,&D13},{&D12,0,&D23},{&D13,&D23,0}}; double rr[3]={r1,r2,r3};
      for(int i=0;i<3;i++) for(int j=0;j<3;j++){ if(i==j) continue; int k=3-i-j;
          if(up_add(Dm[i][j]->hi,rr[j])<=rr[i]){ int sv0=iv_fail; iv_fail=0; I J=Jlens(rr[j],rr[k],*Dm[j][k]);
              if(!iv_fail){ iv_fail=sv0; if(J.lo>0) *Tlo=J.lo; if(J.hi<*Thi) *Thi=J.hi; return; } iv_fail=sv0; } } }
    int sv=iv_fail; iv_fail=0;
    I sD=idiv(iadd(isub(isqr(D13),isqr(D23)),isqr(D12)),iscale(D12,2.0));
    I h2=isub(isqr(D13),isqr(sD)); if(h2.lo<0) h2.lo=0; if(h2.hi<0) h2.hi=0; I h=isqrt(h2);
    I r1q=isqr(ip(r1)), r2q=isqr(ip(r2)), r3q=isqr(ip(r3));
    double lo=fmax(fmax(-r1,dn_add(D12.lo,-r2)),dn_add(sD.lo,-r3)), hi=fmin(fmin(r1,up_add(D12.hi,r2)),up_add(sD.hi,r3));
    if(iv_fail){ iv_fail=sv; return; }
    if(!(hi>lo)){ *Thi=0; iv_fail=sv; return; }
    double s[NT+1]; Node nd[NT+1]; double len=hi-lo;
    for(int k=0;k<=NT;k++){ s[k]= k==0? lo : (k==NT? hi : lo+len*CK[k]); if(k>0 && !(s[k]>s[k-1])) s[k]=s[k-1]; if(s[k]>hi) s[k]=hi; }
    for(int k=0;k<=NT;k++){ Node* n=&nd[k]; n->Alo=0; n->Ahi=0; n->qlo=0; n->qhi=0; n->mlo=0; n->mhi=0; n->pos=0;
        I S=ip(s[k]); I p=isub(r1q,isqr(S)), q=isub(r2q,isqr(isub(S,D12)));
        I al={fmin(p.lo,q.lo),fmin(p.hi,q.hi)}; I ds=isub(S,sD); I be=isub(r3q,isqr(ds));
        if(!(al.hi>0)||!(be.hi>0)) continue;                         /* A = 0 at this node */
        I dp=ip(-2.0*s[k]); I dq=ineg(isub(S,D12)); dq=iadd(dq,dq);                  /* derivatives of the two parabolas: -2 s (exact) and -2 (s - d12) */
        I dal; if(p.hi<q.lo) dal=dp; else if(q.hi<p.lo) dal=dq; else dal=ihull(dp,dq);
        I dbe=ineg(ds); dbe=iadd(dbe,dbe);
        if(al.lo>0 && be.lo>0){ I ta,tb; I A=lens2(al,be,h,&ta,&tb); n->Alo=A.lo; n->Ahi=A.hi;
            if(A.lo>0){ n->pos=1; n->qlo=sqrt(A.lo); n->qhi=nextafter(sqrt(A.hi),INFINITY);
                I Ap=iadd(imul(ta,dal),imul(tb,dbe)); I q2={dn_mul(2.0,n->qlo),up_mul(2.0,n->qhi)}; I m=idiv(Ap,q2); n->mlo=m.lo; n->mhi=m.hi; } }
        else { I al2=al, be2=be; if(al2.lo<=0) al2.lo=al2.hi; if(be2.lo<=0) be2.lo=be2.hi;      /* only an upper bound: use the upper ends */
            al2.lo=al2.hi; be2.lo=be2.hi; I ta,tb; I A=lens2(al2,be2,h,&ta,&tb); n->Ahi=A.hi; } }
    double TL=0, TH=0;
    for(int k=0;k<NT;k++){ double wlo=dn_add(s[k+1],-s[k]), whi=up_add(s[k+1],-s[k]); if(!(whi>0)) continue;
        Node *n0=&nd[k], *n1=&nd[k+1];
        if((want&1) && n0->pos && n1->pos && wlo>0)
            TL=dn_add(TL,dn_div(dn_mul(wlo,dn_add(dn_add(n0->Alo,dn_mul(n0->qlo,n1->qlo)),n1->Alo)),3.0));
        if(want&2){ double best=INFINITY;
            if(!(n0->pos && n1->pos)){                           /* first order: largest squared radii of the slice */
                double am=fmin(parmax(r1q.hi,ip(0.0),s[k],s[k+1]),parmax(r2q.hi,D12,s[k],s[k+1])), bm=parmax(r3q.hi,sD,s[k],s[k+1]);
                if(!(am>0)||!(bm>0)) best=0; else { I ta,tb; I A=lens2(ip(am),ip(bm),h,&ta,&tb); best=up_mul(whi,A.hi); } }
            if(n0->pos){ double y=up_add(n0->qhi,mw_hi(n0->mhi,wlo,whi)); double c=sqint_hi(whi,n0->qhi,y); if(c<best) best=c; }      /* tangent at the left node */
            if(n1->pos){ double y=up_add(n1->qhi,mw_hi(-n1->mlo,wlo,whi)); double c=sqint_hi(whi,n1->qhi,y); if(c<best) best=c; }     /* tangent at the right node */
            if(n0->pos && n1->pos && n0->mhi>n1->mlo && wlo>0){     /* both tangents, cut at about their crossing (any cut is valid) */
                double t=(n1->qhi-n1->mlo*whi-n0->qhi)/(n0->mhi-n1->mlo); if(!(t>=0)) t=0; if(t>wlo) t=wlo;
                double tau=up_add(whi,-t), taul=dn_add(wlo,-t); if(taul<0) taul=0;      /* the right part has a length in [taul, tau] */
                double y0=up_add(n0->qhi,up_mul(n0->mhi,t)), y1=up_add(n1->qhi,mw_hi(-n1->mlo,taul,tau));
                double c=up_add(sqint_hi(t,n0->qhi,y0),sqint_hi(tau,n1->qhi,y1)); if(c<best) best=c; }
            TH=up_add(TH,best); } }
    if(iv_fail){ iv_fail=sv; return; }                               /* keep the trivial bounds */
    iv_fail=sv; if(want&1) *Tlo=TL; if((want&2) && TH<*Thi) *Thi=TH; }

/* union of three balls with centres at distances d12, d13, d23 (a triangle, exact doubles > 0): lower or upper bound of the volume */
static double U3(double d12,double d13,double d23,double r1,double r2,double r3,int up){
    I v=iadd(iadd(ballvol(r1),ballvol(r2)),ballvol(r3));
    v=isub(v,Jlens(r1,r2,ip(d12))); v=isub(v,Jlens(r1,r3,ip(d13))); v=isub(v,Jlens(r2,r3,ip(d23)));
    double tl,th; T3(ip(d12),ip(d13),ip(d23),r1,r2,r3,up?2:1,&tl,&th);
    return up? up_add(v.hi,th) : dn_add(v.lo,tl); }

/* Comparison only (NOTHM=1): bounds of U over a box WITHOUT the theorem on moving balls. Sides as intervals; U is
   increasing in the radii (elementary), the lenses are decreasing in the distance, and T3 accepts interval distances. */
static int NOTHM=0, PART2=1;
static double U3box(const double* e0,const double* e1,const double* rl,const double* rh,int up){
    I d12={e0[2],e1[2]}, d13={e0[1],e1[1]}, d23={e0[0],e1[0]}; double tl,th;
    if(up){ I v=iadd(iadd(ballvol(rh[0]),ballvol(rh[1])),ballvol(rh[2]));
        v=isub(v,Jlens(rl[0],rl[1],d12)); v=isub(v,Jlens(rl[0],rl[2],d13)); v=isub(v,Jlens(rl[1],rl[2],d23));
        T3(d12,d13,d23,rh[0],rh[1],rh[2],2,&tl,&th); return up_add(v.hi,th); }
    I v=iadd(iadd(ballvol(rl[0]),ballvol(rl[1])),ballvol(rl[2]));
    v=isub(v,Jlens(rh[0],rh[1],d12)); v=isub(v,Jlens(rh[0],rh[2],d13)); v=isub(v,Jlens(rh[1],rh[2],d23));
    T3(d12,d13,d23,rl[0],rl[1],rl[2],1,&tl,&th); return dn_add(v.lo,tl); }
/* ---- one box ---- */
typedef struct { double lo, lo2, hi, mass; int status; long nu; } BoxOut;        /* status: 0 no triangle, 1 cut by the triangle inequalities, 2 inside */
static int shell_of(double x0,double x1){ for(int k=1;k<=K;k++) if(x1<=RHO20[k]){ if(x0<RHO20[k-1]){ fprintf(stderr,"box side holds a radius\n"); exit(1); } return k; }
    if(x0<RHO20[K]){ fprintf(stderr,"box side holds a radius\n"); exit(1); } return K+1; }
static __thread long NUVOL=0;
static void box_eval(const double* e0,const double* e1,double mult,int both,BoxOut* out){
    out->lo=0; out->lo2=0; out->hi=0; out->mass=0; out->status=0; out->nu=0;
    if(e0[0]>=e1[1]+e1[2] || e0[1]>=e1[0]+e1[2] || e0[2]>=e1[0]+e1[1]) return;           /* sums of dyadic numbers: exact */
    out->status=1;
    if(!(e1[0]<=e0[1]+e0[2] && e1[1]<=e0[0]+e0[2] && e1[2]<=e0[0]+e0[1])) return;
    if(!(e0[0]>0 && e0[1]>0 && e0[2]>0)) return;
    out->status=2;
    int sh[3]; for(int q=0;q<3;q++) sh[q]=shell_of(e0[q],e1[q]);
    int ps[3], ms[3]; double Rlo[3], Rhi[3];
    for(int i=0;i<3;i++){ int j=(i+1)%3, k=(i+2)%3; ps[i]= sh[j]<sh[k]? sh[j]:sh[k]; ms[i]= sh[j]<sh[k]? sh[k]:sh[j];
        Rlo[i]=fmax(e0[j],e0[k]); Rhi[i]=fmax(e1[j],e1[k]); }
    /* g_lo(t) (and g_hi(t) for the diagnostic upper value) in units of 1/1000; index t_i in m_i..K+1 */
    static __thread double GL[KMAX+2][KMAX+2][KMAX+2], GH[KMAX+2][KMAX+2][KMAX+2];
    /* second part (NOTE_LOW.md, section 6): for a cube of side hs (units of 1/1000) and a class vector t with g_lo(t) > 0, EM[t] is the set
       of the edges e with x_e < min x + hs, as a mask (bit q = edge q); only these edges can be the smallest one inside the box. */
    static __thread unsigned char EM[KMAX+2][KMAX+2][KMAX+2];
    double hbox=e1[0]-e0[0]; int ext= PART2 && !both && hbox>0 && e1[1]-e0[1]==hbox && e1[2]-e0[2]==hbox; double hs=50.0*hbox;   /* exact */
    int any=0;
    for(int t0=ms[0];t0<=K+1;t0++) for(int t1=ms[1];t1<=K+1;t1++) for(int t2=ms[2];t2<=K+1;t2++){
        double f0=(double)F1000[CIDX[ps[0]][ms[0]][t0]], f1=(double)F1000[CIDX[ps[1]][ms[1]][t1]], f2=(double)F1000[CIDX[ps[2]][ms[2]][t2]];
        double x0=f1+f2-50.0*e1[0], x1=f0+f2-50.0*e1[1], x2=f0+f1-50.0*e1[2];           /* exact: multiples of 2^-12 below 2^12 */
        double g=fmin(fmin(x0,x1),x2); if(g<0) g=0; GL[t0][t1][t2]=g; if(g>0) any=1;
        if(ext) EM[t0][t1][t2]= g>0? (unsigned char)((x0<g+hs) | ((x1<g+hs)<<1) | ((x2<g+hs)<<2)) : 0;
        if(both){ double gh=fmin(fmin(f1+f2-50.0*e0[0],f0+f2-50.0*e0[1]),f0+f1-50.0*e0[2]); if(gh<0) gh=0; GH[t0][t1][t2]=gh; } }
    if(!any && !both) return;
    /* weight: 8 pi^2 (mult/6) prod (x1^2 - x0^2)/2 / 20^6 */
    I w=iscale(isqr(IPI),8.0); for(int q=0;q<3;q++) w=imul(w,iscale(isub(isqr(ip(e1[q])),isqr(ip(e0[q]))),0.5));
    w=idiv(imul(w,ip(mult)),ip(6.0*64000000.0));
    if(e0[0]==e1[0] && e0[1]==e1[1] && e0[2]==e1[2]) w=ip(1.0);                          /* POINT mode: the value of H itself */
    double sumlo=0, sumhi=0, mass=0; double q2[8]={0,0,0,0,0,0,0,0};
    for(int u0=ms[0];u0<=K+1;u0++) for(int u1=ms[1];u1<=K+1;u1++) for(int u2=ms[2];u2<=K+1;u2++){
        double d=0, dh=0; int dE[8]={0,0,0,0,0,0,0,0}, epos=0, eneg=0;                  /* dE[E]: third difference of the indicator of {g_lo > 0, EM = E} */
        for(int x=0;x<2;x++) for(int y=0;y<2;y++) for(int z=0;z<2;z++){ int a=u0-x, b=u1-y, c=u2-z; if(a<ms[0]||b<ms[1]||c<ms[2]) continue;
            double sg=((x+y+z)&1)? -1.0:1.0; d+=sg*GL[a][b][c]; if(both) dh+=sg*GH[a][b][c];       /* exact: multiples of 2^-12 below 2^12 */
            if(ext && EM[a][b][c]) dE[EM[a][b][c]]+= ((x+y+z)&1)? -1:1; }
        if(ext) for(int E=1;E<8;E++){ if(dE[E]>0) epos=1; else if(dE[E]<0) eneg=1; }
        if(d==0 && (!both || dh==0) && !epos && !eneg) continue;
        double rl[3], rh[3]; int uu[3]={u0,u1,u2};
        for(int i=0;i<3;i++){ double r=(double)RHO20[uu[i]-1]; rl[i]=fmax(Rlo[i],r); rh[i]=fmax(Rhi[i],r); }
        double Elo=0, Ehi=1; int needlo=(d>0)||(both&&dh<0)||epos, needhi=(d<0)||(both&&dh>0)||eneg;
        if(needlo){ double Uh= NOTHM? U3box(e0,e1,rl,rh,1) : U3(e1[2],e1[1],e1[0],rh[0],rh[1],rh[2],1); NUVOL++; I x={0,up_div(Uh,8000.0)}; x.lo=x.hi; Elo=iexp_neg(x).lo; }
        if(needhi){ double Ul= NOTHM? U3box(e0,e1,rl,rh,0) : U3(e0[2],e0[1],e0[0],rl[0],rl[1],rl[2],0); NUVOL++; if(Ul<0) Ul=0; I x; x.lo=x.hi=dn_div(Ul,8000.0); Ehi=iexp_neg(x).hi; }
        if(d>0){ sumlo=dn_add(sumlo,dn_mul(d,Elo)); mass=up_add(mass,up_mul(d,Elo)); }
        else if(d<0){ sumlo=dn_add(sumlo,-up_mul(-d,Ehi)); mass=up_add(mass,up_mul(-d,Ehi)); }
        if(both){ if(dh>0) sumhi=up_add(sumhi,up_mul(dh,Ehi)); else if(dh<0) sumhi=up_add(sumhi,-dn_mul(-dh,Elo)); }
        if(ext) for(int E=1;E<8;E++){ if(dE[E]>0) q2[E]=dn_add(q2[E],dn_mul((double)dE[E],Elo)); else if(dE[E]<0) q2[E]=dn_add(q2[E],-up_mul((double)(-dE[E]),Ehi)); }
        out->nu++; }
    if(sumlo<0) sumlo=0;
    double second=0;
    if(ext){ /* lower bound of sum_E Q_E c_E with c_E = 1/2, 1/3, 1/4 for one, two, three edges, times 8 pi^2 (mult/6) a0 b0 c0 h^4 / 20^7:
                the integral of a b c min_{e in E} y_e over the cube is at least a0 b0 c0 h^3 times h c_E */
        double sq=0; static const double CE[8]={0,2,2,3,2,3,3,4};
        for(int E=1;E<8;E++) if(q2[E]>0) sq=dn_add(sq,dn_div(q2[E],CE[E]));
        if(sq>0){ I w2=iscale(isqr(IPI),8.0); for(int q=0;q<3;q++) w2=imul(w2,ip(e0[q])); I hb=ip(hbox); w2=imul(w2,isqr(isqr(hb)));
            w2=idiv(imul(w2,ip(mult)),ip(6.0*1280000000.0)); second=dn_mul(w2.lo,sq); if(!(second>0)) second=0; } }
    out->lo2=second;
    out->lo=dn_add(dn_mul(w.lo,dn_div(sumlo,1000.0)),second); out->hi=up_mul(w.hi,up_div(sumhi,1000.0)); out->mass=up_mul(w.hi,up_div(mass,1000.0)); }

/* ---- recursion over a box: split in 8 down to LMIN; below, split while the box is cut by the triangle inequalities
   (to LMAX) or while mass * 2^-depth > TAU (to LMAX). Any rule for splitting is valid: every leaf is a lower bound. ---- */
static int LMIN=3, LMAX=5; static double TAU=1e-9;
typedef struct { double sum, sum2; long nbox, ncut, neval; } Acc;       /* sum2: the second part, included in sum */
static void rec(const double* e0,const double* e1,double mult,int depth,Acc* acc){
    if(e0[0]>=e1[1]+e1[2] || e0[1]>=e1[0]+e1[2] || e0[2]>=e1[0]+e1[1]) return;
    for(int q=0;q<3;q++) if(50.0*e0[q]>=2.0*(double)FMAX) return;                       /* a side >= 2F: g = 0 */
    int split=0; BoxOut o; o.lo=0; o.lo2=0; o.status=1;
    if(depth<LMIN) split=1;
    else { box_eval(e0,e1,mult,0,&o); acc->neval++;
        if(o.status==0) return;
        if(o.status==1){ if(depth<LMAX) split=1; else { acc->ncut++; return; } }
        else if(depth<LMAX && ldexp(o.mass,-depth)>TAU) split=1; }
    if(!split){ acc->sum=dn_add(acc->sum,o.lo); acc->sum2=dn_add(acc->sum2,o.lo2); acc->nbox++; return; }
    for(int m=0;m<8;m++){ double f0[3], f1[3];
        for(int q=0;q<3;q++){ double mid=0.5*(e0[q]+e1[q]); if((m>>q)&1){ f0[q]=mid; f1[q]=e1[q]; } else { f0[q]=e0[q]; f1[q]=mid; } }
        rec(f0,f1,mult,depth+1,acc); } }

int main(int argc,char** argv){
    if(argc<3){ fprintf(stderr,"usage: see the head of the source\n"); return 1; }
    iv_init(); read_table(argv[1]); OMEGA=ipi43(); build_acos(); if(getenv("NOTHM")) NOTHM=atoi(getenv("NOTHM")); if(getenv("NOPART2")) PART2=0;
    for(int k=0;k<=NT;k++) CK[k]=0.5*(1.0-cos(3.141592653589793*k/NT));               /* any increasing nodes are valid */
    if(iv_fail){ fprintf(stderr,"table of cosines failed\n"); return 3; }
    if(!strcmp(argv[2],"UTEST")){ double v[6]; for(int q=0;q<6;q++) v[q]=atof(argv[3+q]); double tl,th; T3(ip(v[0]),ip(v[1]),ip(v[2]),v[3],v[4],v[5],3,&tl,&th);
        printf("%.12f %.12f %.12f %.12f\n",tl,th,U3(v[0],v[1],v[2],v[3],v[4],v[5],0),U3(v[0],v[1],v[2],v[3],v[4],v[5],1)); return iv_fail; }
    if(!strcmp(argv[2],"POINT")){ double e[3]; for(int q=0;q<3;q++) e[q]=atof(argv[3+q]); BoxOut o; box_eval(e,e,1.0,1,&o);
        printf("%d %.12e %.12e %ld\n",o.status,o.lo,o.hi,o.nu); return iv_fail; }
    printf("%s table %s K %d classes %d radii/20:",VERSION,argv[1],K,NCL); for(int k=1;k<=K;k++) printf(" %d",RHO20[k]); printf("  (table is monotone)  NT %d MA %d%s\n",NT,MA,NOTHM?"  NOTHM=1: union volumes bounded without the theorem on moving balls (comparison)":"");
    if(!strcmp(argv[2],"BOX")){ double e0[3], e1[3]; for(int q=0;q<3;q++){ e0[q]=atof(argv[3+2*q]); e1[q]=atof(argv[4+2*q]); }
        LMIN=atoi(argv[9]); LMAX=atoi(argv[10]); TAU=atof(argv[11]); Acc a={0,0,0,0,0}; rec(e0,e1,1.0,0,&a);
        printf("BOX sum >= %.12e  boxes %ld cut %ld evaluations %ld union volumes %ld\n",a.sum,a.nbox,a.ncut,a.neval,NUVOL); return iv_fail; }
    LMIN=atoi(argv[2]); LMAX=atoi(argv[3]); TAU=atof(argv[4]); const char* ckf= argc>5? argv[5] : NULL;
    char TAG[40]; snprintf(TAG,sizeof TAG,"%s/NT%d%s",VERSION,NT,PART2?"":"/NOPART2");                      /* a checkpoint line is used only with the same version and slices */
    fesetround(FE_TONEAREST); char TAUS[40]; snprintf(TAUS,sizeof TAUS,"%g",TAU); iv_init();   /* print the parameter as it was given */
    int NI=(int)((2*FMAX+49)/50); if(50L*NI<2*FMAX) NI++;                              /* unit cells with lower end < 2F * 20 */
    int ncell=0; static int CI[40000][3];
    for(int i=0;i<NI;i++) for(int j=i;j<NI;j++) for(int k=j;k<NI && k<i+j+2;k++){ CI[ncell][0]=i; CI[ncell][1]=j; CI[ncell][2]=k; ncell++; }
    double* val=calloc(ncell,sizeof(double)); double* val2=calloc(ncell,sizeof(double)); char* done=calloc(ncell,1); long* nb=calloc(ncell,sizeof(long)); long* nc=calloc(ncell,sizeof(long)); long* nv=calloc(ncell,sizeof(long));
    if(ckf){ FILE* f=fopen(ckf,"r"); if(f){ char line[256]; int n=0;
            while(fgets(line,sizeof line,f)){ int id,i,j,k,l0,l1; double tau,v,v2; long b,c,u; char ver[40];
                if(sscanf(line,"%39s %d %d %d %d %d %d %la %la %la %ld %ld %ld",ver,&id,&i,&j,&k,&l0,&l1,&tau,&v,&v2,&b,&c,&u)!=13) continue;
                if(NOTHM||strcmp(ver,TAG)||id<0||id>=ncell||CI[id][0]!=i||CI[id][1]!=j||CI[id][2]!=k||l0!=LMIN||l1!=LMAX||tau!=TAU) continue;
                val[id]=v; val2[id]=v2; nb[id]=b; nc[id]=c; nv[id]=u; done[id]=1; n++; }
            fclose(f); printf("checkpoint %s: %d cells read\n",ckf,n); } }
    printf("unit cells: %d (sides below %d/20); LMIN %d LMAX %d TAU %s\n",ncell,NI,LMIN,LMAX,TAUS); fflush(stdout);
    int fail=0; double T0=omp_get_wtime(); FILE* ck= ckf? fopen(ckf,"a") : NULL;
    #pragma omp parallel for schedule(dynamic,1)
    for(int id=ncell-1;id>=0;id--){ if(done[id]) continue; iv_init(); iv_fail=0; NUVOL=0;
        int i=CI[id][0], j=CI[id][1], k=CI[id][2]; double mult= (i<j&&j<k)? 6.0 : ((i==j&&j==k)? 1.0 : 3.0);
        double e0[3]={i,j,k}, e1[3]={i+1,j+1,k+1}; Acc a={0,0,0,0,0}; rec(e0,e1,mult,0,&a);
        if(iv_fail){
            #pragma omp atomic write
            fail=1; }
        val[id]=a.sum; val2[id]=a.sum2; nb[id]=a.nbox; nc[id]=a.ncut; nv[id]=NUVOL;
        if(ck && !iv_fail){
            #pragma omp critical
            { fprintf(ck,"%s %d %d %d %d %d %d %a %a %a %ld %ld %ld\n",TAG,id,i,j,k,LMIN,LMAX,TAU,a.sum,a.sum2,a.nbox,a.ncut,NUVOL); fflush(ck); } } }
    if(ck) fclose(ck);
    iv_init(); double G=0, G2=0; long B=0,C=0,U=0;
    for(int id=0;id<ncell;id++){ G=dn_add(G,val[id]); G2=dn_add(G2,val2[id]); B+=nb[id]; C+=nc[id]; U+=nv[id]; }
    if(fail){ printf("FAILED: an interval operation was undefined\n"); return 3; }
    printf("second part (the sides inside a box), included in G_lo: >= %.10f%s\n",G2,PART2?"":"  (switched off: NOPART2)");
    printf("RESULT %s: G_lo = %.10f   (LMIN %d LMAX %d TAU %s; NT %d; %ld boxes, %ld boxes cut by the triangle inequalities left out, %ld union volumes, ambiguous lenses %ld, %.0f s, %d threads)\n",
        VERSION,G,LMIN,LMAX,TAUS,NT,B,C,U,AMB,omp_get_wtime()-T0,omp_get_max_threads());
    return 0; }
