/* VERSION tm_certW-r2.  With RULE=W in the environment: rule W for the second point (proof text PROOF_W.md,
   sections 2 to 7): q2 = leftmost point of W(q) = (R n {p1 > x_q}) u S(q). Changes against the shipped rule:
   cells of kinds (b) and (c) are kept, and V(xb) becomes V(max(xb, min(x2b, 1))). Without RULE=W the program is
   the shipped one, unchanged.
   Lemma 4 of PROOF_W.md (F = cap - I0 as one monotone function; L >= max(cap_lo - I0_U, F_lo) - ...): on with
   RULE=W unless LEM4=0; with the shipped rule only if LEM4=1.
   Certified lower bound for the two-move gain of mst/NOTE.md section 4b (written from the NOTE text only).
   Gain = int_R dq int_{S(q)} dq2 [G(c) - G(c+L)],  G(c) = int_0^{5/2} r^6 e^{-c r^3} dr,
   c = 2pi/3 + V(xq) + |P(q)| + |S(q)_{<x2}|,  L = |P2|.   beta_3 <= 0.6721159872 - Gain.
   Coordinates: q = (xq, rq, 0) with dq = 2 pi rq drq dxq;  q2 = (x2, y2, z2) Cartesian, z2 >= 0 doubled.
   Bounds (all rounded outward, FE_DOWNWARD + negation):
     c   <= 2pi/3 + V(xq_hi) + Pup(q-cell) + Sup(q-cell, x2_hi)
     L   >= cap(x2_hi) - I0up(x2_lo, rho2_lo) - min(Pup(q-cell), Iqup(xq_lo, x2_lo, d_lo))      [MODE 1]
            cap(x2_hi) - I0up - Iqup                                                       [MODE 0, union bound]
     using |P2| = cap - I0 - |B(q2) n P(q)| and |B(q2) n P(q)| <= min(|P(q)|, Iq).
   Volumes by slices of width 1/M on the grid s = k/M, with monotone radii; lens areas from one interval table.
   G(c) at nodes j/KG from the series G = (2.5^7/3) e^{-Uc} sum_k (Uc)^k / prod_{i<=k}(7/3+i), U = 125/8, tail bounded.
   usage: tm_cert NQ N2 DEPTH MODE      (NQ, N2 powers of 2, NQ <= M, N2 <= M)  */
#include "ugeo.h"
#include <string.h>
#define M 128              /* slice grid 1/M */
#define DINV 256           /* distance nodes j/DINV, j = 0..ND */
#define ND (2*DINV)
#define KG 4096            /* G nodes j/KG */
#define JG (24*KG)
#define DR 256             /* radius nodes j/DR for the inscribed disc (MODE 2) */
static double *LT3;            /* lower bound of lens(rad(ka/M), j/DR, jd/DINV); index (ka*(DR+1)+j)*(ND+1)+jd */
#define LT3I(a,j,d) (((size_t)(a)*(DR+1)+(j))*(ND+1)+(d))
/* MODE 2, per thread: inscribed discs D(y*_k, rho_k) of the current q-cell, and the current base q2-cell */
static __thread double TYS[M]; static __thread int TJR[M]; static __thread int TKT;
static __thread double BX1,BY0,BY1,BZ1,BT; static __thread int BTOK;
/* MODE 3 (PROOF_C.md sections 3 to 5): T_lo on boxes. q-boxes of side 1/CQ, q2-boxes of side 1/C2, strips of width 1/NYS. */
static int CQ=32,C2=32,NYS=256;
static __thread double *W0T_unused,*WQT_unused;      /* [k*(3*NYS)+jj]: half-chords (rounded down) of D((0,0),b') and D((rm,0),aq') on strip jj; -1 if none */
static __thread double *TB;            /* T_lo per q2-box of the current q-box; -1 = not yet computed */
static __thread int QBI,QBJ,QKT,BYB0,NYB; static __thread long TBIDX;
static I RADI[M+1];
static double *LTLO,*LTUP;     /* lens(rad(ka/M), rad(kb/M), j/DINV) lower / upper; index (ka*(M+1)+kb)*(ND+1)+j */
#define LTI(a,b,j) (((size_t)(a)*(M+1)+(b))*(ND+1)+(j))
static double GLO[JG+1],GHI[JG+1];
static int NQ,N2,DEP,MODE,FAILS=0; static long namb=0, NEGV=0;
#define VERSION "tm_certW-r2"
static int RULEW=0, BUGW=0, LEM4=0;                    /* BUGW = 1, 2, 3, 4: deliberate errors for the self-test (never a certificate) */
static __thread int DBG=0, DBK; static __thread double DBP[3], DBC, DBL, DBV[12];   /* self-test: leaf that contains the point DBP */

static I iexpm(double y){ int k=0; double z=y; while(z>1.0/1024){ z*=0.5; k++; }
    I Z=ip(z), s=ip(1.0), term=ip(1.0);
    for(int n=1;n<=8;n++){ term=idiv(imul(term,Z),ip((double)n)); s=(n&1)?isub(s,term):iadd(s,term); }
    I rem=idiv(imul(term,Z),ip(9.0)); s.lo=s.lo-rem.hi; s.hi=up_add(s.hi,rem.hi);
    for(int j=0;j<k;j++) s=isqr(s); if(s.lo<0) s.lo=0; return s; }
/* lens of discs with point radii a, b at point distance d; returns enclosure, ambiguous decisions widened */
static I lens_pt(double a,double b,double d,long* amb){
    if(a<=0||b<=0){ I z={0,0}; return z; }
    double mn=fmin(a,b); I full=imul(imul(IPI,ip(mn)),ip(mn));
    double slo=dn_add(a,b), shi=up_add(a,b), dlo=fabs(a-b), dhi=fabs(up_add(a,-b)); if(dlo>dhi){ double t=dlo; dlo=dhi; dhi=t; }
    dlo=fmin(dlo,fabs(dn_add(a,-b))); dhi=fmax(dhi,fabs(dn_add(a,-b)));   /* |a-b| lies in [dlo,dhi] */
    if(shi<=d){ I z={0,0}; return z; }
    if(d<=dlo){ return full; }
    if(slo>d && d>dhi){ I L=ilens(ip(a),ip(b),ip(d)); if(L.lo<0) L.lo=0; if(L.hi>full.hi) L.hi=full.hi; return L; }
    (*amb)++; I r={0,full.hi}; return r; }
static void mode3_tables(void);
static void build_tables(void){
    for(int k=0;k<=M;k++){ I u=iscale(ip((double)k),1.0/M); RADI[k]=isqrt(isub(ip(1.0),isqr(u))); if(k==M){ RADI[k].lo=0; RADI[k].hi=0; } }
    size_t n=(size_t)(M+1)*(M+1)*(ND+1); LTLO=malloc(n*sizeof(double)); LTUP=malloc(n*sizeof(double));
    long amb=0;
    #pragma omp parallel reduction(+:amb)
    { iv_init();
      #pragma omp for schedule(dynamic)
      for(int a=0;a<=M;a++) for(int b=0;b<=M;b++) for(int j=0;j<=ND;j++){
          double d=(double)j/DINV; I lo=lens_pt(RADI[a].lo,RADI[b].lo,d,&amb), hi=lens_pt(RADI[a].hi,RADI[b].hi,d,&amb);
          LTLO[LTI(a,b,j)]=lo.lo; LTUP[LTI(a,b,j)]=hi.hi; }
      #pragma omp atomic
      FAILS+=iv_fail; }
    namb+=amb;
    if(MODE==2){ LT3=malloc(sizeof(double)*(size_t)(M+1)*(DR+1)*(ND+1)); long amb3=0;
      #pragma omp parallel reduction(+:amb3)
      { iv_init();
        #pragma omp for schedule(dynamic)
        for(int a=0;a<=M;a++) for(int j=0;j<=DR;j++) for(int jd=0;jd<=ND;jd++){
            I lo=lens_pt(RADI[a].lo,(double)j/DR,(double)jd/DINV,&amb3); LT3[LT3I(a,j,jd)]=lo.lo; }
        #pragma omp atomic
        FAILS+=iv_fail; }
      namb+=amb3; }
    if(MODE==3){ iv_init(); mode3_tables(); }
    /* G nodes */
    #pragma omp parallel
    { iv_init();
      #pragma omp for schedule(dynamic,64)
      for(int j=0;j<=JG;j++){ double x=dn_mul(125.0/8.0,(double)j/KG);   /* exact */
          I X=ip(x), term=idiv(ip(3.0),ip(7.0)), s=term; int k=0;
          for(k=1;;k++){ term=imul(term, idiv(iscale(X,3.0), ip(7.0+3.0*k))); s=iadd(s,term);
              if(k>2*x+20 && term.hi<1e-30*s.lo) break; }
          /* tail: next terms ratio <= 3x/(7+3(k+1)) =: rho < 1 */
          double rho=up_div(up_mul(3.0,x),7.0+3.0*(k+1)); double tail=up_div(up_mul(term.hi,rho),dn_add(1.0,-rho));
          s.hi=up_add(s.hi,tail);
          I g=idiv(imul(imul(ip(610.3515625),iexpm(x)),s),ip(3.0));   /* 2.5^7 = 610.3515625 */
          GLO[j]=g.lo; GHI[j]=g.hi; }
      #pragma omp atomic
      FAILS+=iv_fail; }
}
static inline double Glo(double c){ double t=up_mul(c,(double)KG); long j=(long)ceil(t); if(j>JG){ return 0; } return GLO[j]; }
static inline double Ghi(double c){ double t=dn_mul(c,(double)KG); long j=(long)floor(t); if(j>JG) j=JG; if(j<0) j=0; return GHI[j]; }

/* q-cell tables */
static double *PUP;   /* [i*NQ+j] */
static double *SUP;   /* [(i*NQ+j)*(M+1)+m]: upper bound of |S(q)_{<m/M}| over the q-cell */
static double *I0T;   /* [m*(ND+1)+jd] upper bound of I0(x2 = m/M, rho2 = jd/DINV) */
static double *F0T;   /* [m*(ND+1)+jd] lower bound of F(x = m/M, rho = jd/DINV) = cap - I0 (PROOF_W Lemma 4, lower sum) */
static double *IQT;   /* [(mq*(M+1)+m2)*(ND+1)+jd] upper bound of Iq(xq = mq/M, x2 = m2/M, d = jd/DINV) */
static void build_vol(void){
    int R=M/NQ; PUP=malloc(sizeof(double)*NQ*NQ); SUP=malloc(sizeof(double)*NQ*NQ*(M+1));
    I0T=malloc(sizeof(double)*(M+1)*(ND+1)); F0T=malloc(sizeof(double)*(M+1)*(ND+1)); IQT=malloc(sizeof(double)*(size_t)(M+1)*(M+1)*(ND+1));
    double mu=1.0/M;
    #pragma omp parallel
    { iv_init();
      #pragma omp for schedule(dynamic)
      for(int c=0;c<NQ*NQ;c++){ int i=c/NQ, j=c%NQ; int ilo=i*R, ihi=(i+1)*R;   /* xq in [ilo, ihi]/M */
          int jr=(j+1)*(DINV/NQ);   /* rho_hi node: (j+1)/NQ = jr/DINV */
          /* P: slices s in [-(k+1), -k]/M, k>=0: a offset ilo+k (max radius), b offset k+1 (min radius) */
          double p=0;
          for(int k=0; ilo+k<M; k++){ int ka=ilo+k, kb=k+1; if(kb>M) kb=M;
              double area=up_add(up_mul(up_mul(IPI.hi,RADI[ka].hi),RADI[ka].hi), -LTLO[LTI(ka,kb,jr)]); if(area<0) area=0;
              p=up_add(p,up_mul(area,mu)); }
          PUP[c]=p;
          /* S: slices s in [k, k+1]/M, k>=0: a offset = distance from slice to [ilo,ihi], b offset k+1 */
          double s=0; SUP[(size_t)c*(M+1)+0]=0;
          for(int k=0;k<M;k++){ int ka= (k+1<=ilo)? ilo-(k+1) : (k>=ihi? k-ihi : 0); int kb=k+1;
              double area=0; if(ka<M){ area=up_add(up_mul(up_mul(IPI.hi,RADI[ka].hi),RADI[ka].hi), -LTLO[LTI(ka,kb,jr)]); if(area<0) area=0; }
              s=up_add(s,up_mul(area,mu)); SUP[(size_t)c*(M+1)+k+1]=s; } }
      /* F lower sum (Lemma 4): slice k is s in [-(k+1), -k]/M; a = a_x(s0) = rad((m+k+1)/M) rounded down in pi a^2 and up in the
         lens; b(s1) = rad(k/M) rounded up; distance at the node (<= rho), so the lens is not too small */
      #pragma omp for schedule(dynamic)
      for(int m=0;m<=M;m++) for(int jd=0;jd<=ND;jd++){ double v=0;
          for(int k=0; m+k+1<M; k++){ int ka=m+k+1, kb=k;
              double br=dn_add(dn_mul(dn_mul(IPI.lo,RADI[ka].lo),RADI[ka].lo), -LTUP[LTI(ka,kb,jd)]);
              if(br>0) v=dn_add(v,dn_mul(br,mu)); }
          F0T[(size_t)m*(ND+1)+jd]=v; }
      /* Iq (and I0 = Iq with xq = 0): slices s in [-(k+1), -k]/M: radii at offsets m2+k and mq+k (max) */
      #pragma omp for schedule(dynamic)
      for(int mq=0;mq<=M;mq++) for(int m2=0;m2<=M;m2++) for(int jd=0;jd<=ND;jd++){
          double v=0; for(int k=0; mq+k<M && m2+k<M; k++) v=up_add(v,up_mul(LTUP[LTI(m2+k,mq+k,jd)],mu));
          IQT[((size_t)mq*(M+1)+m2)*(ND+1)+jd]=v; if(mq==0) I0T[(size_t)m2*(ND+1)+jd]=v; }
      #pragma omp atomic
      FAILS+=iv_fail; }
}
typedef struct { double xlo,xhi,rlo,rhi, base, pup, base0, vq; int cq, mq; } QC;
static double vol_lo_q(double xlo,double xhi,double rlo,double rhi){ /* lower bound of int_{cell n R} 2 pi rho */
    double s=0; int K=16; for(int k=0;k<K;k++){ double a=xlo+(xhi-xlo)*k/K, b=xlo+(xhi-xlo)*(k+1)/K;   /* exact for power-of-2 widths */
        double top=fmin(dn_mul(rhi,rhi), dn_add(1.0,-up_mul(b,b))); double w=dn_add(top,-up_mul(rlo,rlo)); if(w>0) s=dn_add(s,dn_mul(dn_mul(IPI.lo,w),dn_add(b,-a))); }
    return s; }
/* MODE 2: lower bound of T3 = |B(q2) n B(q) n B(0) n {p1<0}| over the current q-cell and base q2-cell.
   Slice k: s in [-(k+1)/M, -k/M]. The fixed disc D(y*_k, rho_k) lies in D0(s) n Dq(s) for every s in the slice and
   every q in the q-cell; D2(s) contains the disc of radius rad((k+1)/M + x1) about (y2,z2). So the slice area of the
   triple intersection is >= lens(a_min, rho_k, delta_max), delta_max = max distance from the (y2,z2)-box to (y*_k,0). */
static double base_T(void){
    if(BTOK) return BT;
    int m2hi=(int)ceil(BX1*M); double T=0, mu=1.0/M;
    for(int k=0;k<TKT && k+1+m2hi<M;k++){ if(TJR[k]<=0) continue; int ka=k+1+m2hi; double ys=TYS[k];
        double dy=fmax(fmax(up_add(BY0,-ys),up_add(ys,-BY0)), fmax(up_add(BY1,-ys),up_add(ys,-BY1)));
        double d2=up_add(up_mul(dy,dy),up_mul(BZ1,BZ1)); double d=isqrt(ip(d2)).hi; int jd=(int)ceil(up_mul(d,(double)DINV));
        if(jd>ND) continue; if(jd<0) jd=0;
        T=dn_add(T,dn_mul(LT3[LT3I(ka,TJR[k],jd)],mu)); }
    BT=T; BTOK=1; return T; }
/* MODE 3 tables. Strips are [j/NYS,(j+1)/NYS]; all disc centres have y = (integer)/NYS (needs 2CQ | NYS, 2C2 | NYS).
   For a disc of radius R about y-centre mc/NYS, the largest |y - centre| on strip j is u/NYS with u = (j>=mc)? j-mc+1 : mc-j.
   WT?[m*(NYS+2)+u] = lower bound of sqrt(R_m^2 - (u/NYS)^2), or -1 if that is not > 0;
   R_m = RADI[m].lo (WT0), RADI[m].lo - eq (WTQ), RADI[m].lo - e2 (WT2). UM?[m] = number of u (from 1) with a value > 0. */
static double *WT0,*WTQ,*WT2; static int *UM0,*UMQ,*UM2;
static void mode3_tables(void){
    int NU=NYS+2; double eq=0.5/CQ;                                       /* exact */
    double e2=up_mul(isqrt(ip(2.0)).hi, 0.5/C2);                           /* half-diagonal of a (y2,z2) box, rounded up */
    WT0=malloc(sizeof(double)*(M+1)*NU); WTQ=malloc(sizeof(double)*(M+1)*NU); WT2=malloc(sizeof(double)*(M+1)*NU);
    UM0=calloc(M+1,sizeof(int)); UMQ=calloc(M+1,sizeof(int)); UM2=calloc(M+1,sizeof(int));
    for(int m=0;m<=M;m++){ double R[3]={RADI[m].lo, dn_add(RADI[m].lo,-eq), dn_add(RADI[m].lo,-e2)}; double* W[3]={WT0,WTQ,WT2}; int* U[3]={UM0,UMQ,UM2};
        for(int t=0;t<3;t++){ double R2= R[t]>0? dn_mul(R[t],R[t]) : -1; int um=0;
            for(int u=0;u<NU;u++){ double d=(double)u/NYS; double v=dn_add(R2,-up_mul(d,d)); double w= v>0? isqrt(ip(v)).lo : -1;
                if(!(w>0)) w=-1; W[t][m*NU+u]=w; if(u>=1 && w>0 && um==u-1) um=u; }
            U[t][m]=um; } } }
static void qbox_setup(int Ib,int Jb){
    QBI=Ib; QBJ=Jb;
    if(!TB){ NYB=(RULEW? 3*C2 : 2*C2)+8; TB=malloc(sizeof(double)*(size_t)C2*NYB*C2); }
    BYB0= RULEW? -C2-3 : (int)floor(((double)Jb/CQ-1.0)*C2)-3;      /* rule W: y2 from -1 */ size_t n=(size_t)C2*NYB*C2; for(size_t t=0;t<n;t++) TB[t]=-1; }
/* MODE 3: T_lo for the q2-box (ax,by,ez) of the current q-box (PROOF_C.md, Lemma 2 + Lemma 3) */
static double box_T(int ax,int by,int ez){
    int NU=NYS+2; double w=1.0/NYS, mu=1.0/M;
    double zc=((double)ez+0.5)/C2;                                                 /* exact */
    int mq=(2*QBJ+1)*(NYS/(2*CQ)), m2=(2*by+1)*(NYS/(2*C2));                       /* y-centres in strip units (exact) */
    int kqoff=(QBI+1)*(M/CQ), k2off=(ax+1)*(M/C2); double T=0;
    for(int k=0;k<M;k++){ int kb=k+1, kq=k+1+kqoff, k2=k+1+k2off; if(kq>=M||k2>=M) break;
        int u0=UM0[kb], uq=UMQ[kq], u2=UM2[k2]; if(u0<1||uq<1||u2<1) break;
        /* strips j with all three chords present: u(j,mc) <= um  <=>  mc-um <= j <= mc+um-1 */
        int j0=-u0, j1=u0-1; if(mq-uq>j0) j0=mq-uq; if(mq+uq-1<j1) j1=mq+uq-1; if(m2-u2>j0) j0=m2-u2; if(m2+u2-1<j1) j1=m2+u2-1;
        const double *w0=WT0+kb*NU, *wq=WTQ+kq*NU, *w2=WT2+k2*NU; double acc=0;
        for(int j=j0;j<=j1;j++){ int a=(j>=0)? j+1 : -j, b=(j>=mq)? j-mq+1 : mq-j, c=(j>=m2)? j-m2+1 : m2-j;
            double m=fmin(w0[a],wq[b]); double c2=w2[c];
            double hi=fmin(m, zc+c2);                 /* rounded down (FE_DOWNWARD) */
            double lo=fmax(-m, -((-zc)+c2));          /* zc - c2 rounded up */
            double len=hi-lo; if(len>0) acc+=len; }   /* rounded down */
        T=dn_add(T,dn_mul(dn_mul(acc,w),mu)); }
    return T; }
static double cell_eval(const QC* Q,double x0,double x1,double y0,double y1,double z0,double z1,int dep){
    /* rho2 range, d range, |q2-q| range */
    double ymn = (y0<=0 && y1>=0)? 0 : fmin(fabs(y0),fabs(y1)), ymx=fmax(fabs(y0),fabs(y1));
    double r2lo=dn_add(dn_mul(ymn,ymn),dn_mul(z0,z0)), r2hi=up_add(up_mul(ymx,ymx),up_mul(z1,z1));
    double q2lo=dn_add(dn_mul(x0,x0),r2lo), q2hi=up_add(up_mul(x1,x1),r2hi);
    double dy0=dn_add(y0,-Q->rhi), dy1=up_add(y1,-Q->rlo); double dmn=(dy0<=0&&dy1>=0)?0:fmin(fabs(dy0),fabs(dy1)), dmx=fmax(fabs(dy0),fabs(dy1));
    double dlo2=dn_add(dn_mul(dmn,dmn),dn_mul(z0,z0)), dhi2=up_add(up_mul(dmx,dmx),up_mul(z1,z1));
    double dx0=dn_add(x0,-Q->xhi), dx1=up_add(x1,-Q->xlo); double xmn=(dx0<=0&&dx1>=0)?0:fmin(fabs(dx0),fabs(dx1)), xmx=fmax(fabs(dx0),fabs(dx1));
    double u2lo=dn_add(dn_mul(xmn,xmn),dlo2), u2hi=up_add(up_mul(xmx,xmx),dhi2);
    int kind=0;
    if(!RULEW){
        if(q2hi<=1.0 || u2lo>1.0) return 0;               /* surely outside S(q) */
        if(q2lo>1.0 && u2hi<=1.0) kind=1; }
    else {  /* PROOF_W section 7: keep a cell only if every point of it lies in D */
        if(q2lo>1.0 && u2hi<=1.0) kind=1;                                   /* (a) |q2| > 1 and |q2 - q| <= 1 */
        else if(q2hi<=1.0 && (x0>=Q->xhi || BUGW==2)) kind=2;               /* (b) |q2| <= 1 and x2 >= x_q */
        else if(x0>=Q->xhi && u2hi<=1.0) kind=3;                            /* (c) x2 >= x_q and |q2 - q| <= 1 */
        else { int noS=(q2hi<=1.0 || u2lo>1.0), noR=(q2lo>1.0 || x1<=Q->xlo);   /* no point of the cell in S(q) / in R n {p1 > x_q} */
               if(noS && noR) return 0; } }
    if(!kind){                                         /* undecided: split or drop */
        if(dep<=0) return 0;
        double xm=0.5*(x0+x1), ym=0.5*(y0+y1), zm=0.5*(z0+z1), s=0;
        for(int a=0;a<2;a++) for(int b=0;b<2;b++) for(int c=0;c<2;c++)
            s=dn_add(s,cell_eval(Q, a?xm:x0, a?x1:xm, b?ym:y0, b?y1:ym, c?zm:z0, c?z1:zm, dep-1));
        return s; }
    if(x0>=1.0) return 0;
    /* L lower bound */
    I h=isub(ip(1.0),ip(x1)); if(h.lo<=0) return 0;
    double cap=dn_div(imul(imul(IPI,isqr(h)),isub(ip(3.0),h)).lo,3.0);   /* pi h^2 (3-h)/3 */
    int m2=(int)floor(x0*M); int jr=(int)floor(dn_mul(sqrt(r2lo),(double)DINV)); if(jr>ND) jr=ND;
    int jd=(int)floor(dn_mul(sqrt(dlo2),(double)DINV)); if(jd>ND) jd=ND;
    double i0=I0T[(size_t)m2*(ND+1)+jr], iq=IQT[((size_t)Q->mq*(M+1)+m2)*(ND+1)+jd];
    double sub = MODE? fmin(Q->pup,iq) : iq;
    if(MODE==3){ if(TB[TBIDX]<0) TB[TBIDX]=box_T((int)(TBIDX/((long)NYB*C2)), (int)((TBIDX/C2)%NYB)+BYB0, (int)(TBIDX%C2));
        double v=up_add(iq,-TB[TBIDX]);
        if(v<0){
            #pragma omp atomic
            NEGV++;
        } else if(v<sub) sub=v; }
    if(MODE==2){ double t=base_T(); double v=up_add(iq,-t);
        if(v<0){ /* cannot happen (Iq >= T3); if it does, fall back and report */
            #pragma omp atomic
            NEGV++;
        } else if(v<sub) sub=v; }
    double ci=dn_add(cap,-i0), flo=0;
    if(LEM4){ int mh=(int)ceil(x1*M); if(BUGW==4) mh=(int)floor(x0*M)-1; if(mh<0) mh=0; if(mh<=M){ flo=F0T[(size_t)mh*(ND+1)+jr]; if(flo>ci) ci=flo; } }   /* nodes >= x2b and <= rho2 */
    double L=dn_add(ci,-sub); if(L<=0 && !DBG) return 0;
    int ms=(int)ceil(x1*M); double c=up_add(Q->base, SUP[(size_t)Q->cq*(M+1)+ms]);
    if(RULEW){ double vu=Q->vq;                         /* V_U = V(max(xb, min(x2b, 1))), rounded up */
        if(x1>Q->xhi && !(BUGW==1 && q2hi>1.0)){ I X=ip(fmin(x1,1.0)); vu=imul(IPI,isub(X,idiv(imul(isqr(X),X),ip(3.0)))).hi; }
        c=up_add(up_add(Q->base0,vu), SUP[(size_t)Q->cq*(M+1)+ms]); }
    if(DBG && DBP[0]>=x0 && DBP[0]<=x1 && DBP[1]>=y0 && DBP[1]<=y1 && DBP[2]>=z0 && DBP[2]<=z1){ DBK=kind; DBC=c; DBL=L;
        DBV[0]=cap; DBV[1]=i0; DBV[2]=iq; DBV[3]=(MODE==3)? TB[TBIDX] : 0; DBV[4]=Q->pup; DBV[5]=SUP[(size_t)Q->cq*(M+1)+ms]; DBV[11]=flo;
        if(MODE==3){ DBV[6]=(double)(TBIDX/((long)NYB*C2)); DBV[7]=(double)((TBIDX/C2)%NYB+BYB0); DBV[8]=(double)(TBIDX%C2); DBV[9]=QBI; DBV[10]=QBJ; } }
    if(L<=0) return 0;
    double g=dn_add(Glo(c), -Ghi(dn_add(c,L)));   /* c+L rounded down: node <= c+L */ if(g<=0) return 0;
    double vol=dn_mul(dn_mul(dn_mul(x1-x0,y1-y0),z1-z0),2.0);
    return dn_mul(vol,g); }
int main(int argc,char**argv){
    NQ=atoi(argv[1]); N2=atoi(argv[2]); DEP=atoi(argv[3]); MODE=atoi(argv[4]); iv_init();
    if(getenv("RULE") && getenv("RULE")[0]=='W') RULEW=1; if(getenv("BUG")) BUGW=atoi(getenv("BUG"));
    LEM4=RULEW; if(getenv("LEM4")) LEM4=atoi(getenv("LEM4"));
    if(getenv("CQ")) CQ=atoi(getenv("CQ")); if(getenv("C2")) C2=atoi(getenv("C2")); if(getenv("NYS")) NYS=atoi(getenv("NYS"));
    if(MODE!=3){ CQ=NQ<32?NQ:32; }
    if(M%NQ||M%N2||MODE<0||MODE>3||NQ%CQ||N2%C2||M%CQ||M%C2){ fprintf(stderr,"need NQ | M, N2 | M, CQ | NQ, C2 | N2, MODE 0..3\n"); return 1; }
    if(MODE==3){ if(NYS%(2*CQ)||NYS%(2*C2)||(NYS&(NYS-1))){ fprintf(stderr,"need 2CQ | NYS, 2C2 | NYS and NYS a power of 2 (so that 1/NYS is exact)\n"); return 1; } printf("MODE 3 boxes: CQ=%d C2=%d strips 1/%d\n",CQ,C2,NYS); }
    build_tables(); build_vol();
    if(argc>5 && argv[5][0]!='T'){ /* debug: print table values for comparison with tm_float */
        for(double c=1;c<=9;c+=2) printf("G(%g) in [%.12g, %.12g]\n",c,GLO[(int)(c*KG)],GHI[(int)(c*KG)]);
        int R=M/NQ; for(int i=0;i<NQ;i+=NQ/4) for(int j=0;j<NQ;j+=NQ/4){ int c=i*NQ+j; printf("cell x[%g,%g] r[%g,%g]: Pup %.6f  Sup(x2=1/2) %.6f\n",(double)i/NQ,(double)(i+1)/NQ,(double)j/NQ,(double)(j+1)/NQ,PUP[c],SUP[(size_t)c*(M+1)+M/2]); }
        printf("I0(x2=.25,r=.5) %.6f  I0(x2=.5,r=1) %.6f  Iq(xq=.25,x2=.5,d=.25) %.6f\n", I0T[(M/4)*(ND+1)+DINV/2], I0T[(M/2)*(ND+1)+DINV], IQT[((size_t)(M/4)*(M+1)+M/2)*(ND+1)+DINV/4]);
        return 0; }
    if(argc>6 && argv[5][0]=='T'){ /* debug: print the MODE 2 bound T for cells listed in a file: i j a b e per line */
        FILE* f=fopen(argv[6],"r"); int i,j,a,b,e;
        while(fscanf(f,"%d %d %d %d %d",&i,&j,&a,&b,&e)==5){ QC Q; Q.xlo=(double)i/NQ; Q.xhi=(double)(i+1)/NQ; Q.rlo=(double)j/NQ; Q.rhi=(double)(j+1)/NQ;
            int ihi=(int)ceil(Q.xhi*M); double rmid=0.5*(Q.rlo+Q.rhi); TKT=0;
            for(int k=0;k<M;k++){ int kb=k+1, kaq=k+1+ihi; if(kaq>=M) break; TKT=k+1;
                double bmin=RADI[kb].lo, aqmin=RADI[kaq].lo; double ys=0.5*(bmin+rmid-aqmin); if(ys<0) ys=0; if(ys>rmid) ys=rmid;
                double r1=dn_add(bmin,-ys);
                double dq=fmax(fmax(up_add(ys,-Q.rlo),up_add(Q.rlo,-ys)), fmax(up_add(ys,-Q.rhi),up_add(Q.rhi,-ys)));
                double r2=dn_add(aqmin,-dq); double rho=fmin(r1,r2); TYS[k]=ys; TJR[k]=0;
                if(rho>0){ int jj=(int)floor(dn_mul(rho,(double)DR)); if(jj>DR) jj=DR; TJR[k]=jj; } }
            BX1=(double)(a+1)/N2; BY0=(double)b/N2; BY1=(double)(b+1)/N2; BZ1=(double)(e+1)/N2; BTOK=0;
            int m2=(int)floor((double)a/N2*M); int mq=(int)floor(Q.xlo*M);
            printf("%d %d %d %d %d %.12g %.12g\n",i,j,a,b,e,base_T(), IQT[((size_t)mq*(M+1)+m2)*(ND+1)+0]); }
        return 0; }
    if(getenv("SELFPTS")){ /* self-test: lines "i j a b e x2 y2 z2 xq rq" (xq, rq are used by the checker only); prints kind, c_U, L_lo, value, cap_lo, I0_U, Iq_U, T_lo, P_U, S_U the box of T_lo (ax, by, ez, Ib, Jb) and F_lo of the leaf that contains the point */
        FILE* f=fopen(getenv("SELFPTS"),"r"); int i,j,a,b,e; double px,py,pz,qx,qr; int RQ=NQ/CQ;
        while(fscanf(f,"%d %d %d %d %d %lg %lg %lg %lg %lg",&i,&j,&a,&b,&e,&px,&py,&pz,&qx,&qr)==10){ int c=i*NQ+j; QC Q; Q.xlo=(double)i/NQ; Q.xhi=(double)(i+1)/NQ; Q.rlo=(double)j/NQ; Q.rhi=(double)(j+1)/NQ;
            I xh=ip(Q.xhi); I V=imul(IPI,isub(xh,idiv(imul(isqr(xh),xh),ip(3.0))));
            Q.pup=PUP[c]; Q.cq=c; Q.mq=(int)floor(Q.xlo*M);
            if(MODE==3) qbox_setup(i/RQ,j/RQ);
            Q.base=up_add(up_add(idiv(iscale(IPI,2.0),ip(3.0)).hi, V.hi), Q.pup);
            Q.vq=V.hi; Q.base0=up_add(idiv(iscale(IPI,2.0),ip(3.0)).hi, Q.pup);
            int skip=0;
            if(MODE==3){ int r2=N2/C2; int by=(b>=0)? b/r2 : -((-b+r2-1)/r2); int yy=by-BYB0; if(yy<0||yy>=NYB) skip=1;
                if(BUGW==3 && yy+1<NYB) yy++;
                TBIDX=((long)(a/r2)*NYB+yy)*C2+(e/r2); }
            DBG=1; DBK=0; DBC=0; DBL=0; for(int t=0;t<12;t++) DBV[t]=0; DBP[0]=px; DBP[1]=py; DBP[2]=pz; double g=0;
            if(!skip) g=cell_eval(&Q,(double)a/N2,(double)(a+1)/N2,(double)b/N2,(double)(b+1)/N2,(double)e/N2,(double)(e+1)/N2,DEP);
            printf("%d %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %g %g %g %g %g %.17g\n",DBK,DBC,DBL,g,DBV[0],DBV[1],DBV[2],DBV[3],DBV[4],DBV[5],DBV[6],DBV[7],DBV[8],DBV[9],DBV[10],DBV[11]); }
        return 0; }
    double total=0; int fails=0;
    #pragma omp parallel reduction(+:fails)
    { iv_init(); double loc=0;
      #pragma omp for schedule(dynamic)
      for(int qb=0;qb<CQ*CQ;qb++){ int Ib=qb/CQ, Jb=qb%CQ, RQ=NQ/CQ; int qset=0;
       for(int i=Ib*RQ;i<(Ib+1)*RQ;i++) for(int j=Jb*RQ;j<(Jb+1)*RQ;j++){ int c=i*NQ+j; QC Q; Q.xlo=(double)i/NQ; Q.xhi=(double)(i+1)/NQ; Q.rlo=(double)j/NQ; Q.rhi=(double)(j+1)/NQ;
          double wq=vol_lo_q(Q.xlo,Q.xhi,Q.rlo,Q.rhi); if(wq<=0) continue;
          I xh=ip(Q.xhi); I V=imul(IPI,isub(xh,idiv(imul(isqr(xh),xh),ip(3.0))));
          Q.pup=PUP[c]; Q.cq=c; Q.mq=(int)floor(Q.xlo*M);
          if(MODE==3 && !qset){ qbox_setup(Ib,Jb); qset=1; }
          Q.base=up_add(up_add(idiv(iscale(IPI,2.0),ip(3.0)).hi, V.hi), Q.pup);
          Q.vq=V.hi; Q.base0=up_add(idiv(iscale(IPI,2.0),ip(3.0)).hi, Q.pup);
          if(MODE==2){ int ihi=(int)ceil(Q.xhi*M); double rmid=0.5*(Q.rlo+Q.rhi); TKT=0;
              for(int k=0;k<M;k++){ int kb=k+1, kaq=k+1+ihi; if(kaq>=M) break; TKT=k+1;
                  double bmin=RADI[kb].lo, aqmin=RADI[kaq].lo; double ys=0.5*(bmin+rmid-aqmin); if(ys<0) ys=0; if(ys>rmid) ys=rmid;
                  double r1=dn_add(bmin,-ys);                       /* rho <= b - |y*| */
                  double dq=fmax(fmax(up_add(ys,-Q.rlo),up_add(Q.rlo,-ys)), fmax(up_add(ys,-Q.rhi),up_add(Q.rhi,-ys)));   /* >= |y* - rq| on the cell */
                  double r2=dn_add(aqmin,-dq);                      /* rho <= aq - |y* - rq| */
                  double rho=fmin(r1,r2); TYS[k]=ys; TJR[k]=0;
                  if(rho>0){ int j=(int)floor(dn_mul(rho,(double)DR)); if(j>DR) j=DR; TJR[k]=j; } } }
          double s=0; int ylo=(int)floor((Q.rlo-1.0)*N2)-1, yhi=(int)ceil((Q.rhi+1.0)*N2)+1;
          if(RULEW && ylo>-N2-1) ylo=-N2-1;                 /* rule W: q2 in R has y2 >= -1 */
          for(int a=0;a<N2;a++) for(int b=ylo;b<yhi;b++) for(int e=0;e<N2;e++){
              BX1=(double)(a+1)/N2; BY0=(double)b/N2; BY1=(double)(b+1)/N2; BZ1=(double)(e+1)/N2; BTOK=0;
              if(MODE==3){ int r2=N2/C2; int by=(b>=0)? b/r2 : -((-b+r2-1)/r2); int yy=by-BYB0; if(yy<0||yy>=NYB){ continue; }
                  if(BUGW==3 && yy+1<NYB) yy++;
                  TBIDX=((long)(a/r2)*NYB+yy)*C2+(e/r2); }
              s=dn_add(s,cell_eval(&Q,(double)a/N2,(double)(a+1)/N2,(double)b/N2,(double)(b+1)/N2,(double)e/N2,(double)(e+1)/N2,DEP)); }
          loc=dn_add(loc,dn_mul(wq,s)); } }
      #pragma omp critical
      { total=dn_add(total,loc); }
      fails+=iv_fail; }
    double beta=up_add(0.6721159872,-total);
    printf("%s  rule %s  Lemma 4 %s  BUG=%d\n",VERSION,RULEW?"W":"S (shipped)",LEM4?"on":"off",BUGW);
    printf("NQ=%d N2=%d DEPTH=%d MODE=%d (%s)  M=%d  %s gain >= %.10f   beta_3 <= %.10f   ambiguous lens %ld  iv_fail %d  negv %ld\n",
           NQ,N2,DEP,MODE,MODE==3?"min + T3 strips":MODE==2?"min + inscribed disc":MODE?"min bound":"union bound",M,BUGW?"NOT A CERTIFICATE (deliberate error)":"CERTIFIED",total,beta,namb,fails+FAILS,NEGV);
    return 0; }
