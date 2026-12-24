/* Certified lower bound for the two-move gain of mst/NOTE.md section 4b (written from the NOTE text only).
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
static I RADI[M+1];
static double *LTLO,*LTUP;     /* lens(rad(ka/M), rad(kb/M), j/DINV) lower / upper; index (ka*(M+1)+kb)*(ND+1)+j */
#define LTI(a,b,j) (((size_t)(a)*(M+1)+(b))*(ND+1)+(j))
static double GLO[JG+1],GHI[JG+1];
static int NQ,N2,DEP,MODE,FAILS=0; static long namb=0;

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
static double *IQT;   /* [(mq*(M+1)+m2)*(ND+1)+jd] upper bound of Iq(xq = mq/M, x2 = m2/M, d = jd/DINV) */
static void build_vol(void){
    int R=M/NQ; PUP=malloc(sizeof(double)*NQ*NQ); SUP=malloc(sizeof(double)*NQ*NQ*(M+1));
    I0T=malloc(sizeof(double)*(M+1)*(ND+1)); IQT=malloc(sizeof(double)*(size_t)(M+1)*(M+1)*(ND+1));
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
      /* Iq (and I0 = Iq with xq = 0): slices s in [-(k+1), -k]/M: radii at offsets m2+k and mq+k (max) */
      #pragma omp for schedule(dynamic)
      for(int mq=0;mq<=M;mq++) for(int m2=0;m2<=M;m2++) for(int jd=0;jd<=ND;jd++){
          double v=0; for(int k=0; mq+k<M && m2+k<M; k++) v=up_add(v,up_mul(LTUP[LTI(m2+k,mq+k,jd)],mu));
          IQT[((size_t)mq*(M+1)+m2)*(ND+1)+jd]=v; if(mq==0) I0T[(size_t)m2*(ND+1)+jd]=v; }
      #pragma omp atomic
      FAILS+=iv_fail; }
}
typedef struct { double xlo,xhi,rlo,rhi, base, pup; int cq, mq; } QC;
static double vol_lo_q(double xlo,double xhi,double rlo,double rhi){ /* lower bound of int_{cell n R} 2 pi rho */
    double s=0; int K=16; for(int k=0;k<K;k++){ double a=xlo+(xhi-xlo)*k/K, b=xlo+(xhi-xlo)*(k+1)/K;   /* exact for power-of-2 widths */
        double top=fmin(dn_mul(rhi,rhi), dn_add(1.0,-up_mul(b,b))); double w=dn_add(top,-up_mul(rlo,rlo)); if(w>0) s=dn_add(s,dn_mul(dn_mul(IPI.lo,w),dn_add(b,-a))); }
    return s; }
static double cell_eval(const QC* Q,double x0,double x1,double y0,double y1,double z0,double z1,int dep){
    /* rho2 range, d range, |q2-q| range */
    double ymn = (y0<=0 && y1>=0)? 0 : fmin(fabs(y0),fabs(y1)), ymx=fmax(fabs(y0),fabs(y1));
    double r2lo=dn_add(dn_mul(ymn,ymn),dn_mul(z0,z0)), r2hi=up_add(up_mul(ymx,ymx),up_mul(z1,z1));
    double q2lo=dn_add(dn_mul(x0,x0),r2lo), q2hi=up_add(up_mul(x1,x1),r2hi);
    double dy0=dn_add(y0,-Q->rhi), dy1=up_add(y1,-Q->rlo); double dmn=(dy0<=0&&dy1>=0)?0:fmin(fabs(dy0),fabs(dy1)), dmx=fmax(fabs(dy0),fabs(dy1));
    double dlo2=dn_add(dn_mul(dmn,dmn),dn_mul(z0,z0)), dhi2=up_add(up_mul(dmx,dmx),up_mul(z1,z1));
    double dx0=dn_add(x0,-Q->xhi), dx1=up_add(x1,-Q->xlo); double xmn=(dx0<=0&&dx1>=0)?0:fmin(fabs(dx0),fabs(dx1)), xmx=fmax(fabs(dx0),fabs(dx1));
    double u2lo=dn_add(dn_mul(xmn,xmn),dlo2), u2hi=up_add(up_mul(xmx,xmx),dhi2);
    if(q2hi<=1.0 || u2lo>1.0) return 0;               /* surely outside S(q) */
    if(!(q2lo>1.0 && u2hi<=1.0)){                      /* undecided: split or drop */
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
    double L=dn_add(dn_add(cap,-i0),-sub); if(L<=0) return 0;
    int ms=(int)ceil(x1*M); double c=up_add(Q->base, SUP[(size_t)Q->cq*(M+1)+ms]);
    double g=dn_add(Glo(c), -Ghi(dn_add(c,L)));   /* c+L rounded down: node <= c+L */ if(g<=0) return 0;
    double vol=dn_mul(dn_mul(dn_mul(x1-x0,y1-y0),z1-z0),2.0);
    return dn_mul(vol,g); }
int main(int argc,char**argv){
    NQ=atoi(argv[1]); N2=atoi(argv[2]); DEP=atoi(argv[3]); MODE=atoi(argv[4]); iv_init();
    build_tables(); build_vol();
    if(argc>5){ /* debug: print table values for comparison with tm_float */
        for(double c=1;c<=9;c+=2) printf("G(%g) in [%.12g, %.12g]\n",c,GLO[(int)(c*KG)],GHI[(int)(c*KG)]);
        int R=M/NQ; for(int i=0;i<NQ;i+=NQ/4) for(int j=0;j<NQ;j+=NQ/4){ int c=i*NQ+j; printf("cell x[%g,%g] r[%g,%g]: Pup %.6f  Sup(x2=1/2) %.6f\n",(double)i/NQ,(double)(i+1)/NQ,(double)j/NQ,(double)(j+1)/NQ,PUP[c],SUP[(size_t)c*(M+1)+M/2]); }
        printf("I0(x2=.25,r=.5) %.6f  I0(x2=.5,r=1) %.6f  Iq(xq=.25,x2=.5,d=.25) %.6f\n", I0T[(M/4)*(ND+1)+DINV/2], I0T[(M/2)*(ND+1)+DINV], IQT[((size_t)(M/4)*(M+1)+M/2)*(ND+1)+DINV/4]);
        return 0; }
    double total=0; int fails=0;
    #pragma omp parallel reduction(+:fails)
    { iv_init(); double loc=0;
      #pragma omp for schedule(dynamic)
      for(int c=0;c<NQ*NQ;c++){ int i=c/NQ, j=c%NQ; QC Q; Q.xlo=(double)i/NQ; Q.xhi=(double)(i+1)/NQ; Q.rlo=(double)j/NQ; Q.rhi=(double)(j+1)/NQ;
          double wq=vol_lo_q(Q.xlo,Q.xhi,Q.rlo,Q.rhi); if(wq<=0) continue;
          I xh=ip(Q.xhi); I V=imul(IPI,isub(xh,idiv(imul(isqr(xh),xh),ip(3.0))));
          Q.pup=PUP[c]; Q.cq=c; Q.mq=(int)floor(Q.xlo*M);
          Q.base=up_add(up_add(idiv(iscale(IPI,2.0),ip(3.0)).hi, V.hi), Q.pup);
          double s=0; int ylo=(int)floor((Q.rlo-1.0)*N2)-1, yhi=(int)ceil((Q.rhi+1.0)*N2)+1;
          for(int a=0;a<N2;a++) for(int b=ylo;b<yhi;b++) for(int e=0;e<N2;e++)
              s=dn_add(s,cell_eval(&Q,(double)a/N2,(double)(a+1)/N2,(double)b/N2,(double)(b+1)/N2,(double)e/N2,(double)(e+1)/N2,DEP));
          loc=dn_add(loc,dn_mul(wq,s)); }
      #pragma omp critical
      { total=dn_add(total,loc); }
      fails+=iv_fail; }
    double beta=up_add(0.6721159872,-total);
    printf("NQ=%d N2=%d DEPTH=%d MODE=%d (%s)  M=%d  CERTIFIED gain >= %.10f   beta_3 <= %.10f   ambiguous lens %ld  iv_fail %d\n",
           NQ,N2,DEP,MODE,MODE?"min bound":"union bound",M,total,beta,namb,fails+FAILS);
    return 0; }
