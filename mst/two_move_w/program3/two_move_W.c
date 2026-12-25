/* Rigorous LOWER bound on the gain of the two-move search over the one-move search (3D MST upper bound).
   See NOTE.md in this folder.  Threshold rescaled to 1, intensity t = r^3, v = origin.
     H = {|p|<=1, p1<0},  R = {|p|<=1, p1>=0},  q = leftmost point of R \ {v},  P(q) = B(q,1) n {p1<0} \ H,
     S(q) = B(q,1) n {p1>=0} \ B(0,1),  q2 = leftmost point of S(q),  P2 = B(q2,1) n {p1<0} \ (B(0,1) u B(q,1)).
   gain = int_0^{5/2} dr e^{-t 2pi/3} t int_R dq e^{-t V(x_q) - t|P(q)|}
                                     t int_{S(q)} dq2 e^{-t|S(q)_{<x2}|} (1 - e^{-t|P2|}),
   and beta_3 <= (certified one-move bound) - gain.
   Every factor is >= 0, so dropping cells or using lower bounds of each factor gives a lower bound.
   Volumes are cell sums over slices p1 = s of 2D disk areas; the disk-intersection area lens2(a,b,d) is increasing
   in a and b and decreasing in d, so it is evaluated at the extreme corner of each slice/cell.
   Usage: two_move_relC NQ NUX NUR NPSI NSL TF M NY
   Version with q2 = q + u in coordinates relative to q (u = (ux, urho, psi)); see ../d3/two_move/NOTE.md.

   NEW in this file (bound (C) of PROOF_C.md, written from its text only):
     |P2| = cap - I0 - Iq + T3,  T3 = |B(q2) n B(q) n B(0) n {p1<0}|,  and  0 <= Iq - T3 <= |P(q)|.
     So |P2| >= cap_lo - I0_U - min(P_U, Iq_U - T_lo).
   T_lo is a lower bound of T3 on a coarse box of (xq, rho_q, ux, urho, psi) (TF fine cells per side), from
   M slices in p1 and strips of width 1/NY in y (Lemmas 2 and 3 of PROOF_C.md).  The program prints three sums:
   with the old union bound, with min(P_U, Iq_U), and with (C).  */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <fenv.h>
#include "ivexp.h"
#pragma omp threadprivate(iv_fail)
static int anyfail=0;
#define FLUSHFAIL() do{ if(iv_fail){ _Pragma("omp critical") anyfail=1; iv_fail=0; } }while(0)

static inline double lo_(I a){ return a.lo; }
static inline double hi_(I a){ return a.hi; }
/* enclosure of the area of D(0,a) n D(d,b) at exact doubles a, b, d >= 0 */
static I lens2(double a, double b, double d){
    if(a<=0 || b<=0) return ip(0.0);
    if(d>=a+b) return ip(0.0);
    double m=fmin(a,b);
    if(d<=fabs(a-b)) return imul(IPI, isqr(ip(m)));
    I A=ip(a), B=ip(b), D=ip(d);
    I c1=idiv(iadd(isqr(D), isub(isqr(A),isqr(B))), imul(ip(2.0),imul(D,A)));
    I c2=idiv(iadd(isqr(D), isub(isqr(B),isqr(A))), imul(ip(2.0),imul(D,B)));
    I K=imul(imul(isub(iadd(A,B),D), iadd(D,isub(A,B))), imul(iadd(D,isub(B,A)), iadd(D,iadd(A,B))));
    if(K.lo<0) K.lo=0;
    I r=isub(iadd(imul(isqr(A),iacos(c1)), imul(isqr(B),iacos(c2))), iscale(isqrt(K),0.5));
    /* clamp to the trivial range [0, pi m^2] */
    I full=imul(IPI,isqr(ip(m)));
    if(r.lo<0) r.lo=0; if(r.hi>full.hi) r.hi=full.hi;
    return r;
}
/* chord radius sqrt(1-u^2) bounds for u in [u0,u1] (any signs): max and min, outward */
static double crad_hi(double u0,double u1){ double m = (u0<=0 && u1>=0)? 0 : fmin(fabs(u0),fabs(u1));
    I v=isub(ip(1.0),isqr(ip(m))); if(v.hi<=0) return 0; return hi_(isqrt(ip(v.hi))); }
static double crad_lo(double u0,double u1){ double m=fmax(fabs(u0),fabs(u1));
    I v=isub(ip(1.0),isqr(ip(m))); if(v.lo<=0) return 0; return lo_(isqrt(ip(v.lo))); }

/* ---- Lemma 2 + Lemma 3 of PROOF_C.md: lower bound of T3 = |B(q2) n B(q) n B(0) n {p1<0}| valid for all
   0 <= xq <= xb, rho_q in [ra,rb], 0 <= x2 <= x2b, (y2,z2) in Y x Z.  FE_DOWNWARD is in force. ---- */
static double sd(int j,int M){ return -((double)j/M); }
static double Tlow(double xb,double ra,double rb,double x2b,I Y,I Z,int M,int NY){
    double rm=0.5*(ra+rb); if(rm<ra) rm=ra; if(rm>rb) rm=rb;
    double eq=fmax(up_add(rm,-ra),up_add(rb,-rm));
    double yc=0.5*(Y.lo+Y.hi), zc=0.5*(Z.lo+Z.hi);
    double ey=fmax(up_add(yc,-Y.lo),up_add(Y.hi,-yc)), ez=fmax(up_add(zc,-Z.lo),up_add(Z.hi,-zc));
    if(ey<0) ey=0; if(ez<0) ez=0;
    double e2=nextafter(sqrt(up_add(up_mul(ey,ey),up_mul(ez,ez))),INFINITY);
    double total=0;
    for(int k=0;k<M;k++){ double s0=sd(k+1,M), s1=sd(k,M); double wid=dn_add(s1,-s0); if(wid<=0) continue;
        double dq=up_add(xb,-s0), d2=up_add(x2b,-s0); if(dq>=1 || d2>=1) break;
        double r[3], cy[3], cz[3];
        r[0]=crad_lo(s0,s0); cy[0]=0; cz[0]=0;
        r[1]=dn_add(crad_lo(dq,dq),-eq); cy[1]=rm; cz[1]=0;
        r[2]=dn_add(crad_lo(d2,d2),-e2); cy[2]=yc; cz[2]=zc;
        if(r[0]<=0 || r[1]<=0 || r[2]<=0) continue;
        double ylo=-r[0], yhi=r[0];
        for(int i=1;i<3;i++){ if(cy[i]-r[i]>ylo) ylo=cy[i]-r[i]; if(up_add(cy[i],r[i])<yhi) yhi=up_add(cy[i],r[i]); }
        if(!(ylo<yhi)) continue;
        int j0=(int)floor(ylo*NY)-1, j1=(int)ceil(yhi*NY)+1; double area=0;
        for(int j=j0;j<j1;j++){ double Y0=(double)j/NY, Y1=(double)(j+1)/NY; double w=dn_add(Y1,-Y0); if(w<=0) continue;
            double lo=-INFINITY, hi=INFINITY; int ok=1;
            for(int i=0;i<3;i++){
                double d=fmax(fmax(-(Y0-cy[i]),up_add(Y0,-cy[i])), fmax(-(Y1-cy[i]),up_add(Y1,-cy[i])));   /* >= max |y - cy| on the strip */
                double v=dn_mul(r[i],r[i])-up_mul(d,d); if(!(v>0)){ ok=0; break; }
                double wi=sqrt(v);                                  /* rounded down */
                double l=up_add(cz[i],-wi), h=dn_add(cz[i],wi);
                if(l>lo) lo=l; if(h<hi) hi=h; }
            if(!ok) continue;
            double len=dn_add(hi,-lo); if(len>0) area=dn_add(area,dn_mul(len,w)); }
        total=dn_add(total,dn_mul(area,wid)); }
    return total;
}

int main(int argc,char**argv){
    if(argc<9){ fprintf(stderr,"usage: NQ NUX NUR NPSI NSL TF M NY\n"); return 1; }
    int NQ=atoi(argv[1]), NUX=atoi(argv[2]), NUR=atoi(argv[3]), NPSI=atoi(argv[4]), NSL=atoi(argv[5]);
    int TF=atoi(argv[6]), MT=atoi(argv[7]), NY=atoi(argv[8]);
    if(NQ%TF||NUX%TF||NUR%TF||NPSI%TF){ fprintf(stderr,"TF must divide NQ, NUX, NUR, NPSI\n"); return 1; }
    iv_init();
    #pragma omp parallel
    { iv_init(); }
    if(getenv("TEST")){ /* float check of Tlow (not part of the proof): random boxes, random points, T3 by a fine midpoint sum */
        int nt=atoi(getenv("TEST")); double worst=1e9, sr=0; int cnt=0; srand(12345);
        #define RU ((double)rand()/RAND_MAX)
        for(int it=0;it<nt;it++){ double h=1.0/(NQ/TF);
            double xa=floor(RU*0.9/h)*h, xb=xa+h, ra=floor(RU*0.9/h)*h, rb=ra+h; double uxa=-1+floor(RU*1.9/h)*h, uxb=uxa+h, ura=floor(RU*0.95/h)*h, urb=ura+h;
            double hp=M_PI/(NPSI/TF); double pa=floor(RU*(NPSI/TF))*hp, pb=pa+hp; if(xa+uxa<0) continue;
            I cosF=ihull(ip(cos(pa)),ip(cos(pb))); cosF.lo-=1e-15; cosF.hi+=1e-15; if(cosF.lo<-1) cosF.lo=-1; if(cosF.hi>1) cosF.hi=1;
            I sin2=isub(ip(1.0),isqr(cosF)); if(sin2.lo<0) sin2.lo=0; I sinF=isqrt(sin2); I RQ={ra,rb}, UR={ura,urb};
            double tl=Tlow(xb,ra,rb,xb+uxb,iadd(RQ,imul(UR,cosF)),imul(UR,sinF),MT,NY);
            for(int rep=0;rep<3;rep++){ double xq=xa+RU*h, rq=ra+RU*h, ux=uxa+RU*h, ur=ura+RU*h, ps=pa+RU*hp; double x2=xq+ux, y2=rq+ur*cos(ps), z2=ur*sin(ps);
                double T3=0; int NS=200, NG2=200;
                for(int k=0;k<NS;k++){ double sv=-(k+0.5)/NS; double b2=1-sv*sv, a2q=1-(sv-xq)*(sv-xq), a22=1-(sv-x2)*(sv-x2); if(a2q<=0||a22<=0) continue; double ar=0;
                    for(int j=0;j<NG2;j++){ double y=-1+(j+0.5)*2.0/NG2; double v0=b2-y*y, v1=a2q-(y-rq)*(y-rq), v2=a22-(y-y2)*(y-y2); if(v0<=0||v1<=0||v2<=0) continue;
                        double lo=fmax(fmax(-sqrt(v0),-sqrt(v1)),z2-sqrt(v2)), hi=fmin(fmin(sqrt(v0),sqrt(v1)),z2+sqrt(v2)); if(hi>lo) ar+=(hi-lo)*2.0/NG2; }
                    T3+=ar/NS; }
                if(T3-tl<worst) worst=T3-tl; if(T3>1e-3){ sr+=tl/T3; cnt++; } } }
        printf("TEST: worst T3 - T_lo = %.6f (must be >= about -1e-4, the error of the float sum); mean T_lo/T3 = %.3f over %d points\n",worst,sr/cnt,cnt); return 0; }
    /* ---- G(c) = int_0^{5/2} r^6 e^{-c r^3} dr, lower/upper on a c-grid ---- */
    const int NG=6000, NRG=20000; const double CG0=2.0, DG=0.002;
    double *Glo=malloc(sizeof(double)*(NG+1)), *Ghi=malloc(sizeof(double)*(NG+1));
    #pragma omp parallel for schedule(dynamic)
    for(int g=0; g<=NG; g++){ double c=CG0+g*DG; double lo=0, hi=0;
        for(int j=0;j<NRG;j++){ double r0=2.5*j/NRG, r1=2.5*(j+1)/NRG, dr=r1-r0;
            I R0=ip(r0), R1=ip(r1); I R03=imul(isqr(R0),R0), R13=imul(isqr(R1),R1);
            I eA=iexpneg(imul(ip(c),R13)), eB=iexpneg(imul(ip(c),R03));
            lo += lo_(imul(imul(isqr(R03),eA),ip(dr)));
            hi = up_add(hi, hi_(imul(imul(isqr(R13),eB),ip(dr)))); }
        Glo[g]=lo; Ghi[g]=hi; FLUSHFAIL(); }
    const double URMAX=getenv("URMAX")?atof(getenv("URMAX")):1.0;        /* range of u_rho; 2 covers second points of R far from q */
    const int OLD=getenv("OLD")!=NULL;
    const double hq=1.0/NQ, hux=2.0/NUX, hur=URMAX/NUR, hpsi=M_PI/NPSI;
    const int NT=512; const double ht=2.0/NT;      /* table grid for x2 and rho2 in [0,2] */
    /* I0 upper at (x2 >= x2g, rho2 >= rho2g):  |B(q2,1) n B(0,1) n {p1<0}| */
    double *I0t=malloc(sizeof(double)*(NT+1)*(NT+1));
    #pragma omp parallel for schedule(dynamic)
    for(int k=0;k<=NT;k++){ double x2=k*ht;
        for(int l=0;l<=NT;l++){ double r2=l*ht; I s=ip(0.0);
            for(int j=0;j<NSL;j++){ double s1=-1.0+(double)(j+1)/NSL;
                double a=crad_hi(s1-x2,s1-x2), b=crad_hi(s1,s1);
                s=iadd(s, idiv(lens2(a,b,r2),ip((double)NSL))); }
            I0t[k*(NT+1)+l]=hi_(s); }
        FLUSHFAIL(); }
    /* F lower at (x2 <= x2g, rho2 >= rho2g):  F = cap - I0 = |B(q2,1) n {p1<0} \ B(0,1)|, decreasing in x2, increasing in rho2.
       Slice [s0,s1] of [-1,0]: area(D2 \ D0) = pi a^2 - lens(a, b, rho2) is increasing in a and decreasing in b;
       a >= a(s0) (at the grid x2), b <= b(s1). */
    double *Ft=malloc(sizeof(double)*(NT+1)*(NT+1)); const int NSF=4*NSL;
    #pragma omp parallel for schedule(dynamic)
    for(int k=0;k<=NT;k++){ double x2=k*ht;
        for(int l=0;l<=NT;l++){ double r2=l*ht; double acc=0;
            for(int j=0;j<NSF;j++){ double s0=-1.0+(double)j/NSF, s1=-1.0+(double)(j+1)/NSF;
                double a=crad_lo(s0-x2,s0-x2), b=crad_hi(s1,s1);
                double term=lo_(imul(IPI,isqr(ip(a))))-hi_(lens2(a,b,r2)); if(term>0) acc+=term/NSF; }   /* rounding mode is downward */
            Ft[k*(NT+1)+l]=acc; }
        FLUSHFAIL(); }
    /* Iq upper at (x2 >= x2g, xq >= xqlo(i), d >= urho_lo(m)):  |B(q2,1) n B(q,1) n {p1<0}| */
    double *Iqt=malloc(sizeof(double)*(NT+1)*NQ*NUR);
    #pragma omp parallel for schedule(dynamic)
    for(int k=0;k<=NT;k++){ double x2=k*ht;
        for(int i=0;i<NQ;i++){ double xq=i*hq;
            for(int m=0;m<NUR;m++){ double d=m*hur; I s=ip(0.0);
                for(int j=0;j<NSL;j++){ double s1=-1.0+(double)(j+1)/NSL;
                    double a=crad_hi(s1-x2,s1-x2), b=crad_hi(s1-xq,s1-xq);
                    s=iadd(s, idiv(lens2(a,b,d),ip((double)NSL))); }
                Iqt[((size_t)k*NQ+i)*NUR+m]=hi_(s); } }
        FLUSHFAIL(); }
    /* ---- T_lo table on coarse boxes (TF fine cells per side) ---- */
    const int TQ=NQ/TF, TUX=NUX/TF, TUR=NUR/TF, TPSI=NPSI/TF;
    size_t nT=(size_t)TQ*TQ*TUX*TUR*TPSI; float *Tt=calloc(nT,sizeof(float));
    #pragma omp parallel for schedule(dynamic)
    for(int IJ=0; IJ<TQ*TQ; IJ++){ int Iq=IJ/TQ, Jq=IJ%TQ;
        double xlo=(Iq*TF)*hq, xhi=((Iq+1)*TF)*hq, plo=(Jq*TF)*hq, phi_=((Jq+1)*TF)*hq;
        if(xlo*xlo+plo*plo>1.0000001) continue;                       /* no fine cell of this box lies in R */
        for(int A=0;A<TUX;A++){ double uxlo=-1.0+(A*TF)*hux, uxhi=-1.0+((A+1)*TF)*hux;
            double x2b=up_add(xhi,uxhi); if(x2b<=0) continue; if(xlo+uxlo>=1) continue;
            double uxmin=(uxlo<=0&&uxhi>=0)?0:fmin(fabs(uxlo),fabs(uxhi));
            for(int Mr=0;Mr<TUR;Mr++){ double urlo=(Mr*TF)*hur, urhi=((Mr+1)*TF)*hur;
                if(uxmin*uxmin+urlo*urlo>1.0000001 && (OLD || uxhi<=0)) continue;  /* every fine cell of this box has |u| > 1 somewhere; such cells are kept only for u_x >= 0 (second point in R) */
                for(int Pp=0;Pp<TPSI;Pp++){ int p0=Pp*TF, p1=(Pp+1)*TF-1;
                    I F={ p0*hpsi*(1-1e-15), (p1+1)*hpsi*(1+1e-15) }; if(p0==0) F.lo=0;
                    I cosF=ihull(ip(cos(F.lo)),ip(cos(F.hi))); cosF.lo-=1e-15; cosF.hi+=1e-15; if(cosF.lo<-1) cosF.lo=-1; if(cosF.hi>1) cosF.hi=1;
                    I sin2=isub(ip(1.0),isqr(cosF)); if(sin2.lo<0) sin2.lo=0; if(sin2.hi<0) sin2.hi=0; I sinF=isqrt(sin2);
                    I RQ={plo,phi_}, UR={urlo,urhi};
                    I Y=iadd(RQ,imul(UR,cosF)), Z=imul(UR,sinF);
                    double t=Tlow(xhi,plo,phi_,x2b,Y,Z,MT,NY);
                    float tf=(float)t; if((double)tf>t) tf=nextafterf(tf,-INFINITY); if(tf<0) tf=0;
                    Tt[((((size_t)Iq*TQ+Jq)*TUX+A)*TUR+Mr)*TPSI+Pp]=tf; } } }
        FLUSHFAIL(); }
    double total=0, totalU=0, totalM=0; long npairs=0, outrange=0, negerr=0;
    #pragma omp parallel for schedule(dynamic) reduction(+:npairs,outrange,negerr)
    for(int ij=0; ij<NQ*NQ; ij++){
        int i=ij/NQ, jq=ij%NQ; double xlo=i*hq, xhi=(i+1)*hq, plo=jq*hq, phi_=(jq+1)*hq;
        I in=iadd(isqr(ip(xhi)),isqr(ip(phi_))); if(in.hi>1) continue;            /* q-cell inside R */
        double Vhi=hi_(imul(IPI, isub(ip(xhi), idiv(imul(isqr(ip(xhi)),ip(xhi)),ip(3.0)))));
        I u=isub(ip(1.0),ip(xlo)); double capq=hi_(idiv(imul(IPI,imul(isqr(u),iadd(ip(2.0),ip(xlo)))),ip(3.0)));
        I s=ip(0.0);
        for(int j=0;j<NSL;j++){ double s0=-1.0+(double)j/NSL;
            double a=crad_lo(s0-xhi,s0-xhi), b=crad_lo(s0,s0);
            s=iadd(s, idiv(lens2(a,b,phi_),ip((double)NSL))); }
        double Phi=up_add(capq,-lo_(s)); if(Phi<0) Phi=0;
        if((!OLD || getenv("OLDF")) && !getenv("NOF")){                     /* Lemma 4, upper side: |P(q)| = F(xq, rhoq) <= F(xlo, phi_) */
            double accF=0; const int NSP=4*NSL;
            for(int j=0;j<NSP;j++){ double s0=-1.0+(double)j/NSP, s1=-1.0+(double)(j+1)/NSP;
                double a=crad_hi(s1-xlo,s1-xlo), b=crad_lo(s0,s0);
                double term=up_add(hi_(imul(IPI,isqr(ip(a)))),-lo_(lens2(a,b,phi_))); if(term<0) term=0;
                accF=up_add(accF, -((-term)/NSP)); }                 /* division rounded up */
            if(accF<Phi) Phi=accF; }
        /* US[k] >= |B(q,1) n {0 <= p1 < k ht} \ B(0,1)|, k = 0..NT, for all q in the cell */
        double *US=malloc(sizeof(double)*(NT+1)); double acc=0; US[0]=0; int ms=4;
        for(int k=0;k<NT;k++){
            for(int j=0;j<ms;j++){ double s0=k*ht+j*ht/ms, s1=k*ht+(j+1)*ht/ms;
                double dlo = (s1<xlo)? xlo-s1 : (s0>xhi? s0-xhi : 0);
                double dhi = fmax(fabs(s0-xhi),fabs(s1-xlo));
                double amax=crad_hi(dlo,dlo), amin=crad_lo(dhi,dhi), bmin=crad_lo(s1,s1);
                I area=isub(imul(IPI,isqr(ip(amax))), ip(lo_(lens2(amin,bmin,phi_))));
                double ar=hi_(area); if(ar<0) ar=0;
                acc=up_add(acc, up_mul(ar, ht/ms)); }
            US[k+1]=acc; }
        double volq=lo_(imul(IPI, iscale(isub(isqr(ip(phi_)),isqr(ip(plo))), hq)));
        double part=0, partU=0, partM=0;
        for(int a=0;a<NUX;a++){ double uxlo=-1.0+a*hux, uxhi=-1.0+(a+1)*hux;
            double x2lo=xlo+uxlo, x2hi=up_add(xhi,uxhi);
            if(x2lo<0 || x2lo>=1) continue;                                          /* need x2 >= 0; cap = 0 beyond 1 */
            double uxm=fmax(fabs(uxlo),fabs(uxhi));
            for(int m=0;m<NUR;m++){ double urlo=m*hur, urhi=(m+1)*hur;
                I un=iadd(isqr(ip(uxm)),isqr(ip(urhi))); int nearq=!(un.hi>1);       /* |u| <= 1 on the cell */
                if(!nearq && (OLD || !(uxlo>=0))) continue;
                for(int p=0;p<NPSI;p++){
                    I F={ p*hpsi*(1-1e-15), (p+1)*hpsi*(1+1e-15) }; if(p==0) F.lo=0;
                    I cosF=ihull(ip(cos(F.lo)),ip(cos(F.hi))); cosF.lo-=1e-15; cosF.hi+=1e-15; if(cosF.lo<-1) cosF.lo=-1; if(cosF.hi>1) cosF.hi=1;
                    I RQ={plo,phi_}, UR={urlo,urhi};
                    I r2sq=iadd(iadd(isqr(RQ),isqr(UR)), iscale(imul(imul(RQ,UR),cosF),2.0));
                    if(r2sq.lo<0) r2sq.lo=0;
                    I n2=iadd(isqr(ip(x2lo)), ip(r2sq.lo)); int inS=(n2.lo>1);            /* |q2| > 1 on the cell: q2 in S(q) */
                    /* VARIANT W (Stage A, d3up3): the second point is the leftmost point of W(q) = S(q) u R_{>xq}.
                       A cell with ux >= 0 is kept even if it meets B(0,1): there q2 is in S(q) or in R_{>xq}, and
                       in both cases the empty region is inside R_{<x2} u P(q) u S(q)_{<x2}. */
                    I n2h=iadd(isqr(ip(x2hi)), ip(r2sq.hi)); int inR=(n2h.hi<=1) && (uxlo>=0);   /* kind (b): |q2| <= 1 and x2 >= xq on the cell */
                    if(OLD){ if(!(inS && nearq)) continue; }
                    else if(!( (inS && nearq) || inR || (uxlo>=0 && nearq) )) continue;                 /* kinds (a), (b), (c) of PROOF_W.md */
                    double r2lo=lo_(isqrt(ip(r2sq.lo)));
                    int kx=(int)floor(x2lo/ht); while(kx>0 && kx*ht>x2lo) kx--;        /* table points <= true values */
                    int kr=(int)floor(r2lo/ht); while(kr>0 && kr*ht>r2lo) kr--; if(kr>NT) kr=NT;
                    int ku=(int)ceil(x2hi/ht); while(ku*ht<x2hi) ku++; if(ku>NT){ outrange++; continue; }
                    double i0=I0t[kx*(NT+1)+kr], iq=Iqt[((size_t)kx*NQ+i)*NUR+m];
                    double capLo = (x2hi>=1)? 0 : lo_(idiv(imul(IPI,imul(isqr(isub(ip(1.0),ip(x2hi))),iadd(ip(2.0),ip(x2hi)))),ip(3.0)));
                    double tlo=Tt[((((size_t)(i/TF)*TQ+(jq/TF))*TUX+(a/TF))*TUR+(m/TF))*TPSI+(p/TF)];
                    double iqT=up_add(iq,-tlo); if(iqT<0){ negerr++; continue; }      /* Iq_U - T_lo < 0 would be an error */
                    double base=capLo-i0;                                             /* rounded down */
                    if((!OLD || getenv("OLDF")) && !getenv("NOF")){ double Fl=Ft[ku*(NT+1)+kr]; if(Fl>base) base=Fl; }   /* Lemma 4: F at (x2 >= x2hi grid point, rho2 <= r2lo grid point) */
                    double Lv[3]; Lv[0]=base-iq; Lv[1]=base-fmin(Phi,iq); Lv[2]=base-fmin(Phi,iqT);
                    if(Lv[2]<=0) continue;
                    /* rule W: the empty region on the right is R_{<max(xq,x2)} u S(q)_{<x2}, for q2 in S(q) as well */
                    double Vuse=Vhi; if(!OLD && x2hi>xlo){ double xx=x2hi<1?x2hi:1.0; Vuse=hi_(imul(IPI, isub(ip(xx), idiv(imul(isqr(ip(xx)),ip(xx)),ip(3.0))))); if(Vuse<Vhi) Vuse=Vhi; }
                    double A=up_add(up_add(Vuse,Phi),US[ku]);
                    I cu=iadd(idiv(iscale(IPI,2.0),ip(3.0)), ip(A)); double c=cu.hi;
                    int g1=(int)ceil((c-CG0)/DG); while(CG0+g1*DG<c) g1++;
                    if(g1<0 || g1>NG){ outrange++; continue; }
                    /* u-cell volume, psi in [0,pi] doubled by symmetry: (urhi^2-urlo^2) * hpsi * hux */
                    double vol2=lo_(imul(iscale(isub(isqr(ip(urhi)),isqr(ip(urlo))), hux), ip(hpsi*(1-1e-15))));
                    double Dv[3];
                    for(int v=0;v<3;v++){ Dv[v]=0; double L=Lv[v]; if(L<=0) continue; double cl=dn_add(c,L);
                        int g2=(int)floor((cl-CG0)/DG); while(g2>0 && CG0+g2*DG>cl) g2--;
                        if(g2>NG) g2=NG; if(g2<=g1) continue;
                        double D=Glo[g1]-Ghi[g2]; if(D>0) Dv[v]=D; }
                    partU += Dv[0]*volq*vol2; partM += Dv[1]*volq*vol2;
                    if(Dv[2]<=0) continue; double D=Dv[2];
                    part += D*volq*vol2; npairs++;
                } } }
        free(US);
        FLUSHFAIL();
        #pragma omp critical
        { total += part; totalU += partU; totalM += partM; }
    }
    printf("two-move gain (relative coordinates): NQ=%d NUX=%d NUR=%d NPSI=%d NSL=%d TF=%d M=%d NY=%d, pairs %ld, out of range %ld, negative Iq_U - T_lo %ld\n",NQ,NUX,NUR,NPSI,NSL,TF,MT,NY,npairs,outrange,negerr);
    if(negerr) anyfail=1;
    printf("  union bound  cap - I0 - Iq                : gain >= %.10f\n", totalU);
    printf("  min bound    cap - I0 - min(P, Iq)        : gain >= %.10f\n", totalM);
    printf("  bound (C)    cap - I0 - min(P, Iq - T_lo) : CERTIFIED gain >= %.10f   (iv_fail=%d)\n", total, anyfail);
    printf("  beta_MST(3) <= 0.6721159872 - gain <= %.10f\n", up_add(0.6721159872,-total));
    return 0;
}
