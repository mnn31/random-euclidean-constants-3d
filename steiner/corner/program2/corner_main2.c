/* 3D dominant corner rule (page 114a): second program for the main term alone, written from the proof
   note (sections 5 to 7) only.
   main >= sum over cells C inside Dom and classes j of max(0, K1 rho0 g1_lo P_j,lo |C|).
   Differences from the text (both are valid bounds):
   - the volume of three balls is bounded below by inclusion-exclusion,
       |B1 u B2 u B3| = sum |Bi| - J12 - J13 - J23 + |B1 n B2 n B3|,
     with the triple intersection bounded below by slices parallel to the plane of the centres (its slice area is
     nonincreasing in the height, so the right-end Riemann sum is a lower bound) and, in each slice, by strips
     (on a strip the chords of the discs contain fixed intervals; see CHECK.md).
   One rounding mode (FE_DOWNWARD, upper ends by negation; iv.h).
   Build: gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -o corner_main2 corner_main2.c -lm
   Run:   ./corner_main2 H NSL NST      (cells of side 1/H, slices 1/NSL, strips 1/NST; all powers of two) */
#include "iv.h"
#include <omp.h>
static I OMEGA;                       /* 4 pi / 3 */
static I icube(I a){ return imul(isqr(a),a); }      /* a >= 0 */
static I icbrt(I x){ I r; double c=cbrt(x.lo); double lo=dn_mul(c,1.0-1e-15); int g=0;
    while(up_mul(up_mul(lo,lo),lo)>x.lo && g++<100) lo=dn_mul(lo,1.0-1e-15);
    c=cbrt(x.hi); double hi=up_mul(c,1.0+1e-15); int g2=0;
    while(dn_mul(dn_mul(hi,hi),hi)<x.hi && g2++<100) hi=up_mul(hi,1.0+1e-15);
    if(g>=100||g2>=100||!(x.lo>0)) iv_fail=1; r.lo=lo; r.hi=hi; return r; }
static I ipow73(I V){ return idiv(ip(1.0), imul(isqr(V),icbrt(V))); }       /* V^(-7/3), V > 0 */
/* J(r1, r2, D): volume of the intersection of two balls (radii exact doubles, distance an interval) */
static I Jlens(double r1,double r2,I D,long* amb){
    I s=iadd(ip(r1),ip(r2)), d=isub(ip(r1),ip(r2)); double ad_lo=fmax(0,fmax(d.lo,-d.hi)), ad_hi=fmax(fabs(d.lo),fabs(d.hi));
    double rm=fmin(r1,r2); I full=imul(OMEGA,icube(ip(rm)));
    if(D.lo>=s.hi){ return ip(0.0); }
    if(D.hi<=ad_lo){ return full; }
    if(D.lo>ad_hi && D.hi<s.lo && D.lo>0){
        I a=isqr(isub(s,D));                                                  /* (r1+r2-D)^2 */
        I b=isub(iadd(isqr(D),iscale(imul(D,s),2.0)),iscale(isqr(d),3.0));    /* D^2 + 2D(r1+r2) - 3(r1-r2)^2 */
        I v=idiv(imul(IPI,imul(a,b)),iscale(D,12.0));
        if(v.lo<0) v.lo=0; if(v.hi>full.hi) v.hi=full.hi; return v; }
    (*amb)++; I r={0,full.hi}; return r; }
static int NSL=128,NST=512;
/* lower bound of |B((0,0,0),r[0]) n B((1,0,0),r[1]) n B((cx,cy,0),r[2])| ; r[] exact doubles (lower bounds of the radii) */
static double T3lo(double cx,double cy,const double* r){
    const double CX[3]={0,1,cx}, CY[3]={0,0,cy}; double w=1.0/NST, T=0;
    for(int k=1;;k++){ double h=(double)k/NSL; double R2[3]; int ok=1;
        for(int i=0;i<3;i++){ R2[i]=dn_add(dn_mul(r[i],r[i]),-up_mul(h,h)); if(!(R2[i]>0)) ok=0; }
        if(!ok) break;
        double lo=-1e9,hi=1e9; for(int i=0;i<3;i++){ double R=isqrt(ip(R2[i])).hi; lo=fmax(lo,CX[i]-R); hi=fmin(hi,up_add(CX[i],R)); }
        int j0=(int)floor(lo*NST)-1, j1=(int)ceil(hi*NST)+1; double acc=0;
        for(int j=j0;j<j1;j++){ double Y=(double)j*w, Y1=(double)(j+1)*w; double zlo=-1e9,zhi=1e9; int in=1;
            for(int i=0;i<3;i++){ double d=fmax(fmax(up_add(Y,-CX[i]),up_add(CX[i],-Y)),fmax(up_add(Y1,-CX[i]),up_add(CX[i],-Y1)));
                double v=dn_add(R2[i],-up_mul(d,d)); if(!(v>0)){ in=0; break; } double hw=isqrt(ip(v)).lo;
                zlo=fmax(zlo,up_add(CY[i],-hw)); zhi=fmin(zhi,dn_add(CY[i],hw)); }
            if(!in) continue; double len=dn_add(zhi,-zlo); if(len>0) acc=dn_add(acc,len); }
        T=dn_add(T,dn_mul(acc,w)); }
    return dn_mul(dn_mul(T,2.0),1.0/NSL); }
/* lower bound of the volume of the union of the three balls above */
static double U3lo(double cx,double cy,const double* r,long* amb){
    I s=iadd(iadd(icube(ip(r[0])),icube(ip(r[1]))),icube(ip(r[2]))); I v=imul(OMEGA,s);
    I D13=isqrt(iadd(isqr(ip(cx)),isqr(ip(cy)))), D23=isqrt(iadd(isqr(isub(ip(cx),ip(1.0))),isqr(ip(cy))));
    v=isub(v,Jlens(r[0],r[1],ip(1.0),amb)); v=isub(v,Jlens(r[0],r[2],D13,amb)); v=isub(v,Jlens(r[1],r[2],D23,amb));
    return dn_add(v.lo,T3lo(cx,cy,r)); }
int main(int argc,char** argv){
    int H=argc>1?atoi(argv[1]):256; if(argc>2) NSL=atoi(argv[2]); if(argc>3) NST=atoi(argv[3]); iv_init();
    OMEGA=idiv(iscale(IPI,4.0),ip(3.0));
    I G43={0.8929795115692491,0.8929795115692493};                          /* Gamma(4/3) = 0.892979511569249211... */
    I K1=idiv(imul(iscale(isqr(IPI),8.0),idiv(iscale(G43,4.0),ip(3.0))),ip(3.0));   /* 8 pi^2 Gamma(7/3)/3 */
    I SQ3=isqrt(ip(3.0));
    double tot[3]={0,0,0}; long amb=0, ncell=0, fails=0; double hh=1.0/H, delta=up_mul(isqrt(ip(2.0)).hi,0.5*hh);
    #pragma omp parallel reduction(+:amb,ncell,fails)
    { iv_init(); double loc[3]={0,0,0};
      #pragma omp for schedule(dynamic,16)
      for(int c=0;c<H*H;c++){ int ix=c/H-H/2, ir=c%H; iv_fail=0;
        I x={(double)ix*hh,(double)(ix+1)*hh}, rho={(double)ir*hh,(double)(ir+1)*hh};
        I t2=iadd(isqr(x),isqr(rho)); I t=isqrt(t2);
        if(!(t.hi<1 && rho.lo>0 && x.lo>-dn_mul(t.lo,0.5) && x.hi<=dn_mul(dn_mul(t.lo,t.lo),0.5))) continue;
        ncell++;
        I sig=isqrt(iadd(isqr(isub(ip(1.0),x)),isqr(rho)));
        I S=isqrt(iadd(iadd(isub(t2,x),ip(1.0)),imul(SQ3,rho))); I g1=isub(iadd(t,ip(1.0)),S);
        double pref=dn_mul(dn_mul(dn_mul(K1.lo,rho.lo),dn_mul(hh,hh)),1.0); if(!(g1.lo>0)) continue;
        pref=dn_mul(pref,g1.lo);
        /* two-ball volumes at the upper corner (V1 increases in t and sig; V2, V3 increase in t) */
        I th=ip(t.hi); I base=imul(OMEGA,iadd(icube(th),ip(1.0)));
        double V1hi=isub(base,Jlens(t.hi,1.0,ip(sig.hi),&amb)).hi;
        double V2hi=isub(base,Jlens(t.hi,1.0,ip(1.0),&amb)).hi;
        double V3hi=isub(iscale(OMEGA,2.0),Jlens(1.0,1.0,th,&amb)).hi;
        double cx=((double)ix+0.5)*hh, cy=((double)ir+0.5)*hh;
        double r2[3]={t.lo,1.0,dn_add(t.lo,-delta)}, r3[3]={1.0,1.0,dn_add(1.0,-delta)};
        double P1=ipow73(ip(V1hi)).lo, P2=0, P3=0;
        if(r2[2]>0){ double V2p=U3lo(cx,cy,r2,&amb); if(V2p>V2hi) P2=dn_add(ipow73(ip(V2hi)).lo,-ipow73(ip(V2p)).hi); }
        { double V3p=U3lo(cx,cy,r3,&amb); if(V3p>V3hi) P3=dn_add(ipow73(ip(V3hi)).lo,-ipow73(ip(V3p)).hi); }
        if(iv_fail){ fails++; continue; }
        if(P1>0) loc[0]=dn_add(loc[0],dn_mul(pref,P1)); if(P2>0) loc[1]=dn_add(loc[1],dn_mul(pref,P2)); if(P3>0) loc[2]=dn_add(loc[2],dn_mul(pref,P3)); }
      #pragma omp critical
      { for(int j=0;j<3;j++) tot[j]=dn_add(tot[j],loc[j]); } }
    printf("H=%d NSL=%d NST=%d  cells in Dom %ld  K1 in [%.12f, %.12f]\n",H,NSL,NST,ncell,K1.lo,K1.hi);
    printf("CERTIFIED main >= %.7f  (E1 %.7f, E2 %.7f, E3 %.7f)  ambiguous J %ld  iv_fail cells %ld\n",dn_add(dn_add(tot[0],tot[1]),tot[2]),tot[0],tot[1],tot[2],amb,fails);
    return 0; }
