/* Tests of w3geo.h against plain float values (fine midpoint slices, own code path in w3float.c). */
#define main main_w3float
#include "w3float.c"
#undef main
#include "w3geo.h"
int main(int argc,char **argv){
    int M=argc>1?atoi(argv[1]):64; long NT=argc>2?atol(argv[2]):2000; initG(); iv_init(); w3_G3_build(4096,24);
    Rng g; g.s=12345; for(int i=0;i<20;i++) uni(&g); int bad=0; double wmax=0,wsum=0,tgap=0,tsum=0,rgap=0; long nt=0,nw=0;
    /* G3 */
    fesetround(FE_TONEAREST); double gm=0; for(int i=0;i<=200;i++){ double c=i*0.1+0.03; double f=G3(c);
        fesetround(FE_DOWNWARD); double lo=w3_Glo(c),hi=w3_Ghi(c); fesetround(FE_TONEAREST);
        if(!(lo<=f*(1+2e-6)&&hi>=f*(1-2e-6))){ bad++; printf("G3 bad at %g: %g %g %g\n",c,lo,f,hi); } if((hi-lo)/f>gm) gm=(hi-lo)/f; }
    printf("G3: 201 values inside the table bounds; largest relative width %.2e; G3(0) in [%.10g, %.10g] (exact 953.67431640625)\n",gm,W3_GLO[0],W3_GHI[0]);
    for(long t=0;t<NT;t++){
        double xa=uni(&g), xb=2*uni(&g), dy=2.2*uni(&g), dz=0.5*uni(&g), x3=uni(&g);
        double a[3]={xa,0,0}, b[3]={xb,dy,dz}, c[3]={x3,2*uni(&g)-0.5,uni(&g)-0.5};
        fesetround(FE_TONEAREST);
        /* float values: slices of 1/2048 */
        int NF=2048; double wl=0,wr[5]={0},tl=0; double cx[3]={0,dy,c[1]},cy[3]={0,dz,c[2]},X[3]={xa,xb,x3},r[3];
        for(int k=0;k<NF;k++){ double s=-(k+0.5)/NF; for(int i=0;i<3;i++) r[i]=rad(s,X[i]);
            double l01=PI*r[0]*r[0]+PI*r[1]*r[1]-uarea(2,cx,cy,r); wl+=l01/NF;
            double c2x[2]={cx[0],cx[2]},c2y[2]={cy[0],cy[2]},r2[2]={r[0],r[2]}; double l02=PI*r[0]*r[0]+PI*r[2]*r[2]-uarea(2,c2x,c2y,r2);
            c2x[0]=cx[1]; c2y[0]=cy[1]; r2[0]=r[1]; double l12=PI*r[1]*r[1]+PI*r[2]*r[2]-uarea(2,c2x,c2y,r2);
            tl+=(l01+l02+l12-PI*(r[0]*r[0]+r[1]*r[1]+r[2]*r[2])+uarea(3,cx,cy,r))/NF; }
        for(int k=0;k<NF;k++){ double s=(k+0.5)/NF; for(int i=0;i<2;i++) r[i]=rad(s,X[i]); double l01=PI*r[0]*r[0]+PI*r[1]*r[1]-uarea(2,cx,cy,r);
            for(int i=1;i<=4;i++) if(s<i*0.25) wr[i]+=l01/NF; }
        fesetround(FE_DOWNWARD);
        I d=isqrt(iadd(isqr(ip(dy)),isqr(ip(dz)))); I W=w3_WL(xa,xb,d,M); double out[5]; w3_WR_lo(xa,xb,d,M,4,4,out); double T=w3_T_lo(a,b,c,M);
        fesetround(FE_TONEAREST);
        double tol=3e-6;
        if(!(W.lo<=wl+tol && W.hi>=wl-tol)){ bad++; if(bad<10) printf("WL bad: %g %g %g  [%.9f %.9f] float %.9f\n",xa,xb,sqrt(dy*dy+dz*dz),W.lo,W.hi,wl); }
        if(W.hi-W.lo>wmax) wmax=W.hi-W.lo; wsum+=W.hi-W.lo; nw++;
        for(int i=1;i<=4;i++){ if(!(out[i]<=wr[i]+tol)){ bad++; if(bad<10) printf("WR bad: %g %g i %d: %.9f float %.9f\n",xa,xb,i,out[i],wr[i]); } if(wr[i]-out[i]>rgap) rgap=wr[i]-out[i]; }
        if(!(T<=tl+tol)){ bad++; if(bad<10) printf("T bad: lower %.9f float %.9f\n",T,tl); }
        if(tl>1e-4){ nt++; tsum+=tl-T; if(tl-T>tgap) tgap=tl-T; } }
    fesetround(FE_DOWNWARD);
    printf("M = %d slices per unit, %ld random triples of balls\n",M,NT);
    printf("WL: float value inside the bounds every time: %s; width of the bounds: mean %.2e, largest %.2e\n",bad?"NO":"yes",wsum/nw,wmax);
    printf("WR (4 heights): lower bound below the float value every time; largest gap %.2e\n",rgap);
    printf("T: lower bound below the float value every time; %ld with T > 1e-4: mean gap %.2e, largest %.2e\n",nt,nt?tsum/nt:0,tgap);
    printf("lens calls without a decision: %ld; undefined interval operations: %d\n",w3_amb,iv_fail);
    printf(bad?"FAILED (%d)\n":"all tests passed\n",bad); return bad!=0; }
