/* w3prim.h: bounds of volumes of intersections of balls with a slab {sa <= p1 <= sb}, in double precision with
   explicit margins (round to nearest, no contraction; see the guard in w3core.h).
     v2_bounds: |B_R1(a) n B_R2(b) n slab|, lower and upper bound      (lens areas in the slices, Lemma I both ways)
     v3_lower:  |B_R0(c0) n B_R1(c1) n B_R2(c2) n slab|, lower bound   (chords, Lemma T, and Lemma I)
   Facts used (V5): for a convex body the square root of the area of the slice p1 = s is concave in s on its
   support, and the length of the chord {p1 = s, p2 = y} is concave in y on its support.
   Lemma I: let g >= 0 be concave on its support (an interval inside [ba, bb]) and 0 elsewhere, and let nodes
   s_0 < ... < s_n-1 in [ba, bb] carry bounds gl_j <= g(s_j) <= gu_j; a node with gl_j > 0 is in the support.
   Take a run j0..j1 of consecutive nodes with gl > 0.
     lower: on [s_j, s_j+1] inside the run g is above its chord, so int g^2 >= len (gl_j^2 + gl_j gl_j+1 + gl_j+1^2)/3;
     upper: for x in [s_j, s_j+1], g(x) <= gu_j + sL (x - s_j) with sL = (gu_j - gl_j-1)/(s_j - s_j-1) (the chord
            of the nodes j-1, j continued to the right lies above g), and g(x) <= gu_j+1 - sR (s_j+1 - x) with
            sR = (gl_j+2 - gu_j+1)/(s_j+2 - s_j+1) (nodes j+1, j+2 continued to the left); left of s_j0 the
            chord of j0, j0+1 continued, right of s_j1 the chord of j1-1, j1 continued; g >= 0, and g^2 <= gmax2.
   Where the nodes are placed does not matter for validity. */
#ifndef W3PRIM_H
#define W3PRIM_H
#include <math.h>
#define PI_LO 3.141592653589793
#define PI_UP 3.1415926535897936
#define W3PI 3.14159265358979323846
/* lens area of two discs with squared radii q1, q2 at distance d: increasing in the radii, decreasing in d >= 0 */
static double lens0(double d,double r1,double r2){
    if(d>=r1+r2) return 0; if(d<=fabs(r1-r2)){ double m=r1<r2?r1:r2; return W3PI*m*m; }
    double c1=(d*d+r1*r1-r2*r2)/(2*d*r1),c2=(d*d+r2*r2-r1*r1)/(2*d*r2); if(c1>1)c1=1; if(c1<-1)c1=-1; if(c2>1)c2=1; if(c2<-1)c2=-1;
    double a1=acos(c1),a2=acos(c2); return r1*r1*(a1-0.5*sin(2*a1))+r2*r2*(a2-0.5*sin(2*a2)); }
/* For d < 0.01 or a squared radius < 1e-6 the formula is not used: lower bound from d = 0.01 (monotone) or 0,
   upper bound the smaller disc. Otherwise the error of the formula is below 1e-13 (the quotients c1, c2 have
   absolute errors below 1e-13 and the area has derivative 2 r^2 sin a with respect to the angle a). */
static inline double lens_lo(double d,double q1,double q2){ q1-=1e-13; q2-=1e-13; if(q1<1e-6||q2<1e-6) return 0;
    if(d<0.01) d=0.01; double v=lens0(d*(1+1e-14)+1e-14,sqrt(q1)*(1-1e-15),sqrt(q2)*(1-1e-15)); v=v*(1-1e-11)-1e-12; return v>0?v:0; }
static inline double lens_up(double d,double q1,double q2){ q1+=1e-13; q2+=1e-13; if(q1<=0||q2<=0) return 0; double qm=q1<q2?q1:q2;
    if(d<0.01||qm<1e-6) return PI_UP*qm*(1+1e-14);
    double v=lens0(d*(1-1e-14)-1e-14,sqrt(q1)*(1+1e-15),sqrt(q2)*(1+1e-15)); v=v*(1+1e-11)+1e-12; double c=PI_UP*qm*(1+1e-14); return v<c?v:c; }
/* Lemma I for Int g^pw, pw = 1 or 2; gmax >= g^pw everywhere. PW(a, b) is the mean of u^pw for a linear u from a to b. */
static inline double w3_mean(double a,double b,int pw){ return pw==2?(a*a+a*b+b*b)/3:(a+b)/2; }
static inline double w3_tip(double a,int pw){ return pw==2?a*a/3:a/2; }          /* mean of u^pw for u from a down to 0 */
/* the upper bound from the run j0..j1 (j1 - j0 >= 2) */
static double int_concave_up(const double*s,const double*gl,const double*gu,int j0,int j1,double ba,double bb,double gmax,int pw){
    double U=0;
    { double len=s[j0]-ba,sl=(gl[j0+1]-gu[j0])/(s[j0+1]-s[j0]),u0=gu[j0],I=len*gmax;                /* left of the run: g(x) <= u0 - sl (s_j0 - x) */
      if(len>0){ if(sl>0){ double z=u0/sl,J; if(z>=len){ double u1=u0-sl*len; J=len*w3_mean(u0,u1,pw); } else J=z*w3_tip(u0,pw); if(J<I) I=J; } U+=I; } }
    { double len=bb-s[j1],sl=(gu[j1]-gl[j1-1])/(s[j1]-s[j1-1]),u0=gu[j1],I=len*gmax;                /* right of the run: g(x) <= u0 + sl (x - s_j1) */
      if(len>0){ if(sl<0){ double z=u0/(-sl),J; if(z>=len){ double u1=u0+sl*len; J=len*w3_mean(u0,u1,pw); } else J=z*w3_tip(u0,pw); if(J<I) I=J; } U+=I; } }
    for(int j=j0;j<j1;j++){ double len=s[j+1]-s[j]; int hasL=j-1>=j0,hasR=j+2<=j1; double I=len*gmax,aL=0,bL=0,aR=0,bR=0,sL=0,sR=0;
        if(hasL){ sL=(gu[j]-gl[j-1])/(s[j]-s[j-1]); aL=gu[j]; bL=gu[j]+sL*len; double J=bL>=0?len*w3_mean(aL,bL,pw):len*w3_tip(aL,pw); if(J<I) I=J; }
        if(hasR){ sR=(gl[j+2]-gu[j+1])/(s[j+2]-s[j+1]); bR=gu[j+1]; aR=gu[j+1]-sR*len; double J=aR>=0?len*w3_mean(aR,bR,pw):len*w3_tip(bR,pw); if(J<I) I=J; }
        if(hasL&&hasR&&sL>sR){ double x=(gu[j+1]-sR*len-gu[j])/(sL-sR);                              /* the two lines cross near s_j + x */
            if(x>0&&x<len){ double m1=gu[j]+sL*x,m2=gu[j+1]-sR*(len-x),mm=m1>m2?m1:m2;
                if(mm>0){ double J=x*w3_mean(aL,mm,pw)+(len-x)*w3_mean(mm,bR,pw); if(J<I) I=J; } } }
        U+=I; }
    return U*(1+1e-11)+1e-12;
}
static void int_concave(int n,const double*s,const double*gl,const double*gu,double ba,double bb,double gmax,int pw,double*lo,double*up){
    int best=-1; double bg=0; *lo=0; *up=0; if(bb<=ba) return;
    *up=(bb-ba)*gmax*(1+1e-12)+1e-13;
    for(int j=0;j<n;j++) if(gl[j]>bg){ bg=gl[j]; best=j; }
    if(best<0) return;
    int j0=best,j1=best; while(j0>0&&gl[j0-1]>0) j0--; while(j1<n-1&&gl[j1+1]>0) j1++;
    double L=0; for(int j=j0;j<j1;j++) L+=(s[j+1]-s[j])*w3_mean(gl[j],gl[j+1],pw);
    L=L*(1-1e-11)-1e-12; *lo=L>0?L:0;
    if(j1-j0<2) return;
    double U=int_concave_up(s,gl,gu,j0,j1,ba,bb,gmax,pw); if(U<*up) *up=U;
    /* any shorter run of nodes of the support is as good: try without the end nodes (their bounds can be wide) */
    for(int t=1;t<=2;t++) for(int v=0;v<3;v++){ int a=j0+((v!=1)?t:0),b=j1-((v!=0)?t:0); if(b-a<2) continue; U=int_concave_up(s,gl,gu,a,b,ba,bb,gmax,pw); if(U<*up) *up=U; }
}
static void int_concave_sq(int n,const double*s,const double*gl,const double*gu,double ba,double bb,double gmax2,double*lo,double*up){ int_concave(n,s,gl,gu,ba,bb,gmax2,2,lo,up); }
#define V2MAX 400
/* |B(a) n B(b) n {sa <= p1 <= sb}| for a = (x1, 0, 0) with squared radius q1 and b = (x2, d, 0) with squared radius q2; M panels */
static void v2_bounds(double x1,double q1,double x2,double q2,double d,double sa,double sb,int M,double*lo,double*up){
    *lo=0; *up=0; if(q1<=0||q2<=0) return;
    double R1=sqrt(q1)*(1+1e-15),R2=sqrt(q2)*(1+1e-15),ba=sa,bb=sb,t;
    t=x1-R1; if(t>ba) ba=t; t=x2-R2; if(t>ba) ba=t; t=x1+R1; if(t<bb) bb=t; t=x2+R2; if(t<bb) bb=t;        /* [ba, bb] contains every slice */
    if(bb<=ba||d>=R1+R2) return;
    double gmax2=PI_UP*(q1<q2?q1:q2)*(1+1e-14);
    if(q1==q2){ double m=q1-0.25*d*d-0.25*(x1-x2)*(x1-x2); m=m*(1+1e-14)+1e-14; if(m<0) m=0; if(PI_UP*m<gmax2) gmax2=PI_UP*m; }
    /* for equal radii the lens of the two balls lies in the ball about the midpoint with squared radius q - (|a - b|/2)^2 */
    *up=(bb-ba)*gmax2*(1+1e-12)+1e-13; if(bb-ba<1e-6) return;
    if(M>V2MAX) M=V2MAX;
    double e0=ba,e1=bb; { int f=-1,l=-1; const int K=32; for(int k=0;k<=K;k++){ double s=ba+(bb-ba)*k/K,r1=q1-(s-x1)*(s-x1),r2=q2-(s-x2)*(s-x2); if(r1>0&&r2>0&&sqrt(r1)+sqrt(r2)>d){ if(f<0)f=k; l=k; } }
        if(f<0) return; if(f>0) e0=ba+(bb-ba)*(f-1)/K; if(l<K) e1=ba+(bb-ba)*(l+1)/K; }
    double s[V2MAX+1],gl[V2MAX+1],gu[V2MAX+1]; int n=0;
    for(int k=0;k<=M;k++){ double c=cos(W3PI*k/M),x=0.5*(e0+e1)-0.5*(e1-e0)*c; if(x<ba)x=ba; if(x>bb)x=bb; if(n>0&&x-s[n-1]<1e-7) continue;
        double r1=q1-(x-x1)*(x-x1),r2=q2-(x-x2)*(x-x2),al=lens_lo(d,r1,r2),au=lens_up(d,r1,r2);
        s[n]=x; gl[n]=al>0?sqrt(al)*(1-1e-15):0; gu[n]=sqrt(au)*(1+1e-15); n++; }
    int_concave_sq(n,s,gl,gu,ba,bb,gmax2,lo,up);
}
/* lower bound of the area of the slice p1 = s of the intersection of three balls: trapezoids of chords in y */
static double slice3_lo(const double c[3][3],const double*q,double s,int NY){
    double r[3],ya=-1e300,yb=1e300; for(int i=0;i<3;i++){ r[i]=q[i]-(s-c[i][0])*(s-c[i][0])-2e-13; if(r[i]<=0) return 0; double w=sqrt(r[i]); if(c[i][1]-w>ya) ya=c[i][1]-w; if(c[i][1]+w<yb) yb=c[i][1]+w; }
    if(yb-ya<1e-7) return 0;
    #define CHORD(y,out) { double hi=1e300,lo_=-1e300; int ok=1; for(int i=0;i<3;i++){ double t=r[i]-((y)-c[i][1])*((y)-c[i][1]); if(t<=0){ ok=0; break; } double w=sqrt(t)*(1-1e-15); if(c[i][2]+w<hi) hi=c[i][2]+w; if(c[i][2]-w>lo_) lo_=c[i][2]-w; } out=ok&&hi>lo_?(hi-lo_)*(1-1e-14)-1e-14:0; if(out<0) out=0; }
    double e0=ya,e1=yb; { int f=-1,l=-1; const int K=16; for(int k=1;k<K;k++){ double y=ya+(yb-ya)*k/K,ch; CHORD(y,ch); if(ch>0){ if(f<0)f=k; l=k; } } if(f<0) return 0; e0=ya+(yb-ya)*(f-1)/K; e1=ya+(yb-ya)*(l+1)/K; }
    double A=0,yp=0,cp=0; for(int k=0;k<=NY;k++){ double y=0.5*(e0+e1)-0.5*(e1-e0)*cos(W3PI*k/NY),ch; CHORD(y,ch); if(k>0&&ch>0&&cp>0&&y>yp) A+=(y-yp)*(ch+cp)*0.5; yp=y; cp=ch; }
    #undef CHORD
    A=A*(1-1e-12)-1e-13; return A>0?A:0;
}
/* lower bound of |B(c0) n B(c1) n B(c2) n {sa <= p1 <= sb}| with squared radii q[0..2] */
static double v3_lower(const double c[3][3],const double*q,double sa,double sb,int NS,int NY){
    double ba=sa,bb=sb; for(int i=0;i<3;i++){ if(q[i]<=0) return 0; double R=sqrt(q[i]); if(c[i][0]-R>ba) ba=c[i][0]-R; if(c[i][0]+R<bb) bb=c[i][0]+R; }
    if(bb-ba<1e-7) return 0;
    for(int i=0;i<3;i++) for(int j=i+1;j<3;j++){ double d=0; for(int k=0;k<3;k++) d+=(c[i][k]-c[j][k])*(c[i][k]-c[j][k]); double R=sqrt(q[i])+sqrt(q[j]); if(d>=R*R) return 0; }
    double e0=ba,e1=bb; { int f=-1,l=-1; const int K=16; for(int k=1;k<K;k++){ double s=ba+(bb-ba)*k/K; if(slice3_lo(c,q,s,8)>0){ if(f<0)f=k; l=k; } } if(f<0) return 0; e0=ba+(bb-ba)*(f-1)/K; e1=ba+(bb-ba)*(l+1)/K; }
    double V=0,sp=0,gp=0; for(int k=0;k<=NS;k++){ double s=0.5*(e0+e1)-0.5*(e1-e0)*cos(W3PI*k/NS); if(s<ba)s=ba; if(s>bb)s=bb; double a=slice3_lo(c,q,s,NY),g=a>0?sqrt(a)*(1-1e-15):0;
        if(k>0&&g>0&&gp>0&&s>sp) V+=(s-sp)*(g*g+g*gp+gp*gp)/3; sp=s; gp=g; }
    V=V*(1-1e-11)-1e-12; return V>0?V:0;
}
#define V3MAX 128
/* lower and upper bound of the area of the slice p1 = s of the intersection of three balls: the chord length in z is
   concave in y on its support (V5), so Lemma I with pw = 1 applies */
static void slice3_bounds(const double c[3][3],const double*q,double s,int NY,double*al,double*au){
    double rl[3],ru[3],Ya=-1e300,Yb=1e300,chmax=1e300; *al=0; *au=0;
    for(int i=0;i<3;i++){ double t=q[i]-(s-c[i][0])*(s-c[i][0]); ru[i]=t+2e-13; rl[i]=t-2e-13; if(ru[i]<=0) return;
        double w=sqrt(ru[i])*(1+1e-15); if(c[i][1]-w>Ya) Ya=c[i][1]-w; if(c[i][1]+w<Yb) Yb=c[i][1]+w; if(2*w<chmax) chmax=2*w; }
    if(Yb<=Ya) return;
    *au=(Yb-Ya)*chmax*(1+1e-14)+1e-14;
    for(int i=0;i<3;i++) for(int j=i+1;j<3;j++){ double d=hypot(c[i][1]-c[j][1],c[i][2]-c[j][2]),v=lens_up(d,ru[i],ru[j]); if(v<*au) *au=v; }   /* the slice lies in every lens of two of the discs */
    if(Yb-Ya<1e-6) return;
    #define CHL(y,out) { double hi=1e300,lo_=-1e300; int ok=1; for(int i=0;i<3;i++){ double t=rl[i]-((y)-c[i][1])*((y)-c[i][1]); if(t<=0){ ok=0; break; } double w=sqrt(t)*(1-1e-15); if(c[i][2]+w<hi) hi=c[i][2]+w; if(c[i][2]-w>lo_) lo_=c[i][2]-w; } out=ok&&hi>lo_?(hi-lo_)*(1-1e-14)-1e-14:0; if(out<0) out=0; }
    #define CHU(y,out) { double hi=1e300,lo_=-1e300; int ok=1; for(int i=0;i<3;i++){ double t=ru[i]-((y)-c[i][1])*((y)-c[i][1]); if(t<0){ ok=0; break; } double w=sqrt(t)*(1+1e-15); if(c[i][2]+w<hi) hi=c[i][2]+w; if(c[i][2]-w>lo_) lo_=c[i][2]-w; } out=ok&&hi>lo_?(hi-lo_)*(1+1e-14)+1e-14:0; }
    double e0=Ya,e1=Yb; { int f=-1,l=-1,K=16; for(;K<=1024;K*=4){ for(int k=1;k<K;k++){ double y=Ya+(Yb-Ya)*k/K,ch; CHL(y,ch); if(ch>0){ if(f<0)f=k; l=k; } } if(f>=0&&l-f>=2) break; if(K<1024){ f=-1; l=-1; } }
        if(f<0) return; if(K>1024) K=1024; e0=Ya+(Yb-Ya)*(f-1)/K; e1=Ya+(Yb-Ya)*(l+1)/K; }
    if(NY>V3MAX) NY=V3MAX; double y[V3MAX+1],gl[V3MAX+1],gu[V3MAX+1]; int n=0;
    for(int k=0;k<=NY;k++){ double x=0.5*(e0+e1)-0.5*(e1-e0)*cos(W3PI*k/NY); if(x<Ya)x=Ya; if(x>Yb)x=Yb; if(n>0&&x-y[n-1]<1e-7) continue; y[n]=x; CHL(x,gl[n]); CHU(x,gu[n]); n++; }
    #undef CHL
    #undef CHU
    double lo,up; int_concave(n,y,gl,gu,Ya,Yb,chmax,1,&lo,&up); *al=lo; if(up<*au) *au=up;
}
/* lower and upper bound of |B(c0) n B(c1) n B(c2) n {sa <= p1 <= sb}| with squared radii q[0..2] */
static void v3_bounds(const double c[3][3],const double*q,double sa,double sb,int NS,int NY,double*lo,double*up){
    double ba=sa,bb=sb,qm=1e300; *lo=0; *up=0;
    for(int i=0;i<3;i++){ if(q[i]<=0) return; double R=sqrt(q[i])*(1+1e-15); if(c[i][0]-R>ba) ba=c[i][0]-R; if(c[i][0]+R<bb) bb=c[i][0]+R; if(q[i]<qm) qm=q[i]; }
    if(bb<=ba) return;
    for(int i=0;i<3;i++) for(int j=i+1;j<3;j++){ double d=0; for(int k=0;k<3;k++) d+=(c[i][k]-c[j][k])*(c[i][k]-c[j][k]); double R=(sqrt(q[i])+sqrt(q[j]))*(1+1e-14); if(d>=R*R) return; }
    double gmax2=PI_UP*qm*(1+1e-14); *up=(bb-ba)*gmax2*(1+1e-12)+1e-13;
    for(int i=0;i<3;i++) for(int j=i+1;j<3;j++){ double d=hypot(c[i][1]-c[j][1],c[i][2]-c[j][2]),l2,u2; v2_bounds(c[i][0],q[i],c[j][0],q[j],d*(1-1e-15),sa,sb,32,&l2,&u2); if(u2<*up) *up=u2; }   /* at most each pair */
    if(bb-ba<1e-6) return;
    double e0=ba,e1=bb; { int f=-1,l=-1,K=16; for(;K<=256;K*=4){ for(int k=1;k<K;k++){ double s=ba+(bb-ba)*k/K,al,au; slice3_bounds(c,q,s,8,&al,&au); if(al>0){ if(f<0)f=k; l=k; } } if(f>=0&&l-f>=2) break; if(K<256){ f=-1; l=-1; } }
        if(f<0) return; if(K>256) K=256; e0=ba+(bb-ba)*(f-1)/K; e1=ba+(bb-ba)*(l+1)/K; }
    if(NS>V3MAX) NS=V3MAX; double s[V3MAX+1],gl[V3MAX+1],gu[V3MAX+1]; int n=0;
    for(int k=0;k<=NS;k++){ double x=0.5*(e0+e1)-0.5*(e1-e0)*cos(W3PI*k/NS); if(x<ba)x=ba; if(x>bb)x=bb; if(n>0&&x-s[n-1]<1e-7) continue; double al,au; slice3_bounds(c,q,x,NY,&al,&au);
        s[n]=x; gl[n]=al>0?sqrt(al)*(1-1e-15):0; gu[n]=sqrt(au)*(1+1e-15); n++; }
    int_concave(n,s,gl,gu,ba,bb,gmax2,2,lo,up);
}
#endif
