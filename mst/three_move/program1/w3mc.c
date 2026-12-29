/* w3mc.c: float pilot for the third move of the search (rule W3). No proof, no bound.
   Scaled picture: threshold 1, v = 0, unit balls B(0), B(q), B(q2), B(q3); U_j = union of the first j balls,
   U_j^- and U_j^+ its parts with p1 < 0 and p1 >= 0.
     move 1: q in U_1^+;                               void A1 = |U_1^-| + |seen_1|,  probe L1 = |U_2^-| - |U_1^-|
     move 2: q2 in U_2^+ minus closed seen_1;          void A2 = |U_2^-| + |seen_2|,  probe L2 = |U_3^-| - |U_2^-|
     move 3: q3 in U_3^+ minus closed seen_2;          void A3 = |U_3^-| + |seen_3|,  probe L3 = |U_4^-| - |U_3^-|
     seen_1 = U_1^+ n {p1 < x_q},  seen_2 = seen_1 u (U_2^+ n {p1 < x2}),  seen_3 = seen_2 u (U_3^+ n {p1 < x3}).
   Gain of move k = integral over the points of G_k(A_k) - G_k(A_k + L_k),  G_k(c) = Gamma(k + 1/3) / (3 c^(k + 1/3))
   (the r-integral over [0, infinity); the part above 5/2 is below 1e-12).
   Volumes: slices p1 = const, exact area of the union of the discs (boundary arcs), midpoint rule in p1.
   modes:
     w3mc test                 accuracy of the volumes
     w3mc mc N seed            Monte Carlo of the three gains, by range of r, and two bounds of L3
     w3mc cell N seed          emulation of a second-order cell rule at several cell sides (see STAGE_B.md)
   build: gcc -O2 -fopenmp -o w3mc w3mc.c -lm */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <stdint.h>
#include <omp.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
static int NS=64;                       /* slices per unit length */
static double union_area(int n,const double*cy,const double*cz,const double*r){
    double area=0;
    for(int i=0;i<n;i++){ if(r[i]<=0) continue;
        double ang[8]; int na=0,covered=0;
        for(int j=0;j<n&&!covered;j++){ if(j==i||r[j]<=0) continue;
            double dy=cy[j]-cy[i],dz=cz[j]-cz[i],d=sqrt(dy*dy+dz*dz);
            if(d>=r[i]+r[j]) continue;
            if(d+r[i]<=r[j]){ if(!(d==0&&r[i]==r[j]&&i<j)) covered=1; continue; }
            if(d+r[j]<=r[i]) continue;
            double a=atan2(dz,dy),co=(r[i]*r[i]+d*d-r[j]*r[j])/(2*r[i]*d); if(co>1)co=1; if(co<-1)co=-1; double b=acos(co);
            ang[na++]=a-b; ang[na++]=a+b; }
        if(covered) continue;
        if(na==0){ area+=M_PI*r[i]*r[i]; continue; }
        for(int k=0;k<na;k++){ while(ang[k]<0)ang[k]+=2*M_PI; while(ang[k]>=2*M_PI)ang[k]-=2*M_PI; }
        for(int k=1;k<na;k++){ double t=ang[k]; int m=k-1; while(m>=0&&ang[m]>t){ ang[m+1]=ang[m]; m--; } ang[m+1]=t; }
        for(int k=0;k<na;k++){ double t0=ang[k],t1=(k+1<na)?ang[k+1]:ang[0]+2*M_PI; if(t1-t0<1e-13) continue;
            double tm=0.5*(t0+t1),py=cy[i]+r[i]*cos(tm),pz=cz[i]+r[i]*sin(tm); int in=0;
            for(int j=0;j<n;j++){ if(j==i||r[j]<=0) continue; double ey=py-cy[j],ez=pz-cz[j]; if(ey*ey+ez*ez<r[j]*r[j]){ in=1; break; } }
            if(!in) area+=0.5*(r[i]*r[i]*(t1-t0)+r[i]*(cy[i]*(sin(t1)-sin(t0))-cz[i]*(cos(t1)-cos(t0)))); } }
    return area;
}
typedef struct { double UL[5],seen1,seen2,seen3; } Vol;
static inline double frac(double thr,double x0,double dx){ double f=(thr-x0)/dx; return f<0?0:(f>1?1:f); }
/* c[0] = 0, c[1] = q, c[2] = q2, c[3] = q3; k = number of balls in use (2, 3 or 4) */
static void volumes(const double c[4][3],int k,Vol*V){
    double dx=1.0/NS,cy[4],cz[4],r[4]; memset(V,0,sizeof *V);
    for(int i=0;i<k;i++){ cy[i]=c[i][1]; cz[i]=c[i][2]; }
    double xmin=0; for(int i=0;i<k;i++) if(c[i][0]-1<xmin) xmin=c[i][0]-1;
    for(int s=0;-s*dx>xmin;s++){ double x=-(s+0.5)*dx,a[5]; a[0]=0;
        for(int i=0;i<k;i++){ double t=1-(x-c[i][0])*(x-c[i][0]); r[i]=t>0?sqrt(t):0; }
        for(int j=1;j<=k;j++){ if(r[j-1]<=0) a[j]=a[j-1]; else if(j==1) a[j]=M_PI*r[0]*r[0]; else a[j]=union_area(j,cy,cz,r); V->UL[j]+=a[j]*dx; } }
    int kk=k<3?k:3; double xmax=0; for(int i=0;i<kk;i++) if(c[i][0]+1>xmax) xmax=c[i][0]+1;
    double xq=c[1][0],x2=k>=3?c[2][0]:-1e9,x3=k>=4?c[3][0]:-1e9;
    double m12=xq>x2?xq:x2,m123=m12>x3?m12:x3,m23=x2>x3?x2:x3,top=m123;
    for(int s=0;s*dx<xmax&&s*dx<top;s++){ double x0=s*dx,x=x0+0.5*dx,a[4]; a[0]=0;
        for(int i=0;i<kk;i++){ double t=1-(x-c[i][0])*(x-c[i][0]); r[i]=t>0?sqrt(t):0; }
        for(int j=1;j<=kk;j++){ if(r[j-1]<=0) a[j]=a[j-1]; else if(j==1) a[j]=M_PI*r[0]*r[0]; else a[j]=union_area(j,cy,cz,r); }
        for(int j=kk+1;j<=3;j++) a[j]=a[kk];
        V->seen1+=a[1]*frac(xq,x0,dx)*dx;
        V->seen2+=(a[1]*frac(m12,x0,dx)+(a[2]-a[1])*frac(x2,x0,dx))*dx;
        V->seen3+=(a[1]*frac(m123,x0,dx)+(a[2]-a[1])*frac(m23,x0,dx)+(a[3]-a[2])*frac(x3,x0,dx))*dx; }
}
/* |B(a) n B(b) n {p1 < 0}| by slices (lens of two discs) */
static double lens(double d,double r1,double r2){ if(r1<=0||r2<=0||d>=r1+r2) return 0; if(d<=fabs(r1-r2)){ double m=r1<r2?r1:r2; return M_PI*m*m; }
    double a1=acos((d*d+r1*r1-r2*r2)/(2*d*r1)),a2=acos((d*d+r2*r2-r1*r1)/(2*d*r2)); return r1*r1*(a1-0.5*sin(2*a1))+r2*r2*(a2-0.5*sin(2*a2)); }
static double jleft(const double*a,const double*b){ double dx=1.0/NS,d=hypot(a[1]-b[1],a[2]-b[2]),s=0,xmin=(a[0]>b[0]?a[0]:b[0])-1;
    for(int k=0;-k*dx>xmin;k++){ double x=-(k+0.5)*dx,t1=1-(x-a[0])*(x-a[0]),t2=1-(x-b[0])*(x-b[0]); if(t1>0&&t2>0) s+=lens(d,sqrt(t1),sqrt(t2))*dx; } return s; }
/* |B(a) n B(b) n B(c) n {p1 < 0}| by slices: area(Da n Db n Dc) = lens(a,b) + lens(a,c) - area(Da) - area(Db u Dc) + area(Da u Db u Dc) */
static double tleft(const double*a,const double*b,const double*c){ double dx=1.0/NS,s=0,xmin=fmax(a[0],fmax(b[0],c[0]))-1,cy[3]={a[1],b[1],c[1]},cz[3]={a[2],b[2],c[2]},r[3];
    double dab=hypot(a[1]-b[1],a[2]-b[2]),dac=hypot(a[1]-c[1],a[2]-c[2]);
    for(int k=0;-k*dx>xmin;k++){ double x=-(k+0.5)*dx,t0=1-(x-a[0])*(x-a[0]),t1=1-(x-b[0])*(x-b[0]),t2=1-(x-c[0])*(x-c[0]); if(t0<=0||t1<=0||t2<=0) continue;
        r[0]=sqrt(t0); r[1]=sqrt(t1); r[2]=sqrt(t2); double v=lens(dab,r[0],r[1])+lens(dac,r[0],r[2])-M_PI*r[0]*r[0]-union_area(2,cy+1,cz+1,r+1)+union_area(3,cy,cz,r); if(v>0) s+=v*dx; }
    return s; }
/* the same on a slab xa <= p1 <= xb */
static double jslab(const double*a,const double*b,double xa,double xb){ double dx=1.0/NS,d=hypot(a[1]-b[1],a[2]-b[2]),s=0; int n=(int)ceil((xb-xa)/dx); if(n<1) return 0; double h=(xb-xa)/n;
    for(int k=0;k<n;k++){ double x=xa+(k+0.5)*h,t1=1-(x-a[0])*(x-a[0]),t2=1-(x-b[0])*(x-b[0]); if(t1>0&&t2>0) s+=lens(d,sqrt(t1),sqrt(t2))*h; } return s; }
static double tslab(const double*a,const double*b,const double*c,double xa,double xb){ double dx=1.0/NS,s=0,cy[3]={a[1],b[1],c[1]},cz[3]={a[2],b[2],c[2]},r[3];
    double dab=hypot(a[1]-b[1],a[2]-b[2]),dac=hypot(a[1]-c[1],a[2]-c[2]); int n=(int)ceil((xb-xa)/dx); if(n<1) return 0; double h=(xb-xa)/n;
    for(int k=0;k<n;k++){ double x=xa+(k+0.5)*h,t0=1-(x-a[0])*(x-a[0]),t1=1-(x-b[0])*(x-b[0]),t2=1-(x-c[0])*(x-c[0]); if(t0<=0||t1<=0||t2<=0) continue;
        r[0]=sqrt(t0); r[1]=sqrt(t1); r[2]=sqrt(t2); double v=lens(dab,r[0],r[1])+lens(dac,r[0],r[2])-M_PI*r[0]*r[0]-union_area(2,cy+1,cz+1,r+1)+union_area(3,cy,cz,r); if(v>0) s+=v*h; }
    return s; }
static double GC[4];
static inline double G(int k,double c){ return GC[k]*pow(c,-(k+1.0/3)); }
#define NB 6
static const double BE[NB+1]={0,0.5,0.7,0.9,1.1,1.3,2.5};
static void gbins(int k,double A,double Lp,double*out){ for(int b=0;b<NB;b++){ int n=32; double h=(BE[b+1]-BE[b])/n,s=0;
        for(int i=0;i<=n;i++){ double r=BE[b]+i*h,t=r*r*r,f=pow(t,k)*(exp(-A*t)-exp(-(A+Lp)*t)); s+=f*((i==0||i==n)?1:((i&1)?4:2)); } out[b]=s*h/3; } }
typedef struct { uint64_t s; } Rng;
static inline uint64_t rnd64(Rng*g){ uint64_t z=(g->s+=0x9E3779B97F4A7C15ULL); z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL; z=(z^(z>>27))*0x94D049BB133111EBULL; return z^(z>>31); }
static inline double unif(Rng*g){ return (rnd64(g)>>11)*(1.0/9007199254740992.0); }
static void inball(Rng*g,double*p){ for(;;){ for(int k=0;k<3;k++) p[k]=2*unif(g)-1; if(p[0]*p[0]+p[1]*p[1]+p[2]*p[2]<=1) return; } }
static inline double d2(const double*a,const double*b){ return (a[0]-b[0])*(a[0]-b[0])+(a[1]-b[1])*(a[1]-b[1])+(a[2]-b[2])*(a[2]-b[2]); }
/* the domains */
static inline int dom1(const double*q){ return q[0]>=0&&q[0]*q[0]+q[1]*q[1]+q[2]*q[2]<=1; }
static inline int dom2(const double*q,const double*q2){ static const double O[3]={0,0,0}; if(q2[0]<0) return 0; int i0=d2(q2,O)<=1,i1=d2(q2,q)<=1; if(!i0&&!i1) return 0; if(i0&&q2[0]<=q[0]) return 0; return 1; }
static inline int dom3(const double*q,const double*q2,const double*q3){ static const double O[3]={0,0,0}; if(q3[0]<0) return 0; int i0=d2(q3,O)<=1,i1=d2(q3,q)<=1,i2=d2(q3,q2)<=1;
    if(!i0&&!i1&&!i2) return 0; double m=q[0]>q2[0]?q[0]:q2[0]; if(i0&&q3[0]<=m) return 0; if(i1&&q3[0]<=q2[0]) return 0; return 1; }
/* a sample: q uniform in the half ball; q2 from a mixture of the two balls, q3 from a mixture of the three.
   Returns the stage reached (1: q only, 2: q and q2, 3: all) and the weights w2, w3 of the stages. */
static int sample(Rng*g,double c[4][3],double*w2,double*w3){
    static const double O[3]={0,0,0}; const double vb=4*M_PI/3;
    c[0][0]=c[0][1]=c[0][2]=0; inball(g,c[1]); c[1][0]=fabs(c[1][0]);
    double u[3]; inball(g,u); int pick=unif(g)<0.5?0:1; for(int k=0;k<3;k++) c[2][k]=c[pick][k]+u[k];
    if(!dom2(c[1],c[2])) return 1;
    int n2=(d2(c[2],O)<=1)+(d2(c[2],c[1])<=1); *w2=(2*M_PI/3)*2*vb/n2;
    inball(g,u); double t=unif(g); pick=t<1.0/3?0:(t<2.0/3?1:2); for(int k=0;k<3;k++) c[3][k]=c[pick][k]+u[k];
    if(!dom3(c[1],c[2],c[3])) return 2;
    int n3=(d2(c[3],O)<=1)+(d2(c[3],c[1])<=1)+(d2(c[3],c[2])<=1); *w3=*w2*3*vb/n3; return 3;
}
static void AL(const double c[4][3],int move,double*A,double*Lp){ Vol V; volumes(c,move+1,&V);
    if(move==1){ *A=V.UL[1]+V.seen1; *Lp=V.UL[2]-V.UL[1]; } else if(move==2){ *A=V.UL[2]+V.seen2; *Lp=V.UL[3]-V.UL[2]; } else { *A=V.UL[3]+V.seen3; *Lp=V.UL[4]-V.UL[3]; }
    if(*Lp<0) *Lp=0; }
/* reduced coordinates z = (x_q, rho_q, x2, y2, z2, x3, y3, z3) -> configuration */
static void fromz(const double*z,double c[4][3]){ c[0][0]=c[0][1]=c[0][2]=0; c[1][0]=z[0]; c[1][1]=z[1]; c[1][2]=0; for(int k=0;k<3;k++){ c[2][k]=z[2+k]; c[3][k]=z[5+k]; } }
static int inside_z(const double*z,int move){ double c[4][3]; fromz(z,c); if(z[1]<0) return 0; if(!dom1(c[1])) return 0; if(z[4]<0) return 0; if(!dom2(c[1],c[2])) return 0; if(move==3&&!dom3(c[1],c[2],c[3])) return 0; return 1; }
/* emulated second-order rule on the cell of side h that holds z: value of f with A raised and L lowered by the
   sum over the coordinates of |second difference| / 4 (the size of the secant corrections with nodes at distance h);
   *in = 1 if all corners of the cell lie in the domain */
static double cellrule(const double*z,int move,double h,int*in){
    int nd=move==3?8:5; double zc[8],c[4][3],A0,L0,A,Lp,pa=0,pl=0;
    for(int i=0;i<nd;i++) zc[i]=(floor(z[i]/h)+0.5)*h; for(int i=nd;i<8;i++) zc[i]=0;
    *in=1; for(int m=0;m<(1<<nd)&&*in;m++){ double zz[8]={0}; for(int i=0;i<nd;i++) zz[i]=zc[i]+((m>>i&1)?0.5:-0.5)*h*(1-1e-9); if(!inside_z(zz,move)) *in=0; }
    fromz(zc,c); AL(c,move,&A0,&L0);
    for(int i=0;i<nd;i++){ if(move==3&&i>=6){ /* A does not depend on y3, z3 */ } double zz[8]; memcpy(zz,zc,sizeof zz); double Ap,Lpp,Am,Lm;
        zz[i]=zc[i]+h; fromz(zz,c); AL(c,move,&Ap,&Lpp); zz[i]=zc[i]-h; fromz(zz,c); AL(c,move,&Am,&Lm);
        pa+=fabs(Ap-2*A0+Am)/4; pl+=fabs(Lpp-2*L0+Lm)/4; }
    A=A0+pa; Lp=L0-pl; if(Lp<=0) return 0; return G(move,A)-G(move,A+Lp);
}
int main(int argc,char**argv){
    for(int k=1;k<=3;k++) GC[k]=tgamma(k+1.0/3)/3;
    if(argc<2){ fprintf(stderr,"usage: w3mc test | mc N seed | cell N seed\n"); return 1; }
    if(getenv("NS")) NS=atoi(getenv("NS"));
    if(!strcmp(argv[1],"test")){
        Rng g={12345}; double c[4][3],w2,w3; int n=0; double e1=0,e2=0,e3=0,e4=0;
        while(n<200){ if(sample(&g,c,&w2,&w3)<3) continue; n++; Vol a,b; NS=64; volumes(c,4,&a); NS=1024; volumes(c,4,&b);
            double xq=c[1][0],V1=M_PI*(xq-xq*xq*xq/3); e1=fmax(e1,fabs(b.UL[1]-2*M_PI/3)); e2=fmax(e2,fabs(b.seen1-V1));
            for(int j=2;j<=4;j++) e3=fmax(e3,fabs(a.UL[j]-b.UL[j])); e3=fmax(e3,fabs(a.seen2-b.seen2)); e3=fmax(e3,fabs(a.seen3-b.seen3));
            /* volumes by random points, against the slices */
            if(n<=20){ long hit[6]={0},M=400000; double m12=fmax(c[1][0],c[2][0]),m123=fmax(m12,c[3][0]),m23=fmax(c[2][0],c[3][0]);
                for(long t=0;t<M;t++){ double p[3]={-1+5*unif(&g),-4+8*unif(&g),-4+8*unif(&g)}; int in[4]; for(int i=0;i<4;i++) in[i]=d2(p,c[i])<=1;
                    if(p[0]<0){ if(in[0]||in[1]) hit[0]++; if(in[0]||in[1]||in[2]) hit[1]++; if(in[0]||in[1]||in[2]||in[3]) hit[2]++; }
                    else { if((in[0]&&p[0]<m12)||(in[1]&&p[0]<c[2][0])) hit[3]++; if((in[0]&&p[0]<m123)||(in[1]&&p[0]<m23)||(in[2]&&p[0]<c[3][0])) hit[4]++; } }
                double bx=5*8*8.0/M,v[5]={b.UL[2],b.UL[3],b.UL[4],b.seen2,b.seen3}; for(int j=0;j<5;j++){ double mc=hit[j]*bx,se=sqrt(hit[j]+1.0)*bx; e4=fmax(e4,fabs(mc-v[j])/se); } } }
        printf("200 configurations: |U_1^-| - 2pi/3: %.2e; seen_1 - V(x_q): %.2e; 64 slices against 1024 slices, largest difference of a volume: %.2e\n",e1,e2,e3);
        printf("20 configurations, five volumes each against 400000 random points: largest deviation %.2f standard errors\n",e4);
        return 0; }
    long N=argc>2?atol(argv[2]):100000; uint64_t seed=argc>3?strtoull(argv[3],0,10):1;
    if(!strcmp(argv[1],"mc")){
        double s[4]={0},q[4]={0},sb[4][NB]; memset(sb,0,sizeof sb); double sub=0,sch=0,sub2=0,sch2=0,cov=0,stb=0,stb2=0,vr2=0,vr3=0,var[6]={0}; long n3=0,n2=0; FILE*df=getenv("DUMP")?fopen(getenv("DUMP"),"w"):0;
        #pragma omp parallel
        { Rng g={seed*1000003ULL+omp_get_thread_num()*7919ULL+17}; double ls[4]={0},lq[4]={0},lb[4][NB]; memset(lb,0,sizeof lb); double lub=0,lch=0,lub2=0,lch2=0,ltb=0,ltb2=0,lv2=0,lv3=0,lvar[6]={0}; long l3=0,l2=0;
          #pragma omp for schedule(dynamic,64)
          for(long t=0;t<N;t++){ double c[4][3],w2=0,w3=0,A,Lp,gb[NB]; int st=sample(&g,c,&w2,&w3);
              { AL(c,1,&A,&Lp); double f=(2*M_PI/3)*(G(1,A)-G(1,A+Lp)); ls[1]+=f; lq[1]+=f*f; gbins(1,A,Lp,gb); for(int b=0;b<NB;b++) lb[1][b]+=(2*M_PI/3)*gb[b]; }
              double rho=hypot(c[1][1],c[1][2]);
              if(st>=2){ l2++; lv2+=w2/(4*M_PI*rho); AL(c,2,&A,&Lp); double f=w2*(G(2,A)-G(2,A+Lp)); ls[2]+=f; lq[2]+=f*f; gbins(2,A,Lp,gb); for(int b=0;b<NB;b++) lb[2][b]+=w2*gb[b]; }
              if(st>=3){ l3++; lv3+=w3/(4*M_PI*rho); AL(c,3,&A,&Lp); double f=w3*(G(3,A)-G(3,A+Lp));
                  if(df){
                      #pragma omp critical
                      fprintf(df,"%.6e %.6e %.6e %.4f %.4f\n",w3/(4*M_PI*rho),4*M_PI*rho*(G(3,A)-G(3,A+Lp)),A,Lp,c[3][0]); } ls[3]+=f; lq[3]+=f*f; gbins(3,A,Lp,gb); for(int b=0;b<NB;b++) lb[3][b]+=w3*gb[b];
                  double x3=c[3][0],cap=x3<1?M_PI*(1-x3)*(1-x3)*(2+x3)/3:0;
                  if(cap>0){ double lu=cap-jleft(c[3],c[0])-jleft(c[3],c[1])-jleft(c[3],c[2]); if(lu>0){ double fu=w3*(G(3,A)-G(3,A+lu)); lub+=fu; lub2+=fu*fu; }
                      double ta=tleft(c[3],c[0],c[1]),tb=tleft(c[3],c[0],c[2]),tc=tleft(c[3],c[1],c[2]),tm=fmin(ta,fmin(tb,tc)),lt=lu+ta+tb+tc-tm;
                      if(lt>Lp+1e-3){
                          #pragma omp critical
                          fprintf(stderr,"bound above L3: %.6f > %.6f\n",lt,Lp); }
                      if(lt>0){ double ft=w3*(G(3,A)-G(3,A+fmin(lt,Lp))); ltb+=ft; ltb2+=ft*ft; }
                      if(c[2][0]<=1){ double x2=c[2][0],lh=lu+ta+tb;                       /* hub 0: only the triple intersections with B(0) */
                          double j02=jleft(c[2],c[0]),jq2=jleft(c[2],c[1]),t3=tleft(c[2],c[0],c[1]),dl=fmin(j02,jq2)-t3;
                          double k02=jslab(c[2],c[0],0,x3),kq2=jslab(c[2],c[1],0,x3),t3r=tslab(c[2],c[0],c[1],0,x3),dr=fmin(k02,kq2)-t3r; (void)x2;
                          if(dl<-1e-3||dr<-1e-3){
                              #pragma omp critical
                              fprintf(stderr,"negative tree loss %.5f %.5f\n",dl,dr); }
                          if(dl<0)dl=0; if(dr<0)dr=0;
                          double v[6]={ lh>0?G(3,A)-G(3,A+fmin(lh,Lp)):0, G(3,A+dl)-G(3,A+dl+Lp), G(3,A+dr)-G(3,A+dr+Lp), G(3,A+dl+dr)-G(3,A+dl+dr+Lp),
                                        lh>0?G(3,A+dl+dr)-G(3,A+dl+dr+fmin(lh,Lp)):0, G(3,A)-G(3,A+Lp) };
                          for(int i=0;i<6;i++) lvar[i]+=w3*v[i]; }
                      double fc=w3*(G(3,A)-G(3,A+cap))*Lp/cap; lch+=fc; lch2+=fc*fc; } } }
          #pragma omp critical
          { for(int k=1;k<=3;k++){ s[k]+=ls[k]; q[k]+=lq[k]; for(int b=0;b<NB;b++) sb[k][b]+=lb[k][b]; } sub+=lub; sch+=lch; sub2+=lub2; sch2+=lch2; stb+=ltb; stb2+=ltb2; vr2+=lv2; vr3+=lv3; n3+=l3; n2+=l2; for(int i=0;i<6;i++) var[i]+=lvar[i]; } }
        if(df) fclose(df);
        printf("volume of the domain in the reduced coordinates: move 2 (5 coordinates) %.4f, move 3 (8 coordinates) %.4f\n",vr2/N,vr3/N);
        (void)cov;
        printf("trials %ld (seed %llu, %d slices per unit); with q2 in its domain %ld; with q3 in its domain %ld\n",N,(unsigned long long)seed,NS,n2,n3);
        printf("move | gain | standard error | by range of r:"); for(int b=0;b<NB;b++) printf(" [%.1f,%.1f)",BE[b],BE[b+1]); printf("\n");
        for(int k=1;k<=3;k++){ double m=s[k]/N,se=sqrt((q[k]/N-m*m)/N); printf("%d | %.6f | %.6f |",k,m,se); for(int b=0;b<NB;b++) printf(" %.5f",sb[k][b]/N); printf("\n"); }
        { double m=sub/N,se=sqrt((sub2/N-m*m)/N); printf("move 3 with L3 replaced by cap(x3) minus the three pairwise intersections (union bound): %.6f +- %.6f, %.1f percent\n",m,se,100*m/(s[3]/N)); }
        { double m=stb/N,se=sqrt((stb2/N-m*m)/N); printf("move 3 with L3 replaced by cap(x3) - pairwise + the two largest triple intersections: %.6f +- %.6f, %.1f percent\n",m,se,100*m/(s[3]/N)); }
        printf("move 3 on x2 <= 1, x3 < 1: %.6f (%.1f percent). Kept of it: L3 with the triple intersections with B(0) only %.1f; void with a tree bound on the left %.1f, on the right %.1f, on both %.1f; all three %.1f percent\n",
               var[5]/N,100*var[5]/s[3],100*var[0]/var[5],100*var[1]/var[5],100*var[2]/var[5],100*var[3]/var[5],100*var[4]/var[5]);
        { double m=sch/N,se=sqrt((sch2/N-m*m)/N); printf("move 3 with the chord bound in L3 (f >= f(cap(x3)) L3 / cap(x3)): %.6f +- %.6f, %.1f percent\n",m,se,100*m/(s[3]/N)); }
        return 0; }
    if(!strcmp(argv[1],"cell")){
        int move=argc>4?atoi(argv[4]):3; const double HS[4]={0.25,0.125,0.0625,0.03125}; int h0=move==3?0:1,nh=3;
        double sf=0,sr[4]={0},si[4]={0},sf2=0,sr2[4]={0},si2[4]={0},cr[4]={0},ci[4]={0}; long na=0;
        #pragma omp parallel
        { Rng g={seed*1000003ULL+omp_get_thread_num()*7919ULL+29}; double lf=0,lr[4]={0},li[4]={0},lf2=0,lr2[4]={0},li2[4]={0},lcr[4]={0},lci[4]={0}; long la=0;
          #pragma omp for schedule(dynamic,16)
          for(long t=0;t<N;t++){ double c[4][3],w2=0,w3=0,A,Lp; int st=sample(&g,c,&w2,&w3); if(st<move) continue; la++;
              double w=move==3?w3:w2; AL(c,move,&A,&Lp); double f=w*(G(move,A)-G(move,A+Lp)); lf+=f; lf2+=f*f;
              /* reduced coordinates: rotate q into the half plane z = 0, y >= 0; reflect so that z2 >= 0 */
              double rho=hypot(c[1][1],c[1][2]),cs=rho>0?c[1][1]/rho:1,sn=rho>0?c[1][2]/rho:0,z[8];
              z[0]=c[1][0]; z[1]=rho; for(int j=2;j<=3;j++){ double y=c[j][1]*cs+c[j][2]*sn,zz=-c[j][1]*sn+c[j][2]*cs; z[3*j-4]=c[j][0]; z[3*j-3]=y; z[3*j-2]=zz; }
              if(z[4]<0){ z[4]=-z[4]; z[7]=-z[7]; }
              for(int k=0;k<nh;k++){ int in; double rv=w*cellrule(z,move,HS[h0+k],&in); lr[k]+=rv; lr2[k]+=rv*rv; lcr[k]+=rv*f; if(in){ li[k]+=rv; li2[k]+=rv*rv; lci[k]+=rv*f; } } }
          #pragma omp critical
          { sf+=lf; sf2+=lf2; na+=la; for(int k=0;k<4;k++){ sr[k]+=lr[k]; si[k]+=li[k]; sr2[k]+=lr2[k]; si2[k]+=li2[k]; cr[k]+=lcr[k]; ci[k]+=lci[k]; } } }
        double mf=sf/N,vf=sf2/N-mf*mf;
        printf("move %d, trials %ld (seed %llu), in the domain %ld; integral %.6f +- %.6f\n",move,N,(unsigned long long)seed,na,mf,sqrt(vf/N));
        printf("cell side | rule, cells counted on their part in the domain | percent | rule, only cells inside the domain | percent   (standard error of the percent)\n");
        for(int k=0;k<nh;k++){ double mr=sr[k]/N,mi=si[k]/N,vr=sr2[k]/N-mr*mr,vi=si2[k]/N-mi*mi,cvr=cr[k]/N-mr*mf,cvi=ci[k]/N-mi*mf;
            double rr=mr/mf,ri=mi/mf,ser=sqrt((vr-2*rr*cvr+rr*rr*vf)/N)/mf,sei=sqrt((vi-2*ri*cvi+ri*ri*vf)/N)/mf;
            printf("1/%g | %.6f | %.1f (%.1f) | %.6f | %.1f (%.1f)\n",1/HS[h0+k],mr,100*rr,100*ser,mi,100*ri,100*sei); }
        return 0; }
    return 1;
}
