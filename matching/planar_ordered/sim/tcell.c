/* tcell.c: test of the arcs of cord.c (program 1 of section 9B) on real cells (box of (sigma, phi, tau) times a square of q), built on top of
   cord.c itself (its main renamed). The program's `cell` gives its enclosures of rho, of the radii t_u, and of
   L_q = rho |Phi_q| and l_u = t_u |Psi_u| over the cell. At the 32 corners of the cell and at NR random points the same
   numbers are computed from sections 7B.2 and 9A.3 by separate code (the bounds Yc_u, rho_q, the free part by sorting the ends of the
   arcs: exact, no grid of angles), and must lie in the enclosures.
   build (in the folder ord1, with its headers):
     gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -I../cert1 -Dmain=cord_main -include cord.c tcell.c -o tcell -lm
   usage: tcell cells seed width [arcbug] */
#define MYPI 3.14159265358979323846
static unsigned long long TS;
static double tr(void){ TS+=0x9E3779B97F4A7C15ULL; unsigned long long z=TS; z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL; z=(z^(z>>27))*0x94D049BB133111EBULL; z^=z>>31; return ((z>>11)+0.5)*(1.0/9007199254740992.0); }
typedef struct { double x,y,r; } PD;
/* exact free part at one configuration (separate code): covers (c - h, c + h) on the circle, union by sorting */
static void exact(const PD* d,int n,int i,int inv,double* L,double* Nx,double* Ny){ double a[8],b[8]; int m=0, dead=0;
    for(int j=0;j<n && !dead;j++){ if(j==i) continue; double dx=d[j].x-d[i].x, dy=d[j].y-d[i].y, D=hypot(dx,dy);
        double k=(D*D+d[i].r*d[i].r-d[j].r*d[j].r)/(2*D*d[i].r), c=atan2(dy,dx), h;
        if(j==inv){ if(k>=1){ dead=1; break; } if(k<=-1) continue; c+=MYPI; h=MYPI-acos(k); }
        else { if(k>=1) continue; if(k<=-1){ dead=1; break; } h=acos(k); }
        double lo=c-h, hi=c+h; lo-=2*MYPI*floor(lo/(2*MYPI)); hi=lo+2*h;                 /* lo in [0, 2 pi) */
        if(hi<=2*MYPI){ a[m]=lo; b[m]=hi; m++; } else { a[m]=lo; b[m]=2*MYPI; m++; a[m]=0; b[m]=hi-2*MYPI; m++; } }
    if(dead){ *L=*Nx=*Ny=0; return; }
    for(int p=1;p<m;p++){ double ta=a[p],tb=b[p]; int q=p-1; while(q>=0 && a[q]>ta){ a[q+1]=a[q]; b[q+1]=b[q]; q--; } a[q+1]=ta; b[q+1]=tb; }
    double len=0, sc=0, ss=0, cur=0;
    for(int p=0;p<=m;p++){ double nxt= p<m? a[p] : 2*MYPI; if(nxt>cur){ len+=nxt-cur; sc+=sin(nxt)-sin(cur); ss+=cos(cur)-cos(nxt); } if(p<m && b[p]>cur) cur=b[p]; }
    *L=d[i].r*len; *Nx=d[i].r*sc; *Ny=d[i].r*ss; }
/* sections 7B.2 and 9A.3 at a point, separate code: rho, the radii t_u, and the four discs */
static void mypoint(double sg,double ph,double ta,double x,double y,PD* d,double* rho){ const double a=0.85, b0=0.5;
    double zx=sg*cos(ph), zy=sg*sin(ph), sp=hypot(zx-1,zy), Yz=fmin((1+a)*sg/2-a/2,(1+b0)*sg/2), Y[3]={1+Yz-sp,1+Yz-sg,Yz}, r[3]={1,1,sg}, cx[3]={0,1,zx}, cy[3]={0,0,zy}, g=1e300, H=1e300;
    for(int u=0;u<3;u++){ double du=hypot(x-cx[u],y-cy[u]); g=fmin(g,du-Y[u]); H=fmin(H,du-a*r[u]); }
    *rho=fmax(2*(g-ta)/(1+b0),(2*(g-ta)-H)/a);
    for(int u=0;u<3;u++){ d[u].x=cx[u]; d[u].y=cy[u]; d[u].r=fmax(fmax(sg,2*(Y[u]+ta)),Y[u]+ta+(1+b0)*(*rho)/2); } d[3].x=x; d[3].y=y; d[3].r=*rho; }
#undef main
int main(int argc,char** argv){ iv_init(); iatan_init(); IA=idiv(ip(17.0),ip(20.0)); IB0=ip(0.5); ASTAR=idiv(IA,isub(IA,IB0)); TWOPI=iscale(IPI,2.0);
    long N=atol(argv[1]); TS=strtoull(argv[2],0,10)*1000003ULL+303; double eta=atof(argv[3]); ARCBUG= argc>4? atoi(argv[4]):0; want_dbg=1; int NR=16;
    long tested=0, witharcs=0, circles=0, pts=0, bad_rho=0, bad_t=0, bad_u=0, bad_q=0, nempty=0, nmid=0, shown=0; double worst=0, wsum[2]={0,0};
    while(tested<N){ double sg=1.0+3.0*tr()*tr(), ta=2.0*tr()*tr(), pm=acos(1/(2*sg)), ph=pm+(MYPI-pm)*tr(), sc=sg+2*ta;
        double s0=sg, s1=sg+eta*sc*tr(), t0=ta, t1=ta+0.5*eta*sc*tr(), f0=ph, f1=ph+eta*sc/sg*tr(); if(f1>3.14159) continue; if(s0<=1.0001) continue;
        Box b; box_setup(&b,s0,s1,f0,f1,t0,t1); double Eup=3.15*(2*b.R[0].hi*b.R[0].hi+b.R[2].hi*b.R[2].hi); box_sizes(&b,VLO/Eup,VHI/b.Am,2); int n=b.nv;
        double h=grid_side(eta*sc), R=fmax(b.R[0].hi,b.R[2].hi);
        for(int tries=0;tries<40 && tested<N;tries++){ double u=tr(); int w=(int)(3*tr()); if(w>2) w=2; double cxw= w==0? 0: w==1? 1: b.zcx, cyw= w==2? b.zcy: 0, ang=2*MYPI*tr(), rr=b.s0+(R-b.s0)*u;
            double x0=floor((cxw+rr*cos(ang))/h)*h, y0=floor((cyw+rr*sin(ang))/h)*h; Stat st; memset(&st,0,sizeof st); double q1[NVMAX],q2[NVMAX]; for(int j=0;j<n;j++){ q1[j]=0; q2[j]=0; }
            cell(&b,x0,y0,h,&st,q1,q2); if(!st.cells) continue; tested++; tries=40; CellDbg D=cdbg; if(!(D.have && D.mvO)) continue; witharcs++; circles+=4;
            wsum[0]+=D.Lq.hi-D.Lq.lo; for(int v=0;v<3;v++) wsum[1]+=(D.lu[v].hi-D.lu[v].lo)/3;
            for(int k=0;k<32+NR;k++){ double xi[5]; for(int j=0;j<5;j++) xi[j]= k<32? ((k>>j)&1? 1.0: 0.0): tr();
                double sgp=s0+xi[0]*(s1-s0), php=f0+xi[1]*(f1-f0), tap=t0+xi[2]*(t1-t0), x=x0+xi[3]*h, y=y0+xi[4]*h, rho; PD d[4]; mypoint(sgp,php,tap,x,y,d,&rho); pts++;
                if(rho<D.rho.lo-1e-9 || rho>D.rho.hi+1e-9) bad_rho++;
                for(int v=0;v<3;v++) if(d[v].r<D.Rw[v].lo-1e-9 || d[v].r>D.Rw[v].hi+1e-9) bad_t++;
                if(!(rho>0)) continue;
                for(int i=0;i<4;i++){ double L,ex,ey; exact(d,4,i,i<3? 3:-1,&L,&ex,&ey); I E= i<3? D.lu[i] : D.Lq; double tol=3e-7*(1+d[i].r);
                    if(L==0) nempty++; else nmid++;
                    if(L<E.lo-tol || L>E.hi+tol){ if(i<3) bad_u++; else bad_q++; double e=fmax(E.lo-L,L-E.hi); if(e>worst) worst=e;
                        if(shown<5){ shown++; printf("  MISS circle %d: box [%.6f, %.6f] [%.6f, %.6f] [%.6f, %.6f] cell %.6f %.6f h %g point %.6f %.6f %.6f %.6f %.6f: length %.9f, enclosure [%.9f, %.9f]\n",i,s0,s1,f0,f1,t0,t1,x0,y0,h,sgp,php,tap,x,y,L,E.lo,E.hi); } } } } } }
    printf("tcell%s: width %g, %ld cells, %ld with arcs (%ld circles), %ld points; rho outside %ld, a radius t_u outside %ld; of %ld exact arcs (%ld empty): Psi_u outside its enclosure %ld, Phi_q outside %ld, largest distance %.3g; mean width of the enclosures: L_q %.4f, l_u %.4f\n",
        ARCBUG? " WITH THE FIRST VERSION OF THE ROUTINE":"",eta,tested,witharcs,circles,pts,bad_rho,bad_t,nempty+nmid,nempty,bad_u,bad_q,worst,wsum[0]/(witharcs? witharcs:1),wsum[1]/(witharcs? witharcs:1));
    return (bad_rho||bad_t||bad_u||bad_q)? 1:0; }
