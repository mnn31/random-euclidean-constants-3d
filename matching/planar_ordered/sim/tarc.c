/* tarc.c: test of the arc routine `arcsx` of cord.c (program 1 of section 9B), built on top of cord.c itself (its main
   renamed), so the routine under test is the program's own.
   For one circle i and up to three other discs, each given over a box (intervals for the centre and the radius), arcsx
   returns enclosures of L = r |Phi| and N = r int_Phi (cos, sin), Phi the part of the circle in none of the other discs
   and, when inv >= 0, INSIDE the disc inv (the complemented cover).
   Two comparisons, both with separate code:
   (1) exact values at configurations of the box (its centre, corners and random points): the free part by sorting the
       ends of the arcs, its length and the integrals of cos and sin. They must lie in the enclosures.
   (2) a separate enclosure of |Phi| over the box: the circle is cut into NG arcs; an arc counts as surely free or surely
       covered when plain interval bounds of the distances decide it for the whole arc and the whole box. This gives
       mylo <= |Phi| <= myhi for every configuration. The two enclosures must meet; where the box is a point the
       program's enclosure must be narrow.
   The cases stress the wrapping: directions near +-pi and near 0, half angles near 0 and near pi, discs that just
   miss or just hold the circle, the complemented cover with small and large half angle.
   build (in the folder ord1, with its headers):
     gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -I../cert1 -Dmain=cord_main -include cord.c tarc.c -o tarc -lm
   usage: tarc circles seed [arcbug]      arcbug = 1: the first version of the routine (it must fail here) */
#define MYPI 3.14159265358979323846
static unsigned long long TS;
static double tr(void){ TS+=0x9E3779B97F4A7C15ULL; unsigned long long z=TS; z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL; z=(z^(z>>27))*0x94D049BB133111EBULL; z^=z>>31; return ((z>>11)+0.5)*(1.0/9007199254740992.0); }
/* an angle with emphasis on the places where the routine has to wrap */
static double rang(void){ double u=tr(), e=(2*tr()-1); if(u<0.25) return MYPI-fabs(e)*pow(10,-1-12*tr()); if(u<0.5) return -MYPI+fabs(e)*pow(10,-1-12*tr());
    if(u<0.6) return e*pow(10,-1-12*tr()); if(u<0.7) return (tr()<0.5? 1:-1)*MYPI/2+e*1e-3; return MYPI*e; }
static double rbeta(void){ double u=tr(); if(u<0.2) return pow(10,-0.5-9*tr()); if(u<0.4) return MYPI-pow(10,-0.5-9*tr()); if(u<0.45) return -1; if(u<0.5) return 4; return MYPI*tr(); }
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
/* separate enclosure of |Phi| over the box: NG arcs of the circle, plain interval bounds with a margin */
#define NG 256
static void myencl(const DB* d,int n,int i,int inv,double* mylo,double* myhi){ double free_sure=0, cov_sure=0, w=2*MYPI/NG, mg=1e-9;
    for(int g=0;g<NG;g++){ double t0=g*w, t1=t0+w, clo=1e9, chi=-1e9, slo=1e9, shi=-1e9;
        for(int e=0;e<=4;e++){ double t=t0+(t1-t0)*e/4, c=cos(t), s=sin(t); if(c<clo) clo=c; if(c>chi) chi=c; if(s<slo) slo=s; if(s>shi) shi=s; }
        clo-=w*w; chi+=w*w; slo-=w*w; shi+=w*w;                                       /* hull of cos and sin over the arc */
        double pxl=d[i].x.lo+fmin(fmin(d[i].r.lo*clo,d[i].r.lo*chi),fmin(d[i].r.hi*clo,d[i].r.hi*chi)), pxh=d[i].x.hi+fmax(fmax(d[i].r.lo*clo,d[i].r.lo*chi),fmax(d[i].r.hi*clo,d[i].r.hi*chi));
        double pyl=d[i].y.lo+fmin(fmin(d[i].r.lo*slo,d[i].r.lo*shi),fmin(d[i].r.hi*slo,d[i].r.hi*shi)), pyh=d[i].y.hi+fmax(fmax(d[i].r.lo*slo,d[i].r.lo*shi),fmax(d[i].r.hi*slo,d[i].r.hi*shi));
        int surefree=1, surecov=0;
        for(int j=0;j<n;j++){ if(j==i) continue;
            double ax=pxl-d[j].x.hi, bx=pxh-d[j].x.lo, ay=pyl-d[j].y.hi, by=pyh-d[j].y.lo;
            double mx= (ax<=0 && bx>=0)? 0 : fmin(fabs(ax),fabs(bx)), Mx=fmax(fabs(ax),fabs(bx)), my= (ay<=0 && by>=0)? 0 : fmin(fabs(ay),fabs(by)), My=fmax(fabs(ay),fabs(by));
            double dmin=hypot(mx,my), dmax=hypot(Mx,My);
            int in_sure= dmax<d[j].r.lo-mg, out_sure= dmin>d[j].r.hi+mg;
            if(j==inv){ if(out_sure) surecov=1; if(!in_sure) surefree=0; }                /* the set needs the point INSIDE disc inv */
            else { if(in_sure) surecov=1; if(!out_sure) surefree=0; } }
        if(surecov) cov_sure+=w; else if(surefree) free_sure+=w; }
    *mylo=free_sure-1e-9; *myhi=2*MYPI-cov_sure+1e-9; }
#undef main
int main(int argc,char** argv){ iv_init(); IA=idiv(ip(17.0),ip(20.0)); IB0=ip(0.5); TWOPI=iscale(IPI,2.0);
    long N=atol(argv[1]); TS=strtoull(argv[2],0,10)*1000003ULL+101; ARCBUG= argc>3? atoi(argv[3]):0;
    long nmid=0, nmidinv=0, circ=0, cfg=0, missL=0, missN=0, apart=0, wide=0, nwrapinv=0, nempty=0, nfull=0, npoint=0, ninv=0; double worst=0, sumw_p=0, sumw_m=0, maxwide=0; long nw=0;
    long shown=0;
    while(circ<N){ int n= tr()<0.8? 4:3, i=(int)(tr()*n); if(i>=n) i=n-1; int inv= (n==4 && i<3 && tr()<0.85)? 3 : -1;
        PD c[4]; c[i].x=2*tr()-1; c[i].y=2*tr()-1; c[i].r=0.2+2*tr();
        for(int j=0;j<n;j++){ if(j==i) continue; double th=rang(), be=rbeta(), D=0; if(be>0 && be<3.5){ if(j!=inv && tr()<0.6) be*=0.3*tr(); if(j==inv && tr()<0.6) be=MYPI-(MYPI-be)*0.3*tr(); } D=c[i].r*(0.05+2.5*tr()); if(tr()<0.15) D=c[i].r*(1+(2*tr()-1)*1e-3);
            double r2;
            if(be<0) r2=fabs(D-c[i].r)*(1-0.5*tr())*0.999;                                 /* misses the circle (kappa > 1) or lies inside */
            else if(be>3.5) r2=(D+c[i].r)*(1.001+tr());                                    /* holds the circle (kappa < -1) */
            else r2=sqrt(fmax(1e-300,D*D+c[i].r*c[i].r-2*D*c[i].r*cos(be)));
            if(tr()<0.05) r2=fabs(D-c[i].r)*(1+(2*tr()-1)*1e-9);                           /* just touching from outside or inside */
            if(tr()<0.05) r2=(D+c[i].r)*(1+(2*tr()-1)*1e-9);                               /* just holding */
            if(!(r2>1e-6)) r2=1e-6; c[j].x=c[i].x+D*cos(th); c[j].y=c[i].y+D*sin(th); c[j].r=r2; }
        double u=tr(), hw= u<0.3? 0 : (u<0.45? 1e-12 : (u<0.6? 1e-6 : (u<0.8? 1e-3*tr() : 0.05*tr()*tr())));
        DB d[4]; for(int j=0;j<n;j++){ double hx=hw*tr(), hy=hw*tr(), hr=hw*tr(); if(hr>0.5*c[j].r) hr=0.5*c[j].r;
            d[j].x.lo=c[j].x-hx; d[j].x.hi=c[j].x+hx; d[j].y.lo=c[j].y-hy; d[j].y.hi=c[j].y+hy; d[j].r.lo=c[j].r-hr; d[j].r.hi=c[j].r+hr; }
        I L,Nx,Ny; iv_fail=0; arcsx(d,n,i,inv,&L,&Nx,&Ny); circ++; if(inv>=0) ninv++; if(hw==0) npoint++;
        if(!(L.lo<=L.hi) || !(L.lo==L.lo)){ missL++; continue; }
        /* (1) exact values at configurations of the box */
        int nc= hw==0? 1 : 12; double eL0=0;
        for(int t=0;t<nc;t++){ PD p[4]; for(int j=0;j<n;j++){ double a,b,cc; if(t==0){ a=b=cc=0.5; } else if(t<7){ a=(double)((TS>>(3*j))&1); b=(double)((TS>>(3*j+1))&1); cc=(double)((TS>>(3*j+2))&1); tr(); } else { a=tr(); b=tr(); cc=tr(); }
                p[j].x=d[j].x.lo+(d[j].x.hi-d[j].x.lo)*a; p[j].y=d[j].y.lo+(d[j].y.hi-d[j].y.lo)*b; p[j].r=d[j].r.lo+(d[j].r.hi-d[j].r.lo)*cc; }
            double eL,ex,ey; exact(p,n,i,inv,&eL,&ex,&ey); cfg++; if(t==0) eL0=eL; double tol=2e-7*(1+p[i].r);
            /* near a tangency the float value of arccos is itself uncertain by about 1e-8; the tolerance allows for it */
            if(eL<L.lo-tol || eL>L.hi+tol){ missL++; double e=fmax(L.lo-eL,eL-L.hi); if(e>worst) worst=e;
                if(shown<6){ shown++; printf("  MISS L: circle %d of %d, inv %d, box half width %.1e: [%.12f, %.12f] against %.12f\n",i,n,inv,hw,L.lo,L.hi,eL); for(int j=0;j<n;j++) printf("     disc %d: %.17g %.17g %.17g\n",j,p[j].x,p[j].y,p[j].r); } }
            if(ex<Nx.lo-tol || ex>Nx.hi+tol || ey<Ny.lo-tol || ey>Ny.hi+tol){ missN++; double e=fmax(fmax(Nx.lo-ex,ex-Nx.hi),fmax(Ny.lo-ey,ey-Ny.hi)); if(e>worst) worst=e; } }
        if(eL0==0) nempty++; if(eL0>2*MYPI*c[i].r*(1-1e-12)) nfull++; if(eL0>0 && !(eL0>2*MYPI*c[i].r*(1-1e-12))){ nmid++; if(inv>=0) nmidinv++; }
        /* (2) the separate enclosure */
        double mylo,myhi; myencl(d,n,i,inv,&mylo,&myhi); double plo=L.lo/d[i].r.hi, phi=L.hi/d[i].r.lo;           /* |Phi| from the program, a little wider */
        if(plo>myhi+1e-7 || phi<mylo-1e-7){ apart++; if(shown<6){ shown++; printf("  APART: circle %d of %d, inv %d: program [%.9f, %.9f], separate [%.9f, %.9f]\n",i,n,inv,plo,phi,mylo,myhi); } }
        if(hw==0){ double wd=(L.hi-L.lo)/c[i].r; if(wd>1e-3){ wide++; } if(wd>maxwide) maxwide=wd; }
        if(hw>0){ sumw_p+=phi-plo; sumw_m+=myhi-mylo; nw++; }
        { double thc=atan2(c[inv>=0? inv : (i+1)%n].y-c[i].y,c[inv>=0? inv : (i+1)%n].x-c[i].x); if(inv>=0 && fabs(thc)<0.5) nwrapinv++; } }
    printf("tarc%s: %ld circles (%ld with the complemented cover, %ld of these with the disc in the direction near 0; %ld point boxes; free part empty %ld, whole circle %ld, between %ld, of these %ld with the complemented cover)\n",ARCBUG? " WITH THE FIRST VERSION OF THE ROUTINE":"",circ,ninv,nwrapinv,npoint,nempty,nfull,nmid,nmidinv);
    printf("  (1) %ld exact configurations: length outside its enclosure %ld, integral of cos or sin outside %ld, largest distance %.3g\n",cfg,missL,missN,worst);
    printf("  (2) separate enclosure: no common value %ld; point boxes with a width above 1e-3: %ld (largest width %.3g); mean width of |Phi| on the other boxes: program %.5f, separate %.5f\n",apart,wide,maxwide,sumw_p/(nw? nw:1),sumw_m/(nw? nw:1));
    return (missL||missN||apart)? 1:0; }
