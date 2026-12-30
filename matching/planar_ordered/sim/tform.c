/* tform.c: test of the forms of program 2 on real cells (section 9B.2), with separate code for omega- (So) and for W (Theta_tau).
   Built on top of ord2.c (its main renamed): the program builds the cell (g3_build, qcell) and gives its numbers; this file
   draws points of the cell, computes omega- from sections 7B.2 and 9A.3 with its own geometry and its own area of a union
   (free arcs, as in pairmc.c), and tests at every point:
     wlow <= omega- <= whigh;   (F1) omega- >= wclo - sum (a_k x_k+ + b_k x_k-);   (F2) omega- <= wchi + sum (b_k x_k+ + a_k x_k-);
     (F3), where the cell has it: omega- >= wclo + sum ah_k x_k - sum rh_k |x_k| + sum hd_k x_k^2 + sum (hm_kj x_k x_j - hr_kj |x_k x_j|);
   the same for the second set of forms (discs left out); and for the cell as a whole:
     the share of the points outside W is at least out - rm1 (up to the error of sampling);
     the bound of the cell at three sizes is at least the sampled mean of [q in W] exp(-v omega-).
   x_k = (p_k - m_k)/HH_k. Floats against enclosures: a test, no proof.
   build: gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -Dmain=ord2_main -include ord2.c tform.c -o tform -lm
   usage: tform cells seed relwidth points */
#define MYPI 3.14159265358979323846
/* area of the union of n discs */
static double my_uni(int n,const double*cx,const double*cy,const double*r){
  double tot=0;
  for(int i=0;i<n;i++){ if(r[i]<=0) continue; double lo[8],hi[8]; int m=0,cov=0;
    for(int j=0;j<n&&!cov;j++){ if(j==i||r[j]<=0) continue; double dx=cx[j]-cx[i],dy=cy[j]-cy[i],d=sqrt(dx*dx+dy*dy);
      if(d>=r[i]+r[j]) continue;
      if(d<=r[j]-r[i]){ if(d==0&&r[i]==r[j]&&j>i) continue; cov=1; break; }
      if(d<=r[i]-r[j]) continue;
      double c=(d*d+r[i]*r[i]-r[j]*r[j])/(2*d*r[i]); if(c>1)c=1; if(c<-1)c=-1; double ph=acos(c),th=atan2(dy,dx);
      double l=th-ph,h=th+ph; while(l<0){ l+=2*MYPI; h+=2*MYPI; } while(l>=2*MYPI){ l-=2*MYPI; h-=2*MYPI; }
      if(h>2*MYPI){ lo[m]=l; hi[m]=2*MYPI; m++; lo[m]=0; hi[m]=h-2*MYPI; m++; } else { lo[m]=l; hi[m]=h; m++; } }
    if(cov) continue;
    for(int p=1;p<m;p++){ double l=lo[p],h=hi[p]; int q=p-1; while(q>=0&&lo[q]>l){ lo[q+1]=lo[q]; hi[q+1]=hi[q]; q--; } lo[q+1]=l; hi[q+1]=h; }
    double cur=0;
    for(int p=0;p<=m;p++){ double t1=cur,t2=(p<m)?lo[p]:2*MYPI;
      if(t2>t1) tot+=0.5*(r[i]*r[i]*(t2-t1)+r[i]*cx[i]*(sin(t2)-sin(t1))-r[i]*cy[i]*(cos(t2)-cos(t1)));
      if(p<m&&hi[p]>cur) cur=hi[p]; } }
  return tot; }
static double my_omega(const double* p,int* inW){ const double a=0.85,b0=0.5; double sg=p[2],ph=p[3],tau=p[4];
    double Yz=fmin((1+a)*sg/2-a/2,(1+b0)*sg/2), zx=sg*cos(ph), zy=sg*sin(ph), sp=hypot(zx-1,zy);
    double Y[3]={1+Yz-sp,1+Yz-sg,Yz}, ux[3]={0,1,zx}, uy[3]={0,0,zy}, r[3]={1,1,sg}, d[3], su[3], g=1e300, H=1e300, de=1e300; int in=0;
    for(int u=0;u<3;u++){ d[u]=hypot(p[0]-ux[u],p[1]-uy[u]); su[u]=fmax(sg,2*(Y[u]+tau)); if(d[u]<=su[u]) in=1;
        g=fmin(g,d[u]-Y[u]); H=fmin(H,d[u]-a*r[u]); de=fmin(de,d[u]); }
    double rho=fmax(2*(g-tau)/(1+b0),(2*(g-tau)-H)/a); *inW= !in && rho<de; if(!(rho>0)) return 0;
    double cx[4]={ux[0],ux[1],ux[2],p[0]}, cy[4]={uy[0],uy[1],uy[2],p[1]}, rr[4]; for(int u=0;u<3;u++) rr[u]=fmax(su[u],Y[u]+tau+(1+b0)*rho/2); rr[3]=rho;
    return my_uni(4,cx,cy,rr)-my_uni(3,cx,cy,rr); }
static long nchk=0, nmiss=0; static double worst[8]={0};
static void line_checks(const OC* o,const double* x,double w,int which){ if(o->kind==2){ nchk++; if(w<o->wlow-1e-9){ nmiss++; } return; }
    double f1=o->wclo, f2=o->wchi; for(int k=0;k<NV;k++){ double xp= x[k]>0? x[k]:0, xm= x[k]<0? -x[k]:0; f1-=o->a[k]*xp+o->b[k]*xm; f2+=o->b[k]*xp+o->a[k]*xm; }
    nchk+=4; double tol=1e-9;
    if(w<o->wlow-tol){ nmiss++; if(o->wlow-w>worst[0]) worst[0]=o->wlow-w; } if(w>o->whigh+tol){ nmiss++; if(w-o->whigh>worst[1]) worst[1]=w-o->whigh; }
    if(w<f1-tol){ nmiss++; if(f1-w>worst[2]) worst[2]=f1-w; } if(which==0 && w>f2+tol){ nmiss++; if(w-f2>worst[3]) worst[3]=w-f2; }
    if(which==1 && w>f2+tol){ nmiss++; if(w-f2>worst[3]) worst[3]=w-f2; }
    if(o->sec){ double f3=o->wclo; for(int k=0;k<NV;k++){ f3+=o->ah[k]*x[k]-o->rh[k]*fabs(x[k])+o->hd[k].lo*x[k]*x[k];
            for(int j=k+1;j<NV;j++){ double pr=x[k]*x[j]; f3+=fmin(o->hm[k][j].lo*pr,o->hm[k][j].hi*pr)-o->hr[k][j]*fabs(pr); } }
        nchk++; if(w<f3-tol){ nmiss++; if(f3-w>worst[4]) worst[4]=f3-w; } } }
#undef main
int main(int argc,char** argv){ iv_init(); consts(); ASTAR=idiv(ip(17.0),ip(7.0));
    int n=atoi(argv[1]); unsigned long long s=strtoull(argv[2],0,10); double hrel=atof(argv[3]); int npt=atoi(argv[4]);
    long cells=0, k1=0, k2=0, nsec=0, nl2=0, ncut=0, share_bad=0, bound_bad=0, dropped_bad=0; double sb[3]={0}, sm[3]={0}, secb[3]={0}, secm[3]={0};
    for(int it=0;it<n;it++){ double p[5]; rand_point(&s,p); double sz=p[2]+2*p[4], hh=0.5*hrel*sz*(0.5+urand(&s));
        Box b; box_round(&b,p,hh,hh/p[2],hh/2); if(b.s0<=1.0001) b.s0=1.0001; { double t0=acos(1/(2*b.s1))+1e-9; if(b.p0<t0) b.p0=t0; if(b.p1>3.1415926) b.p1=3.1415926; if(!(b.p1>b.p0)) continue; }
        G3 G; g3_build(&G,&b); double x0=p[0]-hh, x1=p[0]+hh, y0=p[1]-hh, y1=p[1]+hh; OC o, o2; qcell(&G,x0,x1,y0,y1,&o,&o2); cells++;
        I bx={x0,x1}, by={y0,y1}, bs={dn_mul(0.5,dn_mul(b.s0,b.s0)),up_mul(0.5,up_mul(b.s1,b.s1))}, bp={b.p0,b.p1}, bt={b.t0,b.t1};
        double m[5]={imid(bx),imid(by),imid(bs),imid(bp),imid(bt)}, hk[5]; for(int k=0;k<NV;k++) hk[k]=HH[k];
        long outW=0; double acc[3]={0,0,0}; double wc0=0; { double pc[5]={m[0],m[1],sqrt(2*m[2]),m[3],m[4]}; int iw; wc0=my_omega(pc,&iw); }
        int js[3]; for(int i=0;i<3;i++){ double want= (i==0? 0.5 : (i==1? 2.0 : 6.0))/fmax(wc0,1e-3); js[i]=(int)floor(4*log2(want)+0.5); }
        for(int t=0;t<npt;t++){ double q[5]={x0+(x1-x0)*urand(&s),y0+(y1-y0)*urand(&s),0,b.p0+(b.p1-b.p0)*urand(&s),b.t0+(b.t1-b.t0)*urand(&s)};
            double ss=0.5*b.s0*b.s0+(0.5*b.s1*b.s1-0.5*b.s0*b.s0)*urand(&s); q[2]=sqrt(2*ss); if(q[2]<b.s0) q[2]=b.s0; if(q[2]>b.s1) q[2]=b.s1;
            int iw; double w=my_omega(q,&iw); if(!iw) outW++;
            if(o.kind==0){ if(iw) dropped_bad++; continue; }
            double x[5]={(q[0]-m[0])/hk[0],(q[1]-m[1])/hk[1],(0.5*q[2]*q[2]-m[2])/hk[2],(q[3]-m[3])/hk[3],(q[4]-m[4])/hk[4]};
            { double pr[5]={q[0],q[1],q[2],q[3],q[4]}; (void)pr; }
            if(o.kind==2 && !(w>0)) { /* rho <= 0 is possible on a plain cell */ }
            line_checks(&o,x,w,0); if(o2.kind==1) line_checks(&o2,x,w,1);
            if(iw) for(int i=0;i<3;i++) acc[i]+=exp(-vsize(js[i])*w); }
        if(o.kind==0) continue; if(o.kind==1) k1++; else k2++; if(o.sec) nsec++; if(o2.kind==1) nl2++; if(o.out>0) ncut++;
        { double fr=(double)outW/npt, need=o.out-o.rm1, er=sqrt(fmax(need*(1-need),1e-6)/npt); if(fr<need-5*er) share_bad++; }
        for(int i=0;i<3;i++){ double bd=0; cell_add2(&o,&o2,js[i],1,&bd); double mean=acc[i]/npt*o.vol; if(bd<mean*(1-6/sqrt((double)npt))-1e-300 && bd<mean-1e-12) bound_bad++;
            sb[i]+=bd; sm[i]+=mean; if(o.sec){ secb[i]+=bd; secm[i]+=mean; } } }
    printf("tform: %ld cells of relative width %.3f, %d points each: with forms %ld, plain %ld, with (F3) %ld, with a second set of forms %ld, with a cut %ld\n",cells,hrel,npt,k1,k2,nsec,nl2,ncut);
    printf("  checks of the lines at the points %ld, misses %ld (largest: wlow %.2e whigh %.2e F1 %.2e F2 %.2e F3 %.2e); points in W in a dropped cell %ld\n",nchk,nmiss,worst[0],worst[1],worst[2],worst[3],worst[4],dropped_bad);
    printf("  share outside W below out - rm1: %ld cells; cell bound below the sampled mean: %ld of %ld\n",share_bad,bound_bad,3*(k1+k2));
    printf("  sum of the bounds / sum of the sampled means at v omega-(centre) about 0.5, 2, 6: %.4f %.4f %.4f (cells with (F3): %.4f %.4f %.4f)\n",sb[0]/sm[0],sb[1]/sm[1],sb[2]/sm[2],secb[0]/secm[0],secb[1]/secm[1],secb[2]/secm[2]);
    return 0; }
