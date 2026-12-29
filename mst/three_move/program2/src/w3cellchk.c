/* w3cellchk.c: check of the cell bounds of w3cert against random points (floating point, slices of 1/NS).
   Input: the output of  TEST=n SEED=s ./w3cert ...  (one line per cell).
   For each cell C, random points with the measure of the cell (uniform in q, q2, x3; density r3 in r3) are drawn.
   With the exact domain test, the float values A3, L3 of the lemma and the float values of
     A^ = 2pi/3 + P(q) + cap(x2) - max(WL(0,q2), WL(q,q2)) + V(min(m_1,1)) + layer2 + s(x2,x3) - max(WR(0,q2;x3), WR(q,q2;x3))
     L^ = cap(x3) - WL(0,q3) - WL(q,q3) - WL(q2,q3) + T(0,q,q3) + T(0,q2,q3),   L+ = max(L^, 0)
   the following must hold:
     (1) p <= share of the cell in the domain
     (2) A3 <= A^ and L3 >= L+ at every domain point
     (3) A_lo <= A^ <= A_hi and l0 <= L+ <= l1 at every point of the cell
     (4) mean of A^ over the cell <= Abar, mean of L^ over the cell >= Lbar
     (5) cell value <= mean over the cell of [domain] * (G3(A3) - G3(A3 + L3))
   (1), (4), (5) up to 4.5 standard errors plus a tolerance for the slices; (2), (3) up to the tolerance.
   usage: w3cellchk file NSAMP SEED          build with -DNS=64 */
#define main main_w3float
#include "w3float.c"
#undef main
#define NF 28
int main(int argc,char **argv){
    if(argc<4){ fprintf(stderr,"usage: w3cellchk file NSAMP SEED\n"); return 1; }
    FILE *f=fopen(argv[1],"r"); if(!f){ perror("file"); return 1; } int ns=atoi(argv[2]); unsigned long seed=strtoul(argv[3],0,10);
    int N=0,N3x=0,N3r=0; char line[900]; double (*rec)[NF]=malloc(sizeof(double[NF])*100000); int nc=0;
    while(fgets(line,sizeof line,f)){ if(sscanf(line,"grid %d %d %d",&N,&N3x,&N3r)==3) continue;
        int a[8],hit; double v[7];
        if(sscanf(line,"cell %d %d %d %d %d %d %d %d hit %d p %lf Abar %lf Alo %lf Ahi %lf L %lf At %lf val %lf",&a[0],&a[1],&a[2],&a[3],&a[4],&a[5],&a[6],&a[7],&hit,&v[0],&v[1],&v[2],&v[3],&v[4],&v[5],&v[6])==16 && nc<100000){
            double *r=rec[nc]; for(int k=0;k<8;k++) r[k]=a[k]; r[8]=hit; for(int k=0;k<7;k++) r[9+k]=v[k]; for(int k=16;k<NF;k++) r[k]=0;
            char *q=strstr(line,"parts"); if(q){ q+=5; for(int k=0;k<11;k++){ char *e; r[16+k]=strtod(q,&e); if(e==q) break; q=e; } } nc++; } }
    fclose(f); if(!N||!nc){ fprintf(stderr,"no cells\n"); return 1; }
    initG(); double tol=1.5e-3; int bad[6]={0}, nohit=0,npos=0,ncs=0; double sb=0,st=0,w[8]={1e9,1e9,1e9,1e9,1e9,1e9,1e9,1e9},cs[16]={0},sp=0,sph=0;
    #pragma omp parallel for schedule(dynamic,1) reduction(+:bad[:6],nohit,npos,ncs,sb,st,sp,sph,cs[:16]) reduction(min:w[:8])
    for(int c=0;c<nc;c++){ double *r=rec[c]; Rng g; g.s=seed*1000003UL+c*7919UL+12345; for(int k=0;k<10;k++) uni(&g);
        if(r[8]==0){ nohit++; continue; }
        double p=r[9],Abar=r[10],Alo=r[11],Ahi=r[12],L0=r[13],val=r[15],Lbar=r[25],L1=r[26];
        double q0[3]={r[0]/N,r[1]/N,r[2]/N}, p0[3]={r[3]/N,r[4]/N,r[5]/N}, x30=r[6]/N3x, r30=r[7]/N3r, r31=(r[7]+1)/N3r;
        int nd=0; double sphi=0,sphi2=0,sAh=0,sAh2=0,sLh=0,sLh2=0,sA3=0,sL3=0; double mnAh=1e9,mxAh=-1e9,mnLp=1e9,mxLp=-1e9,d2a=1e9,d2l=1e9;
        for(int s=0;s<ns;s++){ double q[3],q2[3]; for(int k=0;k<3;k++){ q[k]=q0[k]+uni(&g)/N; q2[k]=p0[k]+uni(&g)/N; }
            double x3=x30+uni(&g)/N3x, r3=sqrt(r30*r30+uni(&g)*(r31*r31-r30*r30));
            double rq=sqrt(q[1]*q[1]+q[2]*q[2]), cs_= rq>0? q[1]/rq:1, sn= rq>0? q[2]/rq:0;       /* rotation about the first axis that brings q into the plane z = 0 */
            double y2=q2[1]*cs_+q2[2]*sn, z2=-q2[1]*sn+q2[2]*cs_, y3=r3*cs_, z3=-r3*sn;
            Val v; eval(q[0],rq,q2[0],y2,z2,x3,y3,z3,&v);
            double Ah=2*PI/3+v.P+v.cap2-fmax(v.J0m,v.Jqm)+v.l1+v.l2+v.sl2-fmax(v.J0p,v.Jqp), Lh=v.cap-v.J0-v.Jq-v.J2+v.T0q+v.T02, Lp=Lh>0?Lh:0;
            sAh+=Ah; sAh2+=Ah*Ah; sLh+=Lh; sLh2+=Lh*Lh; if(Ah<mnAh) mnAh=Ah; if(Ah>mxAh) mxAh=Ah; if(Lp<mnLp) mnLp=Lp; if(Lp>mxLp) mxLp=Lp;
            int dom= q[0]*q[0]+q[1]*q[1]+q[2]*q[2]<=1 && inF2(q[0],rq,q2[0],y2,z2) && inF3(q[0],rq,q2[0],y2,z2,x3,y3,z3);
            if(dom){ nd++; double ph=gain(v.A3,v.L3); sphi+=ph; sphi2+=ph*ph; sA3+=v.A3; sL3+=v.L3; if(Ah-v.A3<d2a) d2a=Ah-v.A3; if(v.L3-Lp<d2l) d2l=v.L3-Lp; } }
        double ph=(double)nd/ns, se1=sqrt(ph*(1-ph)/ns)+1.0/ns;
        if(p>ph+4.5*se1) bad[0]++;
        if(nd && (d2a<-tol || d2l<-tol)) bad[1]++;
        if(nd){ if(d2a<w[0]) w[0]=d2a; if(d2l<w[1]) w[1]=d2l; }
        if(mnAh<Alo-tol || mxAh>Ahi+tol || mnLp<L0-tol || mxLp>L1+tol) bad[2]++;
        if(mnAh-Alo<w[2]) w[2]=mnAh-Alo; if(Ahi-mxAh<w[3]) w[3]=Ahi-mxAh; if(mnLp-L0<w[4]) w[4]=mnLp-L0; if(L1-mxLp<w[5]) w[5]=L1-mxLp;
        double mA=sAh/ns, seA=sqrt(fmax(0,sAh2/ns-mA*mA)/ns), mL=sLh/ns, seL=sqrt(fmax(0,sLh2/ns-mL*mL)/ns);
        if(mA>Abar+4.5*seA+tol || mL<Lbar-4.5*seL-tol) bad[3]++;
        if(Abar-mA<w[6]) w[6]=Abar-mA; if(mL-Lbar<w[7]) w[7]=mL-Lbar;
        double m5=sphi/ns, se5=sqrt(fmax(0,sphi2/ns-m5*m5)/ns);
        if(m5-val< -4.5*se5-2e-3*m5-1e-7) bad[4]++;
        sp+=p; sph+=ph; if(val>0) npos++;
        if(nd){ sb+=val/ph; st+=sphi/nd; }
        if(p>0 && nd>=20){ ncs++; cs[0]+=L0; cs[1]+=mnLp; cs[2]+=Lbar; cs[3]+=mL; cs[4]+=L1; cs[5]+=mxLp; cs[6]+=sL3/nd; cs[7]+=Alo; cs[8]+=mnAh; cs[9]+=Abar; cs[10]+=mA; cs[11]+=Ahi; cs[12]+=mxAh; cs[13]+=sA3/nd; cs[14]+=r[14]; } }
    printf("cells %d (grid %d %d %d), points per cell %d, lines without a hit %d, cells with a positive bound %d\n",nc,N,N3x,N3r,ns,nohit,npos);
    printf("(1) p above the sampled share: %d cells; mean p %.4f, mean sampled share %.4f\n",bad[0],sp/nc,sph/nc);
    printf("(2) A3 > A^ or L3 < L+ at a domain point: %d cells; least A^ - A3 %.5f, least L3 - L+ %.5f\n",bad[1],w[0],w[1]);
    printf("(3) range of A^ or of L+ broken: %d cells; least slack: A_lo %.5f, A_hi %.5f, l0 %.5f, l1 %.5f\n",bad[2],w[2],w[3],w[4],w[5]);
    printf("(4) mean of A^ above Abar or mean of L^ below Lbar: %d cells; least slack: Abar %.5f, Lbar %.5f\n",bad[3],w[6],w[7]);
    printf("(5) cell value above the sampled integral: %d cells\n",bad[4]);
    if(ncs){ for(int k=0;k<15;k++) cs[k]/=ncs;
        printf("means over %d cells.  L: l0 %.4f, sampled least L+ %.4f | Lbar %.4f, sampled mean L^ %.4f | l1 %.4f, sampled largest L+ %.4f | sampled mean L3 on the domain %.4f\n",ncs,cs[0],cs[1],cs[2],cs[3],cs[4],cs[5],cs[6]);
        printf("                    A: A_lo %.4f, sampled least A^ %.4f | Abar %.4f, sampled mean A^ %.4f | A_hi %.4f, sampled largest A^ %.4f | A~ %.4f, sampled mean A3 on the domain %.4f\n",cs[7],cs[8],cs[9],cs[10],cs[11],cs[12],cs[14],cs[13]); }
    printf("kept in these cells: bound / integral = %.4f\n",sb/st);
    int b=bad[0]||bad[1]||bad[2]||bad[3]||bad[4]; printf("%s\n",b?"CHECK FAILED":"all checks passed"); return b; }
