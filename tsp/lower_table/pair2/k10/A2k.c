/* A2k.c -- A2.c with a checkpoint: the cells are done in blocks, the cell values are kept in a file, and the final sum is the same
   sum over the cells in the same order as in A2.c (so the result is the same double).  usage: A2k TABLE m CKPT
   CKPT.txt: a head line and one line per finished block; CKPT.bin: the values of the cells.
   A2.c -- lower bound of  2 sum_c pi_c f_c - Pair(f)  (program A of the note on the lower bound for the 3D tour constant; second writer).
   usage: A2 TABLE m        cells of width 1/(20 m) in s
   Own choices where the note leaves one:
   - V^lo of a region in a cell by a centred form: V(mid) - (w/2) max(D^hi, -D^lo, 0), D an enclosure of V' over the cell;
   - in a cell, Phi(s) <= sum over the pairs of classes (c0, cy) of P^lo(c0, cy) (f_c0 + f_cy - s)_+ for every s of the cell (monotone
     coupling with the means V^lo), and the right side is integrated against 2 pi s^2 exactly (not bounded by its value at s_0);
   - only upper bounds of probabilities are needed for Pair (all terms >= 0), only lower bounds for pi_c (all f_c > 0, tested).
   A cell is (j/M, (j+1)/M], M = 20 m; all critical numbers rho_k, |rho_a - rho_b|, rho_a + rho_b are multiples of 1/20, so none is
   inside a cell.  The shell of the point y in the cell is sigma((j+1)/M). */
#include "ivl.h"
#include "tab.h"
#include <omp.h>
static iv OM;                                   /* 4 pi / 3 */
static iv ball(long R,long M){ iv r=iv_rat(R,M); return iv_mul(OM,iv_mul(r,iv_sqr(r))); }
/* I(a,b) at the midpoint of cell j and an enclosure of dI/ds over the cell; Ra, Rb in units 1/M (0 = empty ball, -1 = whole space) */
static void lensI(long Ra,long Rb,long j,long M,iv* I,iv* D){ *D=iv_pt(0.0);
    if(Ra==0 || Rb==0){ *I=iv_pt(0.0); return; }
    if(Ra<0 && Rb<0){ fprintf(stderr,"lensI: whole space twice\n"); exit(3); }
    if(Ra<0){ *I=ball(Rb,M); return; } if(Rb<0){ *I=ball(Ra,M); return; }
    long df= Ra>Rb? Ra-Rb : Rb-Ra;
    if(j>=Ra+Rb){ *I=iv_pt(0.0); return; }
    if(j+1<=df){ *I=ball(Ra<Rb? Ra:Rb,M); return; }
    iv s=iv_rat(2*j+1,2*M), S=iv_mk(iv_rat(j,M).lo,iv_rat(j+1,M).hi), r1=iv_rat(Ra,M), r2=iv_rat(Rb,M);
    if(Ra==Rb){ /* pi (2r - s)^2 (s + 4r)/12 ;  h^2 = r^2 - s^2/4 */
        iv t=iv_sub(iv_scale(r1,2.0),s); *I=iv_div(iv_mul(IV_PI,iv_mul(iv_sqr(t),iv_add(s,iv_scale(r1,4.0)))),iv_int(12));
        iv h2=iv_sub(iv_sqr(r1),iv_scale(iv_sqr(S),0.25)); if(h2.lo<0) h2.lo=0; *D=iv_neg(iv_mul(IV_PI,h2)); return; }
    if(j<1){ fprintf(stderr,"lensI: lens with different radii in the first cell\n"); exit(3); }
    iv sum=iv_add(r1,r2), t=iv_sub(sum,s), dd=iv_sub(r1,r2);
    iv q=iv_sub(iv_add(iv_sqr(s),iv_scale(iv_mul(s,sum),2.0)),iv_scale(iv_sqr(dd),3.0));
    *I=iv_div(iv_mul(IV_PI,iv_mul(iv_sqr(t),q)),iv_scale(s,12.0)); if(I->lo<0) I->lo=0;
    iv x=iv_div(iv_add(iv_sqr(S),iv_sub(iv_sqr(r1),iv_sqr(r2))),iv_scale(S,2.0)); iv h2=iv_sub(iv_sqr(r1),iv_sqr(x)); if(h2.lo<0) h2.lo=0; if(h2.hi<0) h2.hi=0;
    *D=iv_neg(iv_mul(IV_PI,h2)); }
int main(int argc,char** argv){ if(argc<3){ fprintf(stderr,"usage: A2 TABLE m\n"); return 2; }
    fesetround(FE_UPWARD); if(!iv_check()){ printf("NO BOUND: rounding\n"); return 1; }
    read_table(argv[1]); long m=atol(argv[2]); if(m<1) return 2; long M=20*m; int DIAG= getenv("DIAG")!=NULL;
    for(int i=0;i<NCL;i++) if(FT1000[i]<=0){ printf("NO BOUND: an entry of the table is not positive (this program needs f > 0)\n"); return 1; }
    OM=iv_div(iv_scale(IV_PI,4.0),iv_int(3));
    static int INSN[NCMAX][KMAX+2][4]; for(int c=0;c<NCL;c++) for(int s=1;s<=K+1;s++){ INSN[c][s][0]=c; for(int n=1;n<4;n++) INSN[c][s][n]=INS[INSN[c][s][n-1]][s]; }
    /* ---- pi_c from below: shells k = 1..K with independent Poisson counts */
    double pil[NCMAX], piu[NCMAX], nw[NCMAX], nwu[NCMAX]; for(int c=0;c<NCL;c++){ pil[c]=0; piu[c]=0; } pil[TOPC]=1; piu[TOPC]=1;
    for(int k=1;k<=K;k++){ long R1=(long)RHO20[k], R0=(long)RHO20[k-1]; iv v=iv_div(iv_mul(OM,iv_int(R1*R1*R1-R0*R0*R0)),iv_int(8000));
        iv e=iv_exp(iv_neg(v)); iv p[4]; p[0]=e; p[1]=iv_mul(v,e); p[2]=iv_scale(iv_mul(iv_sqr(v),e),0.5); p[3]=iv_sub(iv_pt(1.0),iv_add(p[0],iv_add(p[1],p[2]))); if(p[3].lo<0) p[3].lo=0;
        for(int c=0;c<NCL;c++){ nw[c]=0; nwu[c]=0; }
        for(int c=0;c<NCL;c++) for(int n=0;n<4;n++){ int d=INSN[c][k][n]; nw[d]=dn_add(nw[d],dn_mul(pil[c],p[n].lo)); nwu[d]=up_add(nwu[d],up_mul(piu[c],p[n].hi)); }
        for(int c=0;c<NCL;c++){ pil[c]=nw[c]; piu[c]=nwu[c]; } }
    double sl=0, su=0, pfl=0, pfu=0; for(int c=0;c<NCL;c++){ sl=dn_add(sl,pil[c]); su=up_add(su,piu[c]); iv f=iv_rat(FT1000[c],1000); pfl=dn_add(pfl,dn_mul(pil[c],f.lo)); pfu=up_add(pfu,up_mul(piu[c],f.hi)); }
    printf("table %s: K=%d, %d classes, F=%d/1000, monotone\n",argv[1],K,NCL,FMAX1000);
    printf("sum of pi_c in [%.15f, %.15f];  sum pi_c f_c in [%.12f, %.12f]\n",sl,su,pfl,pfu);
    /* ---- Pair from above */
    long J=(2L*FMAX1000*M+999)/1000;                         /* cells j = 0..J-1 cover (0, 2F] */
    double* cellv=malloc(sizeof(double)*J); double* celld=calloc(J,sizeof(double)); int badr=0; long NS=(long)NCL*NCL;
    /* checkpoint */
    if(argc<4){ fprintf(stderr,"usage: A2k TABLE m CKPT\n"); return 2; }
    long BS=1000, NB=(J+BS-1)/BS; char* done=calloc(NB,1); char fn1[600], fn2[600], head[200]; snprintf(fn1,600,"%s.txt",argv[3]); snprintf(fn2,600,"%s.bin",argv[3]);
    unsigned long long th=1469598103934665603ULL; for(int k=0;k<=K;k++){ th^=(unsigned long long)RHO20[k]; th*=1099511628211ULL; } for(int c=0;c<NCL;c++){ th^=(unsigned long long)FT1000[c]; th*=1099511628211ULL; }
    snprintf(head,200,"A2k-1 K=%d M=%ld J=%ld BS=%ld table=%016llx",K,M,J,BS,th);
    FILE* ft=fopen(fn1,"r"); long nread=0;
    if(ft){ char line[300]; if(!fgets(line,300,ft)){ fclose(ft); ft=NULL; } else { line[strcspn(line,"\n")]=0; if(strcmp(line,head)){ printf("checkpoint %s belongs to another run (%s): stop\n",fn1,line); return 1; }
            FILE* fb=fopen(fn2,"rb"); if(!fb){ printf("checkpoint without the file of values: stop\n"); return 1; }
            long bb; char hx[64]; while(fgets(line,300,ft)){ if(sscanf(line,"block %ld %63s",&bb,hx)!=2 || bb<0 || bb>=NB || line[strlen(line)-1]!='\n') continue;
                long j0=bb*BS, j1= j0+BS<J? j0+BS:J; if(fseek(fb,j0*(long)sizeof(double),SEEK_SET) || fread(cellv+j0,sizeof(double),j1-j0,fb)!=(size_t)(j1-j0)) continue;
                double sm=0; for(long j=j0;j<j1;j++) sm=up_add(sm,cellv[j]); if(sm!=strtod(hx,NULL)){ printf("checkpoint: block %ld does not match its sum: it is done again\n",bb); continue; }
                if(!done[bb]){ done[bb]=1; nread++; } }
            fclose(fb); fclose(ft); } }
    if(!nread){ ft=fopen(fn1,"w"); fprintf(ft,"%s\n",head); fclose(ft); FILE* fb=fopen(fn2,"wb"); fclose(fb); }
    printf("checkpoint %s: %ld of %ld blocks read\n",argv[3],nread,NB); fflush(stdout);
    for(long bq=0;bq<NB;bq++){ if(done[bq]) continue; long jb0=bq*BS, jb1= jb0+BS<J? jb0+BS:J;
    #pragma omp parallel
    { fesetround(FE_UPWARD); double* P=malloc(sizeof(double)*NS); double* Q=malloc(sizeof(double)*NS); double* Pb=malloc(sizeof(double)*(2*FMAX1000+1));
      double* P2=malloc(sizeof(double)*NS); double* Q2=malloc(sizeof(double)*NS);
      #pragma omp for schedule(dynamic,16)
      for(long j=jb0;j<jb1;j++){ int sig=K+1; for(int k=K;k>=1;k--) if(j+1<=(long)RHO20[k]*m) sig=k;
        static __thread iv I[KMAX+2][KMAX+2], D[KMAX+2][KMAX+2];
        for(int a=0;a<=K+1;a++) for(int b=0;b<=K+1;b++){ if(a==K+1 && b==K+1) continue; lensI(a==K+1? -1 : (long)RHO20[a]*m, b==K+1? -1 : (long)RHO20[b]*m, j,M,&I[a][b],&D[a][b]); }
        for(long i=0;i<NS;i++){ P[i]=0; if(DIAG) P2[i]=0; } int c0=INS[TOPC][sig]; P[(long)c0*NCL+c0]=1; if(DIAG) P2[(long)c0*NCL+c0]=1;
        double hw=up_div(1.0,(double)(2*M));
        for(int a=1;a<=K+1;a++) for(int b=1;b<=K+1;b++){ if(a==K+1 && b==K+1) continue;
            iv Vm=iv_add(iv_sub(iv_sub(I[a][b],I[a-1][b]),I[a][b-1]),I[a-1][b-1]), Dv=iv_add(iv_sub(iv_sub(D[a][b],D[a-1][b]),D[a][b-1]),D[a-1][b-1]);
            double dm=Dv.hi; if(-Dv.lo>dm) dm=-Dv.lo; if(dm<0) dm=0;
            double v=dn_add(Vm.lo,-up_mul(hw,dm)); if(!(v>0)) v=0;                       /* 0 <= v <= V_ab(s) for all s of the cell */
            iv E=iv_exp_pt(-v); double p[4]; p[0]=E.hi; p[1]=up_mul(v,E.hi); p[2]=up_mul(up_mul(v,v),up_mul(0.5,E.hi));
            double low=dn_mul(E.lo,dn_add(dn_add(1.0,v),dn_mul(0.5,dn_mul(v,v)))); p[3]=up_add(1.0,-low); if(p[3]<0) p[3]=0; if(p[0]>1) p[0]=1;
            for(long i=0;i<NS;i++) Q[i]=0;
            for(int x=0;x<NCL;x++) for(int y=0;y<NCL;y++){ double w=P[(long)x*NCL+y]; if(w==0) continue;
                for(int n=0;n<4;n++){ long t=(long)INSN[x][a][n]*NCL+INSN[y][b][n]; Q[t]=up_add(Q[t],up_mul(w,p[n])); } }
            { double* t=P; P=Q; Q=t; }
            if(DIAG){ double vm=0.5*(Vm.lo+Vm.hi); if(vm<0) vm=0; double e=exp(-vm), q[4]={e,vm*e,0.5*vm*vm*e,0}; q[3]=1-q[0]-q[1]-q[2]; if(q[3]<0) q[3]=0;
                for(long i=0;i<NS;i++) Q2[i]=0;
                for(int x=0;x<NCL;x++) for(int y=0;y<NCL;y++){ double w=P2[(long)x*NCL+y]; if(w==0) continue; for(int n=0;n<4;n++) Q2[(long)INSN[x][a][n]*NCL+INSN[y][b][n]]+=w*q[n]; }
                { double* t=P2; P2=Q2; Q2=t; } } }
        /* integral of 2 pi s^2 (F - s)_+ over the cell, for every value F = f_c0 + f_cy, times the bound of its probability */
        for(int F=0;F<=2*FMAX1000;F++) Pb[F]=0;
        for(int x=0;x<NCL;x++) for(int y=0;y<NCL;y++){ int F=FT1000[x]+FT1000[y]; Pb[F]=up_add(Pb[F],P[(long)x*NCL+y]); }
        iv s0=iv_rat(j,M), s1=iv_rat(j+1,M); double tot=0, totd=0;
        for(int F=0;F<=2*FMAX1000;F++){ if(Pb[F]==0) continue; if((long)F*M<=1000*j) continue;                 /* F <= s_0: nothing */
            iv Fv=iv_rat(F,1000), e= ((long)F*M<1000*(j+1))? Fv : s1;
            iv e3=iv_mul(e,iv_sqr(e)), a3=iv_mul(s0,iv_sqr(s0)), e4=iv_sqr(iv_sqr(e)), a4=iv_sqr(iv_sqr(s0));
            iv W=iv_mul(iv_scale(IV_PI,2.0),iv_sub(iv_div(iv_mul(Fv,iv_sub(e3,a3)),iv_int(3)),iv_scale(iv_sub(e4,a4),0.25)));
            if(W.hi<0) W.hi=0; tot=up_add(tot,up_mul(Pb[F],W.hi)); }
        if(DIAG){ for(int x=0;x<NCL;x++) for(int y=0;y<NCL;y++){ double w=P2[(long)x*NCL+y]; if(w==0) continue; double Fv=(FT1000[x]+FT1000[y])/1000.0, a=(double)j/M, b=(double)(j+1)/M; if(Fv<=a) continue; double e= Fv<b? Fv:b;
                totd+=w*2*M_PI*(Fv*(e*e*e-a*a*a)/3-(e*e*e*e-a*a*a*a)/4); } celld[j]=totd; }
        cellv[j]=tot; }
      if(!iv_check()){
          #pragma omp atomic
          badr++; }
      free(P); free(Q); free(Pb); free(P2); free(Q2); }
    if(badr || !iv_check()){ printf("NO BOUND: rounding\n"); return 1; }
    { double sm=0; for(long j=jb0;j<jb1;j++){ if(!(cellv[j]>=0) || !isfinite(cellv[j])){ printf("NO BOUND: bad cell\n"); return 1; } sm=up_add(sm,cellv[j]); }
      FILE* fb=fopen(fn2,"r+b"); if(!fb || fseek(fb,jb0*(long)sizeof(double),SEEK_SET) || fwrite(cellv+jb0,sizeof(double),jb1-jb0,fb)!=(size_t)(jb1-jb0)){ printf("cannot write the checkpoint\n"); return 1; } fclose(fb);
      FILE* fa=fopen(fn1,"a"); fprintf(fa,"block %ld %a\n",bq,sm); fclose(fa); done[bq]=1; }
    }
    double pair=0, paird=0; for(long j=0;j<J;j++){ if(!(cellv[j]>=0) || !isfinite(cellv[j])){ printf("NO BOUND: bad cell\n"); return 1; } pair=up_add(pair,cellv[j]); paird+=celld[j]; }
    if(badr || !iv_check()){ printf("NO BOUND: rounding\n"); return 1; }
    double alo=dn_add(dn_mul(2.0,pfl),-pair);
    printf("cells: %ld of width 1/%ld\n",J,M);
    printf("2 sum pi_c f_c >= %.12f\n",dn_mul(2.0,pfl));
    printf("Pair(f) <= %.12f\n",pair);
    if(DIAG) printf("float value of Pair with the means at the cell midpoints (no bound): %.12f; loss of the cells %.3e\n",paird,pair-paird);
    printf("A2: 2 sum pi_c f_c - Pair(f) >= %.12f  (%a)\n",alo,alo);
    return 0; }
