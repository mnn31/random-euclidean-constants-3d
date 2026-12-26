# Adds a probe to a copy of rej3h.c: for the boxes named in the file PROBE_FILE it calls the program's own routines
# flags() and rowvals() and prints, for every row that is possible on the box: the flag "extra void for sure", the lower
# bound W of the void volume at the lower radius, the growth bound per unit of r, and the extra void X; (form 0) with the
# triple terms of the box itself, (form 1) with the triple terms of the enclosing box of twice the size.
# line of PROBE_FILE: id fr bx br r0 sr kt0 kt1 kp0 kp1        usage: mkprobe.py rej3h.c probe.c
import sys
s=open(sys.argv[1]).read()
a='    act_init(); if(getenv("REJ_NOT")) USET=0;\n'
b=a+"""    typedef struct { int id,fr,bx,br,kt0,kt1,kp0,kp1; double r0,sr; } Pr; Pr*PR=malloc(2000000*sizeof(Pr)); int NPR=0;
    { FILE*pf=fopen(getenv("PROBE_FILE"),"r"); Pr p;
      while(pf && NPR<2000000 && fscanf(pf,"%d %d %d %d %lf %lf %d %d %d %d",&p.id,&p.fr,&p.bx,&p.br,&p.r0,&p.sr,&p.kt0,&p.kt1,&p.kp0,&p.kp1)==10) PR[NPR++]=p; }
"""
assert s.count(a)==1; s=s.replace(a,b)
a="        double tot[3]={0,0,0};\n"
b="""        for(int pi=0;pi<NPR;pi++) if(PR[pi].bx==BX[i] && PR[pi].br==BR[i]){ Pr p=PR[pi]; double T[6]={0,0,0,0,0,0},T2[6]={0,0,0,0,0,0}; Rows R0,R1,RR; Fl F,FF;
            for(int lev=1;lev>=0;lev--){                       /* lev 1: the enclosing box; lev 0: the box */
                double r0=p.r0, sr=p.sr; int kt0=p.kt0,kt1=p.kt1,kp0=p.kp0,kp1=p.kp1;
                if(lev){ r0=p.r0-p.sr/2; if(r0<0) r0=0; sr=p.r0+1.5*p.sr-r0; int wt=kt1-kt0, wp=kp1-kp0; kt0-=wt/2; kt1+=wt/2; kp0-=wp/2; kp1+=wp/2;
                    if(kt0<0) kt0=0; if(kt1>NT) kt1=NT; if(kp0<0) kp0=0; if(kp1>NT) kp1=NT; }
                I rp,ct,st,cp; boxiv(r0,sr,kt0,kt1,kp0,kp1,&rp,&ct,&st,&cp); int ktc=(kt0+kt1)/2, kpc=(kp0+kp1)/2;
                double dth=up_div(up_mul(up_mul(IPI.hi,2.0),(double)(kt1-kt0)),3.0*NT), dph=up_div(up_mul(IPI.hi,(double)(kp1-kp0)),(double)NT);
                double eps=up_add(up_mul(dth,0.5),up_mul(up_mul(ST[ktc].hi,dph),0.5));
                if(lev){ flags(&c,p.fr,rp,ct,st,cp,&FF); rowvals(&c,p.fr,rp,ct,st,cp,rp.lo,CT[ktc],ST[ktc],CP[kpc],eps,sr,7,&FF,&RR,T2,1); }
                else { flags(&c,p.fr,rp,ct,st,cp,&F); rowvals(&c,p.fr,rp,ct,st,cp,rp.lo,CT[ktc],ST[ktc],CP[kpc],eps,sr,7,&F,&R0,T,1);
                       rowvals(&c,p.fr,rp,ct,st,cp,rp.lo,CT[ktc],ST[ktc],CP[kpc],eps,sr,7,&F,&R1,T2,0); } }
            #pragma omp critical
            { for(int k=0;k<NR;k++) if(F.poss[k]) printf("PROBE %d %d %d %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\\n",p.id,k,F.cut[k],R0.W[k],R0.KL[k],R0.X[k],R1.W[k],R1.KL[k],R0.g0[k],R0.g1[k],R0.c0[k]);
              printf("PROBE %d -1 0 0 0 0 0 0 0 0 0\\n",p.id); } }
        if(NPR){ r[0]=r[1]=r[2]=0; continue; }
        double tot[3]={0,0,0};
"""
assert s.count(a)==1; s=s.replace(a,b)
open(sys.argv[2],"w").write(s)
