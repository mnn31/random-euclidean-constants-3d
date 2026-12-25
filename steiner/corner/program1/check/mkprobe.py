# Adds a probe to a copy of rej3s.c (or of one of its wrong versions): for the blocks named in the file PROBE_FILE
# it calls the program's own evalbox and gunit at single points (thin box, cell centre; run with REJ_THIN=1) and
# prints the three class values, the gain bound and the table weight. Everything else is the program's own code.
# usage: mkprobe.py src out
import sys
s=open(sys.argv[1]).read()
a="    act_init(); if(getenv(\"REJ_NOT\")) USET=0;\n"
b=a+"""    typedef struct { int id,fr,bx,br,kt,kp; double r; } Pr; Pr*PR=malloc(1000000*sizeof(Pr)); int NPR=0;
    { FILE*pf=fopen(getenv("PROBE_FILE"),"r"); int id,c,fr,kind,bx,br,kk; double rr;
      while(pf && fscanf(pf,"%d %d %d %d %d %d %d %lf",&id,&c,&fr,&kind,&bx,&br,&kk,&rr)==8) PR[NPR++]=(Pr){id,fr,bx,br,kk/NT,kk%NT,rr}; }
"""
assert s.count(a)==1; s=s.replace(a,b)
a="        double tot[3]={0,0,0};\n"
b="""        for(int pi=0;pi<NPR;pi++) if(PR[pi].bx==BX[i] && PR[pi].br==BR[i]){ int fr=PR[pi].fr,kt=PR[pi].kt,kp=PR[pi].kp; double rq=PR[pi].r, Ph[3];
            evalbox(&c,fr,ip(rq),CT[kt],ST[kt],CP[kp],rq,CT[kt],ST[kt],CP[kp],0.0,0.0,7,Ph);
            double gh=gunit(rq,CT[kt],ST[kt]), Om=Omega(c.F[fr].tab,gh);
            #pragma omp critical
            printf("PROBE %d %.17g %.17g %.17g %.17g %.17g\\n",PR[pi].id,Ph[0],Ph[1],Ph[2],gh,Om); }
        if(NPR){ r[0]=r[1]=r[2]=0; continue; }
        double tot[3]={0,0,0};
"""
assert s.count(a)==1; s=s.replace(a,b)
open(sys.argv[2],"w").write(s)
