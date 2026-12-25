# Writes deliberately wrong versions of ../cert/rej3s.c (one wrong role per version) for the test in CHECK1.md.
# usage: mutate.py src outdir
import sys
src=open(sys.argv[1]).read(); out=sys.argv[2]
P0="1,0,{0,1,2},&Ta,RMa}"; P1="1,1,{1,0,2},&Ta,RMa}"; P2="0,0,{0,2,1},&Tb,8}"; P3="0,0,{1,2,0},&Tb,8}"
M={
 "m00": ("frame v->a: distances to v and a swapped", [(P0,"1,0,{1,0,2},&Ta,RMa}")]),
 "m01": ("frame v->a: distances to a and b swapped", [(P0,"1,0,{0,2,1},&Ta,RMa}")]),
 "m02": ("frame a->v: distances to v and a swapped", [(P1,"1,1,{0,1,2},&Ta,RMa}")]),
 "m03": ("frame a->v: distances to a and b swapped", [(P1,"1,1,{1,2,0},&Ta,RMa}")]),
 "m04": ("frame v->b: distances to v and b swapped", [(P2,"0,0,{1,2,0},&Tb,8}")]),
 "m05": ("frame v->b: distances to v and a swapped", [(P2,"0,0,{2,0,1},&Tb,8}")]),
 "m06": ("frame b->v: distances to v and a swapped", [(P3,"0,0,{2,1,0},&Tb,8}")]),
 "m07": ("frame b->v: distances to v and b swapped", [(P3,"0,0,{0,2,1},&Tb,8}")]),
 "m08": ("frame a->v: third point placed as seen from v", [("c.t,isub(c.t,ca),ineg(sa),isqr(c.sig), c.ts,isub(c.ts,cas),ineg(sas),isqr(c.sigs)","c.t,ca,ineg(sa),ONE, c.ts,cas,ineg(sas),ONE")]),
 "m09": ("frame b->v: third point placed as seen from v", [("ONE,isub(ONE,c.x),c.rho,isqr(c.sig), ONE,isub(ONE,ip(xs)),ip(rs),isqr(c.sigs)","ONE,c.x,c.rho,c.t2, ONE,ip(xs),ip(rs),isqr(c.ts)")]),
 "m10": ("frames v->b and b->v: gain table of the other unit", [(P2,"0,0,{0,2,1},&Ta,8}"),(P3,"0,0,{1,2,0},&Ta,8}")]),
 "m11": ("frames v->a and a->v: gain table of the other unit", [(P0,"1,0,{0,1,2},&Tb,RMa}"),(P1,"1,1,{1,0,2},&Tb,RMa}")]),
 "m12": ("OUT row at v placed in the frames with apex a and b", [("if(fr==0 || fr==2){","if(fr==1 || fr==3){"),("if(fr==0? rp.lo<1 : rp.lo<t.hi)","if(fr==1? rp.lo<1 : rp.lo<t.hi)")]),
 "m13": ("E3: OUT row at b placed in frame v->b", [("if(fr==3 && rp.lo<1){","if(fr==2 && rp.lo<1){")]),
 "m14": ("E2: OUT row at a placed in frame v->a", [("if(fr==1 && rp.lo<1){","if(fr==0 && rp.lo<1){")]),
 "m15": ("E3: IN rows taken in frames v->b and b->v", [("if(IN && (fr==0||fr==1)){","if(IN && (fr==2||fr==3)){")]),
}
for k,(desc,subs) in M.items():
    s=src
    for a,b in subs:
        assert s.count(a)==1,(k,a); s=s.replace(a,b)
    open("%s/%s.c"%(out,k),"w").write(s)
    print(k,"|",desc)
