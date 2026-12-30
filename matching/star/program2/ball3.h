#pragma once
/* Volumes of two and three balls in R^3, enclosed in intervals (iv.h: rounding downward, upper ends by negation).

   lens(r1, r2, d)              = |B(x1, r1) n B(x2, r2)|,  |x1 x2| = d
   T3(r1, r2, r3, d12, d13, d23) = |B(x1, r1) n B(x2, r2) n B(x3, r3)|
   U3(...)                       = |B(x1, r1) u B(x2, r2) u B(x3, r3)|

   Mathematics (proofs in VOLUMES.md):
   (P) Power cells. pow_i(x) = |x - x_i|^2 - r_i^2. The set where pow_i is the largest of the powers is
       C_i = { (x - x_i).u_ij >= t_ij for the other j },  u_ij = (x_j - x_i)/d_ij,  t_ij = (d_ij^2 + r_i^2 - r_j^2)/(2 d_ij).
       The intersection of the balls is the union of the sets B_i n C_i, which overlap in sets of measure 0.
   (C) Two balls: B_i n C_i is a cap, |{|x| <= r, x.u >= t}| = pi (r - t)^2 (2r + t)/3 for -r <= t <= r,
       0 for t >= r, the ball for t <= -r.
   (W) Three balls: B_i n C_i = {|x| <= r, x.u1 >= t1, x.u2 >= t2} with angle(u1, u2) = th, the angle of the triangle
       at x_i. For |t1| < r, |t2| < r, 0 < th < pi, by the divergence theorem for the field x/3,
           W = ( r^3 Om - t1 S1 - t2 S2 )/3,
       Om = area on the unit sphere of the two caps with angular radii al_k = acos(t_k/r) and centres th apart,
          = 2 (pi - eta) - 2 c1 ph1 - 2 c2 ph2   (Gauss-Bonnet),   c_k = t_k/r, s_k = (1 - c_k^2)^(1/2),
            eta = acos( (cos th - c1 c2)/(s1 s2) ),  ph1 = acos( (c2 - c1 cos th)/(s1 sin th) ),  ph2 likewise,
       S1 = area of the face in the plane x.u1 = t1: {s^2 + z^2 <= r^2 - t1^2, s >= m1}, m1 = (t2 - t1 cos th)/sin th,
       S2 likewise. With every argument of acos cut to [-1, 1] the formulas hold in all positions of the two planes
       (crossing inside the ball or not).
   Every routine below returns an interval that contains the true value for all inputs in the given intervals.
   Where a formula cannot be evaluated (a denominator interval contains 0), simple bounds are used instead. */
#include "iv.h"
static inline I imin_i(I a,I b){ I r={fmin(a.lo,b.lo),fmin(a.hi,b.hi)}; return r; }
static inline I icut(I a,I b){ /* intersection of two enclosures of the same number */ I r={fmax(a.lo,b.lo),fmin(a.hi,b.hi)}; if(r.lo>r.hi){ iv_fail=1; r=ihull(a,b); } return r; }
static const I IZERO={0.0,0.0};
static __thread long b3_incons=0;   /* two enclosures of one number that do not meet: must stay 0 */
static inline I b3_meet(I a,I b){ I r={fmax(a.lo,b.lo),fmin(a.hi,b.hi)}; if(r.lo>r.hi){ b3_incons++; r=ihull(a,b); } return r; }
/* ball of radius r */
static inline I b3_ball(I r){ if(r.hi<=0) return IZERO; if(r.lo<0) r.lo=0; return idiv(iscale(imul(IPI,imul(r,isqr(r))),4.0),ip(3.0)); }
/* cap {|x| <= r, x.u >= t}: point version for exact doubles, then intervals by monotonicity (up in r, down in t) */
static I b3_cap_pt(double r,double t){
    if(r<=0||t>=r) return IZERO; if(t<=-r) return b3_ball(ip(r));
    I R=ip(r), Tt=ip(t); I v=idiv(imul(IPI,imul(isqr(isub(R,Tt)),iadd(iscale(R,2.0),Tt))),ip(3.0)); if(v.lo<0) v.lo=0; return v; }
static inline I b3_cap(I r,I t){ I a=b3_cap_pt(r.lo,t.hi), b=b3_cap_pt(r.hi,t.lo); I v={a.lo,b.hi}; return v; }
/* lens of two balls: cap of ball 1 beyond the radical plane plus cap of ball 2; up in r1, r2, down in d */
static I b3_lens_pt(double r1,double r2,double d){
    if(r1<=0||r2<=0) return IZERO;
    if(d<=0){ return b3_ball(ip(fmin(r1,r2))); }
    I D=ip(d), A=isqr(ip(r1)), B=isqr(ip(r2)), D2=isqr(D), den=iscale(D,2.0);
    I t1=idiv(iadd(D2,isub(A,B)),den), t2=idiv(iadd(D2,isub(B,A)),den);
    I v=iadd(b3_cap(ip(r1),t1), b3_cap(ip(r2),t2));
    I mx=b3_ball(ip(fmin(r1,r2))); if(v.hi>mx.hi) v.hi=mx.hi; if(v.lo>v.hi) v.lo=v.hi; return v; }
static inline I b3_lens(I r1,I r2,I d){ double dl=d.lo<0?0:d.lo; I a=b3_lens_pt(r1.lo,r2.lo,d.hi), b=b3_lens_pt(r1.hi,r2.hi,dl); I v={a.lo,b.hi}; return v; }
/* planar segment {s^2 + z^2 <= R2, s >= m}: up in R2, down in m */
static I b3_seg_pt(double R2,double m){
    if(R2<=0) return IZERO;
    I Q=ip(R2), M=ip(m), w=isub(Q,isqr(M));
    if(w.hi<=0){ if(m>0) return IZERO; return imul(IPI,Q); }
    if(w.lo<0) w.lo=0;
    I R=isqrt(Q); I v=isub(imul(Q,iacos(idiv(M,R))), imul(M,isqrt(w)));
    I full=imul(IPI,Q); if(v.lo<0) v.lo=0; if(v.hi>full.hi) v.hi=full.hi; return v; }
static inline I b3_seg(I R2,I m){ I a=b3_seg_pt(R2.lo,m.hi), b=b3_seg_pt(R2.hi,m.lo); I v={a.lo,b.hi}; return v; }
/* One power cell of three balls: the ball |x| <= r cut by x.u1 >= t1 and x.u2 >= t2 (cos ct and sin st of the angle).
   Om = area on the unit sphere of {w.u1 >= t1/r, w.u2 >= t2/r};  F1 = area of the face in the plane x.u1 = t1,
   F2 likewise;  A1 = area of the sphere |x| = r in x.u1 >= t1 (a cap), A2 likewise.
   All are enclosures for all inputs in the given intervals. */
typedef struct { I Om, F1, F2, A1, A2, W; } B3Cell;
/* area of the sphere |x| = r in x.u >= t: 0 if t >= r, 4 pi r^2 if t <= -r, else 2 pi r (r - t).
   It goes up in r and down in t, so the ends come from two point values.
   (Version 1 cut a plain interval value of 2 pi r (r - t) with the upper end of 4 pi r^2 only; that was too
   narrow when t <= -r for part of the inputs. Found by b3_meet, corrected 27 Dec.) */
static I b3_caparea_pt(double r,double t){
    if(r<=0||t>=r) return IZERO; I R=ip(r);
    if(t<=-r) return iscale(imul(IPI,isqr(R)),4.0);
    I v=iscale(imul(IPI,imul(R,isub(R,ip(t)))),2.0); if(v.lo<0) v.lo=0; return v; }
static inline I b3_caparea(I r,I t){ I a=b3_caparea_pt(r.lo,t.hi), b=b3_caparea_pt(r.hi,t.lo); I v={a.lo,b.hi}; return v; }
static B3Cell b3_cell(I r,I t1,I t2,I ct,I st){
    B3Cell c; I r2=isqr(r), fourpi=iscale(IPI,4.0);
    c.A1=b3_caparea(r,t1); c.A2=b3_caparea(r,t2);
    I R1=isub(r2,isqr(t1)), R2=isub(r2,isqr(t2)); if(R1.lo<0) R1.lo=0; if(R1.hi<0) R1.hi=0; if(R2.lo<0) R2.lo=0; if(R2.hi<0) R2.hi=0;
    I d1=imul(IPI,R1), d2=imul(IPI,R2);                        /* whole discs */
    /* simple bounds */
    I a1=idiv(c.A1,r2), a2=idiv(c.A2,r2);                       /* cap areas on the unit sphere */
    I om; om.hi=fmin(a1.hi,a2.hi); om.lo=a1.lo+a2.lo-fourpi.hi; if(om.lo<0) om.lo=0; if(om.lo>om.hi) om.lo=om.hi;
    I f1={0,d1.hi}, f2={0,d2.hi};
    I c1=b3_cap(r,t1), c2=b3_cap(r,t2), bl=b3_ball(r);
    I w; w.hi=fmin(c1.hi,c2.hi); w.lo=c1.lo+c2.lo-bl.hi; if(w.lo<0) w.lo=0; if(w.lo>w.hi) w.lo=w.hi;
    int sf=iv_fail; iv_fail=0;
    if(st.lo>0 && r.lo>0){
        I m1=idiv(isub(t2,imul(t1,ct)),st), m2=idiv(isub(t1,imul(t2,ct)),st);
        if(!iv_fail){ I s1=b3_seg(R1,m1), s2=b3_seg(R2,m2);
            f1=b3_meet(f1,s1); f2=b3_meet(f2,s2); }
        iv_fail=0;
        I x1=idiv(t1,r), x2=idiv(t2,r); I q1=isub(ip(1.0),isqr(x1)), q2=isub(ip(1.0),isqr(x2));
        if(!iv_fail && q1.lo>0 && q2.lo>0){
            I s1=isqrt(q1), s2=isqrt(q2);
            I eta=iacos(idiv(isub(ct,imul(x1,x2)),imul(s1,s2)));
            I p1=iacos(idiv(isub(x2,imul(x1,ct)),imul(s1,st))), p2=iacos(idiv(isub(x1,imul(x2,ct)),imul(s2,st)));
            I o=iscale(isub(isub(isub(IPI,eta),imul(x1,p1)),imul(x2,p2)),2.0);
            if(!iv_fail) om=b3_meet(om,o); } }
    iv_fail=sf;
    c.Om=om; c.F1=f1; c.F2=f2;
    /* W = (r^3 Om - t1 F1 - t2 F2)/3, cut with the simple bounds */
    I v=idiv(isub(isub(imul(imul(r,r2),om),imul(t1,f1)),imul(t2,f2)),ip(3.0));
    w=b3_meet(w,v);
    c.W=w; return c; }
/* All of three balls at once. Input: radii r[0..2], sides d01, d02, d12 (intervals).
   T = common part, U = union, dUd[0..2] = dU/d(d01), dU/d(d02), dU/d(d12) at fixed radii,
   dUr[i] = dU/dr_i at fixed centres. Each output encloses the quantity for all inputs in the intervals. */
typedef struct { I T, U, dUd[3], dUr[3]; } B3All;
static B3All b3_all(const I r[3],I d01,I d02,I d12){
    B3All o; I d[3][3]; d[0][1]=d[1][0]=d01; d[0][2]=d[2][0]=d02; d[1][2]=d[2][1]=d12;
    I l01=b3_lens(r[0],r[1],d01), l02=b3_lens(r[0],r[2],d02), l12=b3_lens(r[1],r[2],d12);
    I b0=b3_ball(r[0]), b1=b3_ball(r[1]), b2=b3_ball(r[2]);
    I simple; simple.hi=fmin(l01.hi,fmin(l02.hi,l12.hi)); simple.lo=0;
    { double lo=l01.lo+l02.lo-b0.hi; if(lo>simple.lo) simple.lo=lo; lo=l01.lo+l12.lo-b1.hi; if(lo>simple.lo) simple.lo=lo; lo=l02.lo+l12.lo-b2.hi; if(lo>simple.lo) simple.lo=lo; }
    if(simple.lo>simple.hi) simple.lo=simple.hi;
    int sf=iv_fail; iv_fail=0; int okgeo=1;
    if(d01.lo<=0||d02.lo<=0||d12.lo<=0) okgeo=0;
    I twoA=IZERO;
    if(okgeo){ I h=imul(imul(iadd(iadd(d01,d02),d12), isub(iadd(d01,d02),d12)), imul(isub(iadd(d01,d12),d02), isub(iadd(d02,d12),d01)));
        if(h.hi<=0) okgeo=0; else { if(h.lo<0) h.lo=0; twoA=iscale(isqrt(h),0.5); } }
    I fourpi=iscale(IPI,4.0); I tot=IZERO; I F[3][3]; I R2[3][3]; int haveF[3][3]={{0}};
    for(int i=0;i<3;i++){ int j=(i+1)%3, k=(i+2)%3;
        I ri2=isqr(r[i]); I full=imul(fourpi,ri2);
        if(!okgeo){ o.dUr[i].lo=0; o.dUr[i].hi=full.hi; continue; }
        I dj=d[i][j], dk=d[i][k];
        I tj=idiv(iadd(isqr(dj),isub(ri2,isqr(r[j]))),iscale(dj,2.0)), tk=idiv(iadd(isqr(dk),isub(ri2,isqr(r[k]))),iscale(dk,2.0));
        I den=imul(dj,dk); I ct=idiv(isub(iadd(isqr(dj),isqr(dk)),isqr(d[j][k])),iscale(den,2.0)), st=idiv(twoA,den);
        if(ct.lo<-1) ct.lo=-1; if(ct.hi>1) ct.hi=1; if(st.hi>1) st.hi=1; if(st.lo<0) st.lo=0;
        B3Cell c=b3_cell(r[i],tj,tk,ct,st);
        tot=iadd(tot,c.W);
        F[i][j]=c.F1; F[i][k]=c.F2; haveF[i][j]=haveF[i][k]=1;
        I q=isub(ri2,isqr(tj)); if(q.lo<0) q.lo=0; if(q.hi<0) q.hi=0; R2[i][j]=q; q=isub(ri2,isqr(tk)); if(q.lo<0) q.lo=0; if(q.hi<0) q.hi=0; R2[i][k]=q;
        /* free area of sphere i */
        I fr=iadd(isub(isub(full,c.A1),c.A2),imul(ri2,c.Om)); if(fr.lo<0) fr.lo=0; if(fr.hi>full.hi) fr.hi=full.hi; if(fr.lo>fr.hi) fr.lo=fr.hi;
        o.dUr[i]=fr; }
    I T=simple;
    if(okgeo && !iv_fail) T=b3_meet(T,tot);
    o.T=T; o.U=iadd(isub(iadd(iadd(b0,b1),b2),iadd(iadd(l01,l02),l12)),T);
    /* dU/d(d_ij) = pi R_ij^2 - F_ij, between 0 and pi R_ij^2; R_ij^2 = r_i^2 - t_ij^2 = r_j^2 - t_ji^2 */
    static const int PA[3][2]={{0,1},{0,2},{1,2}};
    for(int e=0;e<3;e++){ int i=PA[e][0], j=PA[e][1]; I mn=imin_i(isqr(r[i]),isqr(r[j])); I up=imul(IPI,mn);
        if(!okgeo || iv_fail){ o.dUd[e].lo=0; o.dUd[e].hi=up.hi; continue; }
        I Rq=b3_meet(R2[i][j],R2[j][i]);
        I disc=imul(IPI,Rq);
        I f=b3_meet(F[i][j],F[j][i]);
        I v=isub(disc,f); if(v.lo<0) v.lo=0; if(v.hi>disc.hi) v.hi=disc.hi; if(v.hi<0) v.hi=0; if(v.lo>v.hi) v.lo=v.hi;
        o.dUd[e]=v; }
    iv_fail=sf; (void)haveF; return o; }
static inline I b3_T3(I r1,I r2,I r3,I d12,I d13,I d23){ I r[3]={r1,r2,r3}; if(r1.hi<=0||r2.hi<=0||r3.hi<=0) return IZERO; return b3_all(r,d12,d13,d23).T; }
static inline I b3_U3(I r1,I r2,I r3,I d12,I d13,I d23){ I r[3]={r1,r2,r3}; return b3_all(r,d12,d13,d23).U; }
