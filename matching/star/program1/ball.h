/* ball.h : interval arithmetic with the rounding mode "upward" (a lower bound x is kept as an upper
   bound of -x), and volumes of unions and intersections of balls by slices.  sqrt is checked with fma;
   atan, cos and the cube root have their own enclosures: no library value is trusted.              */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <fenv.h>

typedef struct { double nl, h; } iv;                 /* the interval [-nl, h] */
static inline iv mk(double lo, double hi){ iv r; r.nl = -lo; r.h = hi; return r; }
static inline iv pt(double x){ return mk(x, x); }
static inline double lo(iv a){ return -a.nl; }
static inline double mx2(double a, double b){ return a > b ? a : b; }
static inline iv iadd(iv a, iv b){ iv r; r.nl = a.nl + b.nl; r.h = a.h + b.h; return r; }
static inline iv isub(iv a, iv b){ iv r; r.nl = a.nl + b.h; r.h = a.h + b.nl; return r; }
static inline iv ineg(iv a){ iv r; r.nl = a.h; r.h = a.nl; return r; }
static inline iv imul(iv a, iv b){
  double al = -a.nl, bl = -b.nl, nah = -a.h; iv r;
  double n1 = a.nl*bl, n2 = a.nl*b.h, n3 = a.h*b.nl, n4 = nah*b.h;
  double h1 = a.nl*b.nl, h2 = al*b.h, h3 = a.h*bl, h4 = a.h*b.h;
  r.nl = mx2(mx2(n1, n2), mx2(n3, n4)); r.h = mx2(mx2(h1, h2), mx2(h3, h4)); return r; }
static void die(const char *s){ fprintf(stderr, "FATAL: %s\n", s); exit(3); }
static inline iv iinv(iv b){ iv r; double bl = -b.nl;
  if (bl > 0){ r.nl = (-1.0)/b.h; r.h = 1.0/bl; return r; }
  if (b.h < 0){ r.nl = 1.0/(-b.h); r.h = (-1.0)/b.nl; return r; }
  die("division by an interval with 0"); return b; }
static inline iv idiv(iv a, iv b){ return imul(a, iinv(b)); }
static inline double sqrt_up(double x){ if (x <= 0) return 0; double r = sqrt(x);
  while (fma(r, r, -x) < 0) r = nextafter(r, INFINITY); return r; }
static inline double sqrt_dn(double x){ if (x <= 0) return 0; double r = sqrt(x);
  while (fma(r, r, -x) > 0) r = nextafter(r, 0.0); return r; }
static inline iv isqrt(iv a){ double l = lo(a); if (a.h < 0) die("sqrt of a negative interval");
  return mk(l > 0 ? sqrt_dn(l) : 0.0, sqrt_up(a.h)); }
static inline iv isqr(iv a){ double l = lo(a);
  if (l >= 0 || a.h <= 0) return imul(a, a);
  { double m = mx2(a.nl*a.nl, a.h*a.h); return mk(0.0, m); } }
static iv PI_, HALFPI_;
/* atan for 0 <= t <= 1: two half-angle steps, then the alternating series to y^27 */
static iv iatan01(iv t){
  iv one = pt(1), y, y2, s; int k;
  y = idiv(t, iadd(one, isqrt(iadd(one, imul(t, t)))));
  y = idiv(y, iadd(one, isqrt(iadd(one, imul(y, y)))));
  if (y.h > 0.2 || lo(y) < 0) die("atan argument");
  y2 = imul(y, y); s = pt(0);
  for (k = 13; k >= 0; k--){ iv c = idiv(pt(1), pt(2*k + 1)); if (k & 1) c = ineg(c); s = iadd(c, imul(y2, s)); }
  s = imul(y, s); s = iadd(s, mk(-1e-19, 1e-19));            /* rest < 0.2^29/29 */
  return imul(pt(4), s); }
/* acos of a number p in [-1,1] */
static iv iacos_pt(double p){
  if (p >= 1) return pt(0);
  if (p <= -1) return PI_;
  if (p >= 0){ iv c = pt(p); iv t = isqrt(idiv(isub(pt(1), c), iadd(pt(1), c))); return imul(pt(2), iatan01(t)); }
  { iv r = iacos_pt(-p); return isub(PI_, r); } }
static iv iacos(iv c){ double l = lo(c), h = c.h; if (l < -1) l = -1; if (h > 1) h = 1;
  { iv a = iacos_pt(h), b = iacos_pt(l); return mk(lo(a), b.h); } }
/* cos of theta in [0, 3.2]: alternating series, terms fall from k = 2 on */
static iv icos(iv th){ iv t2 = imul(th, th), s = pt(0); int k;
  if (th.h > 3.2 || lo(th) < 0) die("cos argument");
  for (k = 30; k >= 1; k--){ s = imul(idiv(t2, pt((double)(2*k - 1)*(2*k))), isub(pt(1), s)); }
  s = isub(pt(1), s); return iadd(s, mk(-1e-30, 1e-30)); }
/* area of the intersection of two discs, radii R1, R2 (exact), centre distance h (exact) */
static iv lens2(double R1, double R2, double h){
  if (R1 <= 0 || R2 <= 0) return pt(0);
  { iv r1 = pt(R1), r2 = pt(R2), hh = pt(h);
    double mn = R1 < R2 ? R1 : R2, MX = R1 < R2 ? R2 : R1;
    iv s = isub(hh, iadd(r1, r2)), d = isub(isub(pt(MX), pt(mn)), hh), full = imul(PI_, imul(pt(mn), pt(mn)));
    if (lo(s) >= 0) return pt(0);
    if (lo(d) >= 0) return full;
    if (s.h >= 0 || d.h >= 0) return mk(0.0, full.h);
    { iv h2 = imul(hh, hh), a = imul(r1, r1), b = imul(r2, r2);
      iv c1 = idiv(iadd(h2, isub(a, b)), imul(pt(2), imul(hh, r1)));
      iv c2 = idiv(iadd(h2, isub(b, a)), imul(pt(2), imul(hh, r2)));
      iv al = iacos(c1), be = iacos(c2);
      iv pr = imul(imul(isub(iadd(r1, r2), hh), iadd(hh, isub(r1, r2))), imul(iadd(hh, isub(r2, r1)), iadd(hh, iadd(r1, r2))));
      iv ar; double l, u;
      if (lo(pr) < 0) pr = mk(0.0, pr.h);
      ar = isub(iadd(imul(a, al), imul(b, be)), imul(pt(0.5), isqrt(pr)));
      l = lo(ar); u = ar.h; if (l < 0) l = 0; if (u > full.h) u = full.h;
      return mk(l, u); } } }
/* |B(0,R1) n B(d e,R2)| / K for intervals; needs certified partial overlap, else returns [0, min^3] */
static iv lens3n(iv R1, iv R2, iv d){
  iv sum = iadd(R1, R2), dif = isub(R1, R2), t = isub(sum, d), r;
  iv m3 = imul(R1, imul(R1, R1)), n3 = imul(R2, imul(R2, R2));
  double cap = m3.h < n3.h ? m3.h : n3.h;
  if (lo(t) <= 0 || lo(isub(d, dif)) <= 0 || lo(iadd(d, dif)) <= 0) return mk(0.0, cap);
  r = idiv(imul(isqr(t), isub(iadd(isqr(d), imul(pt(2), imul(d, sum))), imul(pt(3), isqr(dif)))), imul(pt(16), d));
  { double l = lo(r), u = r.h; if (l < 0) l = 0; if (u > cap) u = cap; return mk(l, u); } }
/* is B(d e,R2) certainly inside B(0,R1), or the other way round? then the lens is the smaller ball */
static int contained3(iv R1, iv R2, iv d){ iv dif = isub(R1, R2);
  return lo(isub(dif, d)) >= 0 || lo(isub(ineg(dif), d)) >= 0; }

/* smallest / largest radius of the slice of a ball (centre abscissa c, radius R) for t in [t1,t2] */
static inline double rad_min(double R, double c, double t1, double t2){
  double d1 = t1 >= c ? t1 - c : c - t1, d2 = t2 >= c ? t2 - c : c - t2, m = d1 > d2 ? d1 : d2;
  double nv = m*m + (-R)*R;                         /* >= m^2 - R^2 */
  if (nv >= 0) return 0; return sqrt_dn(-nv); }
static inline double rad_max(double R, double c, double t1, double t2){
  double m, v;
  if (t1 <= c && c <= t2) m = 0;
  else { double e1 = -(t1 >= c ? c - t1 : t1 - c), e2 = -(t2 >= c ? c - t2 : t2 - c);   /* lower bounds of the distances */
         m = e1 < e2 ? e1 : e2; if (m < 0) m = 0; }
  v = R*R + (-m)*m;                                 /* >= R^2 - m^2 */
  if (v <= 0) return 0; return sqrt_up(v); }

static double DT = 0.01;                            /* width of the slices */
static double C3PI_LO, C3PI_HI;                     /* bounds of 3/(4 pi) = 1/K */
/* upper bound of |B(0,R0) u B((qx,0),Rq) u B((zx,zy),Rz)|/K - 1 (all numbers exact doubles) */
static double U_hi_dt(double R0, double qx, double Rq, double zx, double zy, double Rz, double dt){
  iv r0 = pt(R0), rq = pt(Rq), rz = pt(Rz), L;
  double ta, tb, nI = 0; int ns, m;
  if (contained3(r0, rq, pt(qx))){ iv a = imul(r0, imul(r0, r0)), b = imul(rq, imul(rq, rq)); L = lo(a) < lo(b) ? a : b; }
  else L = lens3n(r0, rq, pt(qx));
  ta = zx - Rz; if (ta < -R0) ta = -R0; tb = zx + Rz; if (tb > qx + Rq) tb = qx + Rq;
  if (tb > ta){
    if (!((tb - ta)/dt < 1e7)) die("too many slices");
    ns = (int)((tb - ta)/dt) + 1;
    for (m = 0; m < ns; m++){
      double t1 = ta + (tb - ta)*((double)m/ns), t2 = (m == ns - 1) ? tb : ta + (tb - ta)*((double)(m + 1)/ns);
      double pz, p0, pq, p1, A;
      if (!(t2 > t1)) continue;
      pz = rad_min(Rz, zx, t1, t2); if (pz <= 0) continue;
      p0 = rad_min(R0, 0.0, t1, t2); pq = rad_min(Rq, qx, t1, t2); p1 = p0 > pq ? p0 : pq; if (p1 <= 0) continue;
      A = lo(lens2(p1, pz, zy));
      nI += (t1 - t2)*A; } }                         /* nI >= -(integral) */
  { iv I = mk(0.0, 0.0), u; double Ilo = (-nI) > 0 ? -((nI)*C3PI_LO) : 0.0;   /* (-nI)*C3PI_LO rounded down */
    I = mk(Ilo, Ilo);
    u = isub(isub(iadd(imul(r0, imul(r0, r0)), iadd(imul(rq, imul(rq, rq)), imul(rz, imul(rz, rz)))), mk(lo(L), lo(L))), iadd(I, pt(1)));
    return u.h; } }
static double U_hi(double R0, double qx, double Rq, double zx, double zy, double Rz){ return U_hi_dt(R0, qx, Rq, zx, zy, Rz, DT); }
/* upper bound of |B(e1,b) n B((zx,zy),Rz) minus B(0,s0)|/K */
static double P_hi(double b, double s0, double zx, double zy, double Rz){
  iv dx = isub(pt(zx), pt(1)), d2 = iadd(isqr(dx), isqr(pt(zy))), rr = iadd(pt(b), pt(Rz));
  double ta, tb, S = 0; int ns, m;
  if (lo(isub(d2, isqr(rr))) >= 0) return 0.0;
  ta = -((b - 1.0)); { double t = -(Rz - zx); if (t > ta) ta = t; }      /* max(1-b, zx-Rz) rounded down */
  tb = 1.0 + b; { double t = zx + Rz; if (t < tb) tb = t; }
  if (!(tb > ta)) return 0.0;
  if (!((tb - ta)/DT < 1e7)) die("too many slices");
  ns = (int)((tb - ta)/DT) + 1;
  for (m = 0; m < ns; m++){
    double t1 = ta + (tb - ta)*((double)m/ns), t2 = (m == ns - 1) ? tb : ta + (tb - ta)*((double)(m + 1)/ns);
    double pe, pz, p0, in, A;
    if (!(t2 > t1)) continue;
    pe = rad_max(b, 1.0, t1, t2); pz = rad_max(Rz, zx, t1, t2); if (pe <= 0 || pz <= 0) continue;
    p0 = rad_min(s0, 0.0, t1, t2); in = p0 < pe ? p0 : pe;
    A = lens2(pe, pz, zy).h + lens2(in, pz, zy).nl; if (A <= 0) continue;
    S += (t2 - t1)*A; }
  return S*C3PI_HI; }
/* a ball that contains all points s*(w, sqrt(1-w^2)), w in [w1,w2]: centre (zx,zy), radius rho (added to the ball radius) */
static void arc_ball(iv s, double w1, double w2, double *zx, double *zy, double *rho){
  iv a1 = pt(w1), a2 = pt(w2), b1 = isqrt(isub(pt(1), isqr(a1))), b2 = isqrt(isub(pt(1), isqr(a2)));
  iv x1 = imul(s, a1), x2 = imul(s, a2), y1 = imul(s, b1), y2 = imul(s, b2);
  iv Mx = imul(pt(0.5), iadd(x1, x2)), My = imul(pt(0.5), iadd(y1, y2));
  iv hc = imul(pt(0.5), isqrt(iadd(isqr(isub(x1, x2)), isqr(isub(y1, y2)))));
  iv ep;
  *zx = Mx.h; *zy = My.h; if (*zy < 0) *zy = 0;
  ep = isqrt(iadd(isqr(isub(Mx, pt(*zx))), isqr(isub(My, pt(*zy)))));
  *rho = hc.h + ep.h; }

/* lower bound of |B(e1,b) n B((zx,zy),Rz) minus B(0,s0)|/K (lower sums of the slices) */
static double P_lo(double b, double s0, double zx, double zy, double Rz){
  double ta, tb, nS = 0; int ns, m;
  if (b <= 0 || Rz <= 0) return 0.0;
  ta = 1.0 - b; { double t = zx - Rz; if (t > ta) ta = t; }
  tb = -(b*(-1.0) - 1.0); { double t = -(Rz*(-1.0) - zx); if (t < tb) tb = t; }
  if (!(tb > ta)) return 0.0;
  if (!((tb - ta)/DT < 1e7)) die("too many slices");
  ns = (int)((tb - ta)/DT) + 1;
  for (m = 0; m < ns; m++){
    double t1 = ta + (tb - ta)*((double)m/ns), t2 = (m == ns - 1) ? tb : ta + (tb - ta)*((double)(m + 1)/ns);
    double pe, pz, p0, in, nA;
    if (!(t2 > t1)) continue;
    pe = rad_min(b, 1.0, t1, t2); pz = rad_min(Rz, zx, t1, t2); if (pe <= 0 || pz <= 0) continue;
    p0 = rad_max(s0, 0.0, t1, t2); if (p0 >= pe) continue; in = p0;
    nA = lens2(in, pz, zy).h + lens2(pe, pz, zy).nl;            /* >= -(area) */
    if (nA >= 0) continue;
    nS += (-nA)*(t1 - t2); }                                     /* >= -(sum) */
  return -(nS*C3PI_LO); }
/* cube root of a positive double: [l, h] with l^3 <= t <= h^3 */
static iv icbrt(double t){ double r = cbrt(t), l = r, h = r; int g = 0;
  if (!(t > 0)) die("cbrt of a number <= 0");
  while (l*l*l > t){ l = nextafter(l, 0.0); if (++g > 100) die("cbrt"); }            /* up(l^3) <= t */
  while (-(((-h)*h)*h) < t){ h = nextafter(h, INFINITY); if (++g > 200) die("cbrt"); } /* dn(h^3) >= t */
  return mk(l, h); }
/* t^(-p/3) for an interval t > 0, p = 4, 7 or 10 */
static iv ipowm(iv t, int p){ iv c = mk(lo(icbrt(lo(t))), icbrt(t.h).h), q = c; int k;
  for (k = 0; k < p/3; k++) q = imul(q, t);
  return iinv(q); }
static void ball_init(void){
  volatile double a = 1.0, b = 3.0; double x, y; iv q, r;
  fesetround(FE_UPWARD);
  x = a/b; y = -((-a)/b); q = idiv(pt(1), pt(3)); r = imul(q, pt(3));
  if (!(x > y)) die("rounding mode is not upward");
  if (!(lo(q) < q.h && lo(r) < 1 && r.h > 1)) die("interval self test");
  PI_ = mk(0x1.921fb54442d18p+1, 0x1.921fb54442d19p+1); HALFPI_ = imul(pt(0.5), PI_);
  { iv c = idiv(pt(3), imul(pt(4), PI_)); C3PI_LO = lo(c); C3PI_HI = c.h; } }
