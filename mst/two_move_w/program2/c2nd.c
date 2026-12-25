/* c2nd.c: certified lower bound of the two-move gain of the 3D MST note (section 4b) with bound (C) on |P2|,
   by a second-order cell rule. Written from PROOF_C.md (sections 0 and 1) and section 4b of the note; the new
   facts it uses (concavity of cube roots of volumes, the secant bounds, the cell rule) are stated in PROOF_D.md.

     Gain = int_R dq int_{S(q)} dq2 [G(c) - G(c + L)],
     c = 4 pi/3 - J0(q) + slab(x_q, x2) - J2(q, x2),            (= 2pi/3 + V(x_q) + |P(q)| + |S(q)_{<x2}|)
     L = cap(x2) - J0(q2) - min(cap(x_q) - J0(q), Jq(q, q2) - T3(q, q2)),
   where J0, J2, Jq, T3 are volumes of convex bodies (intersections of unit balls and half-spaces).

   usage: c2nd N            certificate with cells of side 1/N   (env: H=m/2^k K DSUB MJ MT NYT DEPTH SLIV QX ZX CK=file)
          c2nd N p ncell npt   pointwise test of the linear bounds against float quadrature
          c2nd N r nbox        test of the cell rule;   c2nd N d ncell   test of the domain handling
          c2nd N f             float values of c and L at points read from stdin (for mc_formula.py)
          c2nd N m nsamples    float Monte Carlo value of the gain (a plausibility check of the formulas)
   Rounding: ivn.h (each operation moved one ulp outward) for the tables; fixed margins, stated at each place,
   in the fast double code. Build: gcc -O2 -fopenmp -ffp-contract=off -o c2nd c2nd.c -lm */
#include <stdio.h>
#include <stdlib.h>
#include <omp.h>
#include "ivn.h"

static int N, K = 3, DSUB = 8, MJ = 96, MT = 20, NYT = 20, DEPTH = 2, SLIV = 1, QX = 3, ZX = 1, DX = 2;
static int RW = 0;       /* 0: second point = leftmost point of S(q) (section 4b); 1: rule W of PROOF_W.md (env RULE=W) */
static int MUT = 0;      /* deliberate errors, for the tests only (env MUT); 0 in a certificate run */
static double h;
#define ND(i) (((i) + 0.5)*h)                 /* node coordinate; the same double everywhere */

/* ---------------------------------------------------------------- interval lens area */
static I iacos_pt(double x){ int ok; if (x > 1) x = 1; if (x < -1) x = -1;
  I X = ip(x), s = isqrt(imax0(isub(ip(1.0), isqr(X)))); I r = iatan2(s, X, &ok);
  if (!ok) { I w = {0, IPI.hi}; return w; } return r; }
static I iacos(I c){ I a = iacos_pt(c.hi), b = iacos_pt(c.lo); I r = {a.lo, b.hi}; return r; }
/* area of the intersection of two discs of radii in r1, r2 (>= 0) whose centres are d >= 0 apart */
static I ilens(I r1, I r2, double d){ I z = {0, 0};
  if (r1.hi <= 0 || r2.hi <= 0) return z;
  double ml = fmin(r1.lo, r2.lo), mh = fmin(r1.hi, r2.hi); if (ml < 0) ml = 0;
  I pim = imul(IPI, isqr(iv(ml, mh)));
  if (d >= up(r1.hi + r2.hi)) return z;                                   /* disjoint */
  if (d <= dn(fmax(r1.lo - r2.hi, r2.lo - r1.hi))) return pim;            /* one inside the other */
  if (d <= 0 || r1.lo < 1e-9 || r2.lo < 1e-9) { I r = {0, pim.hi}; return r; }
  I D = ip(d), d2 = isqr(D), a2 = isqr(r1), b2 = isqr(r2);
  I c1 = idiv(isub(iadd(d2, a2), b2), imul(iscal(D, 2.0), r1)), c2 = idiv(isub(iadd(d2, b2), a2), imul(iscal(D, 2.0), r2));
  if (c1.lo < -1) c1.lo = -1; if (c1.hi > 1) c1.hi = 1; if (c2.lo < -1) c2.lo = -1; if (c2.hi > 1) c2.hi = 1;
  if (c1.lo > c1.hi || c2.lo > c2.hi) { I r = {0, pim.hi}; return r; }
  I pr = imul(imul(isub(iadd(r1, r2), D), isub(iadd(D, r1), r2)), imul(isub(iadd(D, r2), r1), iadd(iadd(D, r1), r2)));
  I A = isub(iadd(imul(a2, iacos(c1)), imul(b2, iacos(c2))), iscal(isqrt(imax0(pr)), 0.5));
  if (d >= dn(r1.lo + r2.lo)) A.lo = 0;                                   /* may be disjoint */
  if (d <= up(fmax(r1.hi - r2.lo, r2.hi - r1.lo))) A = ihull(A, pim);     /* may be nested */
  if (A.lo < 0) A.lo = 0; if (A.hi > pim.hi) A.hi = pim.hi; if (A.hi < A.lo) A.hi = A.lo;
  return A; }
static I irad(double s, double x){ return isqrt(imax0(isub(ip(1.0), isqr(isub(ip(s), ip(x)))))); }   /* sqrt(1-(s-x)^2) */

/* ---------------------------------------------------------------- integral of a slice area A(s) with sqrt(A) concave
   (Brunn-Minkowski: slices of a convex body). Returns an enclosure of int_{sa}^{sb} A(s) ds.
   Lower: on [s_j, s_j+1] with A > 0 at both ends, sqrt(A) >= its chord, so int A >= ds (A0 + sqrt(A0 A1) + A1)/3.
   Upper: sqrt(A) <= the secant through the two nodes to the left, continued, and <= the secant through the two
   nodes to the right, continued; outside the support A = 0. */
typedef struct { double x1, x2, d; } Ctx;
static I Agen(double s, const Ctx *c){ return ilens(irad(s, c->x1), irad(s, c->x2), c->d); }
static double seg_up(double len, double u0, double u1){ if (u0 < 0) u0 = 0; if (u1 < 0) u1 = 0;
  return up(up(len*up(up(up(u0*u0) + up(u0*u1)) + up(u1*u1)))/3.0); }
/* num/(b - a) rounded up or down; b > a doubles */
static double sl_up(double num, double a, double b){ return num >= 0 ? up(num/dn(b - a)) : up(num/up(b - a)); }
static double sl_dn(double num, double a, double b){ return num >= 0 ? dn(num/up(b - a)) : dn(num/dn(b - a)); }
static I conv_int(double sa, double sb, const Ctx *c, int M){ I z = {0, 0};
  if (!(sb > sa)) return z;
  /* rigorous first-order upper bound, used when the nodes below cannot be certified */
  double U1 = 0; { int n = 96; for (int k = 0; k < n; k++) { double p = sa + (sb - sa)*k/n, q = sa + (sb - sa)*(k + 1)/n; if (k == n - 1) q = sb;
      I S = iv(p, q); I r1 = isqrt(imax0(isub(ip(1.0), isqr(isub(S, ip(c->x1)))))), r2 = isqrt(imax0(isub(ip(1.0), isqr(isub(S, ip(c->x2))))));
      I A = ilens(ip(r1.hi), ip(r2.hi), c->d); U1 = up(U1 + up(up(q - p)*A.hi)); } }
  int n0 = 32, jl = -1, jr = -1; double sc[33];
  for (int k = 0; k <= n0; k++) { sc[k] = (k == n0) ? sb : sa + (sb - sa)*k/n0; if (Agen(sc[k], c).lo > 0) { if (jl < 0) jl = k; jr = k; } }
  I res = {0, U1}; if (jl < 0) return res;
  double sL = sc[jl], sR = sc[jr]; int tipL = 0, tipR = 0;
  if (jl > 0) { double a = sc[jl - 1], b = sL; for (int it = 0; it < 40; it++) { double m = 0.5*(a + b); if (Agen(m, c).lo > 0) b = m; else a = m; } sL = b; tipL = 1; }
  if (jr < n0) { double a = sR, b = sc[jr + 1]; for (int it = 0; it < 40; it++) { double m = 0.5*(a + b); if (Agen(m, c).lo > 0) a = m; else b = m; } sR = a; tipR = 1; }
  if (!(sR > sL)) return res;
  double s[M + 1]; I g[M + 1]; int good = 1;
  for (int j = 0; j <= M; j++) { double t = (double)j/M, u = t;
    if (tipL && tipR) u = 0.5*(1 - cos(3.14159265358979*t)); else if (tipL) u = t*t; else if (tipR) u = 1 - (1 - t)*(1 - t);
    s[j] = (j == 0) ? sL : (j == M) ? sR : sL + (sR - sL)*u;
    if (j > 0 && !(s[j] > s[j - 1])) { good = 0; break; }
    I A = Agen(s[j], c); if (!(A.lo > 0)) { good = 0; break; } g[j] = isqrt(A); }
  if (!good) return res;
  double lo = 0, hi = 0;
  for (int j = 0; j < M; j++) { double ds = dn(s[j + 1] - s[j]); double a0 = dn(g[j].lo*g[j].lo), a1 = dn(g[j + 1].lo*g[j + 1].lo), m = dn(g[j].lo*g[j + 1].lo);
    lo = dn(lo + dn(dn(ds*dn(dn(a0 + m) + a1))/3.0)); }
  for (int j = 0; j < M; j++) { double D = up(s[j + 1] - s[j]), Dl = dn(s[j + 1] - s[j]); int h1 = j >= 1, h2 = j + 2 <= M; double Dm = 0, Dp = 0;
    if (h1) Dm = sl_up(up(g[j].hi - g[j - 1].lo), s[j - 1], s[j]);                /* slope to the left, upper bound */
    if (h2) Dp = sl_dn(dn(g[j + 2].lo - g[j + 1].hi), s[j + 1], s[j + 2]);        /* slope to the right, lower bound */
    if (h1 && h2) { double t = 0.5*D; if (Dm > Dp) t = (g[j + 1].hi - g[j].hi - D*Dp)/(Dm - Dp); if (!(t >= 0)) t = 0; if (t > D) t = D;
      double t2 = up(D - t), t2l = dn(Dl - t); if (t2l < 0) t2l = 0;              /* the second piece has length in [t2l, t2] */
      double p1 = up(g[j].hi + up(t*Dm)), p2 = up(g[j + 1].hi - fmin(dn(t2*Dp), dn(t2l*Dp)));
      hi = up(hi + up(seg_up(t, g[j].hi, p1) + seg_up(t2, p2, g[j + 1].hi))); }
    else if (h1) hi = up(hi + seg_up(D, g[j].hi, up(g[j].hi + fmax(up(D*Dm), up(Dl*Dm)))));
    else if (h2) hi = up(hi + seg_up(D, up(g[j + 1].hi - fmin(dn(D*Dp), dn(Dl*Dp))), g[j + 1].hi));
    else hi = up(hi + up(D*up(fmax(g[j].hi, g[j + 1].hi)*fmax(g[j].hi, g[j + 1].hi))*4)); }
  if (s[0] > sa) { double len = up(s[0] - sa), ll = dn(s[0] - sa), Dp = sl_dn(dn(g[1].lo - g[0].hi), s[0], s[1]), ge = up(g[0].hi - fmin(dn(len*Dp), dn(ll*Dp)));
    if (ge < 0 && Dp > 0) { double l2 = up(g[0].hi/Dp); if (l2 < len) len = l2; ge = 0; }
    hi = up(hi + seg_up(len, g[0].hi, ge)); }
  if (sb > s[M]) { double len = up(sb - s[M]), ll = dn(sb - s[M]), Dm = sl_up(up(g[M].hi - g[M - 1].lo), s[M - 1], s[M]), ge = up(g[M].hi + fmax(up(len*Dm), up(ll*Dm)));
    if (ge < 0 && Dm < 0) { double l2 = up(g[M].hi/(-Dm)); if (l2 < len) len = l2; ge = 0; }
    hi = up(hi + seg_up(len, g[M].hi, ge)); }
  if (hi > U1) hi = U1; if (lo > hi) lo = hi;
  res.lo = lo; res.hi = hi; return res; }
/* cube root: enclosure, checked by cubing */
static I icbrt(double c){ I r = {0, 0}; if (c <= 0) return r; if (c < 1e-290) { r.hi = 1e-96; return r; }   /* (1e-96)^3 = 1e-288 */
  double y = cbrt(c), lo = y, hi = y;
  while (up(up(lo*lo)*lo) > c) lo = dn(lo); while (dn(dn(hi*hi)*hi) < c) hi = up(hi); r.lo = lo; r.hi = hi; return r; }

/* ---------------------------------------------------------------- tables
   phi = cube root of Jg(x1, x2, d) = | B((x1,0,0)) n B((x2,d,0)) n {p1 < 0} |, at d = k h/DSUB.
   T0: x1 = 0 exactly, x2 = node.  TQ: x1, x2 nodes.  lo = 0 means "not certified positive". */
static int NX, KD0, KDQ; static double dl;
static double *P0l, *P0h, *PQl, *PQh, *J2l;
#define XI(i) ((i) + K)
static I Jg(double x1, double x2, double d){ Ctx c = {x1, x2, d}; double sa = fmax(x1, x2) - 1.0; return conv_int(sa, 0.0, &c, MJ); }
static void put(double *L, double *H, long idx, I J){ I c0 = icbrt(J.lo), c1 = icbrt(J.hi); L[idx] = J.lo > 0 ? c0.lo : 0; H[idx] = c1.hi; }
static void build_tables(void){
  NX = N + 2*K; dl = h/DSUB; KD0 = (int)((2.0 + 8*h)/dl) + 3; KDQ = (int)(((RW ? 2.0 : 1.0) + 8*h)/dl) + 3;
  P0l = malloc(sizeof(double)*NX*(KD0 + 1)); P0h = malloc(sizeof(double)*NX*(KD0 + 1));
  PQl = malloc(sizeof(double)*(long)NX*NX*(KDQ + 1)); PQh = malloc(sizeof(double)*(long)NX*NX*(KDQ + 1));
  J2l = calloc((long)NX*NX*NX, sizeof(double));
  #pragma omp parallel for schedule(dynamic, 1)
  for (int i = -K; i < N + K; i++) for (int k = 0; k <= KD0; k++) put(P0l, P0h, (long)XI(i)*(KD0 + 1) + k, Jg(0.0, ND(i), k*dl));
  #pragma omp parallel for schedule(dynamic, 1) collapse(2)
  for (int i = -K; i < N + K; i++) for (int a = -K; a < N + K; a++) { if (a < i) continue;
    for (int k = 0; k <= KDQ; k++) { I J = Jg(ND(i), ND(a), k*dl);
      put(PQl, PQh, ((long)XI(i)*NX + XI(a))*(KDQ + 1) + k, J); put(PQl, PQh, ((long)XI(a)*NX + XI(i))*(KDQ + 1) + k, J); } }
  /* J2(x_q, rho_q, x2) = |B(0) n B(q) n {0 <= p1 <= x2}|, lower bounds, cube roots; rho index j >= 0 (even in rho) */
  #pragma omp parallel for schedule(dynamic, 1) collapse(2)
  for (int i = -K; i < N + K; i++) for (int j = 0; j < N + K; j++) { Ctx c = {0.0, ND(i), ND(j)}; double acc = 0, prev = 0;
    for (int a = 0; a < N + K; a++) { double x2 = ND(a); if (x2 > 1) x2 = 1;
      if (x2 > prev) { I p = conv_int(prev, x2, &c, 8); acc = dn(acc + p.lo); prev = x2; }
      J2l[((long)XI(i)*NX + j)*NX + XI(a)] = acc > 0 ? icbrt(acc).lo : 0; } }
}
/* 1-D interpolation in d of a row of phi (concave and even in d on its support, decreasing in |d|) */
static double row_lo(const double *L, int KD, double d){ if (d < 0) d = -d; int k = (int)(d/dl);
  while (k > 0 && k*dl > d) k--; while ((k + 1)*dl < d) k++; if (k + 1 > KD) return 0;
  double a = L[k], b = L[k + 1]; if (!(a > 0 && b > 0)) return 0;                 /* both nodes in the support: chord */
  double w = (d - k*dl)/dl; if (w < 0) w = 0; if (w > 1) w = 1;
  double v = a + (b - a)*w - 4e-15*(a + b); return v > 0 ? v : 0; }
static double row_up(const double *L, const double *H, int KD, double d){ if (d < 0) d = -d; int k = (int)(d/dl);
  while (k > 0 && k*dl > d) k--; while ((k + 1)*dl < d) k++; if (k >= KD) return H[KD];   /* decreasing in d */
  double best = H[k]; if (MUT == 13) return H[k + 1];
  if (k >= 1 && L[k - 1] > 0) { double sl = up(up(H[k] - L[k - 1])/dl);          /* secant through nodes k-1, k, continued */
    if (sl < 0) { double gap = dn(d - k*dl); if (gap < 0) gap = 0; double v = up(H[k] + up(gap*sl)); if (v < best) best = v; } }
  if (k + 2 <= KD && L[k + 2] > 0) { double sr = dn(dn(L[k + 2] - H[k + 1])/dl); /* secant through nodes k+1, k+2, continued back */
    double gap = up((k + 1)*dl - d); if (gap < 0) gap = 0; double v = sr <= 0 ? up(H[k + 1] - dn(gap*sr)) : H[k + 1]; if (v < best) best = v; }
  return best > 0 ? best : 0; }

/* ---------------------------------------------------------------- T3 at a point: lower bound, fast doubles.
   Body: B(0) n B((xq,rq,0)) n B((x2,y2,z2)) n {s <= 0}.  Chord in z at (s, y):
     w0 = sqrt(1 - s^2 - y^2), wq = sqrt(1 - (s-xq)^2 - (y-rq)^2), w2 = sqrt(1 - (s-x2)^2 - (y-y2)^2),
     chord = min(w0, wq, z2 + w2) - max(-min(w0,wq), z2 - w2).
   The chord is concave in y on the slice (trapezoid rule is a lower bound), sqrt(slice area) is concave in s.
   Margins: all coordinates are below 4 in absolute value, so each radicand is computed with an absolute error
   below 1e-14; we subtract 4e-14, and take a relative 4e-16 off each square root. */
static double US[65], UY[65];
static inline double wlo(double rad){ rad -= 4e-14; return rad > 0 ? sqrt(rad)*(1 - 4e-16) : -1; }
static int yrange(double s, double xq, double rq, double x2, double y2, double z2, double *ya, double *yb){
  double R0 = 1 - s*s, Rq = 1 - (s - xq)*(s - xq), R2 = 1 - (s - x2)*(s - x2); if (R0 <= 0 || Rq <= 0 || R2 <= 0) return 0;
  double r[3] = {sqrt(R0), sqrt(Rq), sqrt(R2)}, cy[3] = {0, rq, y2}, cz[3] = {0, 0, z2}, RR[3] = {R0, Rq, R2};
  double py[12], pz[12]; int n = 0;
  for (int i = 0; i < 3; i++) { py[n] = cy[i] - r[i]; pz[n++] = cz[i]; py[n] = cy[i] + r[i]; pz[n++] = cz[i]; }
  for (int i = 0; i < 3; i++) for (int j = i + 1; j < 3; j++) { double ey = cy[j] - cy[i], ez = cz[j] - cz[i], d2 = ey*ey + ez*ez; if (d2 < 1e-20) continue;
    double d = sqrt(d2), a = (d2 + RR[i] - RR[j])/(2*d), hh = RR[i] - a*a; if (hh < 0) continue; hh = sqrt(hh);
    double my = cy[i] + a*ey/d, mz = cz[i] + a*ez/d; py[n] = my - hh*ez/d; pz[n++] = mz + hh*ey/d; py[n] = my + hh*ez/d; pz[n++] = mz - hh*ey/d; }
  double lo = 1e9, hi = -1e9;
  for (int k = 0; k < n; k++) { int ok = 1; for (int i = 0; i < 3; i++) { double ey = py[k] - cy[i], ez = pz[k] - cz[i]; if (ey*ey + ez*ez > RR[i] + 1e-10) { ok = 0; break; } }
    if (ok) { if (py[k] < lo) lo = py[k]; if (py[k] > hi) hi = py[k]; } }
  if (!(hi > lo + 1e-9)) return 0; *ya = lo; *yb = hi; return 1; }
static double slice_lo(double s, double xq, double rq, double x2, double y2, double z2){ double ya, yb;
  if (!yrange(s, xq, rq, x2, y2, z2, &ya, &yb)) return 0;
  double c0 = 1 - s*s, cq = 1 - (s - xq)*(s - xq), c2 = 1 - (s - x2)*(s - x2), sum = 0, yp = 0, hp = -1;
  for (int k = 0; k < NYT; k++) { double y = ya + (yb - ya)*UY[k], hc = -1;
    double w0 = wlo(c0 - y*y), wq = wlo(cq - (y - rq)*(y - rq)), w2 = wlo(c2 - (y - y2)*(y - y2));
    if (w0 > 0 && wq > 0 && w2 > 0) { double w = w0 < wq ? w0 : wq; if (MUT == 12) w = w0; double t = z2 + w2, b = z2 - w2; hc = (w < t ? w : t) - (-w > b ? -w : b) - 4e-15; }
    if (k > 0 && hc > 0 && hp > 0 && y > yp) sum += (y - yp)*(1 - 4e-16)*0.5*(hc + hp);
    yp = y; hp = hc; }
  return sum*(1 - 1e-13); }
static double Tnode(double xq, double rq, double x2, double y2, double z2){
  double smin = fmax(fmax(xq, x2), 0.0) - 1.0, ya, yb; if (!(smin < 0)) return 0;
  double sR = 0, sT; int flatR = 1;
  if (!yrange(0.0, xq, rq, x2, y2, z2, &ya, &yb)) { int f = 0; double sp = 0;
    for (int k = 1; k < 16; k++) { double s = smin*k/16.0; if (yrange(s, xq, rq, x2, y2, z2, &ya, &yb)) { sp = s; f = 1; break; } }
    if (!f) return 0;
    double a = sp, b = sp - smin/16.0; if (b > 0) b = 0; for (int it = 0; it < 14; it++) { double m = 0.5*(a + b); if (yrange(m, xq, rq, x2, y2, z2, &ya, &yb)) a = m; else b = m; }
    sR = a; flatR = 0; sT = sp; }
  else sT = 0;
  { double a = smin, b = sT; for (int it = 0; it < 16; it++) { double m = 0.5*(a + b); if (yrange(m, xq, rq, x2, y2, z2, &ya, &yb)) b = m; else a = m; } sT = b; }
  if (!(sR > sT)) return 0;
  double sum = 0, sp = 0, Ap = 0;
  for (int j = 0; j <= MT; j++) { double u = flatR ? US[j] : 0.5*(US[j] + 1 - US[MT - j]);   /* clustered at the one tip; uniform (= j/MT) with two tips */
    double s = (j == MT) ? sR : sT + (sR - sT)*u; if (s > 0) s = 0;
    double A = slice_lo(s, xq, rq, x2, y2, z2);
    if (j > 0 && A > 0 && Ap > 0 && s > sp) sum += (s - sp)*(1 - 4e-16)*(A + sqrt(A*Ap)*(1 - 8e-16) + Ap)/3.0;
    sp = s; Ap = A; }
  return sum*(1 - 1e-13); }

/* ---------------------------------------------------------------- linear bounds from concavity (PROOF_D, Lemma S) */
typedef struct { double v, g[5]; int ok; } Aff;
/* phi concave. Upper bound of V = phi^3 on the cell |D_i| <= hh_i:  V <= v + g.D.
   f0h >= phi(p0); fm[i], fp[i] <= phi(p0 -+ Hm/Hp e_i), all > 0 (so those points are in the support). */
static void aff_up(int n, const int *ix, double f0h, const double *fm, const double *fp, const double *Hm, const double *Hp, const double *hh, Aff *o){
  o->ok = 0; o->v = 0; for (int i = 0; i < 5; i++) o->g[i] = 0; double t0 = f0h, r = 0, m[5];
  for (int i = 0; i < n; i++) { if (!(fm[i] > 0 && fp[i] > 0)) return;
    double sm = up(up(f0h - fm[i])/Hm[i]), sp = dn(dn(fp[i] - f0h)/Hp[i]);
    m[i] = 0.5*(sm + sp); double w = up(0.5*(sm - sp)) + 4e-15*(fabs(sm) + fabs(sp)) + 1e-300; if (w < 0) w = 0;
    if (MUT == 4) continue;
    t0 = up(t0 + up(w*hh[ix[i]])); r = up(r + up(fabs(m[i])*hh[ix[i]])); }
  if (!(t0 >= 0)) return;
  o->v = up(up(up(up(t0*t0)*t0) + up(3*up(up(t0*r)*r))) + up(up(r*r)*r)) + 1e-13;
  for (int i = 0; i < n; i++) o->g[ix[i]] = 3*t0*t0*m[i]; o->ok = 1; }
/* Lower bound of V = phi^3:  V >= v + g.D.  f0l, fm, fp are lower bounds of phi, all > 0; sum hh_i/H_i <= 1. */
static void aff_lo(int n, const int *ix, double f0l, const double *fm, const double *fp, const double *Hm, const double *Hp, const double *hh, Aff *o){
  o->ok = 0; o->v = 0; for (int i = 0; i < 5; i++) o->g[i] = 0; double t0 = f0l, m[5], lam = 0;
  if (!(f0l > 0)) return;
  for (int i = 0; i < n; i++) { if (!(fm[i] > 0 && fp[i] > 0)) return;
    double sp = (fp[i] - f0l)/Hp[i], sm = (f0l - fm[i])/Hm[i];
    m[i] = 0.5*(sm + sp); double w = fabs(0.5*(sm - sp)) + 4e-15*(fabs(sm) + fabs(sp)) + 1e-300;
    if (MUT == 3) t0 += 2*w*hh[ix[i]];
    t0 = dn(t0 - up(w*hh[ix[i]])); lam += hh[ix[i]]/fmin(Hm[i], Hp[i]); }
  if (!(lam <= 1 + 1e-12) || !(t0 > 0)) return;
  o->v = dn(dn(dn(t0*t0)*t0)) - 1e-13; for (int i = 0; i < n; i++) o->g[ix[i]] = 3*t0*t0*m[i]; o->ok = 1; }

/* ---------------------------------------------------------------- G(c) = int_0^{5/2} r^6 exp(-c r^3) dr
   G = gamma(7/3, cT)/(3 c^{7/3}), T = 125/8;  Gamma(a) - tau_a <= gamma(a, cT) <= Gamma(a) for c >= 2. */
static const I G73 = {1.190639348758998, 1.190639348759000}, G103 = {2.778158480437663, 2.778158480437665};
static const double G133h = 9.26052826812555, TAU73 = 3e-12, TAU103 = 1e-10;
static inline I ipw(double c, int k){ I cb = icbrt(c), p = ip(c); I r = cb; for (int i = 0; i < k; i++) r = imul(r, p); return r; }   /* c^(k + 1/3) */
static inline double Glo(double c){ return dn(dn(G73.lo - TAU73)/up(3*ipw(c, 2).hi)); }
static inline double Ghi(double c){ return up(G73.hi/dn(3*ipw(c, 2).lo)); }
static inline I Gp(double c){ I p = ipw(c, 3); I r = {-up(G103.hi/dn(3*p.lo)), -dn(dn(G103.lo - TAU103)/up(3*p.hi))}; return r; }   /* G'(c) < 0 */
static inline double Gpp_hi(double c){ return up(G133h/dn(3*ipw(c, 4).lo)); }

/* ---------------------------------------------------------------- the cell rule (PROOF_D, Lemma R)
   On the box [lo, hi] (inside the domain), with c(p) <= Cv + a.(p - p0) and L(p) >= Lv + b.(p - p0):
     int_box f(p) 4 pi rho dp >= 4 pi vol [ rho_c (Phi(C', L') - G''(m) S2 / 2) + (Phi_c a_2 + Phi_L b_2) w_2^2 / 12 ],
   C', L' the values at the box centre, S2 = sum (a_i + b_i)^2 w_i^2 / 12, m = C' + L' - sum |a_i + b_i| w_i / 2. */
static double box_rule(const double *lo, const double *hi, const double *p0, double Cv, const double *a, double Lv, const double *b){
  double C = Cv, L = Lv, S2 = 0, spread = 0, spa = 0, vol = 1, w[5], rc = 0;
  for (int i = 0; i < 5; i++) { double c = 0.5*(lo[i] + hi[i]), d = c - p0[i]; w[i] = hi[i] - lo[i]; if (!(w[i] > 0)) return 0;
    C += a[i]*d; L += b[i]*d; double t = fabs(a[i] + b[i])*w[i]; S2 += t*t/12.0; spread += 0.5*t; spa += 0.5*fabs(a[i])*w[i];
    vol *= w[i]*(1 - 3e-16); if (i == 1) rc = c; }
  if (MUT == 8) S2 = 0;
  C += 1e-12; L -= 1e-12; S2 *= 1 + 1e-12; spread = spread*(1 + 1e-12) + 1e-12;
  if (!(L > 0) || !(C >= 2.0)) return 0;
  double m = C + L - spread; if (!(m > 2.0) || !(C - spa > 1.0)) return 0;
  double CL = up(C + L), Phi0 = dn(Glo(C) - Ghi(dn(C + L)));
  I g1 = Gp(C), g2 = Gp(dn(C + L)), g2b = Gp(CL); if (g2b.hi > g2.hi) g2.hi = g2b.hi; if (g2b.lo < g2.lo) g2.lo = g2b.lo;
  I Pc = isub(g1, g2), PL = ineg(g2);
  I lin = iadd(imul(Pc, ip(a[1])), imul(PL, ip(b[1]))); if (MUT == 9) lin = ineg(lin);
  double br = Phi0 - 0.5*Gpp_hi(m)*S2; br -= 1e-15;
  double val = (br >= 0 ? dn(rc)*br : up(rc)*br) + dn(lin.lo*w[1]*w[1]/12.0) - 1e-16;
  return val > 0 ? val*vol*(1 - 1e-13) : 0; }

/* ---------------------------------------------------------------- per-cell data */
static float *TT; static unsigned char *TM; static long NYD;
static inline long tix(int i, int j, int a, int b, int c){ return ((((long)XI(i)*NX + XI(j))*NX + XI(a))*NYD + (b + N + K))*NX + XI(c); }
typedef struct { float v, g[3]; unsigned char ok; } I0c; static I0c *I0T;
static inline long qix(int a, int b, int c){ return ((long)XI(a)*NYD + (b + N + K))*NX + XI(c); }
static const I PI43 = {4.18879020478639, 4.18879020478640};
static inline I hyp(double y, double z){ return isqrt(iadd(isqr(ip(y)), isqr(ip(z)))); }
static inline int mir(int j){ return j < 0 ? -1 - j : j; }
static inline const double *r0l(int i){ return P0l + (long)XI(i)*(KD0 + 1); }
static inline const double *r0h(int i){ return P0h + (long)XI(i)*(KD0 + 1); }
static inline const double *rql(int i, int a){ return PQl + ((long)XI(i)*NX + XI(a))*(KDQ + 1); }
static inline const double *rqh(int i, int a){ return PQh + ((long)XI(i)*NX + XI(a))*(KDQ + 1); }
static double HH[5];
/* half of the lens of two unit balls whose centres are d apart: pi (2-d)^2 (4+d)/24, decreasing in d; upper bound */
static double halflens_up(double d){ if (d >= 2) return 0; if (d < 0) d = 0; I D = ip(d), t = isub(ip(2.0), D);
  return idiv(imul(IPI, imul(isqr(t), iadd(ip(4.0), D))), ip(24.0)).hi; }
/* J0(x2, |(y2,z2)|): upper linear bound in (x2, y2, z2) */
static void i0_aff(int a, int b, int c, Aff *o){ static const int ix[3] = {2, 3, 4}; double y = ND(b), z = ND(c), Hm[3] = {h, h, h};
  I d0 = hyp(y, z); double f0 = row_up(r0l(a), r0h(a), KD0, d0.lo), fm[3], fp[3];
  fm[0] = row_lo(r0l(a - 1), KD0, d0.hi); fp[0] = row_lo(r0l(a + 1), KD0, d0.hi);
  fm[1] = row_lo(r0l(a), KD0, hyp(y - h, z).hi); fp[1] = row_lo(r0l(a), KD0, hyp(y + h, z).hi);
  fm[2] = row_lo(r0l(a), KD0, hyp(y, z - h).hi); fp[2] = row_lo(r0l(a), KD0, hyp(y, z + h).hi);
  aff_up(3, ix, f0, fm, fp, Hm, Hm, HH, o);
  if (!o->ok) { /* first order: J0(x, d) is decreasing in x >= 0 and in d; node a-1 is below the cell when a >= 1, and the
                   distance of the (y, z) cell from the origin is at least dmin; for a = 0 use x = 0 (half a lens) */
    double ay = fmax(0.0, fabs(y) - 0.5*h), az = fmax(0.0, fabs(z) - 0.5*h); I dm = hyp(ay, az); double dd = dn(dm.lo - 1e-13);
    if (a >= 1) { double f = row_up(r0l(a - 1), r0h(a - 1), KD0, dd); o->v = up(up(f*f)*f) + 1e-13; } else o->v = halflens_up(dd) + 1e-13; for (int i = 0; i < 5; i++) o->g[i] = 0; o->ok = 2; } }
typedef struct { Aff C, LA, LB0, LB, E1, Ech; int hasB, diag; double p0[5]; } Cell;
static long n_fbJ0, n_fbJ2, n_fbJq, n_fbT, n_neg;
static void q_level(int i, int j, Aff *J0q, Aff *capq){ static const int ix[2] = {0, 1}; double Hm[2] = {h, h}, fm[2], fp[2];
  int kd = (2*j + 1)*DSUB/2; double f0 = r0l(i)[kd];
  fm[0] = r0l(i - 1)[kd]; fp[0] = r0l(i + 1)[kd]; fm[1] = r0l(i)[(2*mir(j - 1) + 1)*DSUB/2]; fp[1] = r0l(i)[(2*(j + 1) + 1)*DSUB/2];
  aff_lo(2, ix, f0, fm, fp, Hm, Hm, HH, J0q); if (MUT == 1) J0q->v *= 1.03;
  if (!J0q->ok) { double f = r0l(i + 1)[(2*(j + 1) + 1)*DSUB/2]; J0q->v = dn(dn(f*f)*f); for (int t = 0; t < 5; t++) J0q->g[t] = 0; J0q->ok = 2;
    #pragma omp atomic
    n_fbJ0++; }
  /* cap(x) = pi (2 - 3x + x^3)/3, convex for x >= 0: upper = tangent + pi x_max hh^2 */
  double x = ND(i); I X = ip(x); I cp = idiv(imul(IPI, iadd(isub(ip(2.0), iscal(X, 3.0)), imul(X, isqr(X)))), ip(3.0));
  capq->v = up(cp.hi + up(up(IPI.hi*(x + HH[0]))*up(HH[0]*HH[0]))) + 1e-13; for (int t = 0; t < 5; t++) capq->g[t] = 0;
  capq->g[0] = -3.14159265358979*(1 - x*x); capq->ok = 1; }
static void x2_level(int i, int j, int a, Aff *slab, Aff *J2a, Aff *cap2){ static const int ix[3] = {0, 1, 2};
  double xq = ND(i), rq = ND(j), x2 = ND(a); for (int t = 0; t < 5; t++) slab->g[t] = J2a->g[t] = cap2->g[t] = 0;
  /* slab = pi [x2 - ((x2-xq)^3 + xq^3)/3]; Hessian: -2 pi x2, 2 pi (x2-xq) (mixed), -2 pi (x2-xq) */
  I XQ = ip(xq), X2 = ip(x2), D = isub(X2, XQ); I sl = imul(IPI, isub(X2, idiv(iadd(imul(D, isqr(D)), imul(XQ, isqr(XQ))), ip(3.0))));
  double Dmax = fabs(x2 - xq) + HH[0] + HH[2], Nmax = fmax(0.0, (xq + HH[0]) - (x2 - HH[2]));
  slab->v = up(sl.hi + up(3.1415926535898*up(2*Dmax*HH[0]*HH[2] + Nmax*HH[2]*HH[2])*(1 + 1e-12))) + 1e-13;
  if (MUT == 2) slab->v = sl.hi;
  slab->g[0] = 3.14159265358979*((x2 - xq)*(x2 - xq) - xq*xq); if (MUT == 6) slab->g[0] = -slab->g[0]; slab->g[2] = 3.14159265358979*(1 - (x2 - xq)*(x2 - xq)); slab->ok = 1;
  I c2 = idiv(imul(IPI, iadd(isub(ip(2.0), iscal(X2, 3.0)), imul(X2, isqr(X2)))), ip(3.0));
  cap2->v = c2.lo - 1e-13; cap2->g[2] = -3.14159265358979*(1 - x2*x2); cap2->ok = 1; if (MUT == 7) cap2->g[2] = 0;       /* convex: tangent from below */
  double Hm[3] = {2*h, 2*h, 2*h}, fm[3], fp[3]; J2a->ok = 0;
  if (a >= 2) { const double *T2 = J2l; double f0 = T2[((long)XI(i)*NX + j)*NX + XI(a)];
    fm[0] = T2[((long)XI(i - 2)*NX + j)*NX + XI(a)]; fp[0] = T2[((long)XI(i + 2)*NX + j)*NX + XI(a)];
    fm[1] = T2[((long)XI(i)*NX + mir(j - 2))*NX + XI(a)]; fp[1] = T2[((long)XI(i)*NX + j + 2)*NX + XI(a)];
    fm[2] = T2[((long)XI(i)*NX + j)*NX + XI(a - 2)]; fp[2] = T2[((long)XI(i)*NX + j)*NX + XI(a + 2)];
    aff_lo(3, ix, f0, fm, fp, Hm, Hm, HH, J2a); }
  { /* J2 >= x2 * (smallest slice area for s in [0, x2 + hh], q in the cell): exact linear form in x2 */
    double x2h = x2 + HH[2], dm = fmax(xq + HH[0], x2h - (xq - HH[0])); if (dm < 0) dm = 0;
    I ra = isqrt(imax0(isub(ip(1.0), isqr(ip(dm))))), rb = isqrt(imax0(isub(ip(1.0), isqr(ip(x2h)))));
    I A = ilens(ip(ra.lo), ip(rb.lo), up(rq + HH[1])); double Am = A.lo > 0 ? A.lo : 0, v = dn(Am*x2) - 1e-13;
    if (!J2a->ok || v > J2a->v) { if (!J2a->ok && a >= 2) {
        #pragma omp atomic
        n_fbJ2++; }
      for (int t = 0; t < 5; t++) J2a->g[t] = 0; J2a->v = v; J2a->g[2] = Am; J2a->ok = 2; } } }
static void cell_aff(int i, int j, int a, int b, int c, const Aff *J0q, const Aff *capq, const Aff *slab, const Aff *J2a, const Aff *cap2, Cell *o){
  static const int ix5[5] = {0, 1, 2, 3, 4}; double H1[5] = {h, h, h, h, h}, H3[5] = {3*h, 3*h, 3*h, 3*h, 3*h}, fm[5], fp[5];
  double rq = ND(j), y = ND(b), z = ND(c), dy = y - rq;
  o->p0[0] = ND(i); o->p0[1] = rq; o->p0[2] = ND(a); o->p0[3] = y; o->p0[4] = z;
  const I0c *i0 = &I0T[qix(a, b, c)];
  /* Jq upper */
  Aff Jq; I d0 = hyp(dy, z), dA = hyp(dy + h, z), dB = hyp(dy - h, z), dzm = hyp(dy, z - h), dzp = hyp(dy, z + h);
  double f0 = row_up(rql(i, a), rqh(i, a), KDQ, d0.lo);
  fm[0] = row_lo(rql(i - 1, a), KDQ, d0.hi); fp[0] = row_lo(rql(i + 1, a), KDQ, d0.hi);
  fm[2] = row_lo(rql(i, a - 1), KDQ, d0.hi); fp[2] = row_lo(rql(i, a + 1), KDQ, d0.hi);
  double vA = row_lo(rql(i, a), KDQ, dA.hi), vB = row_lo(rql(i, a), KDQ, dB.hi);
  fm[1] = vA; fp[1] = vB; fm[3] = vB; fp[3] = vA; if (MUT == 5) { fm[1] = vB; fp[1] = vA; }        /* rho_q - h is dy + h; y2 - h is dy - h */
  fm[4] = row_lo(rql(i, a), KDQ, dzm.hi); fp[4] = row_lo(rql(i, a), KDQ, dzp.hi);
  aff_up(5, ix5, f0, fm, fp, H1, H1, HH, &Jq);
  if (!Jq.ok) { double ay = fmax(0.0, fabs(dy) - h), az = fmax(0.0, fabs(z) - 0.5*h); I dm = hyp(ay, az);
    /* Jg(x1, x2, d) is decreasing in x1 >= 0, in x2 >= 0 and in d; Jg(x1, 0, d) = Jg(0, x1, d) */
    double dd = dn(dm.lo - 1e-13), f = -1;
    if (i >= 1 && a >= 1) f = row_up(rql(i - 1, a - 1), rqh(i - 1, a - 1), KDQ, dd);
    else if (a >= 1) f = row_up(r0l(a - 1), r0h(a - 1), KD0, dd); else if (i >= 1) f = row_up(r0l(i - 1), r0h(i - 1), KD0, dd);
    Jq.v = (f >= 0 ? up(up(f*f)*f) : halflens_up(dd)) + 1e-13; for (int t = 0; t < 5; t++) Jq.g[t] = 0;
    #pragma omp atomic
    n_fbJq++; }
  /* T lower */
  Aff T; T.ok = 0; { double t0 = TT[tix(i, j, a, b, c)];
    if (t0 > 0) { fm[0] = TT[tix(i - 3, j, a, b, c)]; fp[0] = TT[tix(i + 3, j, a, b, c)]; fm[1] = TT[tix(i, j - 3, a, b, c)]; fp[1] = TT[tix(i, j + 3, a, b, c)];
      fm[2] = TT[tix(i, j, a - 3, b, c)]; fp[2] = TT[tix(i, j, a + 3, b, c)]; fm[3] = TT[tix(i, j, a, b - 3, c)]; fp[3] = TT[tix(i, j, a, b + 3, c)];
      fm[4] = TT[tix(i, j, a, b, c - 3)]; fp[4] = TT[tix(i, j, a, b, c + 3)];
      aff_lo(5, ix5, t0, fm, fp, H3, H3, HH, &T); } }
  o->C.v = up(up(up(PI43.hi + slab->v) - J0q->v) - J2a->v) + 1e-13;
  for (int t = 0; t < 5; t++) o->C.g[t] = slab->g[t] - J0q->g[t] - J2a->g[t];
  double base = dn(cap2->v - i0->v) - 1e-13;
  o->LA.v = dn(base - up(capq->v - J0q->v)) - 1e-13; o->LB0.v = dn(base - Jq.v) - 1e-13;
  for (int t = 0; t < 5; t++) { double g0 = cap2->g[t] - (t >= 2 ? i0->g[t - 2] : 0); o->LA.g[t] = g0 - capq->g[t] + J0q->g[t]; o->LB0.g[t] = g0 - Jq.g[t]; }
  o->hasB = T.ok;
  if (T.ok) { o->LB.v = dn(o->LB0.v + T.v) - 1e-13; for (int t = 0; t < 5; t++) o->LB.g[t] = o->LB0.g[t] + T.g[t];
    if (Jq.v - T.v < -1e-9) {
      #pragma omp atomic
      n_neg++; } }
  else {
    #pragma omp atomic
    n_fbT++; }
  /* rule W: c has the extra term E = max(0, V(x2) - V(x_q)), V(x) = pi (x - x^3/3) (PROOF_D section 9).
     E1 >= V(x2) - V(x_q) on the cell (V concave on [0, 1]); Ech >= max(0, E1) on the cell (chord of max(0, .)). */
  o->diag = a < i ? 0 : a > i ? 1 : 2; for (int t = 0; t < 5; t++) o->E1.g[t] = o->Ech.g[t] = 0; o->E1.v = o->Ech.v = 0;
  if (RW && o->diag) { double xq = ND(i), x2 = ND(a); I XQ = ip(xq), X2 = ip(x2);
    I Vq = imul(IPI, isub(XQ, idiv(imul(XQ, isqr(XQ)), ip(3.0)))), V2 = imul(IPI, isub(X2, idiv(imul(X2, isqr(X2)), ip(3.0))));
    o->E1.v = up(up(V2.hi - Vq.lo) + up(up(IPI.hi*(xq + HH[0]))*up(HH[0]*HH[0]))) + 1e-13;
    o->E1.g[0] = -3.14159265358979*(1 - xq*xq); o->E1.g[2] = 3.14159265358979*(1 - x2*x2); if (MUT == 15) { o->E1.v = 0; o->E1.g[0] = o->E1.g[2] = 0; }
    double sp = up(fabs(o->E1.g[0])*HH[0] + fabs(o->E1.g[2])*HH[2])*(1 + 1e-12), umax = up(o->E1.v + sp), umin = dn(o->E1.v - sp);
    if (umax <= 0) o->Ech.v = 0;
    else if (umin >= 0) o->Ech = o->E1;
    else { double lam = up(umax/dn(umax - umin)); o->Ech.v = up(lam*up(o->E1.v - umin)) + 1e-13; o->Ech.g[0] = lam*o->E1.g[0]; o->Ech.g[2] = lam*o->E1.g[2]; } } }
/* the bound of c that is valid on a box inside the cell: lo, hi are its ranges of x_q (index 0) and x2 (index 2) */
static void c_form(const Cell *ce, const double *lo, const double *hi, double *v, double *g){ const Aff *E = 0;
  if (RW && ce->diag == 1) E = &ce->E1;
  else if (RW && ce->diag == 2) { if (lo[2] >= hi[0]) E = &ce->E1; else if (hi[2] <= lo[0]) E = 0; else E = &ce->Ech; }
  *v = ce->C.v + (E ? E->v : 0); for (int t = 0; t < 5; t++) g[t] = ce->C.g[t] + (E ? E->g[t] : 0); }

/* ---------------------------------------------------------------- the domain: q in R, q2 in S(q), z2 >= 0 */
static double emit(const Cell *ce, const double *lo, const double *hi){ double best = -1e300; const Aff *L = &ce->LA; double cen[5], Cv, Cg[5];
  for (int t = 0; t < 5; t++) cen[t] = 0.5*(lo[t] + hi[t]) - ce->p0[t];
  for (int br = 0; br < 3; br++) { const Aff *A = br == 0 ? &ce->LA : br == 1 ? &ce->LB0 : &ce->LB; if (br == 2 && !ce->hasB) continue;
    double v = A->v; for (int t = 0; t < 5; t++) v += A->g[t]*cen[t]; if (v > best) { best = v; L = A; } }
  c_form(ce, lo, hi, &Cv, Cg);
  return box_rule(lo, hi, ce->p0, Cv, Cg, L->v, L->g); }
/* test hooks (mode d only) */
static int DT = 0; static long dt_pts, dt_bad, dt_nsl, dt_slbad, dt_fn, dt_fbad; static double dt_claim, dt_true, dt_emit;
static double RU(void); static double f_float(const double *p);
static int inside(const double *p){ double xq = p[0], rq = p[1], x2 = p[2], y2 = p[3], z2 = p[4], e = 1e-12;
  if (!(xq >= -e && rq >= -e && xq*xq + rq*rq <= 1 + e && x2 >= -e && x2 <= 1 + e && z2 >= -e)) return 0;
  double n2 = x2*x2 + y2*y2 + z2*z2, d2 = (x2 - xq)*(x2 - xq) + (y2 - rq)*(y2 - rq) + z2*z2;
  if (n2 >= 1 - e && d2 <= 1 + e) return 1;                  /* q2 in S(q) */
  return RW && n2 <= 1 + e && x2 >= xq - e; }                /* rule W: q2 in R to the right of q */
/* float: length of the allowed z2 in [zl, zh] at a point of Q */
static double zlen(double xq, double rq, double x2, double y2, double zl, double zh){
  double a = 1 - x2*x2 - y2*y2, b = 1 - (x2 - xq)*(x2 - xq) - (y2 - rq)*(y2 - rq), za = a > 0 ? sqrt(a) : 0, zb = b > 0 ? sqrt(b) : -1, len;
  if (RW && x2 > xq) len = fmin(zh, fmax(za, zb)) - zl; else len = fmin(zh, zb) - fmax(zl, za);
  return len > 0 ? len : 0; }
/* The part of a leaf that the box of emit() leaves out (PROOF_D, Lemma B and section 9).  Q = 4-D box, q in R and
   0 <= x2 <= 1 on it.  zA = sqrt(1 - x2^2 - y2^2) (0 outside the disc), zB = sqrt(1 - (x2-xq)^2 - (y2-rq)^2).
   right = 0: the allowed z are max(zl, zA) <= z <= min(zh, zB).  min(zh, zB) is concave on Q when all corners have zB
   real: it is at least the multilinear interpolant of its corner values.  max(zl, zA) <= max(zl, (|n| - n1 x2 - n2 y2)/n3)
   for any n with n3 > 0 (a plane above the unit ball), convex, so at most the interpolant of its corner values.
   right = 1 (rule W, x2 >= x_q on Q): the allowed z are zl <= z <= min(zh, max(zA, zB)); the length is at least
   min(zh, zA) - zl and at least min(zh, zB) - zl, each bounded by corner values when the corners are real.
   The integral of rho times a multilinear function over Q is vol * (W_lo * mean at rho = lo + W_hi * mean at rho = hi).
   The integrand is at least fmn = Phi(largest c bound, smallest L bound) on the whole leaf. */
static double sliver(const Cell *ce, const double *lo, const double *hi, double zl, double zh, double zc, int right){
  double w[5], cen[5], vol4 = 1, Lb = -1e300, C, Cg[5], lo5[5] = {lo[0], lo[1], lo[2], lo[3], zl}, hi5[5] = {hi[0], hi[1], hi[2], hi[3], zh};
  for (int t = 0; t < 4; t++) { w[t] = hi[t] - lo[t]; cen[t] = 0.5*(lo[t] + hi[t]) - ce->p0[t]; vol4 *= w[t]*(1 - 3e-16); }
  w[4] = zh - zl; cen[4] = 0.5*(zl + zh) - ce->p0[4]; c_form(ce, lo5, hi5, &C, Cg);
  for (int t = 0; t < 5; t++) C += Cg[t]*cen[t] + (MUT == 14 ? -0.5 : 0.5)*fabs(Cg[t])*w[t]*(1 + 1e-12);
  for (int br = 0; br < 3; br++) { const Aff *A = br == 0 ? &ce->LA : br == 1 ? &ce->LB0 : &ce->LB; if (br == 2 && !ce->hasB) continue;
    double v = A->v; for (int t = 0; t < 5; t++) v += A->g[t]*cen[t] - (MUT == 14 ? -0.5 : 0.5)*fabs(A->g[t])*w[t]*(1 + 1e-12); if (v > Lb) Lb = v; }
  C += 1e-12; Lb -= 1e-12; if (!(Lb > 0) || !(C >= 2.0)) return 0;
  double fmn = dn(Glo(C) - Ghi(dn(C + Lb))); if (!(fmn > 0)) return 0;
  double Bs[2] = {0, 0}; int Bok = 1;
  for (int r = 0; r < 2 && Bok; r++) { double rq = r ? hi[1] : lo[1];
    for (int m = 0; m < 8; m++) { double xq = (m & 1) ? hi[0] : lo[0], x2 = (m & 2) ? hi[2] : lo[2], y2 = (m & 4) ? hi[3] : lo[3];
      double dx = up(fabs(x2 - xq)), dy = up(fabs(y2 - rq)), rad = dn(1 - up(up(dx*dx) + up(dy*dy))); if (!(rad >= 0)) { Bok = 0; break; }
      double zb = dn(sqrt(rad)); Bs[r] += zb < zh ? zb : zh; }
    Bs[r] = Bs[r]/8 - 4e-15; }
  double Wl = lo[1]/3 + hi[1]/6, Wh = lo[1]/6 + hi[1]/3, rc = 0.5*(lo[1] + hi[1]), S = -1;
  if (!right) { if (!Bok) return 0;
    double cx = 0.5*(lo[2] + hi[2]), cy = 0.5*(lo[3] + hi[3]), n3 = 1 - cx*cx - cy*cy; n3 = n3 > 0.0025 ? sqrt(n3) : 0.05;
    double nn = up(sqrt(up(up(cx*cx) + up(up(cy*cy) + up(n3*n3))))), As = 0;
    for (int m = 0; m < 4; m++) { double x2 = (m & 1) ? hi[2] : lo[2], y2 = (m & 2) ? hi[3] : lo[3], T = (nn - cx*x2 - cy*y2)/n3 + 1e-12; As += T > zl ? T : zl; }
    As = As/4 + 4e-15; if (MUT == 11) As = zl;
    S = Wl*(Bs[0] - As) + Wh*(Bs[1] - As) - rc*zc - 1e-13; }
  else { double SA = -1, SB = -1, Am = 0; int Aok = 1;
    for (int m = 0; m < 4; m++) { double x2 = (m & 1) ? hi[2] : lo[2], y2 = (m & 2) ? hi[3] : lo[3], rad = dn(1 - up(up(x2*x2) + up(y2*y2))); if (!(rad >= 0)) { Aok = 0; break; }
      double za = dn(sqrt(rad)); Am += za < zh ? za : zh; }
    if (Aok) SA = rc*(Am/4 - 4e-15 - zl);
    if (Bok) SB = Wl*(Bs[0] - zl) + Wh*(Bs[1] - zl);
    if (MUT == 18 && Aok && Bok) SA = SA + SB + rc*zl;
    S = (SA > SB ? SA : SB) - rc*zc - 1e-13; }
  if (DT) { /* float value of the same quantity: integral of rho * (allowed z length) over Q, minus the core */
    int n = 6; double tr = 0; for (int i0 = 0; i0 < n; i0++) for (int i1 = 0; i1 < n; i1++) for (int i2 = 0; i2 < n; i2++) for (int i3 = 0; i3 < n; i3++) {
      double xq = lo[0] + w[0]*(i0 + 0.5)/n, rq = lo[1] + w[1]*(i1 + 0.5)/n, x2 = lo[2] + w[2]*(i2 + 0.5)/n, y2 = lo[3] + w[3]*(i3 + 0.5)/n;
      tr += rq*zlen(xq, rq, x2, y2, zl, zh); }
    tr = tr/(n*n*n*n) - rc*zc; double cl = S > 0 ? S : 0;
    dt_nsl++; dt_claim += cl*vol4; dt_true += tr*vol4; if (cl > tr + 0.02*rc*w[4] + 1e-9) dt_slbad++;
    if (cl > 0 && RU() < 0.02) { double p[5]; int tries = 0; do { for (int t = 0; t < 4; t++) p[t] = lo[t] + w[t]*RU(); p[4] = zl + w[4]*RU(); } while (!inside(p) && ++tries < 200);
      if (tries < 200) { dt_fn++; if (f_float(p) < fmn - 1e-7) dt_fbad++; } } }
  return S > 0 ? fmn*S*vol4*(1 - 1e-12) : 0; }
/* 4-D box in (x_q, rho_q, x2, y2); the z-range that is inside the domain for ALL its points is cut out exactly */
static double rec(const Cell *ce, double *lo, double *hi, double zl, double zh, int depth){
  if (lo[0]*lo[0] + lo[1]*lo[1] >= 1 - 1e-13) return 0;
  int qin = up(up(hi[0]*hi[0]) + up(hi[1]*hi[1])) <= 1;
  double ymn = (lo[3] <= 0 && hi[3] >= 0) ? 0 : fmin(fabs(lo[3]), fabs(hi[3])), ymx = fmax(fabs(lo[3]), fabs(hi[3]));
  double dxM = up(fmax(fabs(hi[2] - lo[0]), fabs(lo[2] - hi[0]))), dyM = up(fmax(fabs(hi[3] - lo[1]), fabs(lo[3] - hi[1])));
  double dxm = fmax(0.0, fmax(lo[2] - hi[0], lo[0] - hi[2])), dym = fmax(0.0, fmax(lo[3] - hi[1], lo[1] - hi[3]));
  /* side 1: x2 >= x_q on the box; 0: x2 <= x_q on the box; 2: neither.  Without rule W always 0. */
  int side = !RW ? 0 : lo[2] >= hi[0] ? 1 : hi[2] <= lo[0] ? 0 : 2;
  /* can the box meet the domain? (float, generous; dropping is always allowed) */
  double rB = 1 - dxm*dxm - dym*dym, zBb = rB > 1e-13 ? sqrt(rB) : -1, rA = 1 - hi[2]*hi[2] - ymx*ymx, zAb = rA > 0 ? sqrt(rA) : 0;
  int poss_s = zBb > 0 && fmax(zl, zAb) < fmin(zh, zBb) - 1e-13, poss_r = side != 0 && lo[2]*lo[2] + ymn*ymn + zl*zl < 1 - 1e-13;
  if (!poss_s && !poss_r) return 0;
  /* worst case over the box: |q2| >= 1 needs z >= zA (largest zA), |q2 - q| <= 1 needs z <= zB (smallest zB) */
  double rAw = up(1 - dn(dn(lo[2]*lo[2]) + dn(ymn*ymn))), zA = rAw > 0 ? up(sqrt(rAw)) : 0;
  if (MUT == 10) { rAw = 1 - hi[2]*hi[2] - ymx*ymx; zA = rAw > 0 ? sqrt(rAw) : 0; }
  double rBw = dn(1 - up(up(dxM*dxM) + up(dyM*dyM))), zB = rBw > 0 ? dn(sqrt(rBw)) : -1;
  double z0 = fmax(zl, zA), z1 = fmin(zh, zB); int right = 0, cfail = zB < 0;
  if (side == 1 || (MUT == 17 && side == 2)) {       /* rule W, x2 >= x_q: z <= max(zA, zB) is allowed; smallest zA */
    double rAm = dn(1 - up(up(hi[2]*hi[2]) + up(ymx*ymx))), zAm = rAm > 0 ? dn(sqrt(rAm)) : 0; if (MUT == 16) zAm = zA;
    right = 1; z0 = zl; z1 = fmin(zh, fmax(zAm, zB)); cfail = zB < 0 && !(rAm > 0); }
  int full = qin && z0 <= zl && z1 >= zh && lo[2] >= 0 && hi[2] <= 1;
  int deeper = depth >= DEPTH && ((!qin && depth < DEPTH + QX) || (qin && side == 2 && depth < DEPTH + DX) || (qin && side != 2 && cfail && depth < DEPTH + ZX));
  if (full || (depth >= DEPTH && !deeper)) { if (!qin || lo[2] < 0 || hi[2] > 1) return 0;
    double core = 0, zc = 0;
    if (z1 > z0) { double L5[5] = {lo[0], lo[1], lo[2], lo[3], z0}, H5[5] = {hi[0], hi[1], hi[2], hi[3], z1}; core = emit(ce, L5, H5); zc = up(z1 - z0);
      if (DT) { for (int k = 0; k < 4; k++) { double p[5]; for (int t = 0; t < 5; t++) p[t] = k < 2 ? (RU() < 0.5 ? L5[t] : H5[t]) : L5[t] + (H5[t] - L5[t])*RU(); dt_pts++; if (!inside(p)) dt_bad++; }
        dt_emit += 0.5*(lo[1] + hi[1])*(hi[0] - lo[0])*(hi[1] - lo[1])*(hi[2] - lo[2])*(hi[3] - lo[3])*(z1 - z0); } }
    if (full || !SLIV) return core;
    return core + sliver(ce, lo, hi, zl, zh, zc, right); }
  double sum = 0, mid[4]; for (int t = 0; t < 4; t++) mid[t] = 0.5*(lo[t] + hi[t]);
  if (depth >= DEPTH && (!qin || side == 2)) {   /* q straddles the unit circle: split in (x_q, rho_q) only; the box straddles x2 = x_q: in (x_q, x2) only */
    int d2 = qin ? 2 : 1;
    for (int msk = 0; msk < 4; msk++) { double l2[4] = {lo[0], lo[1], lo[2], lo[3]}, h2[4] = {hi[0], hi[1], hi[2], hi[3]};
      if (msk & 1) l2[0] = mid[0]; else h2[0] = mid[0]; if (msk & 2) l2[d2] = mid[d2]; else h2[d2] = mid[d2]; sum += rec(ce, l2, h2, zl, zh, depth + 1); }
    return sum; }
  for (int msk = 0; msk < 16; msk++) { double l2[4], h2[4]; for (int t = 0; t < 4; t++) { if (msk >> t & 1) { l2[t] = mid[t]; h2[t] = hi[t]; } else { l2[t] = lo[t]; h2[t] = mid[t]; } }
    sum += rec(ce, l2, h2, zl, zh, depth + 1); }
  return sum; }
static inline int active(int i, int j, int a, int b, int c){   /* can the cell meet the domain? (float, generous) */
  if (i < 0 || j < 0 || a < 0 || c < 0 || i >= N || j >= N || a >= N || c >= N) return 0;
  double x0 = i*h, r0 = j*h; if (x0*x0 + r0*r0 >= 1) return 0;
  double X0 = a*h, Y0 = b*h, Z0 = c*h, X1 = X0 + h, Y1 = Y0 + h, Z1 = Z0 + h;
  double ymx = fmax(fabs(Y0), fabs(Y1)), ymn = (Y0 <= 0 && Y1 >= 0) ? 0 : fmin(fabs(Y0), fabs(Y1));
  if (RW && a >= i && X0*X0 + ymn*ymn + Z0*Z0 < 1) return 1;          /* rule W: q2 in R to the right of q */
  if (X1*X1 + ymx*ymx + Z1*Z1 <= 1) return 0;
  double dx = fmax(0.0, fmax(X0 - (x0 + h), x0 - X1)), dy = fmax(0.0, fmax(Y0 - (r0 + h), r0 - Y1));
  if (dx*dx + dy*dy + Z0*Z0 >= 1) return 0; return 1; }

/* ---------------------------------------------------------------- float reference (pointwise test only) */
static double lensf(double r1, double r2, double d){ if (r1 <= 0 || r2 <= 0) return 0; if (d >= r1 + r2) return 0; double m = r1 < r2 ? r1 : r2;
  if (d <= fabs(r1 - r2)) return M_PI*m*m; double c1 = (d*d + r1*r1 - r2*r2)/(2*d*r1), c2 = (d*d + r2*r2 - r1*r1)/(2*d*r2);
  double pr = (-d + r1 + r2)*(d + r1 - r2)*(d - r1 + r2)*(d + r1 + r2); return r1*r1*acos(c1) + r2*r2*acos(c2) - 0.5*sqrt(pr > 0 ? pr : 0); }
static double radf(double s, double x){ double t = 1 - (s - x)*(s - x); return t > 0 ? sqrt(t) : 0; }
static double Jf(double x1, double x2, double d, double sa, double sb){ int n = 4000; double sum = 0;       /* midpoint in an angle variable */
  for (int k = 0; k < n; k++) { double th = M_PI*(k + 0.5)/n, s = 0.5*(sa + sb) - 0.5*(sb - sa)*cos(th); sum += lensf(radf(s, x1), radf(s, x2), d)*sin(th); }
  return sum*0.5*(sb - sa)*M_PI/n; }
static double chordf(double s, double y, double xq, double rq, double x2, double y2, double z2){
  double a = 1 - s*s - y*y, b = 1 - (s - xq)*(s - xq) - (y - rq)*(y - rq), c = 1 - (s - x2)*(s - x2) - (y - y2)*(y - y2); if (a <= 0 || b <= 0 || c <= 0) return 0;
  double w = sqrt(a < b ? a : b), w2 = sqrt(c), t = fmin(w, z2 + w2) - fmax(-w, z2 - w2); return t > 0 ? t : 0; }
static int T3N = 700;
static double T3f(double xq, double rq, double x2, double y2, double z2){ int n = T3N; double sa = fmax(fmax(xq, x2), 0.0) - 1, sum = 0; if (sa >= 0) return 0;
  double ya = fmax(-1.0, fmax(rq - 1, y2 - 1)), yb = fmin(1.0, fmin(rq + 1, y2 + 1)); if (yb <= ya) return 0;
  for (int k = 0; k < n; k++) { double s = sa*(1 - (k + 0.5)/n); for (int l = 0; l < n; l++) sum += chordf(s, ya + (yb - ya)*(l + 0.5)/n, xq, rq, x2, y2, z2); }
  return sum*(-sa)/n*(yb - ya)/n; }
static void cL_float(const double *p, double *c, double *LA, double *LB0, double *LB){ double xq = p[0], rq = p[1], x2 = p[2], y2 = p[3], z2 = p[4];
  double J0 = Jf(0, xq, rq, xq - 1, 0), J2 = x2 > 0 ? Jf(0, xq, rq, 0, x2) : 0, I0 = Jf(0, x2, hypot(y2, z2), x2 - 1, 0), Jq = Jf(xq, x2, hypot(y2 - rq, z2), fmax(xq, x2) - 1, 0);
  double T3 = T3f(xq, rq, x2, y2, z2), slabx = M_PI*(x2 - (pow(x2 - xq, 3) + pow(xq, 3))/3), capx = M_PI*(2 - 3*xq + xq*xq*xq)/3, cap2x = M_PI*(2 - 3*x2 + x2*x2*x2)/3;
  *c = 4*M_PI/3 - J0 + slabx - J2; if (RW && x2 > xq) *c += M_PI*((x2 - x2*x2*x2/3) - (xq - xq*xq*xq/3));
  *LA = cap2x - I0 - (capx - J0); *LB0 = cap2x - I0 - Jq; *LB = *LB0 + T3; }
static double Gf(double c){ int n = 2000; double sum = 0, hh = 2.5/n;            /* Simpson */
  for (int k = 0; k <= n; k++) { double r = k*hh, r3 = r*r*r, v = r3*r3*exp(-c*r3); sum += (k == 0 || k == n) ? v : (k & 1) ? 4*v : 2*v; } return sum*hh/3; }
static double f_float(const double *p){ double c, la, lb0, lb; cL_float(p, &c, &la, &lb0, &lb); return Gf(c) - Gf(c + lb); }
static unsigned long long rs = 88172645463325252ULL;
static double RU(void){ rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return (rs >> 11)*(1.0/9007199254740992.0); }

int main(int argc, char **argv){
  if (argc < 2) { fprintf(stderr, "usage: c2nd N [p ncell npt]\n"); return 1; }
  N = atoi(argv[1]); h = 1.0/N; char *e; int hn = 1, hd = N;
  /* H=m/d sets the cell side to m/d (d a power of two) with N cells per axis, N*h >= 1; then all grid points are exact */
  if ((e = getenv("H"))) { if (sscanf(e, "%d/%d", &hn, &hd) != 2 || hn < 1 || hd < 1) { fprintf(stderr, "bad H\n"); return 1; } h = (double)hn/hd; }
  if ((hd & (hd - 1)) || hn > 4096 || N*h < 1 || N > 400) { fprintf(stderr, "the cell side must be m/2^k with N*h >= 1 (grid points must be exact doubles)\n"); return 1; }
  if ((e = getenv("K"))) K = atoi(e); if ((e = getenv("DSUB"))) DSUB = atoi(e); if ((e = getenv("MJ"))) MJ = atoi(e);
  if ((e = getenv("RULE"))) RW = e[0] == 'W'; if ((e = getenv("DX"))) DX = atoi(e);
  if ((e = getenv("QX"))) QX = atoi(e); if ((e = getenv("ZX"))) ZX = atoi(e); if ((e = getenv("MUT"))) MUT = atoi(e); if ((e = getenv("SLIV"))) SLIV = atoi(e);
  if ((e = getenv("MT"))) MT = atoi(e); if ((e = getenv("NYT"))) NYT = atoi(e); if ((e = getenv("DEPTH"))) DEPTH = atoi(e);
  if (K < 3 || (DSUB & (DSUB - 1)) || DSUB < 2 || MT > 64 || NYT > 64 || MJ > 4000 || MJ < 2 || MT < 2) { fprintf(stderr, "bad settings\n"); return 1; }
  for (int t = 0; t < 5; t++) HH[t] = 0.5*h;
  for (int j = 0; j <= MT; j++) { double t = (double)j/MT; US[j] = t*t; } for (int k = 0; k < NYT; k++) UY[k] = 0.5*(1 - cos(M_PI*k/(NYT - 1)));
  int ptest = argc > 2 && (argv[2][0] == 'p' || argv[2][0] == 'd'), dtest = argc > 2 && argv[2][0] == 'd';
  if (MUT && argc <= 2) { fprintf(stderr, "MUT is for the tests only\n"); return 1; }
  if (argc > 2 && argv[2][0] == 'f') { double p[5];          /* float values of c and L at points read from stdin */
    while (scanf("%lf %lf %lf %lf %lf", p, p + 1, p + 2, p + 3, p + 4) == 5) { double c, la, lb0, lb; cL_float(p, &c, &la, &lb0, &lb); printf("%.6f %.6f %.6f %.6f\n", c, lb, la, lb0); }
    return 0; }
  if (argc > 2 && argv[2][0] == 'm') {                        /* float Monte Carlo value of the whole gain (no certificate) */
    long ns = argc > 3 ? atol(argv[3]) : 400000, nin = 0; double s1 = 0, s2 = 0; T3N = 160;
    #pragma omp parallel reduction(+:s1,s2,nin)
    { unsigned long long st = 88172645463325252ULL ^ (0x9E3779B97F4A7C15ULL*(omp_get_thread_num() + 1));
      #pragma omp for schedule(dynamic, 1000)
      for (long k = 0; k < ns; k++) { double p[5]; for (int t = 0; t < 5; t++) { st ^= st << 13; st ^= st >> 7; st ^= st << 17; p[t] = (st >> 11)*(1.0/9007199254740992.0); }
        p[3] = 3*p[3] - 1; if (!inside(p)) continue; double c, la, lb0, lb; cL_float(p, &c, &la, &lb0, &lb); if (lb < 0) lb = 0;
        double v = 4*M_PI*p[1]*(Gf(c) - Gf(c + lb))*3.0; s1 += v; s2 += v*v; nin++; } }
    double mean = s1/ns, sd = sqrt((s2/ns - mean*mean)/ns);
    printf("float Monte Carlo, %s: gain = %.6f +- %.6f (%ld samples, %ld in the domain)\n", RW ? "rule W" : "second point in S(q)", mean, sd, ns, nin); return 0; }
  if (argc > 2 && argv[2][0] == 'r') {                        /* the cell rule against Gauss-Legendre quadrature of rho * Phi(c bound, L bound) */
    static const double gx[5] = {-0.906179845938664, -0.538469310105683, 0, 0.538469310105683, 0.906179845938664}, gw[5] = {0.236926885056189, 0.478628670499366, 0.568888888888889, 0.478628670499366, 0.236926885056189};
    int nb = argc > 3 ? atoi(argv[3]) : 300, used = 0, bad = 0; double rmax = 0, rmin = 1e9;
    for (int it = 0; it < nb; it++) { double lo[5], hi[5], p0[5], a[5], b[5], sc = RU() < 0.5 ? 1.0 : 0.25;
      for (int t = 0; t < 5; t++) { lo[t] = RU(); hi[t] = lo[t] + sc*h*(0.3 + 0.7*RU()); p0[t] = lo[t] + (hi[t] - lo[t])*RU(); a[t] = 6*(RU() - 0.5); b[t] = 6*(RU() - 0.5); }
      double Cv = 2.3 + 2.5*RU(), Lv = 0.02 + RU()*RU(), rule = box_rule(lo, hi, p0, Cv, a, Lv, b); if (!(rule > 0)) continue;
      double q = 0; int id[5];
      for (id[0] = 0; id[0] < 5; id[0]++) for (id[1] = 0; id[1] < 5; id[1]++) for (id[2] = 0; id[2] < 5; id[2]++) for (id[3] = 0; id[3] < 5; id[3]++) for (id[4] = 0; id[4] < 5; id[4]++) {
        double c = Cv, L = Lv, wt = 1, rho = 0; for (int t = 0; t < 5; t++) { double x = 0.5*(lo[t] + hi[t]) + 0.5*(hi[t] - lo[t])*gx[id[t]]; c += a[t]*(x - p0[t]); L += b[t]*(x - p0[t]); wt *= 0.5*(hi[t] - lo[t])*gw[id[t]]; if (t == 1) rho = x; }
        q += wt*rho*(Gf(c) - Gf(c + L)); }
      used++; double r = rule/q; if (r > rmax) rmax = r; if (r < rmin) rmin = r; if (rule > q*(1 + 1e-7)) bad++; }
    printf("cell rule: boxes %d, rule above the quadrature value %d times; rule/quadrature between %.6f and %.6f\n", used, bad, rmin, rmax); return 0; }
  double t0 = omp_get_wtime(); build_tables(); fprintf(stderr, "tables: %.0f s\n", omp_get_wtime() - t0);
  NYD = 3*N + 2*K; long nT = (long)NX*NX*NX*NYD*NX, nQ = (long)NX*NYD*NX;
  I0T = malloc(sizeof(I0c)*nQ);
  #pragma omp parallel for schedule(dynamic, 1)
  for (int a = 0; a < N; a++) for (int b = -N; b < 2*N; b++) for (int c = 0; c < N; c++) { Aff o; i0_aff(a, b, c, &o);
    I0c *p = &I0T[qix(a, b, c)]; p->ok = o.ok;
    /* stored in single precision: value rounded up, gradient as is (the stored numbers define the bound; the
       loss of the gradient digits is covered by 1e-6 on the value) */
    p->v = nextafterf((float)(o.v + 1e-6), 1e30f); for (int t = 0; t < 3; t++) p->g[t] = (float)o.g[2 + t];
    for (int t = 0; t < 3; t++) p->v += (float)(fabs(o.g[2 + t] - (double)p->g[t])*0.5*h); p->v = nextafterf(p->v, 1e30f); }
  fprintf(stderr, "I0 bounds: %.0f s\n", omp_get_wtime() - t0);
  TT = malloc(sizeof(float)*nT); TM = calloc(nT, 1); if (!TT || !TM) { fprintf(stderr, "no memory for %ld T nodes\n", nT); return 1; }
  #pragma omp parallel for schedule(dynamic, 1)
  for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) for (int a = 0; a < N; a++) for (int b = -N; b < 2*N; b++) for (int c = 0; c < N; c++) if (active(i, j, a, b, c)) {
    TM[tix(i, j, a, b, c)] = 1; TM[tix(i - 3, j, a, b, c)] = 1; TM[tix(i + 3, j, a, b, c)] = 1; TM[tix(i, j - 3, a, b, c)] = 1; TM[tix(i, j + 3, a, b, c)] = 1;
    TM[tix(i, j, a - 3, b, c)] = 1; TM[tix(i, j, a + 3, b, c)] = 1; TM[tix(i, j, a, b - 3, c)] = 1; TM[tix(i, j, a, b + 3, c)] = 1; TM[tix(i, j, a, b, c - 3)] = 1; TM[tix(i, j, a, b, c + 3)] = 1; }
  long nmark = 0;
  #pragma omp parallel for schedule(dynamic, 1) reduction(+:nmark)
  for (int i = -K; i < N + K; i++) for (int j = -K; j < N + K; j++) for (int a = -K; a < N + K; a++) for (int b = -N - K; b < 2*N + K; b++) for (int c = -K; c < N + K; c++) {
    long ix = tix(i, j, a, b, c); TT[ix] = 0; if (!TM[ix]) continue; nmark++;
    if (ptest) continue;
    double T = Tnode(ND(i), ND(j), ND(a), ND(b), ND(c)); if (T > 0) { float f = (float)cbrt(T*(1 - 1e-6)); TT[ix] = f > 0 ? f : 0; } }
  fprintf(stderr, "T nodes: %ld, %.0f s\n", nmark, omp_get_wtime() - t0);
  if (dtest) { int ncell = argc > 3 ? atoi(argv[3]) : 200; double mc = 0, em = 0; DT = 1;
    for (int it = 0; it < ncell; it++) { int i, j, a, b, c;
      do { i = (int)(RU()*N); j = (int)(RU()*N); a = (int)(RU()*N); b = (int)(RU()*3*N) - N; c = (int)(RU()*N); } while (!active(i, j, a, b, c));
      static const int di[11][5] = {{0,0,0,0,0},{-3,0,0,0,0},{3,0,0,0,0},{0,-3,0,0,0},{0,3,0,0,0},{0,0,-3,0,0},{0,0,3,0,0},{0,0,0,-3,0},{0,0,0,3,0},{0,0,0,0,-3},{0,0,0,0,3}};
      for (int k = 0; k < 11; k++) { int I5[5] = {i + di[k][0], j + di[k][1], a + di[k][2], b + di[k][3], c + di[k][4]};
        double T = Tnode(ND(I5[0]), ND(I5[1]), ND(I5[2]), ND(I5[3]), ND(I5[4])); TT[tix(I5[0], I5[1], I5[2], I5[3], I5[4])] = T > 0 ? (float)cbrt(T*(1 - 1e-6)) : 0; }
      Aff J0q, capq, slab, J2a, cap2; Cell ce; q_level(i, j, &J0q, &capq); x2_level(i, j, a, &slab, &J2a, &cap2); cell_aff(i, j, a, b, c, &J0q, &capq, &slab, &J2a, &cap2, &ce);
      double lo[4] = {i*h, j*h, a*h, b*h}, hi[4] = {(i + 1)*h, (j + 1)*h, (a + 1)*h, (b + 1)*h}; rec(&ce, lo, hi, c*h, (c + 1)*h, 0);
      int nm = 20000; double acc = 0; for (int s = 0; s < nm; s++) { double p[5] = {lo[0] + h*RU(), lo[1] + h*RU(), lo[2] + h*RU(), lo[3] + h*RU(), (c + RU())*h}; if (inside(p)) acc += p[1]; }
      mc += acc/nm*h*h*h*h*h; }
    em = dt_emit + dt_claim;
    printf("boxes: %ld test points, %ld outside the domain\n", dt_pts, dt_bad);
    printf("left-out parts: %ld leaves; claimed weight %.6e, float value %.6e; claim above float value in %ld leaves\n", dt_nsl, dt_claim, dt_true, dt_slbad);
    printf("fmin: %ld points, %ld with f below fmin\n", dt_fn, dt_fbad);
    printf("covered weight %.6e of %.6e (Monte Carlo): %.2f%%\n", em, mc, 100*em/mc); return 0; }
  if (ptest) {
    int ncell = argc > 3 ? atoi(argv[3]) : 200, npt = argc > 4 ? atoi(argv[4]) : 20; long nv[8] = {0}, nt[8] = {0}; double worst[8] = {0};
    const char *nm[8] = {"c upper", "L, branch A", "L, branch B0", "L, branch B", "c upper, form of a small box", "Jq upper (linear)", "J0(q2) upper (linear)", "T node value"};
    for (int it = 0; it < ncell; it++) { int i, j, a, b, c;
      do { i = (int)(RU()*N); j = (int)(RU()*N); a = (int)(RU()*N); b = (int)(RU()*3*N) - N; c = (int)(RU()*N); } while (!active(i, j, a, b, c));
      static const int di[11][5] = {{0,0,0,0,0},{-3,0,0,0,0},{3,0,0,0,0},{0,-3,0,0,0},{0,3,0,0,0},{0,0,-3,0,0},{0,0,3,0,0},{0,0,0,-3,0},{0,0,0,3,0},{0,0,0,0,-3},{0,0,0,0,3}};
      for (int k = 0; k < 11; k++) { int I5[5] = {i + di[k][0], j + di[k][1], a + di[k][2], b + di[k][3], c + di[k][4]};
        double T = Tnode(ND(I5[0]), ND(I5[1]), ND(I5[2]), ND(I5[3]), ND(I5[4])); TT[tix(I5[0], I5[1], I5[2], I5[3], I5[4])] = T > 0 ? (float)cbrt(T*(1 - 1e-6)) : 0;
        if (k == 0) { double Tf = T3f(ND(i), ND(j), ND(a), ND(b), ND(c)); nt[7]++; if (T > Tf + 2e-5) nv[7]++; if (Tf > 1e-4 && Tf - T > worst[7]) worst[7] = Tf - T; } }
      Aff J0q, capq, slab, J2a, cap2; Cell ce; q_level(i, j, &J0q, &capq); x2_level(i, j, a, &slab, &J2a, &cap2); cell_aff(i, j, a, b, c, &J0q, &capq, &slab, &J2a, &cap2, &ce);
      for (int s = 0; s < npt; s++) { double p[5], D[5]; for (int t = 0; t < 5; t++) { D[t] = (RU() - 0.5)*h; if (s < 2) D[t] = (s ? 0.5 : -0.5)*h*(RU() < 0.5 ? 1 : -1); p[t] = ce.p0[t] + D[t]; }
        double cx, LAx, LB0x, LBx, tol = 3e-5; cL_float(p, &cx, &LAx, &LB0x, &LBx);
        double cb, cg[5], cb2, cg2[5], clo[5] = {i*h, j*h, a*h, b*h, c*h}, chi[5] = {(i + 1)*h, (j + 1)*h, (a + 1)*h, (b + 1)*h, (c + 1)*h};
        c_form(&ce, clo, chi, &cb, cg); c_form(&ce, p, p, &cb2, cg2);       /* the form for the whole cell, and the form for a box that holds only p */
        double la = ce.LA.v, lb0 = ce.LB0.v, lb = ce.LB.v; for (int t = 0; t < 5; t++) { cb += cg[t]*D[t]; cb2 += cg2[t]*D[t]; la += ce.LA.g[t]*D[t]; lb0 += ce.LB0.g[t]*D[t]; lb += ce.LB.g[t]*D[t]; }
        nt[4]++; if (cx > cb2 + tol) nv[4]++; if (cb2 - cx > worst[4]) worst[4] = cb2 - cx;
        nt[0]++; if (cx > cb + tol) nv[0]++; if (cb - cx > worst[0]) worst[0] = cb - cx;
        nt[1]++; if (LAx < la - tol) nv[1]++; if (LAx - la > worst[1]) worst[1] = LAx - la;
        nt[2]++; if (LB0x < lb0 - tol) nv[2]++; if (LB0x - lb0 > worst[2]) worst[2] = LB0x - lb0;
        if (ce.hasB) { nt[3]++; if (LBx < lb - tol) nv[3]++; if (LBx - lb > worst[3]) worst[3] = LBx - lb; } } }
    for (int k = 0; k < 8; k++) if (nt[k]) printf("%-24s tests %8ld  violations %6ld  largest slack %.3e\n", nm[k], nt[k], nv[k], worst[k]);
    printf("fallbacks: J0 %ld, J2 %ld, Jq %ld, T %ld; negative Jq - T: %ld\n", n_fbJ0, n_fbJ2, n_fbJq, n_fbT, n_neg);
    return 0; }
  /* ---- the certificate ---- */
  double *part = calloc(N, sizeof(double)); char *done = calloc(N, 1); const char *ck = getenv("CK"); char tag[256];
  snprintf(tag, sizeof tag, "# c2nd-3 N %d h %d/%d K %d DSUB %d MJ %d MT %d NYT %d DEPTH %d SLIV %d QX %d ZX %d", N, hn, hd, K, DSUB, MJ, MT, NYT, DEPTH, SLIV, QX, ZX);
  if (RW) snprintf(tag + strlen(tag), sizeof tag - strlen(tag), " RULE W DX %d", DX);
  if (ck) { FILE *f = fopen(ck, "r"); if (f) { char line[512]; if (fgets(line, sizeof line, f)) { line[strcspn(line, "\n")] = 0; if (strcmp(line, tag)) { fprintf(stderr, "checkpoint has other settings:\n%s\n%s\n", line, tag); return 1; }
        int i; double v; long nr = 0; while (fscanf(f, "%d %la", &i, &v) == 2) if (i >= 0 && i < N) { part[i] = v; done[i] = 1; nr++; } fprintf(stderr, "resumed %ld rows\n", nr); } fclose(f); }
    else { f = fopen(ck, "w"); fprintf(f, "%s\n", tag); fclose(f); } }
  long ncell = 0, nboxB = 0;
  #pragma omp parallel for schedule(dynamic, 1) reduction(+:ncell)
  for (int i = 0; i < N; i++) { if (done[i]) continue; double sum = 0;
    for (int j = 0; j < N; j++) { if ((i*h)*(i*h) + (j*h)*(j*h) >= 1) continue; Aff J0q, capq; q_level(i, j, &J0q, &capq);
      for (int a = 0; a < N; a++) { Aff slab, J2a, cap2; x2_level(i, j, a, &slab, &J2a, &cap2);
        for (int b = -N; b < 2*N; b++) for (int c = 0; c < N; c++) { if (!active(i, j, a, b, c)) continue;
          Cell ce; cell_aff(i, j, a, b, c, &J0q, &capq, &slab, &J2a, &cap2, &ce); ncell++;
          double lo[4] = {i*h, j*h, a*h, b*h}, hi[4] = {(i + 1)*h, (j + 1)*h, (a + 1)*h, (b + 1)*h};
          double v = rec(&ce, lo, hi, c*h, (c + 1)*h, 0); sum += v*(1 - 1e-15); } } }
    part[i] = sum*(1 - 1e-7);
    #pragma omp critical
    { done[i] = 1; if (ck) { FILE *f = fopen(ck, "a"); fprintf(f, "%d %a\n", i, part[i]); fclose(f); } fprintf(stderr, "row %d done, %.0f s\n", i, omp_get_wtime() - t0); } }
  (void)nboxB; double tot = 0; for (int i = 0; i < N; i++) tot += part[i]; tot = tot*(1 - 1e-12)*4*3.14159265358979;   /* 4 pi rounded down */
  printf("N = %d, h = %d/%d, K = %d, DSUB = %d, MJ = %d, MT = %d, NYT = %d, DEPTH = %d, SLIV = %d, QX = %d, ZX = %d\n", N, hn, hd, K, DSUB, MJ, MT, NYT, DEPTH, SLIV, QX, ZX);
  if (RW) printf("rule W (second point = leftmost point of W(q)), DX = %d\n", DX); else printf("second point = leftmost point of S(q)\n");
  printf("cells %ld; fallbacks: J0 %ld, J2 %ld, Jq %ld, T (no linear bound) %ld; negative Jq - T: %ld\n", ncell, n_fbJ0, n_fbJ2, n_fbJq, n_fbT, n_neg);
  printf("gain >= %.10f (exact double %a)\nbeta_3 <= %.10f\n", tot, tot, 0.6721159872 - tot + 1e-10);
  printf("time %.0f s\n", omp_get_wtime() - t0);
  return 0; }
