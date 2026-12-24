/* Rigorous upper bound for
 *   Rej_bound = K10 int_0^1 dt int_{-1/2}^{t/2} dc t^2 sigma(t,c) int_{Z_1(t,c)} (a(t) + E2 + Ez)^(-10/3) dzeta,
 *   K10 = 8 pi^2 Gamma(10/3)/3.
 * Coordinates:
 *   outer: c = -1/2 + u (t+1)/2, (t,u) in [0,1]^2, dc = (t+1)/2 du; uniform Nt x Nu grid of cells.
 *   inner: spherical coordinates about y2 = (1,0,0):  zeta = y2 + r w,  w = (mu, nu cos beta, nu sin beta),
 *          nu = sqrt(1-mu^2), r^3 = t^3 + (1-t^3) q;  dzeta = r^2 dr dmu dbeta = (1-t^3)/3 dq dmu dbeta.
 *          q in [0,1] encodes t < r < 1 exactly; beta = pi b, b in [0,1] is the half zeta3 >= 0 (reflection
 *          zeta3 -> -zeta3 gives the factor 2).  |zeta|^2 = 1 + 2 r mu + r^2, so |zeta| >= 1 <=> 2 mu + r >= 0;
 *          |zeta - y1|^2 = D12^2 + 2 r (mu (1 - t c) - nu cos(beta) t sqrt(1-c^2)) + r^2,  D12^2 = 1 + t^2 - 2 t c.
 *   Then Rej_bound = K10 * 2 pi * int dt du [t^2 sigma (t+1)/2 (1-t^3)/3] int dq dmu db 1_{Z_1} U^(-10/3).
 * Output S >= int dt du [..] int dq dmu db 1_{Z_1} U^(-10/3)  (the factor K10 * 2 pi is applied in arb).
 * Usage: rej_final Nt Nu tau Dmax PDmax Msub part nparts [Doff]; certified run: 128 64 0.05 5 0 16 {0,1} 2 0.
 * Per (cell, zeta box) the contribution is the minimum of three valid upper bounds (see CHECK.md):
 *   (i)  sup bound   W * vol * volfac * sup U^(-10/3)   (volfac: box clipped by mu >= -r/2 and cos(beta) <= gmax)
 *   (ii) x-mean-value bound (box inside Z_1 for the whole cell), times W
 *   (iii) 5D mean-value bound in (q,mu,b,t,u) with weight moments W0, W1, M1 (eval5).
 * Basic sup bound: S <= sum_cells W_cell * sum_boxes vol * sup_{cell x box, in Z_1} U^(-10/3),
 *   W_cell >= int_cell t^2 sigma (t+1)/2 (1-t^3)/3 dt du (upper Riemann sum, monotone factors),
 *   U >= a(t0) + E2lo(cell) + Ezlo(box, cell).
 * Floating point: FE_UPWARD throughout, lower bounds by negation; all enclosures outward rounded.
 * cos(beta) at dyadic beta = pi k/2^m from a rigorous interval Taylor series (no libm trig).
 * Compile: gcc -O2 -frounding-math -ffp-contract=off  (never -ffast-math).
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <fenv.h>

typedef struct { double lo, hi; } I;
static inline double add_dn(double a, double b) { return -((-a) - b); }
static inline double sub_dn(double a, double b) { return -(b - a); }
static inline double mul_dn(double a, double b) { return -((-a) * b); }
static inline double div_dn(double a, double b) { return -((-a) / b); }
static inline double sqrt_dn(double a) { if (a <= 0) return 0.0; return nextafter(sqrt(a), 0.0); }
static inline I ipt(double x) { I r = {x, x}; return r; }
static inline I iv(double a, double b) { I r = {a, b}; return r; }
static inline I iadd(I a, I b) { I r = { add_dn(a.lo, b.lo), a.hi + b.hi }; return r; }
static inline I isub(I a, I b) { I r = { sub_dn(a.lo, b.hi), a.hi - b.lo }; return r; }
static inline I imul(I a, I b) {
  double l1 = mul_dn(a.lo, b.lo), l2 = mul_dn(a.lo, b.hi), l3 = mul_dn(a.hi, b.lo), l4 = mul_dn(a.hi, b.hi);
  double h1 = a.lo * b.lo, h2 = a.lo * b.hi, h3 = a.hi * b.lo, h4 = a.hi * b.hi;
  I r = { fmin(fmin(l1, l2), fmin(l3, l4)), fmax(fmax(h1, h2), fmax(h3, h4)) }; return r;
}
static inline I idivpos(I a, I b) { /* b > 0 */
  double l1 = div_dn(a.lo, b.lo), l2 = div_dn(a.lo, b.hi), h1 = a.hi / b.lo, h2 = a.hi / b.hi;
  I r = { fmin(l1, l2), fmax(h1, h2) }; return r;
}
static inline I isqr(I a) {
  I r; double m, M;
  if (a.lo <= 0 && a.hi >= 0) { M = fmax(-a.lo, a.hi); r.lo = 0; r.hi = M * M; return r; }
  m = fmin(fabs(a.lo), fabs(a.hi)); M = fmax(fabs(a.lo), fabs(a.hi));
  r.lo = mul_dn(m, m); r.hi = M * M; return r;
}
static inline I isqrt(I a) { I r = { sqrt_dn(a.lo), sqrt(fmax(a.hi, 0.0)) }; return r; }
/* cube root bounds (monotone): lower r with r^3 <= x, upper r with r^3 >= x, both verified */
static double cbrt_dn(double x) { if (x <= 0) return 0; double r = cbrt(x); int k = 0;
  while (r * r * r > x) { r = nextafter(r, 0.0); if (++k > 200) { fprintf(stderr, "cbrt\n"); exit(1); } } return r; }
static double cbrt_up(double x) { if (x <= 0) return 0; double r = cbrt(x); int k = 0;
  while (mul_dn(mul_dn(r, r), r) < x) { r = nextafter(r, 1e300); if (++k > 200) { fprintf(stderr, "cbrt\n"); exit(1); } } return r; }
static I icbrt(I a) { I r = { cbrt_dn(a.lo), cbrt_up(a.hi) }; return r; }

static I PI, OMEGA, J1, SQRT3;
static inline double J_up(double d) { if (d >= 2) return 0.0; if (d < 0) d = 0;
  double f1 = 4.0 + d, f2 = 2.0 - d; return PI.hi * f1 * (f2 * f2) / 12.0; }
static inline double J_dn(double d) { if (d >= 2) return 0.0; if (d < 0) d = 0;
  double f1 = add_dn(4.0, d), f2 = sub_dn(2.0, d); return div_dn(mul_dn(mul_dn(PI.lo, f1), mul_dn(f2, f2)), 12.0); }
static double pw_up(double U) { /* >= U^(-10/3) for U > 0 */
  double r = cbrt_dn(U); double U3 = mul_dn(mul_dn(U, U), U); return 1.0 / mul_dn(U3, r); }
static I isigma(I t, I c) {
  I q = iadd(iadd(ipt(1.0), isqr(t)), isub(imul(SQRT3, imul(t, isqrt(isub(ipt(1.0), isqr(c))))), imul(t, c)));
  I s = isub(iadd(ipt(1.0), t), isqrt(q)); if (s.lo < 0) s.lo = 0; return s;
}
/* rigorous cos on a point interval X subset [0, 4]: Taylor to x^60 plus remainder */
static I icos(I X) {
  I sum = ipt(1.0), term = ipt(1.0), X2 = isqr(X);
  for (int k = 1; k <= 30; k++) {
    term = idivpos(imul(term, X2), ipt((double)((2 * k - 1) * (2 * k))));
    if (k & 1) sum = isub(sum, term); else sum = iadd(sum, term);
  }
  /* remainder |x|^62/62! <= 4^62/62! < 1e-47 */
  sum.lo = sub_dn(sum.lo, 1e-40); sum.hi = sum.hi + 1e-40;
  if (sum.lo < -1) sum.lo = -1;
  if (sum.hi > 1) sum.hi = 1;
  return sum;
}
/* rigorous sin on a point interval X subset [0, 4] */
static I isin(I X) {
  I sum = X, term = X, X2 = isqr(X);
  for (int k = 1; k <= 30; k++) {
    term = idivpos(imul(term, X2), ipt((double)((2 * k) * (2 * k + 1))));
    if (k & 1) sum = isub(sum, term); else sum = iadd(sum, term);
  }
  sum.lo = sub_dn(sum.lo, 1e-40); sum.hi = sum.hi + 1e-40;
  if (sum.lo < 0) sum.lo = 0;
  if (sum.hi > 1) sum.hi = 1;
  return sum;
}
#define BMAXD 14
static I COSB[(1 << BMAXD) + 1], SINB[(1 << BMAXD) + 1]; /* cos, sin(pi k / 2^BMAXD) */
/* phi(U) = U^(-10/3); bounds for U^(-13/3) */
static double pw13_up(double U) { double r = cbrt_dn(U); double U2 = mul_dn(U, U); return 1.0 / mul_dn(mul_dn(U2, U2), r); }
static double pw13_dn(double U) { double r = cbrt_up(U); double U2 = U * U; return div_dn(1.0, U2 * U2 * r); }
/* interval of J'(d) = -pi (4 - d^2)/4 (d <= 2), 0 (d >= 2); d interval with lo >= 0 */
static inline I iJp(I D) {
  double lo = fmin(D.lo, 2.0), hi = fmin(D.hi, 2.0);
  I r; r.lo = -(PI.hi * (4.0 - mul_dn(lo, lo)) / 4.0);      /* most negative at smallest d */
  r.hi = -(div_dn(mul_dn(PI.lo, sub_dn(4.0, hi * hi)), 4.0));
  if (r.hi > 0) r.hi = 0;
  return r;
}
static inline double iwidth(I a) { return a.hi - a.lo; }

/* ---------------- outer cell data ---------------- */
typedef struct {
  double t0, t1, u0, u1;
  I T, C, TC, TS, D12SQ, T3, PP;  /* t, c, t c, t sqrt(1-c^2), |y1-y2|^2, t^3, 1 - t c */
  double ALO;                      /* lower bound of a(t) + E2(t,c) on the cell */
  I Uv;                            /* u interval */
} Cell;
/* moments of the weight w(t,u) = t^2 sigma (t+1)/2 (1-t^3)/3 over a cell, centred at (tm, um) */
typedef struct { double W0; I W1t, W1u; double M1t, M1u; } Mom;

static void make_cell(Cell *K, double t0, double t1, double u0, double u1) {
  K->t0 = t0; K->t1 = t1; K->u0 = u0; K->u1 = u1;
  /* c = -1/2 + u (t+1)/2 is increasing in t and u (u >= 0, t+1 > 0) */
  double clo = add_dn(-0.5, mul_dn(u0, mul_dn(add_dn(t0, 1.0), 0.5)));
  double chi = -0.5 + u1 * ((t1 + 1.0) * 0.5);
  if (clo < -0.5) clo = -0.5;
  if (chi > 0.5 * t1) chi = 0.5 * t1;            /* c <= t/2 <= t1/2 on the domain */
  K->T = iv(t0, t1); K->C = iv(clo, chi); K->Uv = iv(u0, u1);
  K->TC = imul(K->T, K->C); K->TS = imul(K->T, isqrt(isub(ipt(1.0), isqr(K->C))));
  K->T3 = imul(K->T, isqr(K->T)); K->PP = isub(ipt(1.0), K->TC);
  K->D12SQ = isub(iadd(ipt(1.0), isqr(K->T)), imul(ipt(2.0), K->TC));
  if (K->D12SQ.lo < 1.0) K->D12SQ.lo = 1.0;      /* |y1 - y2| >= 1 on the domain (c <= t/2) */
  if (K->D12SQ.hi > 4.0) K->D12SQ.hi = 4.0;
  /* a(t) = 2 omega - J(t) is increasing (J decreasing); E2 = max(0, omega - J(1) - J(D12)) */
  double alo = sub_dn(mul_dn(2.0, OMEGA.lo), J_up(t0));
  double D12lo = fmax(1.0, sqrt_dn(K->D12SQ.lo));
  double E2lo = sub_dn(sub_dn(OMEGA.lo, J1.hi), J_up(D12lo)); if (E2lo < 0) E2lo = 0;
  K->ALO = add_dn(alo, E2lo);
}
/* upper bound of int_{sub} t^2 sigma(t,c) (t+1)/2 (1-t^3)/3 dt du by an m x m upper Riemann sum:
   t^2, sigma (Lemma S; c increasing in t and u), (t+1)/2 nondecreasing -> top corner; (1-t^3)/3 -> bottom t. */
static double Wbound(double t0, double t1, double u0, double u1, int m) {
  double Wt = 0;
  for (int a = 0; a < m; a++) {
    double ta = t0 + (t1 - t0) * a / m, tb = t0 + (t1 - t0) * (a + 1) / m;
    if (tb > t1) tb = t1;
    if (ta < t0) ta = t0;
    double f13 = (1.0 - mul_dn(mul_dn(ta, ta), ta)) / 3.0;
    for (int b = 0; b < m; b++) {
      double ub = u0 + (u1 - u0) * (b + 1) / m; if (ub > u1) ub = u1;
      double cb = -0.5 + ub * ((tb + 1.0) * 0.5); if (cb > 0.5 * tb) cb = 0.5 * tb;
      Wt += (tb * tb) * isigma(ipt(tb), ipt(cb)).hi * ((tb + 1.0) * 0.5) * f13 * ((t1 - t0) / m) * ((u1 - u0) / m);
    }
  }
  return Wt;
}

static void moments(double t0, double t1, double u0, double u1, int m, Mom *Mo) {
  double tm = 0.5 * (t0 + t1), um = 0.5 * (u0 + u1);   /* exact (dyadic) */
  Mo->W0 = 0; Mo->W1t = ipt(0); Mo->W1u = ipt(0); Mo->M1t = 0; Mo->M1u = 0;
  double dt = (t1 - t0) / m, du = (u1 - u0) / m;          /* exact for dyadic grids */
  for (int a = 0; a < m; a++) {
    double ta = t0 + dt * a, tb = t0 + dt * (a + 1);
    double f13hi = (1.0 - mul_dn(mul_dn(ta, ta), ta)) / 3.0, f13lo = div_dn(sub_dn(1.0, tb * tb * tb), 3.0);
    for (int b = 0; b < m; b++) {
      double ua = u0 + du * b, ub = u0 + du * (b + 1);
      double cb = -0.5 + ub * ((tb + 1.0) * 0.5); if (cb > 0.5 * tb) cb = 0.5 * tb;
      double ca = add_dn(-0.5, mul_dn(ua, mul_dn(add_dn(ta, 1.0), 0.5))); if (ca < -0.5) ca = -0.5;
      double whi = (tb * tb) * isigma(ipt(tb), ipt(cb)).hi * ((tb + 1.0) * 0.5) * f13hi;
      double wlo = mul_dn(mul_dn(mul_dn(mul_dn(ta, ta), isigma(ipt(ta), ipt(ca)).lo), mul_dn(add_dn(ta, 1.0), 0.5)), f13lo);
      if (wlo < 0) wlo = 0;
      double area = dt * du;
      I Wi = iv(mul_dn(wlo, area), whi * area);
      I gt = iv(sub_dn(ta, tm), tb - tm), gu = iv(sub_dn(ua, um), ub - um);
      Mo->W0 += Wi.hi;
      Mo->W1t = iadd(Mo->W1t, imul(Wi, gt)); Mo->W1u = iadd(Mo->W1u, imul(Wi, gu));
      Mo->M1t += Wi.hi * fmax(fabs(gt.lo), fabs(gt.hi)); Mo->M1u += Wi.hi * fmax(fabs(gu.lo), fabs(gu.hi));
    }
  }
}

/* ---------------- one zeta box against one cell ---------------- */
typedef struct {
  int out;        /* box x cell surely misses Z_1 */
  int in;         /* box x cell surely inside Z_1 */
  double gup;     /* >= sup over (box x cell) intersect Z_1 of U^(-10/3) */
  double best;    /* >= (1/vol) int_box sup_cell (1_Z f)   (min of sup bound and mean-value bound) */
  double inner_ex;/* relative inner looseness of the mean-value bound (heuristic) */
  double volfac;  /* (box intersect Z_1) is contained in a sub-box of relative volume <= volfac */
} BoxEval;

static void eval_box(const Cell *K, double q0, double q1, double m0, double m1, int k0, int k1, int taylor, BoxEval *E) {
  E->out = 0; E->in = 0; E->inner_ex = 1e300;
  I Q = iv(q0, q1), M = iv(m0, m1);
  I Cb = iv(COSB[k1].lo, COSB[k0].hi);            /* cos decreasing on [0, pi] */
  I NU = isqrt(isub(ipt(1.0), isqr(M)));
  /* r^3 = t^3 + (1 - t^3) q */
  I R = icbrt(iadd(K->T3, imul(isub(ipt(1.0), K->T3), Q)));
  /* |zeta| >= 1 <=> 2 mu + r >= 0 */
  I G0 = iadd(imul(ipt(2.0), M), R);
  if (G0.hi < 0) { E->out = 1; return; }
  I Z0SQ = iadd(iadd(ipt(1.0), imul(imul(ipt(2.0), R), M)), isqr(R));
  /* |zeta - y1|^2 = D12^2 + 2 r (mu (1 - t c) - nu cos(beta) t sqrt(1-c^2)) + r^2 */
  I inner = isub(imul(M, K->PP), imul(imul(NU, Cb), K->TS));
  I D1SQ = iadd(iadd(K->D12SQ, imul(imul(ipt(2.0), R), inner)), isqr(R));
  if (D1SQ.hi < 1.0) { E->out = 1; return; }
  /* sup bound: on Z_1, |zeta| >= 1, |zeta - y1| >= 1, |zeta - y2| = r >= t >= t0 */
  double e0 = fmax(1.0, sqrt_dn(Z0SQ.lo)), e1 = fmax(1.0, sqrt_dn(D1SQ.lo)), e2 = fmax(K->t0, R.lo);
  double Ez = sub_dn(sub_dn(sub_dn(OMEGA.lo, J_up(e0)), J_up(e1)), J_up(e2));
  if (Ez < 0) Ez = 0;
  E->gup = pw_up(add_dn(K->ALO, Ez));
  E->best = E->gup;
  E->in = (G0.lo >= 0 && D1SQ.lo >= 1.0 && NU.lo > 0 && R.lo > 0);
  E->volfac = 1.0;
  if (!E->in) {
    /* clip 1: |zeta| >= 1 <=> mu >= -r/2  =>  mu >= -R.hi/2 */
    double mlo = fmax(m0, -0.5 * R.hi);
    if (mlo >= m1) { E->out = 1; return; }
    double fm = (m1 - mlo) / (m1 - m0);
    /* clip 2: |zeta - y1| >= 1 <=> In >= Kc := (1 - D12^2 - r^2)/(2r) <=> cos(beta) <= (mu PP - Kc)/(nu TS)
       (nu TS > 0), so cos(beta) <= gmax := sup of that ratio over box x cell; b-range clipped via the table. */
    double fb = 1.0;
    if (R.lo > 0) {
      I Den = imul(NU, K->TS);
      if (Den.lo > 0) {
        I Kc = idivpos(isub(isub(ipt(1.0), K->D12SQ), isqr(R)), imul(ipt(2.0), R));
        double gmax = idivpos(isub(imul(M, K->PP), Kc), Den).hi;
        if (COSB[k1].lo > gmax) { E->out = 1; return; }
        int lo = k0, hi = k1;   /* find largest k in [k0,k1] with COSB[k].lo > gmax (or k0 if none) */
        if (COSB[k0].lo > gmax) {
          while (hi - lo > 1) { int mid = (lo + hi) / 2; if (COSB[mid].lo > gmax) lo = mid; else hi = mid; }
        }
        fb = (double)(k1 - lo) / (double)(k1 - k0);
      }
    }
    E->volfac = fm * fb;
  }
  if (!E->in || !taylor) return;
  /* Mean-value bound.  box x cell lies in Z_1, so f = phi(a + E2 + max(0,Ez)) <= ft := phi(ALO + Ez),
     phi(U) = U^(-10/3) decreasing; ft is C^1 in x = (q, mu, b) on the box (J is C^1 on [0,inf) since
     J'(2) = 0; nu, r, d0, d1 > 0).  For each fixed (t,c):  ft(x) = ft(m) + grad ft(xi).(x-m), and
     int_box grad ft(m).(x-m) dx = 0, hence int_box ft <= vol [ ft(m) + sum_i width(G_i) h_i/4 ],
     with G_i an enclosure of d ft/dx_i over box x cell (|grad_i ft(xi) - grad_i ft(m)| <= width(G_i),
     and the mean of |x_i - m_i| is h_i/4). */
  I SB = iv(fmin(SINB[k0].lo, SINB[k1].lo), fmax(SINB[k0].hi, SINB[k1].hi)); /* box never straddles pi/2 */
  I Rq = idivpos(isub(ipt(1.0), K->T3), imul(ipt(3.0), isqr(R)));
  I D0 = isqrt(Z0SQ), D1 = isqrt(D1SQ);
  I NUm = idivpos(imul(ipt(-1.0), M), NU);
  I In_m = isub(K->PP, imul(imul(NUm, Cb), K->TS));
  I In_b = imul(imul(iv(PI.lo, PI.hi), imul(NU, SB)), K->TS);
  I D0q = idivpos(imul(iadd(M, R), Rq), D0), D0m = idivpos(R, D0);
  I D1q = idivpos(imul(iadd(inner, R), Rq), D1), D1m = idivpos(imul(R, In_m), D1), D1b = idivpos(imul(R, In_b), D1);
  I J0 = iJp(D0), J1p = iJp(D1), J2 = iJp(R);
  I Ezq = imul(ipt(-1.0), iadd(iadd(imul(J0, D0q), imul(J1p, D1q)), imul(J2, Rq)));
  I Ezm = imul(ipt(-1.0), iadd(imul(J0, D0m), imul(J1p, D1m)));
  I Ezb = imul(ipt(-1.0), imul(J1p, D1b));
  double Ezlo = sub_dn(sub_dn(sub_dn(OMEGA.lo, J_up(D0.lo)), J_up(D1.lo)), J_up(R.lo));
  double Ezhi = OMEGA.hi - J_dn(D0.hi) - J_dn(D1.hi) - J_dn(R.hi);
  double Ulo = add_dn(K->ALO, Ezlo), Uhi = K->ALO + Ezhi;
  if (!(Ulo > 0)) return;
  I P13 = iv(pw13_dn(Uhi), pw13_up(Ulo));
  I Fq = imul(imul(ipt(-10.0 / 3.0), P13), Ezq);
  I Fm = imul(imul(ipt(-10.0 / 3.0), P13), Ezm);
  I Fb = imul(imul(ipt(-10.0 / 3.0), P13), Ezb);
  double hq = q1 - q0, hm = m1 - m0, hb = (double)(k1 - k0) / (double)(1 << BMAXD);
  double ex = (iwidth(Fq) * hq + iwidth(Fm) * hm + iwidth(Fb) * hb) / 4.0;
  /* centre value ft(m) <= phi(ALO + Ez_lo(m, cell)); m exact (dyadic) */
  double qc = 0.5 * (q0 + q1), mc = 0.5 * (m0 + m1); int kc = (k0 + k1) / 2;
  I Mc = ipt(mc), Cc = COSB[kc];
  I NUc = isqrt(isub(ipt(1.0), isqr(Mc)));
  I Rc = icbrt(iadd(K->T3, imul(isub(ipt(1.0), K->T3), ipt(qc))));
  I Z0c = iadd(iadd(ipt(1.0), imul(imul(ipt(2.0), Rc), Mc)), isqr(Rc));
  I Inc = isub(imul(Mc, K->PP), imul(imul(NUc, Cc), K->TS));
  I D1c = iadd(iadd(K->D12SQ, imul(imul(ipt(2.0), Rc), Inc)), isqr(Rc));
  double Ezc = sub_dn(sub_dn(sub_dn(OMEGA.lo, J_up(sqrt_dn(Z0c.lo))), J_up(sqrt_dn(D1c.lo))), J_up(Rc.lo));
  double Uc = add_dn(K->ALO, Ezc);
  if (!(Uc > 0)) return;
  double pc = pw_up(Uc);
  double tb = pc + ex;
  if (tb < E->best) E->best = tb;
  E->inner_ex = ex / pc;
}

/* 5D mean-value bound for a box that lies in Z_1 for every (t,u) in the cell.
   Returns an upper bound for (1/vol) int_cell w(p) int_box f(x,p) dx dp, or 1e300 if not applicable.
   ft(x,p) = phi(A(p) + s Ez(x,p)), A = a + E2 = 3 omega - J(1) - J(t) - J(D12) (E2 > 0 since D12 >= 1),
   s = 0 if Ez <= 0 on box x cell (then f = phi(A)), else s = 1 (f = phi(A + max(0,Ez)) <= phi(A + Ez)).
   ft is C^1 on box x cell; with z = (x,p), z_m the centre, Taylor with mean-value remainder gives
   int int w ft <= vol [ W0 ft(z_m) + grad_p ft(z_m).W1 + W0 sum_x width(G_x) h_x/4 + sum_p width(G_p) M1_p ]
   where int_box (x - m) dx = 0 was used and G_i encloses d ft/dz_i on box x cell. */
static double eval5(const Cell *K, const Cell *KP, const Mom *Mo, double q0, double q1, double m0, double m1, int k0, int k1, double *relex) {
  I Q = iv(q0, q1), M = iv(m0, m1);
  I Cb = iv(COSB[k1].lo, COSB[k0].hi);
  I SB = iv(fmin(SINB[k0].lo, SINB[k1].lo), fmax(SINB[k0].hi, SINB[k1].hi));
  I NU = isqrt(isub(ipt(1.0), isqr(M)));
  if (!(NU.lo > 0)) return 1e300;
  I T = K->T, C = K->C;
  I Ct = imul(K->Uv, ipt(0.5)), Cu = imul(iadd(T, ipt(1.0)), ipt(0.5));
  I S = isqrt(isub(ipt(1.0), isqr(C)));
  I Sc = idivpos(imul(ipt(-1.0), C), S);
  I TC_t = iadd(C, imul(T, Ct)), TC_u = imul(T, Cu);
  I TS_t = iadd(S, imul(imul(T, Sc), Ct)), TS_u = imul(imul(T, Sc), Cu);
  I D12 = isqrt(K->D12SQ);
  I D12SQ_t = isub(isub(imul(ipt(2.0), T), imul(ipt(2.0), C)), imul(ipt(2.0), imul(T, Ct)));
  I D12SQ_u = imul(ipt(-2.0), imul(T, Cu));
  I D12_t = idivpos(D12SQ_t, imul(ipt(2.0), D12)), D12_u = idivpos(D12SQ_u, imul(ipt(2.0), D12));
  I JpD12 = iJp(D12), JpT = iJp(T);
  I A_t = isub(imul(ipt(-1.0), JpT), imul(JpD12, D12_t)), A_u = imul(ipt(-1.0), imul(JpD12, D12_u));
  double Alo = sub_dn(sub_dn(sub_dn(mul_dn(3.0, OMEGA.lo), J1.hi), J_up(T.lo)), J_up(D12.lo));
  double Ahi = 3.0 * OMEGA.hi - J1.lo - J_dn(T.hi) - J_dn(D12.hi);
  I R = icbrt(iadd(K->T3, imul(isub(ipt(1.0), K->T3), Q)));
  if (!(R.lo > 0)) return 1e300;
  I R2 = isqr(R);
  I Rq = idivpos(isub(ipt(1.0), K->T3), imul(ipt(3.0), R2));
  I Rt = idivpos(imul(isqr(T), isub(ipt(1.0), Q)), R2);
  I Z0SQ = iadd(iadd(ipt(1.0), imul(imul(ipt(2.0), R), M)), isqr(R));
  I D0 = isqrt(Z0SQ);
  I inner = isub(imul(M, K->PP), imul(imul(NU, Cb), K->TS));
  I D1SQ = iadd(iadd(K->D12SQ, imul(imul(ipt(2.0), R), inner)), isqr(R));
  I D1 = isqrt(D1SQ);
  if (!(D0.lo > 0 && D1.lo > 0)) return 1e300;
  I NUm = idivpos(imul(ipt(-1.0), M), NU);
  I In_m = isub(K->PP, imul(imul(NUm, Cb), K->TS));
  I In_b = imul(imul(iv(PI.lo, PI.hi), imul(NU, SB)), K->TS);
  I In_t = isub(imul(imul(ipt(-1.0), M), TC_t), imul(imul(NU, Cb), TS_t));
  I In_u = isub(imul(imul(ipt(-1.0), M), TC_u), imul(imul(NU, Cb), TS_u));
  I D0q = idivpos(imul(iadd(M, R), Rq), D0), D0m = idivpos(R, D0), D0t = idivpos(imul(iadd(M, R), Rt), D0);
  I D1q = idivpos(imul(iadd(inner, R), Rq), D1), D1m = idivpos(imul(R, In_m), D1), D1b = idivpos(imul(R, In_b), D1);
  I two = ipt(2.0);
  I D1t = idivpos(iadd(iadd(D12SQ_t, imul(two, imul(Rt, inner))), iadd(imul(two, imul(R, In_t)), imul(two, imul(R, Rt)))), imul(two, D1));
  I D1u = idivpos(iadd(D12SQ_u, imul(two, imul(R, In_u))), imul(two, D1));
  I J0 = iJp(D0), J1p = iJp(D1), J2 = iJp(R);
  double Ezlo = sub_dn(sub_dn(sub_dn(OMEGA.lo, J_up(D0.lo)), J_up(D1.lo)), J_up(R.lo));
  double Ezhi = OMEGA.hi - J_dn(D0.hi) - J_dn(D1.hi) - J_dn(R.hi);
  int sflag = !(Ezhi <= 0);
  I zero = ipt(0.0);
  I Ezq = zero, Ezm = zero, Ezb = zero, Ezt = zero, Ezu = zero;
  double Ulo = Alo, Uhi = Ahi;
  if (sflag) {
    Ezq = imul(ipt(-1.0), iadd(iadd(imul(J0, D0q), imul(J1p, D1q)), imul(J2, Rq)));
    Ezm = imul(ipt(-1.0), iadd(imul(J0, D0m), imul(J1p, D1m)));
    Ezb = imul(ipt(-1.0), imul(J1p, D1b));
    Ezt = imul(ipt(-1.0), iadd(iadd(imul(J0, D0t), imul(J1p, D1t)), imul(J2, Rt)));
    Ezu = imul(ipt(-1.0), imul(J1p, D1u));
    Ulo = add_dn(Alo, Ezlo); Uhi = Ahi + Ezhi;
  }
  if (!(Ulo > 0)) return 1e300;
  I P13 = imul(ipt(-10.0 / 3.0), iv(pw13_dn(Uhi), pw13_up(Ulo)));
  I Fq = imul(P13, Ezq), Fm = imul(P13, Ezm), Fb = imul(P13, Ezb);
  I Ft = imul(P13, iadd(A_t, Ezt)), Fu = imul(P13, iadd(A_u, Ezu));
  double hq = q1 - q0, hm = m1 - m0, hb = (double)(k1 - k0) / (double)(1 << BMAXD);
  double exx = Mo->W0 * (iwidth(Fq) * hq + iwidth(Fm) * hm + iwidth(Fb) * hb) / 4.0;
  double exp_ = iwidth(Ft) * Mo->M1t + iwidth(Fu) * Mo->M1u;
  double lin = imul(Ft, Mo->W1t).hi + imul(Fu, Mo->W1u).hi;
  /* centre value ft(z_m), z_m = (m, p_m) exact dyadic; KP is the thin cell at p_m */
  double qc = 0.5 * (q0 + q1), mc = 0.5 * (m0 + m1); int kc = (k0 + k1) / 2;
  double Ac = sub_dn(sub_dn(sub_dn(mul_dn(3.0, OMEGA.lo), J1.hi), J_up(KP->T.lo)), J_up(sqrt_dn(KP->D12SQ.lo)));
  double Uc = Ac;
  if (sflag) {
    I Mc = ipt(mc), Cc = COSB[kc];
    I NUc = isqrt(isub(ipt(1.0), isqr(Mc)));
    I Rc = icbrt(iadd(KP->T3, imul(isub(ipt(1.0), KP->T3), ipt(qc))));
    I Z0c = iadd(iadd(ipt(1.0), imul(imul(ipt(2.0), Rc), Mc)), isqr(Rc));
    I Inc = isub(imul(Mc, KP->PP), imul(imul(NUc, Cc), KP->TS));
    I D1c = iadd(iadd(KP->D12SQ, imul(imul(ipt(2.0), Rc), Inc)), isqr(Rc));
    double Ezc = sub_dn(sub_dn(sub_dn(OMEGA.lo, J_up(sqrt_dn(Z0c.lo))), J_up(sqrt_dn(D1c.lo))), J_up(Rc.lo));
    Uc = add_dn(Ac, Ezc);
  }
  if (!(Uc > 0)) return 1e300;
  double fc = pw_up(Uc);
  double main_ = Mo->W0 * fc;
  *relex = exx / main_;
  return main_ + lin + exx + exp_;
}

/* ---------------- drivers ---------------- */
static double TAU; static int DMAX, PDMAX, MSUB, DOFF;
static double ACC_W;   /* sum over boxes of vol * best, to be multiplied by W(cell) */
static double ACC_ABS; /* absolute contributions (already weighted), from parameter refinement */
static long NBOX, NPREF;
static double TM, TMC, TMS, D12M; /* midpoint parameters of the top cell, heuristic only */

/* boundary box: refine the parameter cell instead of the box */
static void pref(double q0, double q1, double m0, double m1, int k0, int k1, double t0, double t1, double u0, double u1, int lev) {
  Cell K; BoxEval E; NPREF++;
  make_cell(&K, t0, t1, u0, u1);
  eval_box(&K, q0, q1, m0, m1, k0, k1, 1, &E);
  if (E.out) return;
  if (!E.in && lev < PDMAX) {
    double tm = 0.5 * (t0 + t1), um = 0.5 * (u0 + u1);
    pref(q0, q1, m0, m1, k0, k1, t0, tm, u0, um, lev + 1); pref(q0, q1, m0, m1, k0, k1, tm, t1, u0, um, lev + 1);
    pref(q0, q1, m0, m1, k0, k1, t0, tm, um, u1, lev + 1); pref(q0, q1, m0, m1, k0, k1, tm, t1, um, u1, lev + 1);
    return;
  }
  double vol = (q1 - q0) * (m1 - m0) * ((double)(k1 - k0) / (double)(1 << BMAXD));
  ACC_ABS += Wbound(t0, t1, u0, u1, 2) * vol * E.volfac * E.best;
}

static const Cell *TOP, *TOPP; static const Mom *TOPM; static double WTOP; static int USE5 = 1;
static void box(double q0, double q1, double m0, double m1, int k0, int k1, int depth) {
  BoxEval E; NBOX++;
  eval_box(TOP, q0, q1, m0, m1, k0, k1, 1, &E);
  if (E.out) return;
  double b5 = 1e300, rel5 = 1e300;
  if (E.in && USE5) b5 = eval5(TOP, TOPP, TOPM, q0, q1, m0, m1, k0, k1, &rel5);
  double bW = WTOP * E.volfac * E.best;           /* x-only bound times W */
  if (b5 < bW) { E.inner_ex = rel5; }
  int split = 0;
  if (depth < DMAX) {
    if (E.in) split = (E.inner_ex > TAU);
    else {
      /* heuristic: is it a boundary box for the cell's midpoint parameters? */
      double t3 = TM * TM * TM;
      double rlo = cbrt(t3 + (1 - t3) * q0), rhi = cbrt(t3 + (1 - t3) * q1);
      int bnd = (2 * m0 + rlo < 0);
      double nlo = sqrt(fmax(0, 1 - fmax(m0 * m0, m1 * m1))), nhi = (m0 < 0 && m1 > 0) ? 1.0 : sqrt(1 - fmin(m0 * m0, m1 * m1));
      I M = iv(m0, m1), Cb = iv(COSB[k1].lo, COSB[k0].hi);
      I In = isub(imul(M, ipt(1.0 - TMC)), imul(imul(iv(nlo, nhi), Cb), ipt(TMS)));
      I Rm = iv(rlo, rhi);
      I D1m = iadd(iadd(ipt(D12M), imul(imul(ipt(2.0), Rm), In)), isqr(Rm));
      if (D1m.lo < 1.0) bnd = 1;
      /* boundary for the midpoint: split to DMAX; boundary only because the cell is wide: split to DMAX - DOFF */
      split = bnd || (depth < DMAX - DOFF);
    }
  }
  if (split) {
    double qm = 0.5 * (q0 + q1), mm = 0.5 * (m0 + m1); int km = (k0 + k1) / 2;
    box(q0, qm, m0, mm, k0, km, depth + 1); box(qm, q1, m0, mm, k0, km, depth + 1);
    box(q0, qm, mm, m1, k0, km, depth + 1); box(qm, q1, mm, m1, k0, km, depth + 1);
    box(q0, qm, m0, mm, km, k1, depth + 1); box(qm, q1, m0, mm, km, k1, depth + 1);
    box(q0, qm, mm, m1, km, k1, depth + 1); box(qm, q1, mm, m1, km, k1, depth + 1);
    return;
  }
  double vol = (q1 - q0) * (m1 - m0) * ((double)(k1 - k0) / (double)(1 << BMAXD)); /* exact, dyadic */
  if (!E.in && PDMAX > 0) { pref(q0, q1, m0, m1, k0, k1, TOP->t0, TOP->t1, TOP->u0, TOP->u1, 0); return; }
  ACC_ABS += vol * fmin(bW, b5);
}

int main(int argc, char **argv) {
  if (argc < 9) { fprintf(stderr, "usage: Nt Nu tau Dmax PDmax Msub part nparts\n"); return 1; }
  int Nt = atoi(argv[1]), Nu = atoi(argv[2]); TAU = atof(argv[3]); DMAX = atoi(argv[4]);
  if (getenv("NO5")) USE5 = 0;
  PDMAX = atoi(argv[5]); DOFF = argc > 9 ? atoi(argv[9]) : 0; MSUB = atoi(argv[6]); int part = atoi(argv[7]), nparts = atoi(argv[8]);
  if (DMAX + 2 > BMAXD) { fprintf(stderr, "Dmax too large\n"); return 1; }
  if (fesetround(FE_UPWARD) != 0 || fegetround() != FE_UPWARD) { fprintf(stderr, "rounding\n"); return 1; }
  volatile double one = 1.0, three = 3.0; if (!(one / three > -((-one) / three))) { fprintf(stderr, "rounding not effective\n"); return 1; }
  PI.lo = 3.141592653589793; PI.hi = nextafter(PI.lo, 4.0);   /* PI.lo < pi < PI.hi */
  OMEGA.lo = div_dn(mul_dn(4.0, PI.lo), 3.0); OMEGA.hi = 4.0 * PI.hi / 3.0;
  J1.lo = J_dn(1.0); J1.hi = J_up(1.0);
  SQRT3.lo = sqrt_dn(3.0); SQRT3.hi = sqrt(3.0);
  for (int k = 0; k <= (1 << BMAXD); k++) {
    double b = (double)k / (double)(1 << BMAXD);
    I X = iv(mul_dn(b, PI.lo), b * PI.hi);
    COSB[k] = icos(X); SINB[k] = isin(X);
  }
  double total = 0; long nbox = 0, npref = 0;
  for (int i = part; i < Nt; i += nparts) {
    double t0 = (double)i / Nt, t1 = (double)(i + 1) / Nt;
    double row = 0;
    for (int j = 0; j < Nu; j++) {
      double u0 = (double)j / Nu, u1 = (double)(j + 1) / Nu;
      Cell K; make_cell(&K, t0, t1, u0, u1); TOP = &K;
      double W = Wbound(t0, t1, u0, u1, MSUB);
      Mom Mo; moments(t0, t1, u0, u1, MSUB, &Mo);
      Cell KP; make_cell(&KP, 0.5 * (t0 + t1), 0.5 * (t0 + t1), 0.5 * (u0 + u1), 0.5 * (u0 + u1));
      TOPP = &KP; TOPM = &Mo; WTOP = W;
      { double um = 0.5 * (u0 + u1); TM = 0.5 * (t0 + t1); double cm = -0.5 + um * (TM + 1) * 0.5;
        TMC = TM * cm; TMS = TM * sqrt(1 - cm * cm); D12M = 1 + TM * TM - 2 * TMC; }
      ACC_W = 0; ACC_ABS = 0; NBOX = 0; NPREF = 0;
      int H = 1 << BMAXD, H2 = H / 2;
      box(0, 1, -1, 0, 0, H2, 0); box(0, 1, 0, 1, 0, H2, 0);
      box(0, 1, -1, 0, H2, H, 0); box(0, 1, 0, 1, H2, H, 0);
      row += W * ACC_W + ACC_ABS; nbox += NBOX; npref += NPREF;
    }
    total += row;
    fprintf(stderr, "row %d t=[%g,%g] %.6e\n", i, t0, t1, row);
  }
  printf("Nt %d Nu %d tau %g Dmax %d PDmax %d Msub %d Doff %d part %d/%d boxes %ld prefcalls %ld\n", Nt, Nu, TAU, DMAX, PDMAX, MSUB, DOFF, part, nparts, nbox, npref);
  printf("S_up_hex %a\nS_up %.12e\n", total, total);
  return 0;
}
