/* ck.c: the check of CERT.md.  Reads a set of stored classes (bitmap) and a table on it and evaluates, at every
   class of the set, an upper bound of

       g(s) = (mean over the outcomes of the least bracket over the admissible pairs) - V(s)

   for the strip rule of O. B. Kir and B. Cetin ([KC2026] Section 9, [KC2026b] Section 6) with an age schedule
   of the cells (CERT.md, sections 1 to 4).  The largest value is the bound of CERT.md, section 6.
   Written from the two papers and CERT.md; no code of theirs is used.

   How the numbers are bounded (CERT.md, section 5):
   - every input that is not a rational number with a small denominator (ends of the spacing cells, weights of
     the mesh, spur tables) is enclosed by ball arithmetic (FLINT/Arb, 256 bits) BEFORE the rounding mode is
     changed, and its upper end is rounded upward to a double;
   - after that the rounding mode is "upward" in every thread, and the program only adds, multiplies, takes
     square roots and minima of numbers >= 0, and at the very end subtracts the table value V(s) once;
   - the comparisons that select a choice or a threshold index select a rule and need no proof.

   usage: ck w h2 ny=a1,..,aw nyl=L ng=b1,..,b(w-1) ngl=M [bit=1] [spur=1 ke=2 c0n=10 c0d=100 stn=1 std=100 K=256]
             [mstep=32] [msub=32] in=P [parts=N] [prog=FILE] [fl=FILE] [only=p0,p1] [show=j,yj,yw,g4,..,gj]
   in=P reads P.set and P.tab (formats in CERT.md, section 7).  prog=FILE: one line per finished part; a second
   call with the same file goes on after the last finished part.  fl=FILE writes the list of the frontier states.
   Thresholds: c0n/c0d + j stn/std (exact rationals).
   Exit code: 0 after a CHECKED line (or without in=), 2 after NO BOUND, 3 after NOT FINISHED, 1 for bad input.
   build: gcc -O2 -frounding-math -ffp-contract=off -fno-math-errno -fopenmp -o ck ck.c -lflint -lm */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <fenv.h>
#include <omp.h>
#include <flint/arb.h>
#define PREC 256
#define MW 7
#define CL (-1)
#define IS (-2)
#define MA (-3)
static int w; static double h2;
static void up_mode(void){ fesetround(FE_UPWARD); }
static void need_up(void){ if (fegetround() != FE_UPWARD) { printf("rounding mode is not upward\n"); exit(9); } }
static double ub_d(const arb_t x){ arf_t t; arf_init(t); arb_get_ubound_arf(t, x, PREC); double d = arf_get_d(t, ARF_RND_CEIL); arf_clear(t); return d; }
static double lb_d(const arb_t x){ arf_t t; arf_init(t); arb_get_lbound_arf(t, x, PREC); double d = arf_get_d(t, ARF_RND_FLOOR); arf_clear(t); return d; }
/* ---------- frontier automaton (CERT.md, section 2) ---------- */
#define MAXF 4096
static int NF, FL[MAXF][MW + 1];
static int NCH[MAXF], CH_e[MAXF][24][2], CH_ne[MAXF][24], CH_to[MAXF][24], SPUR_TO[MAXF];
static int join(int *pl, int i, int j){ int a = pl[i], b = pl[j]; if (a == CL || b == CL || i == j) return 0; if (a >= 0 && a == j) return 0;
  if (a == IS && b == IS) { pl[i] = j; pl[j] = i; }
  else if (a == IS && b == MA) { pl[j] = CL; pl[i] = MA; } else if (a == MA && b == IS) { pl[i] = CL; pl[j] = MA; }
  else if (a == IS && b >= 0) { pl[j] = CL; pl[i] = b; pl[b] = i; } else if (a >= 0 && b == IS) { pl[i] = CL; pl[j] = a; pl[a] = j; }
  else if (a == MA && b >= 0) { pl[i] = CL; pl[j] = CL; pl[b] = MA; } else if (a >= 0 && b == MA) { pl[i] = CL; pl[j] = CL; pl[a] = MA; }
  else if (a >= 0 && b >= 0) { pl[i] = CL; pl[j] = CL; pl[a] = b; pl[b] = a; } else return 0;
  return 1; }
static long fkey(const int *lab){ long k = 0; for (int i = 1; i <= w; i++) k = k*(w + 4) + (lab[i] + 3); return k; }
static int ffind(const int *lab){ long k = fkey(lab); for (int f = 0; f < NF; f++) if (fkey(FL[f]) == k) return f; return -1; }
static void automaton(void){ NF = 1; for (int i = 1; i < w; i++) FL[0][i] = IS; FL[0][w] = MA;
  for (int f = 0; f < NF; f++) { NCH[f] = 0;
    for (int j = -1; j < w; j++) for (int k = j; k < w; k++) { if (j == -1 && k != -1) continue;
      int pl[MW + 2]; pl[0] = IS; for (int i = 1; i <= w; i++) pl[i] = FL[f][i]; int ne = 0, e[2] = { -1, -1 };
      if (j >= 0) { if (!join(pl, w, j)) continue; e[ne++] = j; if (k > j) { if (!join(pl, w, k)) continue; e[ne++] = k; } }
      if (pl[w] != CL) continue;
      int nl[MW + 1]; for (int i = 1; i <= w; i++) nl[i] = pl[i - 1] >= 0 ? pl[i - 1] + 1 : pl[i - 1];
      int t = ffind(nl); if (t < 0) { t = NF++; if (NF > MAXF) { printf("too many frontier states\n"); exit(1); } memcpy(FL[t], nl, sizeof nl); }
      int c = NCH[f]++; CH_ne[f][c] = ne; CH_e[f][c][0] = e[0]; CH_e[f][c][1] = ne > 1 ? e[1] : -1; CH_to[f][c] = t; } }
  int keep[MAXF], ch = 1; for (int f = 0; f < NF; f++) keep[f] = 1;
  while (ch) { ch = 0; for (int f = 0; f < NF; f++) if (keep[f]) { int ok = 0; for (int c = 0; c < NCH[f]; c++) if (keep[CH_to[f][c]]) ok = 1; if (!ok) { keep[f] = 0; ch = 1; } } }
  int map[MAXF], n = 0; for (int f = 0; f < NF; f++) map[f] = keep[f] ? n++ : -1;
  for (int f = 0; f < NF; f++) if (keep[f]) { int g = map[f], m = 0; memcpy(FL[g], FL[f], sizeof FL[f]);
    for (int c = 0; c < NCH[f]; c++) if (keep[CH_to[f][c]]) { CH_ne[g][m] = CH_ne[f][c]; CH_e[g][m][0] = CH_e[f][c][0]; CH_e[g][m][1] = CH_e[f][c][1]; CH_to[g][m] = map[CH_to[f][c]]; m++; } NCH[g] = m; }
  int all = NF; NF = n; long nc = 0; for (int f = 0; f < NF; f++) nc += NCH[f];
  int nsp = 0; for (int f = 0; f < NF; f++) { SPUR_TO[f] = -1; if (w >= 2 && FL[f][2] == IS) { int nl[MW + 1]; memcpy(nl, FL[f], sizeof nl); nl[2] = CL; SPUR_TO[f] = ffind(nl); if (SPUR_TO[f] >= 0) nsp++; } }
  printf("frontier states: reached %d, live %d, allowed choices %ld, states that allow a spur %d\n", all, NF, nc, nsp); }
/* ---------- schedule ---------- */
static int NY[MW + 2], NG[MW + 2], NYL, NGL, BIT = 0, NB = 1;
static int HD[MW + 1], GD[MW + 1], RY[MW + 1], RG[MW + 1], LY, LG;
/* ---------- upper bounds of the edge costs (CERT.md, section 5.1) ---------- */
static double *E[MW + 1]; static long PJ[MW + 1];
static int MSTEP = 32, MSUB = 32, TAILU = 20; static double TAILC;
typedef struct { int n0, nb; double *nu; } cell;
static cell *CELL[MW + 1];
/* the weights of the mesh law of a spacing cell: upper bounds of exact numbers */
static void make_cells(void){ arb_t a, b, ua, ub, xl, xr, ea, eb, t, u, wl, wr, zero; arb_init(a); arb_init(b); arb_init(ua); arb_init(ub); arb_init(xl); arb_init(xr); arb_init(ea); arb_init(eb); arb_init(t); arb_init(u); arb_init(wl); arb_init(wr); arb_init(zero);
  double worst = 0;
  for (int i = 0; i < w; i++) { int n = GD[i]; CELL[i] = malloc(sizeof(cell)*n);
    for (int r = 0; r < n; r++) {
      arb_set_si(t, n - r); arb_div_si(t, t, n, PREC); arb_log(a, t, PREC); arb_neg(a, a);
      if (r == n - 1) arb_add_si(b, a, TAILU, PREC); else { arb_set_si(t, n - r - 1); arb_div_si(t, t, n, PREC); arb_log(b, t, PREC); arb_neg(b, b); }
      int n0 = (int)floor(lb_d(a)*MSTEP), n1 = (int)ceil(ub_d(b)*MSTEP), nb = n1 - n0; if (n0 < 0) n0 = 0, nb = n1;
      arb_ptr acc = _arb_vec_init(nb + 1);
      for (int j = 0; j < nb; j++) { arb_set_si(xl, n0 + j); arb_div_si(xl, xl, MSTEP, PREC); arb_set_si(xr, n0 + j + 1); arb_div_si(xr, xr, MSTEP, PREC);
        arb_max(ua, a, xl, PREC); arb_min(ub, b, xr, PREC); arb_sub(t, ub, ua, PREC); if (arb_is_nonpositive(t)) continue;
        arb_neg(t, ua); arb_exp(ea, t, PREC); arb_neg(t, ub); arb_exp(eb, t, PREC);
        /* right node: n MSTEP ((ua - xl + 1) e^-ua - (ub - xl + 1) e^-ub);  left node: n MSTEP ((ub - xr + 1) e^-ub - (ua - xr + 1) e^-ua) */
        arb_sub(t, ua, xl, PREC); arb_add_si(t, t, 1, PREC); arb_mul(wr, t, ea, PREC); arb_sub(t, ub, xl, PREC); arb_add_si(t, t, 1, PREC); arb_mul(u, t, eb, PREC); arb_sub(wr, wr, u, PREC);
        arb_sub(t, ub, xr, PREC); arb_add_si(t, t, 1, PREC); arb_mul(wl, t, eb, PREC); arb_sub(t, ua, xr, PREC); arb_add_si(t, t, 1, PREC); arb_mul(u, t, ea, PREC); arb_sub(wl, wl, u, PREC);
        arb_mul_si(wr, wr, (long)n*MSTEP, PREC); arb_mul_si(wl, wl, (long)n*MSTEP, PREC); arb_max(wr, wr, zero, PREC); arb_max(wl, wl, zero, PREC);
        arb_add(acc + j, acc + j, wl, PREC); arb_add(acc + j + 1, acc + j + 1, wr, PREC); }
      if (r == n - 1) { arb_set_si(t, -TAILU); arb_exp(t, t, PREC); arb_add(acc + nb, acc + nb, t, PREC); }
      double *nu = malloc(sizeof(double)*(nb + 1)), s = 0; for (int j = 0; j <= nb; j++) { nu[j] = ub_d(acc + j); if (!(nu[j] >= 0) || !isfinite(nu[j])) { printf("bad mesh weight\n"); exit(1); } s += nu[j]; }
      if (fabs(s - 1) > worst) worst = fabs(s - 1);
      _arb_vec_clear(acc, nb + 1); CELL[i][r].n0 = n0; CELL[i][r].nb = nb; CELL[i][r].nu = nu; } }
  printf("mesh laws of the spacing cells: largest |sum of the weights - 1| = %.3g\n", worst);
  arb_clear(a); arb_clear(b); arb_clear(ua); arb_clear(ub); arb_clear(xl); arb_clear(xr); arb_clear(ea); arb_clear(eb); arb_clear(t); arb_clear(u); arb_clear(wl); arb_clear(wr); arb_clear(zero); }
/* the mesh law of the difference of two heights: TV[R][k], k = 0..(R + 1) MSUB, node k at (k - MSUB) hh/(NYL MSUB) */
static double *TV[65]; static double C1U, C2U;   /* C1U >= 1/(MSTEP^2 h2), C2U >= h2/(NYL MSUB)^2 */
static void make_tv(int R){ if (TV[R]) return; int nn = (R + 1)*MSUB; long *num = calloc(nn + 1, sizeof(long)), den = 6L*MSUB*MSUB*R; arb_t t; arb_init(t);
  #define TR(k) ((k) < MSUB ? (k) : (k) > nn - MSUB ? nn - (k) : MSUB)
  for (int k = 0; k < nn; k++) { long a = TR(k), b = TR(k + 1); num[k] += 2*a + b; num[k + 1] += a + 2*b; }
  long s = 0; for (int k = 0; k <= nn; k++) s += num[k]; if (s != den) { printf("height law: weights do not sum to 1\n"); exit(1); }
  TV[R] = malloc(sizeof(double)*(nn + 1)); for (int k = 0; k <= nn; k++) { arb_set_si(t, num[k]); arb_div_si(t, t, den, PREC); TV[R][k] = ub_d(t); }
  free(num); arb_clear(t); }
static double *KH[65]; static long NX;
static void make_kh(int R){ if (KH[R]) return; int nn = (R + 1)*MSUB; long nd = 2*NYL + 1; KH[R] = malloc(sizeof(double)*nd*NX); const double *tv = TV[R];
  #pragma omp parallel for schedule(dynamic, 1)
  for (long d = -NYL; d <= NYL; d++) { up_mode(); for (long n = 0; n < NX; n++) { double xx = (double)(n*n)*C1U, sv = 0;
      for (int k = 0; k <= nn; k++) { long m = d*MSUB - MSUB + k; sv += tv[k]*__builtin_sqrt(xx + (double)(m*m)*C2U); } KH[R][(d + NYL)*NX + n] = sv; } need_up(); } }
static void rec_cost(int j, long code, const double *p, int cur, int off0, int ntail){
  for (int r = 0; r < GD[j]; r++) { const cell *c = &CELL[j][r]; int cur2 = cur + c->nb, off2 = off0 + c->n0, nt2 = ntail + (r == GD[j] - 1); double *q = calloc(cur2, sizeof(double));
    for (int i = 0; i < cur; i++) if (p[i] != 0) for (int t = 0; t <= c->nb; t++) q[i + t] += p[i]*c->nu[t];
    long code2 = r + (long)GD[j]*code; int R = NYL/HD[j]; const double *K = KH[R];
    if (off2 + cur2 > NX) { printf("mesh too short\n"); exit(1); }
    double *dot = malloc(sizeof(double)*(2*NYL + 1));
    for (long d = -(NYL - 1); d <= NYL - R; d++) { const double *kk = K + (d + NYL)*NX + off2; double s = 0; for (int i = 0; i < cur2; i++) s += q[i]*kk[i]; dot[d + NYL] = s + nt2*TAILC; }
    for (int yj = 0; yj < HD[j]; yj++) for (int yw = 0; yw < NYL; yw++) E[j][(code2*HD[j] + yj)*NYL + yw] = dot[(long)yj*R - yw + NYL];
    free(dot); if (j > 0) rec_cost(j - 1, code2, q, cur2, off2, nt2); free(q); } }
static void build_cost(void){ long nx = 1; for (int i = 0; i < w; i++) { int m = 0; for (int r = 0; r < GD[i]; r++) if (CELL[i][r].n0 + CELL[i][r].nb > m) m = CELL[i][r].n0 + CELL[i][r].nb; nx += m + 1; } NX = nx;
  PJ[w - 1] = 1; for (int j = w - 2; j >= 0; j--) PJ[j] = PJ[j + 1]*GD[j];
  for (int j = 0; j < w; j++) { make_kh(NYL/HD[j]); long n = PJ[j]*GD[w - 1]*HD[j]*NYL; E[j] = malloc(sizeof(double)*n); }
  #pragma omp parallel for schedule(dynamic, 1)
  for (int r = 0; r < GD[w - 1]; r++) { up_mode(); int j = w - 1; const cell *c = &CELL[j][r]; int cur2 = 1 + c->nb, off2 = c->n0, nt2 = (r == GD[j] - 1); double *q = calloc(cur2, sizeof(double));
    for (int t = 0; t <= c->nb; t++) q[t] = c->nu[t];
    int R = NYL/HD[j]; const double *K = KH[R]; double *dot = malloc(sizeof(double)*(2*NYL + 1));
    for (long d = -(NYL - 1); d <= NYL - R; d++) { const double *kk = K + (d + NYL)*NX + off2; double s = 0; for (int i = 0; i < cur2; i++) s += q[i]*kk[i]; dot[d + NYL] = s + nt2*TAILC; }
    for (int yj = 0; yj < HD[j]; yj++) for (int yw = 0; yw < NYL; yw++) E[j][((long)r*HD[j] + yj)*NYL + yw] = dot[(long)yj*R - yw + NYL];
    free(dot); if (j > 0) rec_cost(j - 1, r, q, cur2, off2, nt2); free(q); need_up(); } }
/* ---------- spur tables (CERT.md, section 5.2): F0U >= 1 - F, F1U >= F, THU >= Theta ---------- */
static int SPUR = 0, KE = 2, NTH = 256; static long C0N = 10, C0D = 100, STN = 1, STD = 100; static double C0, STEP; static double *F0U, *F1U, *THU; static int DIR2[65], MEET[2][65];
/* area of { x1 <= x <= x2, y1 <= y <= y2, x^2 + y^2 <= r2 }, for 0 <= x1 <= x2, 0 <= y1 <= y2 */
static void ffun(arb_t res, const arb_t t, const arb_t r2p, const arb_t r){ arb_t a, b, one; arb_init(a); arb_init(b); arb_init(one); arb_one(one);
  arb_mul(a, t, t, PREC); arb_sub(a, r2p, a, PREC); arb_sqrtpos(a, a, PREC); arb_mul(a, a, t, PREC);
  arb_div(b, t, r, PREC); arb_min(b, b, one, PREC); arb_asin(b, b, PREC); arb_mul(b, b, r2p, PREC); arb_add(res, a, b, PREC); arb_mul_2exp_si(res, res, -1); arb_clear(a); arb_clear(b); arb_clear(one); }
static void area_rd(arb_t res, const arb_t x1, const arb_t x2, const arb_t y1, const arb_t y2, const arb_t r2){ arb_t zero, r2p, r, um, up, t, u; arb_init(zero);
  if (arb_is_nonpositive(r2)) { arb_zero(res); arb_clear(zero); return; }
  arb_init(r2p); arb_init(r); arb_init(um); arb_init(up); arb_init(t); arb_init(u); arb_max(r2p, r2, zero, PREC);
  if (!arb_is_positive(r2)) { /* r2 not separated from 0: the area lies between 0 and a quarter of the disc */ arb_const_pi(t, PREC); arb_mul(t, t, r2p, PREC); arb_mul_2exp_si(t, t, -2); arb_union(res, zero, t, PREC); }
  else { arb_sqrt(r, r2p, PREC);
    arb_mul(t, y2, y2, PREC); arb_sub(t, r2p, t, PREC); arb_sqrtpos(um, t, PREC); arb_max(um, um, x1, PREC); arb_min(um, um, x2, PREC);
    arb_mul(t, y1, y1, PREC); arb_sub(t, r2p, t, PREC); arb_sqrtpos(up, t, PREC); arb_max(up, up, x1, PREC); arb_min(up, up, x2, PREC);
    arb_sub(t, um, x1, PREC); arb_sub(u, y2, y1, PREC); arb_mul(res, t, u, PREC);
    ffun(t, up, r2p, r); arb_add(res, res, t, PREC); ffun(t, um, r2p, r); arb_sub(res, res, t, PREC);
    arb_sub(t, up, um, PREC); arb_mul(t, t, y1, PREC); arb_sub(res, res, t, PREC); arb_max(res, res, zero, PREC); }
  arb_clear(zero); arb_clear(r2p); arb_clear(r); arb_clear(um); arb_clear(up); arb_clear(t); arb_clear(u); }
static void build_spur(void){ int n1 = GD[1], n0 = GD[0], n2 = HD[2];
  arb_t hh, hb, tau2, t, u, sa, sb, d, zero, ob, ob2, th, r2, ar, a2, F, Fp, TH; arb_init(hh); arb_init(hb); arb_init(tau2); arb_init(t); arb_init(u); arb_init(sa); arb_init(sb); arb_init(d); arb_init(zero); arb_init(ob); arb_init(ob2); arb_init(th); arb_init(r2); arb_init(ar); arb_init(a2); arb_init(F); arb_init(Fp); arb_init(TH);
  arb_ptr q1 = _arb_vec_init(n1), mu1 = _arb_vec_init(n1), var1 = _arb_vec_init(n1), q0 = _arb_vec_init(n0);
  arb_set_d(hh, h2); arb_sqrt(hh, hh, PREC); arb_div_si(hb, hh, n2, PREC); arb_mul(tau2, hb, hb, PREC); arb_div_si(tau2, tau2, 12, PREC);
  for (int a = 0; a < n1; a++) { arb_set_si(sa, n1 - a); arb_div_si(sa, sa, n1, PREC); arb_set_si(sb, n1 - a - 1); arb_div_si(sb, sb, n1, PREC);
    arb_log(t, sa, PREC); arb_neg(t, t); arb_div(q1 + a, t, hh, PREC);                       /* lower end of the cell */
    arb_inv(u, hh, PREC);
    if (a == n1 - 1) { arb_add(mu1 + a, q1 + a, u, PREC); arb_mul(var1 + a, u, u, PREC); }
    else { arb_log(d, sb, PREC); arb_neg(d, d); arb_sub(d, d, t, PREC); arb_div(d, d, hh, PREC);   /* width of the cell */
      arb_sub(t, sa, sb, PREC); arb_mul(th, d, sb, PREC); arb_div(th, th, t, PREC); arb_add(mu1 + a, q1 + a, u, PREC); arb_sub(mu1 + a, mu1 + a, th, PREC);
      arb_mul(th, d, d, PREC); arb_mul(th, th, sa, PREC); arb_mul(th, th, sb, PREC); arb_div(th, th, t, PREC); arb_div(th, th, t, PREC); arb_mul(var1 + a, u, u, PREC); arb_sub(var1 + a, var1 + a, th, PREC); } }
  for (int a = 0; a < n0; a++) { arb_set_si(sa, n0 - a); arb_div_si(sa, sa, n0, PREC); arb_log(t, sa, PREC); arb_neg(t, t); arb_div(q0 + a, t, hh, PREC); }
  for (int b = 0; b < n2; b++) DIR2[b] = b < KE ? -1 : b >= n2 - KE ? 1 : 0;
  for (int y = 0; y < HD[1]; y++) { MEET[0][y] = (long)y*n2 < (long)KE*HD[1]; MEET[1][y] = (long)(y + 1)*n2 > (long)(n2 - KE)*HD[1]; }
  size_t n = (size_t)2*n1*n0*n2*(NTH + 1); F0U = calloc(n, sizeof(double)); F1U = calloc(n, sizeof(double)); THU = calloc(n, sizeof(double));
  for (int e = 0; e < 2; e++) for (int a1 = 0; a1 < n1; a1++) for (int a2i = 0; a2i < n0; a2i++) for (int b = 0; b < n2; b++) { if (!DIR2[b]) continue;
    /* distance of the midpoint of the height cell from the side of the band */
    arb_set_si(ob, DIR2[b] < 0 ? 2*b + 1 : 2*(n2 - 1 - b) + 1); arb_mul(ob, ob, hb, PREC); arb_mul_2exp_si(ob, ob, -1); arb_add(ob2, ob, hh, PREC);
    size_t o = ((((size_t)e*n1 + a1)*n0 + a2i)*n2 + b)*(NTH + 1); arb_zero(Fp); arb_zero(TH); F0U[o] = 1; F1U[o] = 0; THU[o] = 0;
    for (int J = 1; J <= NTH; J++) { arb_set_si(th, C0N*STD + J*STN*C0D); arb_div_si(th, th, C0D*STD, PREC);
      arb_mul(r2, th, th, PREC); arb_mul_2exp_si(r2, r2, -2); arb_sub(r2, r2, tau2, PREC); area_rd(ar, zero, q1 + a1, ob, ob2, r2);
      if (e) { arb_sub(r2, r2, var1 + a1, PREC); arb_add(t, mu1 + a1, q0 + a2i, PREC); area_rd(a2, mu1 + a1, t, ob, ob2, r2); arb_add(ar, ar, a2, PREC); }
      arb_neg(t, ar); arb_exp(t, t, PREC); arb_sub_si(F, t, 1, PREC); arb_neg(F, F);          /* t = 1 - F, F */
      arb_sub(u, F, Fp, PREC); arb_mul(u, u, th, PREC); arb_add(TH, TH, u, PREC); arb_set(Fp, F);
      F0U[o + J] = ub_d(t); F1U[o + J] = ub_d(F); THU[o + J] = ub_d(TH); if (F1U[o + J] < 0) F1U[o + J] = 0; if (THU[o + J] < 0) THU[o + J] = 0;
      if (!isfinite(F0U[o + J]) || !isfinite(F1U[o + J]) || !isfinite(THU[o + J]) || F0U[o + J] < 0) { printf("bad spur table\n"); exit(1); } } }
  _arb_vec_clear(q1, n1); _arb_vec_clear(mu1, n1); _arb_vec_clear(var1, n1); _arb_vec_clear(q0, n0);
  arb_clear(hh); arb_clear(hb); arb_clear(tau2); arb_clear(t); arb_clear(u); arb_clear(sa); arb_clear(sb); arb_clear(d); arb_clear(zero); arb_clear(ob); arb_clear(ob2); arb_clear(th); arb_clear(r2); arb_clear(ar); arb_clear(a2); arb_clear(F); arb_clear(Fp); arb_clear(TH); }
/* ---------- stored classes (CERT.md, section 3) ---------- */
typedef unsigned long long u64;
static inline u64 mix64(u64 x){ x ^= x >> 30; x *= 0xBF58476D1CE4E5B9ULL; x ^= x >> 27; x *= 0x94D049BB133111EBULL; return x ^ (x >> 31); }
static long OFF[MAXF + 1], MY[MAXF][MW + 1], MG[MAXF][MW + 1], NCL, CMY[MAXF]; static int JS[MAXF];
static void layout(void){ long off = 0;
  for (int f = 0; f < NF; f++) { int js = 1; for (int k = 2; k <= w; k++) if (FL[f][k] != CL) js = k; JS[f] = js; long m = NB;
    for (int k = 1; k < w; k++) MG[f][k] = 0; for (int k = 1; k <= w; k++) MY[f][k] = 0;
    MY[f][1] = m; m *= NY[1]/2;
    for (int k = 1; k < w; k++) { if (k < js) { MG[f][k] = m; m *= NG[k]; } if (FL[f][k + 1] != CL) { MY[f][k + 1] = m; m *= NY[k + 1]; } }
    OFF[f] = off; off += m; }
  OFF[NF] = off; NCL = off; for (int f = 0; f < NF; f++) { CMY[f] = 0; for (int k = 2; k <= w; k++) CMY[f] += (NY[k] - 1)*MY[f][k]; } }
static void decode(int f, long r, int *y, int *g){ for (int k = 1; k <= w; k++) y[k] = 0; for (int k = 1; k < w; k++) g[k] = 0;
  y[1] = r % (NY[1]/2); r /= NY[1]/2;
  for (int k = 1; k < w; k++) { if (k < JS[f]) { g[k] = r % NG[k]; r /= NG[k]; } if (FL[f][k + 1] != CL) { y[k + 1] = r % NY[k + 1]; r /= NY[k + 1]; } } }
static int fof(long i){ int lo = 0, hi = NF - 1; while (lo < hi) { int m = (lo + hi + 1)/2; if (OFF[m] <= i) lo = m; else hi = m - 1; } return lo; }
static u64 *BM, *RK; static long NA, NW; static float *V;
static inline long look(long i){ u64 wd = BM[i >> 6]; if (!((wd >> (i & 63)) & 1)) return -1;
  long b = i >> 9; const u64 *p = BM + (b << 3); long r = RK[b]; int k = (i >> 6) & 7; for (int j = 0; j < k; j++) r += __builtin_popcountll(p[j]);
  return r + __builtin_popcountll(wd & ((1ULL << (i & 63)) - 1)); }
static void *rdf(const char *pre, const char *ext, size_t sz, long *n){ char fn[512]; snprintf(fn, sizeof fn, "%s.%s", pre, ext); FILE *fp = fopen(fn, "rb"); long hd[4];
  if (!fp || fread(hd, sizeof(long), 4, fp) != 4 || hd[0] != 0x53503031 || hd[1] != w || hd[2] != NCL) { printf("bad file %s (magic, window or number of classes)\n", fn); exit(1); } *n = hd[3];
  char *p = malloc(sz*(size_t)hd[3] + 64); size_t tot = sz*(size_t)hd[3], done = 0; if (!p) { printf("no memory\n"); exit(1); }
  while (done < tot) { size_t k = tot - done < ((size_t)1 << 28) ? tot - done : ((size_t)1 << 28); if (fread(p + done, 1, k, fp) != k) { printf("short file %s\n", fn); exit(1); } done += k; }
  { char x; if (fread(&x, 1, 1, fp) != 0) { printf("file %s is longer than its header says\n", fn); exit(1); } } fclose(fp); return p; }
/* ---------- one class: an upper bound of the mean over the outcomes of the least bracket; *dead if an outcome has no choice inside the set ---------- */
static double evu(int f, int beta, long r, int *dead){
  int y[MW + 1], g[MW + 1], js = JS[f], pw = FL[f][w] != CL; decode(f, r, y, g);
  int nr = 0, rad[2*MW], *dst[2*MW], ry[MW + 1], rg[MW + 1]; for (int k = 0; k <= w; k++) ry[k] = rg[k] = 0; long nout = 1;
  for (int k = 1; k <= w - 1; k++) if (FL[f][k] != CL && RY[k] > 1) { rad[nr] = RY[k]; dst[nr++] = &ry[k]; nout *= RY[k]; }
  for (int k = 1; k <= w - 2 && k <= js - 1; k++) if (RG[k] > 1) { rad[nr] = RG[k]; dst[nr++] = &rg[k]; nout *= RG[k]; }
  int nly = pw ? LY : 1, nlg = pw ? LG : 1, nb = BIT ? NY[1]/2 : NY[1], b0 = BIT ? beta*(NY[1]/2) : 0, sf = SPUR ? SPUR_TO[f] : -1;
  int nL = nly*nlg, n0 = NCH[f]; nout *= (long)NG[1]*nb*NB*nL; double sum = 0;
  for (;;) { int Y[MW + 1], Gd[MW + 1]; for (int k = 1; k <= w - 1; k++) Y[k] = y[k]*RY[k] + ry[k]; for (int k = 1; k <= w - 2; k++) Gd[k] = g[k]*RG[k] + rg[k];
    int d2 = sf >= 0 ? DIR2[Y[2]] : 0, ee = d2 ? !MEET[d2 > 0][Y[1]] : 0, n1 = d2 ? NCH[sf] : 0;
    long by0[24], bg0[24], by1[24], bg1[24];
    for (int c = 0; c < n0; c++) { int f2 = CH_to[f][c]; long sy = 0, sg = 0; for (int k = 2; k <= w; k++) sy += Y[k - 1]*MY[f2][k]; for (int k = 2; k < w; k++) sg += Gd[k - 1]*MG[f2][k]; by0[c] = sy; bg0[c] = sg; }
    for (int c = 0; c < n1; c++) { int f2 = CH_to[sf][c]; long sy = 0, sg = 0; for (int k = 2; k <= w; k++) sy += Y[k - 1]*MY[f2][k]; for (int k = 2; k < w; k++) sg += Gd[k - 1]*MG[f2][k]; by1[c] = sy; bg1[c] = sg; }
    double S0[24][64], S1[24][64]; int h0[24], h1[24]; long e0b[64]; int ywL[64];
    { long low[MW + 1]; low[w - 1] = 0; for (int j = w - 2; j >= 1; j--) low[j] = Gd[j] + (long)GD[j]*low[j + 1];
      for (int c = 0; c < n0; c++) { h0[c] = 0; for (int q = 0; q < CH_ne[f][c]; q++) if (CH_e[f][c][q] == 0) h0[c] = 1; }
      for (int c = 0; c < n1; c++) { h1[c] = 0; for (int q = 0; q < CH_ne[sf][c]; q++) if (CH_e[sf][c][q] == 0) h1[c] = 1; }
      for (int ly = 0, L = 0; ly < nly; ly++) for (int lg = 0; lg < nlg; lg++, L++) { int yw = y[w]*LY + ly, gw = g[w - 1]*LG + lg; double ec[MW + 1]; ec[0] = 0;
        for (int j = 1; j < w; j++) ec[j] = (pw && FL[f][j] != CL) ? E[j][((low[j] + PJ[j]*gw)*HD[j] + Y[j])*NYL + yw] : 0;
        ywL[L] = yw; e0b[L] = (long)GD[0]*(low[1] + PJ[1]*gw);
        for (int c = 0; c < n0; c++) { double v = 0; for (int q = 0; q < CH_ne[f][c]; q++) v += ec[CH_e[f][c][q]]; S0[c][L] = v; }
        for (int c = 0; c < n1; c++) { double v = 0; for (int q = 0; q < CH_ne[sf][c]; q++) v += ec[CH_e[sf][c][q]]; S1[c][L] = v; } } }
    for (int a = 0; a < NG[1]; a++) for (int b = b0; b < b0 + nb; b++) {
      int mir = b >= NY[1]/2, yn1 = mir ? NY[1] - 1 - b : b;
      size_t so = d2 ? ((((size_t)ee*GD[1] + Gd[1])*GD[0] + a)*HD[2] + Y[2])*(NTH + 1) : 0;
      for (int bn = 0; bn < NB; bn++) { int bq = (BIT && mir) ? bn ^ 1 : bn; double v0[24], v1[24]; long r0[24], r1[24]; int any0 = 0, any1 = 0;
        for (int c = 0; c < n0; c++) { int f2 = CH_to[f][c]; long i0 = OFF[f2] + bq + yn1*MY[f2][1] + a*MG[f2][1] + (mir ? CMY[f2] - by0[c] : by0[c]) + bg0[c];
          r0[c] = look(i0); v0[c] = r0[c] >= 0 ? V[r0[c]] : 0; if (r0[c] >= 0) any0 = 1; }
        if (!any0) { *dead = 1; return 0; }
        for (int c = 0; c < n1; c++) { int f2 = CH_to[sf][c]; long i1 = OFF[f2] + bq + yn1*MY[f2][1] + a*MG[f2][1] + (mir ? CMY[f2] - by1[c] : by1[c]) + bg1[c];
          r1[c] = look(i1); v1[c] = r1[c] >= 0 ? V[r1[c]] : 0; if (r1[c] >= 0) any1 = 1; }
        double e0L[64], m0L[64], m1L[64];
        for (int L = 0; L < nL; L++) { e0L[L] = pw ? E[0][((a + e0b[L])*HD[0] + b)*NYL + ywL[L]] : 0; m0L[L] = HUGE_VAL; m1L[L] = HUGE_VAL; }
        for (int c = 0; c < n0; c++) if (r0[c] >= 0) { double v = v0[c]; const double *S = S0[c];
          if (h0[c]) for (int L = 0; L < nL; L++) { double t = v + S[L] + e0L[L]; m0L[L] = t < m0L[L] ? t : m0L[L]; } else for (int L = 0; L < nL; L++) { double t = v + S[L]; m0L[L] = t < m0L[L] ? t : m0L[L]; } }
        if (any1) for (int c = 0; c < n1; c++) if (r1[c] >= 0) { double v = v1[c]; const double *S = S1[c];
          if (h1[c]) for (int L = 0; L < nL; L++) { double t = v + S[L] + e0L[L]; m1L[L] = t < m1L[L] ? t : m1L[L]; } else for (int L = 0; L < nL; L++) { double t = v + S[L]; m1L[L] = t < m1L[L] ? t : m1L[L]; } }
        for (int L = 0; L < nL; L++) { double m0 = m0L[L], m1 = m1L[L], val = m0;
          if (any1 && m1 < m0) { int J = (int)floor((m0 - m1 - C0)/STEP); if (J > NTH) J = NTH;
            /* the bracket (6.1) with the threshold index J: (1 - F) m0 + F m1 + Theta, from upper bounds of 1 - F, F and Theta */
            if (J >= 1) { double t = F0U[so + J]*m0 + F1U[so + J]*m1 + THU[so + J]; if (t < val) val = t; } }
          sum += val; } } }
    int t = 0; while (t < nr) { if (++*dst[t] < rad[t]) break; *dst[t] = 0; t++; } if (t == nr) break; }
  return sum/(double)nout; }
/* every number of the command line must be read to its end; a list has at most n numbers (the last one is repeated) */
static long num(const char *s){ char *e; if (!*s) { printf("empty number\n"); exit(1); } long v = strtol(s, &e, 10); if (*e) { printf("bad number %s\n", s); exit(1); } return v; }
static int parse_list(char *s, int *v, int n){ int k = 1; for (; k <= n; k++) { char *e; v[k] = (int)strtol(s, &e, 10); if (e == s) { printf("bad list\n"); exit(1); } s = e; if (*s == ',') s++; else break; }
  if (*s) { printf("bad list: too many numbers or a wrong sign\n"); exit(1); } for (int q = k + 1; q <= n; q++) v[q] = v[k < n ? k : n]; return 1; }
int main(int argc, char **argv){
  if (argc < 3) { printf("usage: see the head of ck.c\n"); return 1; }
  w = (int)num(argv[1]); { char *e; h2 = strtod(argv[2], &e); if (*e || e == argv[2]) { printf("bad height %s\n", argv[2]); return 1; } } if (w < 3 || w > MW - 1 || !(h2 > 0)) { printf("bad window or height\n"); return 1; }
  char *nys = NULL, *ngs = NULL, *in = NULL, *prog = NULL, *fl = NULL, *show = NULL; int parts = 64, only0 = 0, only1 = -1, nylg = 0, nglg = 0; NYL = NGL = 0;
  for (int i = 3; i < argc; i++) { char *p = argv[i];
    if (!strncmp(p, "ny=", 3)) nys = p + 3; else if (!strncmp(p, "ng=", 3)) ngs = p + 3; else if (!strncmp(p, "nyl=", 4)) { NYL = (int)num(p + 4); nylg = 1; } else if (!strncmp(p, "ngl=", 4)) { NGL = (int)num(p + 4); nglg = 1; }
    else if (!strncmp(p, "bit=", 4)) BIT = (int)num(p + 4); else if (!strncmp(p, "mstep=", 6)) MSTEP = (int)num(p + 6); else if (!strncmp(p, "msub=", 5)) MSUB = (int)num(p + 5);
    else if (!strncmp(p, "spur=", 5)) SPUR = (int)num(p + 5); else if (!strncmp(p, "ke=", 3)) KE = (int)num(p + 3); else if (!strncmp(p, "K=", 2)) NTH = (int)num(p + 2);
    else if (!strncmp(p, "c0n=", 4)) C0N = num(p + 4); else if (!strncmp(p, "c0d=", 4)) C0D = num(p + 4); else if (!strncmp(p, "stn=", 4)) STN = num(p + 4); else if (!strncmp(p, "std=", 4)) STD = num(p + 4);
    else if (!strncmp(p, "in=", 3)) in = p + 3; else if (!strncmp(p, "prog=", 5)) prog = p + 5; else if (!strncmp(p, "fl=", 3)) fl = p + 3; else if (!strncmp(p, "parts=", 6)) parts = (int)num(p + 6);
    else if (!strncmp(p, "only=", 5)) { int nc = 0; if (sscanf(p + 5, "%d,%d%n", &only0, &only1, &nc) != 2 || p[5 + nc]) { printf("bad only=\n"); return 1; } } else if (!strncmp(p, "show=", 5)) show = p + 5;
    else { printf("unknown key %s\n", p); return 1; } }
  if (!nys || !ngs) { printf("ny= and ng= are needed\n"); return 1; }
  parse_list(nys, NY, w); parse_list(ngs, NG, w - 1); if (!nylg) NYL = NY[w]; if (!nglg) NGL = NG[w - 1];
  if ((BIT != 0 && BIT != 1) || (SPUR != 0 && SPUR != 1)) { printf("bit and spur are 0 or 1\n"); return 1; } NB = BIT ? 2 : 1;
  for (int k = 1; k <= w; k++) if (NY[k] < 1) { printf("ny: every number must be at least 1\n"); return 1; }
  for (int k = 1; k <= w - 1; k++) if (NG[k] < 1) { printf("ng: every number must be at least 1\n"); return 1; }
  if (NYL < 1 || NGL < 1 || NTH < 1 || parts < 1 || only0 < 0) { printf("nyl, ngl, K and parts must be at least 1\n"); return 1; }
  if ((MSTEP & (MSTEP - 1)) || (MSUB & (MSUB - 1))) { printf("mstep and msub must be powers of two\n"); return 1; }
  for (int k = 1; k < w; k++) if (NY[k] < 1 || NY[k + 1] % NY[k]) { printf("ny: each must divide the next\n"); return 1; }
  for (int k = 1; k < w - 1; k++) if (NG[k] < 1 || NG[k + 1] % NG[k]) { printf("ng: each must divide the next\n"); return 1; }
  if (NYL % NY[w] || NGL % NG[w - 1] || (NY[1] & 1) || NYL > 64 || NGL > 64 || MSTEP < 1 || MSUB < 1 || C0N < 1 || STN < 1 || C0D < 1 || STD < 1) { printf("bad schedule or parameters\n"); return 1; }
  HD[0] = NY[1]; for (int k = 1; k <= w - 1; k++) { HD[k] = NY[k + 1]; RY[k] = NY[k + 1]/NY[k]; } HD[w] = NYL; LY = NYL/NY[w];
  GD[0] = NG[1]; for (int k = 1; k <= w - 2; k++) { GD[k] = NG[k + 1]; RG[k] = NG[k + 1]/NG[k]; } GD[w - 1] = NGL; LG = NGL/NG[w - 1];
  if (LY*LG > 64) { printf("too many leaving cells\n"); return 1; }
  double T0 = omp_get_wtime(); automaton(); layout(); NW = ((NCL + 511)/512)*8;
  if (fl) { FILE *fp = fopen(fl, "w"); if (!fp) { printf("cannot write %s\n", fl); return 1; }
    fprintf(fp, "# frontier states of window %d in the order of the stored classes. Labels of the positions 1 (newest) to %d: C closed, I isolated, M end of the path through the first point, a number = position of the other end of its path.\n# then the first class number of the state, the choices as edges>next state (an edge is named by the position of its newer end at the decision, 0 = the new point), and the state after a spur (-1: none).\n", w, w);
    for (int f = 0; f < NF; f++) { fprintf(fp, "%d :", f); for (int k = 1; k <= w; k++) { int l = FL[f][k]; if (l == CL) fprintf(fp, " C"); else if (l == IS) fprintf(fp, " I"); else if (l == MA) fprintf(fp, " M"); else fprintf(fp, " %d", l); }
      fprintf(fp, " : %ld :", OFF[f]); for (int c = 0; c < NCH[f]; c++) { fprintf(fp, " "); if (!CH_ne[f][c]) fprintf(fp, "-"); for (int q = 0; q < CH_ne[f][c]; q++) fprintf(fp, "%s%d", q ? "+" : "", CH_e[f][c][q]); fprintf(fp, ">%d", CH_to[f][c]); } fprintf(fp, " : %d\n", SPUR_TO[f]); }
    fprintf(fp, "# stored classes in all: %ld\n", NCL); fclose(fp); }
  if (SPUR && (2*KE > HD[2] || KE < 1)) { printf("bad spur parameters\n"); return 1; }
  /* 1. the enclosed inputs, in the default rounding mode */
  { arb_t t, u; arb_init(t); arb_init(u);
    arb_set_d(t, h2); arb_mul_si(t, t, (long)MSTEP*MSTEP, PREC); arb_inv(t, t, PREC); C1U = ub_d(t);
    arb_set_d(t, h2); arb_div_si(t, t, (long)NYL*MSUB, PREC); arb_div_si(t, t, (long)NYL*MSUB, PREC); C2U = ub_d(t);
    arb_set_si(t, -TAILU); arb_exp(t, t, PREC); arb_set_d(u, h2); arb_sqrt(u, u, PREC); arb_div(t, t, u, PREC); TAILC = ub_d(t);
    arb_clear(t); arb_clear(u); }
  make_cells(); for (int j = 0; j < w; j++) make_tv(NYL/HD[j]);
  if (SPUR) build_spur();
  C0 = (double)C0N/C0D; STEP = (double)STN/STD;      /* used only to select a threshold index */
  /* 2. from here on: rounding upward */
  up_mode(); build_cost(); need_up();
  printf("w %d h2 %.17g heights", w, h2); for (int k = 1; k <= w; k++) printf(" %d", NY[k]); printf(" | %d  spacings", NYL); for (int k = 1; k < w; k++) printf(" %d", NG[k]);
  printf(" | %d  bit %d spur %d (bands %d cells, thresholds %ld/%ld + j %ld/%ld, j <= %d) mesh %d %d tail %d: stored classes %ld, tables %.1f s\n", NGL, BIT, SPUR, KE, C0N, C0D, STN, STD, NTH, MSTEP, MSUB, TAILU, NCL, omp_get_wtime() - T0); fflush(stdout);
  if (show) { /* one cost bound, for tests: show=j,yj,yw,g4,g3,..,gj (cells at the decision; the spacings from the oldest down) */
    int j, yj, yw, gg[MW]; char *q = show; j = (int)strtol(q, &q, 10); q++; yj = (int)strtol(q, &q, 10); q++; yw = (int)strtol(q, &q, 10); long code = 0;
    for (int l = w - 1; l >= j; l--) { q++; gg[l] = (int)strtol(q, &q, 10); code = l == w - 1 ? gg[l] : gg[l] + (long)GD[l]*code; }
    printf("cost bound of the edge between the ages %d and %d: %.17g\n", j, w, E[j][(code*HD[j] + yj)*NYL + yw]); }
  if (!in) return 0;
  long n; BM = rdf(in, "set", sizeof(u64), &n); if (n != NW) { printf("bad set file\n"); return 1; }
  RK = malloc(sizeof(u64)*(NW/8 + 1)); { long r = 0; for (long b = 0; b < NW/8; b++) { RK[b] = r; for (int j = 0; j < 8; j++) r += __builtin_popcountll(BM[8*b + j]); } NA = r; }
  for (long i = NCL; i < NW*64; i++) if ((BM[i >> 6] >> (i & 63)) & 1) { printf("the set has a bit beyond the last class\n"); return 1; }
  V = rdf(in, "tab", sizeof(float), &n); if (n != NA) { printf("the table does not have one entry per class of the set\n"); return 1; }
  { long bad = 0; double vmax = 0;
    #pragma omp parallel for schedule(static) reduction(+:bad) reduction(max:vmax)
    for (long i = 0; i < NA; i++) { if (!(V[i] >= 0) || !isfinite(V[i])) bad++; else if (V[i] > vmax) vmax = V[i]; }
    if (bad) { printf("NO BOUND: %ld table entries are negative or not finite\n", bad); return 2; }
    long miss = 0; for (long i = OFF[0]; i < OFF[1]; i++) if (look(i) < 0) miss++;
    if (miss) { printf("NO BOUND: %ld classes of the start frontier state are not in the set\n", miss); return 2; }
    printf("set: %ld classes of %ld (%.4f); table: all entries finite and >= 0, largest %.6f; all %ld start classes are in the set\n", NA, NCL, (double)NA/NCL, vmax, OFF[1] - OFF[0]); fflush(stdout); }
  /* 3. the pass, in parts */
  double *pmax = malloc(sizeof(double)*parts), *pmin = malloc(sizeof(double)*parts); long *pcnt = malloc(sizeof(long)*parts); char *pdone = calloc(parts, 1);
  /* sums of the two arrays as they stand in memory (whole numbers only): a progress file is taken over only for the same set and the same table */
  u64 sumset = 0, sumtab = 0;
  #pragma omp parallel for schedule(static) reduction(+:sumset)
  for (long i = 0; i < NW; i++) sumset += mix64(BM[i] + 0x9E3779B97F4A7C15ULL*(u64)(i + 1));
  #pragma omp parallel for schedule(static) reduction(+:sumtab)
  for (long i = 0; i < NA; i++) { uint32_t b; memcpy(&b, &V[i], 4); sumtab += mix64((u64)b + 0x9E3779B97F4A7C15ULL*(u64)(i + 1)); }
  printf("sums of the arrays read: set %016lx, table %016lx\n", (unsigned long)sumset, (unsigned long)sumtab); fflush(stdout);
  char tag[640]; int tgl = snprintf(tag, sizeof tag, "ck w=%d h2=%.17g ny=%s nyl=%d ng=%s ngl=%d bit=%d spur=%d ke=%d th=%ld/%ld+j%ld/%ld K=%d mesh=%d,%d classes=%ld set=%ld parts=%d sumset=%016lx sumtab=%016lx", w, h2, nys, NYL, ngs, NGL, BIT, SPUR, KE, C0N, C0D, STN, STD, NTH, MSTEP, MSUB, NCL, NA, parts, (unsigned long)sumset, (unsigned long)sumtab); if (tgl >= (int)sizeof tag) { printf("parameters too long\n"); return 1; }
  if (prog) { FILE *fp = fopen(prog, "r"); char line[1024];
    if (fp) { size_t tl = strlen(tag);   /* the whole first line must be the tag: same parameters, same number of parts, same set, same table */
      if (!fgets(line, sizeof line, fp) || strncmp(line, tag, tl) || line[tl] != '\n' || line[tl + 1]) { printf("NO BOUND: the progress file belongs to other parameters, another number of parts, another set or another table\n"); return 2; }
      int p; long c; double mx, mi; while (fgets(line, sizeof line, fp)) { if (sscanf(line, "part %d classes %ld max %la min %la", &p, &c, &mx, &mi) == 4 && p >= 0 && p < parts && !pdone[p]) { pdone[p] = 1; pcnt[p] = c; pmax[p] = mx; pmin[p] = mi; }
        else { printf("NO BOUND: the progress file has a line that is not a part line of this run, or a part twice\n"); return 2; } }
      fclose(fp); }
    else { fp = fopen(prog, "w"); if (!fp) { printf("cannot write %s\n", prog); return 1; } int bad = fprintf(fp, "%s\n", tag) < 0; if (fclose(fp)) bad = 1; if (bad) { printf("cannot write %s\n", prog); return 1; } } }
  #define CHK 16384
  long nchunk = (NCL + CHK - 1)/CHK; if (only1 < 0) only1 = parts - 1;
  for (int p = only0; p <= only1 && p < parts; p++) { if (pdone[p]) continue; long k0 = nchunk*p/parts, k1 = nchunk*(p + 1)/parts, cnt = 0, deadc = 0; double mx = -HUGE_VAL, mi = HUGE_VAL;
    #pragma omp parallel for schedule(dynamic, 1) reduction(+:cnt) reduction(+:deadc) reduction(max:mx) reduction(min:mi)
    for (long kc = k0; kc < k1; kc++) { up_mode(); long c0 = kc*CHK, c1 = c0 + CHK < NCL ? c0 + CHK : NCL; int f = fof(c0); long rr = -1;
      for (long i = c0; i < c1; i++) { if (!(i & 63) && !BM[i >> 6]) { i += 63; continue; } if (!((BM[i >> 6] >> (i & 63)) & 1)) continue; if (rr < 0) rr = look(i);
        while (i >= OFF[f + 1]) f++; long q = i - OFF[f]; int dead = 0; double t = evu(f, (int)(q % NB), q/NB, &dead); if (dead) { deadc++; rr++; continue; }
        double d = t - (double)V[rr]; if (!isfinite(d)) d = HUGE_VAL; if (d > mx) mx = d; if (d < mi) mi = d; cnt++; rr++; }
      need_up(); }
    if (deadc) { printf("NO BOUND: part %d has %ld classes with an outcome without a choice inside the set\n", p, deadc); return 2; }
    pdone[p] = 1; pcnt[p] = cnt; pmax[p] = mx; pmin[p] = mi;
    if (prog) { FILE *fp = fopen(prog, "a"); int bad = !fp; if (fp) { if (fprintf(fp, "part %d classes %ld max %a min %a (%.12f)\n", p, cnt, mx, mi, mx) < 0) bad = 1; if (fclose(fp)) bad = 1; }
      if (bad) { printf("cannot write %s: stopped (remove a cut last line from it before the next call)\n", prog); return 1; } }
    printf("part %d of %d: %ld classes, largest g(s) %.12f, %.0f s\n", p, parts, cnt, mx, omp_get_wtime() - T0); fflush(stdout); }
  long tot = 0; double mx = -HUGE_VAL, mi = HUGE_VAL; int alld = 1; for (int p = 0; p < parts; p++) { if (!pdone[p]) { alld = 0; continue; } tot += pcnt[p]; if (pcnt[p]) { if (pmax[p] > mx) mx = pmax[p]; if (pmin[p] < mi) mi = pmin[p]; } }
  if (!alld) { printf("NOT FINISHED: %ld classes checked so far, largest g(s) so far %.12f\n", tot, mx); return 3; }
  if (tot != NA) { printf("NO BOUND: %ld classes checked, the set has %ld\n", tot, NA); return 2; }
  if (!isfinite(mx) || !isfinite(mi)) { printf("NO BOUND: a value is not finite\n"); return 2; }
  printf("for: %s\n", tag);
  printf("CHECKED: all %ld classes of the set; g(s) in [%.12f, %.12f]; BOUND %.17g (%a)\n", NA, mi, mx, mx, mx);
  return 0; }
