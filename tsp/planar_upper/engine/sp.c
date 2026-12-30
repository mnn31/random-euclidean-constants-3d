/* sp.c: value iteration for the strip rule of O. B. Kir and B. Cetin ([KC2026] Section 9, [KC2026b] Section 6;
   late decision, window w), with an AGE SCHEDULE of the cells and one table entry per stored class.
   FLOAT STAGE TOOL: every number it prints is a floating-point value, none is a certified bound.
   Written from the two papers; no code of theirs is used.

   Positions 1..w hold the last w points, 1 the newest, w the oldest.  The height of the point at position k
   is known in NY[k] equal cells, the spacing between positions k and k+1 in NG[k] cells of equal probability
   (k = 1..w-1).  NY[k] divides NY[k+1], NG[k] divides NG[k+1].  At an arrival the following is revealed, and
   then the oldest point is joined (every edge contains the oldest point) and leaves:
     - the cell of the new spacing (NG[1] cells) and of the new height (NY[1] cells; with bit=1 the half of the
       height was known already, and the half of the height after it is revealed);
     - for every point that moves from position k to k+1 its cell in the finer partition NY[k+1], and the same
       for the spacings (NG[k+1]);
     - for the oldest point its cell among NYL cells (NYL a multiple of NY[w]) and for the oldest spacing its
       cell among NGL cells: used for this one decision and then dropped (no storage).
   Such a schedule depends on the age only, as Definition 6.7 and Remark 6.11 of [KC2026b] ask.  With all
   NY[k] = NYL and all NG[k] = NGL it is the plain rule; NYL = 2 NY[w] gives the leaving half-classes of
   Corollary 6.12, bit=1 the next-height bit of Corollary 6.13.

   Cost of an edge: the expected length given the cells, by the same mesh rule as fvi.c with cost=e
   (piecewise linear in the spacing and in the height difference).  This is not the cost bound of [KC2026].

   Spurs (spur=1): Definition 6.1 (iv) and 6.7 (iv) of [KC2026b] with the designated index 2 and extension
   number 1: the row is formed from the cells at the arrival that designates the point (heights of the
   positions 2 and 1 and the spacings of the ages 1 and 0, all in their cells of that arrival); bands = ke
   cells of the height partition of age 2 at each side; thresholds c0 + step*j, j <= K.

   Sets.  Without from= the table is over all stored classes.  reach=EPS then finds the set of classes that
   the rule of the table reaches from the start classes (all classes of the first frontier state) when it may
   take every choice within EPS of the best (a spur only where its probability is positive), and the
   stationary law of the rule that takes one of these choices at random (psweeps forward sweeps, mean of the
   last half); out=P writes P.set (bitmap of the reached classes) and P.tab, P.pi (table and weights, by rank
   in the bitmap).  With from=P cny=.. cng=.. (the schedule of the files P.*) the run is restricted:
     lift=1 (default): A0 = the classes whose image in the coarser schedule lies in P.set, cut to share*classes
       by the weight P.pi(image) / (number of classes with that image); all start classes are added;
     lift=2: no set, all classes; the coarser table (interpolated) is only the start of the iteration;
     lift=0: A0 = the classes that the rule of the coarser table reaches on this schedule with every choice
       within eps=; the coarser table is interpolated between the centres of its cells (imode=1, default;
       imode=0 reads the nearest coarser class, which explores too little when the cells are nested);
     K = the largest part of A0 in which every class has, for every outcome, a choice whose next class is
       inside; the start classes must be in K (else the run stops); A = the part of K reached from the start
       classes with any choices.  The table then lives on A only (bitmap with ranks), starts from the coarser
       table and takes the least cost over the choices that stay in A.
   rounds=R (with from=): after the run on A, R - 1 times: a new A0 = the classes that the rule of the present
   table reaches with every choice within eps=, where outside the present set the table is continued by the
   coarser table (shifted by the mean difference on the set); then K, A and a new run that starts from both
   tables.  The runs before the last stop at the spread rtol.  maxshare stops a set that grows too large.
   prev=Q (with from=): Q.set and Q.tab of an earlier run on THIS schedule (written by out=Q); the run starts
   with the next round from them.  So a long search can be done one round per call, each call resumable.
   outw=P (with from=): writes the mixed table on ALL classes (the table on the set, the coarser table plus
   the mean difference elsewhere) as P.set (all classes) and P.tab: the start for the next finer schedule.
   The coarser run given by from= should be such a table on all classes: a table on a small set lets the
   search see too little.
   two=1: two tables in memory.  two=2 ckpt=P: one table in memory, the new table of a sweep is written to
   P.ck or P.ck2 in turn and read back (the file whose sweep was written to the end is the checkpoint, so a
   stop in the middle of a sweep loses only that sweep; resume=P continues, with P.set).
   With lift=0 and ckpt=P the first search of the set saves its two bitmaps to P.rmk and P.rdn every rsave=
   seconds (600) and a new start with the same arguments goes on from them.  two=0: updates in
   place (slow to settle; kept for tests).  stopat=SECONDS stops after the sweep in which the time is reached.
   Layout: the lowest digits of a class number are the bit and the newest height and spacing, so the classes
   that follow one class lie together in the table.

   Stored classes: for a frontier state the heights at the positions that are not closed and the spacings
   before the last such position; one of each mirror pair (height of position 1 in the lower half).

   usage: sp w h2 ny=a1,..,aw nyl=L ng=b1,..,b(w-1) ngl=M [bit=1] [spur=1 ke=2 c0=0.1 step=0.01 K=256]
             [tol=2e-6] [maxsw=300] [mstep=32] [msub=32] [reach=EPS] [psweeps=40] [out=P]
             [from=P cny=.. cng=.. lift=1 share=0.12 | lift=0 eps=0.02] [rounds=R rtol=2e-5 maxshare=0.3]
             [imode=1|0] [prev=Q] [outw=P] [two=1|2|0] [ckpt=P every=5]
             [resume=P] [stopat=SECONDS] [maxcl=N: do nothing if there are more than N stored classes]
   build: gcc -O3 -march=native -fopenmp -o sp sp.c -lm */
#define _GNU_SOURCE
#include <unistd.h>
#include <fcntl.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>
#define MW 7
#define CL (-1)
#define IS (-2)
#define MA (-3)
static int w; static double h2, hh;
/* ---------- frontier automaton ---------- */
#define MAXF 4096
static int NF, FL[MAXF][MW + 1];          /* labels of positions 1..w */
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
    for (int j = -1; j < w; j++) for (int k = j; k < w; k++) { if (j == -1 && k != -1) continue; if (j >= 0 && k == j && 0) continue;
      /* edges: none (j = k = -1), one (j = k >= 0), two (j < k) */
      int pl[MW + 2]; pl[0] = IS; for (int i = 1; i <= w; i++) pl[i] = FL[f][i]; int ne = 0, e[2] = { -1, -1 };
      if (j >= 0) { if (!join(pl, w, j)) continue; e[ne++] = j; if (k > j) { if (!join(pl, w, k)) continue; e[ne++] = k; } }
      if (pl[w] != CL) continue;
      int nl[MW + 1]; for (int i = 1; i <= w; i++) nl[i] = pl[i - 1] >= 0 ? pl[i - 1] + 1 : pl[i - 1];
      int t = ffind(nl); if (t < 0) { t = NF++; if (NF > MAXF) { printf("too many frontier states\n"); exit(1); } memcpy(FL[t], nl, sizeof nl); }
      int c = NCH[f]++; CH_ne[f][c] = ne; CH_e[f][c][0] = e[0]; CH_e[f][c][1] = ne > 1 ? e[1] : -1; CH_to[f][c] = t; } }
  /* live states: drop states without a choice into the kept set, until stable */
  int keep[MAXF], ch = 1; for (int f = 0; f < NF; f++) keep[f] = 1;
  while (ch) { ch = 0; for (int f = 0; f < NF; f++) if (keep[f]) { int ok = 0; for (int c = 0; c < NCH[f]; c++) if (keep[CH_to[f][c]]) ok = 1; if (!ok) { keep[f] = 0; ch = 1; } } }
  int map[MAXF], n = 0; for (int f = 0; f < NF; f++) map[f] = keep[f] ? n++ : -1;
  for (int f = 0; f < NF; f++) if (keep[f]) { int g = map[f], m = 0; memcpy(FL[g], FL[f], sizeof FL[f]);
    for (int c = 0; c < NCH[f]; c++) if (keep[CH_to[f][c]]) { CH_ne[g][m] = CH_ne[f][c]; CH_e[g][m][0] = CH_e[f][c][0]; CH_e[g][m][1] = CH_e[f][c][1]; CH_to[g][m] = map[CH_to[f][c]]; m++; } NCH[g] = m; }
  int all = NF; NF = n; long nc = 0; for (int f = 0; f < NF; f++) nc += NCH[f];
  /* spurs ([KC2026] Section 9, designated index 2): from a state with an isolated vertex at position 2 to the state with that position closed */
  int nsp = 0; for (int f = 0; f < NF; f++) { SPUR_TO[f] = -1; if (w >= 2 && FL[f][2] == IS) { int nl[MW + 1]; memcpy(nl, FL[f], sizeof nl); nl[2] = CL; SPUR_TO[f] = ffind(nl); if (SPUR_TO[f] >= 0) nsp++; } }
  printf("frontier states: reached %d, live %d, allowed choices %ld, states that allow a spur %d\n", all, NF, nc, nsp); }/* ---------- schedule ---------- */
static int NY[MW + 2], NG[MW + 2], NYL, NGL, BIT = 0, NB = 1;
static int HD[MW + 1], GD[MW + 1];        /* resolutions at the decision: heights of positions 0 (new) .. w, spacings 0 .. w-1 */
static int RY[MW + 1], RG[MW + 1], LY, LG; /* refinement factors: position k -> k+1, and of the leaving point and spacing */
/* ---------- edge costs: E[j][(code_j*HD[j] + Y_j)*NYL + Y_w], code_j = G_j + GD[j]*code_{j+1} (spacings j..w-1 at the decision) ---------- */
static double *E[MW + 1]; static long PJ[MW + 1];   /* PJ[j] = product of GD[j..w-2] */
static int MSTEP = 32, MSUB = 32; static double TAILU = 20.0;
typedef struct { int n0, nb; double *nu; } cell;
static cell *CELL[MW + 1];                /* per decision spacing i: its GD[i] cells on the mesh */
static void make_cells(void){ double du = 1.0/MSTEP;
  for (int i = 0; i < w; i++) { int n = GD[i]; CELL[i] = malloc(sizeof(cell)*n);
    for (int r = 0; r < n; r++) { double a = -log(1 - (double)r/n), b = r == n - 1 ? a + TAILU : -log(1 - (double)(r + 1)/n);
      int n0 = (int)floor(a/du + 1e-12), n1 = (int)ceil(b/du - 1e-12), nb = n1 - n0; double *nu = calloc(nb + 1, sizeof(double)), pr = r == n - 1 ? exp(-a) : exp(-a) - exp(-b);
      for (int j = 0; j < nb; j++) { double ua = fmax(a, (n0 + j)*du), ub = fmin(b, (n0 + j + 1)*du); if (ub <= ua) continue;
        double mm = exp(-ua) - exp(-ub), mean = ((ua + 1)*exp(-ua) - (ub + 1)*exp(-ub))/mm, xl = (n0 + j)*du, xr = (n0 + j + 1)*du;
        nu[j] += mm/pr*(xr - mean)/du; nu[j + 1] += mm/pr*(mean - xl)/du; }
      if (r == n - 1) nu[nb] += exp(-TAILU);
      CELL[i][r].n0 = n0; CELL[i][r].nb = nb; CELL[i][r].nu = nu; } } }
/* KH[R][(d + NYL)*NX + n] = mean of sqrt(x_n^2 + v^2), x_n = n du/hh, v = d w2 + s, w2 = hh/NYL, s = U1 R w2 - U2 w2 (U1, U2 uniform) */
static double *KH[65]; static long NX;
static void make_kh(int R){ if (KH[R]) return; int ny = MSUB, nn = (R + 1)*ny; double w2 = hh/NYL, st = w2/ny, *tv = calloc(nn + 1, sizeof(double)), du = 1.0/MSTEP;
  /* density of s on [-w2, R w2]: 0 at -w2, 1/(R w2) on [0, (R-1) w2], 0 at R w2; linear between */
  for (int k = 0; k < nn; k++) { double a = -w2 + k*st, b = a + st, da, db, top = 1/(R*w2);
    da = a <= 0 ? top*(a + w2)/w2 : a >= (R - 1)*w2 ? top*(R*w2 - a)/w2 : top; db = b <= 0 ? top*(b + w2)/w2 : b >= (R - 1)*w2 ? top*(R*w2 - b)/w2 : top;
    double mm = (da + db)/2*st; if (mm <= 0) continue; double mean = a + st*(da + 2*db)/(3*(da + db));
    tv[k] += mm*(b - mean)/st; tv[k + 1] += mm*(mean - a)/st; }
  long nd = 2*NYL + 1; KH[R] = malloc(sizeof(double)*nd*NX);
  #pragma omp parallel for schedule(dynamic, 1)
  for (long d = -NYL; d <= NYL; d++) for (long n = 0; n < NX; n++) { double x = n*du/hh, sv = 0;
    for (int k = 0; k <= nn; k++) { double v = d*w2 - w2 + k*st; sv += tv[k]*sqrt(x*x + v*v); } KH[R][(d + NYL)*NX + n] = sv; }
  free(tv); }
static void rec_cost(int j, long code, const double *p, int cur, int off0, int ntail){
  /* p = law of the sum of the spacings j+1..w-1 on the mesh (cur nodes from off0); extend by spacing j */
  for (int r = 0; r < GD[j]; r++) { const cell *c = &CELL[j][r]; int cur2 = cur + c->nb, off2 = off0 + c->n0, nt2 = ntail + (r == GD[j] - 1); double *q = calloc(cur2, sizeof(double));
    for (int i = 0; i < cur; i++) if (p[i] != 0) for (int t = 0; t <= c->nb; t++) q[i + t] += p[i]*c->nu[t];
    long code2 = r + (long)GD[j]*code; int R = NYL/HD[j]; const double *K = KH[R];
    if (off2 + cur2 > NX) { printf("mesh too short\n"); exit(1); }
    /* dot products for every offset d = Y_j R - Y_w */
    double *dot = malloc(sizeof(double)*(2*NYL + 1));
    for (long d = -(NYL - 1); d <= NYL - R; d++) { const double *kk = K + (d + NYL)*NX + off2; double s = 0; for (int i = 0; i < cur2; i++) s += q[i]*kk[i]; dot[d + NYL] = s + nt2*exp(-TAILU)/hh; }
    for (int yj = 0; yj < HD[j]; yj++) for (int yw = 0; yw < NYL; yw++) E[j][(code2*HD[j] + yj)*NYL + yw] = dot[(long)yj*R - yw + NYL];
    free(dot); if (j > 0) rec_cost(j - 1, code2, q, cur2, off2, nt2); free(q); } }
static void build_cost(void){ make_cells(); double du = 1.0/MSTEP; long nx = 1; for (int i = 0; i < w; i++) nx += (long)ceil((log((double)GD[i]) + TAILU)/du) + 2; NX = nx;
  PJ[w - 1] = 1; for (int j = w - 2; j >= 0; j--) PJ[j] = PJ[j + 1]*GD[j];
  for (int j = 0; j < w; j++) { make_kh(NYL/HD[j]); long n = PJ[j]*GD[w - 1]*HD[j]*NYL; E[j] = malloc(sizeof(double)*n); }
  /* top level in parallel over the cells of the oldest spacing */
  #pragma omp parallel for schedule(dynamic, 1)
  for (int r = 0; r < GD[w - 1]; r++) { int j = w - 1; const cell *c = &CELL[j][r]; int cur2 = 1 + c->nb, off2 = c->n0, nt2 = (r == GD[j] - 1); double *q = calloc(cur2, sizeof(double));
    for (int t = 0; t <= c->nb; t++) q[t] = c->nu[t];
    int R = NYL/HD[j]; const double *K = KH[R]; double *dot = malloc(sizeof(double)*(2*NYL + 1));
    for (long d = -(NYL - 1); d <= NYL - R; d++) { const double *kk = K + (d + NYL)*NX + off2; double s = 0; for (int i = 0; i < cur2; i++) s += q[i]*kk[i]; dot[d + NYL] = s + nt2*exp(-TAILU)/hh; }
    for (int yj = 0; yj < HD[j]; yj++) for (int yw = 0; yw < NYL; yw++) E[j][((long)r*HD[j] + yj)*NYL + yw] = dot[(long)yj*R - yw + NYL];
    free(dot); if (j > 0) rec_cost(j - 1, r, q, cur2, off2, nt2); free(q); } }
/* ---------- spurs ([KC2026b] Definition 6.1 (iv), 6.7 (iv)), floats ---------- */
static int SPUR = 0, KE = 2, NTH = 256; static double C0 = 0.1, STEP = 0.01, EPS = 0; static double *SRR, *SRT; static int DIR2[65], MEET[2][65];
static double area_rd(double x1, double x2, double y1, double y2, double r2){ if (r2 <= x1*x1 + y1*y1 || x2 <= x1) return 0; double r = sqrt(r2);
  #define FF(t) ((t) >= r ? 0.25*M_PI*r2 : 0.5*((t)*sqrt(r2 - (t)*(t)) + r2*asin((t)/r)))
  double um = r2 - y2*y2 > 0 ? sqrt(r2 - y2*y2) : 0, up = r2 - y1*y1 > 0 ? sqrt(r2 - y1*y1) : 0; um = fmin(fmax(um, x1), x2); up = fmin(fmax(up, x1), x2);
  return (um - x1)*(y2 - y1) + FF(up) - FF(um) - y1*(up - um); }
static void build_spur(void){ int n1 = GD[1], n0 = GD[0], n2 = HD[2]; double q1[65], mu1[65], var1[65], q0[65], hb = hh/n2;
  for (int a = 0; a < n1; a++) { double sa = 1 - (double)a/n1, sb = 1 - (double)(a + 1)/n1; q1[a] = -log(sa)/hh;
    if (a == n1 - 1) { mu1[a] = q1[a] + 1/hh; var1[a] = 1/(hh*hh); } else { double d = (-log(sb) + log(sa))/hh; mu1[a] = q1[a] + 1/hh - d*sb/(sa - sb); var1[a] = 1/(hh*hh) - d*d*sa*sb/((sa - sb)*(sa - sb)); } }
  for (int a = 0; a < n0; a++) q0[a] = -log(1 - (double)a/n0)/hh;
  for (int b = 0; b < n2; b++) DIR2[b] = b < KE ? -1 : b >= n2 - KE ? 1 : 0;
  for (int y = 0; y < HD[1]; y++) { MEET[0][y] = (long)y*n2 < (long)KE*HD[1]; MEET[1][y] = (long)(y + 1)*n2 > (long)(n2 - KE)*HD[1]; }
  size_t n = (size_t)2*n1*n0*n2*(NTH + 1); SRR = calloc(n, sizeof(double)); SRT = calloc(n, sizeof(double));
  for (int e = 0; e < 2; e++) for (int a1 = 0; a1 < n1; a1++) for (int a2 = 0; a2 < n0; a2++) for (int b = 0; b < n2; b++) { if (!DIR2[b]) continue;
    double ob = DIR2[b] < 0 ? (b + 0.5)*hb : hh - (b + 0.5)*hb, tau2 = hb*hb/12; size_t o = ((((size_t)e*n1 + a1)*n0 + a2)*n2 + b)*(NTH + 1);
    for (int J = 1; J <= NTH; J++) { double th = C0 + J*STEP, ar = area_rd(0, q1[a1], ob, ob + hh, th*th/4 - tau2);
      if (e) ar += area_rd(mu1[a1], mu1[a1] + q0[a2], ob, ob + hh, th*th/4 - var1[a1] - tau2);
      SRR[o + J] = 1 - exp(-ar); SRT[o + J] = SRT[o + J - 1] + (SRR[o + J] - SRR[o + J - 1])*th; } } }
/* ---------- stored classes ---------- */
typedef unsigned long long u64;
typedef struct { int NY[MW + 2], NG[MW + 2]; long OFF[MAXF + 1], BS[MAXF], MY[MAXF][MW + 1], MG[MAXF][MW + 1], N; } lay;
static lay L0; static int JS[MAXF]; static long NCL, CMY[MAXF];
static void layout(lay *L, const int *ny, const int *ng){ long off = 0; for (int k = 1; k <= w; k++) L->NY[k] = ny[k]; for (int k = 1; k < w; k++) L->NG[k] = ng[k];
  for (int f = 0; f < NF; f++) { int js = 1; for (int k = 2; k <= w; k++) if (FL[f][k] != CL) js = k; JS[f] = js; long m = 1;
    for (int k = 1; k < w; k++) L->MG[f][k] = 0; for (int k = 1; k <= w; k++) L->MY[f][k] = 0;
    /* digits from the lowest: the bit, then by age the height and the spacing after it (the classes that follow one class lie together) */
    m = NB; L->MY[f][1] = m; m *= ny[1]/2;
    for (int k = 1; k < w; k++) { if (k < js) { L->MG[f][k] = m; m *= ng[k]; } if (FL[f][k + 1] != CL) { L->MY[f][k + 1] = m; m *= ny[k + 1]; } }
    L->BS[f] = m/NB; L->OFF[f] = off; off += m; }
  L->OFF[NF] = off; L->N = off; }
static inline long cidx(int f2, int bn, const int *yn, const int *gn){ long i = L0.OFF[f2] + bn; for (int k = 1; k <= w; k++) i += yn[k]*L0.MY[f2][k]; for (int k = 1; k < w; k++) i += gn[k]*L0.MG[f2][k]; return i; }
static void decode(const lay *L, int f, long r, int *y, int *g){ for (int k = 1; k <= w; k++) y[k] = 0; for (int k = 1; k < w; k++) g[k] = 0;
  y[1] = r % (L->NY[1]/2); r /= L->NY[1]/2;
  for (int k = 1; k < w; k++) { if (k < JS[f]) { g[k] = r % L->NG[k]; r /= L->NG[k]; } if (FL[f][k + 1] != CL) { y[k + 1] = r % L->NY[k + 1]; r /= L->NY[k + 1]; } } }
static int fof(const lay *L, long i){ int lo = 0, hi = NF - 1; while (lo < hi) { int m = (lo + hi + 1)/2; if (L->OFF[m] <= i) lo = m; else hi = m - 1; } return lo; }
/* ---------- the set: bitmap over the classes with ranks; BM = NULL means all classes ---------- */
static u64 *BM = NULL, *RK = NULL; static long NA, NW;
static inline int inset(long i){ return !BM || ((BM[i >> 6] >> (i & 63)) & 1); }
static inline long look(long i){ if (!BM) return i; u64 wd = BM[i >> 6]; if (!((wd >> (i & 63)) & 1)) return -1;
  long b = i >> 9; const u64 *p = BM + (b << 3); long r = RK[b]; int k = (i >> 6) & 7; for (int j = 0; j < k; j++) r += __builtin_popcountll(p[j]);
  return r + __builtin_popcountll(wd & ((1ULL << (i & 63)) - 1)); }
static u64 *mkrank(const u64 *B, long nw, long *na);
static void build_rank(void){ free(RK); RK = mkrank(BM, NW, &NA); }
static inline void setbit(u64 *M, long i){ __atomic_fetch_or(&M[i >> 6], 1ULL << (i & 63), __ATOMIC_RELAXED); }
static inline void clrbit(u64 *M, long i){ __atomic_fetch_and(&M[i >> 6], ~(1ULL << (i & 63)), __ATOMIC_RELAXED); }
static inline int getbit(const u64 *M, long i){ return (M[i >> 6] >> (i & 63)) & 1; }
static u64 *mkrank(const u64 *B, long nw, long *na){ u64 *R = malloc(sizeof(u64)*(nw/8 + 1)); long r = 0; for (long b = 0; b < nw/8; b++) { R[b] = r; for (int j = 0; j < 8; j++) r += __builtin_popcountll(B[8*b + j]); } *na = r; return R; }
/* ---------- the coarser run (from=): its layout, set, table and weights (by rank), and the maps of the cells ---------- */
static lay LC; static u64 *CBM = NULL, *CRK = NULL; static float *CT = NULL, *CP = NULL; static long CNA; static int mY[MW + 1][65], mG[MW + 1][65], VC = 0; static double DELTA = 0; static double cY[MW + 1][65], cG[MW + 1][65];
static inline long clook(long i){ u64 wd = CBM[i >> 6]; if (!((wd >> (i & 63)) & 1)) return -1;
  long b = i >> 9; const u64 *p = CBM + (b << 3); long r = CRK[b]; int k = (i >> 6) & 7; for (int j = 0; j < k; j++) r += __builtin_popcountll(p[j]);
  return r + __builtin_popcountll(wd & ((1ULL << (i & 63)) - 1)); }
static inline long cimg(int f2, int bn, const int *yn, const int *gn){ long i = LC.OFF[f2] + bn; for (int k = 1; k <= w; k++) i += mY[k][yn[k]]*LC.MY[f2][k]; for (int k = 1; k < w; k++) i += mG[k][gn[k]]*LC.MG[f2][k]; return i; }
/* the value of the coarser table at a class of this schedule: interpolation between the centres of the coarser cells,
   on the simplex of the sorted fractions (one read per stored digit, plus one); heights by the centre of the cell,
   spacings by the mean of the cell, with linear extrapolation beyond the outer centres.  A corner that the coarser set does
   not hold takes the value of the corner before it; without the first corner the nearest coarser class is tried.
   IMODE 0 reads the nearest coarser class only. */
static int IY0[MW + 1][65], IG0[MW + 1][65], IMODE = 1; static double FY[MW + 1][65], FG[MW + 1][65];
static inline double cval(int f2, int bn, const int *yn, const int *gn, int *ok){
  if (!IMODE) { long rc = clook(cimg(f2, bn, yn, gn)); *ok = rc >= 0; return rc >= 0 ? CT[rc] : 0; }
  long base = LC.OFF[f2] + bn, st[2*MW]; double fr[2*MW]; int nd = 0, ord[2*MW];
  for (int k = 1; k <= w; k++) if (LC.MY[f2][k]) { base += IY0[k][yn[k]]*LC.MY[f2][k]; if (FY[k][yn[k]] != 0) { st[nd] = LC.MY[f2][k]; fr[nd] = FY[k][yn[k]]; nd++; } }
  for (int k = 1; k < w; k++) if (LC.MG[f2][k]) { base += IG0[k][gn[k]]*LC.MG[f2][k]; if (FG[k][gn[k]] != 0) { st[nd] = LC.MG[f2][k]; fr[nd] = FG[k][gn[k]]; nd++; } }
  long rc = clook(base); if (rc < 0) { rc = clook(cimg(f2, bn, yn, gn)); *ok = rc >= 0; return rc >= 0 ? CT[rc] : 0; }
  *ok = 1; for (int i = 0; i < nd; i++) { int j = i; while (j > 0 && fr[ord[j - 1]] < fr[i]) { ord[j] = ord[j - 1]; j--; } ord[j] = i; }
  double last = CT[rc], v = nd ? (1 - fr[ord[0]])*last : last;
  for (int i = 0; i < nd; i++) { base += st[ord[i]]; rc = clook(base); if (rc >= 0) last = CT[rc]; v += (fr[ord[i]] - (i + 1 < nd ? fr[ord[i + 1]] : 0))*last; }
  return v; }
/* ---------- one state ----------
   (f, beta, r): frontier state, bit, and the number of the class among those of f with this bit.
   mode 0: the mean over the outcomes of the least cost (V on the set).
   mode 1: only the test that every outcome has a choice inside the set (*dead).
   mode 2: mark in MK every class inside the set that some choice (with or without the spur) leads to.
   mode 3: follow the table: every choice within EPS of the best gets an equal share; mark the classes in MK
           (if MK) and add mass*share to P2 at their ranks (if P2).
   With VC = 1 the values are those of the coarser run at the image of the class (a choice whose image is
   not in the coarser set is left out).  With VC = 2 the value of a class of the present set is that of the
   table, and of any other class that of the coarser run plus DELTA; the marks then run over all classes. */
static double ev(int f, int beta, long r, const float *V, int mode, int *dead, double mass, float *P2, u64 *MK){
  int y[MW + 1], g[MW + 1], js = JS[f], pw = FL[f][w] != CL; decode(&L0, f, r, y, g);
  int nr = 0, rad[2*MW], *dst[2*MW], ry[MW + 1], rg[MW + 1]; for (int k = 0; k <= w; k++) ry[k] = rg[k] = 0; long nout = 1;
  for (int k = 1; k <= w - 1; k++) if (FL[f][k] != CL && RY[k] > 1) { rad[nr] = RY[k]; dst[nr++] = &ry[k]; nout *= RY[k]; }
  for (int k = 1; k <= w - 2 && k <= js - 1; k++) if (RG[k] > 1) { rad[nr] = RG[k]; dst[nr++] = &rg[k]; nout *= RG[k]; }
  int nly = pw ? LY : 1, nlg = pw ? LG : 1, nb = BIT ? NY[1]/2 : NY[1], b0 = BIT ? beta*(NY[1]/2) : 0, sf = SPUR ? SPUR_TO[f] : -1, costs = mode == 0 || mode == 3;
  if (!costs) nly = nlg = 1;
  int nL = nly*nlg, n0 = NCH[f]; nout *= (long)NG[1]*nb*NB*nL; double sum = 0, sh = mass/nout;
  for (;;) { int Y[MW + 1], Gd[MW + 1]; for (int k = 1; k <= w - 1; k++) Y[k] = y[k]*RY[k] + ry[k]; for (int k = 1; k <= w - 2; k++) Gd[k] = g[k]*RG[k] + rg[k];
    int d2 = sf >= 0 ? DIR2[Y[2]] : 0, ee = d2 ? !MEET[d2 > 0][Y[1]] : 0, n1 = d2 ? NCH[sf] : 0;
    /* the part of the index of the next class that does not depend on the new point */
    long by0[24], bg0[24], by1[24], bg1[24];
    for (int c = 0; c < n0; c++) { int f2 = CH_to[f][c]; long sy = 0, sg = 0; for (int k = 2; k <= w; k++) sy += Y[k - 1]*L0.MY[f2][k]; for (int k = 2; k < w; k++) sg += Gd[k - 1]*L0.MG[f2][k]; by0[c] = sy; bg0[c] = sg; }
    for (int c = 0; c < n1; c++) { int f2 = CH_to[sf][c]; long sy = 0, sg = 0; for (int k = 2; k <= w; k++) sy += Y[k - 1]*L0.MY[f2][k]; for (int k = 2; k < w; k++) sg += Gd[k - 1]*L0.MG[f2][k]; by1[c] = sy; bg1[c] = sg; }
    /* per cell of the leaving point and spacing: the cost of the edges to the old points, summed per choice */
    double S0[24][64], S1[24][64]; int h0[24], h1[24]; long e0b[64]; int ywL[64];
    if (costs) { long low[MW + 1]; low[w - 1] = 0; for (int j = w - 2; j >= 1; j--) low[j] = Gd[j] + (long)GD[j]*low[j + 1];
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
      int yn[MW + 1], gn[MW + 1]; if (VC) { yn[1] = b; for (int k = 2; k <= w; k++) yn[k] = Y[k - 1]; gn[1] = a; for (int k = 2; k < w; k++) gn[k] = Gd[k - 1]; if (mir) for (int k = 1; k <= w; k++) yn[k] = NY[k] - 1 - yn[k]; }
      for (int bn = 0; bn < NB; bn++) { int bq = (BIT && mir) ? bn ^ 1 : bn; double v0[24], v1[24], w0[24], w1[24]; long i0[24], i1[24], r0[24], r1[24]; int any0 = 0, any1 = 0;
        for (int c = 0; c < n0; c++) { int f2 = CH_to[f][c]; i0[c] = L0.OFF[f2] + bq + yn1*L0.MY[f2][1] + a*L0.MG[f2][1] + (mir ? CMY[f2] - by0[c] : by0[c]) + bg0[c];
          if (VC == 2) { long rk = look(i0[c]); if (rk >= 0) { r0[c] = i0[c]; v0[c] = V[rk]; } else { int ok; double cv = cval(f2, bq, yn, gn, &ok); r0[c] = ok ? i0[c] : -1; v0[c] = ok ? cv + DELTA : 0; } }
          else if (VC) { int ok; double cv = cval(f2, bq, yn, gn, &ok); r0[c] = ok ? i0[c] : -1; v0[c] = ok ? cv : 0; } else if (V) { r0[c] = look(i0[c]); v0[c] = r0[c] >= 0 ? V[r0[c]] : 0; } else { r0[c] = inset(i0[c]) ? 0 : -1; v0[c] = 0; } if (r0[c] >= 0) any0 = 1; w0[c] = 0; }
        if (!any0) { *dead = 1; if (VC) continue; return 1e30; }
        for (int c = 0; c < n1; c++) { int f2 = CH_to[sf][c]; i1[c] = L0.OFF[f2] + bq + yn1*L0.MY[f2][1] + a*L0.MG[f2][1] + (mir ? CMY[f2] - by1[c] : by1[c]) + bg1[c];
          if (VC == 2) { long rk = look(i1[c]); if (rk >= 0) { r1[c] = i1[c]; v1[c] = V[rk]; } else { int ok; double cv = cval(f2, bq, yn, gn, &ok); r1[c] = ok ? i1[c] : -1; v1[c] = ok ? cv + DELTA : 0; } }
          else if (VC) { int ok; double cv = cval(f2, bq, yn, gn, &ok); r1[c] = ok ? i1[c] : -1; v1[c] = ok ? cv : 0; } else if (V) { r1[c] = look(i1[c]); v1[c] = r1[c] >= 0 ? V[r1[c]] : 0; } else { r1[c] = inset(i1[c]) ? 0 : -1; v1[c] = 0; } if (r1[c] >= 0) any1 = 1; w1[c] = 0; }
        if (mode == 1) continue;
        if (mode == 2) { for (int c = 0; c < n0; c++) if (r0[c] >= 0) setbit(MK, i0[c]); for (int c = 0; c < n1; c++) if (r1[c] >= 0) setbit(MK, i1[c]); continue; }
        double e0L[64], m0L[64], m1L[64];
        for (int L = 0; L < nL; L++) { e0L[L] = pw ? E[0][((a + e0b[L])*HD[0] + b)*NYL + ywL[L]] : 0; m0L[L] = 1e30; m1L[L] = 1e30; }
        for (int c = 0; c < n0; c++) if (r0[c] >= 0) { double v = v0[c]; const double *S = S0[c];
          if (h0[c]) for (int L = 0; L < nL; L++) { double t = v + S[L] + e0L[L]; m0L[L] = t < m0L[L] ? t : m0L[L]; } else for (int L = 0; L < nL; L++) { double t = v + S[L]; m0L[L] = t < m0L[L] ? t : m0L[L]; } }
        if (any1) for (int c = 0; c < n1; c++) if (r1[c] >= 0) { double v = v1[c]; const double *S = S1[c];
          if (h1[c]) for (int L = 0; L < nL; L++) { double t = v + S[L] + e0L[L]; m1L[L] = t < m1L[L] ? t : m1L[L]; } else for (int L = 0; L < nL; L++) { double t = v + S[L]; m1L[L] = t < m1L[L] ? t : m1L[L]; } }
        for (int L = 0; L < nL; L++) { double m0 = m0L[L], m1 = m1L[L], R = 0, val = m0;
          if (any1 && m1 < m0 - C0 - STEP) { int J = (int)floor((m0 - m1 - C0)/STEP + 1e-12); if (J > NTH) J = NTH; if (J >= 1) { R = SRR[so + J]; val = m0 + R*(m1 - m0) + SRT[so + J]; } }
          sum += val;
          if (mode == 3) { int k0 = 0, k1 = 0; double c0v[24], c1v[24];
            for (int c = 0; c < n0; c++) if (r0[c] >= 0) { c0v[c] = v0[c] + S0[c][L] + (h0[c] ? e0L[L] : 0); if (c0v[c] <= m0 + EPS) k0++; }
            for (int c = 0; c < n0; c++) if (r0[c] >= 0 && c0v[c] <= m0 + EPS) w0[c] += (1 - R)/k0;
            if (R > 0) { for (int c = 0; c < n1; c++) if (r1[c] >= 0) { c1v[c] = v1[c] + S1[c][L] + (h1[c] ? e0L[L] : 0); if (c1v[c] <= m1 + EPS) k1++; }
              for (int c = 0; c < n1; c++) if (r1[c] >= 0 && c1v[c] <= m1 + EPS) w1[c] += R/k1; } } }
        if (mode == 3) { for (int c = 0; c < n0; c++) if (w0[c] > 0) { if (MK) setbit(MK, i0[c]); if (P2) { float add = (float)(sh*w0[c]);
              #pragma omp atomic
              P2[r0[c]] += add; } }
          for (int c = 0; c < n1; c++) if (w1[c] > 0) { if (MK) setbit(MK, i1[c]); if (P2) { float add = (float)(sh*w1[c]);
              #pragma omp atomic
              P2[r1[c]] += add; } } } } }
    int t = 0; while (t < nr) { if (++*dst[t] < rad[t]) break; *dst[t] = 0; t++; } if (t == nr) break; }
  return sum/nout; }
#define CHK 16384
/* loop over the classes of the set in chunks: i = class, rr = its rank, f, q = index inside the frontier state */
#define FORSET(body) \
  for (long c0_ = 0; c0_ < NCL; c0_ += CHK) { long c1_ = c0_ + CHK < NCL ? c0_ + CHK : NCL; int f = fof(&L0, c0_); long rr = BM ? -1 : c0_; \
    for (long i = c0_; i < c1_; i++) { if (BM) { if (!(i & 63) && !BM[i >> 6]) { i += 63; continue; } if (!getbit(BM, i)) continue; if (rr < 0) rr = RK ? look(i) : 0; } \
      while (i >= L0.OFF[f + 1]) f++; long q = i - L0.OFF[f]; { body } rr++; } }
static double T0, RSAVE = 600;
/* one sweep.  V2 != NULL: V2 = T V (two tables); else V = T V - c in place.  Returns lo, hi of T V - V. */
static void sweep(float *V, float *V2, double c, double *plo, double *phi, double *pmn){ double lo = 1e30, hi = -1e30, mn = 1e30;
  #pragma omp parallel for schedule(dynamic, 1) reduction(min:lo) reduction(max:hi) reduction(min:mn)
  FORSET( int dead = 0; double t = ev(f, (int)(q % NB), q/NB, V, 0, &dead, 0, NULL, NULL); if (dead) { printf("a class of the set has an outcome without a choice inside the set\n"); exit(2); }
    double d = t - V[rr]; if (d < lo) lo = d; if (d > hi) hi = d; if (t < mn) mn = t; if (V2) V2[rr] = (float)t; else V[rr] = (float)(t - c); )
  *plo = lo; *phi = hi; *pmn = mn; }
/* K: remove classes that have an outcome without a choice inside, until nothing changes */
static long close_K(void){ long tot = 0;
  for (int round = 1; ; round++) { long bad = 0;
    #pragma omp parallel for schedule(dynamic, 1) reduction(+:bad)
    FORSET( int dead = 0; ev(f, (int)(q % NB), q/NB, NULL, 1, &dead, 0, NULL, NULL); if (dead) { clrbit(BM, i); bad++; } )
    tot += bad; if (round <= 3 || round % 10 == 0 || !bad) { printf("  K round %d: %ld classes removed, %.0f s\n", round, bad, omp_get_wtime() - T0); fflush(stdout); }
    if (!bad) break; }
  return tot; }
/* the classes reached from the start classes (frontier state 0): mode 2 = any choice inside the set, mode 3 = the rule of V within EPS */
static void wrf(const char *pre, const char *ext, const void *p, size_t sz, size_t n);
static void *rdf(const char *pre, const char *ext, size_t sz, long ncl, long *n);
static const char *RCK = NULL;   /* with a name: the two bitmaps of the search are saved about every ten minutes and read at the start */
static void save_reach(const u64 *MK, const u64 *DN){ char a[600], b[600];
  /* first the classes that are done, then the marks: so the saved marks hold every class that a saved done class leads to */
  wrf(RCK, "rdn.tmp", DN, sizeof(u64), NW); wrf(RCK, "rmk.tmp", MK, sizeof(u64), NW); sync();
  snprintf(a, sizeof a, "%s.rmk.tmp", RCK); snprintf(b, sizeof b, "%s.rmk", RCK); rename(a, b);
  snprintf(a, sizeof a, "%s.rdn.tmp", RCK); snprintf(b, sizeof b, "%s.rdn", RCK); rename(a, b); sync(); }
static u64 *reach(const float *V, int mode){ u64 *MK = calloc(NW, sizeof(u64)), *DN = calloc(NW, sizeof(u64)); long miss = 0;
  for (long i = L0.OFF[0]; i < L0.OFF[1]; i++) { if (VC == 2 || inset(i)) setbit(MK, i); else miss++; }
  if (miss) { printf("(S) fails: %ld start classes are not in the set\n", miss); exit(2); }
  long tot = 0, shown = 0; double lastsave = omp_get_wtime();
  if (RCK) { char a[600], b[600]; snprintf(a, sizeof a, "%s.rmk", RCK); snprintf(b, sizeof b, "%s.rdn", RCK);
    if (!access(a, R_OK) && !access(b, R_OK)) { long n1, n2; u64 *M2 = rdf(RCK, "rmk", sizeof(u64), NCL, &n1), *D2 = rdf(RCK, "rdn", sizeof(u64), NCL, &n2);
      if (n1 != NW || n2 != NW) { printf("bad saved bitmaps\n"); exit(1); } long nd = 0;
      for (long k = 0; k < NW; k++) { MK[k] |= M2[k]; DN[k] = D2[k] & M2[k]; nd += __builtin_popcountll(DN[k]); } free(M2); free(D2);
      printf("  search of the set: goes on from saved bitmaps, %ld classes done\n", nd); fflush(stdout); } }
  for (int pass = 1; ; pass++) { long nw = 0;
    #pragma omp parallel for schedule(dynamic, 1) reduction(+:nw)
    for (long c0 = 0; c0 < NCL; c0 += CHK) { long c1 = c0 + CHK < NCL ? c0 + CHK : NCL; int f = fof(&L0, c0); long nloc = 0;
      for (long i = c0; i < c1; i++) { if (!(i & 63) && MK[i >> 6] == DN[i >> 6]) { i += 63; continue; } if (!getbit(MK, i) || getbit(DN, i)) continue;
        while (i >= L0.OFF[f + 1]) f++; long q = i - L0.OFF[f]; int dead = 0; ev(f, (int)(q % NB), q/NB, V, mode, &dead, 0, NULL, MK); setbit(DN, i); nw++; nloc++; }
      if (nloc) { long t = __atomic_add_fetch(&tot, nloc, __ATOMIC_RELAXED);
        if (t - shown >= 50000000) {
          #pragma omp critical
          { if (t - shown >= 50000000) { shown = t; printf("  reach: %ld classes followed, at class %ld of %ld, %.0f s\n", t, c0, NCL, omp_get_wtime() - T0); fflush(stdout); } } }
        if (RCK && omp_get_wtime() - lastsave > RSAVE) {
          #pragma omp critical
          { if (omp_get_wtime() - lastsave > RSAVE) { save_reach(MK, DN); lastsave = omp_get_wtime(); printf("  search of the set: bitmaps saved, %.0f s\n", lastsave - T0); fflush(stdout); } } } } }
    if (!nw) break; if (pass <= 3 || pass % 10 == 0) { printf("  reach pass %d: %ld classes followed, %.0f s\n", pass, nw, omp_get_wtime() - T0); fflush(stdout); } }
  free(DN); return MK; }
static long popc(const u64 *M){ long n = 0;
  #pragma omp parallel for schedule(static) reduction(+:n)
  for (long k = 0; k < NW; k++) n += __builtin_popcountll(M[k]);
  return n; }
static void wrf(const char *pre, const char *ext, const void *p, size_t sz, size_t n){ char fn[512]; snprintf(fn, sizeof fn, "%s.%s", pre, ext); FILE *fp = fopen(fn, "wb"); if (!fp) { printf("cannot write %s\n", fn); exit(1); }
  long hd[4] = { 0x53503031, w, NCL, (long)n }; fwrite(hd, sizeof(long), 4, fp); const char *c = p; size_t tot = sz*n, done = 0; while (done < tot) { size_t k = tot - done < ((size_t)1 << 28) ? tot - done : ((size_t)1 << 28); if (fwrite(c + done, 1, k, fp) != k) { printf("write error %s\n", fn); exit(1); } done += k; } fclose(fp); }
static void *rdf(const char *pre, const char *ext, size_t sz, long ncl, long *n){ char fn[512]; snprintf(fn, sizeof fn, "%s.%s", pre, ext); FILE *fp = fopen(fn, "rb"); long hd[4];
  if (!fp || fread(hd, sizeof(long), 4, fp) != 4 || hd[0] != 0x53503031 || hd[1] != w || hd[2] != ncl) { printf("bad file %s\n", fn); exit(1); } *n = hd[3];
  char *p = malloc(sz*(size_t)hd[3] + 64); size_t tot = sz*(size_t)hd[3], done = 0; while (done < tot) { size_t k = tot - done < ((size_t)1 << 28) ? tot - done : ((size_t)1 << 28); if (fread(p + done, 1, k, fp) != k) { printf("short file %s\n", fn); exit(1); } done += k; } fclose(fp); return p; }
static int parse_list(char *s, int *v, int n){ int k = 1; for (; k <= n; k++) { v[k] = (int)strtol(s, &s, 10); if (*s == ',') s++; else break; } for (int q = k + 1; q <= n; q++) v[q] = v[k < n ? k : n]; return 1; }
int main(int argc, char **argv){
  if (argc < 3) { printf("usage: sp w h2 ny=.. nyl=.. ng=.. ngl=.. [key=value ...] (see the head of sp.c)\n"); return 1; }
  w = atoi(argv[1]); h2 = atof(argv[2]); hh = sqrt(h2); if (w < 3 || w > MW - 1) { printf("bad window\n"); return 1; }
  double tol = 2e-6, reps = -1, share = 0.12, eps0 = 0.02, stopat = 0; int maxsw = 300, psw = 40, two = 1, every = 5, lift = 1, rounds = 1; long maxcl = 0; double rtol = 2e-5, maxshare = 0.3; int rd0 = 1; char *prev = NULL; char *nys = NULL, *ngs = NULL, *cnys = NULL, *cngs = NULL, *out = NULL, *outw = NULL, *from = NULL, *ckpt = NULL, *resume = NULL; NYL = NGL = 0;
  for (int i = 3; i < argc; i++) { char *p = argv[i];
    if (!strncmp(p, "ny=", 3)) nys = p + 3; else if (!strncmp(p, "ng=", 3)) ngs = p + 3; else if (!strncmp(p, "nyl=", 4)) NYL = atoi(p + 4); else if (!strncmp(p, "ngl=", 4)) NGL = atoi(p + 4);
    else if (!strncmp(p, "bit=", 4)) BIT = atoi(p + 4); else if (!strncmp(p, "tol=", 4)) tol = atof(p + 4); else if (!strncmp(p, "maxsw=", 6)) maxsw = atoi(p + 6);
    else if (!strncmp(p, "mstep=", 6)) MSTEP = atoi(p + 6); else if (!strncmp(p, "msub=", 5)) MSUB = atoi(p + 5);
    else if (!strncmp(p, "spur=", 5)) SPUR = atoi(p + 5); else if (!strncmp(p, "ke=", 3)) KE = atoi(p + 3); else if (!strncmp(p, "c0=", 3)) C0 = atof(p + 3); else if (!strncmp(p, "step=", 5)) STEP = atof(p + 5); else if (!strncmp(p, "K=", 2)) NTH = atoi(p + 2);
    else if (!strncmp(p, "reach=", 6)) reps = atof(p + 6); else if (!strncmp(p, "psweeps=", 8)) psw = atoi(p + 8); else if (!strncmp(p, "out=", 4)) out = p + 4; else if (!strncmp(p, "outw=", 5)) outw = p + 5;
    else if (!strncmp(p, "from=", 5)) from = p + 5; else if (!strncmp(p, "cny=", 4)) cnys = p + 4; else if (!strncmp(p, "cng=", 4)) cngs = p + 4; else if (!strncmp(p, "share=", 6)) share = atof(p + 6);
    else if (!strncmp(p, "two=", 4)) two = atoi(p + 4); else if (!strncmp(p, "ckpt=", 5)) ckpt = p + 5; else if (!strncmp(p, "every=", 6)) every = atoi(p + 6); else if (!strncmp(p, "resume=", 7)) resume = p + 7; else if (!strncmp(p, "lift=", 5)) lift = atoi(p + 5); else if (!strncmp(p, "eps=", 4)) eps0 = atof(p + 4); else if (!strncmp(p, "stopat=", 7)) stopat = atof(p + 7); else if (!strncmp(p, "maxcl=", 6)) maxcl = atol(p + 6); else if (!strncmp(p, "rounds=", 7)) rounds = atoi(p + 7); else if (!strncmp(p, "imode=", 6)) IMODE = atoi(p + 6); else if (!strncmp(p, "prev=", 5)) prev = p + 5; else if (!strncmp(p, "rtol=", 5)) rtol = atof(p + 5); else if (!strncmp(p, "maxshare=", 9)) maxshare = atof(p + 9); else if (!strncmp(p, "rsave=", 6)) RSAVE = atof(p + 6);
    else { printf("unknown key %s\n", p); return 1; } }
  if (!nys || !ngs) { printf("ny= and ng= are needed\n"); return 1; }
  parse_list(nys, NY, w); parse_list(ngs, NG, w - 1);
  if (!NYL) NYL = NY[w]; if (!NGL) NGL = NG[w - 1]; NB = BIT ? 2 : 1;
  for (int k = 1; k < w; k++) if (NY[k] < 1 || NY[k + 1] % NY[k]) { printf("ny: each must divide the next\n"); return 1; }
  for (int k = 1; k < w - 1; k++) if (NG[k] < 1 || NG[k + 1] % NG[k]) { printf("ng: each must divide the next\n"); return 1; }
  if (NYL % NY[w] || NGL % NG[w - 1] || (NY[1] & 1) || NYL > 64 || NGL > 64) { printf("bad schedule (ny of position 1 must be even, nyl a multiple of the last ny, at most 64)\n"); return 1; }
  HD[0] = NY[1]; for (int k = 1; k <= w - 1; k++) { HD[k] = NY[k + 1]; RY[k] = NY[k + 1]/NY[k]; } HD[w] = NYL; LY = NYL/NY[w];
  GD[0] = NG[1]; for (int k = 1; k <= w - 2; k++) { GD[k] = NG[k + 1]; RG[k] = NG[k + 1]/NG[k]; } GD[w - 1] = NGL; LG = NGL/NG[w - 1];
  T0 = omp_get_wtime(); automaton(); layout(&L0, NY, NG); NCL = L0.N; if (maxcl > 0 && NCL > maxcl) { printf("SKIPPED: %ld stored classes, more than maxcl\n", NCL); return 0; } for (int f = 0; f < NF; f++) { CMY[f] = 0; for (int k = 2; k <= w; k++) CMY[f] += (NY[k] - 1)*L0.MY[f][k]; }
  if (LY*LG > 64) { printf("at most 64 cells of the leaving point and spacing together per stored cell\n"); return 1; } NW = ((NCL + 511)/512)*8; build_cost();
  if (SPUR) { if (2*KE > HD[2]) { printf("bad spur parameters\n"); return 1; } build_spur(); }
  printf("w %d h2 %g heights", w, h2); for (int k = 1; k <= w; k++) printf(" %d", NY[k]); printf(" | %d  spacings", NYL); for (int k = 1; k < w; k++) printf(" %d", NG[k]);
  printf(" | %d  bit %d spur %d (ke %d, %g + %g j, j <= %d): stored classes %ld, tables %.1f s\n", NGL, BIT, SPUR, KE, C0, STEP, NTH, NCL, omp_get_wtime() - T0); fflush(stdout);
  float *V = NULL; int sw0 = 0; double cg = 0; int fd = -1, cur = 0; char ckn[2][512] = { "", "" };
  if (ckpt || resume) { snprintf(ckn[0], sizeof ckn[0], "%s.ck", ckpt ? ckpt : resume); snprintf(ckn[1], sizeof ckn[1], "%s.ck2", ckpt ? ckpt : resume); }
  if (resume) { long n; BM = rdf(resume, "set", sizeof(u64), NCL, &n); if (n != NW) { printf("bad set file\n"); return 1; } build_rank();
    /* the newer of the two table files whose last sweep was written to the end */
    float best = -1; for (int t = 0; t < 2; t++) { int d = open(ckn[t], O_RDONLY); long hd[4]; float tr[2];
      if (d >= 0 && pread(d, hd, sizeof hd, 0) == (ssize_t)sizeof hd && hd[0] == 0x53503031 && hd[1] == w && hd[2] == NCL && hd[3] == NA + 2 && pread(d, tr, sizeof tr, (off_t)(sizeof hd + sizeof(float)*(size_t)NA)) == (ssize_t)sizeof tr && tr[0] >= 0 && tr[0] > best) { best = tr[0]; cur = t; }
      if (d >= 0) close(d); }
    if (best < 0) { printf("bad checkpoint\n"); return 1; }
    float *ck = rdf(resume, cur ? "ck2" : "ck", sizeof(float), NCL, &n); if (n != NA + 2) { printf("bad checkpoint\n"); return 1; }
    V = ck; sw0 = (int)ck[NA]; cg = ck[NA + 1]; if (!ckpt) ckpt = resume; printf("resumed: %ld classes, %d sweeps done, g about %.7f\n", NA, sw0, cg); fflush(stdout); }
  else if (from) { /* the restricted set from a coarser run */
    if (!cnys || !cngs) { printf("cny= and cng= are needed with from=\n"); return 1; } int cny[MW + 2], cng[MW + 2]; parse_list(cnys, cny, w); parse_list(cngs, cng, w - 1); layout(&LC, cny, cng); layout(&L0, NY, NG);
    long n, cnw = ((LC.N + 511)/512)*8; CBM = rdf(from, "set", sizeof(u64), LC.N, &n); if (n != cnw) { printf("bad set file\n"); return 1; } CRK = mkrank(CBM, cnw, &CNA);
    CT = rdf(from, "tab", sizeof(float), LC.N, &n); if (n != CNA) { printf("bad table file\n"); return 1; }
    /* maps of the cells (midpoint of the fine cell, ties away from the middle) and the number of fine cells per coarse cell */
    for (int k = 1; k <= w; k++) { for (int c = 0; c < 65; c++) cY[k][c] = 0; for (int y = 0; y < NY[k]; y++) { double x = (y + 0.5)*cny[k]/NY[k]; int c = (int)floor(2*y + 1 < NY[k] ? x - 1e-9 : x + 1e-9); if (c < 0) c = 0; if (c > cny[k] - 1) c = cny[k] - 1; mY[k][y] = c; cY[k][c] += 1; } }
    for (int k = 1; k < w; k++) { for (int c = 0; c < 65; c++) cG[k][c] = 0; for (int y = 0; y < NG[k]; y++) { double x = (y + 0.5)*cng[k]/NG[k]; int c = (int)floor(x - 1e-9); if (c < 0) c = 0; if (c > cng[k] - 1) c = cng[k] - 1; mG[k][y] = c; cG[k][c] += 1; } }
    for (int k = 1; k <= w; k++) for (int y = 0; y < NY[k]; y++) { double x = (y + 0.5)*cny[k]/NY[k] - 0.5; int lim = (k == 1 ? cny[1]/2 : cny[k]) - 1, i0 = (int)floor(x); if (i0 > lim - 1) i0 = lim - 1; if (i0 < 0) i0 = 0;
      double fq = x - i0; if (fabs(fq) < 1e-9) fq = 0; if (fq < -0.5) fq = -0.5; if (fq > (k == 1 ? 1.0 : 1.5)) fq = k == 1 ? 1.0 : 1.5; if (lim < 1) fq = 0; if (k == 1 && y >= NY[1]/2) { i0 = 0; fq = 0; } IY0[k][y] = i0; FY[k][y] = fq; }
    /* spacings: by the mean of the cell (the table is close to linear in a long spacing), with extrapolation at both ends */
    #define CMEAN(r, n) ((r) == (n) - 1 ? -log(1 - (double)(r)/(n)) + 1 : (((-log(1 - (double)(r)/(n))) + 1)*(1 - (double)(r)/(n)) - ((-log(1 - (double)((r) + 1)/(n))) + 1)*(1 - (double)((r) + 1)/(n)))*(n))
    for (int k = 1; k < w; k++) for (int y = 0; y < NG[k]; y++) { double m = CMEAN(y, NG[k]); int lim = cng[k] - 1, i0 = 0; double fq = 0;
      if (lim >= 1) { while (i0 < lim - 1 && CMEAN(i0 + 1, cng[k]) <= m) i0++; double m0 = CMEAN(i0, cng[k]), m1 = CMEAN(i0 + 1, cng[k]); fq = (m - m0)/(m1 - m0); if (fabs(fq) < 1e-9) fq = 0; if (fq < -1) fq = -1; if (fq > 4) fq = 4; }
      IG0[k][y] = i0; FG[k][y] = fq; }
    #define CVAL(i, f, q, cv, ok) { int y_[MW + 1], g_[MW + 1]; decode(&L0, f, (q)/NB, y_, g_); cv = cval(f, (int)((q) % NB), y_, g_, &ok); }
    #define IMAGE(i, f, q, ic, mult) { int y_[MW + 1], g_[MW + 1]; int be_ = (int)((q) % NB); decode(&L0, f, (q)/NB, y_, g_); ic = LC.OFF[f] + be_; mult = 1; \
      for (int k = 1; k <= w; k++) if (k == 1 || FL[f][k] != CL) { int c = mY[k][y_[k]]; ic += c*LC.MY[f][k]; mult *= cY[k][c]; } for (int k = 1; k < JS[f]; k++) { int c = mG[k][g_[k]]; ic += c*LC.MG[f][k]; mult *= cG[k][c]; } }
    if (prev) { /* the set and table of an earlier run on this schedule: go on with the next round */
      BM = rdf(prev, "set", sizeof(u64), NCL, &n); if (n != NW) { printf("bad set file\n"); return 1; } build_rank(); V = rdf(prev, "tab", sizeof(float), NCL, &n); if (n != NA) { printf("bad table file\n"); return 1; }
      rd0 = 2; if (rounds < 2) rounds = 2; printf("earlier run: %ld classes (%.4f)\n", NA, (double)NA/NCL); fflush(stdout); goto solve; }
    if (lift == 2) { /* all classes; the coarser table is only the start */
      NA = NCL; V = malloc(sizeof(float)*(size_t)(NCL + 2)); if (!V) { printf("no memory\n"); return 1; }
      #pragma omp parallel for schedule(dynamic, 1)
      FORSET( int ok; double cv; CVAL(i, f, q, cv, ok) V[rr] = ok ? (float)cv : 0; )
      free(CT); free(CBM); free(CRK); CT = NULL; rounds = 1; printf("all classes, start from the coarser table, %.0f s\n", omp_get_wtime() - T0); fflush(stdout); goto solve; }
    if (lift) { /* A0 = the classes whose image lies in the coarser set, cut by the weight of the image */
      CP = rdf(from, "pi", sizeof(float), LC.N, &n); if (n != CNA) { printf("bad weight file\n"); return 1; }
      long hist[4096]; memset(hist, 0, sizeof hist); long nl = 0;
      #pragma omp parallel
      { long hl[4096]; memset(hl, 0, sizeof hl); long nll = 0;
        #pragma omp for schedule(dynamic, 1)
        for (long c0 = 0; c0 < NCL; c0 += CHK) { long c1 = c0 + CHK < NCL ? c0 + CHK : NCL; int f = fof(&L0, c0);
          for (long i = c0; i < c1; i++) { while (i >= L0.OFF[f + 1]) f++; long q = i - L0.OFF[f], ic; double mult; IMAGE(i, f, q, ic, mult) long rc = clook(ic); if (rc < 0) continue; nll++;
            double wt = CP[rc]/mult; int bin = wt > 0 ? (int)((log2(wt) + 100)*32) : 0; if (bin < 0) bin = 0; if (bin > 4095) bin = 4095; hl[bin]++; } }
        #pragma omp critical
        { for (int k = 0; k < 4096; k++) hist[k] += hl[k]; nl += nll; } }
      long target = (long)(share*NCL), acc = 0; int tb = 4095; while (tb > 0 && acc + hist[tb] <= target) { acc += hist[tb]; tb--; } if (acc + hist[tb] <= target) tb = -1;
      printf("SET: image in the coarser set %ld classes (%.4f); kept by weight %ld\n", nl, (double)nl/NCL, acc); fflush(stdout);
      BM = calloc(NW, sizeof(u64));
      #pragma omp parallel for schedule(dynamic, 1)
      for (long c0 = 0; c0 < NCL; c0 += CHK) { long c1 = c0 + CHK < NCL ? c0 + CHK : NCL; int f = fof(&L0, c0);
        for (long i = c0; i < c1; i++) { while (i >= L0.OFF[f + 1]) f++; if (f == 0) { setbit(BM, i); continue; } long q = i - L0.OFF[f], ic; double mult; IMAGE(i, f, q, ic, mult) long rc = clook(ic); if (rc < 0) continue;
          double wt = CP[rc]/mult; int bin = wt > 0 ? (int)((log2(wt) + 100)*32) : 0; if (bin < 0) bin = 0; if (bin > 4095) bin = 4095; if (bin > tb) setbit(BM, i); } }
      free(CP); }
    else { /* A0 = the classes that the rule of the coarser table reaches on this schedule, with every choice within eps */
      EPS = eps0; VC = 1; RCK = ckpt; BM = reach(CT, 3); VC = 0; if (RCK) save_reach(BM, BM); RCK = NULL; }
    long n0 = popc(BM); close_K(); long nk = popc(BM); u64 *A = reach(NULL, 2); free(BM); BM = A; build_rank();
    printf("SET: A0 %ld (%.4f), K %ld, A %ld classes = %.4f of %ld, %.0f s\n", n0, (double)n0/NCL, nk, NA, (double)NA/NCL, NCL, omp_get_wtime() - T0); fflush(stdout);
    V = malloc(sizeof(float)*(size_t)(NA + 2));
    #pragma omp parallel for schedule(dynamic, 1)
    FORSET( int ok; double cv; CVAL(i, f, q, cv, ok) V[rr] = ok ? (float)cv : 0; )
    if (rounds <= 1 && !outw) { free(CT); free(CBM); free(CRK); CT = NULL; }
    if (ckpt) { char a[600]; wrf(ckpt, "set", BM, sizeof(u64), NW); snprintf(a, sizeof a, "%s.rmk", ckpt); unlink(a); snprintf(a, sizeof a, "%s.rdn", ckpt); unlink(a); } }
  else { NA = NCL; V = calloc(NCL + 2, sizeof(float)); }
  solve:;
  double lo = 0, hi = 0, mn = 0; int sw = 0, nt = omp_get_max_threads(); float **TB = malloc(sizeof(float *)*nt), *V2 = NULL; for (int t = 0; t < nt; t++) TB[t] = malloc(sizeof(float)*CHK);
  if (!from || resume) { rounds = 1; rd0 = 1; }
  for (int rd = rd0; rd <= rounds; rd++) {
  if (rd > 1) { /* a new set: the classes that the rule of the present table, continued outside its set by the coarser table, reaches with every choice within eps */
    double ds = 0; long dn = 0;
    #pragma omp parallel for schedule(dynamic, 1) reduction(+:ds) reduction(+:dn)
    FORSET( int ok; double cv; CVAL(i, f, q, cv, ok) if (ok) { ds += V[rr] - cv; dn++; } )
    DELTA = dn ? ds/dn : 0; EPS = eps0; VC = 2; u64 *MK = reach(V, 3); VC = 0; long nm = popc(MK);
    printf("ROUND %d: shift %.6f; reached %ld classes (%.4f)\n", rd, DELTA, nm, (double)nm/NCL); fflush(stdout);
    if (nm > maxshare*NCL) { printf("STOPPED: more than maxshare\n"); return 3; }
    u64 *OB = BM, *OR = RK; long ONA = NA; float *OV = V; BM = MK; RK = NULL; close_K(); long nk = popc(BM); u64 *A = reach(NULL, 2); free(BM); BM = A; build_rank();
    printf("SET: A0 %ld (%.4f), K %ld, A %ld classes = %.4f of %ld, %.0f s\n", nm, (double)nm/NCL, nk, NA, (double)NA/NCL, NCL, omp_get_wtime() - T0); fflush(stdout);
    V = malloc(sizeof(float)*(size_t)(NA + 2)); if (!V) { printf("no memory\n"); return 1; }
    #pragma omp parallel for schedule(dynamic, 1)
    FORSET( u64 wd = OB[i >> 6]; if ((wd >> (i & 63)) & 1) { long b = i >> 9; const u64 *p = OB + (b << 3); long r = OR[b]; int k = (i >> 6) & 7; for (int j = 0; j < k; j++) r += __builtin_popcountll(p[j]); V[rr] = OV[r + __builtin_popcountll(wd & ((1ULL << (i & 63)) - 1))]; }
      else { int ok; double cv; CVAL(i, f, q, cv, ok) V[rr] = ok ? (float)(cv + DELTA) : 0; } )
    free(OB); free(OR); free(OV); (void)ONA; sw0 = 0; if (ckpt) wrf(ckpt, "set", BM, sizeof(u64), NW);
    if (rd == rounds && !outw) { free(CT); free(CBM); free(CRK); CT = NULL; } }
  V2 = two == 1 ? malloc(sizeof(float)*(size_t)(NA + 2)) : NULL; if (!V || (two == 1 && !V2)) { printf("no memory\n"); return 1; }
  if (two == 2) { /* the second table is the checkpoint file */
    if (!ckpt) { printf("two=2 needs ckpt=\n"); return 1; } if (!resume) { V[NA] = 0; V[NA + 1] = 0; wrf(ckpt, "ck", V, sizeof(float), (size_t)(NA + 2)); unlink(ckn[1]); cur = 0; } }
  double tolr = rd < rounds ? rtol : tol;
  for (sw = sw0 + 1; sw <= maxsw; sw++) {
    if (two == 2) { lo = 1e30; hi = -1e30; mn = 1e30; int err = 0;
      /* the new table goes to the other of the two files; its end mark is set only when all of it is written */
      { long hd[4] = { 0x53503031, w, NCL, NA + 2 }; float inv[2] = { -1, 0 }; fd = open(ckn[1 - cur], O_RDWR | O_CREAT, 0644);
        if (fd < 0 || pwrite(fd, hd, sizeof hd, 0) != (ssize_t)sizeof hd || pwrite(fd, inv, sizeof inv, (off_t)(sizeof hd + sizeof(float)*(size_t)NA)) != (ssize_t)sizeof inv || fsync(fd)) { printf("cannot write %s\n", ckn[1 - cur]); return 2; } }
      #pragma omp parallel for schedule(dynamic, 1) reduction(min:lo) reduction(max:hi) reduction(min:mn) reduction(+:err)
      for (long c0 = 0; c0 < NCL; c0 += CHK) { long c1 = c0 + CHK < NCL ? c0 + CHK : NCL; int f = fof(&L0, c0); long rr = BM ? -1 : c0, r0 = -1; float *buf = TB[omp_get_thread_num()]; int nb = 0;
        for (long i = c0; i < c1; i++) { if (BM) { if (!(i & 63) && !BM[i >> 6]) { i += 63; continue; } if (!getbit(BM, i)) continue; if (rr < 0) rr = look(i); }
          if (r0 < 0) r0 = rr; while (i >= L0.OFF[f + 1]) f++; long q = i - L0.OFF[f]; int dead = 0; double t = ev(f, (int)(q % NB), q/NB, V, 0, &dead, 0, NULL, NULL); if (dead) { err++; break; }
          double d = t - V[rr]; if (d < lo) lo = d; if (d > hi) hi = d; if (t < mn) mn = t; buf[nb++] = (float)t; rr++; }
        if (nb && pwrite(fd, buf, sizeof(float)*nb, (off_t)(4*sizeof(long) + sizeof(float)*(size_t)r0)) != (ssize_t)(sizeof(float)*nb)) err++; }
      if (err || fsync(fd)) { printf("error in the sweep (a class without a choice inside the set, or a write error)\n"); return 2; }
      /* read the new table back, shifted */
      for (long p = 0; p < NA; p += (1L << 24)) { long k = NA - p < (1L << 24) ? NA - p : (1L << 24); if (pread(fd, V + p, sizeof(float)*k, (off_t)(4*sizeof(long) + sizeof(float)*(size_t)p)) != (ssize_t)(sizeof(float)*k)) { printf("read error\n"); return 2; } }
      #pragma omp parallel for schedule(static)
      for (long i = 0; i < NA; i++) V[i] -= (float)mn;
      cg = (lo + hi)/2; float tr[2] = { (float)sw, (float)cg }; if (pwrite(fd, tr, sizeof tr, (off_t)(4*sizeof(long) + sizeof(float)*(size_t)NA)) != sizeof tr || fsync(fd)) { printf("write error\n"); return 2; } close(fd); fd = -1; cur = 1 - cur; }
    else { sweep(V, V2, cg, &lo, &hi, &mn);
      if (V2) {
        #pragma omp parallel for schedule(static)
        for (long i = 0; i < NA; i++) V[i] = V2[i] - (float)mn;
      } cg = (lo + hi)/2;
      if (ckpt && sw % every == 0) { V[NA] = (float)sw; V[NA + 1] = (float)cg; wrf(ckpt, "ck", V, sizeof(float), (size_t)(NA + 2)); } }
    if (sw % 5 == 0 || sw == sw0 + 1) { printf("  sweep %3d  T V - V in [%.9f, %.9f]  %.0f s\n", sw, lo, hi, omp_get_wtime() - T0); fflush(stdout); }
    if (hi - lo < tolr) break; if (stopat > 0 && omp_get_wtime() - T0 > stopat) { printf("STOPPED after sweep %d by stopat (resume with resume=)\n", sw); break; } }
  if (two == 0) { /* updates in place: one more pass that reads only gives the bounds */
    double l2 = 1e30, h2_ = -1e30;
    #pragma omp parallel for schedule(dynamic, 1) reduction(min:l2) reduction(max:h2_)
    FORSET( int dead = 0; double t = ev(f, (int)(q % NB), q/NB, V, 0, &dead, 0, NULL, NULL); double d = t - V[rr]; if (d < l2) l2 = d; if (d > h2_) h2_ = d; )
    lo = l2; hi = h2_; }
  printf("RESULT%s g in [%.10f, %.10f], %d sweeps, classes %ld of %ld (%.4f), %.0f s\n", rd < rounds ? " (round)" : "", lo, hi, sw > maxsw ? maxsw : sw, NA, NCL, (double)NA/NCL, omp_get_wtime() - T0); fflush(stdout);
  if (rd < rounds) { free(V2); V2 = NULL; } }
  if (outw && BM && CT) { /* the mixed table on all classes: the table on the set, the coarser table plus the mean difference elsewhere */
    double ds = 0; long dn = 0;
    #pragma omp parallel for schedule(dynamic, 1) reduction(+:ds) reduction(+:dn)
    FORSET( int ok; double cv; CVAL(i, f, q, cv, ok) if (ok) { ds += V[rr] - cv; dn++; } )
    DELTA = dn ? ds/dn : 0; float *W = malloc(sizeof(float)*(size_t)NCL); u64 *ALL = malloc(sizeof(u64)*NW); if (!W || !ALL) { printf("no memory\n"); return 1; }
    memset(ALL, 0, sizeof(u64)*NW); for (long i = 0; i < NCL; i++) ALL[i >> 6] |= 1ULL << (i & 63);
    #pragma omp parallel for schedule(dynamic, 1)
    for (long c0 = 0; c0 < NCL; c0 += CHK) { long c1 = c0 + CHK < NCL ? c0 + CHK : NCL; int f = fof(&L0, c0);
      for (long i = c0; i < c1; i++) { while (i >= L0.OFF[f + 1]) f++; long q = i - L0.OFF[f], rk = look(i); if (rk >= 0) W[i] = V[rk]; else { int ok; double cv; CVAL(i, f, q, cv, ok) W[i] = (float)(cv + DELTA); (void)ok; } } }
    wrf(outw, "set", ALL, sizeof(u64), NW); wrf(outw, "tab", W, sizeof(float), (size_t)NCL); free(W); free(ALL); printf("mixed table written, shift %.6f\n", DELTA); fflush(stdout); }
  if (reps < 0) { if (out) { if (!BM) { BM = malloc(sizeof(u64)*NW); memset(BM, 0, sizeof(u64)*NW); for (long i = 0; i < NCL; i++) BM[i >> 6] |= 1ULL << (i & 63); } wrf(out, "set", BM, sizeof(u64), NW); wrf(out, "tab", V, sizeof(float), (size_t)NA); } return 0; }
  /* the classes that the rule of the table reaches with every choice within EPS, and the stationary law of the
     rule that takes one of these choices at random: mean of the last half of psw forward sweeps from the start classes */
  EPS = reps; u64 *MK = reach(V, 3); long nr = popc(MK); printf("REACH eps %g: %ld classes of %ld (%.4f), %.0f s\n", EPS, nr, NCL, (double)nr/NCL, omp_get_wtime() - T0); fflush(stdout);
  float *P = V2 ? V2 : malloc(sizeof(float)*(size_t)NA), *P2 = calloc(NA, sizeof(float)), *PA = calloc(NA, sizeof(float)); if (!P || !P2 || !PA) { printf("no memory\n"); return 1; }
  memset(P, 0, sizeof(float)*(size_t)NA); long ns = L0.OFF[1] - L0.OFF[0]; for (long i = L0.OFF[0]; i < L0.OFF[1]; i++) P[look(i)] = 1.0f/ns;
  for (int s = 1; s <= psw; s++) { memset(P2, 0, sizeof(float)*(size_t)NA);
    #pragma omp parallel for schedule(dynamic, 1)
    FORSET( if (P[rr] > 0) { int dead = 0; ev(f, (int)(q % NB), q/NB, V, 3, &dead, P[rr], P2, NULL); } )
    float *t = P; P = P2; P2 = t;
    if (s > psw/2) {
      #pragma omp parallel for schedule(static)
      for (long i = 0; i < NA; i++) PA[i] += P[i]/(psw - psw/2);
    } }
  double tot = 0, f0 = 0; long np = 0, k = 0; for (long i = 0; i < NA; i++) { tot += PA[i]; if (PA[i] > 0) np++; } for (long i = L0.OFF[0]; i < L0.OFF[1]; i++) f0 += PA[look(i)];
  printf("stationary law: total %.6f, classes with weight %ld, weight of the start frontier state %.4f, %.0f s\n", tot, np, f0, omp_get_wtime() - T0); fflush(stdout);
  if (out) { /* the files of the reached set: bitmap, and table and weights by rank in it */
    for (long i = 0; i < NCL; i++) if (getbit(MK, i)) { long r = look(i); P2[k] = PA[r]; P[k] = V[r]; k++; }
    wrf(out, "set", MK, sizeof(u64), NW); wrf(out, "pi", P2, sizeof(float), (size_t)nr); wrf(out, "tab", P, sizeof(float), (size_t)nr); }
  return 0; }
