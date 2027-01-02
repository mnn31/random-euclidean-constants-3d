/* space1.c : PROGRAM 1 for SPEC.md (columns that share boxes in two directions). Integers only in everything
   that enters the bound; every number is rounded up.

   The rule inside a column, the prices that cancel, the one-layer map and the integer potential in units of 2^-24 are
   those of the proof note of Yi Yuan Yang (github.com/Paul4912/space-matching-bound, PROOF.md at f30ca758). This
   program was written from SPEC.md and PROOF.md; no code was taken from their repository.

   geometry file:  NB dz unit A            (all integers)
                   NB lines  x0 y0 z0 wx wy kind group     (kind 0 own, 1 in-y, 2 out-y, 3 in-x, 4 out-x; group 1,2,..)
   usage: space1 geometry W sweeps_with_look_only sweeps_with_all_moves
   compile: gcc -O3 -march=native -fopenmp -std=gnu11 [-DNPFIX=64] -o space1 space1.c -lm
   environment: MY, MX (prices, integers in units of 2^-24), LY, LX (bits looked ahead, default 3), NCH (cells an axis
                for the chord sums, default 40), PHIIN, WIN (weight limit of the table read, if smaller),
                PHIOUT (the table the last sweep started from: the bound printed belongs to it), PHINEXT (the table
                after the last sweep), CKPT (a checkpoint after every sweep; the one before is kept as CKPT.prev),
                SWEEP0 (number of sweeps done before, for the log), PROGRESS, NOPRUNE (no skipping; same numbers).

   What is rounded how:
   - lengths: exact integers in "fine units" (1/8 of a file unit), so that all corners of boxes and of parts are integers;
   - mean distances: the distance is convex in each coordinate difference, and the density of the difference of two
     uniform coordinates is linear between its corners. So the chord (the multilinear interpolation on a grid that
     contains the corners) lies above the distance, and its integral against the densities is a finite sum with exact
     integer weights. Square roots are rounded up by an exact integer test, every division is rounded up;
   - the chance x of an odd number of points in a box, and 1-x: long double plus a margin of 2^-29 (its error is
     below 2^-60); both are replaced by upper bounds, which is sound since all values are >= 0;
   - means over parts: sum, then division rounded up;
   - the potential: int32 in units of 2^-24.                                                                          */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <omp.h>

#define NBMAX 32
#define AMAX 8
#define MAXM 8
#define MAXO (1+(MAXM-2)*(MAXM-3)/2) /* options for one partner in the chain move */
#define NPMAX 64
#define PC3 8                       /* 2 x 2 x 2 parts for the moves with four points */
#define SX 4
#define SY 4
#define SZ 2
#define S3 (SX*SY*SZ)
#define FINE 8                      /* fine units in a file unit */
#define SQB 10                      /* square roots in units of 2^-SQB fine units */
#define UB 24                       /* potential in units of 2^-UB */
#define XB 30                       /* chances in units of 2^-XB */
typedef int32_t val;
typedef unsigned __int128 u128;
#define CAP 0x3fffffff
#define DIE(...) do { fprintf(stderr, __VA_ARGS__); fprintf(stderr, "\n"); exit(1); } while (0)

typedef struct { long x0, y0, z0, wx, wy; int kind, grp; } Rect;      /* file units */
static Rect RC[NBMAX];
static int NB, AA, D, W, FULLM = 0, NCH = 40;
#ifdef NPFIX
#define NP NPFIX                    /* number of patterns fixed when compiling (faster); checked against the geometry */
#else
static int NP = 1;
#endif
static long dzI, unitI, PXI, PYI;                                       /* file units */
static val dzU, cpair[NBMAX], PM[2][8]; static int64_t XU[NBMAX], YU[NBMAX], MTOT;
static int wts[AMAX] = {4,5,6,7,8,9,10,11};
static int BOXOF[NBMAX][NBMAX*AMAX+2], KC[NBMAX][NBMAX*AMAX+2], WT[NBMAX*AMAX+2];
static int firstof[NBMAX], lastof[NBMAX];
static int NGR[2], LQ[2] = {3,3}, QOFF[2];

/* ---------- tables of mean distances, rounded up ---------- */
static int NK;
static val *CS, *CB, *DT, *HS, *CMN, *CMX, *DTN, *DTX, *HSN, *HSX, *DSN, *DSX;   /* ..N, ..X: least and largest entry over the parts */
static int PRUNE = 1;
#define TIX(r1,r2,dk) ((((r1)*NB+(r2))*NK)+(dk)+AA)
#define NCMAX 160
typedef struct { int n; long u[NCMAX+8]; uint64_t N[NCMAX+8]; uint64_t Dn; } Nodes;

/* U = X1 - X2, X1 uniform on [a,a+la], X2 uniform on [b,b+lb] (integers, fine units). Nodes u[] (integers, they contain
   the corners of the density) and integer weights N[] with sum Dn = 6 la lb: N[i]/Dn is the integral of the density
   times the hat function of node i. */
static void chordnodes(long a, long la, long b, long lb, Nodes *T){
  long mn = la < lb ? la : lb, mx = la < lb ? lb : la;
  long k[5], k0 = a-b-lb, k1 = k0+mn, k2 = k0+mx, k3 = k0+la+lb; int nk = 4;
  k[0] = k0; k[1] = k1; k[2] = k2; k[3] = k3;
  if (k0 < 0 && k3 > 0) { k[nk++] = 0; for (int i = nk-1; i > 0 && k[i] < k[i-1]; i--) { long t = k[i]; k[i] = k[i-1]; k[i-1] = t; } }
  int n = 0; T->u[n++] = k0;
  for (int p = 0; p+1 < nk; p++) {
    long lo = k[p], len = k[p+1]-lo; if (len <= 0) continue;
    long m = (NCH*len+(k3-k0)/2)/(k3-k0); if (m < 1) m = 1; if (m > len) m = len;
    for (long t = 1; t <= m; t++) { if (n >= NCMAX+8) DIE("too many nodes"); T->u[n++] = lo+len*t/m; }
  }
  uint64_t sum = 0;
  for (int i = 0; i < n; i++) T->N[i] = 0;
  #define RHO(x) ((x) <= k1 ? (x)-k0 : (x) <= k2 ? mn : k3-(x))
  for (int i = 0; i+1 < n; i++) {
    long h = T->u[i+1]-T->u[i], ra = RHO(T->u[i]), rb = RHO(T->u[i+1]);
    if (h <= 0 || ra < 0 || rb < 0) DIE("grid");
    T->N[i] += (uint64_t)(h*(2*ra+rb)); T->N[i+1] += (uint64_t)(h*(ra+2*rb));
  }
  for (int i = 0; i < n; i++) sum += T->N[i];
  if (sum != (uint64_t)(6*la*lb)) DIE("weights do not add up");
  T->n = n; T->Dn = sum;
}
static inline uint64_t csqrt64(uint64_t s){               /* least r with r*r >= s */
  uint64_t r = (uint64_t)sqrt((double)s);
  while (r*r < s) r++;
  while (r > 0 && (r-1)*(r-1) >= s) r--;
  return r;
}
/* upper bound of the mean distance, in units of 2^-UB */
static val md3(const Nodes *X, const Nodes *Y, const Nodes *Z){
  uint64_t sx = 0;
  for (int i = 0; i < X->n; i++) { if (!X->N[i]) continue;
    uint64_t sy = 0, xx = (uint64_t)(X->u[i]*X->u[i]);
    for (int j = 0; j < Y->n; j++) { if (!Y->N[j]) continue;
      uint64_t sz = 0, xy = xx+(uint64_t)(Y->u[j]*Y->u[j]);
      for (int k = 0; k < Z->n; k++) sz += Z->N[k]*csqrt64((xy+(uint64_t)(Z->u[k]*Z->u[k])) << (2*SQB));
      sy += Y->N[j]*((sz+Z->Dn-1)/Z->Dn);
    }
    sx += X->N[i]*((sy+Y->Dn-1)/Y->Dn);
  }
  uint64_t ax = (sx+X->Dn-1)/X->Dn;                         /* units of 2^-SQB fine units */
  u128 num = (u128)ax << (UB-SQB), den = (u128)unitI*FINE;
  uint64_t r = (uint64_t)((num+den-1)/den);
  if (r >= CAP) DIE("distance too large");
  return (val)r;
}
static void tables(int withfour){
  NK = 2*AA+1;
  /* no overflow in md3: weights sum to 6 la lb, square roots are below 2^SQB * (largest distance in fine units) */
  { long ext = 0; for (int r = 0; r < NB; r++) { if (RC[r].x0+RC[r].wx > ext) ext = RC[r].x0+RC[r].wx; if (RC[r].y0+RC[r].wy > ext) ext = RC[r].y0+RC[r].wy; }
    long zext = 0; for (int r = 0; r < NB; r++) if (labs(RC[r].z0) > zext) zext = labs(RC[r].z0);
    double far = FINE*(2.0*ext+(AA+2.0)*dzI+2.0*zext), side = FINE*(double)(ext > dzI ? ext : dzI);
    if (3*far*far*(double)(1L << (2*SQB)) > 9e18 || 6*side*side*1.75*far*(double)(1L << SQB) > 1.8e19) DIE("numbers too large for the chord sums"); }
  CS = malloc(sizeof(val)*NB*NB*NK*S3); CB = malloc(sizeof(val)*NB*NB*NK); CMN = malloc(sizeof(val)*NB*NB*NK); CMX = malloc(sizeof(val)*NB*NB*NK);
  DT = malloc(sizeof(val)*NB*NB*NK*PC3*PC3); HS = malloc(sizeof(val)*NB*NB*NK*PC3);
  DSN = malloc(sizeof(val)*NB*NB*NK*PC3); DSX = malloc(sizeof(val)*NB*NB*NK*PC3);
  DTN = malloc(sizeof(val)*NB*NB*NK); DTX = malloc(sizeof(val)*NB*NB*NK); HSN = malloc(sizeof(val)*NB*NB*NK); HSX = malloc(sizeof(val)*NB*NB*NK);
  #pragma omp parallel for collapse(2) schedule(dynamic)
  for (int r1 = 0; r1 < NB; r1++) for (int r2 = 0; r2 < NB; r2++) {
    Nodes *X = malloc(sizeof(Nodes)*4), *Y = malloc(sizeof(Nodes)*4), *Z = malloc(sizeof(Nodes)*4);
    for (int dk = -AA; dk <= AA; dk++) {
      const Rect *P = RC+r1, *Q = RC+r2; long ix = TIX(r1,r2,dk);
      long px = FINE*P->x0, py = FINE*P->y0, pz = FINE*(P->z0+dk*dzI), pwx = FINE*P->wx, pwy = FINE*P->wy, wz = FINE*dzI;
      long qx = FINE*Q->x0, qy = FINE*Q->y0, qz = FINE*Q->z0, qwx = FINE*Q->wx, qwy = FINE*Q->wy;
      for (int a = 0; a < SX; a++) chordnodes(px+a*(pwx/SX), pwx/SX, qx, qwx, X+a);
      for (int a = 0; a < SY; a++) chordnodes(py+a*(pwy/SY), pwy/SY, qy, qwy, Y+a);
      for (int a = 0; a < SZ; a++) chordnodes(pz+a*(wz/SZ), wz/SZ, qz, wz, Z+a);
      int64_t m = 0; val lo = CAP, hi = 0;
      for (int a = 0; a < SX; a++) for (int b = 0; b < SY; b++) for (int c = 0; c < SZ; c++) {
        val v = md3(X+a, Y+b, Z+c); CS[ix*S3+(a*SY+b)*SZ+c] = v; m += v; if (v < lo) lo = v; if (v > hi) hi = v; }
      CB[ix] = (val)((m+S3-1)/S3); CMN[ix] = lo; CMX[ix] = hi;
      if (!withfour) continue;
      for (int a = 0; a < 2; a++) for (int b = 0; b < 2; b++) {
        chordnodes(px+a*(pwx/2), pwx/2, qx+b*(qwx/2), qwx/2, X+a*2+b);
        chordnodes(py+a*(pwy/2), pwy/2, qy+b*(qwy/2), qwy/2, Y+a*2+b);
        chordnodes(pz+a*(wz/2), wz/2, qz+b*(wz/2), wz/2, Z+a*2+b); }
      val dlo = CAP, dhi = 0, hlo = CAP, hhi = 0;
      for (int s = 0; s < PC3; s++) { int64_t h = 0; val slo = CAP, shi = 0;
        for (int t = 0; t < PC3; t++) {
          val v = md3(X+((s>>2&1)*2+(t>>2&1)), Y+((s>>1&1)*2+(t>>1&1)), Z+((s&1)*2+(t&1)));
          DT[(ix*PC3+s)*PC3+t] = v; h += v; if (v < dlo) dlo = v; if (v > dhi) dhi = v; if (v < slo) slo = v; if (v > shi) shi = v; }
        DSN[ix*PC3+s] = slo; DSX[ix*PC3+s] = shi;
        val hv = (val)((h+PC3-1)/PC3); HS[ix*PC3+s] = hv; if (hv < hlo) hlo = hv; if (hv > hhi) hhi = hv; }
      DTN[ix] = dlo; DTX[ix] = dhi; HSN[ix] = hlo; HSX[ix] = hhi;
    }
    free(X); free(Y); free(Z);
  }
}

/* ---------- the geometry, checked exactly ---------- */
static void checkgeometry(void){
  long ty[2] = {0,0}, tx[2] = {0,0}; int hy = 0, hx = 0;
  for (int b = 0; b < NB; b++) { const Rect *R = RC+b;
    if (R->wx <= 0 || R->wy <= 0 || (FINE*R->wx) % (2*SX) || (FINE*R->wy) % (2*SY) || (FINE*dzI) % (2*SZ)) DIE("box %d: sizes", b);
    if (R->kind == 1 || R->kind == 3) {
      int f = 0;
      for (int c = 0; c < NB; c++) if (RC[c].kind == R->kind+1 && RC[c].grp == R->grp) { const Rect *Q = RC+c;
        /* boxes of a group are matched in the order of the file */
        int rb = 0, rc = 0; for (int x = 0; x < b; x++) if (RC[x].kind == R->kind && RC[x].grp == R->grp) rb++;
        for (int x = 0; x < c; x++) if (RC[x].kind == Q->kind && RC[x].grp == Q->grp) rc++;
        if (rb != rc) continue;
        f = 1; if (Q->wx != R->wx || Q->wy != R->wy) DIE("box %d: the box given out has another size", b);
        long dx = Q->x0-R->x0, dy = Q->y0-R->y0, dzz = Q->z0-R->z0;
        if (R->kind == 1) { if (dx != 0 || dy <= 0) DIE("box %d: y stream", b); if (hy && (ty[0] != dy || ty[1] != dzz)) DIE("y stream: not one vector"); ty[0] = dy; ty[1] = dzz; hy = 1; }
        else { if (dy != 0 || dx <= 0) DIE("box %d: x stream", b); if (hx && (tx[0] != dx || tx[1] != dzz)) DIE("x stream: not one vector"); tx[0] = dx; tx[1] = dzz; hx = 1; }
      }
      if (!f) DIE("box %d has no partner", b);
    }
  }
  for (int b = 0; b < NB; b++) if (RC[b].kind == 2 || RC[b].kind == 4) { int f = 0; for (int c = 0; c < NB; c++) if (RC[c].kind == RC[b].kind-1 && RC[c].grp == RC[b].grp) f = 1; if (!f) DIE("box %d has no partner", b); }
  long xlo = 1L << 60, xhi = -(1L << 60), ylo = 1L << 60, yhi = -(1L << 60);
  for (int b = 0; b < NB; b++) { const Rect *R = RC+b; if (R->x0 < xlo) xlo = R->x0; if (R->x0+R->wx > xhi) xhi = R->x0+R->wx; if (R->y0 < ylo) ylo = R->y0; if (R->y0+R->wy > yhi) yhi = R->y0+R->wy; }
  PYI = hy ? ty[0] : yhi-ylo; PXI = hx ? tx[0] : xhi-xlo;
  /* the boxes that are not in-boxes, moved by the lattice, tile the plane: same total area as a cell, interiors disjoint */
  long area = 0; for (int b = 0; b < NB; b++) if (RC[b].kind != 1 && RC[b].kind != 3) area += RC[b].wx*RC[b].wy;
  if (area != PXI*PYI) DIE("area of the boxes %ld is not the area of a cell %ld", area, PXI*PYI);
  int KX = (int)((xhi-xlo)/PXI)+2, KY = (int)((yhi-ylo)/PYI)+2;
  for (int b = 0; b < NB; b++) if (RC[b].kind != 1 && RC[b].kind != 3) for (int c = 0; c < NB; c++) if (RC[c].kind != 1 && RC[c].kind != 3)
    for (int k = -KX; k <= KX; k++) for (int j = -KY; j <= KY; j++) { if (b == c && !k && !j) continue;
      long cx = RC[c].x0+k*PXI, cy = RC[c].y0+j*PYI;
      if (cx < RC[b].x0+RC[b].wx && RC[b].x0 < cx+RC[c].wx && cy < RC[b].y0+RC[b].wy && RC[b].y0 < cy+RC[c].wy) DIE("boxes %d and %d overlap (shift %d %d)", b, c, k, j); }
  printf("geometry checked: cell %ld x %ld file units, y stream shift (%ld, z %ld), x stream shift (%ld, z %ld)\n", PXI, PYI, hy ? ty[0] : 0, ty[1], hx ? tx[0] : 0, tx[1]);
}

/* ---------- the sets of ages ---------- */
typedef struct { uint64_t *hk; int32_t *hi; uint64_t mask; int bits; uint64_t *keys; long n, cap; int W; } Sets;
static Sets cur;
static inline long lookup(const Sets *T, uint64_t k){
  uint64_t h = (k*0x9E3779B97F4A7C15ULL) >> (64-T->bits);
  for (;;) { int32_t i = T->hi[h]; if (i < 0) return -1; if (T->hk[h] == k) return i; h = (h+1) & T->mask; }
}
static void gen(Sets *T, int last, int w, uint64_t key, int n){
  if (T->n == T->cap) { T->cap = T->cap ? 2*T->cap : 1024; T->keys = realloc(T->keys, 8*T->cap); }
  T->keys[T->n++] = key;
  if (n > MAXM-1) DIE("more than %d waiting points: raise MAXM", MAXM-1);
  for (int g = last+1; g <= D; g++) { int ww = w+WT[g]; if (ww > T->W) break; gen(T, g, ww, key | ((uint64_t)g << (8*n)), n+1); }
}
static void build(Sets *T, int Wl){
  memset(T, 0, sizeof *T); T->W = Wl; gen(T, 0, 0, 0, 0);
  T->bits = 4; while ((1L << T->bits) < 3*T->n) T->bits++;
  T->mask = (1ULL << T->bits)-1; T->hk = malloc(8ULL << T->bits); T->hi = malloc(4ULL << T->bits);
  for (uint64_t i = 0; i <= T->mask; i++) T->hi[i] = -1;
  for (long i = 0; i < T->n; i++) { uint64_t k = T->keys[i], h = (k*0x9E3779B97F4A7C15ULL) >> (64-T->bits);
    while (T->hi[h] >= 0) h = (h+1) & T->mask; T->hi[h] = i; T->hk[h] = k; }
}
static inline int decode(uint64_t k, int *ag){ int n = 0; while (k) { ag[n++] = k & 255; k >>= 8; } return n; }

/* ---------- one box backwards ---------- */
static val *Vn, *Vr; static int NSL = 1;   /* NSL slices a set (2 only if a group given out has more than one box) */
typedef struct { val st[1 << MAXM][NPMAX]; const val *afp[1 << MAXM]; val hb[6][NPMAX]; } Work;

/* max over the patterns of a1 - a2, kept for the next time */
static inline val dlget(const val *a1, const val *a2, val *slot, char *ok){
  val mx = -CAP; for (int x = 0; x < NP; x++) { val d = a1[x]-a2[x]; if (d > mx) mx = d; }
  *slot = mx; *ok = 1; return mx;
}

static inline val cblind(int b, int g1, int g2){ return CB[TIX(BOXOF[b][g1], BOXOF[b][g2], KC[b][g2]-KC[b][g1])]; }

/* value after this step for the points with ages ag[] (before the step; 0 = the new point). Too heavy: blind matches. */
static const val *afterv(const int *ag, int n, int b, int slice, val *out, Work *wk, int depth){
  int w = 0; uint64_t key = 0;
  for (int i = 0; i < n; i++) { int g = ag[i]+1; w += WT[g]; key |= (uint64_t)g << (8*i); }
  if (w <= W) { long ix = lookup(&cur, key); if (ix < 0) DIE("set not found"); return Vn+(ix*NSL+slice)*NP; }
  if (n < 2 || depth >= 6) DIE("blind matches");
  for (int p = 0; p < NP; p++) out[p] = CAP;
  int sub[MAXM]; val *tmp = wk->hb[depth];
  for (int i = 0; i < n; i++) for (int j = i+1; j < n; j++) {
    int c = 0; for (int q = 0; q < n; q++) if (q != i && q != j) sub[c++] = ag[q];
    const val *s = afterv(sub, n-2, b, slice, tmp, wk, depth+1); val cc = cblind(b, ag[i], ag[j]);
    for (int p = 0; p < NP; p++) { val x = cc+s[p]; if (x < out[p]) out[p] = x; }
  }
  for (int p = 0; p < NP; p++) if (out[p] >= CAP) DIE("cap reached");
  return out;
}
/* mean over the 8^4 parts of the least of the three sums; kept in a table by the four boxes (any order gives the same) */
#define FCB 25                      /* the table for the move with four points holds all cases (under 10 million) */
static uint64_t *FC;
static val fourmean(const int *rho, const int *kc, int a, int b2, int c, int d){
  int id[4] = {a, b2, c, d}, kmin = kc[a]; uint32_t by[4];
  for (int i = 1; i < 4; i++) if (kc[id[i]] < kmin) kmin = kc[id[i]];
  for (int i = 0; i < 4; i++) by[i] = (uint32_t)(rho[id[i]] | ((kc[id[i]]-kmin) << 5));
  for (int i = 1; i < 4; i++) for (int j = i; j > 0 && by[j] < by[j-1]; j--) { uint32_t t = by[j]; by[j] = by[j-1]; by[j-1] = t; }
  uint64_t key = ((uint64_t)by[0] | (uint64_t)by[1] << 8 | (uint64_t)by[2] << 16 | (uint64_t)by[3] << 24)+1;
  uint64_t h = (key*0x9E3779B97F4A7C15ULL) >> (64-FCB);
  for (int t = 0; t < 8; t++) { uint64_t e = __atomic_load_n(FC+((h+t) & ((1u << FCB)-1)), __ATOMIC_RELAXED); if (!e) break; if ((e >> 32) == key) return (val)(e & 0xffffffffu); }
  const val *ab = DT+TIX(rho[a],rho[b2],kc[b2]-kc[a])*PC3*PC3, *cd = DT+TIX(rho[c],rho[d],kc[d]-kc[c])*PC3*PC3;
  const val *ac = DT+TIX(rho[a],rho[c],kc[c]-kc[a])*PC3*PC3,  *bd = DT+TIX(rho[b2],rho[d],kc[d]-kc[b2])*PC3*PC3;
  const val *ad = DT+TIX(rho[a],rho[d],kc[d]-kc[a])*PC3*PC3,  *bc = DT+TIX(rho[b2],rho[c],kc[c]-kc[b2])*PC3*PC3;
  int64_t sum = 0;
  for (int sa = 0; sa < PC3; sa++) for (int sb = 0; sb < PC3; sb++) { val x0 = ab[sa*PC3+sb];
    for (int sc = 0; sc < PC3; sc++) { val y0 = ac[sa*PC3+sc], z0 = bc[sb*PC3+sc];
      for (int sd = 0; sd < PC3; sd++) {
        val x = x0+cd[sc*PC3+sd], y = y0+bd[sb*PC3+sd], z = z0+ad[sa*PC3+sd];
        if (y < x) x = y; if (z < x) x = z; sum += x; } } }
  val r = (val)((sum+PC3*PC3*PC3*PC3-1)/(PC3*PC3*PC3*PC3));
  uint64_t e = key << 32 | (uint32_t)r;
  for (int t = 0; t < 8; t++) { uint64_t *slot = FC+((h+t) & ((1u << FCB)-1)); if (!__atomic_load_n(slot, __ATOMIC_RELAXED) || t == 7) { __atomic_store_n(slot, e, __ATOMIC_RELAXED); break; } }
  return r;
}
/* best of the moves for the m points at hand (ages ag[], 0 = the new point) */
static void best_moves(int b, const int *ag, int m, int slice, Work *wk, val *best){
  int rem[MAXM], rho[MAXM], kc[MAXM], full = (1 << m)-1, need4 = FULLM && m >= 4;
  for (int i = 0; i < m; i++) { rho[i] = BOXOF[b][ag[i]]; kc[i] = KC[b][ag[i]]; }
  for (int mask = 0; mask <= full; mask++) {
    int pc = __builtin_popcount(mask);
    if (!(pc == 0 || pc == 2 || (pc == 4 && need4))) continue;
    int c = 0; for (int q = 0; q < m; q++) if (!(mask >> q & 1)) rem[c++] = ag[q];
    wk->afp[mask] = afterv(rem, c, b, slice, wk->st[mask], wk, 0);
    for (int o = 0; o < NP; o += 16) __builtin_prefetch(wk->afp[mask]+o);
  }
  for (int p = 0; p < NP; p++) best[p] = wk->afp[0][p];
  if (m < 2) return;
  int64_t acc[NPMAX]; val mn[NPMAX];
  for (int p = 0; p < m; p++) {                                   /* one look at p */
    /* a partner whose least cost over the parts is above the largest cost of another partner, for every pattern, can
       never give the minimum; it is skipped (this way of saving work is described in Yang's planar note). Exact. */
    int use[MAXM], nuse = 0; val ub[NPMAX];
    for (int x = 0; x < NP; x++) { acc[x] = 0; ub[x] = CAP; }
    for (int q = 0; q < m; q++) if (q != p) { val c = CMX[TIX(rho[p],rho[q],kc[q]-kc[p])]; const val *a = wk->afp[(1 << p)|(1 << q)];
      for (int x = 0; x < NP; x++) { val v = c+a[x]; if (v < ub[x]) ub[x] = v; } }
    for (int q = 0; q < m; q++) if (q != p) { val c = CMN[TIX(rho[p],rho[q],kc[q]-kc[p])]; const val *a = wk->afp[(1 << p)|(1 << q)]; int need = 0;
      for (int x = 0; x < NP; x++) need |= (c+a[x] <= ub[x]);
      if (need || !PRUNE) use[nuse++] = q; }
    if (!nuse) DIE("no partner");
    /* the same for each part s with whole numbers only: partner q2 is needless at s if for a partner q1
       cost_q2(s) - cost_q1(s) >= max over x of (a_q1[x] - a_q2[x]). If one partner is left, the term of s is cost + a. */
    const val *ua[MAXM], *uc[MAXM]; val uamn[MAXM], udl[MAXM][MAXM]; char udl_ok[MAXM][MAXM]; int64_t ucs[MAXM]; int ucn[MAXM];
    for (int iu = 0; iu < nuse; iu++) { int q = use[iu]; ua[iu] = wk->afp[(1 << p)|(1 << q)]; uc[iu] = CS+TIX(rho[p],rho[q],kc[q]-kc[p])*S3; ucs[iu] = 0; ucn[iu] = 0;
      if (PRUNE) { val mnv = CAP; for (int x = 0; x < NP; x++) if (ua[iu][x] < mnv) mnv = ua[iu][x]; uamn[iu] = mnv; } }
    if (PRUNE) memset(udl_ok, 0, sizeof udl_ok);
    for (int s = 0; s < S3; s++) {
      int keep[MAXM], nk = 0;
      if (PRUNE) { int os = 0; val ks = CAP;
        for (int iu = 0; iu < nuse; iu++) { val k = uc[iu][s]+uamn[iu]; if (k < ks) { ks = k; os = iu; } }
        for (int iu = 0; iu < nuse; iu++) if (iu == os || uc[iu][s]-uc[os][s] < (udl_ok[os][iu] ? udl[os][iu] : dlget(ua[os], ua[iu], &udl[os][iu], &udl_ok[os][iu]))) keep[nk++] = iu;
        if (nk == 1) { ucs[os] += uc[os][s]; ucn[os]++; continue; }
      } else for (int iu = 0; iu < nuse; iu++) keep[nk++] = iu;
      { const val *a = ua[keep[0]]; val c = uc[keep[0]][s]; for (int x = 0; x < NP; x++) mn[x] = c+a[x]; }
      for (int k = 1; k < nk; k++) { const val *a = ua[keep[k]]; val c = uc[keep[k]][s];
        for (int x = 0; x < NP; x++) { val v = c+a[x]; if (v < mn[x]) mn[x] = v; } }
      for (int x = 0; x < NP; x++) acc[x] += mn[x];
    }
    for (int iu = 0; iu < nuse; iu++) if (ucn[iu]) { const val *a = ua[iu]; int64_t c = ucs[iu], n = ucn[iu]; for (int x = 0; x < NP; x++) acc[x] += c+n*a[x]; }
    for (int x = 0; x < NP; x++) { val v = (val)((acc[x]+S3-1)/S3); if (v < best[x]) best[x] = v; }
  }
  if (!need4) return;
  for (int ex = full; ex >= 0; ex--) {                            /* four points, each seen to one of 8 parts */
    if (__builtin_popcount(ex) != 4) continue;
    int id[4], c = 0; for (int q = 0; q < m; q++) if (ex >> q & 1) id[c++] = q;
    val fm = fourmean(rho, kc, id[0], id[1], id[2], id[3]);
    const val *af = wk->afp[ex];
    for (int x = 0; x < NP; x++) { val v = fm+af[x]; if (v < best[x]) best[x] = v; }
  }
  /* chain: p seen (8 parts s), q seen (8 parts t), then p-q, or p-r and q-u with r, u not looked at.
     Options that can never give the minimum are skipped; this is exact: an option (or a partner q, or a point p) is
     skipped only if its least cost over the parts, plus its value after, is above the largest cost plus value after
     of another one for every pattern. Then the values are the same as without skipping. */
  typedef struct { const val *a, *h1, *h2, *h3, *h4; val cmin, cmax, n2, x2, n4, x4; } Opt;
  Opt opt[MAXM][MAXO]; int nopt[MAXM]; val lbq[MAXM][NPMAX], ubq[MAXM][NPMAX];
  for (int p = 0; p < m; p++) {
    val UBp[NPMAX], LBp[NPMAX]; for (int x = 0; x < NP; x++) { UBp[x] = CAP; LBp[x] = CAP; }
    for (int q = 0; q < m; q++) if (q != p) {
      long ipq = TIX(rho[p],rho[q],kc[q]-kc[p]); int no = 0;
      opt[q][no++] = (Opt){ wk->afp[(1 << p)|(1 << q)], NULL, NULL, NULL, NULL, DTN[ipq], DTX[ipq], 0, 0, 0, 0 };
      for (int r = 0; r < m; r++) if (r != p && r != q) for (int u = r+1; u < m; u++) if (u != p && u != q) {
        long ipr = TIX(rho[p],rho[r],kc[r]-kc[p]), iqu = TIX(rho[q],rho[u],kc[u]-kc[q]), ipu = TIX(rho[p],rho[u],kc[u]-kc[p]), iqr = TIX(rho[q],rho[r],kc[r]-kc[q]);
        val lo1 = HSN[ipr]+HSN[iqu], lo2 = HSN[ipu]+HSN[iqr], hi1 = HSX[ipr]+HSX[iqu], hi2 = HSX[ipu]+HSX[iqr];
        opt[q][no++] = (Opt){ wk->afp[(1 << p)|(1 << q)|(1 << r)|(1 << u)], HS+ipr*PC3, HS+iqu*PC3, HS+ipu*PC3, HS+iqr*PC3, lo1 < lo2 ? lo1 : lo2, hi1 < hi2 ? hi1 : hi2, HSN[iqu], HSX[iqu], HSN[iqr], HSX[iqr] };
      }
      for (int x = 0; x < NP; x++) { lbq[q][x] = CAP; ubq[q][x] = CAP; }
      for (int o = 0; o < no; o++) { const val *a = opt[q][o].a; val c0 = opt[q][o].cmin, c1 = opt[q][o].cmax;
        for (int x = 0; x < NP; x++) { val v = c0+a[x]; if (v < lbq[q][x]) lbq[q][x] = v; v = c1+a[x]; if (v < ubq[q][x]) ubq[q][x] = v; } }
      if (PRUNE) { int k = 0;
        for (int o = 0; o < no; o++) { const val *a = opt[q][o].a; val c0 = opt[q][o].cmin; int need = 0;
          for (int x = 0; x < NP; x++) need |= (c0+a[x] <= ubq[q][x]);
          if (need) opt[q][k++] = opt[q][o]; }
        no = k; }
      nopt[q] = no;
      for (int x = 0; x < NP; x++) { if (ubq[q][x] < UBp[x]) UBp[x] = ubq[q][x]; if (lbq[q][x] < LBp[x]) LBp[x] = lbq[q][x]; }
    }
    if (PRUNE) { int need = 0; for (int x = 0; x < NP; x++) need |= (LBp[x] < best[x]); if (!need) continue; }
    val mns[PC3][NPMAX];
    /* Exact shortcuts (PRUNE). For a partner q, option o1 makes option o2 needless at the parts (s,t) if
       cost_o1(s,t) + a_o1[x] <= cost_o2(s,t) + a_o2[x] for every pattern x, that is if
       cost_o2 - cost_o1 >= DL[o1][o2] = max over x of (a_o1[x] - a_o2[x]). A needless option does not change the minimum.
       If one option is left for a part t, its term is cost + a; if one option is left for all t, the mean rounded up is
       a[x] + ceil(sum of the costs / 8), because all numbers are whole and >= 0. */
    val AMN[MAXM][MAXO], DL[MAXM][MAXO][MAXO]; char dl_ok[MAXM][MAXO][MAXO];
    if (PRUNE) { memset(dl_ok, 0, sizeof dl_ok);
      for (int q = 0; q < m; q++) if (q != p) for (int o = 0; o < nopt[q]; o++) { const val *a = opt[q][o].a; val mnv = CAP; for (int x = 0; x < NP; x++) if (a[x] < mnv) mnv = a[x]; AMN[q][o] = mnv; } }
#define DLGET(q,o1,o2) (dl_ok[q][o1][o2] ? DL[q][o1][o2] : dlget(opt[q][o1].a, opt[q][o2].a, &DL[q][o1][o2], &dl_ok[q][o1][o2]))
    for (int s = 0; s < PC3; s++) {
      for (int x = 0; x < NP; x++) mns[s][x] = CAP;
      for (int q = 0; q < m; q++) if (q != p) {
        long ipq = TIX(rho[p],rho[q],kc[q]-kc[p]); const val *dpq = DT+ipq*PC3*PC3; int no = nopt[q];
        int act[MAXO], nact = 0;
        if (!PRUNE) for (int o = 0; o < no; o++) act[nact++] = o;
        if (PRUNE) {   /* one option for all parts t? (with the least and the largest cost over t) */
          val c0[MAXO], c1[MAXO]; int os = 0; val ks = CAP;
          for (int o = 0; o < no; o++) { const Opt *O = opt[q]+o;
            if (!O->h1) { c0[o] = DSN[ipq*PC3+s]; c1[o] = DSX[ipq*PC3+s]; }
            else { val a1 = O->h1[s]+O->n2, a2 = O->h3[s]+O->n4, b1 = O->h1[s]+O->x2, b2 = O->h3[s]+O->x4; c0[o] = a1 < a2 ? a1 : a2; c1[o] = b1 < b2 ? b1 : b2; }
            if (c1[o]+AMN[q][o] < ks) { ks = c1[o]+AMN[q][o]; os = o; } }
          nact = 0;
          for (int o = 0; o < no; o++) if (o == os || c0[o]-c1[os] < DLGET(q,os,o)) act[nact++] = o;
          if (nact == 1) { const Opt *O = opt[q]+os; int64_t cs = 0;
            for (int t = 0; t < PC3; t++) { val c;
              if (!O->h1) c = dpq[s*PC3+t]; else { val e1 = O->h1[s]+O->h2[t], e2 = O->h3[s]+O->h4[t]; c = e1 < e2 ? e1 : e2; }
              cs += c; }
            val C = (val)((cs+PC3-1)/PC3); const val *a = O->a;
            for (int x = 0; x < NP; x++) { val v = C+a[x]; if (v < mns[s][x]) mns[s][x] = v; }
            continue; }
        }
        int64_t accq[NPMAX]; val mq[NPMAX];
        for (int x = 0; x < NP; x++) accq[x] = 0;
        int64_t cs1[MAXO]; int cn1[MAXO]; for (int o = 0; o < no; o++) { cs1[o] = 0; cn1[o] = 0; }
        for (int t = 0; t < PC3; t++) {
          val cc[MAXO]; int os = act[0]; val ks = CAP;
          for (int i = 0; i < nact; i++) { int o = act[i]; const Opt *O = opt[q]+o; val c;
            if (!O->h1) c = dpq[s*PC3+t];
            else { val c1 = O->h1[s]+O->h2[t], c2 = O->h3[s]+O->h4[t]; c = c1 < c2 ? c1 : c2; }
            cc[o] = c; if (PRUNE && c+AMN[q][o] < ks) { ks = c+AMN[q][o]; os = o; } }
          int keep[MAXO], nk = 0;
          for (int i = 0; i < nact; i++) { int o = act[i]; if (!PRUNE || o == os || cc[o]-cc[os] < DLGET(q,os,o)) keep[nk++] = o; }
          if (PRUNE && nk == 1) { cs1[os] += cc[os]; cn1[os]++; continue; }
          { const val *a = opt[q][keep[0]].a; val c = cc[keep[0]]; for (int x = 0; x < NP; x++) mq[x] = c+a[x]; }
          for (int k = 1; k < nk; k++) { const val *a = opt[q][keep[k]].a; val c = cc[keep[k]];
            for (int x = 0; x < NP; x++) { val v = c+a[x]; if (v < mq[x]) mq[x] = v; } }
          for (int x = 0; x < NP; x++) accq[x] += mq[x];
        }
        for (int o = 0; o < no; o++) if (cn1[o]) { const val *a = opt[q][o].a; int64_t c = cs1[o], n = cn1[o]; for (int x = 0; x < NP; x++) accq[x] += c+n*a[x]; }
        for (int x = 0; x < NP; x++) { val v = (val)((accq[x]+PC3-1)/PC3); if (v < mns[s][x]) mns[s][x] = v; }
      }
    }
#undef DLGET
    for (int x = 0; x < NP; x++) { int64_t t = 0; for (int s = 0; s < PC3; s++) t += mns[s][x]; val v = (val)((t+PC3-1)/PC3); if (v < best[x]) best[x] = v; }
  }
}

static void step_box(int b){
  const int kind = RC[b].kind, isin = kind == 1 || kind == 3, isout = kind == 2 || kind == 4, sg = kind ? (kind-1)/2 : 0, g = RC[b].grp-1;
  const int Mcur = (isout && !firstof[b]) ? 2 : 1, nextsl = isout && !lastof[b];
  const int64_t xu = XU[b], yu = YU[b]; const val cp = cpair[b];
  #pragma omp parallel
  {
    Work *wk = malloc(sizeof(Work));
    #pragma omp for schedule(dynamic,256)
    for (long i = 0; i < cur.n; i++) {
      int ag[MAXM], hand[MAXM]; int n = decode(cur.keys[i], ag);
      if (n && ag[n-1] == D) continue;
      val even[NPMAX], odd[NPMAX], op[NPMAX], ev1[NPMAX];
      best_moves(b, ag, n, 0, wk, even);
      hand[0] = 0; for (int x = 0; x < n; x++) hand[x+1] = ag[x];
      best_moves(b, hand, n+1, 0, wk, odd);
      for (int p = 0; p < NP; p++) { int64_t t = (yu*even[p]+xu*odd[p]+((int64_t)1 << XB)-1) >> XB; t += cp; if (t >= CAP) DIE("value too large"); op[p] = (val)t; }
      val *out = Vr+i*NSL*NP;
      if (!kind) { for (int p = 0; p < NP; p++) out[p] = op[p]; }
      else if (isin) {
        int L = LQ[sg], qo = QOFF[sg], qm = (1 << L)-1;
        for (int p = 0; p < NP; p++) {
          int head = p >> qo & 1;
          if (!lastof[b]) { out[p] = head ? op[p] : even[p]; continue; }
          int qq = p >> qo & qm; val worst = -1;
          for (int e = 0; e < 2; e++) {
            int np = (p & ~(qm << qo)) | (((qq >> 1) | (e << (L-1))) << qo);
            val z = (head ? op[np] : even[np])+(e ? 0 : PM[sg][(g+L) % NGR[sg]]); if (z > worst) worst = z;
          }
          out[p] = worst;
        }
      } else {
        const val *vl = even;
        if (nextsl) { best_moves(b, ag, n, 1, wk, ev1); vl = ev1; }
        for (int p = 0; p < NP; p++) {
          val vo = op[p], vv = vl[p];
          if (firstof[b]) { vv += PM[sg][g]; out[p] = vo < vv ? vo : vv; }
          else { out[p] = vo; out[NP+p] = vv; }
        }
      }
    }
    #pragma omp for schedule(dynamic,256)
    for (long i = 0; i < cur.n; i++) {          /* sets with a point of age D: carry it or look at it */
      int ag[MAXM]; int n = decode(cur.keys[i], ag);
      if (!n || ag[n-1] != D) continue;
      int has = 0; for (int x = 0; x < n-1; x++) if (ag[x] == D-NB) has = 1;
      long ic = -1, iq[MAXM];
      if (!has) {
        int t[MAXM], c = 0, done = 0; uint64_t key = 0;
        for (int x = 0; x < n-1; x++) { if (!done && ag[x] > D-NB) { t[c++] = D-NB; done = 1; } t[c++] = ag[x]; }
        if (!done) t[c++] = D-NB;
        for (int x = 0; x < c; x++) key |= (uint64_t)t[x] << (8*x);
        ic = lookup(&cur, key); if (ic < 0) DIE("set not found (carry)");
      }
      for (int x = 0; x < n-1; x++) { uint64_t key = 0; int c = 0; for (int y = 0; y < n-1; y++) if (y != x) key |= (uint64_t)ag[y] << (8*c++); iq[x] = lookup(&cur, key); if (iq[x] < 0) DIE("set not found (look)"); }
      if (ic < 0 && n < 2) DIE("a single point of age D that cannot be carried");
      for (int sl = 0; sl < Mcur; sl++) {
        val *out = Vr+(i*NSL+sl)*NP; for (int p = 0; p < NP; p++) out[p] = CAP;
        if (ic >= 0) { const val *v = Vr+(ic*NSL+sl)*NP; for (int p = 0; p < NP; p++) out[p] = dzU+v[p]; }
        if (n >= 2) {
          int64_t acc[NPMAX]; val mn[NPMAX]; for (int p = 0; p < NP; p++) acc[p] = 0;
          for (int s = 0; s < S3; s++) {
            for (int p = 0; p < NP; p++) mn[p] = CAP;
            for (int x = 0; x < n-1; x++) { val c = CS[TIX(BOXOF[b][D], BOXOF[b][ag[x]], KC[b][ag[x]]-KC[b][D])*S3+s]; const val *v = Vr+(iq[x]*NSL+sl)*NP;
              for (int p = 0; p < NP; p++) { val y = c+v[p]; if (y < mn[p]) mn[p] = y; } }
            for (int p = 0; p < NP; p++) acc[p] += mn[p];
          }
          for (int p = 0; p < NP; p++) { val y = (val)((acc[p]+S3-1)/S3); if (y < out[p]) out[p] = y; }
        }
        for (int p = 0; p < NP; p++) if (out[p] >= CAP) DIE("cap reached (oldest point)");
      }
    }
    free(wk);
  }
}
static void liftv(const Sets *old, const val *ophi, const int *ag, int n, val *out){
  int w = 0; uint64_t key = 0; for (int i = 0; i < n; i++) { w += WT[ag[i]]; key |= (uint64_t)ag[i] << (8*i); }
  if (w <= old->W) { memcpy(out, ophi+lookup(old, key)*NP, sizeof(val)*NP); return; }
  for (int p = 0; p < NP; p++) out[p] = CAP;
  int sub[MAXM]; val tmp[NPMAX];
  for (int i = 0; i < n; i++) for (int j = i+1; j < n; j++) {
    int c = 0; for (int q = 0; q < n; q++) if (q != i && q != j) sub[c++] = ag[q];
    liftv(old, ophi, sub, n-2, tmp); val cc = cblind(0, ag[i], ag[j]);
    for (int p = 0; p < NP; p++) { val x = cc+tmp[p]; if (x < out[p]) out[p] = x; }
  }
}
static void printbound(const char *what, int64_t rise){
  /* (rise - M) / 2^24 / (PX PY dz / unit^3), exactly, and rounded up to 10 digits */
  __int128 num = (__int128)(rise-MTOT)*unitI*unitI*unitI, den = ((__int128)PXI*PYI*dzI) << UB;
  __int128 q = (num*10000000000LL+den-1)/den;
  printf("%s: largest rise %ld units of 2^-%d, prices %ld; C <= (%ld - %ld) * %ld^3 / (2^%d * %ld * %ld * %ld) <= %ld.%010ld\n",
         what, (long)rise, UB, (long)MTOT, (long)rise, (long)MTOT, unitI, UB, PXI, PYI, dzI, (long)(q/10000000000LL), (long)(q%10000000000LL));
}
int main(int argc, char **argv){
  if (argc < 5) { fprintf(stderr, "usage: space1 geometry W sweeps_look_only sweeps_all_moves\n"); return 1; }
  FILE *f = fopen(argv[1], "r"); if (!f || fscanf(f, "%d %ld %ld %d", &NB, &dzI, &unitI, &AA) != 4 || NB > NBMAX || AA > AMAX) DIE("geometry file");
  for (int r = 0; r < NB; r++) { Rect *R = RC+r; if (fscanf(f, "%ld %ld %ld %ld %ld %d %d", &R->x0, &R->y0, &R->z0, &R->wx, &R->wy, &R->kind, &R->grp) != 7) DIE("geometry file, box %d (integers only)", r); }
  { char rest[8]; if (fscanf(f, "%7s", rest) == 1) DIE("geometry file: more than NB boxes, or a number that is not an integer"); }
  fclose(f); D = NB*AA; W = atoi(argv[2]); int sw1 = atoi(argv[3]), sw2 = atoi(argv[4]);
  char *e; long my = 922746, mx = 922746;
  if ((e = getenv("LY"))) LQ[0] = atoi(e);
  if ((e = getenv("LX"))) LQ[1] = atoi(e);
  if ((e = getenv("MY"))) my = atol(e);
  if ((e = getenv("MX"))) mx = atol(e);
  if ((e = getenv("NCH"))) NCH = atoi(e);
  if ((e = getenv("NOPRUNE"))) PRUNE = 0;
  if (NCH < 4 || NCH > NCMAX || my < 0 || mx < 0 || D > 254) DIE("parameters");
  for (int g = 0; g < 8; g++) { PM[0][g] = (val)my; PM[1][g] = (val)mx; }
  checkgeometry();
  int bits = 0;
  for (int b = 0; b < NB; b++) { Rect *R = RC+b;
    firstof[b] = lastof[b] = 1;
    for (int c = 0; c < NB; c++) if (RC[c].kind == R->kind && RC[c].grp == R->grp && R->kind) { if (c < b) firstof[b] = 0; if (c > b) lastof[b] = 0; }
    if (R->kind) { int sg = (R->kind-1)/2; if (R->grp < 1 || R->grp > 8) DIE("group"); if (R->grp > NGR[sg]) NGR[sg] = R->grp; } else if (R->grp) DIE("own box with a group"); }
  /* groups of a stream come in the order of the scan, each in one piece */
  for (int k = 1; k <= 4; k++) { int lastg = 0; for (int b = 0; b < NB; b++) if (RC[b].kind == k) { if (RC[b].grp < lastg || RC[b].grp > lastg+1) DIE("groups of kind %d are not in the order of the scan", k); lastg = RC[b].grp; } if (lastg != NGR[(k-1)/2]) DIE("kind %d: groups missing", k); }
  for (int b = 0; b < NB; b++) if ((RC[b].kind == 2 || RC[b].kind == 4) && !firstof[b])
  { NSL = 2; if (RC[b-1].kind != RC[b].kind || RC[b-1].grp != RC[b].grp) DIE("a group that is given out must be in one piece in the scan (box %d)", b); }
  for (int sg = 0; sg < 2; sg++) { if (!NGR[sg]) LQ[sg] = 0; else if (LQ[sg] < 1) DIE("bits"); QOFF[sg] = bits; bits += LQ[sg]; }
#ifdef NPFIX
  if (NP != 1 << bits) DIE("compiled for %d patterns, the input has %d", NP, 1 << bits);
#else
  NP = 1 << bits; if (NP > NPMAX) DIE("too many patterns");
#endif
  MTOT = 0; for (int sg = 0; sg < 2; sg++) for (int g = 0; g < NGR[sg]; g++) MTOT += PM[sg][g];
  for (int g = 1; g <= D; g++) WT[g] = wts[(g-1)/NB];
  for (int b = 0; b < NB; b++) for (int g = 0; g <= D; g++) { int rr = b-g, k = rr >= 0 ? 0 : (-rr+NB-1)/NB; KC[b][g] = k; BOXOF[b][g] = rr+k*NB; }
  double t0 = omp_get_wtime(); tables(sw2 > 0);
  dzU = (val)((((__int128)dzI << UB)+unitI-1)/unitI);
  for (int b = 0; b < NB; b++) {
    long double v = (long double)RC[b].wx*RC[b].wy*dzI/((long double)unitI*unitI*unitI), x = 0.5L*(1-expl(-2*v)), margin = 1.0L/(1L << 29);
    XU[b] = (int64_t)ceill((x+margin)*(1L << XB)); YU[b] = (int64_t)ceill((1-x+margin)*(1L << XB));
    long double pairs = (v-x)/2+margin;                       /* mean number of pairs inside, rounded up */
    cpair[b] = (val)ceill(CB[TIX(b,b,0)]*pairs)+1;
  }
  printf("boxes %d, A=%d, dz=%ld/%ld; groups y %d (bits %d, price %ld), x %d (bits %d, price %ld); patterns %d; look %dx%dx%d; chord cells %d; tables %.0fs\n",
         NB, AA, dzI, unitI, NGR[0], LQ[0], my, NGR[1], LQ[1], mx, NP, SX, SY, SZ, NCH, omp_get_wtime()-t0);
  if (getenv("XUPRINT")) {   /* the numbers that are formed with long double, for a check with exact fractions */
    printf("carry dz: %d units of 2^-%d\n", (int)dzU, UB);
    for (int b = 0; b < NB; b++) printf("box %2d: volume %ld x %ld x %ld / %ld^3; XU %ld, YU %ld (upper bounds of x and 1 - x in units of 2^-%d); c(Q,Q) %d, pair cost %d (units of 2^-%d)\n",
      b, (long)RC[b].wx, (long)RC[b].wy, dzI, unitI, (long)XU[b], (long)YU[b], XB, (int)CB[TIX(b,b,0)], (int)cpair[b], UB);
  }
  build(&cur, W);
  printf("W=%d: %ld sets of ages\n", W, cur.n); fflush(stdout);
  size_t tot = (size_t)cur.n*NSL*NP;
  val *phi = calloc(tot, sizeof(val)); Vn = malloc(tot*sizeof(val)); Vr = malloc(tot*sizeof(val));
  FC = calloc((size_t)1 << FCB, 8);
  if (!phi || !Vn || !Vr || !FC) DIE("memory");
  if ((e = getenv("PHIIN"))) { FILE *g = fopen(e, "rb"); long hn[2];
    if (!g || fread(hn, 8, 2, g) != 2 || hn[1] != NP) DIE("table to read");
    if (hn[0] == cur.n && !getenv("WIN")) { for (long i = 0; i < cur.n; i++) if (fread(phi+i*NSL*NP, sizeof(val), NP, g) != (size_t)NP) DIE("table to read"); printf("table read\n"); }
    else {                                          /* a table of a smaller weight limit: too heavy sets take the cheapest blind matches */
      if (!getenv("WIN")) DIE("table of another size: give WIN");
      Sets old; build(&old, atoi(getenv("WIN"))); if (old.n != hn[0]) DIE("table to read: size");
      val *ophi = malloc((size_t)old.n*NP*sizeof(val)); if (fread(ophi, sizeof(val), (size_t)old.n*NP, g) != (size_t)old.n*NP) DIE("table to read");
      #pragma omp parallel for schedule(dynamic,256)
      for (long i = 0; i < cur.n; i++) { int ag[MAXM]; int n = decode(cur.keys[i], ag); liftv(&old, ophi, ag, n, phi+i*NSL*NP); }
      free(ophi); printf("table of weight limit %d lifted\n", old.W); }
    fclose(g);
    for (size_t i = 0; i < tot; i++) if (phi[i] < 0 || phi[i] >= CAP/2) DIE("table to read: value out of range"); }
  double vadd = (double)PXI*PYI*dzI/((double)unitI*unitI*unitI), u = 1.0/(1 << UB); int64_t lasthi = 0;
  int sweep0 = getenv("SWEEP0") ? atoi(getenv("SWEEP0")) : 0; const char *ck = getenv("CKPT");
  for (int sw = 1; sw <= sw1+sw2; sw++) {
    FULLM = sw > sw1;
    memcpy(Vn, phi, tot*sizeof(val));
    for (int b = NB-1; b >= 0; b--) { step_box(b); val *t = Vn; Vn = Vr; Vr = t; if (getenv("PROGRESS")) { fprintf(stderr, "sweep %d box %d done %.0fs\n", sw+sweep0, b, omp_get_wtime()-t0); fflush(stderr); } }
    int64_t lo = CAP, hi = -CAP; val mn = CAP;
    for (long i = 0; i < cur.n; i++) for (int p = 0; p < NP; p++) { val v = Vn[i*NSL*NP+p]; int64_t d = (int64_t)v-phi[i*NSL*NP+p]; if (d < lo) lo = d; if (d > hi) hi = d; if (v < mn) mn = v; }
    lasthi = hi;
    printf("sweep %2d %s rise in [%ld, %ld]  value about [%.7f, %.7f]  %.0fs\n", sw+sweep0, FULLM ? "all " : "look", (long)lo, (long)hi, (lo-MTOT)*u/vadd, (hi-MTOT)*u/vadd, omp_get_wtime()-t0); fflush(stdout);
    if (sw == sw1+sw2) {
      /* the bound belongs to the table this sweep started from; that table is written (PHIOUT) */
      if ((e = getenv("PHIOUT"))) { FILE *g = fopen(e, "wb"); long hn[2] = {cur.n, NP}; if (!g) DIE("table to write"); fwrite(hn, 8, 2, g); for (long i = 0; i < cur.n; i++) fwrite(phi+i*NSL*NP, sizeof(val), NP, g); fclose(g); }
      if ((e = getenv("PHINEXT"))) { FILE *g = fopen(e, "wb"); long hn[2] = {cur.n, NP}; if (!g) DIE("table to write"); fwrite(hn, 8, 2, g); for (long i = 0; i < cur.n; i++) for (int p = 0; p < NP; p++) { val v = Vn[i*NSL*NP+p]-mn; fwrite(&v, sizeof(val), 1, g); } fclose(g); }
    }
    for (long i = 0; i < cur.n; i++) for (int p = 0; p < NP; p++) phi[i*NSL*NP+p] = Vn[i*NSL*NP+p]-mn;
    if (ck) {   /* checkpoint: CKPT holds the table after this sweep, CKPT.prev the table this sweep started from (if it was a checkpoint) */
      char a[1024], b2[1024]; snprintf(a, sizeof a, "%s.new", ck); snprintf(b2, sizeof b2, "%s.prev", ck);
      FILE *g = fopen(a, "wb"); long hn[2] = {cur.n, NP}; if (!g) DIE("checkpoint");
      if (fwrite(hn, 8, 2, g) != 2) DIE("checkpoint");
      for (long i = 0; i < cur.n; i++) if (fwrite(phi+i*NSL*NP, sizeof(val), NP, g) != (size_t)NP) DIE("checkpoint: write");
      if (fclose(g)) DIE("checkpoint: close");
      rename(ck, b2); if (rename(a, ck)) DIE("checkpoint: rename");
      printf("checkpoint after sweep %d written\n", sw+sweep0); fflush(stdout);
    }
  }
  if (sw1+sw2 > 0) printbound(sw2 > 0 ? "BOUND (all moves)" : "BOUND (one look only)", lasthi);
  return 0;
}
