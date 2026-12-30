/* prog2.c: second program for the box rule with the look (planar matching, upper bound).
   Written from SPEC.md (version 1) alone. Integers only; every rounding goes up.

   build:  gcc -O2 -fopenmp -o prog2 prog2.c
   run:    ./prog2 H A m S [sweeps [file]]     (n = 384; default 30 sweeps)
           With a file name the potential is saved there after every sweep (written under the name
           with ".new" added, then renamed), and a run that finds the file goes on after its sweep.

   How this program differs from the SPEC taken word for word (all of it is bookkeeping, the numbers
   are the same):
   1. A waiting point is stored by its PLACE z = (number of its box) mod D, not by its age. The age
      before box b is ((b - z - 1) mod D) + 1. Opening a box then moves no point: "G + 1" is the same
      set of places, "age 1 added" is the place b mod D, the point of age D sits on the place b mod D,
      and the place of age D - H is (b + H) mod D.
   2. States are numbered in the order of a depth-first walk of the increasing lists of places, a list
      before its extensions.
   3. One sweep plays one column backwards; the next sweep plays the column before it, so the array
      of the potential is never moved. Only the comparison W - phi needs the same state in the two
      frames: the places of phi are those of W moved by H.
   4. Tables: the two trapezoid weights of one coordinate are folded into one weight for each
      difference of nodes, and the sum over the second coordinate is made once for each first
      coordinate.                                                                                  */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#include <sys/mman.h>
#ifdef _OPENMP
#include <omp.h>
#endif

typedef unsigned __int128 u128;
typedef uint64_t u64;
typedef int64_t i64;
typedef uint32_t u32;

#define MAXM 8
#define SS 16                      /* room for the sub-boxes of one pair of places (S <= 4) */
#define LIM ((u64)1 << 31)         /* every value must stay below this */

static int H, A, D, M, S, S2, NN = 384, L;
static u64 VOLu, POl, POu, PEu, CARRY, C00, CSTu;

static void die(const char *s) { fprintf(stderr, "STOP: %s\n", s); exit(1); }

/* ---------------------------------------------------------------- constants (section 4) */
static u64 cdiv(u128 a, u128 b) { return (u64)((a + b - 1) / b); }

static void constants(void) {
    VOLu = cdiv((u128)46 << 32, 325);
    /* exp(-x), x = 92/325, in units of 2^-100: lower and upper bounds of every term x^j / j! */
    u128 one = (u128)1 << 100, tl = one, tu = one, pl = one, pu = one, nl = 0, nu = 0;
    for (int j = 1; j <= 60; j++) {
        u128 d = (u128)325 * j;
        tl = tl * 92 / d;
        tu = (tu * 92 + d - 1) / d;
        if (j & 1) { nl += tl; nu += tu; } else { pl += tl; pu += tu; }
    }
    /* the terms decrease, so what is left after term 60 is at most term 60 in size, at most tu */
    u128 elo = pl - nu - tu, ehi = pu - nl + tu;
    u64 a = (u64)((one - ehi) >> 69), b = (u64)((one - elo) >> 69);   /* floor(2^32 (1 - e)/2) */
    if (a != b) die("the bracket of exp is too wide");
    POl = a; POu = POl + 1; PEu = ((u64)1 << 32) - POl;
    CARRY = cdiv((u128)2 << 26, 5);
}

/* ---------------------------------------------------------------- tables (section 5) */
static u32 *TT; static int KX, KY;          /* TT[kx * (KY + 1) + ky], 0 <= kx <= KX, 0 <= ky <= KY */
static u32 *ET;                             /* E_s(dc, dr) */
#define EIDX(dc, dr, s) ((((dc) + A) * (2 * H - 1) + ((dr) + H - 1)) * S2 + (s))

static u32 Tval(u64 kx, u64 ky) {
    u128 R = (u128)(676 * kx * kx + 529 * ky * ky) << 52;
    u64 c = (u64)65 * NN, lo = 0, hi = (u64)1 << 30;
    if (R == 0) return 0;
    if ((u128)(c * hi) * (c * hi) < R) die("T out of range");
    while (hi - lo > 1) {                   /* f(lo) false, f(hi) true */
        u64 mid = (lo + hi) / 2;
        if ((u128)(c * mid) * (c * mid) >= R) hi = mid; else lo = mid;
    }
    return (u32)hi;
}
static inline u64 Tabs(int kx, int ky) {
    if (kx < 0) kx = -kx;
    if (ky < 0) ky = -ky;
    if (kx > KX || ky > KY) die("T index");
    return TT[(size_t)kx * (KY + 1) + ky];
}
/* weight of the difference u = f - a of a node f of 0..n and a node a of 0..l; index u + l */
static void fold(int l, u64 *w) {
    for (int i = 0; i <= NN + l; i++) w[i] = 0;
    for (int a = 0; a <= l; a++) for (int f = 0; f <= NN; f++)
        w[f - a + l] += (u64)((a == 0 || a == l) ? 1 : 2) * ((f == 0 || f == NN) ? 1 : 2);
}
static void tables(void) {
    KX = (A + 1) * NN; KY = H * NN;
    TT = malloc((size_t)(KX + 1) * (KY + 1) * sizeof(u32));
    if (!TT) die("memory for T");
    #pragma omp parallel for schedule(dynamic, 16)
    for (int kx = 0; kx <= KX; kx++) for (int ky = 0; ky <= KY; ky++)
        TT[(size_t)kx * (KY + 1) + ky] = Tval(kx, ky);

    /* Ebox(0, 0): the whole box against itself */
    {
        u64 *w = malloc((2 * NN + 1) * sizeof(u64)); fold(NN, w);
        u128 sum = 0;
        for (int u = -NN; u <= NN; u++) {
            u64 in = 0;
            for (int v = -NN; v <= NN; v++) in += w[v + NN] * Tabs(u, v);
            sum += (u128)w[u + NN] * in;
        }
        u128 den = (u128)(2 * NN) * (2 * NN) * (2 * NN) * (2 * NN);
        C00 = cdiv(sum, den);
        free(w);
    }
    CSTu = cdiv((u128)C00 * (VOLu - POl), (u128)1 << 33);

    /* E_s(dc, dr) */
    L = NN / S;
    u64 *w = malloc((NN + L + 1) * sizeof(u64)); fold(L, w);
    int nr = 2 * H - 1;
    u64 *R = malloc((size_t)(KX + 1) * nr * S * sizeof(u64));     /* R[kx][dr][j]: sum over the y side */
    if (!R) die("memory for R");
    #pragma omp parallel for schedule(dynamic, 16)
    for (int kx = 0; kx <= KX; kx++) for (int dr = -(H - 1); dr <= H - 1; dr++) for (int j = 0; j < S; j++) {
        u64 in = 0;
        for (int v = -L; v <= NN; v++) in += w[v + L] * Tabs(kx, dr * NN - j * L + v);
        R[((size_t)kx * nr + (dr + H - 1)) * S + j] = in;
    }
    ET = malloc((size_t)(2 * A + 1) * nr * S2 * sizeof(u32));
    u128 den = (u128)(2 * L) * (2 * L) * (2 * NN) * (2 * NN);
    for (int dc = -A; dc <= A; dc++) for (int dr = -(H - 1); dr <= H - 1; dr++)
        for (int i = 0; i < S; i++) for (int j = 0; j < S; j++) {
            u128 sum = 0;
            for (int u = -L; u <= NN; u++) {
                int kx = dc * NN - i * L + u; if (kx < 0) kx = -kx;
                if (kx > KX) die("R index");
                sum += (u128)w[u + L] * R[((size_t)kx * nr + (dr + H - 1)) * S + j];
            }
            u64 e = cdiv(sum, den);
            if (e >= LIM) die("E too large");
            ET[EIDX(dc, dr, i * S + j)] = (u32)e;
        }
    free(R); free(w); free(TT); TT = NULL;
    /* own test of the table: turning the picture by a half turn, or mirroring it in x or in y, moves the
       sub-box and the offset and must leave the integer as it is */
    for (int dc = -A; dc <= A; dc++) for (int dr = -(H - 1); dr <= H - 1; dr++)
        for (int i = 0; i < S; i++) for (int j = 0; j < S; j++) {
            u32 e = ET[EIDX(dc, dr, i * S + j)];
            if (e != ET[EIDX(-dc, dr, (S - 1 - i) * S + j)] || e != ET[EIDX(dc, -dr, i * S + (S - 1 - j))]
                || e != ET[EIDX(-dc, -dr, (S - 1 - i) * S + (S - 1 - j))]) die("table: symmetry");
        }
}
/* c_s(x -> y; r) for ages x, y in 0..D (section 5, end) */
static inline u32 look(int x, int y, int r, int s) {
    int B = r + D, pb = B - x, qb = B - y;
    int dc = qb / H - pb / H, dr = qb % H - pb % H;
    return ET[EIDX(dc, dr, s)];
}

/* ---------------------------------------------------------------- states */
static u64 SZ[MAXM + 1][256];     /* SZ[j][a]: lists that go on after the place a with at most j more places */
static u64 Q[MAXM + 1][257];      /* Q[j][a]: sum of SZ[j][a'] over a' < a */
static u64 NST;

static void numbering(void) {
    static u64 C[257][MAXM + 2];
    for (int n = 0; n <= D; n++) for (int t = 0; t <= M; t++)
        C[n][t] = (t == 0) ? 1 : (n == 0 ? 0 : C[n - 1][t - 1] + C[n - 1][t]);
    for (int j = 0; j <= M; j++) {
        Q[j][0] = 0;
        for (int a = 0; a < D; a++) {
            u64 s = 0; for (int t = 0; t <= j; t++) s += C[D - 1 - a][t];
            SZ[j][a] = s; Q[j][a + 1] = Q[j][a] + s;
        }
    }
    NST = 1 + Q[M - 1][D];
    u64 chk = 0; for (int t = 0; t <= M; t++) chk += C[D][t];
    if (chk != NST) die("count of the states");
    if (NST >= ((u64)1 << 32)) die("too many states for 32 bits");
}
/* number of the list x[0] < ... < x[k-1] */
static inline u32 rk(const int *x, int k) {
    u64 r = (u64)k; int prev = 0;
    for (int i = 0; i < k; i++) { const u64 *q = Q[M - 1 - i]; r += q[x[i]] - q[prev]; prev = x[i] + 1; }
    return (u32)r;
}
/* number of the list x without the entries i and j (pass -1 for none), with the place ins put in (-1: none) */
static inline u32 rkmod(const int *x, int k, int i, int j, int ins) {
    int y[MAXM + 2], n = 0;
    for (int t = 0; t < k; t++) {
        if (t == i || t == j) continue;
        if (ins >= 0 && x[t] > ins) { y[n++] = ins; ins = -1; }
        y[n++] = x[t];
    }
    if (ins >= 0) y[n++] = ins;
    return rk(y, n);
}

/* ---------------------------------------------------------------- one box, backwards (section 6) */
static u32 *Vp, *Vn;              /* values before the next box (read) and before this box (written) */
static int BETA, GAMMA, ROW;      /* place of the box being opened, place of age D - H, its row */
static u32 *CF;                   /* CF[(zx * D + zy) * SS + s]: looked point on place zx, partner on zy;
                                     the place BETA stands for the box being opened (age 0) */
static u32 *CD;                   /* CD[zq * SS + s]: looked point of age D, partner on the place zq */
static int BAD;

static inline int age(int z) { int a = (BETA - z - 1) % D; if (a < 0) a += D; return a + 1; }

static void boxtables(void) {
    for (int zx = 0; zx < D; zx++) for (int zy = 0; zy < D; zy++) {
        int ax = (zx == BETA) ? 0 : age(zx), ay = (zy == BETA) ? 0 : age(zy);
        for (int s = 0; s < SS; s++)
            CF[((size_t)zx * D + zy) * SS + s] = (s < S2) ? look(ax, ay, ROW, s) : 0;
    }
    for (int zq = 0; zq < D; zq++) for (int s = 0; s < SS; s++)
        CD[zq * SS + s] = (s < S2 && zq != BETA) ? look(D, age(zq), ROW, s) : 0;
}

static inline u64 meanup(const u64 *m) {
    u64 sum = 0; for (int s = 0; s < S2; s++) sum += m[s];
    return (sum + S2 - 1) / S2;
}

/* step F: a state without the place BETA */
static inline void doF(const int *x, int k, u32 num) {
    u32 vp[MAXM], vpq[MAXM][MAXM], wpq[MAXM][MAXM];
    u64 m[SS];
    for (int i = 0; i < k; i++) vp[i] = Vp[rkmod(x, k, i, -1, -1)];
    for (int i = 0; i < k; i++) for (int j = i + 1; j < k; j++) {
        vpq[i][j] = vpq[j][i] = Vp[rkmod(x, k, i, j, -1)];
        wpq[i][j] = wpq[j][i] = Vp[rkmod(x, k, i, j, BETA)];
    }
    u64 b0 = Vp[num];                                              /* F1 */
    if (k >= 2) for (int p = 0; p < k; p++) {                       /* F2 */
        for (int s = 0; s < S2; s++) m[s] = ~(u64)0;
        for (int q = 0; q < k; q++) if (q != p) {
            const u32 *c = CF + ((size_t)x[p] * D + x[q]) * SS; u64 v = vpq[p][q];
            for (int s = 0; s < S2; s++) { u64 t = c[s] + v; if (t < m[s]) m[s] = t; }
        }
        u64 t = meanup(m); if (t < b0) b0 = t;
    }
    u64 b1 = ~(u64)0;
    if (k < M) b1 = Vp[rkmod(x, k, -1, -1, BETA)];                 /* F3 */
    if (k >= 1) {                                                   /* F4 */
        for (int s = 0; s < S2; s++) m[s] = ~(u64)0;
        for (int q = 0; q < k; q++) {
            const u32 *c = CF + ((size_t)BETA * D + x[q]) * SS; u64 v = vp[q];
            for (int s = 0; s < S2; s++) { u64 t = c[s] + v; if (t < m[s]) m[s] = t; }
        }
        u64 t = meanup(m); if (t < b1) b1 = t;
    }
    for (int p = 0; p < k; p++) {                                   /* F5 */
        const u32 *c0 = CF + ((size_t)x[p] * D + BETA) * SS;
        for (int s = 0; s < S2; s++) m[s] = (u64)c0[s] + vp[p];
        for (int q = 0; q < k; q++) if (q != p) {
            const u32 *c = CF + ((size_t)x[p] * D + x[q]) * SS; u64 v = wpq[p][q];
            for (int s = 0; s < S2; s++) { u64 t = c[s] + v; if (t < m[s]) m[s] = t; }
        }
        u64 t = meanup(m); if (t < b1) b1 = t;
    }
    if (b0 >= LIM || b1 >= LIM) { BAD = 1; return; }
    u64 v = ((PEu * b0 + POu * b1 + (((u64)1 << 32) - 1)) >> 32) + CSTu;
    if (v >= LIM) { BAD = 1; return; }
    Vn[num] = (u32)v;
}
/* step A: a state with the place BETA (its point has age D) */
static inline void doA(const int *x, int k, u32 num) {
    int ib = -1, ig = -1;
    for (int i = 0; i < k; i++) { if (x[i] == BETA) ib = i; if (x[i] == GAMMA) ig = i; }
    u64 best;
    if (ig < 0) best = CARRY + Vn[rkmod(x, k, ib, -1, GAMMA)];      /* A1 */
    else best = CARRY + C00 + Vn[rkmod(x, k, ib, ig, -1)];
    if (k >= 2) {                                                   /* A2 */
        u64 m[SS];
        for (int s = 0; s < S2; s++) m[s] = ~(u64)0;
        for (int q = 0; q < k; q++) if (q != ib) {
            const u32 *c = CD + x[q] * SS; u64 v = Vn[rkmod(x, k, ib, q, -1)];
            for (int s = 0; s < S2; s++) { u64 t = c[s] + v; if (t < m[s]) m[s] = t; }
        }
        u64 t = meanup(m); if (t < best) best = t;
    }
    if (best >= LIM) { BAD = 1; return; }
    Vn[num] = (u32)best;
}
static void walkF(int *x, int k, u32 num) {
    doF(x, k, num);
    if (k == M) return;
    u64 r = (u64)num + 1; const u64 *sz = SZ[M - k - 1];
    for (int a = k ? x[k - 1] + 1 : 0; a < D; a++) {
        if (a != BETA) { x[k] = a; walkF(x, k + 1, (u32)r); }
        r += sz[a];
    }
}
static void walkA(int *x, int k, u32 num, int has) {
    if (has) doA(x, k, num);
    if (k == M) return;
    u64 r = (u64)num + 1; const u64 *sz = SZ[M - k - 1];
    for (int a = k ? x[k - 1] + 1 : 0; a < D; a++) {
        if (!has && a > BETA) break;
        if (has || a == BETA || k + 1 < M) { x[k] = a; walkA(x, k + 1, (u32)r, has || a == BETA); }
        r += sz[a];
    }
}
static void onebox(void) {
    boxtables();
    #pragma omp parallel for schedule(dynamic, 1)
    for (int a = -1; a < D; a++) {
        int x[MAXM + 2];
        if (a < 0) doF(x, 0, 0);
        else if (a != BETA) { x[0] = a; walkF(x, 1, (u32)(1 + Q[M - 1][a])); }
    }
    if (BAD) die("a value reached 2^31 in step F");
    #pragma omp parallel for schedule(dynamic, 1)
    for (int a = 0; a <= BETA; a++) {
        int x[MAXM + 2];
        x[0] = a; walkA(x, 1, (u32)(1 + Q[M - 1][a]), a == BETA);
    }
    if (BAD) die("a value reached 2^31 in step A");
}

/* ---------------------------------------------------------------- comparison of W and phi */
static u32 *WW, *PH;
typedef struct { i64 lo, up; u64 mn; u64 cnt; } cmp_t;
static void walkC(int *x, int k, u32 num, cmp_t *c) {
    /* the same state in the frame of phi: every place moved by H (mod D) */
    int y[MAXM + 2], n = 0, first = 0;
    while (first < k && x[first] + H < D) first++;
    for (int i = first; i < k; i++) y[n++] = x[i] + H - D;
    for (int i = 0; i < first; i++) y[n++] = x[i] + H;
    i64 d = (i64)WW[num] - (i64)PH[rk(y, k)];
    if (d < c->lo) c->lo = d;
    if (d > c->up) c->up = d;
    if (WW[num] < c->mn) c->mn = WW[num];
    c->cnt++;
    if (k == M) return;
    u64 r = (u64)num + 1; const u64 *sz = SZ[M - k - 1];
    for (int a = k ? x[k - 1] + 1 : 0; a < D; a++) { x[k] = a; walkC(x, k + 1, (u32)r, c); r += sz[a]; }
}
/* test of the numbering: the walk meets the numbers 0, 1, 2, ... and rk gives them back */
static u64 walkT(int *x, int k, u64 num) {
    if (rk(x, k) != num) die("numbering: rk does not give the number of the walk");
    u64 r = num + 1;
    if (k == M) return r;
    for (int a = k ? x[k - 1] + 1 : 0; a < D; a++) {
        x[k] = a;
        if (r != num + 1 + Q[M - k - 1][a] - Q[M - k - 1][k ? x[k - 1] + 1 : 0]) die("numbering: sizes");
        r = walkT(x, k + 1, r);
    }
    return r;
}

/* ---------------------------------------------------------------- saving the potential (not part of the SPEC) */
typedef struct { u64 magic, h, a, m, s, n, nst, sweep, col, sum, wsum; } head_t;
#define MAGIC 0x3270756b63503332ULL
#define HMIX(sw, co) ((sw) * 0x9E3779B97F4A7C15ULL + (co) * 0xC2B2AE3D27D4EB4FULL)
static void sums(const u32 *p, u64 *sum, u64 *wsum) {
    u64 a = 0, b = 0;
    #pragma omp parallel for reduction(+:a, b)
    for (u64 i = 0; i < NST; i++) { a += p[i]; b += (i + 1) * (u64)p[i]; }
    *sum = a; *wsum = b;
}
static void save(const char *name, const u32 *p, int sweep, int col) {
    char tmp[4096]; snprintf(tmp, sizeof tmp, "%s.new", name);
    head_t h = { MAGIC, H, A, M, S, NN, NST, sweep, col, 0, 0 };
    sums(p, &h.sum, &h.wsum);
    h.wsum += HMIX(h.sweep, h.col);            /* so that the sweep and the column are under the check too */
    FILE *f = fopen(tmp, "wb");
    if (!f || fwrite(&h, sizeof h, 1, f) != 1 || fwrite(p, sizeof(u32), NST, f) != NST || fflush(f) || fclose(f)) {
        fprintf(stderr, "the potential could NOT be saved after sweep %d (the run goes on)\n", sweep); return;
    }
    if (rename(tmp, name)) fprintf(stderr, "the saved potential could NOT be renamed after sweep %d\n", sweep);
}
/* returns the sweep of the file, or 0 if there is no file; stops on a file that does not fit */
static int load(const char *name, u32 *p, int *col) {
    FILE *f = fopen(name, "rb"); if (!f) return 0;
    head_t h; u64 a, b;
    if (fread(&h, sizeof h, 1, f) != 1) die("saved potential: head");
    if (h.magic != MAGIC || h.h != (u64)H || h.a != (u64)A || h.m != (u64)M || h.s != (u64)S || h.n != (u64)NN
        || h.nst != NST || h.sweep < 1 || h.col >= (u64)A) die("saved potential: it is of another run");
    if (fread(p, sizeof(u32), NST, f) != NST) die("saved potential: too short");
    if (fgetc(f) != EOF) die("saved potential: too long");
    fclose(f);
    sums(p, &a, &b);
    if (a != h.sum || b + HMIX(h.sweep, h.col) != h.wsum) die("saved potential: check sums");
    for (u64 i = 0; i < NST; i++) if (p[i] >= LIM) die("saved potential: a value is too large");
    *col = (int)h.col; return (int)h.sweep;
}

static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }

int main(int argc, char **argv) {
    if (argc < 5) { fprintf(stderr, "use: prog2 H A m S [sweeps [file]]\n"); return 2; }
    const char *ck = argc > 6 ? argv[6] : NULL;
    H = atoi(argv[1]); A = atoi(argv[2]); M = atoi(argv[3]); S = atoi(argv[4]);
    int sweeps = argc > 5 ? atoi(argv[5]) : 30;
    D = H * A; S2 = S * S;
    if (H < 1 || A < 2 || M < 1 || M > MAXM || S < 1 || S2 > SS || NN % S || D > 255) die("parameters");
    constants(); tables(); numbering();
    printf("H %d A %d D %d m %d S %d n %d\n", H, A, D, M, S, NN);
    printf("VOLu %llu POl %llu POu %llu PEu %llu CARRY %llu C00 %llu CSTu %llu\n", (unsigned long long)VOLu,
           (unsigned long long)POl, (unsigned long long)POu, (unsigned long long)PEu, (unsigned long long)CARRY,
           (unsigned long long)C00, (unsigned long long)CSTu);
    { u64 sum = 0;
      for (int dc = -A; dc <= A; dc++) for (int dr = -(H - 1); dr <= H - 1; dr++) for (int s = 0; s < S2; s++)
          sum += ET[EIDX(dc, dr, s)];
      printf("sum of all E_s(dc, dr), |dc| <= A, |dr| <= H-1: %llu\n", (unsigned long long)sum);
      static const int show[4][2] = { { -2, 3 }, { 0, -1 }, { 0, 0 }, { 1, 0 } };
      for (int t = 0; t < 4; t++) {
          int dc = show[t][0], dr = show[t][1];
          if (dc < -A || dc > A || dr < -(H - 1) || dr > H - 1) continue;
          printf("E dc %d dr %d :", dc, dr);
          for (int s = 0; s < S2; s++) printf(" %u", ET[EIDX(dc, dr, s)]);
          printf("\n");
      } }
    { int x[MAXM + 2]; if (walkT(x, 0, 0) != NST) die("numbering: the walk does not meet every state once"); }
    printf("states %llu\n", (unsigned long long)NST); fflush(stdout);

    u32 *buf[3];
    for (int i = 0; i < 3; i++) {             /* zero-filled; large pages asked for (speed only) */
        size_t two = (size_t)1 << 21, len = ((size_t)NST * sizeof(u32) + two - 1) / two * two;
        buf[i] = aligned_alloc(two, len);
        if (!buf[i]) die("memory for the states");
#ifdef MADV_HUGEPAGE
        madvise(buf[i], len, MADV_HUGEPAGE);
#endif
        memset(buf[i], 0, len);
    }
    CF = malloc((size_t)D * D * SS * sizeof(u32)); CD = malloc((size_t)D * SS * sizeof(u32));
    int ip = 0, col = 0, done = 0;             /* buf[ip] is phi */
    if (ck) {
        done = load(ck, buf[0], &col);
        if (done) { printf("taken up after sweep %d from the saved potential\n", done); fflush(stdout); }
    }
    for (int t = done + 1; t <= sweeps; t++) {
        double t0 = now();
        col = (col + A - 1) % A;               /* the column played: places col*H .. col*H + H - 1 */
        int src = ip;
        for (int r = H - 1; r >= 0; r--) {
            int dst = (src == ip) ? (ip + 1) % 3 : 3 - ip - src;
            ROW = r; BETA = col * H + r; GAMMA = (BETA + H) % D;
            Vp = buf[src]; Vn = buf[dst];
            onebox();
            src = dst;
        }
        WW = buf[src]; PH = buf[ip];
        i64 lo = INT64_MAX, up = INT64_MIN; u64 mn = ~(u64)0, cnt = 0;
        #pragma omp parallel for schedule(dynamic, 1)
        for (int a = -1; a < D; a++) {
            int x[MAXM + 2]; cmp_t c = { INT64_MAX, INT64_MIN, ~(u64)0, 0 };
            if (a < 0) { i64 d = (i64)WW[0] - (i64)PH[0]; c.lo = c.up = d; c.mn = WW[0]; c.cnt = 1; }
            else {
                x[0] = a; walkC(x, 1, (u32)(1 + Q[M - 1][a]), &c);
            }
            #pragma omp critical
            { if (c.lo < lo) lo = c.lo; if (c.up > up) up = c.up; if (c.mn < mn) mn = c.mn; cnt += c.cnt; }
        }
        if (cnt != NST) die("the comparison did not meet every state once");
        if (up < 0) die("negative rise");
        u64 cs = 0;
        #pragma omp parallel for reduction(+:cs)
        for (u64 i = 0; i < NST; i++) { WW[i] -= (u32)mn; cs += WW[i]; }
        /* bound = up * 325 / (H * 46 * 2^26), rounded up to 10 decimals */
        u128 num = (u128)(u64)up * 325 * 10000000000ULL, den = (u128)H * 46 * ((u64)1 << 26);
        u64 bd = (u64)((num + den - 1) / den);
        printf("sweep %d %lld %lld %llu %llu     bound %llu.%010llu\n", t, (long long)lo, (long long)up,
               (unsigned long long)mn, (unsigned long long)cs, (unsigned long long)(bd / 10000000000ULL),
               (unsigned long long)(bd % 10000000000ULL));
        fflush(stdout);
        fprintf(stderr, "sweep %d: %.1f s\n", t, now() - t0);
        ip = src;
        if (ck) save(ck, buf[ip], t, col);
    }
    return 0;
}
