// cert113a_fast.c: program 1 for SPEC.md (box rule of Y. Y. Yang with the look; planar matching, upper bound).
// Manan Gupta, December 2026. Computer-assisted, not peer reviewed. See README.md.
// All integers. The step code works on blocks: the S * S sub-boxes of a pair of ages are one block of 16 numbers
// of 32 bits, and the minima over the partners and the sums over the sub-boxes are done on whole blocks (GCC
// vector types; one vector of 16 with AVX-512, two of 8 with AVX2; without either a plain step code is used,
// which prints the same integers and is about 3.5 times slower).
// One point where this program asks more than SPEC.md: block arithmetic needs cost + value < 2^31, so every
// table entry and every value is tested to be below 2^30 (SPEC.md asks for 2^31); a run that fails the test
// stops and is void.
//
// build:  gcc -O3 -march=native -fopenmp -o cert113a_fast cert113a_fast.c -lm
//         (the step code in use is printed on the error stream; other flags give the same integers)
// usage:  cert113a_fast H A M S SWEEPS [tables | FILE]
//         prints the constants, some table entries (all of them with the word "tables"), then one line
//         "sweep t lo up mn cs" per sweep, as SPEC.md section 7. With a FILE name the potential is written
//         there after every sweep, and a run that finds the file goes on after its sweep (not part of the
//         arithmetic: the file is checked by its parameters and its check sum when it is read).

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <omp.h>
typedef uint64_t u64; typedef int64_t i64; typedef uint32_t u32; typedef unsigned __int128 u128;
#define MAXD 132
#define MAXM 9
#define MAXSB 16
#define NG 384                                     // grid cells per box side for the tables
#define BIG ((i64)1 << 50)                         // "no option"; small enough that a sum of 16 of them fits in 64 bits
static int H, A, S, SB, D, M, NR;
static i64 VOLu, POl, POu, PEu, CARRY, C00, CSTu;
static int32_t *ES;                                 // ES[((dc+A)*NR + dr+H-1)*SB + s] = E_s(dc, dr)
static int32_t *costS;                              // costS[(x*(D+1)+y)*SB + s] = c_s(x -> y; r) for the row r in hand
static u64 bin[MAXD + 2][MAXM + 3], off[MAXM + 2], N;
static int32_t *nxt, *cur;
#define CS(x, y) (costS + ((size_t)(x) * (D + 1) + (y)) * 16)

// ---------------------------------------------------------------- constants (SPEC section 4)
static void constants(void) {
    // exp(-x), x = 92/325, between lower and upper partial sums, fixed point 2^100
    const u128 ONE = (u128)1 << 100; u128 tlo = ONE, thi = ONE, slo, shi;     // term j between tlo and thi
    // s_even (ends with a + term) >= exp(-x) >= s_odd (ends with a - term)
    u128 pos_lo = ONE, pos_hi = ONE, neg_lo = 0, neg_hi = 0;
    for (int j = 1; j <= 40; j++) { tlo = tlo * 92 / ((u128)325 * j); thi = (thi * 92 + (u128)325 * j - 1) / ((u128)325 * j);
        if (j & 1) { neg_lo += tlo; neg_hi += thi; } else { pos_lo += tlo; pos_hi += thi; } }
    // after j = 40 (even): the sum of all terms up to 40 is an upper bound; dropping the last + term gives a lower bound
    shi = pos_hi - neg_lo;                           // >= exp(-x)
    slo = (pos_lo - tlo) - neg_hi;                   // partial sum up to j = 39, terms rounded against us: <= exp(-x)
    u128 plo = (ONE - shi) >> 1, phi_ = (ONE - slo + 1) >> 1;                 // p between plo and phi_ (times 2^100)
    u64 a = (u64)(plo >> 68), b = (u64)(phi_ >> 68);
    if (a != b) { puts("constants: bracket of p too wide"); exit(4); }
    POl = (i64)a; POu = POl + 1; PEu = ((i64)1 << 32) - POl;
    VOLu = (i64)((((u128)46 << 32) + 324) / 325);
    CARRY = (i64)((((u128)2 << 26) + 4) / 5);
}
// ---------------------------------------------------------------- tables (SPEC section 5)
static u32 *TT; static int KX, KY;                 // TT[kx*(KY+1) + ky] = T(kx, ky)
static u32 Tval(u64 kx, u64 ky) {
    u128 I = (u128)(26 * kx) * (26 * kx) + (u128)(23 * ky) * (23 * ky), num = I << 52; u128 c = (u128)65 * NG;
    u64 t = (u64)(sqrtl((long double)(u64)I) * 67108864.0L / (65.0L * NG));    // first guess only
    while (t > 0 && (c * (t - 1)) * (c * (t - 1)) >= num) t--;
    while ((c * t) * (c * t) < num) t++;
    return (u32)t;
}
static void wdist(int L, int offc, int sub, u64 *w, int *k0, int *len) {       // weights of k = offc*NG + f - (sub*L + a)
    int lo = offc * NG - (sub * L + L), hi = offc * NG + NG - sub * L; *k0 = lo; *len = hi - lo + 1; memset(w, 0, sizeof(u64) * (*len));
    for (int a = 0; a <= L; a++) for (int f = 0; f <= NG; f++) w[offc * NG + f - (sub * L + a) - lo] += (u64)((a == 0 || a == L) ? 1 : 2) * ((f == 0 || f == NG) ? 1 : 2);
}
static i64 Eval(int Ssub, int dc, int dr, int i, int j) {
    int L = NG / Ssub, kx0, lx, ky0, ly; static _Thread_local u64 wx[2 * NG + 2], wy[2 * NG + 2];
    wdist(L, dc, i, wx, &kx0, &lx); wdist(L, dr, j, wy, &ky0, &ly);
    u128 tot = 0;
    for (int a = 0; a < lx; a++) { if (!wx[a]) continue; u64 in = 0; const u32 *row = TT + (size_t)abs(kx0 + a) * (KY + 1);
        for (int b = 0; b < ly; b++) in += wy[b] * row[abs(ky0 + b)];
        tot += (u128)wx[a] * in; }
    u128 den = (u128)(2 * L) * (2 * L) * (2 * NG) * (2 * NG);
    return (i64)((tot + den - 1) / den);
}
static void tables(void) {
    KX = (A + 1) * NG; KY = H * NG; TT = malloc(sizeof(u32) * (size_t)(KX + 1) * (KY + 1)); if (!TT) { puts("memory"); exit(3); }
    #pragma omp parallel for schedule(dynamic, 8)
    for (int kx = 0; kx <= KX; kx++) for (int ky = 0; ky <= KY; ky++) TT[(size_t)kx * (KY + 1) + ky] = Tval(kx, ky);
    NR = 2 * H - 1; ES = malloc(sizeof(int32_t) * (2 * A + 1) * NR * SB);
    #pragma omp parallel for schedule(dynamic, 1)
    for (int dc = -A; dc <= A; dc++) for (int dr = -(H - 1); dr <= H - 1; dr++) for (int i = 0; i < S; i++) for (int j = 0; j < S; j++)
        ES[((size_t)(dc + A) * NR + (dr + H - 1)) * SB + i * S + j] = (int32_t)Eval(S, dc, dr, i, j);
    for (size_t i = 0; i < (size_t)(2 * A + 1) * NR * SB; i++) if (ES[i] < 0 || ES[i] > 1073741823) { puts("table entry too large"); exit(4); }
    C00 = Eval(1, 0, 0, 0, 0);
    // CSTu = ceil( C00 * (VOLu - POl) / 2^33 )
    CSTu = (i64)(((u128)C00 * (u128)(VOLu - POl) + (((u128)1 << 33) - 1)) >> 33);
}
static const int32_t *Ep(int r, int x, int y) { long B = r + (long)H * A, X = B - x, Y = B - y; int dc = (int)(Y / H - X / H), dr = (int)(Y % H - X % H);
    return ES + ((size_t)(dc + A) * NR + (dr + H - 1)) * SB; }
// ---------------------------------------------------------------- states
static u64 rnk(const int *g, int k) { u64 r = off[k]; for (int i = 0; i < k; i++) r += bin[g[i] - 1][i + 1]; return r; }
static void unrank(u64 r, int k, int *g) { for (int i = k; i >= 1; i--) { int x = i - 1; while (bin[x + 1][i] <= r) x++; g[i - 1] = x + 1; r -= bin[x][i]; } }
static int next(int *g, int k) { for (int i = 0; i < k; i++) { int lim = (i + 1 < k) ? g[i + 1] : D + 1; if (g[i] + 1 < lim) { g[i]++; for (int j = 0; j < i; j++) g[j] = j + 1; return 1; } } return 0; }
// ---------------------------------------------------------------- step F (SPEC section 6)
#if defined(__AVX512F__) && !defined(NO512)
#define NV 1
#define LANES 16
#define PATH "one vector of 16 per block (AVX-512)"
#elif defined(__AVX2__) && !defined(NOVEC)
#define NV 2
#define LANES 8
#define PATH "two vectors of 8 per block (AVX2)"
#endif
#ifdef NV
#define NONE 2147483647
// A block is the 16 places of the sub-boxes of one pair of ages (SB of them in use), in NV vectors.
typedef int32_t vi __attribute__((vector_size(4 * LANES), aligned(4 * LANES)));
typedef struct { vi v[NV]; } blk;
static vi usedv[NV];                                // -1 for the SB sub-boxes in use, 0 for the padding
static int32_t used[16];
static inline blk ldadd(const int32_t *p, int32_t a) { blk b; for (int q = 0; q < NV; q++) b.v[q] = *(const vi *)(p + q * LANES) + a; return b; }
static inline blk bnone(void) { blk b; for (int q = 0; q < NV; q++) b.v[q] = (vi){0} + NONE; return b; }
static inline blk bmin(blk a, blk b) { for (int q = 0; q < NV; q++) { vi k = a.v[q] < b.v[q]; a.v[q] = (a.v[q] & k) | (b.v[q] & ~k); } return a; }
// Sum of the places in use, exact: every place holds a number in [0, 2^31), so place i + place i+8 fits in 32
// bits without sign; the eight sums are then added in 64 bits.
typedef uint32_t u8v __attribute__((vector_size(32)));
typedef uint32_t u4v __attribute__((vector_size(16)));
typedef uint64_t u4l __attribute__((vector_size(32)));
static inline i64 bsum(blk m) {
#if NV == 1
    typedef uint32_t u16v __attribute__((vector_size(64)));
    u16v x = (u16v)(m.v[0] & usedv[0]);
    u8v y = __builtin_shufflevector(x, x, 0, 1, 2, 3, 4, 5, 6, 7) + __builtin_shufflevector(x, x, 8, 9, 10, 11, 12, 13, 14, 15);
#else
    u8v y = (u8v)(m.v[0] & usedv[0]) + (u8v)(m.v[1] & usedv[1]);
#endif
    u4l w = __builtin_convertvector(__builtin_shufflevector(y, y, 0, 1, 2, 3), u4l) + __builtin_convertvector(__builtin_shufflevector(y, y, 4, 5, 6, 7), u4l);
    return (i64)(w[0] + w[1] + w[2] + w[3]);
}
// The mean over the sub-boxes, rounded up, is taken once for the least SUM: rounding up is monotone, so the least
// of the rounded means is the rounded mean of the least sum.
static inline i64 meanup(i64 a) { switch (SB) { case 1: return a; case 4: return (a + 3) / 4; case 9: return (a + 8) / 9; case 16: return (a + 15) / 16; default: return (a + SB - 1) / SB; } }
static i64 stepF(const int *g, int k) {
    u64 P[4][MAXM + 1];
    for (int t = 0; t < 4; t++) { P[t][0] = 0; for (int i = 0; i < k; i++) { int q = i + 1 + t - 2; P[t][i + 1] = P[t][i] + (q >= 1 ? bin[g[i]][q] : 0); } }
    int32_t VA[MAXM][MAXM], VB[MAXM][MAXM], VC[MAXM];
    for (int i = 0; i < k; i++) { VC[i] = nxt[off[k - 1] + P[2][i] + (P[1][k] - P[1][i + 1])];                              // (G - {i}) + 1
        for (int j = i + 1; j < k; j++) { VA[i][j] = VA[j][i] = nxt[off[k - 2] + P[2][i] + (P[1][j] - P[1][i + 1]) + (P[0][k] - P[0][j + 1])];   // (G - {i, j}) + 1
            VB[i][j] = VB[j][i] = nxt[off[k - 1] + P[3][i] + (P[2][j] - P[2][i + 1]) + (P[1][k] - P[1][j + 1])]; } }           // the same with age 1 added
    i64 b0 = nxt[off[k] + P[2][k]], b1 = BIG;                                                                              // F1
    if (k < M) b1 = nxt[off[k + 1] + P[3][k]];                                                                             // F3
    i64 s0 = BIG, s1 = BIG;                                                                                                // least sums over the sub-boxes
    const int32_t *rowp[MAXM]; for (int i = 0; i < k; i++) rowp[i] = costS + (size_t)g[i] * (D + 1) * 16;
    for (int i = 0; i < k; i++) {                                                                                          // F2 and F5
        const int32_t *row = rowp[i]; blk m1 = ldadd(row, VC[i]);                                                          // partner: the left point, c_s(g_i -> 0)
        if (k >= 2) { blk m0 = bnone();
            for (int j = 0; j < k; j++) if (j != i) { const int32_t *c = row + ((size_t)g[j] << 4); m0 = bmin(m0, ldadd(c, VA[i][j])); m1 = bmin(m1, ldadd(c, VB[i][j])); }
            i64 v = bsum(m0); if (v < s0) s0 = v; }
        { i64 v = bsum(m1); if (v < s1) s1 = v; } }
    if (k >= 1) { blk m1 = bnone(); for (int i = 0; i < k; i++) m1 = bmin(m1, ldadd(costS + ((size_t)g[i] << 4), VC[i]));         // F4: c_s(0 -> q)
        i64 v = bsum(m1); if (v < s1) s1 = v; }
    if (s0 < BIG) { i64 v = meanup(s0); if (v < b0) b0 = v; }
    if (s1 < BIG) { i64 v = meanup(s1); if (v < b1) b1 = v; }
    u64 z = (u64)PEu * (u64)b0 + (u64)POu * (u64)b1;
    return (i64)((z + 0xFFFFFFFFULL) >> 32) + CSTu;
}
// ---------------------------------------------------------------- step A
static i64 stepA(const int *g, int k) {
    i64 best; int32_t base[MAXM]; int o[MAXM + 1], land = D - H, hit = -1;
    for (int i = 0; i < k - 1; i++) { int q = 0; for (int j = 0; j < k - 1; j++) if (j != i) o[q++] = g[j]; base[i] = cur[rnk(o, q)]; if (g[i] == land) hit = i; }
    if (hit >= 0) best = CARRY + C00 + base[hit];                                                                          // A1
    else { int q = 0, put = 0; for (int j = 0; j < k - 1; j++) { if (!put && g[j] > land) { o[q++] = land; put = 1; } o[q++] = g[j]; } if (!put) o[q++] = land;
        best = CARRY + cur[rnk(o, q)]; }
    if (k >= 2) { blk m = bnone(); for (int i = 0; i < k - 1; i++) m = bmin(m, ldadd(CS(D, g[i]), base[i]));               // A2
        i64 v = meanup(bsum(m)); if (v < best) best = v; }
    return best;
}
#else
#define PATH "plain (no AVX2 on this build: the plain step code, about 3.5 times slower)"
static int32_t used[16];
static inline i64 meanup(i64 sum) { return (sum + SB - 1) / SB; }
// ---------------------------------------------------------------- step F (SPEC section 6)
static i64 stepF(const int *g, int k) {
    u64 P[4][MAXM + 1];
    for (int t = 0; t < 4; t++) { P[t][0] = 0; for (int i = 0; i < k; i++) { int q = i + 1 + t - 2; P[t][i + 1] = P[t][i] + (q >= 1 ? bin[g[i]][q] : 0); } }
    i64 VA[MAXM][MAXM], VB[MAXM][MAXM], VC[MAXM];
    for (int i = 0; i < k; i++) { VC[i] = nxt[off[k - 1] + P[2][i] + (P[1][k] - P[1][i + 1])];                              // (G - {i}) + 1
        for (int j = i + 1; j < k; j++) { VA[i][j] = VA[j][i] = nxt[off[k - 2] + P[2][i] + (P[1][j] - P[1][i + 1]) + (P[0][k] - P[0][j + 1])];   // (G - {i, j}) + 1
            VB[i][j] = VB[j][i] = nxt[off[k - 1] + P[3][i] + (P[2][j] - P[2][i + 1]) + (P[1][k] - P[1][j + 1])]; } }           // the same with age 1 added
    i64 b0 = nxt[off[k] + P[2][k]], b1 = BIG;                                                                              // F1
    if (k < M) b1 = nxt[off[k + 1] + P[3][k]];                                                                             // F3
    for (int i = 0; i < k; i++) { i64 a0 = 0, a1 = 0;                                                                      // F2 and F5
        for (int s = 0; s < SB; s++) { i64 m0 = BIG, m1 = CS(g[i], 0)[s] + VC[i];
            for (int j = 0; j < k; j++) if (j != i) { i64 c = CS(g[i], g[j])[s], v = c + VA[i][j]; if (v < m0) m0 = v; v = c + VB[i][j]; if (v < m1) m1 = v; }
            a0 += m0; a1 += m1; }
        if (k >= 2) { i64 v = meanup(a0); if (v < b0) b0 = v; }
        { i64 v = meanup(a1); if (v < b1) b1 = v; } }
    if (k >= 1) { i64 a = 0; for (int s = 0; s < SB; s++) { i64 m1 = BIG; for (int i = 0; i < k; i++) { i64 v = CS(0, g[i])[s] + VC[i]; if (v < m1) m1 = v; } a += m1; }      // F4
        i64 v = meanup(a); if (v < b1) b1 = v; }
    u64 z = (u64)PEu * (u64)b0 + (u64)POu * (u64)b1;
    return (i64)((z + 0xFFFFFFFFULL) >> 32) + CSTu;
}
// ---------------------------------------------------------------- step A
static i64 stepA(const int *g, int k) {
    i64 best, base[MAXM]; int o[MAXM + 1], land = D - H, hit = -1;
    for (int i = 0; i < k - 1; i++) { int q = 0; for (int j = 0; j < k - 1; j++) if (j != i) o[q++] = g[j]; base[i] = cur[rnk(o, q)]; if (g[i] == land) hit = i; }
    if (hit >= 0) best = CARRY + C00 + base[hit];                                                                          // A1
    else { int q = 0, put = 0; for (int j = 0; j < k - 1; j++) { if (!put && g[j] > land) { o[q++] = land; put = 1; } o[q++] = g[j]; } if (!put) o[q++] = land;
        best = CARRY + cur[rnk(o, q)]; }
    if (k >= 2) { i64 a = 0; for (int s = 0; s < SB; s++) { i64 m = BIG; for (int i = 0; i < k - 1; i++) { i64 v = CS(D, g[i])[s] + base[i]; if (v < m) m = v; } a += m; }    // A2
        i64 v = meanup(a); if (v < best) best = v; }
    return best;
}
#endif
static int ovf = 0;                                 // set if any value does not fit in 30 bits: the run is then void
static void part(int k, u64 a, u64 b) {
    const u64 CH = 1 << 14; long nch = (long)((b - a + CH - 1) / CH);
    #pragma omp parallel for schedule(dynamic, 4)
    for (long c = 0; c < nch; c++) { u64 r0 = a + (u64)c * CH, r1 = r0 + CH; if (r1 > b) r1 = b; int g[MAXM + 1]; if (k) unrank(r0, k, g);
        for (u64 r = r0; r < r1; r++) { i64 v = (k && g[k - 1] == D) ? stepA(g, k) : stepF(g, k); if (v < 0 || v > 1073741823) {
                #pragma omp atomic write
                ovf = 1;
            }
            cur[off[k] + r] = (int32_t)v; if (k) next(g, k); } }
}
static void onebox(int r) {
    for (int x = 0; x <= D; x++) for (int y = 0; y <= D; y++) { memset(CS(x, y), 0, sizeof(int32_t) * 16); memcpy(CS(x, y), Ep(r, x, y), sizeof(int32_t) * SB); }
    for (int k = 0; k <= M; k++) { u64 cut = k ? bin[D - 1][k] : 1; part(k, 0, cut); if (k) part(k, cut, bin[D][k]); }     // states without age D come first in the numbering
}
// ---------------------------------------------------------------- checkpoint (not part of the arithmetic)
#define CKMARK 0x3131336131636b31ULL
static int ck_write(const char *fn, int t, u64 cs, const int32_t *phi) {
    char tmp[4096]; snprintf(tmp, sizeof tmp, "%s.tmp", fn); FILE *f = fopen(tmp, "wb"); if (!f) return 0;
    u64 hd[9] = { CKMARK, (u64)H, (u64)A, (u64)M, (u64)S, (u64)NG, N, (u64)t, cs };
    int ok = fwrite(hd, 8, 9, f) == 9; const u64 CHK = (u64)1 << 24;
    for (u64 i = 0; ok && i < N; i += CHK) { u64 n = N - i < CHK ? N - i : CHK; ok = fwrite(phi + i, 4, n, f) == n; }
    if (fflush(f)) ok = 0;
    if (fclose(f)) ok = 0;
    if (ok && rename(tmp, fn)) ok = 0;
    return ok;
}
static int ck_read(const char *fn, int *t, int32_t *phi) {          // 0: no file; 1: read and checked; stops on a bad file
    FILE *f = fopen(fn, "rb"); if (!f) return 0; u64 hd[9];
    if (fread(hd, 8, 9, f) != 9 || hd[0] != CKMARK || hd[1] != (u64)H || hd[2] != (u64)A || hd[3] != (u64)M || hd[4] != (u64)S || hd[5] != (u64)NG || hd[6] != N) { puts("checkpoint: other parameters or damaged head"); exit(6); }
    const u64 CHK = (u64)1 << 24;
    for (u64 i = 0; i < N; i += CHK) { u64 n = N - i < CHK ? N - i : CHK; if (fread(phi + i, 4, n, f) != n) { puts("checkpoint: too short"); exit(6); } }
    if (fgetc(f) != EOF) { puts("checkpoint: too long"); exit(6); }
    fclose(f); u64 cs = 0; int neg = 0;
    for (u64 i = 0; i < N; i++) { cs += (u64)phi[i]; if (phi[i] < 0 || phi[i] > 1073741823) neg = 1; }
    if (cs != hd[8] || neg) { puts("checkpoint: check sum wrong or a value outside [0, 2^30)"); exit(6); }
    *t = (int)hd[7]; printf("checkpoint read: phi after sweep %d, check sum %llu\n", *t, (unsigned long long)cs); return 1;
}
int main(int argc, char **argv) {
    if (argc < 6) { fprintf(stderr, "usage: cert113a_fast H A M S SWEEPS [tables | FILE]\n"); return 2; }
    H = atoi(argv[1]); A = atoi(argv[2]); M = atoi(argv[3]); S = atoi(argv[4]); int sweeps = atoi(argv[5]); int all = argc > 6 && !strcmp(argv[6], "tables"); const char *ckfn = argc > 6 && !all ? argv[6] : NULL;
    SB = S * S; D = H * A;
    for (int s = 0; s < 16; s++) used[s] = s < S * S ? -1 : 0;
#ifdef NV
    memcpy(usedv, used, sizeof used);
#endif
    if (H < 2 || A < 2 || M < 1 || M > MAXM || D > MAXD - 1 || S < 1 || SB > MAXSB || NG % S) { fprintf(stderr, "parameters out of range\n"); return 2; }
    double t0 = omp_get_wtime();
    constants(); tables();
    printf("H %d A %d D %d m %d S %d n %d\n", H, A, D, M, S, NG);
    fprintf(stderr, "step code: %s\n", PATH);
    printf("VOLu %lld POl %lld POu %lld PEu %lld CARRY %lld C00 %lld CSTu %lld\n", (long long)VOLu, (long long)POl, (long long)POu, (long long)PEu, (long long)CARRY, (long long)C00, (long long)CSTu);
    { u64 sum = 0; for (size_t i = 0; i < (size_t)(2 * A + 1) * NR * SB; i++) sum += (u64)ES[i]; printf("sum of all E_s(dc, dr), |dc| <= A, |dr| <= H-1: %llu\n", (unsigned long long)sum); }
    for (int dc = -A; dc <= A; dc++) for (int dr = -(H - 1); dr <= H - 1; dr++) { if (!all && !((dc == 0 && dr == 0) || (dc == 1 && dr == 0) || (dc == 0 && dr == -1) || (dc == -2 && dr == 3))) continue;
        printf("E dc %d dr %d :", dc, dr); for (int s = 0; s < SB; s++) printf(" %d", ES[((size_t)(dc + A) * NR + (dr + H - 1)) * SB + s]); printf("\n"); }
    free(TT);
    for (int n = 0; n <= MAXD + 1; n++) for (int k = 0; k <= MAXM + 2; k++) bin[n][k] = k == 0 ? 1 : (n == 0 ? 0 : bin[n - 1][k] + bin[n - 1][k - 1]);
    off[0] = 0; for (int k = 0; k <= M; k++) off[k + 1] = off[k] + bin[D][k]; N = off[M + 1];
    int32_t *phi = calloc(N, 4), *w1 = malloc(4 * N), *w2 = malloc(4 * N); costS = aligned_alloc(64, sizeof(int32_t) * (size_t)(D + 1) * (D + 1) * 16);
    if (!phi || !w1 || !w2 || !costS) { puts("memory"); return 3; }
    printf("states %llu, tables %.0f s\n", (unsigned long long)N, omp_get_wtime() - t0); fflush(stdout);
    int tdone = 0; if (ckfn) ck_read(ckfn, &tdone, phi); fflush(stdout);
    for (int t = tdone + 1; t <= sweeps; t++) { nxt = phi; int32_t *a = w1, *b = w2;
        for (int r = H - 1; r >= 0; r--) { cur = a; onebox(r); nxt = cur; a = b; b = cur; }
        if (ovf) { puts("a value does not fit in 30 bits: run void"); return 5; }
        i64 lo = BIG, up = -BIG, mn = BIG, mx = 0;                       // nxt = W = T(phi)
        #pragma omp parallel for reduction(min:lo) reduction(max:up) reduction(min:mn) reduction(max:mx)
        for (u64 i = 0; i < N; i++) { i64 d = (i64)nxt[i] - (i64)phi[i]; if (d < lo) lo = d; if (d > up) up = d; if (nxt[i] < mn) mn = nxt[i]; if (nxt[i] > mx) mx = nxt[i]; }
        u64 cs = 0; int32_t *W = nxt, *fr = phi;
        #pragma omp parallel for reduction(+:cs)
        for (u64 i = 0; i < N; i++) { W[i] -= (int32_t)mn; cs += (u64)W[i]; }
        phi = W; w1 = a; w2 = fr;                                        // a is the other work array, the old phi becomes a work array
        // the bound up * 325 / (H * 46 * 2^26), printed with 10 decimals rounded up, by integer arithmetic
        u128 num = (u128)up * 325 * 10000000000ULL, den = (u128)H * 46 * ((u128)1 << 26); u64 dec = (u64)((num + den - 1) / den);
        printf("sweep %d %lld %lld %lld %llu     bound %llu.%010llu  largest W %lld  %.0f s\n", t, (long long)lo, (long long)up, (long long)mn, (unsigned long long)cs,
               (unsigned long long)(dec / 10000000000ULL), (unsigned long long)(dec % 10000000000ULL), (long long)mx, omp_get_wtime() - t0); fflush(stdout);
        if (ckfn && !ck_write(ckfn, t, cs, phi)) { puts("checkpoint not written"); fflush(stdout); } }
    return 0;
}
