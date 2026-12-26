/* Exhaustive row-by-row search for m x n 0/1 grids with exactly T ones, no 3x3 of ones, every row >= rmin, every column >= cmin.
   Own implementation. The idea (rows in non-increasing weight, canonical removal of a least-weight row) follows McKay's canonical
   augmentation as used for this problem by J. Amaro (github.com/joaoamaro70/zarankiewicz); no code of theirs is used.

   COMPLETENESS (written argument). In a grid X with k rows let the removable row be one of least weight whose key is largest among
   the least-weight rows; the key only depends on X up to row/column order. Removing it repeatedly gives prefixes X_k. A child M+r is
   kept iff r has least weight and a largest key (ties are all kept), so by induction some copy of every X_k is visited, as long as
     - r is tried up to exchanging identical columns of M (only patterns 1..10..0 inside a class of identical columns), and
     - every pruning rule below is a necessary condition for a valid final grid.
   No nauty: exact duplicates are removed only on the first S levels, by an explicit canonical form.
   PRUNING, s = rows still to come, y_c = ones still to come in column c, lo_c <= y_c <= hi_c, sum y_c = R:
     pairs a,b of old rows: sum over common columns of y_c <= 2s (a new row meets two old rows in at most 2 common columns)
     one old row a: sum over its columns of C(y_c,2) <= s(s-1);   new rows only: sum C(y_c,3) <= 2C(s,3);
     and sums of these with weights (function bound()).
   prof=1 (14x20, T=134 only): column counts restricted to the six cases not already certified:
     {6,7,8} with at most four 8s, or one 9 with no 8. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <immintrin.h>
#ifdef PIN
#include <windows.h>
#endif
typedef uint32_t u32; typedef uint64_t u64;
#ifndef MM
#define MM 16                                                            /* most lines that can be placed; also the record size of the shape files */
#endif
#define NN 24
static int m, n, T, rmin, cmin, prof, S;
static u32 *all; static int allw[NN + 2];               /* all masks by weight, heavy first: weight w is all[allw[w]..allw[w-1]) */
static u64 G1[NN + 1][NN + 1], G2[NN + 1], H1[MM + 1];
/* experiments, chosen at compile time. SKIP: from this many rows on, only the cheap column limits are tested (dropping rules is always safe).
   SUPPLY: the rows that still fit must be able to give every column what it still needs, and there must be enough of them. */
#ifndef SKIP
#define SKIP 99
#endif
#ifndef SUPPLY
#define SUPPLY 0
#endif
/* KEY: first criterion for the removable row (any rule that ignores row/column order is valid). 0 hash only; 1 most / 2 least sum of squared overlaps;
   3 most / 4 least ones in heavy columns; 5 most / 6 least sum of cubed overlaps */
#ifndef KEY
#define KEY 0
#endif
/* LAZY: decide from running sums whether r can be the removable row before the grid is copied. Same rule, same answer as extend(). */
#ifndef LAZY
#define LAZY 0
#endif
/* HEAD: the s2 rows still to come have R2 ones and at most w each, so at least q of them have >= low2 = ceil(R2/s2) ones. The list is sorted heavy first:
   shorten its heavy part first and stop if fewer than q/2 rows are left there (a row can be used at most twice). NOSUB: drop overlap sets inside another one. */
#ifndef HEAD
#define HEAD 0
#endif
#ifndef NOSUB
#define NOSUB 0
#endif
/* LATE (needs HEAD): the light part of a list is only shortened when the first row has been accepted; until then only the heavy part exists. */
#ifndef LATE
#define LATE 0
#endif
typedef struct { const u32 *src; int len; const u32 *I; int p; u32 must, full; } Rest;  /* what is still to be shortened */
static double tsum; static u64 Tc[MM + 1], Tk[MM + 1]; static u64 cnt[MM + 1], kept[MM + 1], ngrid; static FILE *out;
static int shuf[256][8] __attribute__((aligned(32)));
typedef struct { int k, e; u32 r[MM]; int w[MM], cur[NN]; u32 t[MM][MM]; } Node;
static u32 *Lbuf[MM + 1];
static double now(void) { struct timespec a; clock_gettime(CLOCK_MONOTONIC, &a); return a.tv_sec + 1e-9 * a.tv_nsec; }
static u64 rs = 88172645463325252ull; static u64 rn(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs * 2685821657736338717ull; }
static u64 mix(u64 x) { x ^= x >> 31; x *= 0x9E3779B97F4A7C15ull; x ^= x >> 29; x *= 0xBF58476D1CE4E5B9ull; return x ^ (x >> 32); }
#define pc __builtin_popcount

static int filter(const u32 *a, int len, const u32 *I, int q, u32 must, u32 full, u32 *o) {
    int j = 0, i = 0; __m256i one = _mm256_set1_epi32(-1), M = _mm256_set1_epi32(must), F = _mm256_set1_epi32(full), z = _mm256_setzero_si256();
    for (; i + 8 <= len; i += 8) {
        __m256i x = _mm256_loadu_si256((const __m256i *)(a + i)), acc = _mm256_or_si256(_mm256_and_si256(x, F), _mm256_andnot_si256(x, M));
        for (int b = 0; b < q; b++) {
            __m256i v = _mm256_and_si256(x, _mm256_set1_epi32(I[b])); v = _mm256_and_si256(v, _mm256_add_epi32(v, one));
            acc = _mm256_or_si256(acc, _mm256_and_si256(v, _mm256_add_epi32(v, one)));
        }
        int k = _mm256_movemask_ps(_mm256_castsi256_ps(_mm256_cmpeq_epi32(acc, z)));
        _mm256_storeu_si256((__m256i *)(o + j), _mm256_permutevar8x32_epi32(x, _mm256_load_si256((const __m256i *)shuf[k]))); j += pc(k);
    }
    for (; i < len; i++) {
        u32 x = a[i], acc = (x & full) | (~x & must);
        for (int b = 0; b < q; b++) { u32 v = x & I[b]; v &= v - 1; acc |= v & (v - 1); }
        if (!acc) o[j++] = x;
    }
    return j;
}

/* limits for the ones still to come; returns 0 if the node is dead */
static int limits(const Node *N, int *lo, int *hi, u32 *must, u32 *full) {
    int s = m - N->k, R = T - N->e, sl = 0, sh = 0, n8 = 0, n9 = 0, n7 = 0; *must = *full = 0;
    if (prof) { for (int c = 0; c < n; c++) { int x = N->cur[c]; n7 += x >= 7; n8 += x >= 8; n9 += x >= 9; if (x > 9) return 0; } if (n8 > 4 || n9 > 1 || (n9 && n8 > 1) || n7 > 14) return 0; }
    for (int c = 0; c < n; c++) {
        int x = N->cur[c], cap = m;
        if (prof) { if (n9) cap = x == 9 ? 9 : 7; else if (n8 >= 4) cap = x >= 8 ? 8 : 7; else if (n8 >= 2) cap = 8; else if (n8 == 1) cap = x == 8 ? 9 : 8; else cap = 9; if (n7 >= 14 && x < 7) cap = 6; }
        lo[c] = x < cmin ? cmin - x : 0; hi[c] = cap - x < s ? cap - x : s; if (lo[c] > hi[c]) return 0;
        sl += lo[c]; sh += hi[c]; if (lo[c] == s && s) *must |= 1u << c; if (!hi[c]) *full |= 1u << c;
    }
    return sl <= R && R <= sh;
}
/* smallest possible sum over columns of A*C(cur,2)*y + B*cur*C(y,2) + C*C(y,3), against the largest allowed value */
static int bound(const Node *N, const int *lo, const int *hi, long cap21, int A, int B, int C) {
    int s = m - N->k, R = T - N->e, y[NN], d[NN]; long tot = 0, cap = A * cap21 + (long)B * N->k * s * (s - 1) + (long)C * s * (s - 1) * (s - 2) / 3;
    for (int c = 0; c < n; c++) { int x = N->cur[c]; y[c] = lo[c]; R -= lo[c]; tot += (long)A * x * (x - 1) / 2 * y[c] + (long)B * x * y[c] * (y[c] - 1) / 2 + (long)C * y[c] * (y[c] - 1) * (y[c] - 2) / 6; }
    if (tot > cap) return 0;
#define COST(c) (y[c] >= hi[c] ? 1 << 28 : A * N->cur[c] * (N->cur[c] - 1) / 2 + B * N->cur[c] * y[c] + C * y[c] * (y[c] - 1) / 2)
    for (int c = 0; c < n; c++) d[c] = COST(c);
    while (R-- > 0) { int b = 0; for (int c = 1; c < n; c++) if (d[c] < d[b]) b = c; tot += d[b]; if (tot > cap) return 0; y[b]++; d[b] = COST(b); }
    return 1;
}
static int alive(const Node *N, u32 *must, u32 *full) {
    int lo[NN], hi[NN], s = m - N->k, k = N->k; if (!limits(N, lo, hi, must, full)) return 0;
    if (!s || k >= SKIP) return 1;
    long cap21 = 0;
    for (int a = 0; a < k; a++) {
        int p = 0; for (u32 x = N->r[a]; x; x &= x - 1) { int c = __builtin_ctz(x); p += lo[c] * (lo[c] - 1) / 2; } if (p > s * (s - 1)) return 0;
        for (int b = 0; b < a; b++) { int l = 0, h = 0; for (u32 x = N->r[a] & N->r[b]; x; x &= x - 1) { int c = __builtin_ctz(x); l += lo[c]; h += hi[c]; } if (l > 2 * s) return 0; cap21 += h < 2 * s ? h : 2 * s; }
    }
    return bound(N, lo, hi, cap21, 1, 0, 0) && bound(N, lo, hi, cap21, 1, 1, 1) && bound(N, lo, hi, cap21, 0, 1, 1) && bound(N, lo, hi, cap21, 2, 1, 1);
}
/* add row r; returns 1 iff r is a legal canonical removal of the new grid */
static int extend(const Node *P, u32 r, int w, Node *Q) {
    int k = P->k; u64 key[MM]; *Q = *P; Q->k = k + 1; Q->e += w; Q->r[k] = r; Q->w[k] = w;
    for (u32 x = r; x; x &= x - 1) Q->cur[__builtin_ctz(x)]++;
    for (int b = 0; b < k; b++) Q->t[k][b] = Q->t[b][k] = pc(r & P->r[b]);
    if (k == 0 || P->w[k - 1] > w) return 1;
    int f = k; while (f && P->w[f - 1] == w) f--;                       /* rows f..k have the least weight */
    int tie = 0;
    for (int a = k; a >= f; a--) {
        u64 h = 0; for (int b = 0; b <= k; b++) if (b != a) h += G1[Q->w[b]][Q->t[a][b]];
        for (u32 x = Q->r[a]; x; x &= x - 1) h += H1[Q->cur[__builtin_ctz(x)]];
#if KEY
        { u64 q = 0;
#if KEY <= 2 || KEY >= 5
        for (int b = 0; b <= k; b++) if (b != a) { u64 t = Q->t[a][b]; q += KEY >= 5 ? t * t * t : t * t; }
#else
        for (u32 x = Q->r[a]; x; x &= x - 1) { u64 t = Q->cur[__builtin_ctz(x)]; q += t * t; }
#endif
        h = ((KEY & 1 ? q : 65535 - q) << 48) + (h >> 16); }
#endif
        key[a] = h; if (a < k) { if (h > key[k]) return 0; tie |= h == key[k]; }
    }
    if (!tie) return 1;
    for (int a = f - 1; a >= 0; a--) { u64 h = 0; for (int b = 0; b <= k; b++) if (b != a) h += G1[Q->w[b]][Q->t[a][b]]; key[a] = h + Q->w[a]; }
    u64 top = 0;
    for (int a = k; a >= f; a--) if (key[a] == key[k]) { u64 h = 0; for (int b = 0; b <= k; b++) if (b != a) h += mix(key[b] + G2[Q->t[a][b]]); if (a == k) top = h; else if (h > top) return 0; }
    return 1;
}
static int twins(const Node *N, int (*tw)[2]) {                          /* neighbouring identical columns */
    int q = 0; u32 col[NN] = {0};
    for (int a = 0; a < N->k; a++) for (u32 x = N->r[a]; x; x &= x - 1) col[__builtin_ctz(x)] |= 1u << a;
    for (int c = 1; c < n; c++) for (int b = c - 1; b >= 0; b--) if (col[b] == col[c]) { tw[q][0] = b; tw[q++][1] = c; break; }
    return q;
}
static void emit(const Node *N, u32 last) { ngrid++; if (out) { for (int i = 0; i < N->k; i++) fprintf(out, "%x ", N->r[i]); fprintf(out, "%x\n", last); fflush(out); } }

#if SUPPLY
/* cand = every row that can still come (each may be used at most twice: a third equal row of weight >= 3 would give a 3x3).
   Needed: 2*(rows of cand with a one in c) >= lo_c for every column. */
static int supply(const Node *N, const u32 *L, int len) {
    int s = m - N->k; if (2 * len < s) return 0; if (len > 60) return 1;
    for (int c = 0; c < n; c++) { int need = cmin - N->cur[c]; if (need <= 0) continue; int q = 0; for (int i = 0; i < len; i++) q += L[i] >> c & 1; if (2 * q < need) return 0; }
    return 1;
}
#endif
#if LAZY
typedef struct { int f, k; u64 base[MM], dh[NN], own[NN]; } Pre;        /* for one parent: key of each row as it stands, change of H1 when a column grows */
static void prepare(const Node *P, Pre *z) {
    int k = P->k; z->k = k;
    for (int c = 0; c < n; c++) { z->own[c] = H1[P->cur[c] + 1]; z->dh[c] = z->own[c] - H1[P->cur[c]]; }
    for (int a = 0; a < k; a++) { u64 h = 0; for (int b = 0; b < k; b++) if (b != a) h += G1[P->w[b]][P->t[a][b]]; for (u32 x = P->r[a]; x; x &= x - 1) h += H1[P->cur[__builtin_ctz(x)]]; z->base[a] = h; }
    z->f = k; while (z->f && P->w[z->f - 1] == P->w[k - 1]) z->f--;
}
/* 0: some earlier row of the same weight has a larger key, so r is not removable */
static inline int first(const Node *P, const Pre *z, u32 r, int w) {
    int k = z->k; if (!k || P->w[k - 1] > w) return 1;
    u64 h = 0; for (int b = 0; b < k; b++) h += G1[P->w[b]][pc(r & P->r[b])]; for (u32 x = r; x; x &= x - 1) h += z->own[__builtin_ctz(x)];
    for (int a = k - 1; a >= z->f; a--) { u32 y = r & P->r[a]; u64 g = z->base[a] + G1[w][pc(y)]; for (; y; y &= y - 1) g += z->dh[__builtin_ctz(y)]; if (g > h) return 0; }
    return 1;
}
#endif
/* BUDGET: whole-number weights y_t >= 0 on column triples, read from a file, one set per start shape (found by linear programming, but any
   weights are valid, nothing about them is trusted). With SC*weight(x) - y(x) <= lam for every row x that can still come, and at most 2 - cov_t further
   rows containing t, the s rows still to come satisfy  sum cost(x) <= sum y_t (2 - cov_t) + s lam - SC*(ones still needed),  cost(x) = lam + y(x) - SC*weight(x) >= 0.
   So every row has a cost and all rows together have a budget. */
#ifndef BUDGET
#define BUDGET 0
#endif
#if BUDGET
#define SC 100000
static int *cst; static long long bud[MM + 1]; static u32 *ys; static long lpre, lpost;
static int budget(const Node *N, u32 *L, int len, const u32 *y) {
    static u32 Y[NN][NN][NN]; int t = 0, s = m - N->k; long long A = 0;
    for (int a = 0; a < n; a++) for (int b = a + 1; b < n; b++) for (int c = b + 1; c < n; c++) {
        int q = 0; for (int i = 0; i < N->k; i++) q += (N->r[i] >> a & 1) & (N->r[i] >> b & 1) & (N->r[i] >> c & 1);
        if (q > 2) return 0; Y[a][b][c] = y[t++]; A += (long long)Y[a][b][c] * (2 - q); }
    for (int i = 0; i < len; i++) { int e[NN], k = 0, v = 0; for (u32 x = L[i]; x; x &= x - 1) e[k++] = __builtin_ctz(x);
        for (int a = 0; a < k; a++) for (int b = a + 1; b < k; b++) { const u32 *z = Y[e[a]][e[b]]; for (int c = b + 1; c < k; c++) v += z[e[c]]; } cst[L[i]] = v - SC * k; }
    lpre += len;
    for (int go = 1; go && len;) {
        int lam = -2000000000; for (int i = 0; i < len; i++) if (-cst[L[i]] > lam) lam = -cst[L[i]];
        long long B = A + (long long)s * lam - (long long)SC * (T - N->e); if (B < 0) return 0;
        int j = 0; for (int i = 0; i < len; i++) if ((long long)cst[L[i]] + lam <= B) L[j++] = L[i];
        go = j < len; len = j; if (!go) { for (int i = 0; i < len; i++) cst[L[i]] += lam; bud[N->k] = B; }
    }
    lpost += len; return len;
}
#endif
/* SCORE: weights are computed here instead of being read from a file */
#ifndef SCORE
#define SCORE 0
#endif
#if SCORE
#include "score.h"
#endif
/* RESC: score again at grids with S+1..RESC rows whose heavy list still has at least RMIN rows. The new costs replace the old ones below that grid. */
#ifndef RESC
#define RESC 0
#endif
#ifndef RMIN
#define RMIN 100
#endif
#if RESC && !POOL
static int *cstR[MM + 1]; static u32 *yR; static double tr; static u64 nr, nrej;
#endif
/* POOL: keep the last weight sets found below the current start shape (raw value y(x) - SC*weight(x) for every row of its list). Each is a valid limit for every
   grid below that shape: ones still to come <= [A - sum of y over the rows added since + s*lam]/SC, lam = largest -raw value among the rows that still fit.
   Grids with up to POOL rows are tested with all of them; if none rejects, the grid has at most RESC rows and at least RMIN heavy rows fit, new weights are computed for it. */
#ifndef POOL
#define POOL 0
#endif
#if POOL
#ifndef PM
#define PM 12
#endif
static u32 *pY[PM]; static int *pt[PM], *ptmp[MM + 1]; static long long pA[PM]; static int pn; static const u32 *pL; static int pLen; static u32 *yR; static Node pN; static u64 ntest, npool, nlp, nlpk; static double tpool, tlp; static u64 ntyp, ncon;
#if TRANS
#define TRANSY ys
#else
#define TRANSY (pick >= 0 ? pY[pick] : NULL)
#endif
static void pooladd(const u32 *y) {
    static u32 Y[NN][NN][NN]; int t = 0, *z = pt[PM - 1]; u32 *yy = pY[PM - 1]; if (!z) z = malloc(4u << n), yy = malloc(4 * n * n * n); for (int j = PM - 1; j > 0; j--) pt[j] = pt[j - 1], pA[j] = pA[j - 1], pY[j] = pY[j - 1]; pt[0] = z; pY[0] = yy; memcpy(yy, y, 4 * (n * (n - 1) * (n - 2) / 6)); if (pn < PM) pn++; long long A = 0;
    for (int a = 0; a < n; a++) for (int b = a + 1; b < n; b++) for (int c = b + 1; c < n; c++) { int q = 0; for (int i = 0; i < pN.k; i++) q += pN.r[i] >> a & pN.r[i] >> b & pN.r[i] >> c & 1; Y[a][b][c] = y[t++]; A += (long long)Y[a][b][c] * (2 - q); }
    pA[0] = A; for (int i = 0; i < pLen; i++) { int e[NN], k = 0, v = 0; for (u32 x = pL[i]; x; x &= x - 1) e[k++] = __builtin_ctz(x); for (int a = 0; a < k; a++) for (int b = a + 1; b < k; b++) { const u32 *Z = Y[e[a]][e[b]]; for (int c = b + 1; c < k; c++) v += Z[e[c]]; } z[pL[i]] = v - SC * k; }
}
/* shortens L with weight set j; 0 = rejected. *b, *l: budget left and lam */
static int pooltest(const Node *Q, u32 *L, int len, int j, long long *b, int *l) {
    long long A = pA[j]; const int *z = pt[j]; int s = m - Q->k; for (int i = S; i < Q->k; i++) A -= z[Q->r[i]] + (long long)SC * Q->w[i];
    for (;;) { int lo = 2000000000; for (int i = 0; i < len; i++) if (z[L[i]] < lo) lo = z[L[i]]; long long B = A - (long long)s * lo - (long long)SC * (T - Q->e); if (B < 0) return 0;
        int q = 0; for (int i = 0; i < len; i++) { L[q] = L[i]; q += (long long)z[L[i]] - lo <= B; } if (q == len) { *b = B; *l = -lo; return len; } len = q; if (!len) return 0; }
}
#endif
typedef void (*Sink)(const Node *);
/* children of N from the full candidate list L (weights non-increasing inside L) */
#ifndef LIVESC
#define LIVESC 99                                                        /* live mode scores shapes with fewer rows than this */
#endif
static int stopk;                                                       /* live mode: stop at the first child */
static void children(const Node *N, u32 *L, int len, Sink sink, Rest *rest) {
    int full_len = rest ? 0 : 1;
    int s = m - N->k, R = T - N->e, d = N->k ? N->w[N->k - 1] : n, tw[NN][2], q = twins(N, tw);
    int hiw = R - rmin * (s - 1); if (hiw > d) hiw = d; int low = (R + s - 1) / s; if (low < rmin) low = rmin;
#if LAZY
    Pre pre; pre.k = pre.f = 0; if (s > 1) prepare(N, &pre);
#endif
#if HEAD
    int wend[NN + 2], wok = full_len;                                                    /* wend[v] = first entry with weight <= v (len if none) */
#define WEND { int i = 0; for (int v = n; v >= 0; v--) { int lo = i, hi = len; while (lo < hi) { int mid = (lo + hi) / 2; if (pc(L[mid]) > v) lo = mid + 1; else hi = mid; } wend[v] = i = lo; } }
    if (wok) WEND
#endif
    int st = 0, stw = -1;                                                /* st = first list entry of the current weight */
    for (int i = 0; i < len; i++) {
        u32 r = L[i]; int w = pc(r); if (w != stw) { stw = w; st = i; } if (w > hiw) continue; if (w < low) break;
        int ok = 1; for (int j = 0; j < q; j++) if ((r >> tw[j][1] & 1) && !(r >> tw[j][0] & 1)) { ok = 0; break; } if (!ok) continue;
#if BUDGET
        if (cst[r] > bud[N->k]) continue; bud[N->k + 1] = bud[N->k] - cst[r];
#endif
        Node Q; cnt[N->k + 1]++;
        if (s == 1) { extend(N, r, w, &Q); u32 a, b; if (alive(&Q, &a, &b)) emit(N, r); continue; }
#if LAZY
        if (!first(N, &pre, r, w)) continue;
#endif
        if (!extend(N, r, w, &Q)) continue;
        u32 must, full; if (!alive(&Q, &must, &full)) continue;
        kept[Q.k]++;
        if (sink) { sink(&Q); if (stopk) return; continue; }
        u32 I[MM]; int p = 0; for (int b = 0; b < N->k; b++) if (Q.t[N->k][b] >= 3) I[p++] = r & N->r[b];
#if NOSUB
        for (int a = 0; a < p; a++) for (int b = 0; b < p; b++) if (a != b && !(I[a] & ~I[b])) { I[a--] = I[--p]; break; }
#endif
#if HEAD
        int s2 = s - 1, R2 = R - w, low2 = (R2 + s2 - 1) / s2, need = R2 - s2 * (low2 - 1), q2 = (need + w - low2) / (w - low2 + 1); if (low2 < rmin) low2 = rmin, q2 = 1;
#if LATE
        if (!full_len) { len += filter(rest->src, rest->len, rest->I, rest->p, rest->must, rest->full, L + len); full_len = 1; WEND }
#endif
        int cut = wend[low2 - 1] ; int l2 = filter(L + st, cut - st, I, p, must, full, Lbuf[Q.k]); if (2 * l2 < q2) continue;
#if POOL
        if (Q.k <= POOL && l2 >= RMIN) {
            double t9 = now(); u32 *l9 = Lbuf[Q.k]; l2 += filter(L + cut, len - cut, I, p, must, full, l9 + l2); int j9 = 0; for (int j = 0; j < l2; j++) if (cst[l9[j]] <= bud[Q.k]) l9[j9++] = l9[j]; l2 = j9; if (!l2) continue;
            ntest++; int pick = -1, lam = 0; long long bb = 0, B; int l0;
            for (int j = 0; j < pn && l2; j++) { l2 = pooltest(&Q, l9, l2, j, &B, &l0); if (!l2) { npool++; int *x = pt[j]; u32 *yy = pY[j]; long long y = pA[j]; for (int i = j; i > 0; i--) pt[i] = pt[i - 1], pA[i] = pA[i - 1], pY[i] = pY[i - 1]; pt[0] = x; pA[0] = y; pY[0] = yy; } else if (pick < 0 || B < bb) pick = j, bb = B, lam = l0; }
            tpool += now() - t9; if (!l2) continue;
            if (Q.k <= RESC && l2 >= RMIN) { t9 = now(); nlp++; if (!yR) yR = malloc(4 * n * n * n); lpL = l9; lpLen = l2; lpY0 = TRANSY; score(&Q, yR, 1); lpL = NULL; lpY0 = NULL; ntyp += L0.nx; ncon += L0.no; pooladd(yR); l2 = pooltest(&Q, l9, l2, 0, &B, &l0); pick = 0; bb = B; lam = l0; nlpk += !l2; tlp += now() - t9; if (!l2) continue; }
            int *old = cst; if (!ptmp[Q.k]) ptmp[Q.k] = malloc(4u << n); if (pick >= 0) { int *z = ptmp[Q.k]; for (int j = 0; j < l2; j++) z[l9[j]] = pt[pick][l9[j]] + lam; cst = z; bud[Q.k] = bb; }
            children(&Q, l9, l2, NULL, NULL); cst = old; continue; }
#elif RESC
        if (Q.k <= RESC && l2 >= RMIN) {
            double t9 = now(); u32 *l9 = Lbuf[Q.k]; l2 += filter(L + cut, len - cut, I, p, must, full, l9 + l2); int j9 = 0; for (int j = 0; j < l2; j++) if (cst[l9[j]] <= bud[Q.k]) l9[j9++] = l9[j]; l2 = j9; if (!l2) continue;
            int *old = cst; if (!cstR[Q.k]) cstR[Q.k] = calloc(1u << n, 4); if (!yR) yR = malloc(4 * n * n * n); cst = cstR[Q.k]; score(&Q, yR, 1); l2 = budget(&Q, l9, l2, yR); nr++; nrej += !l2; tr += now() - t9;
            if (l2) children(&Q, l9, l2, NULL, NULL); cst = old; continue; }
#endif
#if LATE
        Rest z = {L + cut, len - cut, I, p, must, full}; if (l2) children(&Q, Lbuf[Q.k], l2, NULL, &z); continue;
#endif
        l2 += filter(L + cut, len - cut, I, p, must, full, Lbuf[Q.k] + l2);
#else
        int l2 = filter(L + st, len - st, I, p, must, full, Lbuf[Q.k]);
#endif
#if SUPPLY
        if (l2 && !supply(&Q, Lbuf[Q.k], l2)) continue;
#endif
        if (l2 >= 1) children(&Q, Lbuf[Q.k], l2, NULL, NULL);
    }
}
static int fulllist(const Node *N, u32 *o) {
    u32 I[MM * MM], must, full; int p = 0; if (!alive(N, &must, &full)) return 0;
    for (int a = 0; a < N->k; a++) for (int b = 0; b < a; b++) if (N->t[a][b] >= 3) I[p++] = N->r[a] & N->r[b];
    int d = N->k ? N->w[N->k - 1] : n, st = allw[d]; return filter(all + st, allw[rmin - 1] - st, I, p, must, full, o);
}
/* exact canonical form for few rows: sorted column types, least over row orders that keep weights non-increasing */
static u32 canon(const Node *N, unsigned char *best, Node *C) {
    if (N->k > 8) { fprintf(stderr, "canon: at most 8 rows (column types are 8-bit)\n"); exit(2); }
    int k = N->k, perm[MM], used[MM] = {0}; memset(best, 255, NN); static unsigned char bc[NN]; int have = 0; int bp[MM] = {0};
    unsigned char ct[NN]; for (int c = 0; c < n; c++) { ct[c] = 0; for (int a = 0; a < k; a++) ct[c] |= (N->r[a] >> c & 1) << a; }
    int i = 0, it[MM]; it[0] = -1;
    while (i >= 0) {
        if (it[i] >= 0) used[it[i]] = 0;
        int a = it[i] + 1; while (a < k && (used[a] || N->w[a] != N->w[i])) a++;
        if (a >= k) { i--; continue; }
        it[i] = a; used[a] = 1; perm[i] = a;
        if (i < k - 1) { it[++i] = -1; continue; }
        unsigned char h[256] = {0}, o[NN]; int j = 0, K = 1 << k;
        for (int c = 0; c < n; c++) { int x = 0; for (int b = 0; b < k; b++) x |= (ct[c] >> perm[b] & 1) << b; h[x]++; }
        for (int x = K - 1; x >= 0; x--) for (int y = h[x]; y--;) o[j++] = x;
        if (!have || memcmp(o, bc, n) < 0) { memcpy(bc, o, n); memcpy(bp, perm, sizeof bp); have = 1; }
    }
    memcpy(best, bc, n); C->k = k; C->e = N->e; for (int b = 0; b < k; b++) { C->w[b] = N->w[bp[b]]; C->r[b] = 0; for (int c = 0; c < n; c++) C->r[b] |= (u32)(bc[c] >> b & 1) << c; }
    return 0;
}
static u32 *lev, *nx; static long nlev, nnx, capx; static int curk;
static void mark(const Node *Q) { (void)Q; stopk = 1; }
static void push(const Node *Q) { unsigned char b[NN]; Node C; canon(Q, b, &C); if (nnx == capx) { capx = capx ? 2 * capx : 1 << 16; nx = realloc(nx, capx * MM * 4); } memset(nx + nnx * MM, 0, MM * 4); memcpy(nx + nnx++ * MM, C.r, Q->k * 4); }
static int cmp(const void *a, const void *b) { return memcmp(a, b, MM * 4); }
static void build(const u32 *r, int k, Node *N) { Node A; memset(&A, 0, sizeof A); for (int a = 0; a < k; a++) { Node B; extend(&A, r[a], pc(r[a]), &B); A = B; } *N = A; }

int main(int ac, char **av) {
#ifdef PIN                                                              /* timing tests only: stay on one fast core */
    SetProcessAffinityMask(GetCurrentProcess(), (DWORD_PTR)1 << PIN); SetPriorityClass(GetCurrentProcess(), HIGH_PRIORITY_CLASS);
#endif
    if (ac < 10) { puts("rowsearch m n T rmin cmin prof S nodes.bin gen | run <worker> <of> <seed> <end epoch> <max nodes> <out prefix>"); return 1; }
    m = atoi(av[1]); n = atoi(av[2]); T = atoi(av[3]); rmin = atoi(av[4]); cmin = atoi(av[5]); prof = atoi(av[6]); S = atoi(av[7]);
    for (int i = 0; i < 256; i++) { int j = 0; for (int b = 0; b < 8; b++) if (i >> b & 1) shuf[i][j++] = b; }
    for (int i = 0; i <= NN; i++) { G2[i] = rn(); for (int j = 0; j <= NN; j++) G1[i][j] = rn() >> 8; } for (int i = 0; i <= MM; i++) H1[i] = rn() >> 8;
    int na = 0; all = malloc(4u * (1u << n)); if (rmin < 1) return 1;
    for (int w = n; w >= rmin; w--) { allw[w] = na; for (u32 x = 0; x < 1u << n; x++) if (pc(x) == w) all[na++] = x; } allw[rmin - 1] = na;
    for (int i = 0; i <= m; i++) Lbuf[i] = malloc(4u * (na + 8));
    double t0 = now();
    if (!strcmp(av[9], "live")) {                                       /* live: write the shapes of av[10] (S-1 rows each) that have at least one child; the others are finished */
        FILE *q = fopen(av[10], "rb"); fseek(q, 0, SEEK_END); nlev = ftell(q) / (MM * 4); rewind(q); lev = malloc((nlev + 1) * MM * 4); if (fread(lev, MM * 4, nlev, q) != (size_t)nlev) return 1; fclose(q);
        curk = S - 1; long keep = 0; FILE *f = fopen(av[8], "wb");
        for (long i = 0; i < nlev; i++) { Node N; build(lev + i * MM, curk, &N); int l = fulllist(&N, Lbuf[curk]); long before = nnx;
#if SCORE
            static u32 *y; if (!y) y = malloc(4 * n * n * n), cst = calloc(1u << n, 4);
            bud[curk] = 0; for (int j = 0; j < l; j++) cst[Lbuf[curk][j]] = 0;
            if (curk >= 3 && curk < LIVESC && l) { score(&N, y, 1); l = budget(&N, Lbuf[curk], l, y); if (!l) continue; }
#endif
            stopk = 0; children(&N, Lbuf[curk], l, mark, NULL); if (stopk) { fwrite(lev + i * MM, MM * 4, 1, f); keep++; } (void)before; }
        stopk = 0;
        fclose(f); printf("%ld of %ld shapes have children, %.1f s\n", keep, nlev, now() - t0); return 0;
    }
    if (!strcmp(av[9], "gen") || !strcmp(av[9], "kids")) {             /* kids: one more level from the shapes in av[10] (S-1 rows each), written to av[8] */
        lev = calloc(MM, 4); nlev = 1; int k0 = 0;
        if (!strcmp(av[9], "kids")) { FILE *q = fopen(av[10], "rb"); fseek(q, 0, SEEK_END); nlev = ftell(q) / (MM * 4); rewind(q); lev = malloc((nlev + 1) * MM * 4); if (fread(lev, MM * 4, nlev, q) != (size_t)nlev) return 1; fclose(q); k0 = S - 1; }
        for (curk = k0; curk < S; curk++) {
            nnx = 0; long rej = 0; for (long i = 0; i < nlev; i++) { Node N; build(lev + i * MM, curk, &N); int l = fulllist(&N, Lbuf[curk]);
#if SCORE
                static u32 *y; if (!y) y = malloc(4 * n * n * n), cst = calloc(1u << n, 4);
                bud[curk] = 0; for (int j = 0; j < l; j++) cst[Lbuf[curk][j]] = 0;
                if (curk >= 3 && l) { score(&N, y, 1); l = budget(&N, Lbuf[curk], l, y); if (!l) { rej++; continue; } }
#endif
                children(&N, Lbuf[curk], l, push, NULL); }
            qsort(nx, nnx, MM * 4, cmp); long u = 0; for (long i = 0; i < nnx; i++) if (!i || memcmp(nx + i * MM, nx + (u - 1) * MM, MM * 4)) { memmove(nx + u * MM, nx + i * MM, MM * 4); u++; }
            printf("level %d: %ld of %ld shapes rejected by the limit, %ld children kept, %ld different, %.1f s\n", curk + 1, rej, nlev, nnx, u, now() - t0); fflush(stdout);
            lev = realloc(lev, (u + 1) * MM * 4); memcpy(lev, nx, u * MM * 4); nlev = u;
        }
        FILE *f = fopen(av[8], "wb"); fwrite(lev, MM * 4, nlev, f); fclose(f); return 0;
    }
#if SCORE
    if (!strcmp(av[9], "lp")) {                                         /* test: print the limit for each start shape: full solve, then early stop, then the whole-number verdict */
        FILE *f = fopen(av[8], "rb"); u32 r[MM], *y = malloc(4 * n * n * n), *c = malloc(4u * (na + 8)); double a = 0, b = 0, z = 0; cst = calloc(1u << n, 4);
        while (fread(r, 4, MM, f) == MM) { Node N; build(r, S, &N); double t = now(); int ok = score(&N, y, 0); a += now() - t; double v = L0.val; int it = L0.iter, st = L0.st, nx1 = L0.nx, no1 = L0.no; t = now(); ok &= score(&N, y, 1); b += now() - t; t = now(); int l = fulllist(&N, c), l2 = budget(&N, c, l, y); z += now() - t;
            printf("%d %.6f %d %d %d %d %d %d %d %d\n", ok, v, st, it, nx1, no1, L0.st, L0.iter, l, l2); }
        fprintf(stderr, "full %.2f s, early stop %.2f s, whole-number check %.2f s\n", a, b, z); return 0;
    }
#endif
    if (!strcmp(av[9], "path")) {                                       /* grids on stdin (m hex rows each): follow the canonical removals of each one */
        long g = 0, bad = 0; u32 r[MM];
        for (;; g++) {
            for (int i = 0; i < m; i++) if (scanf("%x", &r[i]) != 1) { printf("%ld grids followed, %ld lost\n", g, bad); return 0; }
            for (int k = m; k > 0; k--) {                                /* choose the removable row of r[0..k-1], keep it last */
                int w = 99; for (int i = 0; i < k; i++) if (pc(r[i]) < w) w = pc(r[i]);
                int hit = 0;
                for (int i = 0; i < k && !hit; i++) if (pc(r[i]) == w) {
                    u32 q[MM]; int j = 0; for (int W = n; W >= 0; W--) for (int a = 0; a < k; a++) if (a != i && pc(r[a]) == W) q[j++] = r[a];
                    Node A, B; build(q, k - 1, &A); u32 x, y; if (!extend(&A, r[i], w, &B)) continue; hit = 1;
                    if (!alive(&B, &x, &y) || (k < m && !alive(&A, &x, &y))) { bad++; k = 1; }
                    q[j] = r[i]; memcpy(r, q, k * 4);
                }
                if (!hit) { bad++; break; }
            }
        }
    }
    if (!strcmp(av[9], "prof")) {                                       /* random prefixes of the six column cases must be allowed */
        static const int P[6][3] = {{0,0,14},{0,1,12},{0,2,10},{0,3,8},{0,4,6},{1,0,11}}; long bad = 0, N0 = 3000000;
        for (long i = 0; i < N0; i++) {
            const int *q = P[rn() % 6]; int d[NN]; Node N; memset(&N, 0, sizeof N); N.k = 1 + rn() % m; int s = m - N.k, lo[NN], hi[NN]; u32 a, b;
            for (int c = 0; c < n; c++) d[c] = c < q[0] ? 9 : c < q[0] + q[1] ? 8 : c < q[0] + q[1] + q[2] ? 7 : 6;
            for (int c = 0; c < n; c++) { int l = d[c] > s ? d[c] - s : 0, h = d[c] < N.k ? d[c] : N.k; N.cur[c] = l + rn() % (h - l + 1); N.e += N.cur[c]; }
            int ok = limits(&N, lo, hi, &a, &b); for (int c = 0; ok && c < n; c++) ok = lo[c] <= d[c] - N.cur[c] && d[c] - N.cur[c] <= hi[c]; bad += !ok;
        }
        printf("%ld random prefixes of the six column cases, %ld wrongly refused\n", N0, bad); return 0;
    }
    int W = atoi(av[10]), of = atoi(av[11]); u64 seed = strtoull(av[12], 0, 10); double end = atof(av[13]); long maxn = atol(av[14]); char p[600];
    FILE *f = fopen(av[8], "rb"); fseek(f, 0, SEEK_END); nlev = ftell(f) / (MM * 4); rewind(f); lev = malloc(nlev * MM * 4); if (fread(lev, MM * 4, nlev, f) != (size_t)nlev) return 1; fclose(f);
#if BUDGET
    int nt = n * (n - 1) * (n - 2) / 6; cst = calloc(1u << n, 4);
#if SCORE
    ys = malloc(4l * nt); double tl = 0;
#else
    ys = malloc(4l * nt * nlev); f = fopen(av[16], "rb"); if (!f || fread(ys, 4l * nt, nlev, f) != (size_t)nlev) return 2; fclose(f);
#endif
#endif
    u32 *o = malloc(4 * nlev); for (long i = 0; i < nlev; i++) o[i] = i; rs = seed * 2 + 1; for (int i = 0; i < 20; i++) rn();
    for (long i = nlev - 1; i > 0; i--) { long j = rn() % (i + 1); u32 x = o[i]; o[i] = o[j]; o[j] = x; }
    snprintf(p, 600, "%s.found%d.txt", av[15], W); out = fopen(p, "a"); snprintf(p, 600, "%s.done%d.csv", av[15], W); FILE *g = fopen(p, "a");
    for (long i = W, c = 0; i < nlev && c < maxn && time(0) < end; i += of, c++) {
        Node N; build(lev + (long)o[i] * MM, S, &N); u64 a = 0, b = 0, g0 = ngrid; memset(kept, 0, sizeof kept); memset(cnt, 0, sizeof cnt); double t = now();
        int lcount; { int l = fulllist(&N, Lbuf[S]); t = now();
#if BUDGET
#if SCORE
          if (l) { score(&N, ys, 1); l = budget(&N, Lbuf[S], l, ys); tl += now() - t; }
#if POOL
          pn = 0; pN = N; static u32 *keep; if (!keep) keep = malloc(4u * (na + 8)); memcpy(keep, Lbuf[S], 4 * l); pL = keep; pLen = l; if (l) pooladd(ys);
#if TRANS
          tn = 0; tsk = S; for (int j = 0; j < n; j++) tpg[j] = lpgr[j];
#endif
#endif
          if (l)
#else
          l = budget(&N, Lbuf[S], l, ys + (long)o[i] * nt); if (l)
#endif
#endif
          children(&N, Lbuf[S], l, NULL, NULL); tsum += now() - t; lcount = l; }
        for (int k = 0; k <= m; k++) { a += kept[k]; b += cnt[k]; Tk[k] += kept[k]; Tc[k] += cnt[k]; }
        fprintf(g, "%u,%.4f,%llu,%llu,%llu", o[i], now() - t, (unsigned long long)b, (unsigned long long)a, (unsigned long long)(ngrid - g0)); fprintf(g, ",%d", lcount); for (int k = S + 1; k <= m; k++) fprintf(g, ",%llu", (unsigned long long)kept[k]); fprintf(g, "\n"); fflush(g);
    }
    fclose(g); printf("work %.2f s; tried", tsum); for (int k = S + 1; k <= m; k++) printf(" %llu", (unsigned long long)Tc[k]); printf("; kept"); for (int k = S + 1; k <= m; k++) printf(" %llu", (unsigned long long)Tk[k]); printf("; grids %llu\n", (unsigned long long)ngrid);
#if BUDGET
    printf("rows that fit: %ld, within budget %ld\n", lpre, lpost);
#if SCORE
    printf("scoring %.2f s of the work\n", tl);
#if POOL
    printf("pool: %llu grids tested, %llu rejected, %.2f s; new weights %llu, %llu rejected, %.2f s; per solve %.0f types %.0f constraints\n", (unsigned long long)ntest, (unsigned long long)npool, tpool, (unsigned long long)nlp, (unsigned long long)nlpk, tlp, ntyp / (nlp + 1e-9), ncon / (nlp + 1e-9)); printf("nudged %llu of %llu, %.1f steps each; simplex steps %.0f per solve; carried over %llu\n", (unsigned long long)nudged, (unsigned long long)nudgetry, nudgeit / (nudgetry + 1e-9), lpit / (nlp - nudged + 1e-9),
#if TRANS
    (unsigned long long)thit);
#else
    0ull);
#endif
#elif RESC
    printf("scored again: %llu grids, %llu rejected, %.2f s\n", (unsigned long long)nr, (unsigned long long)nrej, tr);
#endif
#endif
#endif
    return 0;
}
