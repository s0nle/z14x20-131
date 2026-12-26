/* EXPERIMENT. For every start shape (k0 placed rows, no 3x3): can m-k0 further rows with weights rmin..(least placed weight) give T ones in all?
   Branch and bound. At a node with rows placed and a list of rows that may still come:
     - a limit on the ones still to come from weights y >= 0 on column triples (found by floating-point linear programming, checked in whole numbers, see exact()),
     - if the limit does not reject: choose a row r, settle "r is used" as a new node, then delete r and all rows equal to r up to exchanging
       columns that are identical in the placed rows (an exchange maps completions to completions), and solve again.
   Order of the rows plays no part, so no canonical form is needed below the start shapes. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <math.h>
#include <immintrin.h>
typedef uint32_t u32; typedef uint64_t u64; typedef unsigned char u8;
#define pc __builtin_popcount
#define NN 24
#define MM 16
#define MAXR 1600
#define SC 100000
#define BIG 12.0
#ifndef SMALL
#define SMALL 40                                                         /* lists up to this length: plain search */
#endif
#ifndef LASTS
#define LASTS 2                                                          /* so few rows to come: plain search */
#endif
#ifndef PICK
#define PICK 0
#endif
#ifndef ALPHA
#define ALPHA 0                                                          /* smoothing: prices are taken at ALPHA*(best weights so far) + (1-ALPHA)*(current ones) */
#endif
#ifndef ROWP
#define ROWP 0                                                           /* constraint for a triple class of size z is multiplied by z^ROWP */
#endif
#ifndef NORM
#define NORM 0                                                           /* 1: entering row type by price / length of its column; 2: slacks compete too */
#endif
#ifndef SLK
#define SLK 1000000                                                      /* after so many slack moves in a row, a row type may enter although some weights are still negative */
#endif
#ifndef ACT
#define ACT 0                                                            /* 1: solve again with only the constraints that carried weight, add broken ones and repeat */
#endif
static u64 nrestr, nround, nviol; static double trs;
static u64 mis, nsl, nf, np[2], ns[2], nact; static double tt2[2]; 
#define PTOL (FLT ? 1e-5 : 1e-7)
static int m, n, T, rmin, NT; static u64 nodes, solves, piv, plain, exfail, branches[MM + 1], ngrid; static FILE *out; static double tlp, tex, tpl, tbd;
static double now(void) { struct timespec a; clock_gettime(CLOCK_MONOTONIC, &a); return a.tv_sec + 1e-9 * a.tv_nsec; }
#ifndef FLT
#define FLT 0
#endif
#if FLT
typedef float REAL;
#define VV __m256
#define VL 8
#define VS(x) _mm256_set1_ps(x)
#define LD _mm256_load_ps
#define ST _mm256_store_ps
#define FM _mm256_fmadd_ps
#define FN _mm256_fnmadd_ps
#else
typedef double REAL;
#define VV __m256d
#define VL 4
#define VS(x) _mm256_set1_pd(x)
#define LD _mm256_load_pd
#define ST _mm256_store_pd
#define FM _mm256_fmadd_pd
#define FN _mm256_fnmadd_pd
#endif
typedef struct {
    int seen, k, e, s, R; u32 r[MM];                                           /* placed rows, ones placed, rows and ones to come */
    int g, grp[NN]; u32 pm[NN][NN + 1]; int c[NN], pat[NN];              /* column groups */
    u32 *L; int len, capL, *ty; int nx, capx; u8 *A; int *w; float *pen; u32 *rep;
    int no, X; int I[MAXR][3]; double sz[MAXR], b[MAXR], best[MAXR], bst; float *V, *P, *F; long capV, capP, capF;
    float *Vf; long capVf; int nof, act[MAXR], If[MAXR][3]; double szf[MAXR], bff[MAXR];  /* ACT: all constraints; V/I/b/sz hold the active ones */
    float *nrm; REAL *col[MAXR]; int ccap[MAXR], inU[MAXR], Ul[MAXR], nu, bas[MAXR]; double mu[MAXR], xb[MAXR];
} Lev;
static Lev *lv[MM + 1];
/* COLUMN RULES (same as rowsearch/fast.c limits() and alive(); none of them depends on the order of the rows): every column ends with >= cmin ones and
   <= m; for rows to come y_c in [lo_c, hi_c], sum y_c = R; two placed rows: sum over common columns of y_c <= 2s; one placed row: sum C(y_c,2) <= s(s-1);
   weighted sums with the cheapest y. must = columns every row to come needs, full = columns no row to come may use. cmin = 0 switches them off. */
static int cmin; static u64 ncolrej, ncolcut;
static int bound2(const int *cur, int k, int s, int R, const int *lo, const int *hi, long cap21, int A, int B, int C) {
    int y[NN], d[NN]; long tot = 0, cap = A * cap21 + (long)B * k * s * (s - 1) + (long)C * s * (s - 1) * (s - 2) / 3;
    for (int c = 0; c < n; c++) { int x = cur[c]; y[c] = lo[c]; R -= lo[c]; tot += (long)A * x * (x - 1) / 2 * y[c] + (long)B * x * y[c] * (y[c] - 1) / 2 + (long)C * y[c] * (y[c] - 1) * (y[c] - 2) / 6; }
    if (tot > cap) return 0;
#define COST2(c) (y[c] >= hi[c] ? 1 << 28 : A * cur[c] * (cur[c] - 1) / 2 + B * cur[c] * y[c] + C * y[c] * (y[c] - 1) / 2)
    for (int c = 0; c < n; c++) d[c] = COST2(c);
    while (R-- > 0) { int b = 0; for (int c = 1; c < n; c++) if (d[c] < d[b]) b = c; tot += d[b]; if (tot > cap) return 0; y[b]++; d[b] = COST2(b); }
    return 1;
}
static int cols_ok(const u32 *r, int k, int s, int R, u32 *must, u32 *full) {
    int cur[NN] = {0}, lo[NN], hi[NN], sl = 0, sh = 0; *must = *full = 0; for (int a = 0; a < k; a++) for (u32 x = r[a]; x; x &= x - 1) cur[__builtin_ctz(x)]++;
    for (int c = 0; c < n; c++) { int x = cur[c]; lo[c] = x < cmin ? cmin - x : 0; hi[c] = m - x < s ? m - x : s; if (lo[c] > hi[c]) return 0; sl += lo[c]; sh += hi[c]; if (lo[c] == s && s) *must |= 1u << c; if (!hi[c]) *full |= 1u << c; }
    if (!(sl <= R && R <= sh)) return 0; if (!s) return 1;
    long cap21 = 0;
    for (int a = 0; a < k; a++) {
        int p = 0; for (u32 x = r[a]; x; x &= x - 1) { int c = __builtin_ctz(x); p += lo[c] * (lo[c] - 1) / 2; } if (p > s * (s - 1)) return 0;
        for (int b = 0; b < a; b++) { int l = 0, h = 0; for (u32 x = r[a] & r[b]; x; x &= x - 1) { int c = __builtin_ctz(x); l += lo[c]; h += hi[c]; } if (l > 2 * s) return 0; cap21 += h < 2 * s ? h : 2 * s; }
    }
    return bound2(cur, k, s, R, lo, hi, cap21, 1, 0, 0) && bound2(cur, k, s, R, lo, hi, cap21, 1, 1, 1) && bound2(cur, k, s, R, lo, hi, cap21, 0, 1, 1) && bound2(cur, k, s, R, lo, hi, cap21, 2, 1, 1);
} static int *idx; static REAL al[MAXR + 8] __attribute__((aligned(32)));
static void *grow(void *p, long bytes) { _mm_free(p); p = _mm_malloc(bytes, 32); if (!p) { puts("memory"); exit(3); } return p; }
#ifndef FIRST
#define FIRST 0                                                          /* tests only: stop a start shape at its first grid */
#endif
#ifndef TCHK
#define TCHK 63                                                          /* time check every TCHK+1 nodes (0 in tests: every node) */
#endif
static int stopnow, aborted; static double deadline = 1e300, tlim = 1e300;
static void emit(const u32 *r, int k, const u32 *q, int s) { ngrid++; stopnow = FIRST; for (int i = 0; i < k; i++) fprintf(out, "%x ", r[i]); for (int i = 0; i < s; i++) fprintf(out, "%x%c", q[i], i == s - 1 ? '\n' : ' '); fflush(out); }

/* plain search: rows in list order (heavy first), a row may be used again if that is allowed */
static void dfs(u32 *r, int k, const u32 *L, int len, int s, int R) {
    plain++;
    for (int i = 0; i < len; i++) {
        if (stopnow) return;
        u32 x = L[i]; int w = pc(x); if (w * s < R) return; r[k] = x;
        if (s == 1) { if (w == R) emit(r, k + 1, NULL, 0), fputc('\n', out); continue; }
        if (w + rmin * (s - 1) > R) continue;
        u32 I[MM], *o = alloca(4 * (len - i)); int q = 0, j = 0; for (int a = 0; a < k; a++) { u32 z = x & r[a]; if (pc(z) >= 3) I[q++] = z; }
        for (int t = i; t < len; t++) { int ok = 1; for (int a = 0; a < q; a++) if (pc(L[t] & I[a]) > 2) { ok = 0; break; } if (ok) o[j++] = L[t]; }
        if (j) dfs(r, k + 1, o, j, s - 1, R - w);
    }
}
/* groups, row types and constraints for the list in v->L */
static void setup(Lev *v) {
    int k = v->k, g = 0, cp[NN], *c = v->c, *pat = v->pat; memset(c, 0, sizeof v->c);
    for (int j = 0; j < n; j++) { cp[j] = 0; for (int a = 0; a < k; a++) cp[j] |= (v->r[a] >> j & 1) << a; int i = 0; while (i < g && pat[i] != cp[j]) i++; if (i == g) pat[g] = cp[j], v->pm[g][0] = 0, g++; v->grp[j] = i; c[i]++; v->pm[i][c[i]] = v->pm[i][c[i] - 1] | 1u << j; }
    v->g = g; if (v->capx < v->len) { v->capx = v->len + 64; v->A = grow(v->A, (long)v->capx * NN); v->w = grow(v->w, 4l * v->capx); v->pen = grow(v->pen, 4l * v->capx + 64); v->rep = grow(v->rep, 4l * v->capx); }
    int nx = 0; for (int i = 0; i < v->len; i++) { u32 x = v->L[i], y = 0; int a[NN]; for (int j = 0; j < g; j++) { a[j] = pc(x & v->pm[j][c[j]]); y |= v->pm[j][a[j]]; }
        int t = idx[y]; if (t >= nx || v->rep[t] != y) { t = idx[y] = nx; v->rep[nx] = y; v->w[nx] = pc(y); v->pen[nx] = 0; for (int j = 0; j < g; j++) v->A[(long)nx * NN + j] = a[j]; nx++; } v->ty[i] = t; }
    v->nx = nx; int X = v->X = (nx + 7) & ~7; long want = (long)(g * (g + 1) * (g + 2) / 6 + 2) * X; if (want > v->capV) { v->capV = want + want / 4; v->V = grow(v->V, 4 * v->capV); } if (X > v->capP) { v->capP = X + 64; v->P = grow(v->P, 4 * v->capP); v->nrm = grow(v->nrm, 4 * v->capP); } if ((long)g * X > v->capF) { v->capF = (long)g * X + 512; v->F = grow(v->F, 4 * v->capF); }
    for (int j = 0; j < g; j++) { float *z = v->F + (long)j * X; for (int x = 0; x < X; x++) z[x] = x < nx ? v->A[(long)x * NN + j] : 0; }
    int no = 0;
    for (int p = 0; p < g; p++) for (int q = p; q < g; q++) for (int r = q; r < g; r++) {
        int cov = pc(pat[p] & pat[q] & pat[r]); if (cov >= 2) continue; float *o = v->V + (long)no * X; const float *A = v->F + (long)p * X, *B = v->F + (long)q * X, *C = v->F + (long)r * X; double z; float f, any = 0;
        if (p == q && q == r) { z = c[p] * (c[p] - 1) * (c[p] - 2) / 6.; if (z == 0) continue; f = 1 / (6 * z); for (int x = 0; x < X; x++) o[x] = A[x] * (A[x] - 1) * (A[x] - 2) * f, any += o[x]; }
        else if (p == q) { z = c[p] * (c[p] - 1) / 2. * c[r]; if (z == 0) continue; f = 1 / (2 * z); for (int x = 0; x < X; x++) o[x] = A[x] * (A[x] - 1) * C[x] * f, any += o[x]; }
        else if (q == r) { z = c[q] * (c[q] - 1) / 2. * c[p]; if (z == 0) continue; f = 1 / (2 * z); for (int x = 0; x < X; x++) o[x] = B[x] * (B[x] - 1) * A[x] * f, any += o[x]; }
        else { z = (double)c[p] * c[q] * c[r]; f = 1 / z; for (int x = 0; x < X; x++) o[x] = A[x] * B[x] * C[x] * f, any += o[x]; }
        if (any == 0) continue; v->I[no][0] = p; v->I[no][1] = q; v->I[no][2] = r; v->sz[no] = z; v->b[no++] = 2 - cov; }
    v->bst = 1e30; v->no = no; v->nu = 0;
    if (ROWP != 0) for (int o = 0; o < no; o++) { double f = pow(v->sz[o], ROWP); float *z = v->V + (long)o * X; for (int x = 0; x < X; x++) z[x] *= f; v->b[o] *= f; v->sz[o] /= f; }
    if (NORM) { for (int x = 0; x < X; x++) v->nrm[x] = 2; for (int o = 0; o < no; o++) { const float *z = v->V + (long)o * X; for (int x = 0; x < X; x++) v->nrm[x] += z[x] * z[x]; } for (int x = 0; x < X; x++) v->nrm[x] = 1 / sqrtf(v->nrm[x]); } for (int i = 0; i <= no; i++) v->inU[i] = 0, v->mu[i] = 0, v->bas[i] = -1, v->xb[i] = i == no ? v->s : v->b[i] * (1 + 1e-5 * (1 + (i * 7919 % 1009) / 1009.));
}
static void basis0(Lev *v) { v->nu = 0; v->bst = 1e30; for (int i = 0; i <= v->no; i++) v->inU[i] = 0, v->mu[i] = 0, v->bas[i] = -1, v->xb[i] = i == v->no ? v->s : v->b[i] * (1 + 1e-5 * (1 + (i * 7919 % 1009) / 1009.)); }
static void keepall(Lev *v) {                                           /* after setup: save the full set */
    long want = (long)v->no * v->X; if (want > v->capVf) { v->capVf = want + want / 4 + 64; v->Vf = grow(v->Vf, 4 * v->capVf); } memcpy(v->Vf, v->V, 4 * want); v->nof = v->no;
    for (int o = 0; o < v->no; o++) { v->act[o] = o; v->If[o][0] = v->I[o][0]; v->If[o][1] = v->I[o][1]; v->If[o][2] = v->I[o][2]; v->szf[o] = v->sz[o]; v->bff[o] = v->b[o]; }
}
static void restrict_to(Lev *v, const unsigned char *on) {               /* active constraints = on[], basis restarts */
    int k = 0, X = v->X; for (int o = 0; o < v->nof; o++) if (on[o]) { memcpy(v->V + (long)k * X, v->Vf + (long)o * X, 4l * X); v->act[k] = o; v->I[k][0] = v->If[o][0]; v->I[k][1] = v->If[o][1]; v->I[k][2] = v->If[o][2]; v->sz[k] = v->szf[o]; v->b[k] = v->bff[o]; k++; }
    v->no = k; basis0(v); nrestr++;
}
/* primal simplex from the current basis. 1: limit below what is needed, 0: optimal, 2: trouble. v->best = weights of the best limit seen */
static int simplex(Lev *v) {
    int no = v->no, M = no + 1, D = (M + 7) & ~7, X = v->X, nx = v->nx; double need = v->R + BIG * v->s; float *P = v->P; static double ms[MAXR]; int have = ALPHA > 0 && v->bst < 1e29; v->bst = 1e30; solves++; int fr = v->nu == 0, run = 0; ns[!fr]++; if (!have) nf++;
    int force = 0, guard = 0;
    for (int it = 0; it < 6000; it++) {
        int e = -1, sl = -1; double rc, neg = -1e-7; for (int q = 0; q < v->nu; q++) if (v->mu[v->Ul[q]] < neg) neg = v->mu[sl = v->Ul[q]];
        memset(al, 0, sizeof(REAL) * D);
        if (sl >= 0 && run >= SLK) {                                     /* price with the true weights, negative ones included */
            float l = v->mu[no]; for (int x = 0; x < X; x++) P[x] = x < nx ? v->w[x] + v->pen[x] + (float)BIG - l : -1e9f;
            for (int q = 0; q < v->nu; q++) { int o = v->Ul[q]; if (o == no || v->mu[o] == 0) continue; __m256 f = _mm256_set1_ps(v->mu[o]); const float *z = v->V + (long)o * X; for (int x = 0; x < X; x += 8) _mm256_store_ps(P + x, _mm256_fnmadd_ps(f, _mm256_load_ps(z + x), _mm256_load_ps(P + x))); }
            float top = 0; for (int x = 0; x < X; x++) if (P[x] > top) top = P[x]; if (top > 1e-4) for (int x = 0; x < nx; x++) if (P[x] == top) { e = x; break; }
            run = 0; if (e >= 0) { rc = top; goto column; }
        }
        if (sl >= 0) nsl++, run++; else run = 0;
        if (sl >= 0) { rc = -neg; memcpy(al, v->col[sl], sizeof(REAL) * M); }
        else {
            int sm = have && !force; double al1 = it ? ALPHA : 1; for (int o = 0; o < no; o++) { double z = v->mu[o] > 0 ? v->mu[o] : 0; ms[o] = sm ? al1 * v->best[o] + (1 - al1) * z : z; }
            for (int x = 0; x < X; x++) P[x] = x < nx ? v->w[x] + v->pen[x] + (float)BIG : -1e9f; double bd = 0;
            for (int o = 0; o < no; o++) { if (ms[o] <= 0) continue; bd += ms[o] * v->b[o]; __m256 f = _mm256_set1_ps(ms[o]); const float *z = v->V + (long)o * X; for (int x = 0; x < X; x += 8) _mm256_store_ps(P + x, _mm256_fnmadd_ps(f, _mm256_load_ps(z + x), _mm256_load_ps(P + x))); }
            float top = -1e9; for (int x = 0; x < X; x++) if (P[x] > top) top = P[x]; for (int x = 0; x < nx; x++) if (P[x] == top) { e = x; break; } if (NORM && !sm) { float l = v->mu[no], tt = 0; for (int x = 0; x < X; x++) { float z = (P[x] - l) * v->nrm[x]; if (z > tt) tt = z; } if (tt > 0) for (int x = 0; x < nx; x++) if ((P[x] - l) * v->nrm[x] == tt) { e = x; break; } }
            bd += v->s * (top > 0 ? (double)top : 0); if (bd < v->bst) { v->bst = bd; memcpy(v->best, ms, 8 * no); have = ALPHA > 0; } if (v->bst < need - 0.02) return 1;
            if (sm) { double z = v->w[e] + v->pen[e] + BIG - v->mu[no]; for (int q = 0; q < v->nu; q++) { int o = v->Ul[q]; if (o != no) z -= v->mu[o] * v->V[(long)o * X + e]; } rc = z; if (rc < 1e-4) { mis++; force = 1; it--; if (++guard > 20000) return 2; continue; } }
            else { rc = top - v->mu[no]; if (rc < 1e-5) return 0; if (NORM) { rc = P[e] - v->mu[no]; if (rc < 1e-6) return 0; } } force = 0;
            column:
            for (int o = 0; o < M; o++) { double z = o == no ? 1 : v->V[(long)o * X + e]; if (z == 0) continue; if (!v->inU[o]) al[o] += z; else { const REAL *q = v->col[o]; VV f = VS(z); for (int j = 0; j < D; j += VL) ST(al + j, FM(f, LD(q + j), LD(al + j))); } }
        }
        int r = -1; double th = 1e30; for (int q = 0; q < M; q++) if (al[q] > PTOL) { double t = v->xb[q] / al[q]; if (t < th - 1e-12 || (t < th + 1e-12 && al[q] > al[r])) th = t, r = q; }
        if (r < 0) return 2; if (th < 0) th = 0; piv++; np[!fr]++;
        for (int q = 0; q < M; q++) v->xb[q] -= th * al[q]; v->xb[r] = th; v->bas[r] = e;
        if (!v->inU[r]) { if (v->ccap[r] < D) { v->ccap[r] = D + 64; v->col[r] = grow(v->col[r], sizeof(REAL) * (long)v->ccap[r]); } REAL *z = v->col[r]; memset(z, 0, sizeof(REAL) * D); z[r] = 1; v->inU[r] = 1; v->Ul[v->nu++] = r; }
        for (int q = 0; q < v->nu; q++) { int o = v->Ul[q]; REAL *z = v->col[o]; if (z[r] == 0) continue; nact++; double p = z[r] / al[r]; VV f = VS(p); for (int j = 0; j < D; j += VL) ST(z + j, FN(f, LD(al + j), LD(z + j))); z[r] = p; v->mu[o] += rc * p; }
    }
    return 2;
}
/* NUDGE: subgradient steps from given weights (mm) towards "just rejected". 1: limit low enough (weights in v->best) */
#ifndef NUDGE
#define NUDGE 0
#endif
#ifndef EVERY
#define EVERY 1                                                          /* solve again only after every EVERY-th deleted row; in between the old weights are rechecked */
#endif
#ifndef AGAIN
#define AGAIN 0
#endif
#ifndef DEFL
#define DEFL 0.8f
#endif
#ifndef VOL
#define VOL 0                                                            /* 1: after a deleted row, no simplex: nudge from the last weights and branch on the row type that was most often best */
#endif
static float fq[1 << 16]; static u64 nt, nk, nst; static double tnu; static float mm[MAXR + 8] __attribute__((aligned(32))), gg[MAXR + 8] __attribute__((aligned(32))), vv[MAXR + 8] __attribute__((aligned(32))), bf[MAXR + 8] __attribute__((aligned(32)));
static int nudge(Lev *v, int steps) {
    int no = v->no, X = v->X, nx = v->nx, O = (no + 7) & ~7; float *P = v->P; double tgt = v->R - 0.03; float bst = 1e30f; nt++;
    for (int o = 0; o < O; o++) gg[o] = 0, bf[o] = o < no ? v->b[o] : 0; for (int o = no; o < O; o++) mm[o] = vv[o] = 0;
    for (int z = 0; z < steps; z++) {
        for (int x = 0; x < X; x++) P[x] = x < nx ? v->w[x] + v->pen[x] : -1e9f; float L = 0; nst++;
        int o = 0, li[4], q = 0; for (; o < no; o++) { if (mm[o] <= 0) continue; L += mm[o] * bf[o]; li[q++] = o; if (q == 4) { q = 0; __m256 f0 = _mm256_set1_ps(mm[li[0]]), f1 = _mm256_set1_ps(mm[li[1]]), f2 = _mm256_set1_ps(mm[li[2]]), f3 = _mm256_set1_ps(mm[li[3]]); const float *a = v->V + (long)li[0] * X, *b = v->V + (long)li[1] * X, *c = v->V + (long)li[2] * X, *d = v->V + (long)li[3] * X;
            for (int x = 0; x < X; x += 8) { __m256 h = _mm256_load_ps(P + x); h = _mm256_fnmadd_ps(f0, _mm256_load_ps(a + x), h); h = _mm256_fnmadd_ps(f1, _mm256_load_ps(b + x), h); h = _mm256_fnmadd_ps(f2, _mm256_load_ps(c + x), h); h = _mm256_fnmadd_ps(f3, _mm256_load_ps(d + x), h); _mm256_store_ps(P + x, h); } } }
        for (int j = 0; j < q; j++) { float f = mm[li[j]]; const float *a = v->V + (long)li[j] * X; for (int x = 0; x < X; x++) P[x] -= f * a[x]; }
        float top = -1e9f; for (int x = 0; x < X; x++) if (P[x] > top) top = P[x]; int e = 0; while (P[e] != top) e++; L += v->s * top; if (VOL && e < (1 << 16)) fq[e] += 1;
        if (L < bst) { bst = L; if (L < tgt + 0.01) { for (int j = 0; j < no; j++) v->best[j] = mm[j]; nk++; return 1; } }
        for (int j = 0; j < no; j++) vv[j] = v->V[(long)j * X + e]; float nn = 1e-9f, S1 = v->s; for (int j = 0; j < O; j++) { gg[j] = bf[j] - S1 * vv[j] + DEFL * gg[j]; float h = mm[j] <= 0 && gg[j] > 0 ? 0 : gg[j]; nn += h * h; }
        float st = (L - tgt) / nn; for (int j = 0; j < O; j++) { float h = mm[j] - st * gg[j]; mm[j] = h > 0 ? h : 0; }
    }
    return 0;
}
static void inherit(const Lev *u, Lev *v) {                              /* weights of the parent, per class of the child */
    static double W3[NN][NN][NN]; int g = u->g, mp[NN]; for (int p = 0; p < g; p++) for (int q = p; q < g; q++) for (int r = q; r < g; r++) W3[p][q][r] = 0;
    for (int o = 0; o < u->no; o++) W3[u->I[o][0]][u->I[o][1]][u->I[o][2]] = u->best[o] > 0 ? u->best[o] / u->sz[o] : 0; for (int j = 0; j < n; j++) mp[v->grp[j]] = u->grp[j];
    for (int o = 0; o < v->no; o++) { int a = mp[v->I[o][0]], b = mp[v->I[o][1]], c = mp[v->I[o][2]], z; if (a > b) z = a, a = b, b = z; if (b > c) z = b, b = c, c = z; if (a > b) z = a, a = b, b = z; mm[o] = W3[a][b][c] * v->sz[o]; }
}
/* whole numbers only, from the rows themselves. y_t >= 0 for every column triple t; at most 2 - cov(t) further rows contain t. lam = largest SC*weight(x) - y(x)
   over the list. Then SC*(ones to come) <= sum y_t (2 - cov t) + s lam. Below SC*R: return 1 (rejected). Otherwise rows x whose use alone breaks the limit are deleted. */
static int exact(Lev *v) {
    static u32 Y[NN][NN][NN]; static int *cs; static int cap; static double W3[NN][NN][NN]; int g = v->g; long long A = 0; if (cap < v->len) { cap = v->len + 100; cs = realloc(cs, 4 * cap); }
    for (int p = 0; p < g; p++) for (int q = p; q < g; q++) for (int r = q; r < g; r++) W3[p][q][r] = 0;
    for (int o = 0; o < v->no; o++) W3[v->I[o][0]][v->I[o][1]][v->I[o][2]] = v->best[o] > 0 ? v->best[o] / v->sz[o] : 0;
    for (int a = 0; a < n; a++) for (int b = a + 1; b < n; b++) for (int c = b + 1; c < n; c++) {
        int p = v->grp[a], q = v->grp[b], r = v->grp[c], z; if (p > q) z = p, p = q, q = z; if (q > r) z = q, q = r, r = z; if (p > q) z = p, p = q, q = z; double f = W3[p][q][r] * SC + .5; u32 y = Y[a][b][c] = f > 1500000 ? 1500000 : (u32)f;
        if (!y) continue; int cov = 0; for (int i = 0; i < v->k; i++) cov += v->r[i] >> a & v->r[i] >> b & v->r[i] >> c & 1; if (cov > 2) { puts("3x3 in start shape"); exit(4); } A += (long long)y * (2 - cov); }
    int lam = -2000000000;
    for (int i = 0; i < v->len; i++) { int e[NN], k = 0, t = 0; for (u32 x = v->L[i]; x; x &= x - 1) e[k++] = __builtin_ctz(x); for (int a = 0; a < k; a++) for (int b = a + 1; b < k; b++) { const u32 *z = Y[e[a]][e[b]]; for (int c = b + 1; c < k; c++) t += z[e[c]]; } cs[i] = SC * k - t; if (cs[i] > lam) lam = cs[i]; }
    long long B = A + (long long)v->s * lam - (long long)SC * v->R; if (B < 0) return 1;
    int j = 0; for (int i = 0; i < v->len; i++) { if ((long long)lam - cs[i] > B) { v->pen[v->ty[i]] = -1000; continue; } v->L[j] = v->L[i]; v->ty[j++] = v->ty[i]; }
    v->len = j; return 0;
}
static void drop(Lev *v, int t) {                                       /* delete a row type */
    int j = 0; for (int i = 0; i < v->len; i++) if (v->ty[i] != t) v->L[j] = v->L[i], v->ty[j++] = v->ty[i]; v->len = j;
    v->pen[t] = -1000; for (int i = 0; i <= v->no; i++) if (v->bas[i] == t) for (int q = 0; q < v->nu; q++) v->mu[v->Ul[q]] -= 1000 * v->col[v->Ul[q]][i];
}
static Lev *lev(int k, int len) { if (!lv[k]) lv[k] = calloc(1, sizeof(Lev)); Lev *v = lv[k]; if (v->capL < len) { v->capL = len + 1024; v->L = grow(v->L, 4l * v->capL); v->ty = grow(v->ty, 4l * v->capL); } return v; }
static void node(Lev *v, Lev *up) {
    nodes++; if (!v->len) return;
    if (cmin) { u32 mu, fu; if (!cols_ok(v->r, v->k, v->s, v->R, &mu, &fu)) { ncolrej++; return; }
        if (mu | fu) { int j = 0; for (int i = 0; i < v->len; i++) if ((v->L[i] & mu) == mu && !(v->L[i] & fu)) v->L[j++] = v->L[i]; ncolcut += v->len - j; v->len = j; if (!j) return; } }
    if (v->s <= LASTS || v->len <= SMALL) { double t = now(); u32 r[MM]; memcpy(r, v->r, sizeof r); dfs(r, v->k, v->L, v->len, v->s, v->R); tpl += now() - t; return; }
    double t = now(); setup(v); if (ACT) keepall(v); v->seen = 0; tbd += now() - t; int first = 1, cnt = 0, vb = -1;
    if (NUDGE && up) { t = now(); inherit(up, v); int q = nudge(v, NUDGE); if (q) q = exact(v); tnu += now() - t; if (q) return; v->bst = 1e30; }
    for (;;) {
        if (stopnow) return;
        if ((nodes & TCHK) == 0 && now() > deadline) { aborted = 1; stopnow = 1; return; }
        if (AGAIN && !first) { t = now(); for (int o = 0; o < v->no; o++) mm[o] = v->best[o]; int q = nudge(v, AGAIN); if (q) q = exact(v); tnu += now() - t; if (q) return; }
        if (!first && ++cnt % EVERY) { t = now(); int q = exact(v); tex += now() - t; if (q) return; goto pick; }
        if (VOL && !first) { t = now(); for (int o = 0; o < v->no; o++) mm[o] = v->best[o]; if (v->nx < (1 << 16)) memset(fq, 0, 4 * v->nx); int q = nudge(v, AGAIN); tnu += now() - t; t = now(); if (q && exact(v)) { tex += now() - t; return; } tex += now() - t;
            if (!q && v->nx < (1 << 16)) { int b = -1; float top = 0; for (int x = 0; x < v->nx; x++) if (v->pen[x] == 0 && fq[x] > top) top = fq[x], b = x; if (b >= 0) { vb = b; goto have; } } goto pick; }
        t = now(); int q;
        if (ACT && !first) {                                             /* constraints that carried weight in the last solve, then add broken ones */
            static unsigned char on[MAXR]; memset(on, 0, v->nof); for (int k = 0; k < v->no; k++) if (v->best[k] > 1e-9) on[v->act[k]] = 1; double t2 = now(); restrict_to(v, on); trs += now() - t2;
            for (int round = 0;; round++) {
                nround++; q = simplex(v); if (q != 0) break;
                int add = 0; for (int o = 0; o < v->nof; o++) { if (on[o]) continue; const float *z = v->Vf + (long)o * v->X; double l = 0; for (int i = 0; i <= v->no; i++) if (v->bas[i] >= 0) l += z[v->bas[i]] * v->xb[i]; if (l > v->bff[o] + 1e-7) on[o] = 1, add++; }
                nviol += add; if (!add || round > 8) break; t2 = now(); restrict_to(v, on); trs += now() - t2;
            }
        } else q = simplex(v);
        tlp += now() - t; tt2[!!v->seen] += now() - t; v->seen = 1; t = now();
        if (q == 1) { if (exact(v)) { tex += now() - t; return; } exfail++; q = 0; } else if (first && q == 0) { int l0 = v->len; if (exact(v)) { tex += now() - t; return; } (void)l0; }
        tex += now() - t; first = 0;
        if (v->len <= SMALL) { u32 r[MM]; memcpy(r, v->r, sizeof r); dfs(r, v->k, v->L, v->len, v->s, v->R); return; }
        pick:;
        int b = -1; double top = -1; for (int i = 0; i <= v->no; i++) if (v->bas[i] >= 0 && v->pen[v->bas[i]] == 0) { double z = v->xb[i]; if (PICK == 1) z *= v->w[v->bas[i]] - 7; if (PICK == 2) z = v->w[v->bas[i]] + z * .01; if (z > top) top = z, b = v->bas[i]; }
        if (b < 0) b = v->ty[0];
        if (0) { have: b = vb; }
        u32 x = v->rep[b]; int w = v->w[b]; branches[v->k]++;
        if (w + rmin * (v->s - 1) <= v->R) {
            Lev *c = lev(v->k + 1, v->len); c->k = v->k + 1; memcpy(c->r, v->r, sizeof c->r); c->r[v->k] = x; c->e = v->e + w; c->s = v->s - 1; c->R = v->R - w;
            u32 I[MM]; int p = 0, j = 0; for (int a = 0; a < v->k; a++) if (pc(x & v->r[a]) >= 3) I[p++] = x & v->r[a];
            for (int i = 0; i < v->len; i++) { int ok = 1; for (int a = 0; a < p; a++) if (pc(v->L[i] & I[a]) > 2) { ok = 0; break; } if (ok && pc(v->L[i]) + rmin * (c->s - 1) <= c->R) c->L[j++] = v->L[i]; }
            c->len = j; node(c, v);
        }
        drop(v, b); if (!v->len) return;
    }
}
int main(int ac, char **av) {                                            /* bnb m n T rmin S shapes run worker of seed endtime maxnodes out */
    if (ac < 13) { puts("bnb m n T rmin S shapes.bin worker of seed endtime max out"); return 1; }
    m = atoi(av[1]); n = atoi(av[2]); T = atoi(av[3]); rmin = atoi(av[4]); int S = atoi(av[5]), W = atoi(av[7]), of = atoi(av[8]); u64 rs = strtoull(av[9], 0, 10) * 2 + 1; double end = atof(av[10]); long maxn = atol(av[11]); char p[600]; if (ac > 13) tlim = atof(av[13]); if (ac > 14) cmin = atoi(av[14]);   /* optional: column minimum (0 = no column rules) */   /* optional: seconds per start shape; a shape that runs longer is marked 1 (not finished) */ NT = n * (n - 1) * (n - 2) / 6;
    u32 *all = malloc(4u << n); int na = 0, aw[NN + 2]; for (int w = n; w >= rmin; w--) { aw[w] = na; for (u32 x = 0; x < 1u << n; x++) if (pc(x) == w) all[na++] = x; } idx = calloc(1u << n, 4);
    FILE *f = fopen(av[6], "rb"); fseek(f, 0, SEEK_END); long nl = ftell(f) / (MM * 4); rewind(f); u32 *lst = malloc(nl * MM * 4); if (fread(lst, MM * 4, nl, f) != (size_t)nl) return 1; fclose(f);
#define RN (rs ^= rs << 13, rs ^= rs >> 7, rs ^= rs << 17, rs * 2685821657736338717ull)
    for (int i = 0; i < 20; i++) (void)RN; u32 *o = malloc(4 * nl); for (long i = 0; i < nl; i++) o[i] = i; for (long i = nl - 1; i > 0; i--) { long j = RN % (i + 1); u32 x = o[i]; o[i] = o[j]; o[j] = x; }
    snprintf(p, 600, "%s.found%d.txt", av[12], W); out = fopen(p, "a"); snprintf(p, 600, "%s.done%d.csv", av[12], W); FILE *g = fopen(p, "a"); double tw = 0;
    for (long i = W, c = 0; i < nl && c < maxn && time(0) < end; i += of, c++) {
        double t = now(); u64 n0 = nodes, s0 = solves, g0 = ngrid; const u32 *r = lst + (long)o[i] * MM; int mn = 99, e = 0; u32 I[MM * MM]; int q = 0; for (int a = 0; a < S; a++) { e += pc(r[a]); if (pc(r[a]) < mn) mn = pc(r[a]); for (int b = 0; b < a; b++) if (pc(r[a] & r[b]) >= 3) I[q++] = r[a] & r[b]; }
        Lev *v = lev(S, na); v->k = S; memset(v->r, 0, sizeof v->r); memcpy(v->r, r, 4 * S); v->e = e; v->s = m - S; v->R = T - e; int hi = v->R - rmin * (v->s - 1); if (hi > mn) hi = mn; v->len = 0;
        if (hi >= rmin) for (int j = aw[hi]; j < na; j++) { int ok = 1; for (int a = 0; a < q; a++) if (pc(all[j] & I[a]) > 2) { ok = 0; break; } if (ok) v->L[v->len++] = all[j]; }
        stopnow = 0; aborted = 0; deadline = now() + tlim; node(v, NULL); tw += now() - t; fprintf(g, "%u,%.4f,%llu,%llu,%llu,%d\n", o[i], now() - t, (unsigned long long)(nodes - n0), (unsigned long long)(solves - s0), (unsigned long long)(ngrid - g0), aborted); fflush(g);
    }
    fclose(g); printf("work %.2f s; nodes %llu, solves %llu, pivots %.0f per solve, fresh %llu, misprices %llu, slack pivots %.0f per solve, plain %llu, refused checks %llu, grids %llu\nset-up %.2f solve %.2f check %.2f plain %.2f s; branches by rows placed", tw, (unsigned long long)nodes, (unsigned long long)solves, piv / (solves + 1e-9), (unsigned long long)nf, (unsigned long long)mis, nsl / (solves + 1e-9), (unsigned long long)plain, (unsigned long long)exfail, (unsigned long long)ngrid, tbd, tlp, tex, tpl);
    for (int k = S; k < m; k++) printf(" %llu", (unsigned long long)branches[k]); printf("\nnudge: %llu of %llu, %.0f steps, %.2f s", (unsigned long long)nk, (unsigned long long)nt, nst / (nt + 1e-9), tnu); printf("\ncolumn rules: %llu nodes rejected, %llu rows removed from lists", (unsigned long long)ncolrej, (unsigned long long)ncolcut); printf("\nactive sets %llu, rounds %llu, constraints added %llu, %.2f s", (unsigned long long)nrestr, (unsigned long long)nround, (unsigned long long)nviol, trs); printf("\nfresh solves %llu: %.0f pivots %.2f s; again %llu: %.0f pivots %.2f s\n", (unsigned long long)ns[0], np[0] / (ns[0] + 1e-9), tt2[0], (unsigned long long)ns[1], np[1] / (ns[1] + 1e-9), tt2[1]); return 0;
}
