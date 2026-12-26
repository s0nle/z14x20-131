/* Finds weights for budget() with floating-point linear programming (primal simplex, columns priced from a table).
   NOTHING here is trusted: budget() recomputes the limit in whole numbers from the rows themselves, and any weights give a valid limit.
   Columns with the same pattern in the placed rows are one group; a row type = number of ones in each group; a constraint = group triple.
   BIG is added to every row's value so that "at most s rows" can replace "exactly s rows". */
#define BIG 12.0
#define MAXR 1600
typedef struct { int g, no, nx, iter, st; double val; } Lp;
static float *lpV, *lpP; static long lpcap; static double *lpB; static unsigned char *lpA; static int *lpW, lpacap; static Lp L0;
static int lpgr[NN], lpI[MAXR][3]; static double lpsz[MAXR], lpb[MAXR], lpbest[MAXR];
static double ch(int a, int j) { return j == 1 ? a : j == 2 ? a * (a - 1) / 2. : a * (a - 1) * (a - 2) / 6.; }
/* returns 1 if weights were found (written to y, whole numbers, order a<b<c), 0 if none (then y = 0) */
/* NUDGE: before the simplex, up to NUDGE steps of a projected subgradient method from given weights lpY0 (Polyak step towards "just rejected") */
#ifndef NUDGE
#define NUDGE 0
#endif
#ifndef DEFL
#define DEFL 0.5
#endif
/* TRANS: weights found for sibling grids, stored per triple of (column group of the common parent, one or zero in the new row), so that they can be
   carried over to a sibling whose new row lies differently. -1 = not known, then the parent's own weight is used. */
#ifndef TRANS
#define TRANS 0
#endif
#if TRANS
static float tY[TRANS][2 * NN][2 * NN][2 * NN]; static int tn, tpg[NN], tsk; static u64 thit;
#endif
static const u32 *lpY0; static u64 nudged, nudgetry, nudgeit;
static const u32 *lpL; static int lpLen; static u64 lpit;                /* if lpL is set, only row types that still occur in this list are used */
static int score(const Node *N, u32 *y, int early) {
    int k = N->k, s = m - k, R = T - N->e, mx = k ? N->w[k - 1] : n, g = 0, c[NN] = {0}, pat[NN]; if (R - rmin * (s - 1) < mx) mx = R - rmin * (s - 1);
    int nt = n * (n - 1) * (n - 2) / 6; memset(y, 0, 4 * nt); if (mx < rmin) return 0;
    int cp[NN]; for (int j = 0; j < n; j++) { cp[j] = 0; for (int a = 0; a < k; a++) cp[j] |= (N->r[a] >> j & 1) << a; int i = 0; while (i < g && pat[i] != cp[j]) i++; if (i == g) pat[g++] = cp[j]; }
    for (int i = 0; i < g; i++) for (int j = i + 1; j < g; j++) if (pc(pat[j]) > pc(pat[i]) || (pc(pat[j]) == pc(pat[i]) && pat[j] < pat[i])) { int t = pat[i]; pat[i] = pat[j]; pat[j] = t; }
    for (int j = 0; j < n; j++) for (int i = 0; i < g; i++) if (pat[i] == cp[j]) { lpgr[j] = i; c[i]++; }
    /* row types */
    int left[NN + 1]; left[g] = 0; for (int i = g; i--;) left[i] = left[i + 1] + c[i];
    int nx = 0, a[NN], i = 0, w = 0; signed char u[NN + 1][64]; int np = 0, pa[64], pb[64]; for (int x = 0; x < k; x++) for (int z = 0; z < x && np < 64; z++) { pa[np] = x; pb[np++] = z; }
    memset(u, 0, sizeof u); a[0] = -1;
    if (lpL) {                                                           /* one representative per type: ones on the first columns of every group */
        u32 gm[NN] = {0}; int f[NN], q = 0, tw[NN][2]; for (int j = 0; j < n; j++) { int z = lpgr[j]; if (gm[z]) { tw[q][0] = 31 - __builtin_clz(gm[z]); tw[q++][1] = j; } gm[z] |= 1u << j; } (void)f;
        if (lpacap < lpLen) { lpacap = lpLen; lpA = realloc(lpA, (size_t)lpacap * NN); lpW = realloc(lpW, 4 * (size_t)lpacap); }
        for (int x = 0; x < lpLen; x++) { u32 r = lpL[x]; int ok = 1; for (int j = 0; j < q; j++) if ((r >> tw[j][1] & 1) && !(r >> tw[j][0] & 1)) { ok = 0; break; } if (!ok || pc(r) > mx) continue;
            for (int j = 0; j < g; j++) lpA[(size_t)nx * NN + j] = pc(r & gm[j]); lpW[nx++] = pc(r); }
        i = -1;
    }
    while (i >= 0) {
        if (i == g) { if (nx == lpacap) { lpacap = lpacap ? 2 * lpacap : 4096; lpA = realloc(lpA, (size_t)lpacap * NN); lpW = realloc(lpW, 4 * (size_t)lpacap); } for (int j = 0; j < g; j++) lpA[(size_t)nx * NN + j] = a[j]; lpW[nx++] = w; if (nx > 60000) return 0; i--; continue; }
        if (a[i] >= 0) w -= a[i]; a[i]++; int ok = a[i] <= c[i]; if (!ok) { i--; continue; } w += a[i]; if (w > mx) { w -= a[i]; a[i] = -1; i--; continue; }
        if (w + left[i + 1] < rmin) continue;
        for (int p = 0; p < np && ok; p++) { u[i + 1][p] = u[i][p] + ((pat[i] >> pa[p] & 1) && (pat[i] >> pb[p] & 1) ? a[i] : 0); ok = u[i + 1][p] <= 2; }
        if (!ok) { w -= a[i]; a[i] = -1; i--; continue; }
        a[++i] = -1;
    }
    L0.g = g; L0.nx = nx; if (!nx) return 0;
    /* constraints, one row of the table each */
    int X = (nx + 7) & ~7; long want = (long)(g * (g + 1) * (g + 2) / 6 + 3) * X; if (want > lpcap) { lpcap = want; _mm_free(lpV); lpV = _mm_malloc(4 * lpcap, 32); }
    static int px; if (X > px) { px = X; _mm_free(lpP); lpP = _mm_malloc(4l * px, 32); } if (!lpB) lpB = _mm_malloc(8l * MAXR * MAXR, 32);
    float *af = lpV; static float *A; static int ac; if (g * X > ac) { ac = g * X; _mm_free(A); A = _mm_malloc(4l * ac * 1, 32); } (void)af;
    for (int j = 0; j < g; j++) { float *z = A + (long)j * X; for (int x = 0; x < X; x++) z[x] = x < nx ? lpA[(size_t)x * NN + j] : 0; }
    int no = 0;
    for (int p = 0; p < g; p++) for (int q = p; q < g; q++) for (int r = q; r < g; r++) {
        int cov = pc(pat[p] & pat[q] & pat[r]); if (cov >= 2) continue; double z; float *v = lpV + (long)no * X, any = 0; const float *P = A + (long)p * X, *Q = A + (long)q * X, *U = A + (long)r * X;
        if (p == q && q == r) { z = ch(c[p], 3); if (!z) continue; float f = 1 / (6 * z); for (int x = 0; x < X; x++) { v[x] = P[x] * (P[x] - 1) * (P[x] - 2) * f; any += v[x]; } }
        else if (p == q) { z = ch(c[p], 2) * c[r]; if (!z) continue; float f = 1 / (2 * z); for (int x = 0; x < X; x++) { v[x] = P[x] * (P[x] - 1) * U[x] * f; any += v[x]; } }
        else if (q == r) { z = ch(c[q], 2) * c[p]; if (!z) continue; float f = 1 / (2 * z); for (int x = 0; x < X; x++) { v[x] = Q[x] * (Q[x] - 1) * P[x] * f; any += v[x]; } }
        else { z = (double)c[p] * c[q] * c[r]; float f = 1 / z; for (int x = 0; x < X; x++) { v[x] = P[x] * Q[x] * U[x] * f; any += v[x]; } }
        if (any == 0) continue; lpI[no][0] = p; lpI[no][1] = q; lpI[no][2] = r; lpsz[no] = z; lpb[no++] = 2 - cov; }
    L0.no = no; if (no + 1 > MAXR) return 0;
#if NUDGE
    if (lpY0) {
        static double mm[MAXR], gg[MAXR]; static float *V2; static long vc; long wv = (long)nx * ((no + 7) & ~7); int O = (no + 7) & ~7; if (wv > vc) { vc = wv; _mm_free(V2); V2 = _mm_malloc(4 * vc, 32); }
        for (int o = 0; o < no; o++) { const float *v = lpV + (long)o * X; for (int x = 0; x < nx; x++) V2[(long)x * O + o] = v[x]; }
        static double Y3[NN][NN][NN]; for (int p = 0; p < g; p++) for (int q = p; q < g; q++) for (int r = q; r < g; r++) Y3[p][q][r] = 0;
        int t = 0; for (int p = 0; p < n; p++) for (int q = p + 1; q < n; q++) for (int r = q + 1; r < n; r++, t++) { if (!lpY0[t]) continue; int d[3] = {lpgr[p], lpgr[q], lpgr[r]}, z; for (int j = 0; j < 2; j++) for (int l = 0; l < 2 - j; l++) if (d[l] > d[l + 1]) z = d[l], d[l] = d[l + 1], d[l + 1] = z; Y3[d[0]][d[1]][d[2]] += lpY0[t]; }
        for (int o = 0; o < no; o++) mm[o] = Y3[lpI[o][0]][lpI[o][1]][lpI[o][2]] / SC, gg[o] = 0;   /* sum over the orbit = average times its size */
        double bst = 1e30, tgt = R - 0.03; nudgetry++;
#if TRANS
        int key[NN]; if (k == tsk + 1) { for (int j = 0; j < n; j++) key[lpgr[j]] = 2 * tpg[j] + (N->r[k - 1] >> j & 1);
            static double m0[MAXR], mt[MAXR]; memcpy(m0, mm, 8 * no); double bl = 1e30;
            for (int j = -1; j < tn; j++) {
                if (j < 0) memcpy(mt, m0, 8 * no); else for (int o = 0; o < no; o++) { int a = key[lpI[o][0]], b = key[lpI[o][1]], c = key[lpI[o][2]], z; if (a > b) z = a, a = b, b = z; if (b > c) z = b, b = c, c = z; if (a > b) z = a, a = b, b = z; float v = tY[j][a][b][c]; mt[o] = v < 0 ? m0[o] : v * lpsz[o]; }
                for (int x = 0; x < X; x++) lpP[x] = x < nx ? lpW[x] : -1e9; double L = 0;
                for (int o = 0; o < no; o++) if (mt[o] > 0) { L += mt[o] * lpb[o]; __m256 f = _mm256_set1_ps(mt[o]); const float *v = lpV + (long)o * X; for (int x = 0; x < X; x += 8) _mm256_store_ps(lpP + x, _mm256_fnmadd_ps(f, _mm256_load_ps(v + x), _mm256_load_ps(lpP + x))); }
                float top = -1e9; for (int x = 0; x < nx; x++) if (lpP[x] > top) top = lpP[x]; L += s * (double)top; if (L < bl) { bl = L; memcpy(mm, mt, 8 * no); }
                if (bl < tgt + 0.01) { thit++; nudged++; memcpy(lpbest, mm, 8 * no); L0.st = 1; L0.val = bl; L0.iter = 0; goto write; }
            } }
#endif
        for (int z = 0; z < NUDGE; z++) {
            for (int x = 0; x < X; x++) lpP[x] = x < nx ? lpW[x] : -1e9; double L = 0;
            for (int o = 0; o < no; o++) if (mm[o] > 0) { L += mm[o] * lpb[o]; __m256 f = _mm256_set1_ps(mm[o]); const float *v = lpV + (long)o * X; for (int x = 0; x < X; x += 8) _mm256_store_ps(lpP + x, _mm256_fnmadd_ps(f, _mm256_load_ps(v + x), _mm256_load_ps(lpP + x))); }
            float top = -1e9; int e = 0; for (int x = 0; x < nx; x++) if (lpP[x] > top) top = lpP[x], e = x; L += s * (double)top; if (L < bst) { bst = L; memcpy(lpbest, mm, 8 * no); }
            nudgeit++; if (bst < tgt + 0.01) { nudged++; L0.st = 1; L0.val = bst; L0.iter = z; goto write; }
            const float *v = V2 + (long)e * O; double nn = 0; for (int o = 0; o < no; o++) { gg[o] = (lpb[o] - s * (double)v[o]) + DEFL * gg[o]; if (mm[o] <= 0 && gg[o] > 0) continue; nn += gg[o] * gg[o]; }
            double st = (L - tgt) / (nn + 1e-12); for (int o = 0; o < no; o++) { mm[o] -= st * gg[o]; if (mm[o] < 0) mm[o] = 0; }
        }
    }
#endif
    /* simplex: start with nothing placed; inverse kept by columns, unit columns are not stored */
    int M = no + 1, D = (M + 3) & ~3; static double mu[MAXR], xb[MAXR], al[MAXR] __attribute__((aligned(32))); static int inU[MAXR], Ul[MAXR]; int nu = 0; memset(inU, 0, 4 * M); memset(mu, 0, 8 * M);
    for (int j = 0; j < no; j++) xb[j] = lpb[j] + 1e-5 * (1 + (j * 7919 % 1009) / 1009.); xb[no] = s;
    double need = R + BIG * s, best = 1e30; int it; L0.st = 3;
    for (it = 0; it < 4000; it++) {
        int e = -1, slack = -1; double rc = 1e-7, neg = -1e-7; for (int q = 0; q < nu; q++) if (mu[Ul[q]] < neg) neg = mu[slack = Ul[q]];
        memset(al, 0, 8 * D);
        if (slack >= 0) { rc = -neg; memcpy(al, lpB + (long)slack * MAXR, 8 * M); }
        else {
            for (int x = 0; x < nx; x++) lpP[x] = lpW[x] + BIG; for (int x = nx; x < X; x++) lpP[x] = -1e9;
            double bd = 0; for (int q = 0; q < nu; q++) { int o = Ul[q]; if (o == no || mu[o] <= 0) continue; bd += mu[o] * lpb[o]; __m256 f = _mm256_set1_ps(mu[o]); const float *v = lpV + (long)o * X; for (int x = 0; x < X; x += 8) _mm256_store_ps(lpP + x, _mm256_fnmadd_ps(f, _mm256_load_ps(v + x), _mm256_load_ps(lpP + x))); }
            float top = -1e9; for (int x = 0; x < X; x++) if (lpP[x] > top) top = lpP[x]; for (int x = 0; x < nx; x++) if (lpP[x] == top) { e = x; break; }
            bd += s * (double)top; if (bd < best) { best = bd; memcpy(lpbest, mu, 8 * no); }
            if (early && best < need - 0.02) { L0.st = 1; break; }
            rc = top - mu[no]; if (rc < 1e-5) { L0.st = 0; break; }
            for (int o = 0; o < M; o++) { double v = o == no ? 1 : lpV[(long)o * X + e]; if (v == 0) continue; if (!inU[o]) al[o] += v; else { const double *z = lpB + (long)o * MAXR; __m256d f = _mm256_set1_pd(v); for (int q = 0; q < D; q += 4) _mm256_store_pd(al + q, _mm256_fmadd_pd(f, _mm256_load_pd(z + q), _mm256_load_pd(al + q))); } }
        }
        int r = -1; double th = 1e30; for (int q = 0; q < M; q++) if (al[q] > 1e-7) { double t = xb[q] / al[q]; if (t < th - 1e-12 || (t < th + 1e-12 && al[q] > al[r])) th = t, r = q; }
        if (r < 0) { L0.st = 2; break; }
        if (th < 0) th = 0; for (int q = 0; q < M; q++) xb[q] -= th * al[q]; xb[r] = th;
        if (!inU[r]) { double *z = lpB + (long)r * MAXR; memset(z, 0, 8 * D); z[r] = 1; inU[r] = 1; Ul[nu++] = r; }
        for (int q = 0; q < nu; q++) { double *z = lpB + (long)Ul[q] * MAXR; if (z[r] == 0) continue; double p = z[r] / al[r]; __m256d f = _mm256_set1_pd(p); for (int j = 0; j < D; j += 4) _mm256_store_pd(z + j, _mm256_fnmadd_pd(f, _mm256_load_pd(al + j), _mm256_load_pd(z + j))); z[r] = p; mu[Ul[q]] += rc * p; }
    }
    lpit += it; L0.iter = it; L0.val = best - BIG * s; if (best > 1e29) return 0;
    goto write; write:;
#if TRANS
    if (lpY0 && k == tsk + 1 && L0.iter > 0) { if (tn < TRANS) tn++; memmove(tY[1], tY[0], (tn - 1) * sizeof tY[0]); for (int a = 0; a < 2 * NN; a++) for (int b = a; b < 2 * NN; b++) for (int c = b; c < 2 * NN; c++) tY[0][a][b][c] = -1;
        int key[NN]; for (int j = 0; j < n; j++) key[lpgr[j]] = 2 * tpg[j] + (N->r[k - 1] >> j & 1);
        for (int o = 0; o < no; o++) { int a = key[lpI[o][0]], b = key[lpI[o][1]], c = key[lpI[o][2]], z; if (a > b) z = a, a = b, b = z; if (b > c) z = b, b = c, c = z; if (a > b) z = a, a = b, b = z; tY[0][a][b][c] = lpbest[o] / lpsz[o]; } }
#endif
    static double W3[NN][NN][NN]; for (int p = 0; p < g; p++) for (int q = p; q < g; q++) for (int r = q; r < g; r++) W3[p][q][r] = 0;
    for (int o = 0; o < no; o++) W3[lpI[o][0]][lpI[o][1]][lpI[o][2]] = lpbest[o] > 0 ? lpbest[o] / lpsz[o] : 0;
    int t = 0; for (int p = 0; p < n; p++) for (int q = p + 1; q < n; q++) for (int r = q + 1; r < n; r++, t++) { int d[3] = {lpgr[p], lpgr[q], lpgr[r]}, z; for (int j = 0; j < 2; j++) for (int l = 0; l < 2 - j; l++) if (d[l] > d[l + 1]) z = d[l], d[l] = d[l + 1], d[l + 1] = z; double v = W3[d[0]][d[1]][d[2]] * SC + .5; y[t] = v > 1500000 ? 1500000 : (u32)v; }
    return 1;
}
