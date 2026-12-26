// Independent search below given start shapes. Shares no code with src/rowsearch, src/speed or src/startcheck.
//
// TASK. Given k rows (start shape) of an m x n grid, find every way (up to column order) to add m-k rows such that there is no 3x3 of ones, the grid has
// exactly T ones, each added row has between rmin and w ones (w = least row weight of the start shape), each column has at least cmin ones.
//
// METHOD (rows are added in order of COST, not of weight, and there is no canonical-removal test).
// Node: rows placed so far, s rows to come with R ones, list L of all rows that may still come. Columns with the same entries in all placed rows form a class.
// 1. Whole-number weights y_t >= 0 on column triples, equal on triples of the same class pattern. If c_t placed rows contain t, at most 2-c_t later rows do, so
//    the later rows x satisfy sum y(x) <= A = sum y_t (2-c_t). With v(x) = SC|x| - y(x), lam = max v over L, cost(x) = lam - v(x) >= 0:
//    sum cost(x) = s lam - SC R + sum y(x) <= B = s lam - SC R + A.  B < 0: no completion. The weights come from a floating-point linear program;
//    any weights are valid, so rounding there cannot lose a grid.
// 2. Order the later rows by (cost, type), type = number of ones in each class. The cheapest one costs at most B/s. After choosing a row of cost c, the others
//    come at the same place in the order or later, and cost at most B - c - (s-2)c each.
// 3. Permuting columns inside classes changes neither the placed rows nor cost and type, so the next row may be taken with its ones first in each class.
// 4. L loses the rows with 3 ones in common with the new row and another placed row. New weights may be computed at any node (for its own L and classes):
//    the order restriction from above is already contained in L, which is closed under permutations inside the classes, so step 2 can start afresh.
//
// usage: indep m n T rmin cmin k shapes.bin words part parts limit_s lpdepth lpmin out     words = uint32 per record
//        writes out.found (rows in hex) and out.done (shape number, seconds, nodes, linear programs, grids, 1 finished / 0 stopped at the limit, root value)
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <cmath>
#include <vector>
#include <algorithm>
#include <chrono>
using namespace std; typedef uint32_t u32; typedef int64_t i64; typedef long long ll;
static int m, n, T, rmin_, cmin_, K0, lpdepth, lpmin; static double limit_, tstart; static bool stopped; static ll nodes, nlp, grids, pivots; static FILE *found;
static const i64 SC = 1 << 20; static const double UP = 20;                 // UP is added to each row's value, so that "at most s rows" may replace "exactly s rows"
static double now() { return chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count(); }
static inline int wt(u32 x) { return __builtin_popcount(x); }
static i64 ch(i64 a, int j) { return j == 1 ? a : j == 2 ? a * (a - 1) / 2 : a * (a - 1) * (a - 2) / 6; }

// ---------- linear program: max sum value(x) z(x), sum over x of a_t(x) z(x) <= b_t for class triples t, sum z <= s ----------
struct Con { int p, q, r; double b; i64 size, room; };                      // room = size * (2 - cover)
struct LP {
    int g; vector<Con> C; vector<vector<unsigned char>> cnt; vector<float> val; int nx; // cnt[group][type]
    vector<int> I, J; vector<double> lu, sol, y; vector<int> piv; vector<vector<float>> row; vector<vector<double>> col; double bound; vector<double> best;
    double a(int t, int x) const { if (!t) return 1; const Con &c = C[t]; int A = cnt[c.p][x], B = cnt[c.q][x], D = cnt[c.r][x];
        if (c.p == c.q) return c.q == c.r ? A * (A - 1) * (A - 2) / 6 : A * (A - 1) / 2 * D; return c.q == c.r ? A * (B * (B - 1) / 2) : A * B * D; }
    void rowvals(int t, vector<float> &f) const { f.resize(nx); if (!t) { fill(f.begin(), f.end(), 1.f); return; } const Con &c = C[t]; const unsigned char *A = cnt[c.p].data(), *B = cnt[c.q].data(), *D = cnt[c.r].data(); float *o = f.data();
        if (c.p == c.q && c.q == c.r) for (int x = 0; x < nx; x++) o[x] = A[x] * (A[x] - 1) * (A[x] - 2) / 6;
        else if (c.p == c.q) for (int x = 0; x < nx; x++) o[x] = A[x] * (A[x] - 1) / 2 * D[x]; else if (c.q == c.r) for (int x = 0; x < nx; x++) o[x] = B[x] * (B[x] - 1) / 2 * A[x]; else for (int x = 0; x < nx; x++) o[x] = A[x] * B[x] * D[x]; }
    bool factor() { int p = I.size(); lu.resize(p * p); piv.resize(p); for (int i = 0; i < p; i++) for (int j = 0; j < p; j++) lu[i * p + j] = col[j][I[i]];
        for (int k = 0; k < p; k++) { int b = k; for (int i = k + 1; i < p; i++) if (fabs(lu[i * p + k]) > fabs(lu[b * p + k])) b = i; if (fabs(lu[b * p + k]) < 1e-11) return false; piv[k] = b; if (b != k) swap_ranges(&lu[k * p], &lu[k * p] + p, &lu[b * p]);
            double d = 1 / lu[k * p + k]; for (int i = k + 1; i < p; i++) { double f = lu[i * p + k] *= d; if (f != 0) { double *u = &lu[i * p]; const double *v = &lu[k * p]; for (int j = k + 1; j < p; j++) u[j] -= f * v[j]; } } } return true; }
    void solve(vector<double> &x) const { int p = I.size(); for (int k = 0; k < p; k++) if (piv[k] != k) swap(x[k], x[piv[k]]); for (int i = 0; i < p; i++) { double t = x[i]; for (int j = 0; j < i; j++) t -= lu[i * p + j] * x[j]; x[i] = t; }
        for (int i = p; i--;) { double t = x[i]; for (int j = i + 1; j < p; j++) t -= lu[i * p + j] * x[j]; x[i] = t / lu[i * p + i]; } }
    void solveT(vector<double> &x) const { int p = I.size(); for (int i = 0; i < p; i++) { x[i] /= lu[i * p + i]; double t = x[i]; for (int j = i + 1; j < p; j++) x[j] -= lu[i * p + j] * t; } for (int i = p; i--;) { double t = x[i]; for (int j = 0; j < i; j++) x[j] -= lu[i * p + j] * t; }
        for (int k = p; k--;) if (piv[k] != k) swap(x[k], x[piv[k]]); }
    // returns when the bound is below stop, or at the optimum. best = weights of the lowest bound seen
    void run(int s, double stop) {
        int M = C.size(); I.clear(); J.clear(); row.clear(); col.clear(); bound = 1e30; best.assign(M, 0); vector<double> pb(M), slack(M), alpha, rate(M); vector<float> price(nx); vector<char> inI(M, 0);
        for (int t = 0; t < M; t++) pb[t] = C[t].b + 1e-5 * (1 + (t * 2654435761u >> 20) / 4096.);
        for (int it = 0; it < 6000; it++) {
            int p = I.size(); if (p && !factor()) return;
            y.resize(p); for (int j = 0; j < p; j++) y[j] = val[J[j]] ; if (p) solveT(y);                                         // y G = values of the basic rows
            sol.resize(p); for (int i = 0; i < p; i++) sol[i] = pb[I[i]]; if (p) solve(sol);
            int out = -1, q = -1; double worst = -1e-8; for (int i = 0; i < p; i++) if (y[i] < worst) worst = y[i], out = i;
            if (out < 0) {
                float *pr = price.data(); const float *vv = val.data(); for (int x = 0; x < nx; x++) pr[x] = vv[x]; double L = 0, y0 = 0;
                for (int i = 0; i < p; i++) { if (!I[i]) { y0 = y[i]; continue; } double yy = max(0., y[i]); L += yy * C[I[i]].b; float f = yy; const float *z = row[i].data(); for (int x = 0; x < nx; x++) pr[x] -= f * z[x]; }
                float top = -1e30f; for (int x = 0; x < nx; x++) top = max(top, pr[x]); L += s * (double)top;
                if (L < bound) { bound = L; fill(best.begin(), best.end(), 0); for (int i = 0; i < p; i++) best[I[i]] = max(0., y[i]); }
                if (bound < stop || top - y0 < 2e-5) return; for (int x = 0; x < nx; x++) if (pr[x] == top) { q = x; break; }
            }
            pivots++; alpha.assign(p, 0); vector<double> cq; if (q >= 0) { cq.resize(M); for (int t = 0; t < M; t++) cq[t] = a(t, q); for (int i = 0; i < p; i++) alpha[i] = cq[I[i]]; rate = cq; } else { alpha[out] = 1; fill(rate.begin(), rate.end(), 0); }
            if (p) solve(alpha); slack = pb;
            for (int j = 0; j < p; j++) { const double *z = col[j].data(); double f = sol[j], h = alpha[j]; for (int t = 0; t < M; t++) slack[t] -= f * z[t], rate[t] -= h * z[t]; }
            double th = 1e30, pv = 0; int lj = -1, lt = -1; for (int j = 0; j < p; j++) if (alpha[j] > 1e-8) { double z = max(0., sol[j]) / alpha[j]; if (z < th - 1e-12 || (z < th + 1e-12 && alpha[j] > pv)) th = z, lj = j, pv = alpha[j]; }
            for (int t = 0; t < M; t++) if (!inI[t] && rate[t] > 1e-8) { double z = max(0., slack[t]) / rate[t]; if (z < th - 1e-12 || (z < th + 1e-12 && rate[t] > pv)) th = z, lj = -1, lt = t, pv = rate[t]; }
            if (th > 1e29) return;
            auto dropI = [&](int i) { inI[I[i]] = 0; I.erase(I.begin() + i); row.erase(row.begin() + i); }; auto addI = [&](int t) { inI[t] = 1; I.push_back(t); row.emplace_back(); rowvals(t, row.back()); };
            if (lj >= 0) { if (q >= 0) J[lj] = q, col[lj] = move(cq); else { J.erase(J.begin() + lj); col.erase(col.begin() + lj); dropI(out); } }
            else { if (q >= 0) J.push_back(q), col.push_back(move(cq)); else dropI(out); addI(lt); }
        }
    }
};
// ---------- search ----------
struct Level { vector<u32> x; vector<i64> c; vector<int> ty; };            // allowed rows in order, their cost, their type rank
static Level lev[20]; static u32 rows_[20]; static LP lp; static double rootval; static vector<int> rankOf; static vector<i64> costOf; static i64 budget_[20];
// classes: columns are kept so that each class is an interval; bit c of tw = column c is in the same class as column c-1
static u32 classes(int k) { u32 tw = 0; for (int c = 1; c < n; c++) { bool same = true; for (int i = 0; i < k; i++) same &= (rows_[i] >> c & 1) == (rows_[i] >> (c - 1) & 1); if (same) tw |= 1u << c; } return tw; }
static inline bool first_in_class(u32 x, u32 tw) { return !(x & tw & ~(x << 1)); }
// computes weights for the node with k rows and the list V.x; fills costs, sorts V; returns false if there is no completion
static bool weigh(int k, int s, int R, Level &V, i64 &B, bool root) {
    nlp++; u32 tw = classes(k); int g = 0, cls[32], size[32] = {0}, at[32]; for (int c = 0; c < n; c++) { if (!(tw >> c & 1)) at[g++] = c; cls[c] = g - 1; size[g - 1]++; }
    u32 mul[32], mu = 1; for (int j = 0; j < g; j++) mul[j] = mu, mu *= size[j] + 1; static u32 lo[1 << 10], hi[1 << 10]; int h = n / 2; for (int half = 0; half < 2; half++) { u32 *t = half ? hi : lo; int o = half ? h : 0, w = half ? n - h : h; t[0] = 0; for (int x = 1; x < 1 << w; x++) t[x] = t[x & (x - 1)] + mul[cls[o + __builtin_ctz(x)]]; }
    auto key = [&](u32 x) { return lo[x & ((1u << h) - 1)] + hi[x >> h]; };
    vector<u32> rep; for (u32 x : V.x) if (first_in_class(x, tw)) rep.push_back(x);
    lp.g = g; lp.nx = rep.size(); lp.val.resize(lp.nx); lp.cnt.assign(g, vector<unsigned char>(lp.nx)); for (int i = 0; i < lp.nx; i++) lp.val[i] = wt(rep[i]) + UP; for (int j = 0; j < g; j++) { u32 M = ((1u << size[j]) - 1) << at[j]; for (int i = 0; i < lp.nx; i++) lp.cnt[j][i] = wt(rep[i] & M); }
    lp.C.assign(1, Con{0, 0, 0, (double)s, 0, 0});
    for (int p = 0; p < g; p++) for (int q = p; q < g; q++) for (int r = q; r < g; r++) { i64 z = p == r ? ch(size[p], 3) : p == q ? ch(size[p], 2) * size[r] : q == r ? size[p] * ch(size[q], 2) : (i64)size[p] * size[q] * size[r]; if (!z) continue;
        int cover = 0; for (int i = 0; i < k; i++) cover += rows_[i] >> at[p] & rows_[i] >> at[q] & rows_[i] >> at[r] & 1; if (cover > 2) return false; if (cover == 2) continue; lp.C.push_back({p, q, r, double(z * (2 - cover)), z, z * (2 - cover)}); }
    static const bool full = getenv("FULLROOT"); lp.run(s, root && full ? -1e30 : R + UP * s - 0.01); /* FULLROOT: test only */ if (root) rootval = lp.bound - UP * s;
    // from here on only whole numbers
    vector<i64> v(lp.nx); i64 A = 0, lam = INT64_MIN; for (int i = 0; i < lp.nx; i++) v[i] = SC * wt(rep[i]);
    for (size_t t = 1; t < lp.C.size(); t++) { i64 w = llround(lp.best[t] * SC); if (w <= 0) continue; const Con &c = lp.C[t]; A += w * c.room; const unsigned char *a = lp.cnt[c.p].data(), *b = lp.cnt[c.q].data(), *d = lp.cnt[c.r].data();
        for (int i = 0; i < lp.nx; i++) { i64 z = c.p == c.r ? ch(a[i], 3) : c.p == c.q ? ch(a[i], 2) * d[i] : c.q == c.r ? a[i] * ch(b[i], 2) : (i64)a[i] * b[i] * d[i]; v[i] -= w * z; } }
    for (i64 z : v) lam = max(lam, z); B = s * lam - SC * R + A; if (B < 0) return false;
    vector<int> o(lp.nx); for (int i = 0; i < lp.nx; i++) o[i] = i; sort(o.begin(), o.end(), [&](int a, int b) { return v[a] != v[b] ? v[a] > v[b] : a < b; });
    if (rankOf.size() < (1u << n)) rankOf.resize(1u << n), costOf.resize(1u << n);
    for (int i = 0; i < lp.nx; i++) { u32 z = key(rep[o[i]]); rankOf[z] = i; costOf[z] = lam - v[o[i]]; }
    vector<pair<int, u32>> z; z.reserve(V.x.size()); for (u32 x : V.x) { u32 q = key(x); if (costOf[q] <= B) z.push_back({rankOf[q], x}); } sort(z.begin(), z.end());
    V.x.resize(z.size()); V.c.resize(z.size()); V.ty.resize(z.size()); for (size_t i = 0; i < z.size(); i++) V.x[i] = z[i].second, V.ty[i] = z[i].first, V.c[i] = costOf[key(z[i].second)]; return true;
}
static void search(int k, int R, i64 B) {
    Level &V = lev[k]; int s = m - k; u32 tw = classes(k); size_t len = V.x.size(), same = 0;
    for (size_t i = 0; i < len; i++) {
        i64 c = V.c[i]; if (c * s > B) break; if (V.ty[i] != V.ty[same]) same = i; u32 r = V.x[i]; if (!first_in_class(r, tw)) continue;
        if (!(++nodes & 1023) && now() - tstart > limit_) stopped = true; if (stopped) return;
        int R2 = R - wt(r); rows_[k] = r;
        if (s == 1) { if (R2) continue; bool ok = true; for (int c = 0; c < n && ok; c++) { int d = 0; for (int j = 0; j < m; j++) d += rows_[j] >> c & 1; ok = d >= cmin_; } if (ok) { grids++; for (int j = 0; j < m; j++) fprintf(found, "%x ", rows_[j]); fprintf(found, "\n"); } continue; }
        if (R2 < rmin_ * (s - 1)) continue;
        u32 I[20]; int q = 0; for (int j = 0; j < k; j++) if (wt(r & rows_[j]) >= 3) I[q++] = r & rows_[j];
        i64 top = B - c - (s - 2) * c; size_t end = upper_bound(V.c.begin() + i, V.c.end(), top) - V.c.begin(); Level &U = lev[k + 1]; size_t N = end - same; U.x.resize(N); U.c.resize(N); U.ty.resize(N);
        static unsigned char bad[1 << 20]; const u32 *src = &V.x[same]; memset(bad, 0, N); for (int j = 0; j < q; j++) { u32 M = I[j]; for (size_t t = 0; t < N; t++) { u32 z = src[t] & M; z &= z - 1; z &= z - 1; bad[t] |= z != 0; } }
        size_t w = 0; for (size_t t = 0; t < N; t++) { U.x[w] = src[t]; U.c[w] = V.c[same + t]; U.ty[w] = V.ty[same + t]; w += !bad[t]; }
        U.x.resize(w); U.c.resize(w); U.ty.resize(w); if (2 * w < size_t(s - 1)) continue;                                       // a row can occur at most twice
        i64 B2 = B - c; if (k + 1 - K0 <= lpdepth && (int)w >= lpmin && !weigh(k + 1, s - 1, R2, U, B2, false)) continue;
        search(k + 1, R2, B2); if (stopped) return;
    }
}
int main(int ac, char **av) {
    if (ac < 15) return 1; m = atoi(av[1]); n = atoi(av[2]); T = atoi(av[3]); rmin_ = atoi(av[4]); cmin_ = atoi(av[5]); K0 = atoi(av[6]); int words = atoi(av[8]), part = atoi(av[9]), parts = atoi(av[10]); limit_ = atof(av[11]); lpdepth = atoi(av[12]); lpmin = atoi(av[13]);
    FILE *f = fopen(av[7], "rb"); char nm[600]; snprintf(nm, 600, "%s.found", av[14]); found = fopen(nm, "w"); snprintf(nm, 600, "%s.done", av[14]); FILE *g = fopen(nm, "w"); vector<u32> r(words); ll tot = 0, un = 0, gr = 0; double t0 = now(); if (!f || !found || !g || rmin_ < 3) return 2;
    for (ll id = 0; fread(r.data(), 4, words, f) == (size_t)words; id++) if (id % parts == part) {
        tstart = now(); nodes = nlp = grids = 0; stopped = false; rootval = -1; int e = 0, lo = 99; for (int i = 0; i < K0; i++) e += wt(r[i]), lo = min(lo, wt(r[i]));
        vector<int> ord(n); for (int c = 0; c < n; c++) ord[c] = c; auto pat = [&](int c) { int t = 0; for (int i = 0; i < K0; i++) t |= (r[i] >> c & 1) << i; return t; }; stable_sort(ord.begin(), ord.end(), [&](int a, int b) { return pat(a) > pat(b); });
        for (int i = 0; i < K0; i++) { rows_[i] = 0; for (int c = 0; c < n; c++) rows_[i] |= (r[i] >> ord[c] & 1) << c; }
        int s = m - K0, R = T - e, mx = min(lo, R - rmin_ * (s - 1)); Level &V = lev[K0]; V.x.clear(); u32 I[64]; int q = 0; for (int i = 0; i < K0; i++) for (int j = 0; j < i; j++) if (wt(rows_[i] & rows_[j]) >= 3) I[q++] = rows_[i] & rows_[j];
        for (u32 x = 0; x < 1u << n; x++) { int w = wt(x); if (w < rmin_ || w > mx) continue; bool ok = true; for (int j = 0; j < q && ok; j++) ok = wt(x & I[j]) <= 2; if (ok) V.x.push_back(x); }
        i64 B = 0; if (!V.x.empty() && weigh(K0, s, R, V, B, true)) search(K0, R, B);
        fprintf(g, "%lld,%.4f,%lld,%lld,%lld,%d,%.4f\n", id, now() - tstart, nodes, nlp, grids, !stopped, rootval); fflush(g); tot++; un += stopped; gr += grids;
    }
    fclose(found); fclose(g); printf("%lld shapes, %lld stopped at the limit, %lld grids, %.1f s, %lld pivots\n", tot, un, gr, now() - t0, pivots);
}
