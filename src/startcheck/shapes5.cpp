// Independent rebuild of the 5-row start list. Shares no code and no method with src/rowsearch or src/speed.
//
// A 5-row shape (up to row and column order) is a count for each of the 32 column types (which of the 5 rows have a one there), summing to n,
// up to the 120 row orders. No 3x3 of ones  <=>  for every 3 rows, the columns containing all three number at most 2.
// "Heavy" types have >= 3 ones (16 types, every count <= 2), "light" types have 0..2 ones (16 types).
// Method: list all heavy parts, keep one per orbit of the 120 row orders, and complete each with every light part, one per orbit of the
// row orders that fix the heavy part. No row-by-row building, no hashing: keys are exact.
//
// Weight condition for a shape that starts an m x n grid with T ones, every row >= rmin, with the 5 heaviest rows first:
//   least row weight w >= rmin, the other m-5 rows have at most w ones each: e + (m-5) w >= T, and at least rmin each: e + (m-5) rmin <= T.
//
// usage: shapes5 m n T rmin count            number of shapes, and labelled count
//        shapes5 m n T rmin list out.bin     write every shape (5 x uint32 rows)
//        shapes5 m n T rmin cmp LIST out.bin compare with LIST (records of 16 uint32, first 5 = rows); shapes not in LIST go to out.bin
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <vector>
#include <algorithm>
#include <string>
#include <chrono>
using namespace std; typedef unsigned __int128 K; typedef uint32_t u32; typedef uint64_t u64;
static int m, n, T, rmin_, P[120][5], tp[120][32], heavy[16], light[16], slotH[32], slotL[32], np = 0;
static double now() { return chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count(); }
struct Cnt { int c[32]; };
static u32 hkey(const int *c, int p) { u32 k = 0; for (int i = 0; i < 16; i++) k |= (u32)c[heavy[i]] << 2 * slotH[tp[p][heavy[i]]]; return k; }          // heavy part after row order p
static K lkey(const int *c, int p) { K k = 0; for (int i = 0; i < 16; i++) k |= (K)c[light[i]] << 5 * slotL[tp[p][light[i]]]; return k; }
static K full(u32 h, K l) { return (K)h << 80 | l; }
static K canon(const int *c) { K b = ~(K)0; for (int p = 0; p < 120; p++) b = min(b, full(hkey(c, p), lkey(c, p))); return b; }
static void rowsof(const int *c, u32 *r) {                                 // rows, heaviest first
    int col = 0; memset(r, 0, 20); for (int t = 31; t >= 0; t--) for (int q = c[t]; q--; col++) for (int a = 0; a < 5; a++) if (t >> a & 1) r[a] |= 1u << col;
    stable_sort(r, r + 5, [](u32 a, u32 b) { return __builtin_popcount(a) > __builtin_popcount(b); });
}
static bool weights_ok(const int *w) { int e = 0, lo = 99; for (int a = 0; a < 5; a++) e += w[a], lo = min(lo, w[a]); return lo >= rmin_ && e + (m - 5) * lo >= T && e + (m - 5) * rmin_ <= T; }
static bool free33(const int *c) { for (int a = 0; a < 5; a++) for (int b = 0; b < a; b++) for (int d = 0; d < b; d++) { int q = 0, M = 1 << a | 1 << b | 1 << d; for (int t = 0; t < 32; t++) if ((t & M) == M) q += c[t]; if (q > 2) return false; } return true; }

static u64 nshape, nlab; static vector<K> L; static vector<char> hit; static FILE *out; static bool cmp_; static vector<int> stab; static u64 orbH, nmiss;
static void shape(int *c) {
    int w[5] = {0}; for (int t = 1; t < 32; t++) if (c[t]) for (int a = 0; a < 5; a++) if (t >> a & 1) w[a] += c[t];
    if (!weights_ok(w)) return;
    nlab += orbH; K k = lkey(c, 0); for (int p : stab) if (lkey(c, p) < k) return;                         // P[0] is the identity
    nshape++;
    if (cmp_) { K f = full(hkey(c, 0), k); auto it = lower_bound(L.begin(), L.end(), f); if (it != L.end() && *it == f) { hit[it - L.begin()] = 1; return; } nmiss++; }
    if (out) { u32 r[5]; rowsof(c, r); fwrite(r, 4, 5, out); }
}
// light part: i-th light type, left columns still to fill. order: empty, singles, pairs. e = ones so far, best possible e = e + 2*left
static void fill(int i, int left, int e, int need, int *c) {
    if (e + 2 * left < need) return;
    if (i == 15) { c[light[15]] = left; shape(c); c[light[15]] = 0; return; }
    int g = __builtin_popcount(light[i]);
    for (int q = 0; q <= left; q++) { c[light[i]] = q; fill(i + 1, left - q, e + g * q, need, c); } c[light[i]] = 0;
}
static void heavies(int i, int used, int *c, vector<Cnt> &H) {
    if (used > n) return;
    if (i == 16) { u32 k = hkey(c, 0); for (int p = 1; p < 120; p++) if (hkey(c, p) < k) return; Cnt x; memcpy(x.c, c, sizeof x.c); H.push_back(x); return; }
    for (int q = 0; q <= 2; q++) { c[heavy[i]] = q; if (q && !free33(c)) break; heavies(i + 1, used + q, c, H); } c[heavy[i]] = 0;
}
int main(int ac, char **av) {
    if (ac < 6) return 1; m = atoi(av[1]); n = atoi(av[2]); T = atoi(av[3]); rmin_ = atoi(av[4]); string mode = av[5]; double t0 = now();
    int q[5] = {0, 1, 2, 3, 4}; do memcpy(P[np++], q, sizeof q); while (next_permutation(q, q + 5));
    for (int p = 0; p < 120; p++) for (int t = 0; t < 32; t++) { tp[p][t] = 0; for (int a = 0; a < 5; a++) if (t >> a & 1) tp[p][t] |= 1 << P[p][a]; }
    int h = 0, l = 0; for (int g = 0; g <= 5; g++) for (int t = 0; t < 32; t++) if (__builtin_popcount(t) == g) { if (g >= 3) slotH[t] = h, heavy[h++] = t; else slotL[t] = l, light[l++] = t; }
    if (mode == "cmp") {
        cmp_ = true; FILE *f = fopen(av[6], "rb"); u32 r[16]; u64 bad = 0;
        while (fread(r, 4, 16, f) == 16) { int c[32] = {0}, w[5]; for (int j = 0; j < n; j++) { int t = 0; for (int a = 0; a < 5; a++) t |= (r[a] >> j & 1) << a; c[t]++; }
            for (int a = 0; a < 5; a++) w[a] = __builtin_popcount(r[a]), bad += r[a] >> n != 0; for (int a = 5; a < 16; a++) bad += r[a] != 0; bad += !free33(c) || !weights_ok(w); L.push_back(canon(c)); }
        fclose(f); sort(L.begin(), L.end()); u64 dup = 0; for (size_t i = 1; i < L.size(); i++) dup += L[i] == L[i - 1]; hit.assign(L.size(), 0);
        printf("list: %zu shapes, %llu breaking a rule, %llu repeated, %.1f s\n", L.size(), (unsigned long long)bad, (unsigned long long)dup, now() - t0); fflush(stdout); out = fopen(av[7], "wb");
    } else if (mode == "list") out = fopen(av[6], "wb");
    vector<Cnt> H; int c[32] = {0}; heavies(0, 0, c, H);
    // e + (m-5)*w >= T with w <= e/5 gives the least useful e
    int need = 0; while (need + (m - 5) * (need / 5) < T) need++;
    for (auto &x : H) {
        stab.clear(); u32 k = hkey(x.c, 0); int used = 0, e = 0; for (int p = 1; p < 120; p++) if (hkey(x.c, p) == k) stab.push_back(p); orbH = 120 / (stab.size() + 1);
        for (int i = 0; i < 16; i++) used += x.c[heavy[i]], e += x.c[heavy[i]] * __builtin_popcount(heavy[i]);
        fill(0, n - used, e, need, x.c);
    }
    if (out) fclose(out);
    printf("%zu heavy parts; %llu shapes, %llu with labelled rows, %.1f s\n", H.size(), (unsigned long long)nshape, (unsigned long long)nlab, now() - t0);
    if (cmp_) { u64 un = 0; for (char x : hit) un += !x; printf("in the list and rebuilt: %llu; in the list but not rebuilt: %llu; rebuilt but not in the list: %llu\n", (unsigned long long)(L.size() - un), (unsigned long long)un, (unsigned long long)nmiss); }
}
