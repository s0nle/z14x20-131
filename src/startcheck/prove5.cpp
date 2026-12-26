// Second half of the start-list check: proves that shapes missing from the list cannot be completed to a valid grid
// (m x n, T ones, no 3x3 of ones, rows >= rmin, rows added later are never heavier than the rows of the shape).
//
// PROOF USED. Let Q be a shape with k rows, s = m-k rows to come with R = T-e(Q) ones. Take any whole numbers y_t >= 0, one per column triple t.
// If cov_t rows of Q contain t, then at most 2-cov_t later rows do. So the sum over later rows x of y(x) = sum_{t in x} y_t is at most A = sum_t y_t (2-cov_t).
// Put v(x) = SC|x| - y(x). Then sum_x v(x) >= SC*R - A. Let lam = largest v(x) over all rows x that may still come:
// weight in [rmin, min(least weight in Q, R - rmin(s-1))] and at most 2 ones in common with any two rows of Q.
//   (1) if s*lam < SC*R - A, Q has no completion;
//   (2) if (s-1)*lam + v(r) < SC*R - A, Q has no completion that uses the row r. So the shape Q+r is impossible.
// Any y is allowed, so the program that suggests them (hint.c) need not be trusted. All arithmetic here is in 64-bit whole numbers.
//
// usage: prove5 group m n T rmin SHAPES opt Q.bin Y.bin       SHAPES: 5 uint32 each, heaviest first. Q = shape without its opt-th least-weight row (distinct Q only)
//        prove5 parent m n T rmin Q.bin Y.bin part parts LEFT  weights for Q on stdin; writes the numbers of the shapes not proved to LEFT
//        prove5 direct m n T rmin SHAPES16 part parts LEFT     rule (1) on the 5-row shapes themselves
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <vector>
#include <algorithm>
#include <string>
#ifdef _WIN32
#include <io.h>
#include <fcntl.h>
#define BINARY(f) _setmode(_fileno(f), _O_BINARY)
#else
#define BINARY(f) (void)0
#endif
using namespace std; typedef uint32_t u32; typedef int64_t i64; typedef unsigned __int128 K;
static const i64 SC = 100000; static int m, n, T, rmin_;
static int wt(u32 x) { return __builtin_popcount(x); }
struct Bound {
    int k, g, s, mx, pat[20], c[20], rep[20][3]; i64 R, A, lam; vector<i64> W; int a[20], cur[16]; bool any;
    i64 &w(int p, int q, int r) { return W[(p * g + q) * g + r]; }
    static i64 ch(i64 a, int j) { return j == 1 ? a : j == 2 ? a * (a - 1) / 2 : a * (a - 1) * (a - 2) / 6; }
    int tri(int a, int b, int c) const { // position of the column triple a<b<c in the order a, b, c
        int t = 0; for (int i = 0; i < a; i++) t += (n - 1 - i) * (n - 2 - i) / 2; for (int j = a + 1; j < b; j++) t += n - 1 - j; return t + c - b - 1; }
    i64 value(const int *a) {                                                // v(x) for a row with a[i] ones in group i
        i64 v = 0; for (int p = 0; p < g; p++) if (a[p]) { v += SC * a[p] - w(p, p, p) * ch(a[p], 3);
            for (int q = p + 1; q < g; q++) if (a[q]) { v -= w(p, p, q) * ch(a[p], 2) * a[q] + w(p, q, q) * a[p] * ch(a[q], 2); for (int r = q + 1; r < g; r++) if (a[r]) v -= w(p, q, r) * a[p] * a[q] * a[r]; } }
        return v; }
    // all rows that may still come, one per type; v = value of the groups chosen so far
    void walk(int i, int weight, int left, i64 v) {
        if (weight + left < rmin_) return;
        if (i == g) { if (!any || v > lam) lam = v; any = true; return; }
        i64 lin = 0, quad = 0;                                               // cost of one / of a pair of ones in group i together with the earlier ones
        for (int p = 0; p < i; p++) if (a[p]) { lin += w(p, p, i) * ch(a[p], 2); quad += w(p, i, i) * a[p]; for (int q = p + 1; q < i; q++) if (a[q]) lin += w(p, q, i) * a[p] * a[q]; }
        int save[16]; memcpy(save, cur, sizeof cur);
        for (int x = 0; x <= c[i] && weight + x <= mx; x++) {
            if (x) { bool ok = true; int z = 0; for (int e = 0; e < k; e++) for (int f = 0; f < e; f++, z++) if ((pat[i] >> e & 1) && (pat[i] >> f & 1) && ++cur[z] > 2) ok = false; if (!ok) break; }
            a[i] = x; walk(i + 1, weight + x, left - c[i], v + SC * x - lin * x - quad * ch(x, 2) - w(i, i, i) * ch(x, 3));
        }
        a[i] = 0; memcpy(cur, save, sizeof cur);
    }
    void make(const u32 *r, int k_, const u32 *y) {
        k = k_; s = m - k; int e = 0, lo = 99; for (int i = 0; i < k; i++) e += wt(r[i]), lo = min(lo, wt(r[i])); R = T - e; mx = (int)min<i64>(lo, R - rmin_ * (s - 1)); g = 0;
        for (int j = 0; j < n; j++) { int t = 0, i = 0; for (int b = 0; b < k; b++) t |= (r[b] >> j & 1) << b; while (i < g && pat[i] != t) i++; if (i == g) pat[g] = t, c[g++] = 0; if (c[i] < 3) rep[i][c[i]] = j; c[i]++; }
        W.assign(g * g * g, 0); A = 0;
        for (int p = 0; p < g; p++) for (int q = p; q < g; q++) for (int z = q; z < g; z++) {
            int f[3] = {rep[p][0], rep[q][q == p], rep[z][(z == p) + (z == q)]}; i64 cnt;
            if (p == q && q == z) cnt = ch(c[p], 3); else if (p == q) cnt = ch(c[p], 2) * c[z]; else if (q == z) cnt = c[p] * ch(c[q], 2); else cnt = (i64)c[p] * c[q] * c[z];
            if (!cnt) continue; sort(f, f + 3); i64 yy = y[tri(f[0], f[1], f[2])]; int cov = wt(pat[p] & pat[q] & pat[z]); if (cov > 2) { puts("bad shape"); exit(3); }
            w(p, q, z) = yy; A += yy * cnt * (2 - cov); }
        memset(a, 0, sizeof a); memset(cur, 0, sizeof cur); any = false; lam = 0; walk(0, 0, n, 0);
    }
    bool dead() const { return !any || s * lam < SC * R - A; }                               // rule (1)
    bool dead(i64 v) const { return !any || (s - 1) * lam + v < SC * R - A; }                // rule (2)
};
struct Rec { K key; unsigned char a[16]; u32 id; };
int main(int ac, char **av) {
    string mode = av[1]; m = atoi(av[2]); n = atoi(av[3]); T = atoi(av[4]); rmin_ = atoi(av[5]); (void)ac;
    if (mode == "group") {
        FILE *f = fopen(av[6], "rb"); int opt = atoi(av[7]); u32 r[5]; vector<Rec> v; int P[24][4], np = 0, q[4] = {0, 1, 2, 3}; do memcpy(P[np++], q, sizeof q); while (next_permutation(q, q + 4));
        int mp[24][16]; for (int p = 0; p < 24; p++) for (int t = 0; t < 16; t++) { mp[p][t] = 0; for (int b = 0; b < 4; b++) mp[p][t] |= (t >> b & 1) << P[p][b]; }
        u32 id = 0; for (; fread(r, 4, 5, f) == 5; id++) {
            int lo = 99, seen = 0, drop = -1; for (u32 x : r) lo = min(lo, wt(x)); for (int i = 4; i >= 0; i--) if (wt(r[i]) == lo && seen++ == opt) drop = i; if (drop < 0) continue;
            int c[16] = {0}, a[16] = {0}; for (int j = 0; j < n; j++) { int t = 0, b = 0; for (int i = 0; i < 5; i++) if (i != drop) t |= (r[i] >> j & 1) << b++; c[t]++; a[t] += r[drop] >> j & 1; }
            Rec z; z.key = ~(K)0; int bp = 0; for (int p = 0; p < 24; p++) { K x = 0; for (int t = 0; t < 16; t++) x |= (K)c[t] << 5 * mp[p][t]; if (x < z.key) z.key = x, bp = p; }
            for (int t = 0; t < 16; t++) z.a[mp[bp][t]] = a[t]; z.id = id; v.push_back(z); }
        fclose(f); sort(v.begin(), v.end(), [](const Rec &a, const Rec &b) { return a.key < b.key || (a.key == b.key && a.id < b.id); });
        FILE *Q = fopen(av[8], "wb"), *Y = fopen(av[9], "wb"); u32 nq = 0;                   // Y record: number of its Q, its own number, ones of the fifth row in each of the 16 column types
        for (size_t i = 0; i < v.size(); i++) {
            if (!i || v[i].key != v[i - 1].key) { u32 R[16] = {0}; int col = 0; for (int t = 0; t < 16; t++) for (int q = (int)(v[i].key >> 5 * t & 31); q--; col++) for (int b = 0; b < 4; b++) R[b] |= (u32)(t >> b & 1) << col;
                stable_sort(R, R + 4, [](u32 a, u32 b) { return wt(a) > wt(b); }); for (int t = 0; t < 16; t++) if (v[i].key >> 5 * t & 31) R[15] |= 1u << t; fwrite(R, 4, 16, Q); nq++; }
            u32 h[2] = {nq - 1, v[i].id}; fwrite(h, 4, 2, Y); fwrite(v[i].a, 1, 16, Y); }
        fclose(Q); fclose(Y); printf("%u shapes, %zu with this choice of row, %u different 4-row shapes\n", id, v.size(), nq); return 0;
    }
    BINARY(stdin); int nt = n * (n - 1) * (n - 2) / 6; vector<u32> y(nt); u32 r[16]; Bound B; FILE *Q = fopen(av[6], "rb"); i64 done = 0, dead = 0, all = 0, left = 0;
    if (mode == "parent") {
        // the rows of Q were re-sorted by weight, so the fifth row is turned back into columns: column order is the one written by 'group' (types 0..15 in turn)
        FILE *Y = fopen(av[7], "rb"); int part = atoi(av[8]), of = atoi(av[9]); FILE *L = fopen(av[10], "wb"); struct { u32 q, id; unsigned char a[16]; } h; bool have = fread(&h, 24, 1, Y) == 1; vector<int> len(16);
        for (u32 i = 0; fread(r, 4, 16, Q) == 16; i++) {
            bool mine = (int)(i % of) == part; if (mine) { if (fread(y.data(), 4, nt, stdin) != (size_t)nt) { puts("PROBLEM: weights missing"); return 2; } B.make(r, 4, y.data()); done++; dead += B.dead(); }
            for (; have && h.q == i; have = fread(&h, 24, 1, Y) == 1) if (mine) {
                all++; int w5 = 0, a[20] = {0}; for (int t = 0; t < 16; t++) w5 += h.a[t];
                // columns with equal patterns in Q form the blocks of 'group' in turn; walk over blocks and their column types
                int col = 0, blk = 0, bad = 0; vector<int> seq; for (int j = 0; j < n; j++) { int t = 0; for (int b = 0; b < 4; b++) t |= (r[b] >> j & 1) << b; if (!j || t != seq.back()) seq.push_back(t); }
                // h.a has an entry for every type, also the empty ones; the non-empty ones are recovered from the type numbers stored in the unused words of Q
                (void)blk; (void)col; for (int t = 0, z = 0; t < 16; t++) { if (!(r[15] >> t & 1)) { bad |= h.a[t] != 0; continue; } int i2 = 0; while (i2 < B.g && B.pat[i2] != seq[z]) i2++; a[i2] = h.a[t]; bad |= h.a[t] > B.c[i2]; z++; }
                int sum = 0; for (int p = 0; p < B.g; p++) sum += a[p]; if (bad || sum != w5 || w5 > B.mx || w5 < rmin_) { puts("PROBLEM: shape does not fit its 4-row part"); return 2; }
                if (!B.dead(B.value(a))) { fwrite(&h.id, 4, 1, L); left++; } }
        }
        fclose(L); printf("%lld four-row shapes, %lld impossible as a whole; %lld five-row shapes, %lld not proved here\n", (long long)done, (long long)dead, (long long)all, (long long)left); return 0;
    }
    int part = atoi(av[7]), of = atoi(av[8]); FILE *L = fopen(av[9], "wb");
    for (u32 i = 0; fread(r, 4, 16, Q) == 16; i++) if ((int)(i % of) == part) { if (fread(y.data(), 4, nt, stdin) != (size_t)nt) { puts("PROBLEM: weights missing"); return 2; } B.make(r, 5, y.data()); done++; if (!B.dead()) { fwrite(&i, 4, 1, L); left++; } }
    fclose(L); printf("%lld five-row shapes, %lld not proved\n", (long long)done, (long long)left);
}
