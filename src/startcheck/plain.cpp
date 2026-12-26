// Test of prove5: repeats rule (1) for a few shapes in the plainest way (all 2^n rows, every column triple one by one), no shared code.
// usage: plain m n T rmin k SHAPES16 part parts   (weights on stdin)  prints: number, lam, "impossible" 0/1
#include <cstdio>
#include <cstdlib>
#include <vector>
#ifdef _WIN32
#include <io.h>
#include <fcntl.h>
#define BINARY(f) _setmode(_fileno(f), _O_BINARY)
#else
#define BINARY(f) (void)0
#endif
int main(int, char **v) {
    int m = atoi(v[1]), n = atoi(v[2]), T = atoi(v[3]), rm = atoi(v[4]), k = atoi(v[5]), part = atoi(v[7]), of = atoi(v[8]); BINARY(stdin);
    FILE *f = fopen(v[6], "rb"); unsigned r[16]; std::vector<unsigned> y(n * (n - 1) * (n - 2) / 6);
    for (int i = 0; fread(r, 4, 16, f) == 16; i++) if (i % of == part) {
        if (fread(y.data(), 4, y.size(), stdin) != y.size()) return 2;
        static long long Y[32][32][32]; long long A = 0, lam = -1; bool any = false; int t = 0, e = 0, lo = 99; for (int a = 0; a < k; a++) { int w = __builtin_popcount(r[a]); e += w; if (w < lo) lo = w; }
        for (int a = 0; a < n; a++) for (int b = a + 1; b < n; b++) for (int c = b + 1; c < n; c++) { int cov = 0; for (int q = 0; q < k; q++) cov += (r[q] >> a & r[q] >> b & r[q] >> c & 1); Y[a][b][c] = y[t++]; A += Y[a][b][c] * (2 - cov); }
        int s = m - k, R = T - e, mx = lo; if (R - rm * (s - 1) < mx) mx = R - rm * (s - 1);
        for (unsigned x = 0; x < 1u << n; x++) { int w = __builtin_popcount(x); if (w < rm || w > mx) continue; bool ok = true; for (int a = 0; a < k && ok; a++) for (int b = 0; b < a; b++) if (__builtin_popcount(x & r[a] & r[b]) > 2) { ok = false; break; } if (!ok) continue;
            int z[32], q = 0; for (int j = 0; j < n; j++) if (x >> j & 1) z[q++] = j; long long val = 100000ll * w; for (int a = 0; a < q; a++) for (int b = a + 1; b < q; b++) for (int c = b + 1; c < q; c++) val -= Y[z[a]][z[b]][z[c]]; if (!any || val > lam) lam = val; any = true; }
        printf("%d %lld %d\n", i, any ? lam : 0, !any || s * lam < 100000ll * R - A);
    }
}
