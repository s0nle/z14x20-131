/* Suggests weights for prove5.cpp. NOTHING from here is trusted: prove5 checks every proof itself in whole numbers, and bad weights can only make a proof fail.
   Reads shapes (records of 16 uint32, k rows used), writes 1140 (= C(n,3)) uint32 weights per shape to stdout.   usage: hint m n T rmin k shapes.bin part parts early */
#define main fast_main
#include "../speed/fast.c"
#undef main
#ifdef _WIN32
#include <io.h>
#include <fcntl.h>
#define BINARY(f) _setmode(_fileno(f), _O_BINARY)
#else
#define BINARY(f) (void)0
#endif
int main(int ac, char **av) {
    m = atoi(av[1]); n = atoi(av[2]); T = atoi(av[3]); rmin = atoi(av[4]); int k = atoi(av[5]), part = atoi(av[7]), of = atoi(av[8]), early = atoi(av[9]); (void)ac;
    BINARY(stdout); FILE *f = fopen(av[6], "rb"); u32 r[16]; int nt = n * (n - 1) * (n - 2) / 6; u32 *y = malloc(4 * n * n * n);
    for (long i = 0; fread(r, 4, 16, f) == 16; i++) if (i % of == part) { Node N; build(r, k, &N); if (!score(&N, y, early)) memset(y, 0, 4 * nt); fwrite(y, 4, nt, stdout); }
    return 0;
}
