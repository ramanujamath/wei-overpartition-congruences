/* overpartition_mod.c -- overpartition numbers pbar(n) mod m for 0 <= n <= N.
 *
 * Uses only the identity  Theta(-q) * sum pbar(n) q^n = 1,  Theta(-q) = 1 + 2 sum_{r>=1} (-1)^r q^{r^2},
 * i.e. pbar(n) = -2 sum_{r>=1} (-1)^r pbar(n - r^2)  (n >= 1), pbar(0) = 1.
 * No modular-form input is used.  Output: raw uint8 array of length N+1.
 *
 * usage: overpartition_mod N m outfile
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
int main(int argc, char **argv) {
    if (argc != 4) { fprintf(stderr, "usage: %s N m outfile\n", argv[0]); return 1; }
    long N = atol(argv[1]); int m = atoi(argv[2]);
    if (m < 2 || m > 255) { fprintf(stderr, "modulus must be in [2,255]\n"); return 1; }
    uint8_t *a = malloc(N + 1);
    if (!a) { fprintf(stderr, "out of memory\n"); return 1; }
    a[0] = 1;
    for (long n = 1; n <= N; n++) {
        long s = 0;               /* s = sum_{r>=1} (-1)^r a[n-r^2] */
        for (long r = 1; r * r <= n; r++) {
            if (r & 1) s -= a[n - r * r]; else s += a[n - r * r];
        }
        long v = (-2 * s) % m; if (v < 0) v += m;
        a[n] = (uint8_t)v;
    }
    FILE *f = fopen(argv[3], "wb");
    fwrite(a, 1, N + 1, f); fclose(f); free(a);
    return 0;
}
