/* Synthetic check that the root finders of rootscan.c land within 0.5 of the true integer root
   for P = Q(c,k2) across the whole range used (P up to ~1e51). */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
typedef long double LD;
static inline LD Qld(LD a, int k) { LD p = 1; for (int i = 0; i < k; i++) p *= (a + i); return p; }
static inline LD root_general(LD P, int k2) {
    LD lp = logl(P); LD x = expl(lp / k2) - (k2 - 1) / 2.0L; if (x < 0.5L) x = 0.5L;
    for (int it = 0; it < 60; it++) { LD f = -lp, d = 0;
        for (int i = 0; i < k2; i++) { f += logl(x + i); d += 1.0L / (x + i); }
        LD nx = x - f / d; if (nx < 0.01L) nx = 0.01L;
        if (fabsl(nx - x) < 1e-4L) { x = nx; break; } x = nx; }
    return x; }
int main(void) {
    srand48(1); LD worst = 0; long n = 0;
    for (int k2 = 4; k2 <= 41; k2++) {
        LD cmax = powl(1e51L, 1.0L / k2);
        for (int t = 0; t < 200000; t++) {
            LD c = (t < 1000) ? t + 1 : floorl(expl(drand48() * logl(cmax))) + 1;
            if (c > cmax) continue;
            LD P = Qld(c, k2), x;
            if (k2 == 4) { LD m = sqrtl(P + 1); x = (-3 + sqrtl(5 + 4 * m)) / 2; } else x = root_general(P, k2);
            LD e = fabsl(x - c); if (e > worst) worst = e; n++;
            if (e > 0.5L) printf("BAD k2=%d c=%.0Lf x=%.6Lf\n", k2, c, x);
        }
    }
    printf("tests=%ld worst |x-c|=%.3Le\n", n, worst);
}
