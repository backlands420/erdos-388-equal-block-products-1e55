/* Independent check for Erdos #388 equalities Q(a1,k1)=Q(a2,k2), k1>k2>=4, P<=B.
 * Method: for every block (a1,k1) with k1>=5 and P=Q(a1,k1)<=B, and every k2 in [4,k1-1],
 * solve Q(x,k2)=P for real x>0 in long double (closed form for k2=4, Newton otherwise),
 * then test integers c in [round(x)-2, round(x)+2]:
 *   long-double filter (rel. diff < 1e-13; true equality gives rel diff < ~1e-17),
 *   then exact GMP comparison.
 * Usage: rootscan LOG10B [threads]
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <gmp.h>
#include <omp.h>

typedef long double LD;
static LD B;
static int nfound = 0;

static inline LD Qld(LD a, int k) { LD p = 1; for (int i = 0; i < k; i++) p *= (a + i); return p; }

static void Qmpz(mpz_t r, unsigned long long a, int k) {
    mpz_set_ui(r, 1);
    for (int i = 0; i < k; i++) mpz_mul_ui(r, r, a + i);
}

static void exact_check(unsigned long long a1, int k1, long long c, int k2, LD P) {
    if (c < 1) return;
    mpz_t x, y; mpz_init(x); mpz_init(y);
    Qmpz(x, a1, k1); Qmpz(y, (unsigned long long)c, k2);
    if (mpz_cmp(x, y) == 0) {
        unsigned long long e1 = a1 + k1 - 1, e2 = c + k2 - 1;
        int disjoint = (e1 < (unsigned long long)c) || (e2 < a1);
        #pragma omp critical
        {
            nfound++;
            printf("FOUND [%llu..%llu] = [%lld..%llu]  k1=%d k2=%d  %s  P=", a1, e1, c, e2, k1, k2,
                   disjoint ? "DISJOINT" : "overlap");
            mpz_out_str(stdout, 10, x); printf("\n"); fflush(stdout);
        }
    }
    mpz_clear(x); mpz_clear(y);
}

static inline void test_cands(unsigned long long a1, int k1, LD P, LD x, int k2) {
    long long r = llroundl(x);
    for (long long c = r - 2; c <= r + 2; c++) {
        if (c < 1) continue;
        LD q = Qld((LD)c, k2);
        if (fabsl(q - P) <= 1e-13L * P) exact_check(a1, k1, c, k2, P);
    }
}

static inline LD root_general(LD P, int k2) {
    /* y = x + (k2-1)/2 ; Q(x) <= y^k2, start at y0 = P^(1/k2), Newton on f(x)=log Q(x)-log P */
    LD lp = logl(P);
    LD x = expl(lp / k2) - (k2 - 1) / 2.0L;
    if (x < 0.5L) x = 0.5L;
    for (int it = 0; it < 60; it++) {
        LD f = -lp, d = 0;
        for (int i = 0; i < k2; i++) { f += logl(x + i); d += 1.0L / (x + i); }
        LD nx = x - f / d;
        if (nx < 0.01L) nx = 0.01L;
        if (fabsl(nx - x) < 1e-4L) { x = nx; break; }
        x = nx;
    }
    return x;
}

int main(int argc, char **argv) {
    double lb = atof(argv[1]);
    int th = argc > 2 ? atoi(argv[2]) : 1;
    omp_set_num_threads(th);
    B = powl(10.0L, (LD)lb);
    LD Bslack = B * (1 + 1e-15L);
    printf("B = 10^%g\n", lb);
    for (int k1 = 5; ; k1++) {
        if (Qld(1, k1) > Bslack) break;
        /* largest a with Q(a,k1) <= B */
        unsigned long long amax = (unsigned long long)(powl(B, 1.0L / k1)) + 2;
        while (amax > 1 && Qld((LD)amax, k1) > Bslack) amax--;
        unsigned long long cnt = 0;
        double t0 = omp_get_wtime();
        #pragma omp parallel for schedule(dynamic, 1 << 16) reduction(+:cnt)
        for (unsigned long long a1 = 1; a1 <= amax; a1++) {
            LD P = Qld((LD)a1, k1);
            cnt++;
            for (int k2 = 4; k2 < k1; k2++) {
                LD x;
                if (k2 == 4) {
                    /* Q(x,4) = (x^2+3x+1)^2 - 1 */
                    LD m = sqrtl(P + 1);
                    x = (-3 + sqrtl(5 + 4 * m)) / 2;
                } else x = root_general(P, k2);
                test_cands(a1, k1, P, x, k2);
            }
        }
        printf("k1=%d blocks=%llu (a1<=%llu) time=%.1fs\n", k1, cnt, amax, omp_get_wtime() - t0);
        fflush(stdout);
    }
    printf("total found=%d\n", nfound);
    return 0;
}
