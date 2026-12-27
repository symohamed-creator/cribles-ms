/* Les cribles MS, encart VIII : la fonction de Möbius des entiers jusqu'à N, par crible segmenté.
   Sorties, à chaque puissance de 10 : M(x) = Σ_{n ≤ x} μ(n) (fonction de Mertens, contrôle) et
   C(x) = Σ_{n ≤ x} μ(n) μ(n + 1) (corrélation de Chowla à deux points).
   Usage : ./mobius N        gcc -O3 -march=native -fopenmp mobius.c -o mobius -lm */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#define S 100000ULL
int main(int argc, char **argv) {
    uint64_t N = (uint64_t)atof(argv[1]);
    uint64_t r = (uint64_t)sqrt((double)(N + 2)) + 2;
    char *c = calloc(r + 1, 1); uint32_t *P = malloc(sizeof(uint32_t) * r); uint64_t np = 0;
    for (uint64_t i = 2; i <= r; i++) if (!c[i]) { P[np++] = i; for (uint64_t j = i * i; j <= r; j += i) c[j] = 1; }
    uint64_t nseg = N / S;                       /* N multiple de S */
    long long *segM = calloc(nseg, sizeof(long long)), *segC = calloc(nseg, sizeof(long long));
    #pragma omp parallel for schedule(dynamic, 16)
    for (uint64_t s = 0; s < nseg; s++) {
        uint64_t lo = s * S + 1, len = S + 1;     /* n = lo .. lo + S (un de plus pour μ(n + 1)) */
        int8_t mu[S + 1]; uint64_t pr[S + 1];
        for (uint64_t i = 0; i < len; i++) { mu[i] = 1; pr[i] = 1; }
        for (uint64_t k = 0; k < np; k++) {
            uint64_t p = P[k], p2 = p * p;
            if (p2 > lo + S) {                    /* p ne peut plus diviser deux fois ; on le traite quand même */
            }
            uint64_t st = ((lo + p - 1) / p) * p;
            for (uint64_t m = st; m < lo + len; m += p) { mu[m - lo] = -mu[m - lo]; pr[m - lo] *= p; }
            if (p2 <= lo + S) {
                uint64_t st2 = ((lo + p2 - 1) / p2) * p2;
                for (uint64_t m = st2; m < lo + len; m += p2) mu[m - lo] = 0;
            }
        }
        long long sm = 0, sc = 0;
        for (uint64_t i = 0; i < len; i++) if (mu[i] && pr[i] < lo + i) mu[i] = -mu[i];   /* un facteur premier > √N */
        for (uint64_t i = 0; i < S; i++) { sm += mu[i]; sc += mu[i] * mu[i + 1]; }
        segM[s] = sm; segC[s] = sc;
    }
    /* petites valeurs par un calcul direct */
    long long M = 0, C = 0; uint64_t next = 10;
    {
        int8_t *m0 = malloc(100002); for (int i = 0; i < 100002; i++) m0[i] = 1; m0[0] = 0;
        for (int p = 2; p <= 100001; p++) {
            int isp = 1; for (int d = 2; d * d <= p; d++) if (p % d == 0) { isp = 0; break; }
            if (!isp) continue;
            for (int m = p; m <= 100001; m += p) m0[m] = -m0[m];
            for (long long m = (long long)p * p; m <= 100001; m += (long long)p * p) m0[m] = 0;
        }
        for (int x = 1; x < 100000; x++) { M += m0[x]; C += m0[x] * m0[x + 1]; if ((uint64_t)x == next) { printf("x %llu M %lld C %lld\n", (unsigned long long)next, M, C); next *= 10; } }
    }
    M = 0; C = 0; next = 100000;
    for (uint64_t s = 0; s < nseg; s++) {
        M += segM[s]; C += segC[s];
        if ((s + 1) * S == next) { printf("x %llu M %lld C %lld\n", (unsigned long long)next, M, C); next *= 10; }
    }
    return 0;
}
