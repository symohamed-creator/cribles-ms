/*
 * familles.c — Les cribles MS, partie 4, encart IV : chaque famille a sa poussière.
 * Compte, pour p <= X, les membres des familles (p, p+2), (p, p+4), (p, p+6), (p, 2p+1),
 * (p, p+2, p+6), (p, p+4, p+6), (p, p+2, p+6, p+8) et (p, p+2, p+4), par décade de p ;
 * et, marche par marche (p_m² < p < p+h < p_{m+1}²), les paires de jumeaux, cousins, sexy.
 * Crible d'Ératosthène segmenté sur les impairs, OpenMP.
 * gcc -O3 -march=native -fopenmp familles.c -o familles -lm ; ./familles 1e10
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif

#define NF 8
static const char *NOM[NF] = {"jumeaux(p,p+2)", "cousins(p,p+4)", "sexy(p,p+6)", "sophie(p,2p+1)",
                              "triplet(p,p+2,p+6)", "triplet(p,p+4,p+6)", "quadruplet(p,p+2,p+6,p+8)",
                              "triplet(p,p+2,p+4)"};
#define S (1u << 20)                 /* impairs par segment */
#define NDEC 13

static uint32_t *base; static size_t nb_base;
static uint64_t *carres; static size_t nb_marches;   /* carres[m] = p_m², p_0 = 2 */

/* marque comme composés les multiples des premiers de base dans les impairs lo, lo+2, ..., lo+2(len-1) */
static void cribler(uint8_t *t, uint64_t lo, uint64_t len) {
    memset(t, 1, len);
    const uint64_t hi = lo + 2 * len;
    for (size_t i = 0; i < nb_base; i++) {
        uint64_t p = base[i];
        if (p * p >= hi) break;
        uint64_t m = (lo + p - 1) / p * p;
        if (!(m & 1)) m += p;
        if (m < p * p) m = p * p;
        for (; m < hi; m += 2 * p) t[(m - lo) >> 1] = 0;
    }
    if (lo == 1) t[0] = 0;
}

static int lire(const char *s, uint64_t *v) {
    char *f; long double x = strtold(s, &f);
    if (*f || x < 10 || x > 1e15) return 0;
    *v = (uint64_t)x; return 1;
}

int main(int argc, char **argv) {
    uint64_t X;
    if (argc != 2 || !lire(argv[1], &X)) { fprintf(stderr, "usage : familles X\n"); return 2; }
    uint64_t B = (uint64_t)sqrt(2.0 * (double)X + 20.0) + 2;
    uint8_t *c = calloc(B + 1, 1); base = malloc(sizeof(uint32_t) * (B / 2 + 10));
    for (uint64_t i = 3; i <= B; i += 2) if (!c[i]) { base[nb_base++] = (uint32_t)i; for (uint64_t j = i * i; j <= B; j += 2 * i) c[j] = 1; }
    /* marches : premiers jusqu'à sqrt(X) + 1, carrés */
    uint64_t R = (uint64_t)sqrt((double)X) + 2;
    carres = malloc(sizeof(uint64_t) * (R + 2)); carres[nb_marches++] = 4;
    for (uint64_t i = 3; i <= R + 1000; i += 2) { int pr = 1; for (uint64_t d = 3; d * d <= i; d += 2) if (i % d == 0) { pr = 0; break; } if (pr) carres[nb_marches++] = i * i; if (i * i > X + 100) break; }
    free(c);
    const uint64_t nseg = (X + 2 * (uint64_t)S - 1) / (2 * (uint64_t)S) + 1;
    static uint64_t tot[NF][NDEC];
    uint32_t *marche_tot = calloc(3 * nb_marches, sizeof(uint32_t));
#pragma omp parallel
    {
        uint8_t *t = malloc(S + 8), *g = malloc(2 * S + 8);
        uint64_t loc[NF][NDEC]; memset(loc, 0, sizeof loc);
        uint32_t *mloc = calloc(3 * nb_marches, sizeof(uint32_t));
#pragma omp for schedule(dynamic, 1)
        for (uint64_t sgm = 0; sgm < nseg; sgm++) {
            const uint64_t L = 1 + 2 * (uint64_t)S * sgm;
            if (L > X) continue;
            cribler(t, L, S + 5);                 /* x = L + 2j, j <= S + 4 */
            cribler(g, 2 * L + 1, 2 * S + 2);     /* y = 2L + 1 + 2u ; 2x + 1 a l'indice u = 2j */
            /* marche de L : plus grand m avec carres[m] <= L */
            size_t lo = 0, hi = nb_marches - 1;
            while (lo < hi) { size_t mid = (lo + hi + 1) / 2; if (carres[mid] <= L) lo = mid; else hi = mid - 1; }
            size_t m = lo;
            for (uint64_t j = 0; j < S; j++) {
                const uint64_t x = L + 2 * j;
                if (x > X) break;
                if (!t[j]) continue;
                while (m + 1 < nb_marches && carres[m + 1] <= x) m++;
                int d = 0; for (uint64_t y = x; y >= 10; y /= 10) d++;
                const int a2 = t[j + 1], a4 = t[j + 2], a6 = t[j + 3], a8 = t[j + 4];
                if (a2) loc[0][d]++;
                if (a4) loc[1][d]++;
                if (a6) loc[2][d]++;
                if (g[2 * j]) loc[3][d]++;
                if (a2 && a6) loc[4][d]++;
                if (a4 && a6) loc[5][d]++;
                if (a2 && a6 && a8) loc[6][d]++;
                if (a2 && a4) loc[7][d]++;
                if (m + 1 < nb_marches && x > carres[m]) {
                    const uint64_t fin = carres[m + 1];
                    if (a2 && x + 2 < fin) mloc[3 * m + 0]++;
                    if (a4 && x + 4 < fin) mloc[3 * m + 1]++;
                    if (a6 && x + 6 < fin) mloc[3 * m + 2]++;
                }
            }
        }
#pragma omp critical
        {
            for (int f = 0; f < NF; f++) for (int d = 0; d < NDEC; d++) tot[f][d] += loc[f][d];
            for (size_t i = 0; i < 3 * nb_marches; i++) marche_tot[i] += mloc[i];
        }
        free(t); free(g); free(mloc);
    }
    /* p = 2 : seule la famille de Sophie Germain le compte (5 premier) */
    tot[3][0]++;
    printf("# familles X = %llu ; comptes cumulés des p <= 10^k\n", (unsigned long long)X);
    for (int f = 0; f < NF; f++) {
        printf("%s", NOM[f]);
        uint64_t cum = 0, borne = 10;
        for (int d = 0; d < NDEC && borne <= X; d++, borne *= 10) { cum += tot[f][d]; printf(" %llu", (unsigned long long)cum); }
        printf("\n");
    }
    /* marches complètes : carres[m+1] <= X */
    printf("# marches p_m^2 -> p_(m+1)^2 completes ; par famille : min des paires (marche de p >= 3), derniere marche sous 1, 2, 5, 10, 100\n");
    for (int f = 0; f < 3; f++) {
        uint32_t mini = UINT32_MAX; size_t argm = 0; int seuils[5] = {1, 2, 5, 10, 100}; size_t der[5] = {0};
        size_t mmax = 0;
        for (size_t mm = 1; mm + 1 < nb_marches && carres[mm + 1] <= X; mm++) {   /* mm = 1 : marche de 3 */
            uint32_t v = marche_tot[3 * mm + f];
            if (v < mini) { mini = v; argm = mm; }
            for (int s = 0; s < 5; s++) if (v < (uint32_t)seuils[s]) der[s] = mm;
            mmax = mm;
        }
        printf("%s min %u (marche %.0f^2) ; derniere marche avec moins de 1,2,5,10,100 paires :", NOM[f], mini, sqrt((double)carres[argm]));
        for (int s = 0; s < 5; s++) printf(" %.0f", der[s] ? sqrt((double)carres[der[s]]) : 0.0);
        printf(" ; marches completes : jusqu'a %.0f^2\n", sqrt((double)carres[mmax + 1]));
        printf("MARCHE2 %s :", NOM[f]);   /* marche de 2 (p = 2) */
        printf(" %u\n", marche_tot[f]);
    }
    FILE *fm = fopen("resultats/marches_familles.txt", "w");
    for (size_t mm = 0; mm + 1 < nb_marches && carres[mm + 1] <= X; mm++)
        fprintf(fm, "%.0f %.0f %u %u %u\n", sqrt((double)carres[mm]), sqrt((double)carres[mm + 1]), marche_tot[3 * mm], marche_tot[3 * mm + 1], marche_tot[3 * mm + 2]);
    fclose(fm);
    return 0;
}
