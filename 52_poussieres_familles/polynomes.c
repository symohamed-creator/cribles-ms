/*
 * polynomes.c — Les cribles MS, partie 4, encart IV : premiers de n^2 + 1 et de n^2 + n + 41 pour n <= N,
 * comptés par décade de n (division d'essai puis Miller–Rabin déterministe sur 64 bits, bases de Sinclair).
 * gcc -O3 -march=native -fopenmp polynomes.c -o polynomes ; ./polynomes 1e8
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif
typedef unsigned __int128 u128;

/* ------------------------------------------------------------------------- */
/* Arithmétique de Montgomery modulo n impair, n < 2^64 (R = 2^64)            */
/* ------------------------------------------------------------------------- */

/* n^(-1) modulo 2^64 par la méthode de Newton : x = n est juste sur 3 bits
 * (n·n ≡ 1 mod 8), et chaque pas double le nombre de bits justes : 3, 6, 12,
 * 24, 48, 96. */
static inline uint64_t inverse_2_64(uint64_t n) {
    uint64_t x = n;
    for (int i = 0; i < 5; i++) x *= 2 - n * x;
    return x;
}

/* Réduction de Montgomery : pour t < n·2^64, renvoie t·2^(-64) mod n, dans [0, n).
 * Avec m = t·n^(-1) mod 2^64, les 64 bits bas de t et de m·n sont égaux, donc
 * t - m·n = (haut(t) - haut(m·n))·2^64 exactement, avec |t - m·n| < n·2^64.
 * Le résultat est haut(t) - haut(m·n), plus n s'il est négatif.
 * On retranche m·n au lieu de l'ajouter : la version qui ajoute déborde de
 * 128 bits dès que n dépasse 2^63, et répond alors « composé » pour certains
 * premiers (erreur trouvée et corrigée pendant la vérification de l'encart). */
static inline uint64_t redc(u128 t, uint64_t n, uint64_t ninv) {
    uint64_t m = (uint64_t)t * ninv;
    uint64_t t_haut = (uint64_t)(t >> 64);
    uint64_t mn_haut = (uint64_t)(((u128)m * n) >> 64);
    uint64_t r = t_haut - mn_haut;
    return t_haut < mn_haut ? r + n : r;
}

static inline uint64_t mulmont(uint64_t a, uint64_t b, uint64_t n, uint64_t ninv) {
    return redc((u128)a * b, n, ninv);
}

/* Miller–Rabin déterministe pour n impair, 199 < n < 2^64, sans facteur premier < 200.
 * Les sept bases de Sinclair (2011) suffisent pour tout n < 2^64. Une base
 * multiple de n est sautée : les seuls diviseurs > 199 des bases qui n'ont aucun
 * facteur premier < 200 sont les premiers 407521 et 299210837, pour lesquels
 * sauter une base ne change rien. */
static int miller_rabin(uint64_t n) {
    static const uint64_t bases[7] = {2, 325, 9375, 28178, 450775, 9780504, 1795265022};
    uint64_t d = n - 1;
    int s = 0;
    while (!(d & 1)) { d >>= 1; s++; }
    const uint64_t ninv = inverse_2_64(n);
    const uint64_t un = (uint64_t)(((u128)1 << 64) % n);  /* 1 en forme de Montgomery */
    const uint64_t r2 = (uint64_t)(((u128)un * un) % n);  /* 2^128 mod n */
    const uint64_t moins_un = n - un;                     /* -1 en forme de Montgomery */
    for (int i = 0; i < 7; i++) {
        uint64_t a = bases[i] % n;
        if (a == 0) continue;
        uint64_t x = mulmont(a, r2, n, ninv);             /* a en forme de Montgomery */
        uint64_t y = un;
        for (uint64_t e = d; e; e >>= 1) {                /* y = a^d mod n */
            if (e & 1) y = mulmont(y, x, n, ninv);
            x = mulmont(x, x, n, ninv);
        }
        if (y == un || y == moins_un) continue;
        int temoin = 1;                                   /* a prouve-t-il que n est composé ? */
        for (int j = 1; j < s; j++) {
            y = mulmont(y, y, n, ninv);
            if (y == moins_un) { temoin = 0; break; }
            if (y == un) break;                           /* racine carrée de 1 autre que ±1 */
        }
        if (temoin) return 0;
    }
    return 1;
}

/* ------------------------------------------------------------------------- */
/* Division d'essai : x est divisible par p impair si et seulement si          */
/* x·p^(-1) mod 2^64 <= (2^64 - 1)/p (une multiplication, pas de division).    */
/* ------------------------------------------------------------------------- */

#define BORNE_ESSAI 200
static int nb_petits;
static uint64_t petit_p[64], petit_inv[64], petit_lim[64];

static void preparer_petits(void) {
    for (uint64_t p = 5; p < BORNE_ESSAI; p += 2) {
        int premier = 1;
        for (uint64_t q = 3; q * q <= p; q += 2)
            if (p % q == 0) { premier = 0; break; }
        if (!premier) continue;
        petit_p[nb_petits] = p;
        petit_inv[nb_petits] = inverse_2_64(p);
        petit_lim[nb_petits] = UINT64_MAX / p;
        nb_petits++;
    }
}

/* Primalité de tout entier x < 2^64. */
static int est_premier(uint64_t x) {
    if (x < 5) return x == 2 || x == 3;
    if (!(x & 1) || x % 3 == 0) return 0;
    for (int i = 0; i < nb_petits; i++) {
        if (petit_p[i] * petit_p[i] > x) return 1;
        if (x * petit_inv[i] <= petit_lim[i]) return 0;
    }
    return miller_rabin(x);
}


int main(int argc, char **argv) {
    if (argc != 2) { fprintf(stderr, "usage : polynomes N   (n <= N, N <= 4e9)\n"); return 2; }
    preparer_petits();
    uint64_t N = (uint64_t)strtod(argv[1], 0);
    if (N < 1 || N > 4000000000ULL) { fprintf(stderr, "N hors limites (n^2 + n + 41 < 2^64)\n"); return 2; }
    uint64_t c1[20] = {0}, c2[20] = {0};
#pragma omp parallel
    {
        uint64_t l1[20] = {0}, l2[20] = {0};
#pragma omp for schedule(dynamic, 65536)
        for (uint64_t n = 1; n <= N; n++) {
            int d = 0; for (uint64_t y = n; y >= 10; y /= 10) d++;
            if (est_premier(n * n + 1)) l1[d]++;
            if (est_premier(n * n + n + 41)) l2[d]++;
        }
#pragma omp critical
        for (int i = 0; i < 20; i++) { c1[i] += l1[i]; c2[i] += l2[i]; }
    }
    uint64_t s1 = 0, s2 = 0, b = 10;
    printf("# n < 10^k (n = 1 a 10^k - 1) : premiers n^2+1, premiers n^2+n+41\n");
    for (int d = 0; b <= N * 10 && d < 20; d++, b *= 10) { s1 += c1[d]; s2 += c2[d]; if (b <= N) printf("%llu %llu %llu\n", (unsigned long long)b, (unsigned long long)s1, (unsigned long long)s2); }
    return 0;
}
