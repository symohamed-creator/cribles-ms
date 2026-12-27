/*
 * tiroirs_chiffres.c — Les cribles MS, encart de la partie 7 : ce que la poussière tranche (théorème N et chiffres manquants).
 * (1) Tiroirs de Maynard pour Sophie Germain : pour p premier <= X et d = 1..D, compte les p tels que
 *     2^d (p + 1) - 1 soit premier (d = 1 : Sophie Germain, 2p + 1), par décade de p.
 * (2) Chiffres manquants (Maynard, 2019) : pour chaque chiffre a, compte les premiers <= X sans le chiffre a
 *     en base 10, par décade.
 * (3) Prévision : somme de 1/ln n sur les n < 10^k sans le chiffre a (énumération exacte).
 * Crible d'Ératosthène segmenté sur les impairs, Miller–Rabin déterministe 64 bits, OpenMP.
 * gcc -O3 -march=native -fopenmp tiroirs_chiffres.c -o tiroirs_chiffres -lm ; ./tiroirs_chiffres 1e9 12
 */
#include <math.h>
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

#define S (1u << 20)
#define DMAX 16
#define NDEC 12
static uint32_t *base; static size_t nb_base;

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

static int decade(uint64_t x) { int d = 0; while (x >= 10) { x /= 10; d++; } return d; }

static void compter(uint64_t p, int D, uint64_t tir[DMAX + 1][NDEC], uint64_t chi[10][NDEC]) {
    int dp = decade(p);
    for (int d = 1; d <= D; d++) if (est_premier(((p + 1) << d) - 1)) tir[d][dp]++;
    unsigned masque = 0;
    for (uint64_t y = p; y; y /= 10) masque |= 1u << (y % 10);
    for (int a = 0; a < 10; a++) if (!(masque >> a & 1)) chi[a][dp]++;
}

/* somme de 1/ln n sur les n de [lo, hi) sans le chiffre a, par énumération des chiffres */
static void enumerer(uint64_t pref, int reste, int a, double *som, int L) {
    if (reste == 0) { if (pref >= 2) som[L - 1] += 1.0 / log((double)pref); return; }
    for (int c = 0; c < 10; c++) if (c != a) enumerer(pref * 10 + c, reste - 1, a, som, L);
}

int main(int argc, char **argv) {
    if (argc != 3) { fprintf(stderr, "usage : tiroirs_chiffres X D\n"); return 2; }
    uint64_t X = (uint64_t)strtod(argv[1], 0); int D = atoi(argv[2]);
    if (X < 100 || X > 10000000000ULL || D < 1 || D > DMAX) { fprintf(stderr, "X <= 1e10, D <= 16\n"); return 2; }
    preparer_petits();
    uint64_t B = (uint64_t)sqrt((double)X) + 2;
    uint8_t *c = calloc(B + 1, 1); base = malloc(sizeof(uint32_t) * (B / 2 + 10));
    for (uint64_t i = 3; i <= B; i += 2) if (!c[i]) { base[nb_base++] = (uint32_t)i; for (uint64_t j = i * i; j <= B; j += 2 * i) c[j] = 1; }
    free(c);
    static uint64_t tir[DMAX + 1][NDEC], chi[10][NDEC];
    compter(2, D, tir, chi);
    const uint64_t nseg = (X + 2 * (uint64_t)S - 1) / (2 * (uint64_t)S);
#pragma omp parallel
    {
        uint8_t *t = malloc(S);
        uint64_t lt[DMAX + 1][NDEC] = {{0}}, lc[10][NDEC] = {{0}};
#pragma omp for schedule(dynamic, 4)
        for (uint64_t s = 0; s < nseg; s++) {
            uint64_t lo = 1 + 2 * (uint64_t)S * s;
            cribler(t, lo, S);
            for (uint64_t i = 0; i < S; i++) if (t[i]) { uint64_t p = lo + 2 * i; if (p > X) break; compter(p, D, lt, lc); }
        }
#pragma omp critical
        for (int d = 0; d <= DMAX; d++) for (int k = 0; k < NDEC; k++) tir[d][k] += lt[d][k];
#pragma omp critical
        for (int a = 0; a < 10; a++) for (int k = 0; k < NDEC; k++) chi[a][k] += lc[a][k];
        free(t);
    }
    int K = decade(X);
    printf("# tiroirs : premiers p < 10^k, k = 1..K, avec 2^d(p+1)-1 premier (comptes cumulés), d = 1..%d ; X = 10^K\n", D);
    for (int d = 1; d <= D; d++) { uint64_t cum = 0; printf("tiroir %d", d); for (int k = 0; k < K; k++) { cum += tir[d][k]; printf(" %llu", (unsigned long long)cum); } printf("\n"); }
    printf("# chiffres : premiers p < 10^k, k = 1..K, sans le chiffre a (comptes cumulés)\n");
    for (int a = 0; a < 10; a++) { uint64_t cum = 0; printf("chiffre %d", a); for (int k = 0; k < K; k++) { cum += chi[a][k]; printf(" %llu", (unsigned long long)cum); } printf("\n"); }
    printf("# prevision : somme de 1/ln n sur les n < 10^k sans le chiffre a (cumulée)\n");
    for (int a = 0; a < 10; a++) {
        double som[NDEC] = {0};
#pragma omp parallel for schedule(dynamic, 1)
        for (int premier = 1; premier < 10; premier++) {
            if (premier == a) continue;
            double loc[NDEC] = {0};
            for (int L = 1; L <= K; L++) enumerer((uint64_t)premier, L - 1, a, loc, L);
#pragma omp critical
            for (int L = 0; L < NDEC; L++) som[L] += loc[L];
        }
        double cum = 0; printf("somme %d", a);
        for (int L = 0; L < K; L++) { cum += som[L]; printf(" %.4f", cum); }
        printf("\n");
    }
    return 0;
}
