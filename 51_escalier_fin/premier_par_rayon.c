/*
 * premier_par_rayon.c
 * Les cribles MS, partie 4, encart III : l'escalier fin.
 * Mohamed Sy, décembre 2026. Licence MIT (fichier LICENSE à la racine du dépôt).
 *
 * Conjecture F (Legendre sur les deux rayons) : pour tout n >= 2, la tranche
 * ]n², (n + 1)²[ contient un nombre premier du rayon 6k + 1 et un du rayon 6k - 1.
 *
 * Pour chaque n de [n0, n1), le programme cherche le premier nombre premier de
 * chaque rayon dans la tranche, en montant de 6 en 6 depuis n². Il signale toute
 * tranche où un rayon n'en porte aucun et garde, par décade de n :
 *   - l'écart record : distance de n² au premier premier du rayon ;
 *   - la profondeur record : cet écart divisé par la longueur 2n + 1 de la tranche.
 *
 * Primalité : division par les premiers de 5 à 199, puis Miller–Rabin
 * déterministe pour tout entier < 2^64 (les sept bases de J. Sinclair), en
 * arithmétique de Montgomery. La réduction de Montgomery est écrite pour rester
 * exacte jusqu'à 2^64 (voir redc). Le programme accepte n1 <= 2^32 - 1,
 * c'est-à-dire des nombres < 2^64.
 *
 * Compilation : gcc -O3 -march=native -fopenmp premier_par_rayon.c -o premier_par_rayon
 *               (sans -fopenmp, le programme tourne sur un seul cœur)
 * Usage :
 *   ./premier_par_rayon n0 n1      résumé par décade, et les échecs s'il y en a
 *   ./premier_par_rayon -d n0 n1   détail : une ligne « n p+ p- » par tranche
 *                                  (p+ et p- : premier premier de chaque rayon, 0 si aucun)
 *   ./premier_par_rayon -t         lit des entiers (un par ligne) sur l'entrée standard
 *                                  et écrit « x 1 » si x est premier, « x 0 » sinon
 * Les bornes s'écrivent en entier ou en notation scientifique (1e9, 2.5e8).
 * Exemple : ./premier_par_rayon 2 1e9 > premier_par_rayon_1e9.txt
 *           vérifie la conjecture F jusqu'à 10^18 (de l'ordre d'une heure sur deux cœurs).
 *
 * La sortie standard ne dépend pas du nombre de cœurs ; l'avancement et la durée
 * s'affichent sur la sortie d'erreur.
 */
#include <errno.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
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

/* Premier nombre premier ≡ r (mod 6) dans ]n², (n + 1)²[, ou 0 s'il n'y en a pas. */
static uint64_t premier_du_rayon(uint64_t n, unsigned r) {
    const uint64_t bas = n * n, haut = (n + 1) * (n + 1);
    uint64_t c = bas + (r + 6 - bas % 6) % 6;
    if (c == bas) c += 6;
    for (; c < haut; c += 6)
        if (est_premier(c)) return c;
    return 0;
}

/* ------------------------------------------------------------------------- */
/* Bilan par décade                                                           */
/* ------------------------------------------------------------------------- */

#define NDEC 10           /* n < 2^32 : au plus dix chiffres */
#define MAX_ECHECS 1000
static const unsigned RESTE[2] = {1, 5};   /* rayon + : 6k + 1 ; rayon - : 6k - 1 */
static const char NOM[2] = {'+', '-'};

typedef struct {
    uint64_t ecart[2][NDEC], n_ecart[2][NDEC];
    uint64_t pe[2][NDEC], pl[2][NDEC], n_prof[2][NDEC];   /* profondeur record pe/pl */
    uint64_t nb_echecs;
    uint64_t echec_n[MAX_ECHECS];
    int echec_r[MAX_ECHECS], ne;
} bilan;

static int decade(uint64_t n) {
    int d = 0;
    while (n >= 10) { n /= 10; d++; }
    return d;
}

/* À valeur égale, on garde le plus petit n : le résultat ne dépend pas de
 * l'ordre dans lequel les cœurs traitent les tranches. */
static void noter_ecart(bilan *b, int r, int d, uint64_t e, uint64_t n) {
    if (!b->n_ecart[r][d] || e > b->ecart[r][d] || (e == b->ecart[r][d] && n < b->n_ecart[r][d])) {
        b->ecart[r][d] = e;
        b->n_ecart[r][d] = n;
    }
}

static void noter_profondeur(bilan *b, int r, int d, uint64_t e, uint64_t len, uint64_t n) {
    if (!b->n_prof[r][d]) { b->pe[r][d] = e; b->pl[r][d] = len; b->n_prof[r][d] = n; return; }
    u128 gauche = (u128)e * b->pl[r][d], droite = (u128)b->pe[r][d] * len;
    if (gauche > droite || (gauche == droite && n < b->n_prof[r][d])) {
        b->pe[r][d] = e; b->pl[r][d] = len; b->n_prof[r][d] = n;
    }
}

static void noter_echec(bilan *b, uint64_t n, int r) {
    b->nb_echecs++;
    if (b->ne < MAX_ECHECS) { b->echec_n[b->ne] = n; b->echec_r[b->ne] = r; b->ne++; }
}

static void traiter(bilan *b, uint64_t n) {
    const int d = decade(n);
    const uint64_t bas = n * n, len = 2 * n + 1;
    for (int r = 0; r < 2; r++) {
        uint64_t p = premier_du_rayon(n, RESTE[r]);
        if (!p) { noter_echec(b, n, r); continue; }
        noter_ecart(b, r, d, p - bas, n);
        noter_profondeur(b, r, d, p - bas, len, n);
    }
}

static void fusionner(bilan *g, const bilan *l) {
    for (int r = 0; r < 2; r++)
        for (int d = 0; d < NDEC; d++) {
            if (l->n_ecart[r][d]) noter_ecart(g, r, d, l->ecart[r][d], l->n_ecart[r][d]);
            if (l->n_prof[r][d]) noter_profondeur(g, r, d, l->pe[r][d], l->pl[r][d], l->n_prof[r][d]);
        }
    g->nb_echecs += l->nb_echecs - (uint64_t)l->ne;
    for (int i = 0; i < l->ne; i++) noter_echec(g, l->echec_n[i], l->echec_r[i]);
}

static int cmp_echec(const void *a, const void *b) {
    const uint64_t *x = a, *y = b;
    if (x[0] != y[0]) return x[0] < y[0] ? -1 : 1;
    if (x[1] != y[1]) return x[1] < y[1] ? -1 : 1;
    return 0;
}

/* ------------------------------------------------------------------------- */
/* Lecture des arguments                                                      */
/* ------------------------------------------------------------------------- */

/* Lit « 1000000 », « 1e6 » ou « 2.5e8 » ; refuse ce qui n'est pas un entier >= 0. */
static int lire_entier(const char *s, uint64_t *v) {
    char *fin;
    if (!*s || *s == '-') return 0;
    if (strpbrk(s, "eE.")) {
        long double x = strtold(s, &fin);
        if (*fin || !(x >= 0) || x >= 18446744073709551616.0L) return 0;
        uint64_t u = (uint64_t)x;
        if ((long double)u != x) return 0;
        *v = u;
        return 1;
    }
    errno = 0;
    unsigned long long u = strtoull(s, &fin, 10);
    if (*fin || errno) return 0;
    *v = u;
    return 1;
}

static double horloge(void) {
#ifdef _OPENMP
    return omp_get_wtime();
#else
    return (double)clock() / CLOCKS_PER_SEC;
#endif
}

static void usage(void) {
    fprintf(stderr,
            "usage : premier_par_rayon n0 n1       (1 <= n0 < n1 <= 4294967295)\n"
            "        premier_par_rayon -d n0 n1    (detail, une ligne par tranche)\n"
            "        premier_par_rayon -t          (test de primalite sur l'entree standard)\n");
    exit(2);
}

static int mode_test(void) {
    char ligne[256];
    while (fgets(ligne, sizeof ligne, stdin)) {
        char *s = ligne;
        while (*s == ' ' || *s == '\t') s++;
        if (*s == '\n' || *s == '\0' || *s == '#') continue;
        s[strcspn(s, " \t\r\n")] = '\0';
        uint64_t x;
        if (!lire_entier(s, &x)) { fprintf(stderr, "entier illisible : %s\n", s); return 1; }
        printf("%llu %d\n", (unsigned long long)x, est_premier(x));
    }
    return 0;
}

int main(int argc, char **argv) {
    preparer_petits();
    if (argc == 2 && !strcmp(argv[1], "-t")) return mode_test();

    int detail = 0, i = 1;
    if (argc == 4 && !strcmp(argv[1], "-d")) { detail = 1; i = 2; }
    else if (argc != 3) usage();
    uint64_t n0, n1;
    if (!lire_entier(argv[i], &n0) || !lire_entier(argv[i + 1], &n1)) usage();
    if (n0 < 1 || n0 >= n1 || n1 > 4294967295ULL) usage();

    if (detail) {
        for (uint64_t n = n0; n < n1; n++)
            printf("%llu %llu %llu\n", (unsigned long long)n,
                   (unsigned long long)premier_du_rayon(n, 1), (unsigned long long)premier_du_rayon(n, 5));
        return 0;
    }

    const double t0 = horloge();
    const uint64_t BLOC = 1 << 16;
    const uint64_t nb_blocs = (n1 - n0 + BLOC - 1) / BLOC;
    uint64_t faits = 0;
    static bilan total;

#pragma omp parallel
    {
        bilan *loc = calloc(1, sizeof(bilan));
#pragma omp for schedule(dynamic, 1)
        for (uint64_t k = 0; k < nb_blocs; k++) {
            const uint64_t a = n0 + k * BLOC, b = (a + BLOC < n1) ? a + BLOC : n1;
            for (uint64_t n = a; n < b; n++) traiter(loc, n);
            uint64_t f;
#pragma omp atomic capture
            f = ++faits;
            if (f * 20 / nb_blocs != (f - 1) * 20 / nb_blocs) {
#pragma omp critical(avancement)
                fprintf(stderr, "  %3d %%  (%.0f s)\n", (int)(f * 100 / nb_blocs), horloge() - t0);
            }
        }
#pragma omp critical(fusion)
        fusionner(&total, loc);
        free(loc);
    }

    printf("# premier_par_rayon %llu %llu\n", (unsigned long long)n0, (unsigned long long)n1);
    printf("# tranches ]n^2, (n+1)^2[ pour %llu <= n < %llu : nombres < %llu\n",
           (unsigned long long)n0, (unsigned long long)n1, (unsigned long long)(n1 * n1));
    printf("# pour chaque decade d (n de 10^d a 10^(d+1) - 1) et chaque rayon (+ : 6k+1, - : 6k-1) :\n");
    printf("#   ecart = premier premier du rayon - n^2 (record, et le n ou il est atteint)\n");
    printf("#   profondeur = ecart / (2n + 1) (record, et le n ou il est atteint)\n");
    printf("# decade rayon ecart_max n profondeur_max n\n");
    for (int d = 0; d < NDEC; d++)
        for (int r = 0; r < 2; r++)
            if (total.n_ecart[r][d])
                printf("DECADE %d %c %llu %llu %.6f %llu\n", d, NOM[r],
                       (unsigned long long)total.ecart[r][d], (unsigned long long)total.n_ecart[r][d],
                       (double)total.pe[r][d] / (double)total.pl[r][d], (unsigned long long)total.n_prof[r][d]);
    uint64_t (*liste)[2] = malloc(sizeof(uint64_t[2]) * (total.ne ? total.ne : 1));
    for (int j = 0; j < total.ne; j++) { liste[j][0] = total.echec_n[j]; liste[j][1] = (uint64_t)total.echec_r[j]; }
    qsort(liste, (size_t)total.ne, sizeof liste[0], cmp_echec);
    for (int j = 0; j < total.ne; j++)
        printf("ECHEC %llu %c\n", (unsigned long long)liste[j][0], NOM[liste[j][1]]);
    if (total.nb_echecs > (uint64_t)total.ne)
        printf("# (seuls les %d premiers echecs sont listes)\n", total.ne);
    printf("FIN %llu %llu echecs=%llu\n", (unsigned long long)n0, (unsigned long long)n1,
           (unsigned long long)total.nb_echecs);
    free(liste);
    fprintf(stderr, "duree : %.1f s\n", horloge() - t0);
    return 0;
}
