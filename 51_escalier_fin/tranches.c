/*
 * tranches.c
 * Les cribles MS, partie 4, encart III : l'escalier fin.
 * Mohamed Sy, décembre 2026. Licence MIT (fichier LICENSE à la racine du dépôt).
 *
 * Crible exact des tranches ]n², (n + 1)²[ pour na <= n < nb. Pour chaque n :
 *   - le nombre de premiers de la tranche, et ceux de chaque rayon (6k + 1, 6k - 1) ;
 *   - le nombre de colonnes vides des cribles MS-30, MS-210, MS-2310 et MS-30030
 *     (une colonne du MS-N est une classe a modulo N avec pgcd(a, N) = 1 ; elle
 *     est vide quand aucun premier de la tranche n'y tombe) ;
 *   - les colonnes vides du MS-30 et du MS-210, sous forme de masques.
 *
 * Méthode : crible d'Ératosthène segmenté sur les impairs. Les tranches sont
 * groupées en paquets de longueur voisine ; chaque paquet est criblé à part, et
 * les paquets sont répartis entre les cœurs (OpenMP).
 *
 * Compilation : gcc -O3 -march=native -fopenmp tranches.c -o tranches
 * Usage : ./tranches na nb [fichier]   (1 <= na < nb <= 2^31 - 1 ; fichier par défaut : tranches.bin)
 *         Les bornes s'écrivent en entier ou en notation scientifique (3e5).
 * Exemple : ./tranches 1 3e5 tranches_3e5.bin
 *           crible jusqu'à 9·10^10 (quelques minutes sur deux cœurs) ;
 *           seuils.py et colonnes.py lisent ensuite le fichier.
 *
 * Fichier écrit (binaire, petit-boutiste) :
 *   en-tête de 32 octets : les 8 caractères « MSTRANCH », puis na, nb et le
 *   numéro de version (1), en entiers de 64 bits ;
 *   puis une fiche de 32 octets par tranche, pour n = na, na + 1, ..., nb - 1 :
 *     uint64  masque210  bit k = 1 si la k-ième colonne du MS-210 est vide
 *                        (colonnes rangées par ordre croissant : 1, 11, 13, ..., 209)
 *     uint32  total      premiers de la tranche
 *     uint32  plus       premiers du rayon 6k + 1
 *     uint32  moins      premiers du rayon 6k - 1
 *     uint32  masque30   bit k = 1 si la k-ième colonne du MS-30 est vide
 *                        (colonnes 1, 7, 11, 13, 17, 19, 23, 29)
 *     uint16  vides30, vides210, vides2310, vides30030
 *                        nombre de colonnes vides de chaque crible
 * Un résumé s'affiche sur la sortie standard ; la durée, sur la sortie d'erreur.
 */
#include <errno.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#ifdef _OPENMP
#include <omp.h>
#endif

#define NR 4                                   /* les quatre cribles suivis */
static const uint32_t LARG[NR] = {30, 210, 2310, 30030};
static uint32_t phi[NR];                       /* nombre de colonnes : 8, 48, 480, 5760 */
static uint8_t coprem[NR][30030];              /* coprem[w][a] = 1 si pgcd(a, N_w) = 1 */
static int8_t rang30[30], rang210[210];        /* rang de la colonne, -1 hors colonnes */

typedef struct {
    uint64_t masque210;
    uint32_t total, plus, moins, masque30;
    uint16_t vides30, vides210, vides2310, vides30030;
} fiche;
_Static_assert(sizeof(fiche) == 32, "une fiche fait 32 octets");

static uint32_t pgcd(uint32_t a, uint32_t b) {
    while (b) { uint32_t t = a % b; a = b; b = t; }
    return a;
}

static void preparer_colonnes(void) {
    for (int w = 0; w < NR; w++) {
        phi[w] = 0;
        for (uint32_t a = 0; a < LARG[w]; a++) {
            coprem[w][a] = (pgcd(a, LARG[w]) == 1);
            phi[w] += coprem[w][a];
        }
    }
    int k = 0;
    for (int a = 0; a < 30; a++) rang30[a] = coprem[0][a] ? (int8_t)k++ : -1;
    k = 0;
    for (int a = 0; a < 210; a++) rang210[a] = coprem[1][a] ? (int8_t)k++ : -1;
}

/* ------------------------------------------------------------------------- */
/* Un atelier par cœur : tampon du segment et marques des classes             */
/* ------------------------------------------------------------------------- */

#define SEG (1u << 18)                         /* impairs par segment */

typedef struct {
    uint8_t *seg;                              /* seg[j] = 1 : lo + 2j n'a pas encore de diviseur */
    uint64_t *suivant;                         /* prochain multiple impair de chaque premier de base */
    uint32_t *vu[NR];                          /* vu[w][a] == marque : la classe a mod N_w a un premier */
    uint16_t *classes;                         /* classes mod 30030 touchées dans la tranche en cours */
    uint32_t nc, marque;
    uint32_t total, plus, moins;               /* comptes de la tranche en cours */
} atelier;

static atelier *ouvrir_atelier(size_t nb_base) {
    atelier *t = calloc(1, sizeof *t);
    t->seg = malloc(SEG);
    t->suivant = malloc(sizeof(uint64_t) * (nb_base ? nb_base : 1));
    for (int w = 0; w < NR; w++) t->vu[w] = calloc(LARG[w], sizeof(uint32_t));
    t->classes = malloc(sizeof(uint16_t) * 30030);
    if (!t->seg || !t->suivant || !t->classes) { fprintf(stderr, "memoire insuffisante\n"); exit(1); }
    t->marque = 1;
    return t;
}

static void fermer_atelier(atelier *t) {
    free(t->seg); free(t->suivant); free(t->classes);
    for (int w = 0; w < NR; w++) free(t->vu[w]);
    free(t);
}

static inline void noter_premier(atelier *t, uint64_t x) {
    const uint32_t c = (uint32_t)(x % 30030);
    if (t->vu[3][c] != t->marque) { t->vu[3][c] = t->marque; t->classes[t->nc++] = (uint16_t)c; }
    t->total++;
    const uint32_t r = c % 6;                  /* 6 divise 30030 : c ≡ x (mod 6) */
    if (r == 1) t->plus++;
    else if (r == 5) t->moins++;
}

/* Clôt la tranche en cours et remplit sa fiche. */
static void clore_tranche(atelier *t, fiche *f) {
    uint32_t vus[NR] = {0, 0, 0, 0};
    uint64_t touche30 = 0, touche210 = 0;
    for (uint32_t i = 0; i < t->nc; i++) {
        const uint32_t c = t->classes[i];
        if (coprem[3][c]) vus[3]++;            /* chaque classe mod 30030 n'est listée qu'une fois */
        for (int w = 0; w < 3; w++) {
            const uint32_t a = c % LARG[w];
            if (!coprem[w][a] || t->vu[w][a] == t->marque) continue;
            t->vu[w][a] = t->marque;
            vus[w]++;
            if (w == 0) touche30 |= 1ull << rang30[a];
            else if (w == 1) touche210 |= 1ull << rang210[a];
        }
    }
    f->total = t->total; f->plus = t->plus; f->moins = t->moins;
    f->vides30 = (uint16_t)(phi[0] - vus[0]);
    f->vides210 = (uint16_t)(phi[1] - vus[1]);
    f->vides2310 = (uint16_t)(phi[2] - vus[2]);
    f->vides30030 = (uint16_t)(phi[3] - vus[3]);
    f->masque30 = (uint32_t)(((1ull << phi[0]) - 1) & ~touche30);
    f->masque210 = ((1ull << phi[1]) - 1) & ~touche210;
    t->nc = 0; t->total = t->plus = t->moins = 0;
    t->marque++;                               /* nouvelle marque : rien à effacer */
}

/* Crible les tranches a <= n < b, c'est-à-dire les impairs de ]a², b²[. */
static void cribler_paquet(atelier *t, const uint32_t *base, size_t nb_base,
                           uint64_t a, uint64_t b, fiche *fiches, uint64_t na) {
    uint64_t x0 = a * a + 1, x1 = b * b;
    if (!(x0 & 1)) x0++;
    size_t k = 0;                              /* premiers de base utiles : p < b, donc p² < b² */
    while (k < nb_base && base[k] < b) k++;
    for (size_t i = 0; i < k; i++) {
        const uint64_t p = base[i];
        uint64_t m = (x0 + p - 1) / p * p;     /* premier multiple de p >= x0 ... */
        if (!(m & 1)) m += p;                  /* ... impair ... */
        if (m < p * p) m = p * p;              /* ... et >= p² (p lui-même reste premier) */
        t->suivant[i] = m;
    }
    uint64_t n = a, borne = (a + 1) * (a + 1); /* la tranche n contient les x < (n + 1)² */
    t->nc = 0; t->total = t->plus = t->moins = 0; t->marque++;
    if (a == 1) t->total = 1;                  /* le premier pair, 2, est dans ]1, 4[ */
    for (uint64_t lo = x0; lo < x1; lo += 2 * (uint64_t)SEG) {
        const uint64_t hi = (lo + 2 * (uint64_t)SEG < x1) ? lo + 2 * (uint64_t)SEG : x1;
        const uint64_t len = (hi - lo + 1) / 2;   /* impairs lo, lo + 2, ..., < hi */
        memset(t->seg, 1, len);
        for (size_t i = 0; i < k; i++) {
            const uint64_t p = base[i];
            if (p * p >= hi) break;
            uint64_t m = t->suivant[i];
            for (; m < hi; m += 2 * p) t->seg[(m - lo) >> 1] = 0;
            t->suivant[i] = m;
        }
        for (uint64_t j = 0; j < len; j++) {
            if (!t->seg[j]) continue;
            const uint64_t x = lo + 2 * j;
            while (x > borne) {                /* x ne peut pas valoir (n + 1)², qui est composé */
                clore_tranche(t, &fiches[n - na]);
                n++;
                borne = (n + 1) * (n + 1);
            }
            noter_premier(t, x);
        }
    }
    while (n < b) {                            /* tranches restantes, dont la dernière du paquet */
        clore_tranche(t, &fiches[n - na]);
        n++;
    }
}

/* ------------------------------------------------------------------------- */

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

int main(int argc, char **argv) {
    uint64_t na, nb;
    if (argc < 3 || argc > 4 || !lire_entier(argv[1], &na) || !lire_entier(argv[2], &nb) ||
        na < 1 || na >= nb || nb > 2147483647ULL) {
        fprintf(stderr, "usage : tranches na nb [fichier]   (1 <= na < nb <= 2147483647)\n");
        return 2;
    }
    const char *nom = argc == 4 ? argv[3] : "tranches.bin";
    const double t0 = horloge();
    preparer_colonnes();

    /* premiers impairs < nb : ils suffisent pour cribler jusqu'à nb² */
    uint8_t *compose = calloc(nb + 1, 1);
    uint32_t *base = malloc(sizeof(uint32_t) * (nb / 2 + 16));
    size_t nb_base = 0;
    for (uint64_t i = 3; i < nb; i += 2) {
        if (compose[i]) continue;
        base[nb_base++] = (uint32_t)i;
        for (uint64_t j = i * i; j < nb; j += 2 * i) compose[j] = 1;
    }
    free(compose);

    /* paquets de tranches couvrant chacun environ 2^27 entiers */
    size_t cap = 1024, np = 0;
    uint64_t *bord = malloc(sizeof(uint64_t) * cap);
    bord[np++] = na;
    for (uint64_t a = na; a < nb;) {
        uint64_t b = (uint64_t)ceil(sqrt((double)a * (double)a + 134217728.0));
        if (b <= a) b = a + 1;
        if (b > nb) b = nb;
        if (np == cap) bord = realloc(bord, sizeof(uint64_t) * (cap *= 2));
        bord[np++] = b;
        a = b;
    }
    const size_t nb_paquets = np - 1;

    fiche *fiches = calloc(nb - na, sizeof(fiche));
    if (!fiches || !base || !bord) { fprintf(stderr, "memoire insuffisante\n"); return 1; }

#pragma omp parallel
    {
        atelier *t = ouvrir_atelier(nb_base);
#pragma omp for schedule(dynamic, 1)
        for (size_t i = 0; i < nb_paquets; i++)
            cribler_paquet(t, base, nb_base, bord[i], bord[i + 1], fiches, na);
        fermer_atelier(t);
    }

    FILE *f = fopen(nom, "wb");
    if (!f) { fprintf(stderr, "impossible d'ecrire %s\n", nom); return 1; }
    char magie[8] = {'M', 'S', 'T', 'R', 'A', 'N', 'C', 'H'};
    uint64_t tete[3] = {na, nb, 1};
    if (fwrite(magie, 1, 8, f) != 8 || fwrite(tete, 8, 3, f) != 3 ||
        fwrite(fiches, sizeof(fiche), nb - na, f) != nb - na || fclose(f)) {
        fprintf(stderr, "erreur d'ecriture dans %s\n", nom);
        return 1;
    }

    /* résumé (tranches n >= 2) */
    uint64_t premiers = 0, rayons_vides = 0, echecs[NR] = {0}, dernier[NR] = {0};
    uint64_t seuls[64]; int ns = 0;
    for (uint64_t n = na; n < nb; n++) {
        const fiche *g = &fiches[n - na];
        premiers += g->total;
        if (n < 2) continue;
        const uint32_t mini = g->plus < g->moins ? g->plus : g->moins;
        if (mini == 0) rayons_vides++;
        if (mini == 1 && ns < 64) seuls[ns++] = n;
        const uint16_t v[NR] = {g->vides30, g->vides210, g->vides2310, g->vides30030};
        for (int w = 0; w < NR; w++)
            if (v[w]) { echecs[w]++; dernier[w] = n; }
    }
    printf("# tranches %llu %llu : tranches ]n^2, (n+1)^2[ pour %llu <= n < %llu, nombres < %llu\n",
           (unsigned long long)na, (unsigned long long)nb, (unsigned long long)na,
           (unsigned long long)nb, (unsigned long long)(nb * nb));
    printf("premiers comptes : %llu\n", (unsigned long long)premiers);
    printf("tranches (n >= 2) dont un rayon est vide : %llu\n", (unsigned long long)rayons_vides);
    printf("tranches (n >= 2) dont un rayon n'a qu'un premier :");
    for (int i = 0; i < ns; i++) printf(" %llu", (unsigned long long)seuls[i]);
    printf(ns == 64 ? " ...\n" : "\n");
    for (int w = 0; w < NR; w++) {
        printf("MS-%-5u (%4u colonnes) : %7llu tranches (n >= 2) avec une colonne vide", LARG[w], phi[w],
               (unsigned long long)echecs[w]);
        if (!echecs[w]) printf("\n");
        else if (dernier[w] == nb - 1) printf(", jusqu'a la derniere tranche calculee (n = %llu)\n", (unsigned long long)dernier[w]);
        else printf(", la derniere en n = %llu\n", (unsigned long long)dernier[w]);
    }
    printf("fichier : %s (%llu fiches)\n", nom, (unsigned long long)(nb - na));
    fprintf(stderr, "duree : %.1f s\n", horloge() - t0);
    free(fiches); free(base); free(bord);
    return 0;
}
