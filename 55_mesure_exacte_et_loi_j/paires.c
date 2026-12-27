/* Les cribles MS, encart VII : paires de premiers (p, p + h) pour tout h pair <= H, p <= X.
   Crible segmenté sur les impairs dans un tableau de bits ; pour chaque h, ET bit à bit décalé et popcount.
   Sorties : pour chaque h pair, le nombre de p <= X1 et de p <= X avec p et p + h premiers ;
   puis le nombre de premiers <= X dans chaque colonne vivante du MS-30.
   Usage : ./paires X X1 H        (par exemple ./paires 1e9 1e8 1000)
   gcc -O3 -march=native -fopenmp paires.c -o paires -lm */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

static uint64_t *B;          /* bit i <-> nombre impair 2i + 1 */

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage : %s X X1 H\n", argv[0]); return 1; }
    uint64_t X = (uint64_t)atof(argv[1]), X1 = (uint64_t)atof(argv[2]), H = (uint64_t)atof(argv[3]);
    uint64_t N = X + H + 2;                       /* on crible jusqu'à N */
    uint64_t nbits = N / 2 + 1, W = nbits / 64 + 4;
    B = calloc(W + H / 128 + 8, sizeof(uint64_t));
    /* petits premiers jusqu'à sqrt(N) */
    uint64_t r = (uint64_t)sqrt((double)N) + 2;
    char *s = calloc(r + 1, 1);
    for (uint64_t i = 2; i * i <= r; i++) if (!s[i]) for (uint64_t j = i * i; j <= r; j += i) s[j] = 1;
    uint64_t *pp = malloc(sizeof(uint64_t) * r), np = 0;
    for (uint64_t i = 3; i <= r; i++) if (!s[i]) pp[np++] = i;
    /* crible segmenté des impairs : segment de 2^21 impairs */
    const uint64_t SEG = 1ULL << 21;
    #pragma omp parallel for schedule(dynamic)
    for (uint64_t lo = 0; lo < nbits; lo += SEG) {          /* indices lo .. lo + SEG - 1 */
        uint64_t hi = lo + SEG < nbits ? lo + SEG : nbits;
        unsigned char *seg = malloc(SEG);
        memset(seg, 1, hi - lo);
        for (uint64_t k = 0; k < np; k++) {
            uint64_t p = pp[k], start = p * p;
            if (start > 2 * hi + 1) break;
            uint64_t v0 = 2 * lo + 1;                       /* premier impair du segment */
            if (start < v0) { start = ((v0 + p - 1) / p) * p; if (start % 2 == 0) start += p; }
            for (uint64_t v = start; v < 2 * hi + 1; v += 2 * p) seg[(v - 1) / 2 - lo] = 0;
        }
        if (lo == 0) seg[0] = 0;                            /* 1 n'est pas premier */
        /* écrire les bits : les segments sont alignés sur 64 bits */
        for (uint64_t i = lo; i < hi; i += 64) {
            uint64_t w = 0;
            for (int b = 0; b < 64 && i + b < hi; b++) if (seg[i + b - lo]) w |= 1ULL << b;
            B[i / 64] = w;
        }
        free(seg);
    }
    /* masques : indices des impairs <= X1 et <= X */
    uint64_t i1 = (X1 - 1) / 2, iX = (X - 1) / 2;           /* dernier indice inclus */
    uint64_t w1 = i1 / 64, wX = iX / 64;
    uint64_t m1 = (i1 % 64 == 63) ? ~0ULL : ((1ULL << (i1 % 64 + 1)) - 1);
    uint64_t mX = (iX % 64 == 63) ? ~0ULL : ((1ULL << (iX % 64 + 1)) - 1);
    uint64_t nh = H / 2;
    uint64_t *c1 = calloc(nh + 1, 8), *cX = calloc(nh + 1, 8);
    #pragma omp parallel for schedule(dynamic)
    for (uint64_t t = 1; t <= nh; t++) {                    /* h = 2t : décalage de t bits */
        uint64_t q = t >> 6, rr = t & 63, a1 = 0, aX = 0;
        for (uint64_t w = 0; w <= wX; w++) {
            uint64_t sh = rr ? ((B[w + q] >> rr) | (B[w + q + 1] << (64 - rr))) : B[w + q];
            uint64_t x = B[w] & sh;
            if (w == wX) x &= mX;
            aX += __builtin_popcountll(x);
            if (w < w1) a1 += __builtin_popcountll(x);
            else if (w == w1) a1 += __builtin_popcountll(x & m1);
        }
        c1[t] = a1; cX[t] = aX;
    }
    printf("# paires (p, p+h), p premier impair <= X1 = %.0f et <= X = %.0f, h pair <= %llu\n", (double)X1, (double)X,
           (unsigned long long)H);
    for (uint64_t t = 1; t <= nh; t++) printf("h %llu %llu %llu\n", (unsigned long long)(2 * t),
                                              (unsigned long long)c1[t], (unsigned long long)cX[t]);
    /* premiers <= X par colonne vivante du MS-30 (et pi(X1), pi(X)) */
    uint64_t col[30] = {0}, pi1 = 1, piX = 1;               /* le premier 2 compté à part */
    for (uint64_t w = 0; w <= wX; w++) {
        uint64_t x = B[w];
        if (w == wX) x &= mX;
        while (x) {
            int b = __builtin_ctzll(x); x &= x - 1;
            uint64_t v = 2 * (64 * w + b) + 1;
            col[v % 30]++; piX++;
            if (v <= X1) pi1++;
        }
    }
    printf("pi %llu %llu\n", (unsigned long long)pi1, (unsigned long long)piX);
    printf("colonnes");
    for (int a = 1; a < 30; a++) if (col[a]) printf(" %d:%llu", a, (unsigned long long)col[a]);
    printf("\n");
    return 0;
}
