// dust_ell.c — poussières d'exposant ℓ (4.C.156) : E_ℓ(x) = π(x; ℓ, 1) − li(θ(x))/(ℓ − 1).
// Pour ℓ premier, la poussière {a mod N_k : a^ℓ ≡ 1} compte ℓ^π(p_k; ℓ, 1) cases et pèse ℓ^E_ℓ(p_k) dans la jauge
// critique ℓ^(−li(θ(p_k))/(ℓ−1)). ℓ = 2 : poussière d'Euclide, E_2 = π(x) − 1 − li(θ(x)) = −1 − A(x).
// ℓ = 4 : membre gaussien (racines quatrièmes modulo racines carrées), E_4 = π(x; 4, 1) − li(θ(x))/2.
// E_ℓ est constante entre deux premiers consécutifs. On suit, jusqu'à X : max E_ℓ, nombre de premiers p avec
// E_ℓ(p) > 0, mesure logarithmique Σ ln(p_{k+1}/p_k) sur ces paliers, et E_ℓ aux paliers géométriques.
// Crible d'Ératosthène segmenté sur les impairs ; θ en long double compensé (Kahan) ; li(θ) recalculé exactement
// (série de Ramanujan) au début de chaque segment, puis mis à jour par li(θ + δ) = li(θ) + δ/ln θ (erreur < 1e−9).
// Usage : ./dust_ell X [nb_paliers]      ex. ./dust_ell 1e10 400
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

typedef long double LD;
static const int NL = 7;
static const int ELL[7] = {2, 3, 4, 5, 7, 11, 13};

static LD li_ram(LD x) {          // li(x) = γ + ln ln x + √x Σ (−1)^(n−1) (ln x)^n / (n! 2^(n−1)) Σ_{k ≤ (n−1)/2} 1/(2k+1)
    const LD g = 0.577215664901532860606512090082L;
    LD L = logl(x), s = 0, term = 1, inner = 0;
    for (int n = 1; n < 400; n++) {
        term *= L / n;                                  // (ln x)^n / n!
        if ((n - 1) % 2 == 0) inner += 1.0L / (n);      // ajoute 1/(2k+1) quand n − 1 = 2k
        LD t = term / powl(2.0L, n - 1) * inner;
        s += (n % 2 ? t : -t);
        if (fabsl(t) < 1e-30L * fabsl(s) && n > 2 * L) break;
    }
    return g + logl(L) + sqrtl(x) * s;
}

int main(int argc, char **argv) {
    double Xd = argc > 1 ? atof(argv[1]) : 1e9;
    int npal = argc > 2 ? atoi(argv[2]) : 300;
    uint64_t X = (uint64_t)Xd;
    uint64_t sq = (uint64_t)sqrtl((LD)X) + 2;
    // petits premiers
    char *sm = calloc(sq + 1, 1);
    uint32_t *pr = malloc(sizeof(uint32_t) * (sq / 2 + 10)); int np = 0;
    for (uint64_t i = 2; i <= sq; i++) if (!sm[i]) { pr[np++] = (uint32_t)i; for (uint64_t j = i * i; j <= sq; j += i) sm[j] = 1; }
    // paliers géométriques
    double *pal = malloc(sizeof(double) * (npal + 1)); int ip = 0;
    for (int i = 0; i <= npal; i++) pal[i] = 100.0 * pow(X / 100.0, (double)i / npal);
    // état
    LD theta = 0, comp = 0; uint64_t pi_all = 0;
    uint64_t cnt[7] = {0}, npos[7] = {0};
    double logpos[7] = {0}, Emax[7], xmax[7];
    for (int j = 0; j < NL; j++) { Emax[j] = -1e300; xmax[j] = 0; }
    double E_cur[7]; int pos_cur[7]; uint64_t plast = 0;
    for (int j = 0; j < NL; j++) { E_cur[j] = 0; pos_cur[j] = 0; }
    LD liT = 0; LD lnT = 1;
    uint64_t first_neg_A = 0, nfailA = 0;   // A(x) = li(θ(x)) − π(x) ≤ 0 pour x ≥ 11 ?
    // traiter 2 à la main
    const uint64_t SEG = 1u << 22;          // nombres impairs par segment
    unsigned char *seg = malloc(SEG);
    printf("# X = %.3e ; ℓ = 2 (Euclide), 3, 4 (gaussien), 5, 7, 11, 13\n", Xd);
    printf("# palier x | E_2 E_3 E_4 E_5 E_7 E_11 E_13 | normalisés (ℓ−1) ln x E_ℓ/√x pour ℓ ≥ 3, ln²x E_2/√x\n");
    // premier 2
    {
        uint64_t p = 2; theta = logl(2.0L); pi_all = 1;
        // aucune classe : 2 n'est ≡ 1 mod ℓ pour aucun ℓ ≥ 3 ; pour ℓ = 2 on compte les premiers impairs
        plast = p;
    }
    for (uint64_t lo = 3; lo <= X; lo += 2 * SEG) {
        uint64_t hi = lo + 2 * SEG - 2; if (hi > X) hi = X;    // impairs lo, lo+2, ..., hi
        uint64_t n = (hi - lo) / 2 + 1;
        memset(seg, 1, n);
        for (int k = 1; k < np; k++) {   // ignore 2
            uint64_t p = pr[k]; if (p * p > hi) break;
            uint64_t s = p * p; if (s < lo) { s = ((lo + p - 1) / p) * p; if (s % 2 == 0) s += p; }
            for (uint64_t m = s; m <= hi; m += 2 * p) seg[(m - lo) / 2] = 0;
        }
        // li(θ) exact au début du segment (θ ≥ θ(3) > 1)
        if (theta > 1.5L) { liT = li_ram(theta); lnT = logl(theta); }
        for (uint64_t i = 0; i < n; i++) {
            if (!seg[i]) continue;
            uint64_t p = lo + 2 * i;
            if (p < 2) continue;
            // palier [plast, p) : E constant = E_cur
            double lr = log((double)p / (double)plast);
            for (int j = 0; j < NL; j++) if (pos_cur[j]) logpos[j] += lr;
            // mise à jour au premier p
            LD lp = logl((LD)p);
            LD y = lp - comp; LD t = theta + y; comp = (t - theta) - y; theta = t;
            pi_all++;
            if (theta < 1e5L || (pi_all & 1023) == 0) liT = li_ram(theta);      // recalage exact
            else liT += lp / logl(theta - 0.5L * lp);                            // point milieu
            lnT = logl(theta);
            for (int j = 0; j < NL; j++) {
                int l = ELL[j];
                if (l == 2) cnt[j]++;            // premiers impairs
                else if (p % l == 1) cnt[j]++;
                double E = (double)((LD)cnt[j] - liT / (l == 4 ? 2 : (l - 1)));
                E_cur[j] = E; pos_cur[j] = E > 0;
                if (E > 0) npos[j]++;
                if (E > Emax[j]) { Emax[j] = E; xmax[j] = (double)p; }
            }
            if (p >= 11) { LD A = liT - (LD)pi_all; if (A <= 0) { nfailA++; if (!first_neg_A) first_neg_A = p; } }
            plast = p;
            while (ip <= npal && pal[ip] <= (double)p) {
                double x = pal[ip], lx = log(x), sx = sqrt(x);
                printf("%.6e", x);
                for (int j = 0; j < NL; j++) printf(" %.4f", E_cur[j]);
                printf(" |");
                for (int j = 0; j < NL; j++) {
                    int l = ELL[j];
                    double nz = (l == 2) ? E_cur[j] * lx * lx / sx : E_cur[j] * (l == 4 ? 2 : l - 1) * lx / sx;
                    printf(" %.4f", nz);
                }
                printf("\n");
                ip++;
            }
        }
    }
    // dernier palier jusqu'à X
    double lr = log((double)X / (double)plast);
    for (int j = 0; j < NL; j++) if (pos_cur[j]) logpos[j] += lr;
    double lX = log(Xd / 2.0);
    printf("# π(X) = %llu ; θ(X) = %.6Lf ; θ(X) − X = %.3Lf ; li(θ(X)) − π(X) = %.4Lf\n",
           (unsigned long long)pi_all, theta, theta - (LD)X, li_ram(theta) - (LD)pi_all);
    printf("# A(x) = li(θ(x)) − π(x) ≤ 0 pour x ≥ 11 : %llu fois (premier : %llu)\n",
           (unsigned long long)nfailA, (unsigned long long)first_neg_A);
    for (int j = 0; j < NL; j++)
        printf("# ℓ = %2d : π(X; ℓ, 1) = %llu ; E_ℓ(X) = %.4f ; max E_ℓ = %.4f en x = %.6e ; premiers avec E_ℓ > 0 : %llu ;"
               " mesure log. de {E_ℓ > 0} : %.6f (part %.3e)\n", ELL[j], (unsigned long long)cnt[j], E_cur[j], Emax[j], xmax[j],
               (unsigned long long)npos[j], logpos[j], logpos[j] / lX);
    return 0;
}
