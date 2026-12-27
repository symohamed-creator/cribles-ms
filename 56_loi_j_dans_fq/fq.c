/* Les cribles MS, encart VIII : le crible de F_q[T], q premier impair.
   Pour le degré n, on calcule pour chaque polynôme unitaire f le nombre w(f) de facteurs irréductibles distincts de degré < n
   et un drapeau « divisible par un carré », par un crible multiplicatif : les multiples de chaque irréductible P (et de P²)
   sont parcourus en code de Gray q-aire réfléchi (un chiffre change de ±1 à chaque pas, f change de ±P·T^j).
   Sorties : π_q(n), Σ μ(f), corrélations de Chowla Σ μ(f)μ(f + h), paires (f, f + h) d'irréductibles pour quelques h,
   et, si q^n ≤ PELLET_MAX, le contrôle de Pellet : μ(f) = (−1)^n χ(disc f) pour tout f sans facteur carré, disc f = 0 sinon.
   Usage : ./fq q n            gcc -O3 -march=native fq.c -o fq */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

#define PELLET_MAX 2500000ULL
static int q, n;
static uint64_t Q[40];
static uint8_t *W, *SQ, *MARK;

/* parcourt les multiples unitaires de degré nn du polynôme unitaire P (chiffres pd[0..e], pd[e] = 1) ;
   mode 0 : MARK[idx] = 1 ; mode 1 : W[idx]++ ; mode 2 : SQ[idx] = 1 */
static void multiples(const int *pd, int e, int nn, int mode) {
    int m = nn - e;                    /* chiffres inférieurs du cofacteur g, unitaire de degré m */
    int fd[40], a[40], o[40], fo[41];
    memset(fd, 0, sizeof(fd));
    uint64_t idx = 0;
    for (int k = 0; k < e; k++) { fd[m + k] = pd[k]; idx += (uint64_t)pd[k] * Q[m + k]; }
    for (int j = 0; j < m; j++) { a[j] = 0; o[j] = 1; fo[j] = j; }
    fo[m] = m;
    for (;;) {
        if (mode == 0) MARK[idx] = 1; else if (mode == 1) W[idx]++; else SQ[idx] = 1;
        int j = fo[0]; fo[0] = 0;
        if (j == m) break;
        int d = o[j];
        a[j] += d;
        for (int k = 0; k <= e; k++) {          /* f += d · P · T^j */
            int pos = j + k, old = fd[pos];
            int nw = old + d * pd[k];
            nw %= q; if (nw < 0) nw += q;
            if (nw != old) { idx += ((int64_t)nw - old) * (int64_t)Q[pos]; fd[pos] = nw; }
        }
        if (a[j] == 0 || a[j] == q - 1) { o[j] = -o[j]; fo[j] = fo[j + 1]; fo[j + 1] = j + 1; }
    }
}

static void digits(uint64_t idx, int deg, int *d) { for (int i = 0; i < deg; i++) { d[i] = idx % q; idx /= q; } d[deg] = 1; }

/* ---------------------------------------------------------------- résultant et discriminant sur F_q */
static int pw(int a, int e) { long r = 1, b = ((a % q) + q) % q; while (e) { if (e & 1) r = r * b % q; b = b * b % q; e >>= 1; } return (int)r; }
static int inv(int a) { return pw(a, q - 2); }
static int resultant(int *A0, int da, int *B0, int db) {      /* degrés effectifs, coefficients dominants non nuls */
    int A[40], B[40], R[40];
    memcpy(A, A0, sizeof(int) * (da + 1)); memcpy(B, B0, sizeof(int) * (db + 1));
    long r = 1;
    while (db > 0) {
        memcpy(R, A, sizeof(int) * (da + 1));
        int il = inv(B[db]);
        for (int i = da; i >= db; i--) {
            int c = (int)((long)R[i] * il % q);
            if (c) for (int k = 0; k <= db; k++) { R[i - db + k] = (int)((R[i - db + k] - (long)c * B[k]) % q); if (R[i - db + k] < 0) R[i - db + k] += q; }
        }
        int dr = db - 1; while (dr >= 0 && R[dr] == 0) dr--;
        if (dr < 0) return 0;
        if (((long)da * db) & 1) r = (q - r) % q;
        r = r * pw(B[db], da - dr) % q;
        memcpy(A, B, sizeof(int) * (db + 1)); da = db;
        memcpy(B, R, sizeof(int) * (dr + 1)); db = dr;
    }
    return (int)(r * pw(B[0], da) % q);
}
static int chi(int x) { x = ((x % q) + q) % q; if (x == 0) return 0; return pw(x, (q - 1) / 2) == 1 ? 1 : -1; }
static int disc_monic(int *f, int deg) {
    int df[40], dd = deg - 1;
    for (int i = 1; i <= deg; i++) df[i - 1] = (int)((long)i * f[i] % q);
    while (dd >= 0 && df[dd] == 0) dd--;
    if (dd < 0) return 0;
    int r = resultant(f, deg, df, dd);
    if ((((long)deg * (deg - 1) / 2) & 1)) r = (q - r) % q;
    return r;
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage : %s q n\n", argv[0]); return 1; }
    q = atoi(argv[1]); n = atoi(argv[2]);
    Q[0] = 1; for (int i = 1; i < 40; i++) Q[i] = Q[i - 1] * q;
    /* irréductibles de degré 1 .. n − 1, degré par degré */
    uint32_t **irr = calloc(n, sizeof(uint32_t *)); uint64_t *nirr = calloc(n, sizeof(uint64_t));
    int pd[40];
    for (int e = 1; e < n; e++) {
        MARK = calloc(Q[e], 1);
        for (int d = 1; 2 * d <= e; d++)
            for (uint64_t i = 0; i < nirr[d]; i++) { digits(irr[d][i], d, pd); multiples(pd, d, e, 0); }
        uint64_t c = 0; for (uint64_t i = 0; i < Q[e]; i++) if (!MARK[i]) c++;
        irr[e] = malloc(sizeof(uint32_t) * (c + 1)); nirr[e] = 0;
        for (uint64_t i = 0; i < Q[e]; i++) if (!MARK[i]) irr[e][nirr[e]++] = (uint32_t)i;
        free(MARK);
    }
    /* degré n : facteurs distincts et carrés */
    W = calloc(Q[n], 1); SQ = calloc(Q[n], 1);
    for (int e = 1; e < n; e++)
        for (uint64_t i = 0; i < nirr[e]; i++) {
            digits(irr[e][i], e, pd);
            multiples(pd, e, n, 1);
            if (2 * e <= n) {                      /* P² */
                int p2[40]; memset(p2, 0, sizeof(p2));
                for (int a = 0; a <= e; a++) for (int b = 0; b <= e; b++) p2[a + b] = (p2[a + b] + pd[a] * pd[b]) % q;
                multiples(p2, 2 * e, n, 2);
            }
        }
    /* comptes */
    #define MU(i) (SQ[i] ? 0 : (W[i] == 0 ? -1 : ((W[i] & 1) ? -1 : 1)))
    uint64_t pi = 0, sqf = 0;
    long long smu = 0, ch1 = 0, chT = 0;
    uint64_t tw1 = 0, tw2 = 0, twT = 0, twT1 = 0, twTT = 0, twT2 = 0;
    for (uint64_t i = 0; i < Q[n]; i++) {
        int d0 = i % q, d1 = (i / q) % q, d2 = n > 2 ? (int)((i / Q[2]) % q) : 0;
        uint64_t j1 = i - d0 + (d0 + 1) % q;                     /* f + 1 */
        uint64_t j2 = i - d0 + (d0 + 2) % q;                     /* f + 2 */
        uint64_t jT = i - d1 * Q[1] + ((d1 + 1) % q) * Q[1];     /* f + T */
        uint64_t jT1 = jT - d0 + (d0 + 1) % q;                   /* f + T + 1 */
        uint64_t jTT = jT - d2 * Q[2] + ((d2 + 1) % q) * Q[2];   /* f + T² + T */
        uint64_t jT2 = i - d2 * Q[2] + ((d2 + 1) % q) * Q[2];    /* f + T² */
        int m = MU(i);
        smu += m; if (m) sqf++;
        ch1 += m * MU(j1); chT += m * MU(jT);
        if (W[i] == 0) {
            pi++;
            tw1 += (W[j1] == 0); tw2 += (W[j2] == 0); twT += (W[jT] == 0); twT1 += (W[jT1] == 0);
            if (n > 2) { twTT += (W[jTT] == 0); twT2 += (W[jT2] == 0); }
        }
    }
    printf("q %d n %d\npi %llu\nsansCarre %llu\nsommeMu %lld\nchowla1 %lld\nchowlaT %lld\n", q, n,
           (unsigned long long)pi, (unsigned long long)sqf, smu, ch1, chT);
    printf("paires h=1 %llu\npaires h=2 %llu\npaires h=T %llu\npaires h=T+1 %llu\npaires h=T2+T %llu\npaires h=T2 %llu\n",
           (unsigned long long)tw1, (unsigned long long)tw2, (unsigned long long)twT, (unsigned long long)twT1,
           (unsigned long long)twTT, (unsigned long long)twT2);
    /* contrôle de Pellet */
    if (Q[n] <= PELLET_MAX) {
        uint64_t ok = 0, ko = 0, zero_ok = 0;
        int f[40];
        for (uint64_t i = 0; i < Q[n]; i++) {
            digits(i, n, f);
            int D = disc_monic(f, n), m = MU(i);
            if (m == 0) { if (D == 0) zero_ok++; else ko++; }
            else { int s = ((n & 1) ? -1 : 1) * chi(D); if (s == m) ok++; else ko++; }
        }
        printf("pellet ok %llu zero %llu echecs %llu\n", (unsigned long long)ok, (unsigned long long)zero_ok, (unsigned long long)ko);
    }
    return 0;
}
