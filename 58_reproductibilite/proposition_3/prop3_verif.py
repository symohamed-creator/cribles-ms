# Contrôle indépendant de la proposition 3 généralisée (corollaire 151.3) :
# pour tout n multiple de 6, n = 2^e 3^f n' (e, f ≥ 1, n' premier à 6), et toute classe c mod 6,
#   Σ_{t ≡ c (6), t² ≤ 4n} H(4n − t²) + h_c(n) = A·B·σ(n'),
# A = 2^e (c impair) ou 2^e − 1 (c pair), B = 3^f (3 ∤ c) ou 3^f − 1 (3 | c),
# h_c(n) = ½ [Σ_{d|n, d+n/d ≡ c} min(d, n/d) + Σ_{d|n, d+n/d ≡ −c} min(d, n/d)].
# 12·H vient de h12.c (formes réduites) : ./h12 130000 > h12.bin
import numpy as np, sys
NM = int(sys.argv[1]) if len(sys.argv) > 1 else 32000
h = np.fromfile('h12.bin', dtype=np.int64)
assert len(h) > 4 * NM
ref = {0: -1, 3: 4, 4: 6, 7: 12, 8: 12, 11: 12, 12: 16, 15: 24, 16: 18, 20: 24, 23: 36, 24: 24, 27: 16, 28: 24}
assert all(h[k] == v for k, v in ref.items())
def divisors(n):
    ds, d = [], 1
    while d * d <= n:
        if n % d == 0: ds += [d] if d * d == n else [d, n // d]
        d += 1
    return ds
bad = 0
for n in range(1, 2000):            # Kronecker–Hurwitz
    T = int((4 * n) ** 0.5)
    s = sum(int(h[4 * n - t * t]) for t in range(-T, T + 1))
    ds = divisors(n)
    bad += s != 12 * (2 * sum(ds) - sum(min(d, n // d) for d in ds))
print('Kronecker–Hurwitz, n < 2000 : échecs', bad)
nb = bad = 0
for n in range(6, NM + 1, 6):
    e, m = 0, n
    while m % 2 == 0: m //= 2; e += 1
    f = 0
    while m % 3 == 0: m //= 3; f += 1
    sigp = sum(divisors(m)); ds = divisors(n); T = int((4 * n) ** 0.5)
    tot = [0] * 6
    for t in range(-T, T + 1): tot[t % 6] += int(h[4 * n - t * t])
    for c in range(6):
        hc2 = sum(min(d, n // d) for d in ds if (d + n // d - c) % 6 == 0) + \
              sum(min(d, n // d) for d in ds if (d + n // d + c) % 6 == 0)
        A = 2**e if c % 2 else 2**e - 1
        B = 3**f if c % 3 else 3**f - 1
        nb += 1; bad += tot[c] + 6 * hc2 != 12 * A * B * sigp
print(f'corollaire 151.3 : {nb} égalités (n multiple de 6, n ≤ {NM}, six classes), échecs {bad}')
