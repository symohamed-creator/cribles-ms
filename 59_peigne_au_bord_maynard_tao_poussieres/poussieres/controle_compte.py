# controle_compte.py — |{a mod N_k : a^ℓ ≡ 1}| = ℓ^π(p_k; ℓ, 1), par énumération directe (N_k ≤ 510 510) (4.C.156)
from math import prod
P = [2, 3, 5, 7, 11, 13, 17]
ok = 0; tot = 0
for k in range(1, len(P) + 1):
    N = prod(P[:k])
    for l in [2, 3, 5, 7, 11, 13]:
        c = sum(1 for a in range(N) if pow(a, l, N) == 1)
        attendu = l ** sum(1 for p in P[:k] if p % l == 1) if l != 2 else 2 ** (k - 1)
        tot += 1; ok += (c == attendu)
        if k == len(P): print(f'N = {N}, ℓ = {l} : {c} cases (attendu {attendu})')
print(f'{ok}/{tot} égalités')
