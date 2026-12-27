#!/usr/bin/env python3
# machine.py — théorème L (e), la machine d'Euclide : N_k + 1 donne toujours un premier nouveau ; N_k ± 1 (jumeaux) et (N_k − 1, 2N_k − 1)
# (Sophie Germain) sont dans la poussière de leur famille au niveau k, mais ne sont presque jamais membres.
import math, json, time
from sympy import primerange, factorint

def mr(n, bases=(2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)):
    if n < 2: return False
    for p in bases:
        if n % p == 0: return n == p
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in bases:
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else:
            return False
    return True

def probable(n):
    # un témoin de Fermat en base 2 élimine presque tous les composés ; confirmation par Miller–Rabin
    if pow(2, n - 1, n) != 1: return False
    return mr(n)

t0 = time.time()
P = list(primerange(2, 2001))
N = 1
nouveaux, jum, sg, plus, moins = [], [], [], [], []
for k, p in enumerate(P, 1):
    N *= p
    a, b, c = probable(N - 1), probable(N + 1), probable(2 * N - 1)
    if b: plus.append(p)
    if a: moins.append(p)
    if a and b: jum.append(p)
    if a and c: sg.append(p)
    if k <= 11:
        f = factorint(N + 1)
        nouveaux.append((p, N + 1, min(f), {str(q): e for q, e in f.items()}))
print("N_k + 1 premier pour p =", plus)
print("N_k − 1 premier pour p =", moins)
print("paires de jumeaux N_k ± 1 pour p =", jum)
print("paires de Sophie Germain (N_k − 1, 2N_k − 1) pour p =", sg)
for p, n, q, f in nouveaux: print(f"  p = {p:2d} : N + 1 = {n} = {f} ; plus petit facteur {q} > {p}")
# espérance du nombre de paires jumelles au-delà de p (Mertens) : Σ (e^γ ln p_k / ln N_k)^2
eg = math.exp(0.5772156649)
lnN, esp = 0.0, {}
for p in primerange(2, 10**6):
    lnN += math.log(p)
    if p > 11:
        pr = (eg * math.log(p) / lnN) ** 2
        for borne in (11, 2000):
            if p > borne: esp[borne] = esp.get(borne, 0) + pr
print("paires jumelles attendues au-delà de 11 :", round(esp[11], 3), " au-delà de 2 000 :", round(esp[2000], 4), "(somme jusqu'à 10^6)")
json.dump(dict(plus=plus, moins=moins, jumeaux=jum, sophie=sg, nouveaux=[(p, str(n), q) for p, n, q, f in nouveaux],
               esp11=esp[11], esp2000=esp[2000]), open('resultats/machine.json', 'w'), indent=1)
print("durée", round(time.time() - t0, 1), "s")
