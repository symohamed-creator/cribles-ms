# Statistiques des cribles MS — programme reproductible
# Usage : python3 statistiques_ms.py [N]      (N = borne, défaut 10 000 000)
# Dépendances : Python 3 seul. Durée indicative : ~1 min pour N = 10^7.
import sys
from math import isqrt, gcd
from collections import Counter

N = int(sys.argv[1]) if len(sys.argv) > 1 else 10_000_000

# 1. Crible d'Ératosthène : s[n] = 1 si n premier
s = bytearray([1]) * (N + 1); s[0] = s[1] = 0
for i in range(2, isqrt(N) + 1):
    if s[i]:
        s[i*i::i] = bytearray(len(range(i*i, N + 1, i)))
P = [n for n in range(7, N + 1) if s[n]]          # premiers > 5
print(f"Borne N = {N:,} ; premiers > 5 : {len(P):,}")

# 2. Répartition par colonne du MS-30 (Dirichlet)
live = [1, 7, 11, 13, 17, 19, 23, 29]
C = Counter(p % 30 for p in P)
print("Premiers par colonne du MS-30 :", [(c, C[c]) for c in live])

# 3. Transition : colonne du premier suivant
T = Counter((a % 30, b % 30) for a, b in zip(P, P[1:]))
tot = sum(T.values())
print("Suivant dans la même colonne : %.2f %%" % (100 * sum(T[(c, c)] for c in live) / tot))
print("Suivant dans la colonne d'après : %.2f %%" % (100 * sum(T[(c, live[(i+1) % 8])] for i, c in enumerate(live)) / tot))
q = len(P) / sum(1 for n in range(7, N + 1) if gcd(n, 30) == 1)
meca_same = sum((1 - q)**(8*k + 7) * q for k in range(500))
meca_next = sum((1 - q)**(8*k) * q for k in range(500))
print("Modèle sans mémoire (q = %.4f) : même colonne %.2f %%, colonne d'après %.2f %%" % (q, 100*meca_same, 100*meca_next))

# 4. Écarts entre premiers consécutifs
G = Counter(b - a for a, b in zip(P, P[1:]))
print("Écarts (part en %) :", [(g, round(100 * G[g] / tot, 2)) for g in (2, 4, 6, 8, 10, 12, 18, 30)])

# 5. Écarts en tours de roue dans la colonne 1
L = [p for p in P if p % 30 == 1]
G1 = Counter((b - a) // 30 for a, b in zip(L, L[1:])); t1 = sum(G1.values())
print("Colonne 1, écart en tours (part en %) :", [(k, round(100 * G1[k] / t1, 2)) for k in range(1, 9)])
print("Rapports successifs :", [round(G1[k+1] / G1[k], 3) for k in range(1, 7)])

# 6. Variance / moyenne du nombre de premiers de la colonne 1 par bloc de 100 tours (3 000 nombres)
B = Counter(p // 3000 for p in L)
vals = [B.get(i, 0) for i in range(100, N // 3000)]
m = sum(vals) / len(vals); v = sum((x - m)**2 for x in vals) / len(vals)
print("Colonne 1, blocs de 3 000 : moyenne %.2f, variance %.2f, rapport %.2f" % (m, v, v / m))
