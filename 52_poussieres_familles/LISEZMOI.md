# 52_poussieres_familles — chaque famille a sa poussière

Programmes de l'encart IV de la partie 4 de l'article « Les cribles MS » : **chaque famille a sa poussière**.
Poussée à l'infini, la roue des cribles MS devient une poussière de Cantor (encart I, théorème B). Une famille
(jumeaux, cousins, sexy, Sophie Germain, n² + 1…) ne garde, à chaque gardien p, que les cases où toutes ses formes
restent vivantes : c'est sa poussière.

- **Théorème I, la poussière d'une famille.** Elle est vide si et seulement si un seul gardien ferme tous les restes
  (verrou) ; sinon elle a la dimension 1 des premiers, et le rapport de sa longueur à celle des premiers (à la
  puissance m, le nombre de formes) tend vers la constante de Hardy et Littlewood. Sur chaque marche p² → q² de
  l'escalier, la poussière est la famille elle-même.
- **Loi J.** Chaque famille compte ses membres à la longueur de sa poussière : neuf familles mesurées jusqu'à 10¹¹
  (ou n < 10⁸ pour les polynômes) suivent la prévision à 0,05 % près.
- **Théorème K, les poussières d'exposants.** Pour k·2ⁿ ± 1, la poussière vit dans la roue des exposants : celle de
  Mersenne est la poussière des premiers, celle de Fermat ne maigrit jamais, et celle de 78 557·2ⁿ + 1 se vide sous
  sept gardiens (recouvrement de Sierpiński).

Les comptes sont des observations sur des bornes finies : ils ne démontrent rien au-delà de ces bornes.

## Compilation

```sh
make              # ou : gcc -O3 -march=native -fopenmp familles.c -o familles -lm
                  #      gcc -O3 -march=native -fopenmp polynomes.c -o polynomes
make controle     # contrôles indépendants (quinze secondes ; 1 Go de mémoire)
```

Sans `-fopenmp`, les deux programmes tournent sur un seul cœur et donnent les mêmes sorties.
Les scripts Python demandent numpy, sympy et mpmath.

## Programmes

| Programme | Ce qu'il calcule | Usage | Durée (2 cœurs) |
|---|---|---|---|
| `familles.c` | crible d'Ératosthène segmenté sur les impairs : membres des huit familles (p, p + 2), (p, p + 4), (p, p + 6), (p, 2p + 1), (p, p + 2, p + 6), (p, p + 4, p + 6), (p, p + 2, p + 6, p + 8), (p, p + 2, p + 4) par décade de p ; paires de jumeaux, cousins et sexy de chaque marche p² → q² (fichier `resultats/marches_familles.txt` : p, q, jumeaux, cousins, sexy) | `./familles 1e11` | 5 min 48 s |
| `polynomes.c` | premiers de n² + 1 et de n² + n + 41 pour n < 10ᵏ, par division d'essai puis Miller–Rabin déterministe sur 64 bits (bases de Sinclair) | `./polynomes 1e8` | 29 s |
| `familles.py` | ν(p) (restes fermés par le gardien p), colonnes ouvertes des MS-6 à MS-2310, entiers éternels | `python3 familles.py` | instantané |
| `constantes.py` | constantes de Hardy–Littlewood et de Bateman–Horn (produit jusqu'à 10⁷, accéléré pour les polynômes par L(1, χ)) | `python3 constantes.py` | secondes |
| `previsions.py` | prévisions par les intégrales ∫ dt/lnᵐ t (∫ dt/(ln t · ln(2t + 1)) pour Sophie Germain) et Σ 1/ln f(n) | `python3 previsions.py` | secondes |
| `expo.py` | gardien de chaque exposant n (plus petit facteur de 2ⁿ − 1), plus petits facteurs de M_p, ordre d'arrivée des exposants premiers, facteurs de Fermat, recouvrements de Sierpiński et de Riesel | `python3 expo.py` | secondes |
| `mersenne.py` | loi de Lenstra–Pomerance–Wagstaff et de Gillies face aux 52 exposants connus | `python3 mersenne.py` | secondes |
| `controle.py` | contrôles par des calculs indépendants : crible numpy, polynômes rayés gardien par gardien (la poussière elle-même), théorème chinois, valeurs connues des constantes, facteurs et recouvrements | `python3 controle.py` | 15 s |

`make familles_1e11`, `make polynomes_1e8` et `make analyses` refont tous les calculs ; les sorties obtenues sont
dans `resultats/`.

## Résultats (dossier `resultats/`)

### Familles jusqu'à 10¹¹ — `familles_1e11.txt`, `previsions.json`

| Famille | membres p ≤ 10¹¹ | prévus | rapport |
|---|---|---|---|
| jumeaux (p, p + 2) | 224 376 048 | 224 368 865 | 1,00003 |
| cousins (p, p + 4) | 224 373 161 | 224 368 865 | 1,00002 |
| sexy (p, p + 6) | 448 725 003 | 448 737 729 | 0,99997 |
| Sophie Germain (p, 2p + 1) | 218 116 524 | 218 116 102 | 1,00000 |
| triplets (p, p + 2, p + 6) | 20 093 124 | 20 089 654 | 1,00017 |
| triplets (p, p + 4, p + 6) | 20 081 601 | 20 089 654 | 0,99960 |
| quadruplets (p, p + 2, p + 6, p + 8) | 1 209 318 | 1 209 956 | 0,99947 |
| (p, p + 2, p + 4), verrouillée | 1 (3, 5, 7) | — | — |

Sur l'escalier, jusqu'à 316 223² ≈ 10¹¹ : chaque marche à partir de 3² porte au moins 2 paires de jumeaux,
2 de cousins et 3 de sexy ; au moins 10 dès la marche de 271 (jumeaux), de 229 (cousins) et de 103 (sexy).

### Polynômes — `polynomes_1e8.txt`

| | n < 10⁷ | n < 10⁸ | prévus (n < 10⁸) | rapport |
|---|---|---|---|---|
| n² + 1 premier | 456 362 | 3 954 181 | 3 955 219 | 0,99974 |
| n² + n + 41 premier | 2 208 196 | 19 132 651 | 19 129 221 | 1,00018 |

Les comptes portent sur n = 1 à 10ᵏ − 1. Pour n ≤ 10⁸, il faut ajouter n = 10⁸ pour n² + n + 41 :
10¹⁶ + 10⁸ + 41 est premier (19 132 652 valeurs premières), alors que 10¹⁶ + 1 ne l'est pas.

### Colonnes ouvertes — `familles_colonnes.json`

| Famille | ν(2)·ν(3)·ν(5) | colonnes MS-6 · MS-30 · MS-210 · MS-2310 | entiers éternels |
|---|---|---|---|
| jumeaux, Sophie Germain | 1 · 2 · 2 | 1 · 3 · 15 · 135 | −1 |
| cousins | 1 · 2 · 2 | 1 · 3 · 15 · 135 | aucun |
| sexy | 1 · 1 · 2 | 2 · 6 · 30 · 270 | aucun |
| triplets | 1 · 2 · 3 | 1 · 2 · 8 · 64 | aucun |
| quadruplets | 1 · 2 · 4 | 1 · 1 · 3 · 21 | aucun |
| n² + 1 | 1 · 0 · 2 | 3 · 9 · 63 · 693 | 0 |
| n² + n + 41 | 0 · 0 · 0 (jusqu'à 37) | 6 · 30 · 210 · 2310 | aucun |
| (p, p + 2, p + 4) ; n² + n + 2 | verrou en 3 ; en 2 | 0 | — |

Constantes : 2C₂ = 1,3203236 (jumeaux, cousins, Sophie Germain), 4C₂ = 2,6406473 (sexy), 2,8582486 (triplets),
4,1511809 (quadruplets), 1,3728135 (n² + 1), 6,63955 (n² + n + 41).

### Exposants — `expo.json`, `mersenne.json`

- Ordre d'arrivée des exposants premiers ℓ ≤ 61, rangés par leur gardien (plus petit facteur de 2^ℓ − 1) :
  2, 3, 11, 5, 23, 7, 37, 29, 43, 47, 53, 13, 41, 17, 59, 19, 31, 61. Les exposants de Mersenne tombent le plus
  tard possible, à 2^ℓ − 1 lui-même.
- Fermat : chaque facteur premier q de F_k vérifie ord_q(2) = 2^(k+1) et q ≡ 1 (mod 2^(k+2)) ; seize facteurs
  vérifiés, de 641 (F₅) à 59 649 589 127 497 217 (F₇).
- 78 557·2ⁿ + 1 : sept gardiens 3, 5, 7, 13, 19, 37, 73 couvrent les 36 colonnes de la roue des exposants ;
  509 203·2ⁿ − 1 : six gardiens 3, 5, 7, 13, 17, 241 couvrent les 24 colonnes. Les deux recouvrements sont minimaux.
- Mersenne : jusqu'à 82 589 933 (liste complète), 51 exposants connus, 51,6 prévus par Lenstra–Pomerance–Wagstaff,
  54,1 par Gillies ; Fermat : 0,89 premier attendu après F₄, 1,5·10⁻⁸ après F₃₂.

### Contrôles — `controle.txt`

1 473 contrôles, aucun échec : comptes des familles jusqu'à 10⁸, 1 228 marches, polynômes jusqu'à n < 10⁷ par la
poussière (chaque gardien raye les n où il divise la valeur), colonnes et théorème chinois, constantes, facteurs
de Fermat et de Mersenne, recouvrements et leur minimalité, loi de Mersenne.
