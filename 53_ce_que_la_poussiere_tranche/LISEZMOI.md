# 53_ce_que_la_poussiere_tranche — facile ou difficile

Programmes de l'encart de la partie 7 de l'article « Les cribles MS » : **facile ou difficile, ce que la poussière
tranche**. La partie 7 énonce que l'infinité n'est démontrée que là où une multiplication se cache dans l'addition.
Les poussières des encarts I et IV permettent de classer les familles de premiers.

- **Théorème L, la poussière d'Euclide.** Une colonne a du crible MS-N a une démonstration à la manière d'Euclide si
  et seulement si a² ≡ 1 (mod N), c'est-à-dire si elle vaut ±1 à chaque gardien (Schur 1912, Murty 1988). Dans le
  MS-30 : 1, 11, 19, 29 ; pour 7, 13, 17, 23, il faut Dirichlet. Ces colonnes de signes forment une poussière de
  dimension 0. La machine d'Euclide (N_k + 1 a un facteur premier nouveau) cale pour les jumeaux.
- **Théorème M, croisements et parallèles.** Des formes qui se croisent, en deux variables, donnent l'infinité
  (Green, Tao, Ziegler) ; en une variable, deux formes sont toujours parallèles (jumeaux, cousins, sexy, Sophie
  Germain). Les progressions de trois premiers ont la même constante 2C₂ = 1,3203 que les jumeaux.
- **Théorème N, les tiroirs de Sophie Germain.** Par le théorème de Maynard sur les formes linéaires, appliqué à la
  chaîne n, 2n + 1, 4n + 3… (que l'entier éternel −1 garde ouverte), il existe d borné tel qu'une infinité de premiers
  p donnent 2^d (p + 1) − 1 premier.
- **Loi O, la ligne de partage** : un produit ou une seconde variable ; les chiffres manquants (Maynard, 2019) comme
  poussière mince qui porte une infinité de premiers.

Les comptes sont des observations sur des bornes finies : ils ne démontrent rien au-delà de ces bornes.

## Compilation

```sh
make              # ou : gcc -O3 -march=native -fopenmp tiroirs_chiffres.c -o tiroirs_chiffres -lm
make controle     # contrôles indépendants (dix secondes ; 1 Go de mémoire)
```

Sans `-fopenmp`, le programme tourne sur un seul cœur et donne les mêmes sorties. Les scripts Python demandent numpy,
sympy et mpmath.

## Programmes

| Programme | Ce qu'il calcule | Usage | Durée (2 cœurs) |
|---|---|---|---|
| `tiroirs_chiffres.c` | crible segmenté sur les impairs et Miller–Rabin déterministe sur 64 bits : pour p premier < X et d = 1 à D, les p tels que 2^d (p + 1) − 1 soit premier ; les premiers sans chacun des dix chiffres en base 10 ; la somme de 1/ln n sur les entiers sans ce chiffre (énumération exacte), par décade | `./tiroirs_chiffres 1e9 12` | 65 s |
| `analyse.py` | constantes des tiroirs (formule fermée et produit direct des densités locales), prévisions par l'intégrale, prévisions κ·Σ 1/ln n des chiffres manquants | `python3 analyse.py resultats/tiroirs_1e9.txt` | secondes |
| `euclide.py` | colonnes d'Euclide du MS-6 au MS-6469693230, leurs signes, la part 2^(k−1)/φ(N), les exemples du MS-6 | `python3 euclide.py` | instantané |
| `croisements.py` | cases vivantes des jumeaux et des progressions de trois premiers à chaque gardien ; égalité des densités relatives | `python3 croisements.py` | instantané |
| `machine.py` | primorielles N_k ± 1 jusqu'à p_k = 2 000 : premiers, paires jumelles, paires de Sophie Germain ; facteurs nouveaux de N_k + 1 ; espérance de Mertens | `python3 machine.py` | 10 s |
| `controle.py` | contrôles indépendants : tiroirs par Miller–Rabin en Python, chiffres par crible numpy, sommes recalculées, listes OEIS, densités exactes | `python3 controle.py` | 10 s |

`make calcul` et `make analyses` refont tous les calculs ; les sorties obtenues sont dans `resultats/`.

## Résultats (dossier `resultats/`)

### Les colonnes d'Euclide — `euclide.txt`

| crible | colonnes d'Euclide | colonnes vivantes | part |
|---|---|---|---|
| MS-6 | 2 | 2 | 1 |
| MS-30 | 4 (1, 11, 19, 29) | 8 | 1/2 |
| MS-210 | 8 (1, 29, 41, 71, 139, 169, 181, 209) | 48 | 1/6 |
| MS-2310 | 16 | 480 | 1/30 |
| MS-30030 | 32 | 5 760 | 1/180 |

Exemples : 6 × 5 × 11 − 1 = 329 = 7 × 47 (47, nouveau, sur le rayon −) ; (2 × 7 × 13)² + 3 = 33 127 = 157 × 211
(nouveaux, sur le rayon +).

### La machine d'Euclide — `machine.txt`

Jusqu'à p_k = 2 000 : N_k + 1 est premier pour p_k = 2, 3, 5, 7, 11, 31, 379, 1 019, 1 021 ; N_k − 1 pour
p_k = 3, 5, 11, 13, 41, 89, 317, 337, 991, 1 873. Les paires N_k ± 1 ne sont jumelles que pour p_k = 3, 5 et 11
(5 et 7, 29 et 31, 2 309 et 2 311) ; l'heuristique de Mertens n'en attend que 0,014 de plus après 2 000. Les paires
N_k − 1, 2N_k − 1 ne sont de Sophie Germain que pour p_k = 3 et 5.

### Croisements — `croisements.txt`

Au gardien p ≥ 3, les progressions a, a + b, a + 2b gardent (p − 1)(p − 2) cases sur p², les jumeaux p − 2 restes sur
p : même densité relative p(p − 2)/(p − 1)², donc même constante 2C₂ = 1,3203. Au gardien 7 : 30 cases sur 49,
5 restes sur 7, densité relative 35/36 dans les deux cas.

### Tiroirs de Sophie Germain jusqu'à 10⁹ — `tiroirs_1e9.txt`, `analyse.txt`

| d | 2^d − 1 | constante | p < 10⁹ comptés | prévus | rapport |
|---|---|---|---|---|---|
| 1 | 1 | 1,3203 | 3 308 859 | 3 307 888 | 1,0003 |
| 2 | 3 | 2,6406 | 6 392 963 | 6 396 567 | 0,9994 |
| 3 | 7 | 1,5844 | 3 715 962 | 3 714 882 | 1,0003 |
| 4 | 15 | 3,5209 | 7 995 518 | 7 998 880 | 0,9996 |
| 5 | 31 | 1,3659 | 3 010 302 | 3 009 555 | 1,0002 |
| 6 | 63 | 3,1688 | 6 776 947 | 6 778 059 | 0,9998 |
| 7 | 127 | 1,3309 | 2 765 296 | 2 765 942 | 0,9998 |
| 8 | 255 | 3,7556 | 7 586 608 | 7 589 628 | 0,9996 |
| 9 | 511 | 1,6067 | 3 159 183 | 3 159 743 | 0,9998 |
| 10 | 1 023 | 3,0352 | 5 812 021 | 5 812 935 | 0,9998 |
| 11 | 2 047 | 1,3991 | 2 610 487 | 2 611 189 | 0,9997 |
| 12 | 4 095 | 4,6091 | 8 386 786 | 8 388 422 | 0,9998 |

Constante du tiroir d : 2C₂ · ∏ (q − 1)/(q − 2) sur les premiers q qui divisent 2^d − 1. Les tiroirs pairs sont les
plus pleins : 3 divise alors 2^d − 1.

### Premiers sans un chiffre, jusqu'à 10⁹ — `analyse.txt`

16 503 238 premiers sans le chiffre 7 pour 16 504 341 prévus (κ = 5/6) ; les dix chiffres suivent la prévision à
0,015 % près. Les entiers sans 7 sous 10⁹ sont 387 420 488 = (10⁹)^0,9542, la dimension ln 9/ln 10.

### Contrôles — `controle.txt`

214 contrôles, aucun échec.
