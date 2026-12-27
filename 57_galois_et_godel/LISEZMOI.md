# 57_galois_et_godel — Galois et Gödel dans les cribles MS : ce que sont les colonnes, ce que le crible ne peut pas dire

Programmes de l'encart IX de l'article « Les cribles MS » (parties 4, 7, 9 et 11). L'encart relit les théorèmes A à W des
encarts I à VIII à travers deux œuvres : Galois dit ce que sont les colonnes, Gödel ce que le crible peut démontrer.

- **Théorème X, Galois : les colonnes sont des symétries** (classique : Gauss, Galois, Dirichlet, Kronecker–Weber,
  Chebotarev, Krull, Brouwer). Les colonnes du MS-N sont le groupe de Galois de ℚ(ζ_N), et la colonne d'un premier est son
  Frobenius. Les deux rayons sont les deux symétries de ℚ(√−3) : sur le rayon + les premiers se cassent dans les entiers
  d'Eisenstein. L'escalier est une tour de corps, la poussière un groupe profini homéomorphe à l'ensemble de Cantor. Les
  colonnes d'Euclide sont les éléments d'ordre 2, celles des marches p² les carrés du groupe (C × E = φ). Une roue lit la loi
  de décomposition d'un polynôme si et seulement si son groupe de Galois est abélien : x³ − 2, et la loi x² + 27y² des
  gardiens de Mersenne 6ℓ + 1, ne se lisent sur aucune roue. Les constantes 𝔖_F sont des moyennes sur le groupe de Galois.
- **Théorème Y, Galois chez lui : les corps finis de F_q[T]** (classique : Galois 1830, Gauss, Moore, Pellet–Stickelberger,
  Carlitz–Hayes, Waterhouse). Les fantômes de la marche de Hasse (dossier, 4.C.54) sont les entiers qui ne sont l'ordre
  d'aucun corps ; le Frobenius compte les irréductibles sans erreur, Σ_(d | n) d π_q(d) = q^n ; la parité est une signature
  (Pellet) ; le verrou est l'équation c^q = c ; les colonnes de F_q[T] sont le groupe de Carlitz ; la roue des exposants est ℤ̂.
- **Théorème Z, Gödel : ce que le crible peut dire, et ce qu'il ne peut pas dire** (classique : Gödel 1930, 1931, 1938 ;
  Presburger, Skolem ; Selberg ; Conway ; Kurtz et Simon ; Jones, Sato, Wada et Wiens ; Jockusch et Soare). La roue est un
  codage de Gödel (théorème chinois ; pour trois lettres, les modules de Gödel sont 7, 13 et 19, de produit 1729). L'addition
  seule et la multiplication seule sont décidables, pas réunies. Les deux mondes de Selberg et le certificat de parité de
  l'article sont des contre-modèles. Un verrou se voit à un niveau fini. Les énoncés de l'escalier sont Π₁ (indécidables, ils
  seraient vrais), les jumeaux et Collatz Π₂. Les Collatz généralisés sont universels (Conway).

Les théorèmes sont classiques ; ce qui est ajouté est la lecture des cribles MS et les calculs qui l'illustrent. Z (c) et (d)
sont des lectures : le mur de parité est une indépendance relative aux données du crible, non une indépendance de
l'arithmétique. Les comptes sont des observations sur des bornes finies.

## Utilisation

```sh
make programmes   # gcc kw.c et selberg.c
make kw_1e7       # ./kw 10000000 1000 > resultats/kw_1e7.txt                         (4 s)
make selberg_1e8  # ./selberg 100000000 10000, puis 1000, > resultats/selberg_1e8*.txt  (1 s chacun)
make calcul       # python3 calcul.py : resultats/calcul.json et calcul.txt              (20 s)
make controle     # python3 controle.py : resultats/controle.txt                        (11 s)
```

Les sorties des programmes C sont déjà dans `resultats/` : `make calcul` et `make controle` tournent sans les refaire.
`calcul.py` lit aussi les comptes de F_q[T] du dossier 56 (`../56_loi_j_dans_fq/resultats/fq_*.txt`). Les scripts demandent
numpy et sympy.

## Programmes

| Programme | Ce qu'il calcule | Durée |
|---|---|---|
| `kw.c` | pour chaque premier p < N, nombre ν(p) de racines modulo p de x² + 1 et x² + x + 41 (critère d'Euler sur le discriminant), de x³ − 2 et x³ − x − 1 (pgcd de x^p − x et f dans F_p[x]) ; puis, pour chaque largeur m ≤ M, si ν(p) ne dépend que de la colonne de p | 4 s pour N = 10⁷, M = 1 000 |
| `selberg.c` | λ(n) = (−1)^Ω(n) par crible linéaire jusqu'à X et L(y) = Σ λ(n) ; poids des multiples de d dans les mondes 1 + λ et 1 − λ, ⌊X/d⌋ ± λ(d)L(X/d) ; écart maximal à X/d pour d ≤ D sans facteur carré | 1 s pour X = 10⁸ |
| `calcul.py` | groupes des colonnes du MS-6 au MS-30 030 (Euclide, carrés, carrés des premiers) ; rayons et entiers d'Eisenstein ; gardiens de Mersenne 6ℓ + 1 ; fantômes des 71 marches jumelles ; orbites de Frobenius dans F₉ ; formule de Gauss contre les comptes du dossier 56 ; termes de la formule de Legendre ; ψ(x) − x ; codage de Gödel et 1729 ; PRIMEGAME | 20 s |
| `controle.py` | 5864 contrôles par d'autres méthodes : symboles de Legendre, Cornacchia, racines par sympy, ordre de 2 par sympy, factorisations, énumérations directes, théorème chinois de sympy, sommes directes de λ, PRIMEGAME en entiers | 11 s |

## Résultats (dossier `resultats/`)

### X. Les colonnes sont un groupe (carrés des premiers < 10⁷)

| crible | colonnes | groupe de Galois | colonnes d'Euclide | colonnes des marches | écart maximal des parts |
|---|---|---|---|---|---|
| MS-6 | 2 | C₂ | 2 | 1 | 0,00 % |
| MS-30 | 8 | C₂ × C₄ | 4 | 2 | 0,05 % |
| MS-210 | 48 | C₂ × C₄ × C₆ | 8 | 6 | 0,12 % |
| MS-2 310 | 480 | C₂ × C₄ × C₆ × C₁₀ | 16 | 30 | 0,45 % |
| MS-30 030 | 5 760 | C₂ × C₄ × C₆ × C₁₀ × C₁₂ | 32 | 180 | 1,92 % |

Les 332 194 premiers du rayon + inférieurs à 10⁷ s'écrivent tous a² − ab + b² (douze écritures
chacun, vérifié jusqu'à 1 200), aucun du rayon −.

### X (e) et (f). Ce qu'une roue sait lire (premiers < 10⁷, largeurs m ≤ 1 000)

| polynôme | groupe | roues qui lisent ν(p) | parts de ν = 0, 1, 2, 3 | moyenne de ν |
|---|---|---|---|---|
| x² + 1 | C₂ | les 250 multiples de 4 | 50,02 % / 0,00 % / 49,98 % / 0,00 % | 0,99967 |
| x² + x + 41 | C₂ | les 6 multiples de 163 | 49,97 % / 0,00 % / 50,03 % / 0,00 % | 1,00069 |
| x³ − 2 | S₃ | aucune | 33,35 % / 50,01 % / 0,00 % / 16,64 % | 0,99935 |
| x³ − x − 1 | S₃ | aucune | 33,34 % / 50,03 % / 0,00 % / 16,64 % | 0,99938 |

Gardiens de Mersenne (encart VI, Q) : sur les 1 880 premiers ℓ ≡ 1 (mod 4) inférieurs à 2·10⁵ tels que 6ℓ + 1 soit premier,
6ℓ + 1 divise 2^ℓ − 1 dans 624 cas, exactement ceux où 2 est un cube modulo 6ℓ + 1 et ceux où 6ℓ + 1 = x² + 27y².

### Y. Fantômes et Frobenius

Sur les 71 marches jumelles de centre ≤ 2 400 : 20 671 premiers, 8 puissances de premiers
(27 = 3³, 32 = 2⁵, 125 = 5³, 128 = 2⁷, 343 = 7³, 79 507 = 43³, 177 147 = 3¹¹, 4 330 747 = 163³) et 277 834 fantômes. Orbites du Frobenius dans F₉ :
0, 1 et 2 fixés ; {i, 2i}, {1 + i, 1 + 2i}, {2 + i, 2 + 2i}, les racines de T² + 1, T² + T + 2 et T² + 2T + 2. Formule de Gauss vérifiée sur 57 degrés
comptés par le crible du dossier 56.

| x | π(√x) | termes de la formule de Legendre | termes non nuls |
|---|---|---|---|
| 10^4 | 25 | 2^25 (8 chiffres) | 1 396 |
| 10^6 | 168 | 2^168 (51 chiffres) | 153 193 |
| 10^8 | 1229 | 2^1229 (370 chiffres) | 16 132 837 |

| x | ψ(x) | ψ(x) − x |
|---|---|---|
| 10^3 | 996,7 | −3,3 |
| 10^4 | 10 013,4 | 13,4 |
| 10^5 | 100 051,6 | 51,6 |
| 10^6 | 999 586,6 | −413,4 |
| 10^7 | 9 998 539,4 | −1 460,6 |

### Z. Gödel

Codage : la case 23 du MS-30 est le mot (1, 2, 3) ; avec les modules de Gödel 7, 13, 19 (produit 1729,
nombre de Carmichael de Chernick), le même mot devient 288.

Les deux mondes de Selberg jusqu'à 10⁸ : L(10^1) = 0 ; L(10^2) = −2 ; L(10^3) = −14 ; L(10^4) = −94 ; L(10^5) = −288 ; L(10^6) = −530 ; L(10^7) = −842 ; L(10^8) = −3 884.

| d | 10⁸/d | monde 1 + λ | monde 1 − λ |
|---|---|---|---|
| 1 | 100 000 000 | 99 996 116 | 100 003 884 |
| 2 | 50 000 000 | 50 007 608 | 49 992 392 |
| 3 | 33 333 333 | 33 339 192 | 33 327 474 |
| 5 | 20 000 000 | 20 004 510 | 19 995 490 |
| 6 | 16 666 667 | 16 665 486 | 16 667 846 |
| 7 | 14 285 714 | 14 287 526 | 14 283 902 |
| 30 | 3 333 333 | 3 335 304 | 3 331 362 |
| 210 | 476 190 | 475 910 | 476 470 |
| 2 310 | 43 290 | 43 494 | 43 086 |

Écart maximal à 10⁸/d : 0,336 % pour d ≤ 1 000 sans facteur carré,
1,01 % pour d ≤ 10 000 ; les premiers pèsent 0 dans le premier monde et
11 522 910 dans le second.

PRIMEGAME : 2^2 (pas 19), 2^3 (pas 69), 2^5 (pas 280), 2^7 (pas 707), 2^11 (pas 2 363), 2^13 (pas 3 876)… jusqu'à 2^113 (pas 2 019 962) ; les exposants sont les 30 premiers premiers, dans l'ordre.

### Contrôles — `controle.txt`

5864 contrôles, aucun échec (les 5 863 de l'encart, plus l'écart des deux mondes pour d ≤ 1 000).
