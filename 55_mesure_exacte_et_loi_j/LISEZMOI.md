# 55_mesure_exacte_et_loi_j — la mesure exacte d'une poussière, et la loi J démontrée en partie

Programmes de l'encart VII de l'article « Les cribles MS » (parties 4 et 9). L'encart I a donné à la poussière des
premiers une longueur nulle et une dimension 1 ; l'encart IV a donné à chaque famille sa poussière et lu la constante de
Hardy et Littlewood dans un rapport de longueurs ; la loi J y prédit les comptes. Cet encart donne à chaque poussière sa
mesure exacte et fait le point sur ce qui est démontré de la loi J.

- **Théorème S, la mesure exacte d'une poussière.** Dans la coordonnée de Cantor x = a₁/2 + a₂/(2·3) + a₃/(2·3·5) + ⋯,
  la poussière K_F d'une famille sans verrou d'ordre m (le nombre de ses formes) a, pour la jauge
  h_m(r) = r · (ln ln 1/r)^m, une mesure de Hausdorff exacte ℋ_m(K_F) = e^(−mγ) 𝔖_F ; tout autre exposant donne 0 ou
  l'infini. Pour les premiers, e^(−γ) = 0,561459 (troisième formule de Mertens lue comme une mesure) ; pour les jumeaux,
  2C₂e^(−2γ) = 0,416215. La constante de Hardy et Littlewood devient un rapport de mesures exactes :
  𝔖_F = ℋ_m(K_F) / ℋ_1(K)^m. Preuve : recouvrement par les cases du niveau k (majoration), masse répartie et intervalle
  comparé aux cases du niveau k + 2 (minoration).
- **Antériorité.** La même valeur, dans l'espace des suites de restes, est démontrée par J. H. Cona, « An Exact Gauge
  Hausdorff Measure for Sieve Sets », prépublication Zenodo du 30 novembre 2026, doi:10.5281/zenodo.24697692 (non relue).
  L'encart en donne la version sur la droite, les mesures de sept familles, dont deux polynômes, et la lecture en mesure
  de la loi J ; la priorité de la valeur revient à Cona.
- **Théorème T, la loi J démontrée en partie.** Avec J_F(X) = e^(mγ) ℋ_m(K_F) ∫ dt / ln^m t : la loi J est démontrée pour
  une forme (colonne d'une roue : de la Vallée Poussin, 1896) ; pour presque toutes les paires (p, p + h), mais pour
  aucune désignée (Lavrik, 1960 ; Matomäki, Radziwiłł et Tao, 2019) ; en moyenne sur h, la poussière d'une paire mesure
  le carré de celle des premiers (Gallagher, 1976). Elle est plafonnée à 2^m m! fois (Selberg), 3,29956 fois pour les
  jumeaux (Lichtman, 2025 ; 3,23 dans une prépublication), et jamais minorée pour deux formes ou plus (parité).

Les comptes sont des observations sur des bornes finies : ils ne démontrent rien au-delà de ces bornes.

## Utilisation

```sh
make paires       # compile paires.c, puis ./paires 1e9 1e8 1000 et ./paires 1e10 1e9 1000   (45 s sur 2 cœurs ; 650 Mo)
make calcul       # python3 calcul.py resultats/paires_1e10.txt > resultats/calcul.txt     (une quinzaine de secondes ; 1 Go)
make controle     # python3 controle.py                                                    (une demi-minute ; 1,5 Go)
```

`paires.c` demande gcc avec OpenMP ; les scripts demandent numpy, sympy et mpmath. Les sorties de `paires` sont déjà
dans `resultats/`, si bien que `make calcul` et `make controle` peuvent tourner sans refaire le crible.

## Programmes

| Programme | Ce qu'il calcule | Durée (2 cœurs) |
|---|---|---|
| `paires.c` | crible segmenté des impairs dans un tableau de bits ; pour chaque h pair ≤ 1 000, le nombre de premiers impairs p ≤ X1 et p ≤ X avec p + h premier (ET bit à bit décalé et popcount) ; π(X1), π(X) et les premiers de chaque colonne du MS-30 | 3 s (10^9), 42 s (10^10) |
| `calcul.py` | ν(p) et constantes 𝔖_F de neuf familles (formes linéaires par produit jusqu'à 10^8 ; polynômes accélérés par L(1, χ₋₄) = π/4 et L(1, χ₋₁₆₃) = π/√163) ; mesures exactes e^(−mγ)𝔖_F ; poids de jauge L_k (ln θ(p_k))^m aux premiers gardiens et aux gardiens 10^2 à 10^8 ; constantes de minoration c_k ; prévisions 𝔖(h) ∫ dt / (ln t · ln(t + h)) des 500 écarts ; colonnes du MS-30 contre Li(X)/8 ; moyennes de Gallagher et somme pondérée de Montgomery et Soundararajan jusqu'à 10^6 | 11 s |
| `controle.py` | 668 contrôles indépendants : second crible numpy jusqu'à 10^9 (40 écarts recomptés), tables publiées (OEIS A007508, A006880), séries singulières par sympy, intégrales mpmath par un autre découpage, constantes connues et produits directs jusqu'à 10^8, poids recalculés en précision 30 chiffres, inégalité de comptage de la minoration en force brute | 25 s |

## Résultats (dossier `resultats/`)

### S. Mesures exactes ℋ_m(K_F) = e^(−mγ) 𝔖_F

| famille | ordre m | 𝔖_F | mesure exacte | poids au gardien 99 999 989 |
|---|---|---|---|---|
| premiers | 1 | 1,000000 | 0,561459 | 0,561453 |
| jumeaux, cousins, Sophie Germain | 2 | 1,320324 | 0,416215 | 0,416206 |
| sexy (n, n + 6) | 2 | 2,640647 | 0,832429 | 0,832411 |
| triplets (n, n + 2, n + 6) | 3 | 2,858249 | 0,505889 | 0,505873 |
| quadruplets (n, n + 2, n + 6, n + 8) | 4 | 4,151181 | 0,412520 | 0,412503 |
| n² + 1 | 1 | 1,372813 | 0,770779 | 0,770766 |
| n² + n + 41 | 1 | 6,639546 | 3,727836 | 3,727797 |

Au gardien 99 999 989, l'écart relatif vaut à peu près m fois celui des premiers (−1,1 × 10⁻⁵). Le poids de
n² + n + 41 dépasse sa mesure entre les gardiens 10^4 et 10^6 (3,72882 au gardien 99 991), puis redescend.

### T. Paires (p, p + h) jusqu'à 10^10

| h | 𝔖(h) | comptées, 10^9 | comptées, 10^10 | prévues, 10^10 | rapport |
|---|---|---|---|---|---|
| 2 | 1,320324 | 3 424 506 | 27 412 679 | 27 411 415 | 1,00005 |
| 4 | 1,320324 | 3 424 680 | 27 409 999 | 27 411 414 | 0,99995 |
| 6 | 2,640647 | 6 849 047 | 54 818 296 | 54 822 828 | 0,99992 |
| 10 | 1,760432 | 4 567 691 | 36 548 839 | 36 548 551 | 1,00001 |
| 30 | 3,520863 | 9 136 632 | 73 094 856 | 73 097 097 | 0,99997 |
| 210 | 4,225036 | 10 958 370 | 87 712 009 | 87 716 496 | 0,99995 |
| 1000 | 1,760432 | 4 567 591 | 36 549 009 | 36 548 522 | 1,00001 |

Sur les 500 écarts pairs h ≤ 1 000, le rapport va de 0,99929 à 1,00085 à 10^9 et de 0,99975 à
1,00029 à 10^10 ; l'écart type passe de 0,00025 à 0,00009 (divisé par √8, comme les comptes ont
grandi d'un facteur 8). Au total, 20 679 532 323 paires comptées pour 20 679 773 092 prévues.

Une forme, colonnes du MS-30 jusqu'à 10^10 (rapport à Li(X)/8) : 1 : 56 878 661 (0,99994) | 7 : 56 881 453 (0,99999) | 11 : 56 882 858 (1,00002) | 13 : 56 883 199 (1,00002) | 17 : 56 882 586 (1,00001) | 19 : 56 879 810 (0,99996) | 23 : 56 882 425 (1,00001) | 29 : 56 881 516 (0,99999). Le rayon − mène le rayon + de
6 263 premiers (biais de Tchebychev).

| H | (1/H) Σ 𝔖(h) | H − Σ | ½ ln H |
|---|---|---|---|
| 10^1 | 0,836205 | 1,638 | 1,151 |
| 10^2 | 0,972257 | 2,774 | 2,303 |
| 10^3 | 0,996082 | 3,918 | 3,454 |
| 10^4 | 0,999512 | 4,878 | 4,605 |
| 10^5 | 0,999938 | 6,233 | 5,756 |
| 10^6 | 0,999993 | 7,438 | 6,908 |

Somme pondérée : (Σ_{h ≤ H} (H − h) 𝔖(h) − H²/2 + H ln H / 2) / H vaut −0,707533 pour H = 10^6, pour la
constante A = (1 − γ − ln 2π)/2 = −0,707546 de Montgomery et Soundararajan.

### Contrôles — `controle.txt`

668 contrôles, aucun échec.
