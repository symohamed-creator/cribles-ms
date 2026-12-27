# 54_trois_ponts — la roue 24, Mersenne et Collatz

Programmes de l'encart VI de l'article « Les cribles MS » (parties 4 à 6) : **trois ponts**. Trois passages de l'article
se répondent sans se citer : la roue 24 est la seule où les carrés tiennent dans une colonne (partie 6) ; les facteurs
d'un Mersenne vivent dans deux colonnes du crible 8p et le partenaire de Sophie Germain est leur premier candidat
(partie 5) ; Syracuse et Sophie Germain commutent quand 2p + 1 divise 2^p − 1 (partie 6). L'encart les suppose et les
relie aux encarts précédents et à Collatz.

- **Théorème P, les marches et Euclide.** La marche p² tombe en colonne 1 si et seulement si la colonne de p est une
  colonne d'Euclide (a² ≡ 1). Colonnes de marches × colonnes d'Euclide = colonnes vivantes. Les marches tiennent dans
  une seule colonne si et seulement si la largeur divise 24 : la roue 24 est la plus grande où chaque colonne a sa
  démonstration d'Euclide (Bateman et Low, 1965). Dans le MS-N, le diviseur « 2 puissance le nombre de gardiens
  impairs » de la partie 2 est le nombre de colonnes d'Euclide.
- **Théorème Q, le crible des gardiens de Mersenne.** Les facteurs de M_ℓ = 2^ℓ − 1 vivent dans les colonnes 1 et
  c_ℓ du crible 8ℓ (c_ℓ = 2ℓ + 1 si ℓ ≡ 3 mod 4, 6ℓ + 1 si ℓ ≡ 1 mod 4), et M_ℓ lui-même est dans la colonne c_ℓ :
  le premier gardien possible et le dernier habitent la même colonne. 2ℓ + 1 garde M_ℓ dès qu'il est premier
  (Euler, Lagrange) ; 6ℓ + 1 le garde s'il est premier de la forme x² + 27y² (Gauss). Dans une chaîne de Cunningham,
  chaque maillon ≡ 3 (mod 4) garde le Mersenne du précédent. L'infinité des Mersenne composés reste ouverte.
- **Théorème R, la montée de Collatz.** Un impair x avec x + 1 = 2^v m fait v montées (x → (3x + 1)/2) et atterrit
  en 3^v m − 1. M_ℓ (ℓ chiffres 1 en base 2) est mené en ℓ + 1 pas sur R₃(ℓ) = (3^ℓ − 1)/2 (ℓ chiffres 1 en base 3),
  et le partenaire de Sophie Germain 2ℓ + 1 divise toujours R₃(ℓ) (pour ℓ > 3), alors qu'il ne divise M_ℓ que si
  ℓ ≡ 3 (mod 4). Les tiroirs de l'encart V sont des écarts de montées ; −1 = …111 est le point fixe de Collatz et
  l'entier éternel des tiroirs.

Les comptes sont des observations sur des bornes finies : ils ne démontrent rien au-delà de ces bornes.

## Utilisation

```sh
make calcul       # python3 calcul.py > resultats/calcul.txt   (une dizaine de secondes ; 600 Mo de mémoire)
make controle     # python3 controle.py                         (une demi-minute)
```

Les scripts demandent numpy, sympy et mpmath. `calcul.py` relit les tiroirs de Sophie Germain du dossier
`53_ce_que_la_poussiere_tranche/resultats/tiroirs.json` pour la lecture en montées (théorème R, d).

## Programmes

| Programme | Ce qu'il calcule | Durée (2 cœurs) |
|---|---|---|
| `calcul.py` | P : φ(m), colonnes d'Euclide E(m), colonnes de marches C(m) pour les roues 6 à 30 030, roues de largeur ≤ 10 000 à une seule colonne de marches, part des marches en colonne 1 pour les premiers ≤ 10^7. Q : gardien de M_ℓ pour ℓ < 128 (colonne, rang k, lecture), Euler, miroir et Gauss jusqu'à 10^7, premières cases comptées et prévues, chaînes de Cunningham partant sous 10^6, les 52 exposants de Mersenne connus. R : loi de la montée (impairs < 2·10^6), vol des répunits (ℓ < 400), 2ℓ + 1 divise R₃(ℓ) pour les Sophie Germain ≤ 10^7, exemples | 10 s |
| `controle.py` | 1 303 contrôles indépendants : fonction de Carmichael, factorisations sympy, critère du cube, intégrales mpmath, autre énumération des chaînes | 30 s |

## Résultats (dossier `resultats/`)

### P. Marches et colonnes d'Euclide

| roue | φ(m) | E(m) | C(m) |
|---|---|---|---|
| 24 | 8 | 8 | 1 |
| MS-30 | 8 | 4 (1, 11, 19, 29) | 2 (1, 19) |
| MS-210 | 48 | 8 | 6 |
| MS-2310 | 480 | 16 | 30 |
| MS-30030 | 5 760 | 32 | 180 |

Seules les roues 1, 2, 3, 4, 6, 8, 12 et 24 ont toutes leurs marches dans une colonne (largeur ≤ 10 000). Jusqu'à
10^7, la part des premiers dont la marche tombe en colonne 1 vaut 1 (roue 24), 0,4998 (MS-30), 0,1666 (MS-210) et
0,0333 (MS-2310), soit E(m)/φ(m).

### Q. Le gardien de M_ℓ

| ℓ | colonne c_ℓ | gardien | lecture |
|---|---|---|---|
| 11 | 23 | 23 | première case, Euler |
| 23 | 47 | 47 | première case, Euler |
| 29 | 175 | 233 | colonne 1 |
| 37 | 223 | 223 = 14² + 27 | première case, Gauss |
| 73 | 439 | 439 = 14² + 27 × 3² | première case, Gauss |
| 83 | 167 | 167 | première case, Euler |

Jusqu'à 10^7 : 28 090 premières cases d'Euler (28 064 prévues) et 17 670 de Gauss (17 474 prévues ; 33,5 % des
premiers 6ℓ + 1, comme le tiers de Chebotarev). Dans les chaînes de Cunningham partant sous 10^6, 4 464 maillons de
reste 3 sont gardés par le maillon suivant, sans exception. Parmi les 52 exposants de Mersenne connus, huit sont de
Sophie Germain : 2, 3, 5, 89, 9 689, 21 701, 859 433 et 43 112 609, tous ≡ 1 (mod 4) sauf 2 et 3.

### R. La montée de Collatz

31 → 47 → 71 → 107 → 161 → 242 → 121 = 11111 en base 3 = 11 × 11 ; 2 047 → … → 177 146 = 3^11 − 1 → 88 573 =
23 × 3 851. Le partenaire 2ℓ + 1 divise R₃(ℓ) pour les 56 030 premiers de Sophie Germain 5 ≤ ℓ ≤ 10^7.

### Contrôles — `controle.txt`

1 303 contrôles, aucun échec.
