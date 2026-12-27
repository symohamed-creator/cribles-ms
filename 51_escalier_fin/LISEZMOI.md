# 51_escalier_fin — un premier sur chaque rayon, à chaque tranche

Programmes de l'encart III de la partie 4 de l'article « Les cribles MS » : **l'escalier fin**.
Entre deux carrés consécutifs n² et (n + 1)² s'étend la *tranche* n ; chaque marche p² → q² de l'escalier
des carrés de premiers contient q − p tranches.

- **Conjecture F, Legendre sur les deux rayons.** Pour tout n ≥ 2, la tranche ]n², (n + 1)²[ contient un premier
  du rayon 6k + 1 et un premier du rayon 6k − 1.
- **Loi H, Legendre dans toutes les colonnes.** Pour chaque crible MS-N, chaque colonne finit par avoir un premier
  dans chaque tranche ; une colonne est vide avec une probabilité voisine de e^(−1,2·λ), où
  λ = (2n + 1)/(φ(N) ln(n² + n)) est le nombre de premiers attendu dans la colonne.

Le théorème G de l'encart (presque toutes les tranches vérifient F) se démontre et ne demande pas de programme.
Ici, « Legendre » désigne la conjecture de Legendre sur les premiers entre deux carrés consécutifs ; la « loi de
Legendre » des dossiers 3 et 4 est un autre résultat.

Ce sont des observations sur des bornes finies : elles ne démontrent rien au-delà de ces bornes.

## Compilation

```sh
make              # ou : gcc -O3 -march=native -fopenmp premier_par_rayon.c -o premier_par_rayon
                  #      gcc -O3 -march=native -fopenmp tranches.c -o tranches -lm
make controle     # contrôles indépendants (une minute)
```

Sans `-fopenmp`, les deux programmes tournent sur un seul cœur et donnent les mêmes sorties.
Les scripts Python demandent numpy.

## Programmes

| Programme | Ce qu'il calcule | Usage | Durée (2 cœurs) |
|---|---|---|---|
| `premier_par_rayon.c` | pour chaque n, le premier premier de chaque rayon dans la tranche, par division d'essai puis Miller–Rabin déterministe sur 64 bits (bases de Sinclair) ; échecs éventuels, écart et profondeur records par décade de n | `./premier_par_rayon 2 1e9` | 50 minutes environ |
| `premier_par_rayon -d` | une ligne « n p+ p− » par tranche | `./premier_par_rayon -d 2 100` | |
| `premier_par_rayon -t` | test de primalité des entiers lus sur l'entrée standard | `echo 197 \| ./premier_par_rayon -t` | |
| `tranches.c` | crible exact des tranches : premiers de chaque rayon, colonnes vides des MS-30, MS-210, MS-2310 et MS-30030 ; écrit un fichier binaire, décrit en tête du programme | `./tranches 1 3e5 tranches_3e5.bin` | 2 à 3 minutes |
| `seuils.py` | rayons vides, rayons à un seul premier, seuils (au moins m premiers par rayon), rayon le plus pauvre de chaque décade, variance, premières marches | `python3 seuils.py tranches_3e5.bin` | secondes |
| `colonnes.py` | colonnes vides : tranches en échec et dernier échec de chaque crible, colonne du dernier échec, exposant g de la loi | `python3 colonnes.py tranches_3e5.bin` | secondes |
| `loi_colonnes.py` | ce que prévoit la loi e^(−1,2·λ) du MS-6 au MS-510510 : tranches en échec, dernier échec, forme fermée de l'encart | `python3 loi_colonnes.py resultats/colonnes.json` | secondes |
| `tiroirs.py` | certificat par les tiroirs : les tranches où le décompte des gardiens force un premier sur chaque rayon | `python3 tiroirs.py` | instantané |
| `oppermann.py` | version d'Oppermann : un premier sur chaque rayon dans chaque moitié de tranche | `python3 oppermann.py 20000` | secondes |
| `controle.py` | contrôles par des calculs indépendants (crible numpy, Miller–Rabin sur entiers Python) | `python3 controle.py` | une minute |

`make crible` refait le crible jusqu'à 9·10¹⁰ et toutes les analyses ; `make verification` refait la vérification
de la conjecture F jusqu'à 10¹⁸. Les sorties obtenues sont dans `resultats/`.

## Résultats (dossier `resultats/`)

### Conjecture F jusqu'à 10¹⁸ — `premier_par_rayon_1e9.txt`

Aucun échec pour 2 ≤ n < 10⁹ : jusqu'à 10¹⁸, chaque tranche porte un premier sur chaque rayon (la tranche n = 1,
]1, 4[, ne contient que 2 et 3). Le premier premier d'un rayon n'arrive jamais loin du carré : l'écart, distance
de n² à ce premier, ne dépasse pas 1 697, quand la tranche compte jusqu'à deux milliards d'entiers.

| n | écart record, rayon + (6k + 1) | écart record, rayon − (6k − 1) |
|---|---|---|
| 2 à 9 | 16 (n = 9) | 7 (n = 8) |
| 10 à 99 | 36 (n = 49) | 49 (n = 80) |
| 100 à 999 | 138 (n = 947) | 122 (n = 645) |
| 10³ à 10⁴ − 1 | 255 (n = 9 614) | 250 (n = 7 709) |
| 10⁴ à 10⁵ − 1 | 478 (n = 80 481) | 469 (n = 99 808) |
| 10⁵ à 10⁶ − 1 | 669 (n = 518 198) | 670 (n = 974 611) |
| 10⁶ à 10⁷ − 1 | 882 (n = 4 099 019) | 910 (n = 9 942 833) |
| 10⁷ à 10⁸ − 1 | 1 222 (n = 92 334 861) | 1 258 (n = 87 189 643) |
| 10⁸ à 10⁹ − 1 | 1 527 (n = 891 469 328) | 1 697 (n = 695 829 606) |

Le fichier donne aussi, par décade, la profondeur record (l'écart divisé par la longueur 2n + 1 de la tranche).

### Crible exact jusqu'à 9·10¹⁰ — `tranches_3e5.txt`, `seuils.txt`, `colonnes.txt`, `loi_colonnes.txt`

- 3 722 428 991 premiers comptés dans les tranches 1 ≤ n < 3·10⁵ ; aucun rayon vide pour n ≥ 2.
- Un rayon n'a qu'un premier dans sa tranche pour n = 2, 3, 4, 5, 7, 8, 9 et 14. Le dernier est 197, seul sur le
  rayon − de 14² → 15² (203 = 7 × 29, 209 = 11 × 19, 215 = 5 × 43, 221 = 13 × 17).
- Chaque rayon porte au moins 2 premiers par tranche dès n = 15, 3 dès 22, 4 dès 50, 5 dès 56, 10 dès 138,
  100 dès 1 761 et 1 000 dès 21 214.
- Le rayon le plus pauvre garde 0,47 fois son attendu en n = 9, 0,37 en n = 14, 0,57 en n = 137, 0,76 en
  n = 1 015, 0,91 en n = 13 638 et 0,96 en n = 164 216. La variance d'un rayon vaut 0,40 à 0,44 fois l'attendu.
- Colonnes : dernier échec en n = 316 pour le MS-30 (colonne 17), 3 025 pour le MS-210 (colonne 89) et 68 730 pour
  le MS-2310 (colonne 683), après 67, 1 159 et 27 001 tranches en échec. Le MS-30030 a encore des colonnes vides
  à n = 3·10⁵ : 53 en moyenne vers 2,9·10⁵, la loi en prévoit 47.
- L'exposant g de la loi vaut 1,15 à 1,24 pour λ de 0,5 à 8 (tableau dans `colonnes.txt`). Avec g = 1,2, la loi
  prévoit 79, 1 281 et 27 668 tranches en échec, et le dernier échec vers 242, 3 415 et 68 441 (forme fermée :
  231, 3 361 et 67 951) ; vers 1,4 million pour le MS-30030 et 3,5·10⁷ pour le MS-510510.

### Tiroirs et Oppermann — `tiroirs.txt`, `oppermann.txt`

- Le décompte des gardiens démontre la conjecture F pour n = 2, 3, 4, 6, 8, 9, 10, 12, 14, 15 et 16 ; il échoue
  en 5, 7, 11, 13, puis pour tout n ≥ 17.
- Un premier sur chaque rayon dans chaque moitié de tranche : 14 tranches en échec jusqu'à n = 20 000, la
  dernière en n = 36.

## Arithmétique sur 64 bits et contrôles

Le test de Miller–Rabin calcule en arithmétique de Montgomery. Une première version ajoutait m·n dans la
réduction : au-delà de 2⁶³, la somme débordait de 128 bits et le test déclarait composés certains premiers.
Les nombres de la vérification restent sous 10¹⁸ < 2⁶⁰, où cette version était exacte ; la version publiée
retranche m·n et reste exacte jusqu'à 2⁶⁴. `controle.py` (journal `resultats/controle.txt`) compare :

- le test de primalité au crible pour tous les entiers jusqu'à 200 000, puis à un Miller–Rabin écrit en Python
  (entiers de taille libre, avec ses propres bases : les douze premiers nombres premiers) sur 33 cas pièges et 60 000 entiers tirés sous 2⁶⁴ ;
- le premier premier de chaque rayon au crible pour 2 ≤ n < 5 000, et au Miller–Rabin Python pour les
  200 dernières tranches permises, juste sous 2⁶⁴ ;
- chaque fiche de `tranches` au crible pour n < 2 001, et deux découpages différents du même intervalle ;
- les sorties de `premier_par_rayon` sur un cœur et sur plusieurs, qui sont identiques.
