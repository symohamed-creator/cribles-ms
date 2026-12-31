# Les cribles MS — programmes

**Mohamed Sy** · [mohamedeosy@gmail.com](mailto:mohamedeosy@gmail.com) · Instagram [@baach_made_it](https://www.instagram.com/baach_made_it/)

Ce dépôt réunit les programmes qui produisent les mesures, les tableaux et les figures de l'article
**« Les cribles MS : les nombres premiers en colonnes »**, de son dossier technique et de ses textes compagnons
(« Collatz vu depuis la racine », « Addition et multiplication », note sur la règle du gardien…).

Les cribles MS rangent les entiers dans les colonnes d'une roue de largeur N = 2 × 3 × 5 × … (MS-6, MS-30, MS-210…).
Les nombres premiers ne vivent que dans les colonnes ouvertes, et les composés qui s'y glissent sont les *faux amis*.
Les programmes mesurent ce que ces colonnes disent des premiers : variances et covariances entre colonnes
(règle du gardien), loi de Legendre, jumeaux et Sophie Germain, Brocard des rayons, test de la roue,
Goldbach en colonnes, analogues dans les anneaux de polynômes F₂[x], F₃[x]…

> Ce sont pour la plupart des observations sur des bornes finies : elles ne démontrent rien au-delà de ces bornes.
> Les exceptions sont les preuves assistées par ordinateur des dossiers `58_reproductibilite` et
> `59_peigne_au_bord_maynard_tao_poussieres`, qui certifient des inégalités exactes (arithmétique d'intervalles,
> certificats rationnels).
> Le statut de chaque résultat (démontré, classique, calculé, observé, conjecture) est donné dans l'article.

## Utilisation

Programmes C :

```sh
gcc -O3 -march=native fichier.c -o fichier -lm      # ajouter -fopenmp quand le programme l'utilise
```

Scripts Python : Python 3 avec `numpy` (et `matplotlib` pour les figures).

Le détail de chaque programme (ce qu'il calcule, borne par défaut, ligne de commande, partie de l'article)
est dans **[LISEZMOI.md](LISEZMOI.md)**. Plusieurs dossiers ont aussi leur propre `LISEZMOI`.
Les fichiers `.txt`, `.log` et `.json` sont les sorties obtenues, gardées pour comparaison.

## Organisation

| Dossiers | Contenu |
|---|---|
| `1_colonnes`, `1_crible_et_suite` | statistiques de base des cribles MS, variances et covariances des colonnes |
| `2_ramanujan_riemann` | marches de l'escalier, sommes de Ramanujan, zéros de zêta (`zeros.txt`) |
| `3_regle_du_gardien`, `32_annexe_R_preuves_regle_du_gardien` | la règle du gardien (partie 9) et ses vérifications |
| `4_trois_colonnes_et_jumeaux`, `36`–`38`, `44`, `45` | au-delà de deux colonnes : troisième et quatrième cumulants, jumeaux, loi de Legendre |
| `5_triangle_et_test_de_la_roue`, `19_course_sur_la_roue` | le triangle de Pascal replié et le test de la roue (partie 7) |
| `4_familles`, `6_familles_et_colonnes_ouvertes`, `14`–`17` | familles polynomiales et exponentielles, colonnes ouvertes, loi de densité |
| `7_corps_de_fonctions`, `18`, `20`, `23`, `polynomes_F3`, `50` | les mêmes questions dans F_q[t] |
| `10`, `33`–`35` | le Brocard des rayons |
| `51_escalier_fin` | l'escalier fin : un premier sur chaque rayon entre deux carrés consécutifs, colonnes vides des cribles (partie 4, encart III) |
| `52_poussieres_familles` | chaque famille a sa poussière : jumeaux, cousins, sexy, Sophie Germain, triplets, polynômes jusqu'à 10¹¹, exposants de Mersenne et de Fermat, recouvrements de Sierpiński (partie 4, encart IV) |
| `53_ce_que_la_poussiere_tranche` | facile ou difficile : poussière d'Euclide, croisements et parallèles, tiroirs de Sophie Germain (Maynard), chiffres manquants jusqu'à 10⁹ (partie 7) |
| `54_trois_ponts` | trois ponts : la roue 24 comme dernière roue d'Euclide, le crible des gardiens de Mersenne (Euler, Gauss, chaînes de Cunningham), la montée de Collatz et la répunit ternaire gardée par Sophie Germain (parties 4 à 6, encart VI) |
| `55_mesure_exacte_et_loi_j` | la mesure exacte d'une poussière (jauge r (ln ln 1/r)^m : e^(−mγ) 𝔖_F, valeur déjà publiée par J. H. Cona dans l'espace des restes) et la loi J démontrée en partie : une forme, presque toutes les paires, moyenne de Gallagher, plafond, aucun plancher ; paires (p, p + h) jusqu'à 10¹⁰ (parties 4 et 9, encart VII) |
| `56_loi_j_dans_fq` | F_q[T] : la poussière garde sa mesure exacte (e^(−γ) pour tout q), la loi J démontrée pour chaque paire (Sawin–Shusterman), la parité lue par le corps des constantes (Pellet, Carmon–Rudnick) ; crible complet de F_q[T] pour q = 3 à 13 (3,5 milliards de polynômes), Möbius des entiers jusqu'à 10¹⁰ (parties 9 et 11, encart VIII) |
| `57_galois_et_godel` | Galois et Gödel : les colonnes d'un crible sont le groupe de Galois de ℚ(ζ_N), la poussière un groupe profini, une roue ne lit que les lois abéliennes (Kronecker–Weber) ; les fantômes de Hasse sont les entiers sans corps fini ; la roue comme codage de Gödel, les deux mondes de Selberg comme contre-modèles, les énoncés Π₁ et Π₂ de l'article, PRIMEGAME (parties 4, 7, 9 et 11, encart IX) |
| `58_reproductibilite` | les preuves assistées par ordinateur de l'article : théorèmes 6 et 6′ (un P₃ dans chaque rayon du MS-6 et chaque colonne du MS-30, arithmétique d'intervalles MPFR) et théorème du peigne caché (deux certificats rationnels exacts et leur vérificateur autonome), avec l'environnement exact, les sorties de référence et les sommes SHA-256 |
| `59_peigne_au_bord_maynard_tao_poussieres` | dossier technique, 4.C.154 à 4.C.156 : le peigne caché quand l'atome est au bord de la zone connue (0,65657363 ≤ m*(2) ≤ 0,6677547, deux certificats rationnels exacts et leur vérificateur autonome), les poids de Maynard–Tao n'améliorent pas le critère Bᶻ (minimum de Selberg retrouvé à 10⁻¹⁵), et les poussières d'exposant ℓ (E_ℓ en chaque premier jusqu'à 10¹⁰) |
| `26_sophie_germain`, `22_artin_2_3_5` | Sophie Germain, la règle du 2, Artin |
| `30`, `31`, `42`, `43` | Goldbach en colonnes, abc |
| `addition_multiplication`, `duel_des_rayons`, `theoremes_generaux` | textes compagnons |
| `figures` | scripts des figures de l'article |

## Licence

Code sous licence MIT (voir [LICENSE](LICENSE)). Pour citer ce travail, citez l'article « Les cribles MS » et ce dépôt.
