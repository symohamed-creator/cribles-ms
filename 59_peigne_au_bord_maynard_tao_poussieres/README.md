# Peigne caché au bord, poids de Maynard–Tao, poussières d'exposant ℓ (dossier technique, 4.C.154 à 4.C.156)

Trois dossiers, un par section du dossier technique. Environnement : celui de
`58_reproductibilite/ENVIRONNEMENT.txt` : Ubuntu 24.04, gcc 13.3.0, Python 3.13.18, numpy 2.5.3,
scipy 1.18.1 (HiGHS), mpmath 1.3.0, sympy 1.14.0. Les sommes SHA-256 de tous les fichiers sont dans `SHA256SUMS.txt`.

| Dossier | Section | Commande | Durée | Résultat |
| --- | --- | --- | --- | --- |
| `peigne_bord/` | 4.C.154, peigne caché en A = 2 | `sh reproduire.sh` | 1 min | certificats exacts : 0,65657363 ≤ m*(2) ≤ 0,6677547 |
| `maynard_tao/` | 4.C.155, poids de Maynard–Tao dans Bᶻ | `python3 mt_selberg.py` puis `python3 mt_trois.py` | 6 s | minimum de Maynard–Tao = minimum de Selberg à 10⁻¹⁵ |
| `poussieres/` | 4.C.156, poussières d'exposant ℓ | `gcc -O2 -o dust_ell dust_ell.c -lm && ./dust_ell 1e10 400` | 8 min | E_ℓ en chaque premier jusqu'à 10¹⁰ |

## peigne_bord (4.C.154)

Question : F = δ₀ + min(|α|, 1) est connue sur l'intervalle **ouvert** ]−2, 2[ ; au-delà, F ≥ 0 et F̂ = δ₀ + ρ
avec ρ ≥ 0. Quelle masse m*(2) un atome de F peut-il porter en ±2, au bord de la zone connue ?

* `lp_bord.py` : programmes linéaires avec atome autorisé au bord. Minorant : mesure périodique à atomes et densité
  affine par morceaux (`python3 lp_bord.py primal 2.0 n L_p`). Majorant : fonction test H, chapeaux de pas 1/n
  (`python3 lp_bord.py dual 2.0 n L`, plans coupants de `lp_platitude.py`, programme de 4.C.119.5 inchangé).
* `lp_bord_ipm.py` : le même minorant avec la méthode intérieure de HiGHS, indispensable pour les grandes grilles
  (`python3 lp_bord_ipm.py 2.0 80 32`, 13 min ; `2.0 40 64`, 17 min ; avec la méthode par défaut, n = 40 et L_p = 32 tournait encore après 23 min, contre 31 s ici).
* `certif_bord.py` : arrondit une solution en certificat rationnel exact (primal : 2⁻⁶⁰ et mélange 10⁻⁸ avec un
  peigne sûr ; dual : 2⁻⁵⁰, marge η, décomposition −T − η/2 = |g|² + E en entiers).
* `verifie_bord.py` : relit **seulement** les deux JSON et refait toutes les vérifications (aucun programme linéaire,
  aucune FFT) ; un seul nombre modifié le fait échouer.
* Certificats du théorème 154.2 : `certificat_primal_A2_n80_L32.json` (m ≥ 2956944768875009/2⁵²) et
  `certificat_dual_A2_n40_L16.json` (m ≤ 0,6677546…). Les trois autres certificats primaux (n = 20, L_p = 32 ;
  n = 40, L_p = 32 ; n = 40, L_p = 64) sont les étapes du tableau.
* Contrôle : en A = 1,95, quand l'atome n'est pas au bord, `lp_bord.py` et `lp_platitude.py` donnent la même valeur.
* `sorties.txt` : toutes les sorties relevées, la vérification, les essais de falsification et la forme des extrémales.

## maynard_tao (4.C.155)

* `mt_selberg.py` : minimum exact, par l'algèbre linéaire, de la masse principale sur toute la classe de
  Maynard–Tao à deux coordonnées (g = 2, R ≤ 1 000), comparé à 1/G₂(R) ; contrôle que le minimiseur ne dépend que de
  d₁d₂. Sortie : `mt_selberg.txt`.
* `mt_trois.py` : trois coordonnées (g = 2, h = 6), signe fixe et signe alterné. Sortie : `mt_trois.txt`.

## poussieres (4.C.156)

* `dust_ell.c` : crible segmenté jusqu'à X, θ sommé avec compensation de Kahan, li(θ) recalé par la série de
  Ramanujan ; suit E_ℓ = π(x ; ℓ, 1) − li(θ(x))/(ℓ − 1) pour ℓ = 2, 3, 4, 5, 7, 11, 13 (maximum, part logarithmique
  des x où E_ℓ > 0, paliers géométriques) et vérifie A(x) = li(θ(x)) − π(x) > 0. Sorties : `dust_1e10.txt` (`./dust_ell 1e10 400`)
  et `dust_1e7.txt` (`./dust_ell 1e7 20`, comparée à un recompte indépendant).
* `controle_compte.py` : |{a mod N_k : a^ℓ ≡ 1}| = ℓ^π(p_k ; ℓ, 1) par énumération (N_k ≤ 510 510, ℓ ≤ 13) ;
  sortie `controle_compte.txt` (42/42 égalités, 1 s).
* `rs_dens.py` : variances exactes V_ℓ de Rubinstein–Sarnak (L′/L(1, χ) par les constantes de Stieltjes, contrôle
  sur L′(1, χ₋₄) à 10⁻³⁰) et densités δ_ℓ de la loi gaussienne de même variance. Sortie : `rs_dens.txt`.
