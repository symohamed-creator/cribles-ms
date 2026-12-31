# Reproductibilité des preuves assistées par ordinateur — Les cribles MS (4.C.153)

Mohamed Sy · mohamedeosy@gmail.com · 31 décembre 2026

Ce dossier rassemble, pour chaque énoncé du corpus qui repose sur un calcul, les sources, la commande,
l'environnement exact et les sorties de référence, avec leurs empreintes SHA-256 (`SHA256SUMS.txt`).
Tout a été refait dans un dossier neuf le 31 décembre 2026, dans l'environnement décrit par `ENVIRONNEMENT.txt`
(Ubuntu 24.04.5, x86-64, g++ 13.3.0, MPFR 4.2.1, GMP 6.3.0, Python 3.13.18, numpy 2.5.3, scipy 1.18.1, mpmath 1.3.0).

| Dossier | Énoncé | Commande | Durée | Résultat |
|---|---|---|---|---|
| `theoremes_6/` | théorèmes 6 (MS-6, 4.C.61) et 6′ (MS-30, 4.C.69) : un P₃ dans chaque rayon, puis dans chaque colonne du MS-30 | `./reproduire.sh` | 13 min (2 cœurs) | 18 certificats, 0 échec ; sorties identiques aux sorties archivées |
| `peigne_cache/` | théorème du peigne caché (partie 9) : 0,593 ≤ m ≤ 0,710 | `python3 verifie_certificats.py` | 2 s | certificats rationnels exacts : 0,59603760 ≤ m*(1,99 ; 2) ≤ 0,678576 |
| `lemme_83_4/` | lemme 83.4 et lemme 83.19 (sommes A₁ à A₆ de la famille de Γ₁(3)) | `gcc -O3 -o gamma13_verif gamma13_verif.c && ./gamma13_verif 5 5000 > gamma13_sums.txt && python3 gamma13_check.py` | 27 s | 666 premiers de 7 à 4 999, 0 échec |
| `proposition_3/` | proposition 3 (4.C.56.1), sous la forme du corollaire 151.3 | `gcc -O2 -o h12 h12.c && ./h12 130000 > h12.bin && python3 prop3_verif.py 32000` | 1 min | 31 998 égalités, 0 échec |
| `proposition_75_3/` | identité exacte et majoration du reste de la proposition 75.3 | `python3 p753_verif.py` | 1 s | vérifiées à 40 chiffres |

## Théorèmes 6 et 6′ : arithmétique d'intervalles

`iv.hpp` tient chaque réel entre deux doubles. Les quatre opérations sont arrondies au plus près puis élargies d'un
ulp de chaque côté (`nextafter`) ; log, exp, log1p, expm1 et les constantes γ, ln 2, π viennent de MPFR, à arrondi
dirigé, appelée par ses symboles exportés : il n'y a pas besoin des en-têtes de MPFR. Il faut compiler sans
`-ffast-math`, qui lève la garantie d'un arrondi IEEE par opération sur laquelle repose cet élargissement, et sans
contraction en FMA (`-ffp-contract=off`), qui changerait les arrondis des calculs faits en double, donc les sorties. `reproduire.sh` compile les six programmes, relance les dix-huit certificats et compare chaque sortie
(flux standard et flux d'erreur, séparés) à `sorties/`. Le 31 décembre 2026, quinze des dix-huit sorties refaites étaient
identiques octet pour octet à celles de l'archive « Programmes Les cribles MS » ; les trois autres (`cert_uniforme`
du MS-6) ne diffèrent que par la ligne « # tables : … », écrite sur le flux d'erreur et non plus sur le flux standard,
et redeviennent identiques une fois cette ligne remise. Les fichiers `.time` donnent la durée de chaque certificat
(805 s en tout) et ne sont pas comparés. `reproduire.sh` lui-même a été essayé sur une copie neuve de ce dossier :
« fichiers identiques : 36 ; différents : 0 ».

## Peigne caché : certificats rationnels exacts

La question est celle de `lp_platitude.py` (dossier technique, 4.C.119.5) : F = δ₀ + min(|α|, 1) est connu sur
[−A, A], avec A = 199/100 ; au-delà on sait seulement F ≥ 0 et que la mesure de paires P = F̂ = δ₀ + ρ a ρ ≥ 0.
Quelle masse m* un atome de F peut-il porter en α₀ = 2 ?

* **Minorant (`certificat_primal_199.json`).** Une mesure F de période 8, à atomes et densité affine par morceaux
  sur la grille 1/100, donnée en rationnels dyadiques. `certif_primal199.py` vérifie f_i ≥ 0, a_i ≥ 0, F = min(|α|, 1)
  sur [−A, A], A_r ≥ 0 pour tout r mod 800, c_k > 0 pour 1 ≤ k ≤ 800 et c₀ ≥ 1 ; ces conditions entraînent c_k ≥ 0 pour
  tout k (dans chaque classe r mod 800, c_k est monotone en k). Les cosinus cos(2πm/800) et π sont encadrés en
  arithmétique d'intervalles (mpmath.iv, 60 chiffres) ; tout le reste est rationnel. Masse certifiée :
  a₂₀₀ = 2684314712275659/2⁵² = 0,59603760…
* **Majorant (`certificat_dual_199.json`).** Une fonction test H = Σ h_j Λ_j (chapeaux de pas 1/100 sur [−8, 8]),
  avec h_j rationnels, H(2) = 1/2, H ≥ 0 hors de [−A, A] et Ĥ ≤ 0. La dernière condition revient à
  T(θ) = h₀ + 2 Σ h_j cos jθ ≤ 0. Elle est prouvée **sans aucun calcul flottant** : on écrit
  −T − η/2 = |g(e^(iθ))|² + E avec η = 1/1000, g polynôme à coefficients entiers divisés par 2⁴⁴ (fourni), et le reste
  E calculé exactement en entiers ; ‖E‖ = |E₀| + 2 Σ |E_j| = 3,08·10⁻⁴ < η/2, donc T < 0 partout. La borne
  m ≤ Ĥ(0) − H(0) − ∫_{−A}^{A} H min(|α|, 1) est alors un rationnel exact : 0,678576…

Ces deux certificats encadrent m* entre 0,5960 et 0,6786, ce qui démontre l'encadrement 0,593 ≤ m ≤ 0,710 annoncé
dans l'article. `verifie_certificats.py` relit **seulement** les deux fichiers JSON et refait toutes les vérifications
(aucun programme linéaire, aucune transformée de Fourier rapide) ; modifier un seul nombre d'un certificat le fait
échouer (essai fait en gonflant a₂₀₀ de 0,05, puis en relevant h₀ de 1/1000).

Pour reconstruire les certificats : `python3 run_lp199.py` résout les deux programmes linéaires en flottants
(13 min, solveur HiGHS de scipy ; écrit `primal_x.npy` et `dual_h.npy`), puis `python3 certif_primal199.py primal_x.npy`
et `python3 certif_dual199.py dual_h.npy 1 1000` les arrondissent en rationnels et réécrivent les deux JSON
(2 s en tout ; les fichiers reconstruits sont identiques, octet pour octet, à ceux fournis).
Les programmes d'origine de l'article (construction « mix4 ») ne sont pas dans l'archive ; ces certificats les
remplacent pour la même question, avec un encadrement plus serré.

## Dépôt pérenne

Voir `depot/PUBLIER.md` : publication de ce dossier dans le dépôt GitHub `symohamed-creator/cribles-ms`,
archivage Zenodo (DOI attribué à chaque version publiée) et Software Heritage (identifiant SWHID).
