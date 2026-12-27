# 56_loi_j_dans_fq — la poussière de F_q[T], la loi J paire par paire, la parité lue par le corps des constantes

Programmes de l'encart VIII de l'article « Les cribles MS » (parties 9 et 11). Dans F_q[T], les polynômes unitaires
irréductibles jouent le rôle des premiers et le degré celui du logarithme. L'encart y transporte les encarts I à VII.

- **Théorème U, la poussière de F_q[T] et sa mesure exacte** (corollaire du théorème S de l'encart VII et de la formule
  de Mertens de Rosen, 1999). Dans la jauge r · (log_q log_q 1/r)^m, la poussière d'une famille d'ordre m mesure
  e^(−mγ) 𝔖_F(q) ; celle des irréductibles mesure e^(−γ) = 0,561459 pour tout q, comme celle des premiers dans ℤ.
  Pour les paires, 𝔖_q(h) = ∏_P (1 − 1/(|P| − 1)²) × ∏_(P | h) (|P| − 1)/(|P| − 2) tend vers 1 quand q → ∞.
- **Théorème V, la loi J dans F_q[T]** (classique). Une forme : Weil (1948), erreur en racine carrée. Chaque paire
  (f, f + h) : Sawin et Shusterman (Ann. of Math., 2022), pour q puissance d'un premier impair p avec q > 685 090 p².
  f² + D : Sawin et Shusterman (Invent. Math., 2022). Toute famille quand q → ∞ : Pollack, Bender et Pollack,
  Bary-Soroker. Les corps mesurés ici (q ≤ 13) sont tous sous le seuil de Sawin et Shusterman.
- **Théorème W, le corps des constantes lit la parité** (classique). Pellet : μ(f) = (−1)^n χ(disc f). Le long du terme
  constant, μ(f + c) est le caractère quadratique d'un polynôme de degré n − 1 en c (Carmon et Rudnick, 2014) ; ajouter
  une puissance p-ième ne change pas la dérivée (observation de départ de Sawin et Shusterman). Chowla à deux points est
  démontré dans F_q[T] (q → ∞, ou q fixé assez grand) et ouvert dans ℤ (seule la moyenne logarithmique l'est, Tao 2016).

Les théorèmes sont classiques ; ce qui est ajouté est la mesure de la poussière de F_q[T], la lecture de Sawin et
Shusterman comme loi J paire par paire, le terme constant comme seconde variable de l'encart V, et les comptes.
Les comptes sont des observations sur des bornes finies : ils ne démontrent rien au-delà de ces bornes.

## Utilisation

```sh
make programmes   # gcc fq.c et mobius.c
make crible       # ./lancer.sh q nmax pour q = 3 (19), 5 (12), 7 (10), 11 (8), 13 (8)   (environ 15 min ; 2,4 Go au degré 19 de F₃[T])
make mobius_1e10  # ./mobius 1e10 > resultats/mobius_1e10.txt                            (une minute)
make calcul       # python3 calcul.py > resultats/calcul.txt                             (quelques secondes)
make controle     # python3 controle.py                                                  (moins d'une minute)
```

Les sorties du crible sont déjà dans `resultats/` : `make calcul` et `make controle` tournent sans le refaire. Les scripts
demandent sympy et mpmath.

## Programmes

| Programme | Ce qu'il calcule | Durée |
|---|---|---|
| `fq.c` | crible multiplicatif de tous les q^n polynômes unitaires de degré n sur F_q (q premier impair) : les multiples de chaque irréductible P de degré < n et de P² sont parcourus en code de Gray q-aire (un chiffre change de ±1, f change de ±P·T^j) ; sorties : π_q(n), nombre de sans-facteur-carré, Σ μ, corrélations Σ μ(f)μ(f + 1) et Σ μ(f)μ(f + T), paires (f, f + h) pour h = 1, 2, T, T + 1, T², T(T + 1), et contrôle de Pellet (résultant par Euclide) pour q^n ≤ 2,5 millions | 4 min 36 s pour F₃[T] au degré 19 (1,16 milliard de polynômes), un cœur |
| `mobius.c` | fonction de Möbius des entiers par crible segmenté jusqu'à 10^10 : M(x) et C(x) = Σ μ(n)μ(n + 1) aux puissances de 10 | une minute |
| `lancer.sh` | lance `fq` degré par degré pour un q et écrit `resultats/fq_q.txt` | — |
| `calcul.py` | séries singulières 𝔖_q(h), formule de Mertens de Rosen et poids de jauge jusqu'au degré 60, rapports compté/prévu, seuils de Sawin et Shusterman, exemple du terme constant sur F₁₃ | quelques secondes |
| `controle.py` | 777 contrôles indépendants : formule de Gauss pour π_q(n), q^n − q^(n−1) sans facteur carré, Σ μ = 0, symétries exactes (T ↦ T + 1, T ↦ aT), recomptes exhaustifs par sympy jusqu'à q^n ≈ 59 000, Pellet sur 360 tirages de grand degré par sympy, séries singulières par une seconde somme, M(10^k) de l'OEIS A084237 | 40 s |

## Résultats (dossier `resultats/`)

### U. Mesure exacte, en base q

| q | 𝔖_q(1) | mesure des jumeaux e^(−2γ) 𝔖_q(1) | poids des irréductibles, degré 20 | degré 60 | poids des jumeaux, degré 60 |
|---|---|---|---|---|---|
| 3 | 0,396104 | 0,124867 | 0,55782 | 0,56024 | 0,12432 |
| 5 | 0,709544 | 0,223674 | 0,55151 | 0,55810 | 0,22101 |
| 7 | 0,812706 | 0,256195 | 0,54988 | 0,55755 | 0,25264 |
| 11 | 0,891687 | 0,281092 | 0,54880 | 0,55718 | 0,27683 |
| 13 | 0,910723 | 0,287093 | 0,54857 | 0,55710 | 0,28265 |

Les irréductibles tendent vers e^(−γ) = 0,561459 pour tout q, en 1/n : au degré 60, n · L_n · e^γ = 0,991724 = e^(−1/120)
pour tout q (le terme exact en 1/(2n) de la formule de Rosen). 𝔖_q(1) vaut 0,9899 pour q = 101 et 0,99990 pour q = 10 007.

### V. Paires (f, f + h) au dernier degré, comptées / prévues 𝔖_q(h) q^n / n²

| q | n | π_q(n) | paires h = 1 | prévues | rapport | h = T | h = T(T + 1) | seuil de Sawin–Shusterman |
|---|---|---|---|---|---|---|---|---|
| 3 | 19 | 61 171 656 | 1 276 731 | 1 275 282 | 1,0011 | 0,9994 | 0,9996 | 3^15 = 14 348 907 |
| 5 | 12 | 20 343 700 | 1 202 880 | 1 202 976 | 0,9999 | 0,9999 | 0,9997 | 5^11 = 48 828 125 |
| 7 | 10 | 28 245 840 | 2 298 009 | 2 295 693 | 1,0010 | 1,0002 | 0,9997 | 7^9 = 40 353 607 |
| 11 | 8 | 26 793 030 | 2 985 378 | 2 986 578 | 0,9996 | 1,0005 | 0,9996 | 11^8 = 214 358 881 |
| 13 | 8 | 101 962 770 | 11 616 059 | 11 607 885 | 1,0007 | 0,9998 | 1,0001 | 13^8 = 815 730 721 |

3 497 625 444 polynômes criblés en tout. Le facteur de h = T est (q − 1)/(q − 2), celui de h = T(T + 1) son carré (×2 et ×4
pour q = 3). Les écarts h = T et T + 1 ont toujours le même compte ; les écarts 1 et 2 aussi quand 2 est au signe près une
puissance n-ième de F_q (pour q = 5 : aux degrés impairs seulement ; au degré 12, 1 202 880 et 1 200 680 paires).

### W. Pellet, terme constant, Chowla

Pellet vérifié sans exception sur les 8 144 597 polynômes unitaires de degré n ≥ 2 avec q^n ≤ 2,5 millions. Pour
T^5 + 7T^3 + 10T^2 + 7T + 1 sur F₁₃, D(c) = disc(f + c) est de degré 4 en c, nul en c = 3 et 4, et μ(f + c) = −χ(D(c)) pour les
13 valeurs : c = 0 : 1·1·1·2, μ = +1 ; c = 1 : 1·2·2, μ = −1 ; c = 2 : 1·2·2, μ = −1 ; c = 3 : carré, μ = 0 ; c = 4 : carré, μ = 0 ; c = 5 : 5, μ = −1 ; c = 6 : 5, μ = −1 ; c = 7 : 1·4, μ = +1 ; c = 8 : 5, μ = −1 ; c = 9 : 1·4, μ = +1 ; c = 10 : 2·3, μ = +1 ; c = 11 : 1·4, μ = +1 ; c = 12 : 1·1·3, μ = −1.

| x | M(x) | Σ_(n ≤ x) μ(n)μ(n + 1) | divisé par x |
|---|---|---|---|
| 10^6 | 212 | 409 | +4,1e−04 |
| 10^7 | 1 037 | 1 683 | +1,7e−04 |
| 10^8 | 1 928 | −2 631 | −2,6e−05 |
| 10^9 | −222 | −3 009 | −3,0e−06 |
| 10^10 | −33 722 | −39 942 | −4,0e−06 |

| q | n | Σ μ(f)μ(f + 1) | divisé par q^n |
|---|---|---|---|
| 3 | 19 | 102 102 | +8,8e−05 |
| 5 | 12 | −40 740 | −1,7e−04 |
| 7 | 10 | 26 894 | +9,5e−05 |
| 11 | 8 | −15 697 | −7,3e−05 |
| 13 | 8 | 171 223 | +2,1e−04 |

### Contrôles — `controle.txt`

777 contrôles, aucun échec.
