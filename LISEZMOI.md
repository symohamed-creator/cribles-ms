# Programmes — « Les cribles MS : les nombres premiers en colonnes »

Mohamed Sy · décembre 2026

Ces programmes produisent toutes les mesures de l'article. Ce sont des observations sur des bornes finies : elles ne démontrent rien au-delà.

Compilation des programmes C : `gcc -O3 -march=native fichier.c -o fichier -lm`. Les scripts Python demandent numpy (et matplotlib pour la figure).

## 1_colonnes — parties 1 à 7

| Programme | Ce qu'il mesure | Borne par défaut |
|---|---|---|
| `statistiques_ms.py` | statistiques de base des cribles MS (colonnes, faux amis, familles) | 10⁷ |
| `variance2.c`, `constante3.c`, `classes3.c`, `covariance3.c` | variances et covariances des colonnes, règle du gardien | jusqu'à 2·10¹⁰ |
| `covpoly.c` | comptes exacts chez les polynômes sur F₂ | — |
| `pistes2.c`, `tests.c` | Sophie Germain, chaînes de Cunningham, test du pont, test de Chen | — |

## 2_ramanujan_riemann — fascicule à part

| Programme | Ce qu'il mesure | Sortie |
|---|---|---|
| `marches.c` | premiers de chaque marche de p² à q² jusqu'à 10⁹, seuils Bₙ | `marches.txt` |
| `grandes.c` | comptes exacts des marches de jumeaux (crible segmenté) ; usage : `./grandes P0 nombre g` | écran |
| `nicolas.py` | marge de Nicolas sur 1 270 607 cribles (gardiens < 2·10⁷), avec `zeros.txt` (zéros de zêta) | `nicw.json` |
| `decompo.py` | les deux balances A et B de la marge | `decompo.json` |
| `identites.py` | série de Hardy coupée et série singulière coupée, en fractions exactes | écran |
| `course.c` | course des colonnes du MS-30 pour jumeaux, cousins, Sophie Germain | `course.txt` |
| `sommes_ramanujan_figure.py` | figure « les colonnes qui tournent » | `ramanujan_fleches.svg` |

## 3_regle_du_gardien — partie 9, « L'énoncé précis et sa preuve »

| Programme | Ce qu'il calcule | Usage |
|---|---|---|
| `cov_hl.py` | la somme exacte F(H) des séries singulières centrées sur une classe d'écarts, comparée à −H (φ(N)/N) Λ(m)/φ(m) | `python3 cov_hl.py 30 1000000` |
| `survivants.py` | covariance exacte des survivants d'un crible arrêté à z, en moyenne sur toutes les origines d'une période | `python3 survivants.py` |
| `cols.c` | comptes exacts des premiers par colonne du MS-30, par blocs alignés, de A à B | `gcc -O2 -o cols cols.c -lm && ./cols 1000000000 21000000000 9720 > c.txt` |
| `spectre.py` | valeurs propres de la matrice K et de la covariance mesurée, dans la base des caractères (lemme 9.12 du dossier) | `python3 spectre.py` |

## 4_trois_colonnes_et_jumeaux — partie 9, « Au-delà de deux colonnes »

Compiler les programmes C avec `gcc -O3 -march=native -o nom nom.c -lm`.

| Programme | Ce qu'il calcule | Usage |
|---|---|---|
| `consts.py` | les constantes des séries singulières à deux et trois termes, à 30 chiffres | `python3 consts.py` |
| `tripf.c`, `runf.py` | κ pour trois colonnes : somme des séries singulières connexes à trois termes, par transformée de Fourier, jusqu'à H = 3·10⁷ | `python3 runf.py 30 6 12 3000000` |
| `asym30.py`, `orbites.py` | κ pour tous les triplets du MS-30 ; moyenne de κ sur trois cousines par q, comparée à (3/2)(ln q/(q − 1))² | `python3 orbites.py 13` |
| `trip.c`, `tripa.c`, `pred30.py` | la prévision exacte à H fini, pour des blocs alignés sur les tours | `python3 pred30.py 10` |
| `cum3.c`, `cmp.py` | le troisième cumulant mesuré sur les vrais premiers (56 triplets du MS-30), et sa comparaison à la prévision | `./cum3 1e9 1.21e11 300 100000` |
| `twin.c` | J(H) : somme des séries singulières à quatre termes pour deux colonnes de jumeaux | `./twin 30 6 0.71438465490504 2 1000000` |
| `twcov.c` | la covariance mesurée entre colonnes de jumeaux (H doit être multiple de 30) | `./twcov 1e9 4.1e10 9990 3000` |
| `fig_trip.py` | la figure de la partie 9 | `python3 fig_trip.py` |
| `cumq.c`, `predq.py` | la loi de Legendre sur les vrais premiers : troisième cumulant des triplets de même reste modulo 6 dans la roue 6q (q = 13, 17), comparé à la prévision exacte et regroupé par valeur de J | `./cumq 13 1e9 6.1e10 12 100000 > r13a.txt` puis `python3 predq.py 13 12 r13a.txt r13b.txt` |
| `fig_parite.py` | la figure du mur de parité (partie 8) | `python3 fig_parite.py` |

`cmp.py` lit deux sorties de `cum3` nommées `c3a.txt` et `c3b.txt` (deux moitiés de l'intervalle). `pred30_300.json` et `mes30_300.json` sont les prévisions et les mesures de la figure.

`r13a.txt`, `r13b.txt`, `r17a.txt` et `r17b.txt` sont les sorties de `cumq` pour 13 et 17. Attention : le nombre de tours par bloc ne doit avoir que des facteurs premiers qui divisent la roue (12 convient aux roues 78 et 102 ; 10 fige le 5 et fausse la mesure).

## 5_triangle_et_test_de_la_roue — partie 7

| Programme | Ce qu'il calcule | Usage |
|---|---|---|
| `roue32.c` | le test de la roue sur les 1 944 203 427 composés impairs sous 2³² : aucun n'est accepté (filtre par le critère d'Euler, puis roue complète ; deux minutes sur deux cœurs) | `gcc -O3 -march=native -o roue32 roue32.c && ./roue32 5 2147483648 && ./roue32 2147483648 4294967296` |
| `roue.c` | le test de la roue sur tous les impairs jusqu'à une borne : aucun composé accepté, aucun premier refusé | `gcc -O3 -march=native -o roue roue.c && ./roue 30000000` |
| `cout.py` | le coût comparé du test de la roue et d'AKS (tableau de la partie 7), les cases du triangle qui résistent modulo n, les lignes repliées | `python3 cout.py` |
| `fig_repli.py` | la figure de la ligne repliée sur cinq rayons | `python3 fig_repli.py` |

`3_regle_du_gardien/FN.c` calcule exactement F(H)/H pour toutes les différences de colonnes d'un crible MS-N (tableau de la partie 9, H = 10⁸) : `gcc -O2 -o FN FN.c && ./FN 30 0.938896804759992 100000000` ; pour le MS-210, `./FN 210 0.965722427753135 100000000`.

`5_triangle_et_test_de_la_roue/rouer.c` liste les composés qui passent la roue à r rayons et vérifie sur eux le critère d'Euler en base r* (`./rouer 5 20000000`) ; `euler_roue.py` fait le contrôle local, modulo p, pour r = 3, 5, 7, 11, 13.

`4_trois_colonnes_et_jumeaux/second_programme` contient un second jeu de programmes, écrit à part, pour la loi de Legendre sur les roues 78 et 102 : `mes.c` (moments des comptes par blocs de 12 tours ; `./mes 3928 235000 2000 mA.txt` puis `./mes 238928 236000 2000 mB.txt`, cinq minutes), `ana.py` (comparaison à la prévision : pentes 1,009 ± 0,012 et 0,999 ± 0,011) et `trip_limite.c` (κ à la limite des grands blocs : `./trip_limite 30 200000 1 7 13` donne 0,264).

Audit du 16 décembre. `3_regle_du_gardien/cov30.c` refait la mesure des covariances du MS-30 avec des moyennes locales (`./cov30 1e9 1.21e11 9600 3000`, H multiple de 30 et sans facteur premier étranger à la roue) ; `pred30.c` donne la prévision exacte à ce H ; `un_cote.c` calcule les sommes d'un seul côté du lemme 3.1 de Kuperberg et montre que le terme en caractères impairs disparaît dans la somme symétrique. `4_trois_colonnes_et_jumeaux/leg29.py` teste la loi de Legendre et sa répartition sur un gardien hors échantillon (`python3 leg29.py 29`, à lancer depuis ce dossier, avec `runf.py` et `tripf`). Les jumeaux se refont par `./twcov 1e9 4.1e10 9720 3000`.

## Programmes ajoutés le 16 décembre

| Dossier | Programme | Ce qu'il calcule | Usage |
|---|---|---|---|
| 3_regle_du_gardien | `FN.c` | F(H)/H exact pour toutes les différences de colonnes d'un crible MS-N (tableau de la partie 9) | `./FN 30 0.938896804759992 100000000` |
| 3_regle_du_gardien | `cov30.c` | covariances mesurées du MS-30, moyennes locales | `./cov30 1e9 1.21e11 9600 3000` |
| 3_regle_du_gardien | `pred30.c` | la prévision exacte correspondante | `./pred30 9600` |
| 3_regle_du_gardien | `un_cote.c` | sommes d'un seul côté (lemme 3.1 de Kuperberg) et leur somme symétrique | `./un_cote 30000000` |
| 4_trois_colonnes_et_jumeaux | `leg29.py` | loi de Legendre sur un gardien hors échantillon | `python3 leg29.py 29` |
| 5_triangle_et_test_de_la_roue | `rouer.c`, `euler_roue.py` | critère d'Euler dans la roue à r rayons | `./rouer 5 20000000` ; `python3 euler_roue.py` |

Manquent encore à cette archive : `F30.c`, `blocs.c` et `analyse.py`, qui ont produit le tableau des comptes bruts et centrés sur [10⁹, 2·10⁹] de la partie 9.

## Ajout du 16 décembre — le portrait d'un contre-exemple (dossier 5)

| Programme | Ce qu'il fait | Commande |
|---|---|---|
| `korselt_roue.py` | vérifie la borne de Lenstra pour toute roue (1 620 couples) et le test de Lucas contenu dans la roue (6 653 couples) ; affiche les a_r | `python3 korselt_roue.py` |
| `ordre.py` | calcule l'ordre o_p de x − 1 modulo (p, Φ_r) et compare le critère de type Korselt au test direct (38 904 couples) | `python3 ordre.py` (dans le même dossier que `korselt_roue.py`) |

## 6_familles_et_colonnes_ouvertes — partie 6, théorème des colonnes ouvertes ; partie 7, pli de Lucas

| Programme | Ce qu'il fait | Commande |
|---|---|---|
| `familles.py` | compare les formules du théorème à l'énumération : familles polynomiales, 792 cas de chaînes affines, familles exponentielles, recouvrements de Sierpiński et de Riesel, période des nombres de Fermat | `python3 familles.py` |
| `bateman.py` | compte les valeurs premières de n² + 1 et de n² + n + 41 jusqu'à n = 10⁶ et les compare à la prévision de Bateman et Horn | `python3 bateman.py` (environ une minute) |
| `pli_lucas.py` | vérifie le pli de Lucas sur les 675 composés sans facteur carré jusqu'à 1 500 | `python3 pli_lucas.py` |

## Ajout du 16 décembre — l'amplitude de la loi de Legendre sur dix gardiens (dossier 3, `legendre_dix_gardiens`)

`leg29.py q` calcule κ pour six triplets aux valeurs extrêmes de J dans la roue 6q et ajuste A_q ; il appelle `tripf` et `runf.py` (dossier 4). Les journaux `leg17.log` à `leg89.log` donnent les six valeurs et A_q pour q = 17, 29, 37, 41, 53, 61, 73, 89. Les valeurs pour 5 et 13 viennent du calcul complet sur toutes les orbites.

## Ajout du 16 décembre — contre-exemples à deux facteurs (dossier 5)

`descente.py` vérifie la descente de Frobenius sur 6 556 composés sans facteur carré (roues 3 à 13). `deux2.py B r` exclut tout contre-exemple p·q de la roue r avec p < B : `python3 deux2.py 150000 5` (environ 6 minutes), `python3 deux2.py 50000 7`, `python3 deux2.py 30000 11`, `python3 deux2.py 30000 13`, `python3 deux2.py 20000 17`.

`ampl.py q M` mesure l'amplitude dans la roue M·q sur deux triplets extrêmes (journaux `a1.txt` à `a4.txt`) ; `orbM.py q M m` la mesure sur toutes les orbites (`orb13_30.txt`) ; `fourier.py` contrôle la transformée de Fourier de J.

Ajout (fin de matinée) : `orbM.py q M 20000` sur toutes les orbites, roues 6q et 30q, pour q = 29, 37, 41 (journaux `orb29_6.txt` à `orb41_30.txt`) ; `conv.txt`, convergence en longueur de bloc ; `caracteres.py` et `residu.py` testent ce qui reste après le terme en J ; `lemmes.py` vérifie J(λu, λv) = ψ(λ)J(u, v).

Ajout (après-midi) : `dispositions.py q p` mesure l'amplitude pour les p² dispositions modulo p et vérifie l'identité de trilinéarité (`disp13_5.txt`, `disp13_7.txt`) ; `classes.py q p` le fait sur des représentants (`cl*.txt`) ; `orb_q_M.txt`, facteurs des gardiens 7 et 11 sur toutes les orbites ; `orb53_6.txt` et `orb61_6.txt`, 53 et 61 refaits.

- `3_regle_du_gardien/legendre_dix_gardiens/balayage5.py m p1,p2,...` : q = 5, facteur de chaque gardien p sur les deux orbites (blocs m). Journaux bal5_*.txt (m = 50 000 et 200 000).
- `3_regle_du_gardien/legendre_dix_gardiens/multi.py m` : deux gardiens à la fois (7·11, 7·13) ; le facteur est le produit des deux.
- `3_regle_du_gardien/legendre_dix_gardiens/modele5.py M p1,p2,...` : le même facteur dans le modèle de Hardy–Littlewood (séries singulières exactes, programme `tripa` de 4_trois_colonnes_et_jumeaux, à copier avec `consts.py`). Journal `modele5.txt` : pas encore convergé à M = 20 000 tours.
- `3_regle_du_gardien/legendre_dix_gardiens/garde3b.py m q1,q2,...` : facteur du gardien 3 (roue 2q reconstruite par trilinéarité à partir des dispositions modulo 3 de la roue 6q ; à lancer depuis le dossier de `runf.py`). Journal `garde3b.txt`. Note : `runf`/`tripf` calculent les séries singulières (sous Hardy–Littlewood), pas des comptes de premiers.
- `3_regle_du_gardien/legendre_dix_gardiens/aveugle.py m k q1,q2` : test à l'aveugle des cases de A_q (prédictions inscrites en tête du programme avant le calcul). Journal `aveugle.txt` (m = 50 000, k = 8).
- Correction du 16 décembre dans `consts.py` : la table des facteurs locaux s'arrêtait à 100 ; pour un gardien q > 100, les constantes C2, C3 étaient fausses et les cumulants absurdes. Les facteurs sont maintenant calculés pour tout gardien. Aucun résultat antérieur n'est touché (tous les gardiens étaient < 100).

## 3_regle_du_gardien/criblés_trois_colonnes — note courte, théorème 3
- `crible3p.c` : entiers criblés (sans facteur ≤ z), origine uniforme sur une période (restes modulo chaque p tirés au hasard). `./crible3p 5000 55000000 7 50 > p1.txt` (5 min). `p12.txt` réunit deux graines : 1,1·10⁸ blocs de 300.
- `crible3.c` : les mêmes cumulants dans une fenêtre [x0, x0 + L) ; `t2.txt` (z = 2 000 vers 10¹²) et `t3.txt` (z = 10⁵ vers 5·10¹²) montrent que l'accord se perd quand z est une puissance de x.
- `cmp3.py pred30_300.json fichiers…` : comparaison à la somme exacte des séries singulières (pente, χ²).
- `zfixe.py` : proposition 5, z = 13 : le cumulant est périodique en H (période 30 030) et nul sur chaque période.

## 5_triangle_et_test_de_la_roue/banc_d_essai — comparaison des tests de primalité
- `bench64.c` : 64 bits ; Miller–Rabin déterministe (7 bases), BPSW, test de la roue (version de l'article), roue optimisée (filtre MR base 2, carrés symétriques, multiplication par x − 1 en décalage, Montgomery) et roue modulo Φ_r. `gcc -O3 -march=native -o bench64 bench64.c -lm ; ./bench64 50000 3`.
- `grands.py` : 64 à 2 048 bits, en Python ; `python3 grands.py 256,512,1024 6`.
- `banc_d_essai/roue2_verif.c` : la version 2 du test (filtre base 2, calcul modulo Φ_r) comparée au crible pour tous les impairs jusqu'à 2·10⁷ (0 erreur). `gcc -O3 -march=native -o roue2 roue2_verif.c -lm`.
- `5_triangle_et_test_de_la_roue/trois.py borne tranche nb` (p ≥ 7) et `trois3.py` (p = 3) : contre-exemples à trois facteurs n = pqs de la roue 5, pq ≤ 2·10⁵, s quelconque (à lancer à côté de `deux2.py`). Journal `trois.txt` : aucun.
- `3_regle_du_gardien/legendre_dix_gardiens/disp5.py p m` (depuis pistes5/runf) et `ana5.py fichier:p` : amplitude du terme en J par disposition modulo p (q = 5) ; rapports x₁/x₀ ≈ − 2/(p − 3), x₂/x₀ ≈ 4/(p − 3)², terme en J_q J_p pour p ≡ 1 (mod 4). Journaux d5_*.txt (m = 20 000 ; d5_23 inachevé).
- `4_trois_colonnes_et_jumeaux/siegel_colonnes.py` : aucun terme en χ(a)χ(b) dans les covariances du MS-30 (sept caractères réels), à 0,5 % près.

## 7_corps_de_fonctions — loi de Legendre dans F_q[x] (essai)
- `ffcum.c q n h P…` : troisième cumulant exact des irréductibles de degré n entre classes modulo P, dans les intervalles de taille q^h. Journaux f5_*, f3_*, f2_* : résultat non concluant (symétries d'échelle, peu d'intervalles).
- `7_corps_de_fonctions/ffss.c q h P…` : la loi de Legendre sur les séries singulières de F_q[t] (gardien P, différences de degré < h). Le journal `ffss.txt` est **périmé** : la constante C3 y était faussée par une perte de précision (log(1−3/Q) pour Q énorme), corrigée par log1p.
- `7_corps_de_fonctions/ffpair.c q h P…` : même calcul, corrigé, plus le contrôle des paires. Journal `ffpair_resultats.txt`. Paires : classes non nulles = −deg P/|P| exactement (règle du gardien). Triplets : moyenne → (3/2)(deg P/|P|)² ; deg P = 1 : terme en J nul exactement ; deg P = 2 : terme en J présent, 93 % de la variance à h = 7 (q = 5), A·|P|^{3/2} ≈ 1 aux h impairs.
- `7_corps_de_fonctions/dual.py q h P L` : formule duale exacte de K(u,v) par sommes de caractères (seuls les modules de degré > h − deg P ; phases ramenées modulo P par réciprocité), comparée au calcul direct sur la série tronquée aux irréductibles de degré ≤ L. Journal `verif_dual.txt` : écart ≤ 5·10⁻¹⁴ dans les quatre cas.
- `7_corps_de_fonctions/ffpair3.c` : comme ffpair.c, avec les facteurs locaux nuls de q = 3 traités à part. Journal `q3_t2p1.txt` (q = 3, P = t² + 1, h = 3 à 10) : J explique 99 % de la variance à h = 10, mais A |P|^{3/2} erre de 0,18 à 1,63 sans se fixer.

- `5_triangle_et_test_de_la_roue/rdist.c` : la roue r choisie par le test pour tous les impairs sous 2³² (journal `rdist.txt`). Roue 5 pour 40 % des n ; au plus 43 (huit nombres, tous composés) ; au plus 37 pour un nombre premier.
- `figures/figs2.py` : les figures ajoutées à la seconde moitié de l'article (chaînes et cycle du 2, coût de la roue face à AKS, roue choisie, casiers de la loi de Legendre, amplitude dans F_q[t]).
- `7_corps_de_fonctions/fffast.c` : même calcul que ffpair3.c, environ 3,5 fois plus rapide (symétrie g ↦ c·g, OpenMP). Résultats identiques à h = 8. A donné h = 11 pour q = 3 (journal `q3_t2p1.txt`) : A·|P|^{3/2} = 0,52, J explique 99,7 % de la variance ; de h = 7 à 11 l'amplitude alterne en s'amortissant (moyennes de deux valeurs consécutives 0,68 ; 0,63 ; 0,64).
- `4_trois_colonnes_et_jumeaux/verif4.c` : théorème 4 de la note (jumeaux criblés), vérification exacte sur toute la période de z = 13, N = 30, H = 600 : covariance ÷ moyenne = W₂ T(H) à douze chiffres.
- `4_trois_colonnes_et_jumeaux/tw3.c N c Hmax` : T(H) aux H multiples de N, constante du produit calculée jusqu'à Hmax avec le reste analytique (une erreur ε sur cette constante ajoute εH/N à T(H)). Pente sur 10⁷–10⁸ : 0,97 à 1,05 fois la prévision pour N = 210 ; 0,87 et 1,15 pour les gardiens 5 et 7 de N = 2 310, 0,46 pour 11 (régime non atteint). `chk.py` recalcule T(H) indépendamment.
- `4_trois_colonnes_et_jumeaux/tw4.c N c Hmax` : T(H), sa partie principale U(H) (théorème 5 de la note : seuls les diviseurs de h, poids ∏ 2/(p − 4)) et le reste V = T − U. U porte la pente (− 0,0306 pour − 0,0305 prévu, N = 30) ; V reste borné jusqu'à 10⁸.
- `4_trois_colonnes_et_jumeaux/vinf.py` : limite prévue du reste V(H), − 2κ Σ ln ℓ/((ℓ − 1)(ℓ − 2)) ; − 0,0107 pour N = 30 (calculé : − 0,0107 à H = 10⁸).
- `4_trois_colonnes_et_jumeaux/klooc.c N c Qmax θ` : K′ par régions (triplets dont les trois produits deux à deux dépassent (q/N)^θ). A et B relèvent de la proposition 10 (Weil) ; seule C reste ouverte, observée ≈ 10⁻³ dès q ≈ 3·10⁷. Ex. : `./klooc 30 6 300000000 0.15`.
- `4_trois_colonnes_et_jumeaux/queue.c N c H` : le reste V(H) des jumeaux tronqué aux couples d₂d₃ ≤ Y. Chaque couple donne sa limite (Y = 10 : − 0,0039, part du seul ℓ = 7) ; la queue d₂d₃ > √H tend vers 0 (+ 0,0015, 0,0000, − 0,0001 à H = 10⁶, 10⁷, 10⁸), par compensation entre échelles.
- `4_trois_colonnes_et_jumeaux/kloo.c`, `kloot.c`, `klooq.c` : hypothèse K de la note. Contrôle de la forme bilinéaire r/q ≡ d₁⁻¹ρ/(N d₂ d₃) (35 millions de triplets, 0 écart) ; rapports |Σ w e(k r/q + t/q)| / Σ w par bloc dyadique de q (kloot : torsion t ; klooq : queue d₂d₃ > (q/N)^θ). Gain observé ≈ q^{−0,2}.
- `4_trois_colonnes_et_jumeaux/kloor.c` : hypothèse K région par région (A : d₁ longue ; B : d₂ ou d₃ longue ; C : équilibrée). La région équilibrée s'annule le mieux (0,0005 à q ≈ 10⁸) ; A et B décroissent plus lentement (≈ 0,008), à cause des petits modules u.
- `4_trois_colonnes_et_jumeaux/upetit.c` : proposition 9 de la note (cas « u petit ») ; pour un couple court (d₁, d₃) fixé, la somme sur tous les d₂ tend vers 0 (plus grand |W| : 0,042, 0,005, 0,0007 à H = 10⁵, 10⁶, 10⁷).
- `4_trois_colonnes_et_jumeaux/klooiv.c` : hypothèse K′, restreinte aux triplets dont les trois produits deux à deux dépassent q^θ ; gain observé ≈ q^{−0,3}.
- `4_trois_colonnes_et_jumeaux/vinf.py` : V(∞) corrigé (couples d₂d₃ = ℓ premier, plus les tranches (1, ·, 1) et (1, 1, ·) de la proposition 9), comparé à tw4 à H = 10⁸ : − 0,1458 prévu pour − 0,1461 calculé (N = 30, c = 12), − 0,0107 pour − 0,0107 (c = 6). Lancer `python3 -I vinf.py` après avoir compilé tw4.
- `4_familles/parfaits.py` : le 6, les Mersenne et les colonnes — le produit (φ/N)(σ/N) = ∏(1 − 1/q²) et sa limite 6/π², la roue parfaite unique (MS-6), les diviseurs de 2^p − 1 confinés à deux colonnes du crible 8p (vérifié jusqu'à p = 59), la colonne du Mersenne et du nombre parfait modulo 30, le parfait comme triangulaire de son Mersenne, et la densité de Lenstra, Pomerance et Wagstaff.
- `4_familles/jumeaux.py` : jumeaux et cousins (lemme 5.8) — rayons opposés 6k − 1 et 6k + 1, produits 36k² − 1 et leurs colonnes modulo 12, marches de l'escalier (p + 1)/6 et (p + 2)/3, et confinement au MS-30. Vérifié sans exception sur 2 159 paires de jumeaux et 2 134 de cousins sous 200 000.
- `3_regle_du_gardien/spectreH.py` : spectre exact à H fini (lemme 9.12.2) — diagonalise K_H pour le MS-30, montre que seule la symétrie miroir survit à H fini, mesure la levée des dégénérescences par conducteur (47 % de la valeur propre à H = 300, 1,4 % à H = 9 600) et la convergence vers le spectre asymptotique.
- `5_triangle_et_test_de_la_roue/pascal_cercle.py` : le triangle et le cercle (lemmes 7.13.1 à 7.13.5) — le repliement d'une ligne sur r rayons comme évaluation aux racines de l'unité (formule de Ramus, vérifiée sur sept roues et cinq lignes), l'égalisation exponentielle des parts en cos^n(pi/r), le Frobenius j → 2j identifié au cycle du 2, et le nombre parfait comme case C(2^p, 2).

## 51_escalier_fin — partie 4, encart III : l'escalier fin

Conjecture F (un premier sur chaque rayon dans chaque tranche ]n², (n + 1)²[) et loi H (colonnes vides des cribles MS dans les tranches). Détail, durées et résultats dans `51_escalier_fin/LISEZMOI.md` ; `make` puis `make controle` dans le dossier.

| Programme | Ce qu'il calcule | Usage |
|---|---|---|
| `premier_par_rayon.c` | le premier premier de chaque rayon dans chaque tranche, Miller–Rabin déterministe sur 64 bits : conjecture F pour 2 ≤ n < 10⁹ (nombres < 10¹⁸), aucun échec | `./premier_par_rayon 2 1e9` |
| `tranches.c` | crible exact des tranches jusqu'à 9·10¹⁰ : premiers de chaque rayon, colonnes vides des MS-30, MS-210, MS-2310 et MS-30030 | `./tranches 1 3e5 tranches_3e5.bin` |
| `seuils.py`, `colonnes.py`, `loi_colonnes.py` | seuils par rayon, derniers échecs des colonnes (316, 3 025, 68 730), loi e^(−1,2·λ) et ses prévisions | `python3 colonnes.py tranches_3e5.bin` |
| `tiroirs.py`, `oppermann.py` | certificat par les tiroirs ; version d'Oppermann (moitiés de tranche) | `python3 tiroirs.py` |
| `controle.py` | contrôles par des calculs indépendants | `python3 controle.py` |

## 52_poussieres_familles — partie 4, encart IV : chaque famille a sa poussière

Théorème I (la poussière d'une famille : verrou, dimension 1, constante de Hardy–Littlewood comme rapport des longueurs, escalier comme frontière), loi J (les comptes suivent la poussière) et théorème K (poussières d'exposants : Mersenne, Fermat, Sierpiński). Détail, durées et résultats dans `52_poussieres_familles/LISEZMOI.md` ; `make` puis `make controle` dans le dossier.

| Programme | Ce qu'il calcule | Usage |
|---|---|---|
| `familles.c` | crible segmenté : huit familles jusqu'à 10¹¹ (224 376 048 paires de jumeaux, 218 116 524 premiers de Sophie Germain…), paires de jumeaux, cousins et sexy de chaque marche p² → q² | `./familles 1e11` |
| `polynomes.c` | premiers de n² + 1 et de n² + n + 41 pour n < 10⁸, Miller–Rabin déterministe sur 64 bits | `./polynomes 1e8` |
| `familles.py`, `constantes.py`, `previsions.py` | restes fermés ν(p), colonnes ouvertes, entiers éternels, constantes de Hardy–Littlewood et de Bateman–Horn, prévisions | `make analyses` |
| `expo.py`, `mersenne.py` | gardiens des exposants de 2ⁿ − 1, facteurs de Fermat, recouvrements de 78 557·2ⁿ + 1 et 509 203·2ⁿ − 1, loi de Mersenne (Lenstra–Pomerance–Wagstaff, Gillies) | `make analyses` |
| `controle.py` | 1 473 contrôles indépendants, dont les polynômes rayés gardien par gardien | `python3 controle.py` |

## 53_ce_que_la_poussiere_tranche — partie 7 : facile ou difficile

Théorème L (la poussière d'Euclide : une colonne du MS-N a une démonstration d'Euclide si et seulement si elle vaut ±1 à chaque gardien), théorème M (croisements et parallèles), théorème N (tiroirs de Sophie Germain, par le théorème de Maynard) et loi O (la ligne de partage). Détail, durées et résultats dans `53_ce_que_la_poussiere_tranche/LISEZMOI.md` ; `make` puis `make controle` dans le dossier.

| Programme | Ce qu'il calcule | Usage |
|---|---|---|
| `tiroirs_chiffres.c` | jusqu'à 10⁹ : premiers p avec 2^d (p + 1) − 1 premier pour d = 1 à 12 (3 308 859 premiers de Sophie Germain), premiers sans chacun des dix chiffres (16 503 238 sans le 7) | `./tiroirs_chiffres 1e9 12` |
| `analyse.py` | constantes et prévisions des tiroirs et des chiffres manquants | `python3 analyse.py resultats/tiroirs_1e9.txt` |
| `euclide.py`, `croisements.py`, `machine.py` | colonnes d'Euclide et leurs signes ; densités des jumeaux et des progressions ; primorielles N_k ± 1 jusqu'à 2 000 | `make analyses` |
| `controle.py` | 214 contrôles indépendants | `python3 controle.py` |

## 54_trois_ponts — parties 4 à 6, encart VI : trois ponts

Théorème P (la marche p² tombe en colonne 1 si et seulement si la colonne de p est d'Euclide ; colonnes de marches × colonnes d'Euclide = colonnes vivantes ; la roue 24 est la plus grande où Euclide suffit partout), théorème Q (le crible des gardiens de Mersenne : premier et dernier gardien dans la même colonne du crible 8ℓ, Euler, Gauss, chaînes de Cunningham) et théorème R (la montée de Collatz : M_ℓ mené sur la répunit ternaire, que le partenaire de Sophie Germain divise toujours). Détail, durées et résultats dans `54_trois_ponts/LISEZMOI.md` ; `make calcul` puis `make controle` dans le dossier.

| Programme | Ce qu'il calcule | Usage |
|---|---|---|
| `calcul.py` | colonnes d'Euclide et de marches des roues 6 à 30 030 ; gardiens de M_ℓ pour ℓ < 128 ; Euler, Gauss et chaînes jusqu'à 10⁷ (28 090 et 17 670 premières cases) ; montées, répunits et partenaires de Sophie Germain jusqu'à 10⁷ | `python3 calcul.py > resultats/calcul.txt` |
| `controle.py` | 1 303 contrôles indépendants | `python3 controle.py` |

## 55_mesure_exacte_et_loi_j — parties 4 et 9, encart VII : la mesure exacte d'une poussière, et la loi J démontrée en partie

Théorème S (la poussière d'une famille d'ordre m a, pour la jauge r · (ln ln 1/r)^m, la mesure de Hausdorff exacte e^(−mγ) 𝔖_F : e^(−γ) = 0,561459 pour les premiers, 0,416215 pour les jumeaux ; la même valeur, dans l'espace des suites de restes, est due à J. H. Cona, prépublication Zenodo du 30 novembre 2026) et théorème T (la loi J est démontrée pour une forme, pour presque toutes les paires mais aucune désignée, et en moyenne ; plafonnée, jamais minorée). Détail, durées et résultats dans `55_mesure_exacte_et_loi_j/LISEZMOI.md` ; `make calcul` puis `make controle` dans le dossier (`make paires` pour refaire le crible).

| Programme | Ce qu'il calcule | Usage |
|---|---|---|
| `paires.c` | paires (p, p + h) pour les 500 écarts pairs h ≤ 1 000 jusqu'à 10⁹ et 10¹⁰ (27 412 679 jumeaux sous 10¹⁰), π(X) et colonnes du MS-30 | `./paires 1e10 1e9 1000` |
| `calcul.py` | constantes et mesures exactes de neuf familles, poids de jauge jusqu'au gardien 99 999 989, prévisions de la loi J, moyennes de Gallagher et somme pondérée de Montgomery et Soundararajan | `python3 calcul.py resultats/paires_1e10.txt > resultats/calcul.txt` |
| `controle.py` | 668 contrôles indépendants, dont un second crible jusqu'à 10⁹ | `python3 controle.py` |

## 56_loi_j_dans_fq — parties 9 et 11, encart VIII : la poussière de F_q[T], la loi J paire par paire, la parité lue par le corps des constantes

Théorème U (dans F_q[T], la poussière d'une famille d'ordre m mesure e^(−mγ) 𝔖_F(q) dans la jauge en base q ; celle des irréductibles mesure e^(−γ) pour tout q, par la formule de Mertens de Rosen), théorème V (la loi J y est démontrée pour une forme, par Weil, et pour chaque paire quand q > 685 090 p², par Sawin et Shusterman ; les corps mesurés, q ≤ 13, sont sous ce seuil et suivent la loi à 0,12 % près) et théorème W (Pellet : μ(f) = (−1)^n χ(disc f) ; le terme constant est une seconde variable où la parité est un caractère ; Chowla démontré dans F_q[T], ouvert dans ℤ). Détail, durées et résultats dans `56_loi_j_dans_fq/LISEZMOI.md` ; `make calcul` puis `make controle` dans le dossier (`make crible` et `make mobius_1e10` pour refaire les comptes).

| Programme | Ce qu'il calcule | Usage |
|---|---|---|
| `fq.c` | crible complet des polynômes unitaires de degré n sur F_q : π_q(n), μ, Chowla, paires (f, f + h), contrôle de Pellet ; 1 276 731 paires (f, f + 1) au degré 19 de F₃[T] | `./fq 3 19` |
| `mobius.c` | Möbius des entiers jusqu'à 10¹⁰ : M(10¹⁰) = −33 722 et Σ μ(n)μ(n + 1) = −39 942 | `./mobius 1e10` |
| `calcul.py` | séries singulières de F_q[T], poids de jauge, rapports compté/prévu, seuils de Sawin et Shusterman, exemple du terme constant | `python3 calcul.py > resultats/calcul.txt` |
| `controle.py` | 777 contrôles indépendants, dont des recomptes exhaustifs par sympy | `python3 controle.py` |

## 57_galois_et_godel — parties 4, 7, 9 et 11, encart IX : Galois et Gödel dans les cribles MS

Théorème X (Galois : les colonnes du MS-N sont le groupe de Galois de ℚ(ζ_N) ; les rayons sont les symétries de ℚ(√−3) ; l'escalier est une tour de corps et la poussière un groupe profini homéomorphe à l'ensemble de Cantor ; colonnes d'Euclide = ordre 2, marches = carrés ; une roue lit une loi de décomposition si et seulement si elle est abélienne, ce que ni x³ − 2 ni la loi x² + 27y² des gardiens de Mersenne ne sont), théorème Y (Galois dans F_q[T] : fantômes de la marche de Hasse = entiers qui ne sont l'ordre d'aucun corps, Frobenius et formule exacte de Gauss, parité = signature, verrou = équation c^q = c) et théorème Z (Gödel : la roue comme codage, addition et multiplication, complétude et contre-modèles de Selberg, verrous finis, taille des poussières, énoncés Π₁ et Π₂ de l'article, machines de Conway). Les théorèmes sont classiques ; ce qui est ajouté est la lecture et les calculs. Détail, durées et résultats dans `57_galois_et_godel/LISEZMOI.md` ; `make calcul` puis `make controle` dans le dossier.

| Programme | Ce qu'il calcule | Usage |
|---|---|---|
| `kw.c` | racines de x² + 1, x² + x + 41, x³ − 2, x³ − x − 1 modulo chaque premier p < 10⁷, et les roues de largeur ≤ 1 000 qui lisent ces lois : les multiples de 4, ceux de 163, aucune, aucune | `./kw 10000000 1000` |
| `selberg.c` | les deux mondes 1 + λ et 1 − λ jusqu'à 10⁸ : mêmes poids pour les multiples de d à 0,34 % près (d ≤ 1 000), poids 0 et 11 522 910 pour les premiers | `./selberg 100000000 1000` |
| `calcul.py` | groupes des colonnes, Eisenstein, gardiens 6ℓ + 1, fantômes des 71 marches jumelles, Frobenius dans F₉, Gauss, Legendre, ψ, codage de Gödel, PRIMEGAME | `python3 calcul.py` |
| `controle.py` | 5 864 contrôles indépendants | `python3 controle.py` |

## 58_reproductibilite — les preuves assistées par ordinateur de l'article (dossier technique, 4.C.153)

Pour chaque énoncé qui repose sur un calcul : sources, commande, durée, sorties de référence, environnement exact
(`ENVIRONNEMENT.txt` : Ubuntu 24.04.5, g++ 13.3.0, MPFR 4.2.1, GMP 6.3.0, Python 3.13.18, numpy 2.5.3, scipy 1.18.1,
mpmath 1.3.0) et sommes SHA-256 de tous les fichiers (`SHA256SUMS.txt`, vérifiables par `sha256sum -c SHA256SUMS.txt`).
Détail dans `58_reproductibilite/README.md`.

| Dossier | Énoncé | Usage | Durée | Résultat |
|---|---|---|---|---|
| `theoremes_6/` | théorèmes 6 (MS-6) et 6′ (MS-30) : un P₃ dans chaque rayon, puis dans chaque colonne | `./reproduire.sh` (compile avec `g++ -O2 -ffp-contract=off`, relance les 18 certificats, compare à `sorties/`) | 13 min sur 2 cœurs | 0 échec ; sorties identiques à l'archive |
| `peigne_cache/` | théorème du peigne caché : 0,593 ≤ m ≤ 0,710 | `python3 verifie_certificats.py` (relit les deux certificats JSON, sans programme linéaire ni FFT) | 2 s | 0,59603760 ≤ m*(1,99 ; 2) ≤ 0,678576, en rationnels exacts |
| `lemme_83_4/` | sommes A₁ à A₆ de la famille de Γ₁(3) (lemmes 83.4 et 83.19) | `gcc -O3 -o gamma13_verif gamma13_verif.c && ./gamma13_verif 5 5000 > gamma13_sums.txt && python3 gamma13_check.py` | 30 s | 666 premiers, 0 échec |
| `proposition_3/` | proposition 3 sous la forme du corollaire 151.3 (totaux de Hurwitz par classe mod 6) | `gcc -O2 -o h12 h12.c && ./h12 130000 > h12.bin && python3 prop3_verif.py 32000` | 1 min | 31 998 égalités, 0 échec |
| `proposition_75_3/` | identité exacte et majoration du reste de la proposition 75.3 | `python3 p753_verif.py` | 1 s | vérifiées à 40 chiffres |

Pour reconstruire les certificats du peigne caché à partir des programmes linéaires : `python3 run_lp199.py`
(13 min, HiGHS), puis `python3 certif_primal199.py primal_x.npy` et `python3 certif_dual199.py dual_h.npy 1 1000` (2 s en tout ; les deux JSON reconstruits sont identiques aux fichiers fournis).

## 59_peigne_au_bord_maynard_tao_poussieres — dossier technique, 4.C.154 à 4.C.156 : peigne caché au bord, poids de Maynard–Tao, poussières d'exposant ℓ

Même environnement que `58_reproductibilite` ; sommes SHA-256 de tous les fichiers dans `SHA256SUMS.txt`.
Détail dans `59_peigne_au_bord_maynard_tao_poussieres/README.md`.

| Dossier | Énoncé | Usage | Durée | Résultat |
|---|---|---|---|---|
| `peigne_bord/` | théorème 154.2 : masse maximale d'un atome de F en α = 2 quand F = δ₀ + min(\|α\|, 1) est connue sur ]−2, 2[ | `sh reproduire.sh` (vérifie les deux certificats JSON, les refait depuis les solutions flottantes et les compare octet pour octet) | 1 min | 0,65657363 ≤ m*(2) ≤ 0,6677547, en rationnels exacts |
| `maynard_tao/` | proposition 155.1 : le poids de Selberg de dimension 2 est l'optimum exact de la classe de Maynard–Tao | `python3 mt_selberg.py && python3 mt_trois.py` | 6 s | minimum égal à 1/G₂(R) à 10⁻¹⁵ près pour R ≤ 1 000 |
| `poussieres/` | théorème 156.1 : poussières de a^ℓ ≡ 1 et courses E_ℓ = π(x ; ℓ, 1) − li(θ(x))/(ℓ − 1) | `gcc -O2 -o dust_ell dust_ell.c -lm && ./dust_ell 1e10 400` | 8 min | A(x) > 0 sur [11, 10¹⁰] ; part positive de E_ℓ de 1,74 % (ℓ = 5) à 19,5 % (ℓ = 13) |

Le minorant du peigne caché vaut aussi pour A = 1,99 : il relève celui de `58_reproductibilite/peigne_cache/`
(0,59603760) à 0,65657363. Pour refaire les programmes linéaires : `python3 lp_bord_ipm.py 2.0 80 32` (13 min) et
`python3 lp_bord.py dual 2.0 40 16` (2 min), puis `certif_bord.py` (moins d'une minute).
