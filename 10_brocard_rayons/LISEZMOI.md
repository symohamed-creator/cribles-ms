# Brocard sur les deux rayons (partie 4)
- br2.c : vérifie « deux premiers sur 6k+1 et deux sur 6k-1 » dans chaque marche p² → q², p < 10⁸ (Miller–Rabin déterministe). gcc -O3 br2.c -o br2 -lm ; sortie : br2_1e8.txt
- comptes.c : compte chaque rayon de chaque marche jusqu'à 10¹⁰, écarts records par rayon ; écrit marches.txt (p q c+ c- attendu)
- jrayon.c : plus long désert d'un rayon sur une période du MS-(2·3⋯p), p ≤ 29
- files.c : plus longue suite de faux amis consécutifs sur un rayon dans une marche
- figD.py : figure « le rayon le plus pauvre de chaque marche » (lit marches.txt)
- cert.c : roue ancrée au carré, énumération complète des restes quadratiques (p ≤ 41)
- cert2.c : même certificat par séparation et évaluation, rayon par rayon ; ./cert2 150 (garantie ≥ 2 jusqu'à p = 107, échec à 137)
- bil.c, norme.c, anneau.c, figE.py : la marche vue par ses faux amis (tranche bilinéaire), dans le plan d'Eisenstein (normes, anneaux réduits)
- ecarts_rayons.c : écarts records sur chaque rayon jusqu'à Y (crible segmenté) ; ./gaps Y [k0]. Résultat jusqu'à 10¹² : 1 068 sur chaque rayon (ecarts_rayons_1e12.txt ; la frontière 5·10¹¹ vérifiée à part, écarts 522 et 366)
