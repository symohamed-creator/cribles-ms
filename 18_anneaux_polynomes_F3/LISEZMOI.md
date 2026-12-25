# 18 — Anneaux de polynômes : F₃[T] (dossier § 9.K)
ff3.c : `./ff3 n hp` énumère les unitaires de degré n, teste l'irréductibilité (Frobenius x ↦ x³ et pgcd), range les irréductibles dans les 64 classes modulo Q = T(T−1)(T−2)(T²+1), par intervalles courts de 3^hp polynômes ; sommes et produits croisés ; plus les courses modulo T, T²+1 et T³−T+1.
ana3.py : covariance ÷ moyenne, prévision Hardy–Littlewood exacte (série singulière privée des gardiens), premier ordre −deg P/((|P|−1) n), spectre par degré du conducteur. Résultats : res3.json (c15–c17 se regénèrent en quelques minutes).
race.py : L(u, χ) = 1 − 3u + 3u² pour le caractère quadratique modulo T³ − T + 1, formule explicite exacte et comparaison aux comptes (race_small.txt).
figK.py : figure p10ff3.svg.
zeros.py (§ 9.L) : les 63 fonctions L(u, χ) modulo Q, leurs zéros (simplicité, coïncidences, angles), vérification exacte de la formule explicite contre les comptes (n = 3..17), et limite de la moyenne sur le degré (5 040 degrés) : règle du gardien en moyenne sur le degré, − Λ(m)/Φ(m) + 2/Φ(Q) − [u ∈ F_q^×]/(q − 1). Nécessite p1..p12.txt (./ff3 n 0) et c13..c17.txt.
