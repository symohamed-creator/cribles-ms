# 14 — Familles k·2ⁿ ± 1 (dossier technique, § 6.R)

- cover.c : recouvrements sur la roue des exposants (L = 720). `gcc -O3 -o cover cover.c -lm ; ./cover 4000000 20000000 > cov.txt`
  Sortie : signe, k, gardiens q[d, c] (q ferme n ≡ c mod d), recouvrement irredondant.
- fam.c + gmpmini.h : constante C des colonnes ouvertes (roue conjointe L = 5040, autres q < 10⁵),
  nombre prévu et nombre compté de premiers pour n ≤ N (Proth prouvé côté +, Fermat bases 3 et 5 côté −).
  `gcc -O3 -o fam fam.c -lgmp -lm ; ./fam 1 1 7999 1500 > plus.txt ; ./fam -1 1 7999 1500 > moins.txt`
  (GMP sans en-tête : gmpmini.h déclare les fonctions utilisées.)
- ana.py : bilan par décile de C (puissances parfaites exclues). figsR.py : figures r1 et r2.
- cov.txt, plus.txt, moins.txt : résultats (colonnes de plus/moins : k, C, prévus, comptés, premier n).
