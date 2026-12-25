# Pistes ouvertes par la preuve de Riemann (décembre 2026)

- `nico.c` : marge de Nicolas c(N) sur toutes les roues MS jusqu'au gardien 10⁹, et plancher de Rosser–Schoenfeld (seule exception : le gardien 23). `gcc -O3 -o nico nico.c -lm`
- `col.c` : premier de chaque colonne, record, ligne, distribution des lignes, pour MS-6 à MS-9 699 690. `gcc -O3 -o col col.c -lm`
- `biais.c` : biais de Tchebychev au MS-30 jusqu'à 10⁹, sans poids et avec le poids 1/√p (théorème de Hayani). `gcc -O3 -o biais biais.c -lm`
- `lhalf.py` : valeurs L(1/2, χ) des caractères modulo 30 (toutes non nulles).
- `schoen.py` : marge de Schoenfeld sur les marches de l'escalier (part des marches certifiées). Utilise `nt.py`.
- `zeros.py q T` : zéros des fonctions L primitives modulo q jusqu'à la hauteur T, et b(χ) ; écrit `zeros_q.json`. `delta.py q "[(a,b),...]"` : proportion de Rubinstein–Sarnak sous LI (contrôle : δ(4;3,1) = 0,99593), loi de Gauss, et données pour le plancher de Cantelli.
- `course.c` : proportions logarithmiques mesurées des courses du MS-30 jusqu'à 10⁹. `moments.c` : moyenne et variance mesurées de la course normalisée, de 10⁴ à 10⁹.
- `cms.c` : marches de l'escalier certifiées par l'écart de Carneiro–Milinovich–Soundararajan (sous Riemann), jusqu'à 10⁸.
- `retard.c` : retard moyen des colonnes carrées du MS-210, ramené à √X/ln X.
