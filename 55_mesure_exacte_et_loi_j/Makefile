# Les cribles MS, encart VII (parties 4 et 9) : la mesure exacte d'une poussière, et la loi J démontrée en partie.
# make paires        paires (p, p + h), h pair <= 1 000, jusqu'à 10^9 et 10^10 (45 s sur 2 cœurs ; 650 Mo)
# make calcul        mesures exactes, poids de jauge, prévisions, Gallagher (une quinzaine de secondes ; 1 Go)
# make controle      contrôles indépendants (une demi-minute ; 1,5 Go)

paires: paires.c
	gcc -O3 -march=native -fopenmp paires.c -o paires -lm
	./paires 1e9 1e8 1000 > resultats/paires_1e9.txt
	./paires 1e10 1e9 1000 > resultats/paires_1e10.txt

calcul:
	python3 calcul.py resultats/paires_1e10.txt > resultats/calcul.txt

controle:
	python3 controle.py | tee resultats/controle.txt

.PHONY: calcul controle
