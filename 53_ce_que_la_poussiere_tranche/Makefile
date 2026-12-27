# Les cribles MS, encart de la partie 7 : ce que la poussière tranche.
# make               compile tiroirs_chiffres
# make calcul        tiroirs de Sophie Germain et premiers sans un chiffre, jusqu'à 10^9 (une minute sur deux cœurs)
# make analyses      colonnes d'Euclide, croisements, primorielles, prévisions (une demi-minute)
# make controle      contrôles indépendants (dix secondes ; 1 Go de mémoire)

CC = gcc
CFLAGS = -O3 -march=native -fopenmp -Wall -Wextra

all: tiroirs_chiffres

tiroirs_chiffres: tiroirs_chiffres.c
	$(CC) $(CFLAGS) $< -o $@ -lm

calcul: tiroirs_chiffres
	./tiroirs_chiffres 1e9 12 > resultats/tiroirs_1e9.txt

analyses:
	python3 euclide.py > resultats/euclide.txt
	python3 croisements.py > resultats/croisements.txt
	python3 machine.py > resultats/machine.txt
	python3 analyse.py resultats/tiroirs_1e9.txt > resultats/analyse.txt

controle:
	python3 controle.py | tee resultats/controle.txt

clean:
	rm -f tiroirs_chiffres

.PHONY: all calcul analyses controle clean
