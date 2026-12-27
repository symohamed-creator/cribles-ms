# Les cribles MS, partie 4, encart IV : chaque famille a sa poussière.
# make              compile les deux programmes
# make controle     contrôles indépendants (deux minutes environ)
# make familles_1e11 crible des familles jusqu'à 10^11 (cinq minutes environ sur deux cœurs)
# make polynomes_1e8 n^2 + 1 et n^2 + n + 41 jusqu'à n = 10^8 (une à deux minutes)
# make analyses     colonnes, constantes, prévisions, exposants (Mersenne, Fermat, Sierpiński), loi de Mersenne

CC = gcc
CFLAGS = -O3 -march=native -fopenmp -Wall -Wextra

all: familles polynomes

familles: familles.c
	$(CC) $(CFLAGS) $< -o $@ -lm

polynomes: polynomes.c
	$(CC) $(CFLAGS) $< -o $@

familles_1e11: familles
	./familles 1e11 > resultats/familles_1e11.txt

polynomes_1e8: polynomes
	./polynomes 1e8 > resultats/polynomes_1e8.txt

analyses:
	python3 familles.py > resultats/familles_colonnes.txt
	python3 constantes.py > resultats/constantes.txt
	python3 previsions.py > resultats/previsions.txt
	python3 expo.py > resultats/expo.txt
	python3 mersenne.py > resultats/mersenne.txt

controle:
	python3 controle.py | tee resultats/controle.txt

clean:
	rm -f familles polynomes

.PHONY: all familles_1e11 polynomes_1e8 analyses controle clean
