# Les cribles MS, partie 4, encart III : l'escalier fin.
# make              compile les deux programmes
# make controle     contrôles indépendants (une minute)
# make crible       crible exact jusqu'à 9·10^10 et toutes les analyses (quelques minutes)
# make verification conjecture F jusqu'à 10^18 (de l'ordre d'une heure sur deux cœurs)

CC = gcc
CFLAGS = -O3 -march=native -fopenmp -Wall -Wextra

all: premier_par_rayon tranches

premier_par_rayon: premier_par_rayon.c
	$(CC) $(CFLAGS) $< -o $@

tranches: tranches.c
	$(CC) $(CFLAGS) $< -o $@ -lm

controle: all
	python3 controle.py | tee resultats/controle.txt

crible: tranches
	./tranches 1 3e5 tranches_3e5.bin > resultats/tranches_3e5.txt
	python3 seuils.py tranches_3e5.bin resultats/seuils.json > resultats/seuils.txt
	python3 colonnes.py tranches_3e5.bin resultats/colonnes.json > resultats/colonnes.txt
	python3 loi_colonnes.py resultats/colonnes.json > resultats/loi_colonnes.txt
	python3 tiroirs.py > resultats/tiroirs.txt
	python3 oppermann.py > resultats/oppermann.txt

verification: premier_par_rayon
	./premier_par_rayon 2 1e9 > resultats/premier_par_rayon_1e9.txt

clean:
	rm -f premier_par_rayon tranches tranches_3e5.bin

.PHONY: all controle crible verification clean
