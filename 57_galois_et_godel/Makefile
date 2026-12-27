# Les cribles MS, encart IX (parties 4, 7, 9 et 11) : Galois et Gödel dans les cribles MS.
# make programmes   compile kw.c et selberg.c
# make kw_1e7       ce qu'une roue sait lire : nu(p) de quatre polynômes pour p < 10^7, roues de largeur <= 1 000 (quelques secondes)
# make selberg_1e8  les deux mondes de Selberg 1 + lambda et 1 - lambda jusqu'à 10^8 (quelques secondes)
# make calcul       groupes des colonnes, Eisenstein, fantômes, Frobenius, Legendre, PRIMEGAME (une vingtaine de secondes)
# make controle     contrôles indépendants (une quinzaine de secondes)

programmes: kw selberg
kw: kw.c
	gcc -O3 -march=native kw.c -o kw
selberg: selberg.c
	gcc -O3 -march=native selberg.c -o selberg -lm

kw_1e7: kw
	./kw 10000000 1000 > resultats/kw_1e7.txt

selberg_1e8: selberg
	./selberg 100000000 10000 > resultats/selberg_1e8.txt
	./selberg 100000000 1000 > resultats/selberg_1e8_d1000.txt

calcul:
	python3 calcul.py

controle:
	python3 controle.py

.PHONY: programmes kw_1e7 selberg_1e8 calcul controle
