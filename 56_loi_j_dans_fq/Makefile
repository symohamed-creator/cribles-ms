# Les cribles MS, encart VIII (parties 9 et 11) : la poussière de F_q[T], la loi J paire par paire, la parité lue par le corps des constantes.
# make programmes    compile fq.c et mobius.c
# make crible        crible complet de F_q[T] : q = 3 (degrés 2 à 19), 5 (à 12), 7 (à 10), 11 et 13 (à 8) ; environ 15 minutes, 2,4 Go au degré 19
# make mobius_1e10   fonction de Möbius des entiers jusqu'à 10^10 (une minute)
# make calcul        mesures, séries singulières, rapports, terme constant (quelques secondes)
# make controle      contrôles indépendants (moins d'une minute)

programmes: fq mobius
fq: fq.c
	gcc -O3 -march=native fq.c -o fq
mobius: mobius.c
	gcc -O3 -march=native -fopenmp mobius.c -o mobius -lm

crible: fq
	./lancer.sh 3 19
	./lancer.sh 5 12
	./lancer.sh 7 10
	./lancer.sh 11 8
	./lancer.sh 13 8

mobius_1e10: mobius
	./mobius 1e10 > resultats/mobius_1e10.txt

calcul:
	python3 calcul.py > resultats/calcul.txt

controle:
	python3 controle.py | tee resultats/controle.txt

.PHONY: programmes crible mobius_1e10 calcul controle
