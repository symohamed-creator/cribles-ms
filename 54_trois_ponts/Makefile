# Les cribles MS, encart VI (parties 4 à 6) : trois ponts.
# make calcul        marches et Euclide, gardiens de Mersenne, montée de Collatz (une dizaine de secondes)
# make controle      contrôles indépendants (une demi-minute)

calcul:
	python3 calcul.py > resultats/calcul.txt

controle:
	python3 controle.py | tee resultats/controle.txt

.PHONY: calcul controle
