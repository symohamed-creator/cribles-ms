# Prevision sans parametre de sum d^2 sur les marches symetriques M_k (loi de Goldston-Montgomery,
# constante -gamma - ln 2pi de Montgomery-Soundararajan, conducteur 3 pour L(s,(./3))).
import math
g=0.5772156649
for X,meas in ((1e8,1.786),(1e9,2.054),(1e10,2.336),(1e11,2.594)):
    k0=math.ceil((math.sqrt(X)+1)/6); k1=math.floor((math.sqrt(2*X)+1)/6); S=0
    for k in range(k0,k1+1):
        H=12*k; x=36*k*k; e=H/2
        V=0.25*H*(2*math.log(x/H)+math.log(3)-2*g-2*math.log(2*math.pi))
        S+=4*V/e**2
    print('%.0e prevu %.3f mesure %.3f rapport %.3f'%(X,S,meas,meas/S))
