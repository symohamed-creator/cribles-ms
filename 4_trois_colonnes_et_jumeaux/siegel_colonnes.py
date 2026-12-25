# Trace d'un zéro de Siegel dans les covariances du MS-30 : à m égal, les paires où χ(a)χ(b) = +1 et −1
# diffèrent-elles de la prévision ? (mesures mes30_300.json, prévision pred30_300.json, blocs de 300, 10^9 à 1,2·10^11)
import json, math
from math import gcd
M=json.load(open('mes30_300.json')); P=json.load(open('pred30_300.json'))
base={5:lambda n:{1:1,4:1,2:-1,3:-1}[n%5], -3:lambda n:{1:1,2:-1}[n%3], -4:lambda n:{1:1,3:-1}[n%4]}
chars={5:[5],-3:[-3],-4:[-4],-15:[-3,5],12:[-3,-4],-20:[-4,5],60:[-3,-4,5]}
for d,fs in chars.items():
    k=lambda n:math.prod(base[f](n) for f in fs); g={}
    for key,(y,e) in M['C'].items():
        a,b=map(int,key.split()); m=30//gcd(b-a,30); g.setdefault((m,k(a)*k(b)),[]).append((y-P['C'][key],e))
    print('d =',d,' | '.join(f"m={m} χχ={s:+d} : {sum(r for r,_ in L)/len(L):+.4f} ± {math.sqrt(sum(e*e for _,e in L))/len(L):.4f}" for (m,s),L in sorted(g.items())))
