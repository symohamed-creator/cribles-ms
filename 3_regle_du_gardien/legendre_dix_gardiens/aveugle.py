# Test à l'aveugle des cases de A_q (prédictions écrites avant le calcul, 16 décembre, 14 h 45) :
# 97 : 1,39 ; 101 : 0,27 ; 109 : 1,04 ; 113 : 0,36   (unités L(1,psi)/q^{3/2}, roue 6q)
# Amplitude : régression de kappa sur J, sur k triplets pris à chaque extrême de J.  usage : python3 aveugle.py m k q1,q2
import sys, math
sys.path.insert(0,'/home/claude/baby/pistes5')
from runf import runf
m=int(sys.argv[1]); k=int(sys.argv[2])
pred={97:1.39,101:0.27,109:1.04,113:0.36}
for q in [int(x) for x in sys.argv[3].split(',')]:
    N=6*q
    psi=lambda a:0 if a%q==0 else (1 if pow(a%q,(q-1)//2,q)==1 else -1)
    J=lambda u,v:sum(psi(s)*psi(s+u)*psi(s+v) for s in range(q))
    P=sorted((J(u,v),u,v) for u in range(1,q) for v in range(u+1,q))
    choix=P[:k]+P[-k:]
    def crt(u):
        for c in range(0,N,6):
            if c%q==u%q: return c
    xs=[];ys=[]
    for j,u,v in choix:
        xs.append(j); ys.append(runf(N,crt(u),crt(v),N*m)[0])
    mx=sum(xs)/len(xs); my=sum(ys)/len(ys)
    A=sum((x-mx)*(y-my) for x,y in zip(xs,ys))/sum((x-mx)**2 for x in xs)
    L1=-sum(psi(a)*math.log(math.sin(math.pi*a/q)) for a in range(1,q))/math.sqrt(q); un=L1/q**1.5
    print(f"q={q} (2/q)={psi(2):+d} (3/q)={psi(3):+d} J extremes {P[0][0]},{P[-1][0]}  A={A:+.7f}  = {A/un:+.3f} u   prédit {pred.get(q)}",flush=True)
