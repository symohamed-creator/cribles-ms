# -*- coding: utf-8 -*-
"""Jumeaux et cousins : rayons, produits, marches et confinement (lemme 5.8).
   Usage : python3 jumeaux.py [borne]"""
import sys
B = int(sys.argv[1]) if len(sys.argv)>1 else 200000
s=[1]*(B+1); s[0]=s[1]=0
for i in range(2,int(B**.5)+1):
    if s[i]: s[i*i::i]=[0]*len(s[i*i::i])
P=[i for i,v in enumerate(s) if v]
tw=[p for p in P if p>3 and p+2<=B and s[p+2]]
co=[p for p in P if p>3 and p+4<=B and s[p+4]]
sx=[p for p in P if p>3 and p+6<=B and s[p+6]]
print("sous %d : %d paires de jumeaux, %d de cousins, %d d'ecart 6"%(B,len(tw),len(co),len(sx)))
print("\n(a) rayons   jumeaux p mod 6 :",sorted(set(p%6 for p in tw)),
      "  cousins :",sorted(set(p%6 for p in co)),"  ecart 6 :",sorted(set(p%6 for p in sx)))
print("(b) produits jumeaux mod 12 :",sorted(set(p*(p+2)%12 for p in tw)),
      "  cousins mod 12 :",sorted(set(p*(p+4)%12 for p in co)))
print("    p(p+2) = 36k^2-1, k=(p+1)/6  — exceptions :",
      sum(1 for p in tw if p*(p+2)!=36*((p+1)//6)**2-1))
print("(c) marche jumeaux = (p+1)/6 — exceptions :",
      sum(1 for p in tw if ((p+2)**2-p*p)%24 or ((p+2)**2-p*p)//24!=(p+1)//6))
print("    marche cousins = (p+2)/3 — exceptions :",
      sum(1 for p in co if ((p+4)**2-p*p)%24 or ((p+4)**2-p*p)//24!=(p+2)//3))
print("(d) confinement au MS-30, colonnes du petit membre :")
for h,n in ((2,'jumeaux'),(4,'cousins'),(6,'ecart 6')):
    c=sorted(set(p%30 for p in P if p>5 and p+h<=B and s[p+h]))
    print("    %-8s %d sur 8 : %s"%(n,len(c),c))

# --- lemme 5.9 : Sophie Germain dans l'escalier, et le cas serre de Brocard ---
from math import log
print("\n(e) Sophie Germain : rayon et tours entre p^2 et (2p+1)^2")
sg=[p for p in P if p>3 and 2*p+1<=B and s[2*p+1]]
print("    p mod 6 :",sorted(set(p%6 for p in sg)),"  partenaire mod 6 :",sorted(set((2*p+1)%6 for p in sg)),
      "  (%d premiers de Sophie Germain)"%len(sg))
bad=sum(1 for p in sg if ((2*p+1)**2-p*p)%24 or ((2*p+1)**2-p*p)//24 != ((p+1)//6)*(9*((p+1)//6)-1)//2)
print("    tours = k(9k-1)/2 avec k=(p+1)/6 — exceptions :",bad)
print("    exemples :",[(p,2*p+1,((2*p+1)**2-p*p)//24) for p in sg[:5]])

print("\n(f) Brocard : premiers entre carres de premiers consecutifs")
PP=[p for p in P if p*p<=B]
rows=[(a,b,sum(s[a*a:b*b]),b-a) for a,b in zip(PP,PP[1:])]
tw=[(a,b,c) for a,b,c,d in rows if d==2]
nt=[(a,b,c) for a,b,c,d in rows if d>2]
print("    minimum global :",min(c for _,_,c,_ in rows),"  (jumeaux :",min(c for _,_,c in tw),
      ", autres :",min(c for _,_,c in nt),")")
print("    cinq marches les plus pauvres :",sorted(rows,key=lambda t:t[2])[:5])
print("    marches de jumeaux, compte / (2p/ln p) : min %.3f  max %.3f"%(
      min(c/(2*a/log(a)) for a,_,c in tw), max(c/(2*a/log(a)) for a,_,c in tw)))
