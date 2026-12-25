# Part des marches p^2 -> q^2 (p < 10^8) qu'une borne h(x) = c sqrt(x) ln x couvrirait :
# deux premiers par rayon demandent q - p > 2 c ln p. Verification exacte de la condition du lemme du produit.
import numpy as np, decimal
N=10**8
s=np.ones(N+1,bool); s[:2]=0
for i in range(2,int(N**.5)+1):
    if s[i]: s[i*i::i]=0
p=np.nonzero(s)[0]; p=p[p>=5]; d=np.diff(p); P=p[:-1].astype(float)
for c in (0.88,1,2): print("c =",c," part couverte :",round(100*(d>2*c*np.log(P)).mean(),2),"%")
D=decimal.Decimal; decimal.getcontext().prec=40
g=D(1068); Y=D(10)**12   # 4 sqrt(N)/g - (N + 4 sqrt(N))/Y > g  <=>  s^2/Y - s(4/g - 4/Y) + g < 0
A=1/Y; B=-(4/g-4/Y); r=(B*B-4*A*g).sqrt()
print("lemme du produit valable pour", ((-B-r)/(2*A))**2, "< N <", ((-B+r)/(2*A))**2)
