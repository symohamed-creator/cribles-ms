# Du compte de colonnes ouvertes à la prévision de Bateman et Horn, pour deux familles quadratiques.
import math
def premiers(n):
    s=bytearray([1])*(n+1); s[0]=s[1]=0
    for i in range(2,int(n**.5)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return [i for i in range(n+1) if s[i]]
def isprime(m):
    if m<2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if m%q==0: return m==q
    d=m-1; s=0
    while d%2==0: d//=2; s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x=pow(a,d,m)
        if x in (1,m-1): continue
        for _ in range(s-1):
            x=x*x%m
            if x==m-1: break
        else: return False
    return True
P=premiers(200000); X=10**6
for nom,f,disc in [("n²+1",lambda n:n*n+1,-4),("n²+n+41",lambda n:n*n+n+41,-163)]:
    C=1.0
    for q in P:
        if q==2: nu=len({x for x in range(2) if f(x)%2==0})
        else:
            d=disc%q
            nu=1 if d==0 else (2 if pow(d,(q-1)//2,q)==1 else 0)
        C*=(1-nu/q)/(1-1/q)
    prevu=C*sum(1/math.log(f(n)) for n in range(2,X+1))
    compte=sum(1 for n in range(1,X+1) if isprime(f(n)))
    print(f"{nom:10s} constante {C:.4f}  comptés jusqu'à n = 10^6 : {compte}  prévus : {prevu:.0f}  rapport {compte/prevu:.4f}")
