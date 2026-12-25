# -*- coding: utf-8 -*-
"""Le 6, les Mersenne, Fermat, Sophie Germain et les colonnes — toutes les verifications de la section.
   Usage : python3 parfaits.py"""
from math import log, pi, exp
EG = exp(0.5772156649015329)
def fac(n):
    f=[];d=2
    while d*d<=n:
        while n%d==0: f.append(d); n//=d
        d+=1
    if n>1: f.append(n)
    return f
def pr(n):
    s=[1]*(n+1); s[0]=s[1]=0
    for i in range(2,int(n**.5)+1):
        if s[i]: s[i*i::i]=[0]*len(s[i*i::i])
    return [i for i,v in enumerate(s) if v]

P = pr(100)
print("1. phi/N x sigma/N = prod(1-1/q^2) -> 6/pi^2 =", round(6/pi**2,6))
N=1
for q in P[:23]:
    N*=q; a=b=c=1.0
    for r in P:
        if r>q: break
        a*=(1-1/r); b*=(1+1/r); c*=(1-1/r*1/r)
    print("   MS-%-24d phi/N=%.5f sigma/N=%.5f produit=%.6f (=%.6f)"%(N,a,b,a*b,c))

print("\n2. la seule roue parfaite est le 6 (sigma/N = 2)")
N=1
for q in P[:5]:
    N*=q; b=1.0
    for r in P:
        if r>q: break
        b*=(1+1/r)
    print("   MS-%-6d sigma/N = %.5f %s"%(N,b,"PARFAIT" if abs(b-2)<1e-12 else ""))

print("\n3. diviseurs de 2^p-1 : deux colonnes du crible 8p")
for p in [11,23,29,37,41,43,47,53,59]:
    f=sorted(set(fac((1<<p)-1))); m=8*p
    att = [1, 1+(2*p if p%4==3 else 6*p)]
    print("   p=%2d  occupees %-12s  prevues %-12s  %s"%(p,sorted(set(d%m for d in f)),sorted(att),
          "ok" if set(d%m for d in f) <= set(att) else "NON"))

print("\n4. colonne de 2^p-1 dans le MS-30, et du parfait")
for p in [3,5,7,13,17,19,31,61,89,107,127]:
    M=(1<<p)-1; N=(1<<(p-1))*M
    print("   p=%3d (mod 4 = %d)  M mod 30 = %2d   parfait mod 30 = %2d"%(p,p%4,M%30,N%30))

print("\n5. le parfait est le triangulaire de son Mersenne")
for p in [2,3,5,7,13,17]:
    M=(1<<p)-1; N=(1<<(p-1))*M
    print("   p=%2d  N=%-12d  M(M+1)/2=%-12d %s   2N-M^2 = %d"%(p,N,M*(M+1)//2,
          "ok" if N==M*(M+1)//2 else "NON", 2*N-M*M))

print("\n6. densite de Lenstra, Pomerance et Wagstaff")
E=[2,3,5,7,13,17,19,31,61,89,107,127,521,607,1279,2203,2281,3217,4253,4423,9689,9941,11213]
for y in [20,130,700,2300,4500,12000]:
    print("   exposants <= %5d : %2d comptes, (e^g/ln2) ln y = %4.1f"%(y,sum(1 for p in E if p<=y),EG/log(2)*log(y)))
for d in [4,10,40,100]:
    y=d*log(10,2)/2
    print("   parfaits sous 10^%-4d : %2d connus, (e^g/ln2) ln(log2 x /2) = %4.1f"%(d,sum(1 for p in E if p<=y),EG/log(2)*log(y)))

print("\n7. la roue 24 : Mersenne en colonne 7, parfait en colonne 16")
for p in [3,5,7,13,17,19,31,61,89,107,127]:
    M=(1<<p)-1; N=(1<<(p-1))*M
    print("   p=%3d  M mod 24 = %2d   N mod 24 = %2d"%(p,M%24,N%24))

print("\n8. Fermat : 17 modulo 120, diviseurs en colonne 1 du crible 2^(k+2)")
for k in range(2,7):
    F=(1<<(1<<k))+1; f=sorted(set(fac(F)))
    print("   k=%d  F mod 120 = %3d   diviseurs mod 2^%d : %s"%(k,F%120,k+2,sorted(set(x%(1<<(k+2)) for x in f))))

print("\n9. Sophie Germain : 2p+1, premier candidat diviseur de 2^p-1")
def isp(n):
    if n<2: return False
    d=2
    while d*d<=n:
        if n%d==0: return False
        d+=1
    return True
for p in [3,11,23,29,41,53,83,89,113,131,173,179,191,233,239,251]:
    if not (isp(p) and isp(2*p+1)): continue
    q=2*p+1
    print("   p=%3d (mod 4 = %d)  q=%4d  q mod 2p = %d  q mod 8 = %d  divise : %s"
          %(p,p%4,q,q%(2*p),q%8,pow(2,p,q)==1))
MERS=[2,3,5,7,13,17,19,31,61,89,107,127,521,607,1279,2203,2281,3217,4253,4423]
print("   exposants de Mersenne premiers, p=3 mod 4, avec 2p+1 premier :",
      [p for p in MERS if p>3 and p%4==3 and isp(2*p+1)])
