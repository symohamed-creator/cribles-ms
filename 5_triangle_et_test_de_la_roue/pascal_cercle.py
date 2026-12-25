# -*- coding: utf-8 -*-
"""Le triangle et le cercle (lemmes 7.13.1 a 7.13.5). Usage : python3 pascal_cercle.py"""
from math import comb, cos, pi
print("7.13.1  replier la ligne n sur r rayons = evaluer (1+x)^n aux racines r-iemes")
bad=0
for r in (3,5,6,7,12,24,30):
    for n in (7,10,17,24,31):
        for j in range(r):
            d=sum(comb(n,k) for k in range(n+1) if k%r==j)
            ram=(2**n/r)*sum(cos(pi*t/r)**n*cos(pi*t*(n-2*j)/r) for t in range(r))
            if abs(d-ram)>1e-6*max(1,d): bad+=1
print("        contre-exemples :",bad)
print("        n=10, r=3 :",[sum(comb(10,k) for k in range(11) if k%3==j) for j in range(3)],
      "  part egale 2^10/3 = %.2f"%(1024/3))

print("\n7.13.2  les parts s'egalisent comme cos^n(pi/r)")
for r in (3,5,7):
    print("        r=%d :"%r,end="")
    for n in (10,20,40,80):
        S=[sum(comb(n,k) for k in range(n+1) if k%r==j) for j in range(r)]
        print("  n=%2d  %.2e"%(n,(max(S)-min(S))/(2**n/r)),end="")
    print("   (taux cos^n(pi/r) = %.2e a n=80)"%(cos(pi/r)**80))

print("\n7.13.3  le Frobenius j -> 2j a pour orbite le cycle du 2 modulo la partie impaire")
def cyc(m):
    x=1
    for k in range(1,1000):
        x=x*2%m
        if x==1: return k
for r in (5,7,9,11,13,15,24,30):
    o=r
    while o%2==0: o//=2
    j=1; L=0
    while True:
        j=j*2%o; L+=1
        if j==1: break
    print("        r=%2d : orbite %2d   cycle du 2 mod %2d = %2d"%(r,L,o,cyc(o)))

print("\n7.13.4  le nombre parfait est la case C(2^p, 2)")
for p in (2,3,5,7,13):
    c=comb(1<<p,2); N=(1<<(p-1))*((1<<p)-1); v=0; t=c
    while t%2==0: t//=2; v+=1
    print("        p=%2d : C(2^%d,2) = %-10d  parfait = %-10d %s  v2 = %d (= p-1)"%(p,p,c,N,"ok" if c==N else "NON",v))
    if p==5: print("              ligne 2^5 : cases impaires aux rangs",[k for k in range(33) if comb(32,k)%2])
