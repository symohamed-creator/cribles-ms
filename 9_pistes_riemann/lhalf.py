# L(1/2,chi) pour les caractères modulo 30 (Hurwitz zeta, Euler-Maclaurin)
import cmath, math
def hurwitz(s,a,N=60,M=8):
    # zeta(s,a) = sum_{n<N}(n+a)^-s + (N+a)^{1-s}/(s-1) + (N+a)^-s/2 + sum B2k/(2k)! s(s+1)..(s+2k-2)(N+a)^{-s-2k+1}
    B=[1/6,-1/30,1/42,-1/30,5/66,-691/2730,7/6,-3617/510]
    S=sum((n+a)**(-s) for n in range(N)); x=N+a
    S+=x**(1-s)/(s-1)+x**(-s)/2
    fac=1; poch=s
    for k in range(1,M+1):
        # term B_{2k}/(2k)! * s(s+1)...(s+2k-2) x^{-s-2k+1}
        if k>1: poch*= (s+2*k-3)*(s+2*k-2)
        fac=math.factorial(2*k)
        S+=B[k-1]/fac*poch*x**(-s-2*k+1)
    return S
q=30
units=[a for a in range(1,q) if math.gcd(a,q)==1]
# (Z/30)* = (Z/3)* x (Z/5)*; generators: mod3: 2 ; mod5: 2
def dlog(a,p,g):
    k=0;x=1
    while x!=a%p: x=x*g%p;k+=1
    return k
chars=[]
for j3 in range(2):
  for j5 in range(4):
    chi={a: cmath.exp(2j*math.pi*(j3*dlog(a,3,2)/2+j5*dlog(a,5,2)/4)) for a in units}
    chars.append(((j3,j5),chi))
for (j,chi) in chars:
    if j==(0,0): continue
    # conductor
    cond=(3 if j[0] else 1)*(5 if j[1] else 1)
    # primitive char mod cond
    us=[a for a in range(1,cond) if math.gcd(a,cond)==1]
    def chic(a):
        # find unit mod 30 congruent to a mod cond
        for u in units:
            if u%cond==a%cond: return chi[u]
    L=sum(chic(a)*hurwitz(0.5,a/cond) for a in us)/math.sqrt(cond)
    print(j,cond,round(L.real,4),round(L.imag,4),abs(L))
