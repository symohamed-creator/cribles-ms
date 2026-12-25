# Ordre o_p de x − 1 dans (F_p[x]/Φ_r)*, et critère de type Korselt : pour n ≡ p^i (mod r),
# (x − 1)^n = x^n − 1 modulo (p, x^r − 1)  <=>  o_p divise n − p^i.
exec(open('korselt_roue.py').read().split("random.seed(1)")[0])
def ordre(p,r):
    # ordre de x-1 modulo (p, Φ_r) : on travaille modulo x^r-1 et on compare à l'idempotent 1 - (1+x+...+x^(r-1))/r
    inv=pow(r,-1,p); one=[(-inv)%p]*r; one[0]=(one[0]+1)%p        # image de 1 dans le facteur Φ_r
    u=[0]*r; u[0]=p-1; u[1]=1; u=mul(u,one,r,p)
    d=next(k for k in range(1,r) if pow(p,k,r)==1)
    N=p**d-1
    # factoriser N par divisions (petits p seulement)
    f=[]; m=N; q=2
    while q*q<=m:
        while m%q==0: f.append(q); m//=q
        q+=1
    if m>1: f.append(m)
    o=N
    for q in f:
        if o%q==0 and pw(u,o//q,r,p)==one: o//=q
    return o,d
bad=0; tot=0
for r in (5,7,13):
    print('roue',r)
    for p in [q for q in range(3,60) if isprime(q) and q!=r]:
        o,d=ordre(p,r)
        borne=2*r*(p**(d//2)-1) if d%2==0 else p**d-1
        assert borne%o==0
        if r==5 and d==4: print('   p =',p,' o_p =',o,' 10(p²−1) ÷ o_p =',borne//o)
        for n in range(3,3000,2):
            if n%r==0: continue
            i=next((k for k in range(d) if pow(p,k,r)==n%r),None)
            if i is None: continue
            tot+=1
            if passe(n,r,p)!=((n-p**i)%o==0): bad+=1
print('critère de Korselt de la roue : cas testés',tot,' désaccords',bad)
