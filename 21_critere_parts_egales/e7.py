# Critere des parts egales pour x^m + y^n : verification du coefficient de Fourier en lambda = omega^{-(alpha+beta)}
import cmath, math
def primes(n):
    s=[1]*(n+1); s[0]=s[1]=0
    for i in range(2,int(n**.5)+1):
        if s[i]: s[i*i::i]=[0]*len(s[i*i::i])
    return [i for i in range(n+1) if s[i]]
def gen(q):
    for g in range(2,q):
        if all(pow(g,(q-1)//p,q)!=1 for p in set(f for f in range(2,q) if (q-1)%f==0 and all(f%k for k in range(2,int(f**.5)+1)))): return g
cases=0; zero=0; cong=0; minabs=1e9
for q in primes(400):
    if q<5: continue
    g=gen(q); ind={}; x=1
    for i in range(q-1): ind[x]=i; x=x*g%q
    for m in range(1,7):
        for n in range(m,7):
            d=math.gcd(m,q-1); e=math.gcd(n,q-1)
            if d==1 or e==1 or (d==2 and e==2): continue
            cases+=1
            pm=[0]*q; pn=[0]*q
            for x in range(q): pm[pow(x,m,q)]+=1; pn[pow(x,n,q)]+=1
            N=[sum(pm[a]*pn[(r-a)%q] for a in range(q)) for r in range(q)]
            al=(q-1)//d; be=(q-1)//e; c=al+be
            # coefficient de lambda(r) = exp(2 pi i (-c) ind r/(q-1)) dans N(r)-q
            co=sum((N[r]-q)*cmath.exp(2j*math.pi*c*ind[r]/(q-1)) for r in range(1,q))/(q-1)
            minabs=min(minabs,abs(co))
            if abs(co)<1e-6: zero+=1
            # pas constant ?
print('cas',cases,'coefficients nuls',zero,'plus petit |c|',round(minabs,4))
