# Verification directe : k -> (1-T)^(D-1) k((T+1)/(1-T)) preserve les facteurs non gardiens et multiplie le reste mod P par (1-T)^(D-1)
import random
p=3
def trim(a):
    while a and a[-1]==0: a.pop()
    return a
def mul(a,b):
    r=[0]*(len(a)+len(b)-1) if a and b else []
    for i,x in enumerate(a):
        for j,y in enumerate(b): r[i+j]=(r[i+j]+x*y)%p
    return trim(r)
def add(a,b):
    n=max(len(a),len(b)); return trim([((a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0))%p for i in range(n)])
def pw(a,e):
    r=[1]
    for _ in range(e): r=mul(r,a)
    return r
def divmod_(a,b):
    a=a[:]; q=[0]*max(1,len(a)-len(b)+1); inv=pow(b[-1],p-2,p)
    while len(a)>=len(b) and a:
        c=a[-1]*inv%p; d=len(a)-len(b); q[d]=c
        for i,y in enumerate(b): a[i+d]=(a[i+d]-c*y)%p
        trim(a)
    return trim(q),a
def gcd(a,b):
    while b: a,b=b,divmod_(a,b)[1]
    return a
def irr_factors(a):
    # facteurs irreductibles unitaires distincts de degre >=2 (brute force, petits degres)
    fs=[]; a=a[:]
    d=2
    import itertools
    while len(a)-1>=d:
        for c in itertools.product(range(p),repeat=d):
            f=list(c)+[1]
            # irreductible ?
            ok=all(divmod_(f,g)[1] for e in range(1,d//2+1) for g in [list(cc)+[1] for cc in itertools.product(range(p),repeat=e)])
            if ok and not divmod_(a,f)[1]:
                fs.append(tuple(f))
                while not divmod_(a,f)[1]: a=divmod_(a,f)[0]
        d+=1
    return sorted(fs,key=lambda f:(len(f),f))
def transform(k,D):
    # (1-T)^(D-1) * k((T+1)/(1-T)) = sum c_i (T+1)^i (1-T)^(D-1-i)
    r=[]
    for i,c in enumerate(k):
        if c: r=add(r,mul([c],mul(pw([1,1],i),pw([1,2],D-1-i))))
    return r
D=7; P=[1,0,1]
degs=lambda fs:sorted(len(f)-1 for f in fs if list(f)!=P)
random.seed(1); bad=0
for t in range(200):
    k1=trim([random.randrange(3) for _ in range(D)]); k2=trim([random.randrange(3) for _ in range(D)])
    if not k1 or not k2 or k1==k2: continue
    d=add(k2,[(-x)%3 for x in k1])
    A=[degs(irr_factors(x)) for x in (k1,k2,d,gcd(k1,k2))]
    B=[degs(irr_factors(transform(x,D))) for x in (k1,k2,d,gcd(transform(k1,D),transform(k2,D)))]
    # reste mod P : k(i) avec i^2=-1
    if A!=B: bad+=1
print('configurations testees, ecarts de structure :',bad)
