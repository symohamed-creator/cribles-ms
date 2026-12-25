# Le pli de Lucas : modulo un gardien p de n, la ligne n du triangle est la ligne n/p étirée d'un facteur p.
# Pour n sans facteur carré : n ne divise pas C(n, j)  <=>  j = p·j' avec p premier divisant n et p ne divisant pas C(n/p, j').
# Conséquence : la plus petite case qui résiste est le plus petit facteur premier de n.
def fact(n):
    f=[]; d=2
    while d*d<=n:
        if n%d==0:
            f.append(d)
            while n%d==0: n//=d
        d+=1
    if n>1: f.append(n)
    return f
def ligne(n):
    c=1; L=[1]
    for j in range(1,n+1):
        c=c*(n-j+1)//j; L.append(c)
    return L
tot=0; cases=0
for n in range(6,1501):
    ps=fact(n)
    if len(ps)<2: continue
    m=1
    for p in ps: m*=p
    if m!=n: continue                      # sans facteur carré, composé
    L=ligne(n); res={j for j in range(1,n) if L[j]%n}
    pred=set()
    for p in ps:
        Lp=ligne(n//p)
        pred|={p*j for j in range(0,n//p+1) if Lp[j]%p and 0<p*j<n}
    assert res==pred,n
    assert min(res)==ps[0]
    tot+=1; cases+=len(res)
print("entiers composés sans facteur carré testés jusqu'à 1500 :",tot,"; cases résistantes comparées :",cases,"; aucun écart")
print("exemple n = 35 :",sorted({5*j for j in range(8) if ligne(7)[j]%5 and 0<5*j<35}|{7*j for j in range(6) if ligne(5)[j]%7 and 0<7*j<35}))
