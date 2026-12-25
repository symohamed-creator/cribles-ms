# Les égalités de la roue (gardiens ≤ 19) lues modulo un premier extérieur q : x = a/c mod q évite 0 et 1.
import math, random, cmath
T=[tuple(map(int,l.split()[1:])) for l in open('triples8.txt')]
n=len(T)
def primes(a,b): return [p for p in range(a,b) if all(p%d for d in range(2,int(p**.5)+1))]
def stats(xs,q):
    cnt=[0]*q
    for x in xs: cnt[x]+=1
    E=len(xs)/(q-2)
    chi=sum((cnt[x]-E)**2/E for x in range(2,q))/(q-3)          # ≈ 1 si hasard
    # discrépance d'Erdős–Turán : max_h |moyenne e(hx/q)| sur h = 1..K
    K=10; et=max(abs(sum(cmath.exp(2j*math.pi*h*x/q) for x in xs))/len(xs) for h in range(1,K+1))
    return chi, et, cnt[0]+cnt[1]
random.seed(1)
print("n = %d égalités ; échelle du hasard pour Erdős–Turán : 1/√n = %.4f"%(n,1/math.sqrt(n)))
rows=[]
for q in primes(23,400):
    xs=[a*pow(c,-1,q)%q for a,b,c in T]
    chi,et,bad=stats(xs,q)
    R=[random.randrange(2,q) for _ in range(n)]
    chiR,etR,_=stats(R,q)
    rows.append((q,chi,et*math.sqrt(n),bad,chiR,etR*math.sqrt(n)))
for r in rows[:12]+rows[-4:]:
    print("q=%3d  χ²/ddl %.2f (hasard %.2f)  max|Σe(hx/q)|/√n %.2f (hasard %.2f)  classes 0,1 : %d"%(r[0],r[1],r[4],r[2],r[5],r[3]))
import statistics as st
print("moyenne sur %d premiers q de 23 à 400 : χ²/ddl %.2f (hasard %.2f) ; ET·√n %.2f (hasard %.2f) ; max ET·√n %.2f (q=%d)"%(len(rows),st.mean(r[1] for r in rows),st.mean(r[4] for r in rows),st.mean(r[2] for r in rows),st.mean(r[5] for r in rows),max(r[2] for r in rows),max(rows,key=lambda r:r[2])[0]))
