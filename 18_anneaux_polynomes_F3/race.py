import itertools, cmath, math, json
def m27(a,b):
    A=[a%3,(a//3)%3,a//9]; B=[b%3,(b//3)%3,b//9]; r=[0]*5
    for i in range(3):
        for j in range(3): r[i+j]+=A[i]*B[j]
    for d in (4,3):
        c=r[d]%3; r[d]=0; r[d-2]+=c; r[d-3]+=2*c
    return r[0]%3+3*(r[1]%3)+9*(r[2]%3)
def add(a,b): return ((a%3+b%3)%3)+3*(((a//3)%3+(b//3)%3)%3)+9*(((a//9)+(b//9))%3)
chi={0:0}
for x in range(1,27):
    p=1
    for _ in range(13): p=m27(p,x)
    chi[x]=1 if p==1 else -1
xp=[1]
for i in range(1,5): xp.append(m27(xp[-1],3))
def red(coefs):
    v=0
    for i,c in enumerate(coefs):
        for _ in range(c): v=add(v,xp[i])
    return v
c1=sum(chi[red([a,1])] for a in range(3))
c2=sum(chi[red([a,b,1])] for a in range(3) for b in range(3))
print("L(u,chi) = 1 + %d u + %d u^2"%(c1,c2))
# zeros : 1 + c1 u + c2 u^2 = (1 - a1 u)(1 - a2 u) : a1+a2=-c1, a1 a2 = c2
s=-c1; p=c2; disc=cmath.sqrt(s*s-4*p); a1=(s+disc)/2; a2=(s-disc)/2
print("valeurs propres",a1,a2,abs(a1),abs(a2),"angle/pi",cmath.phase(a1)/math.pi)
def mu(k):
    r=1;x=k;d=2
    while d*d<=x:
        if x%d==0:
            x//=d
            if x%d==0: return 0
            r=-r
        d+=1
    return -r if x>1 else r
def Ipol(d): return sum(mu(k)*3**(d//k) for k in range(1,d+1) if d%k==0)//d
# Delta(d) = sum_{deg P=d} chi(P) ; Pi0(d) = #{deg P = d, P != P3}
D={}; meas={}
for l in open('race_small.txt'):
    pass
lines=open('race_small.txt').read().split('\n')
for n,l in zip(list(range(1,18)),lines):
    w=l.split(); meas[n]=int(w[7])-int(w[8])
pred={}
for n in range(1,18):
    tot=-(a1**n+a2**n)
    for k in range(2,n+1):
        if n%k: continue
        d=n//k
        if k%2==0: tot-= d*(Ipol(d)-(1 if d==3 else 0))
        else: tot-= d*D[d]
    D[n]=round((tot/n).real)
    pred[n]=D[n]
print("n  prevu  mesure  carres(-) ")
for n in range(1,18): print(n,pred[n],meas[n])
json.dump(dict(c1=c1,c2=c2,pred=pred,meas=meas),open('race.json','w'))
