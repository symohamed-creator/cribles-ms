from math import isqrt
L=200000
s=bytearray([1])*(L+1); s[0]=s[1]=0
for i in range(2,isqrt(L)+1):
    if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
P=[p for p in range(2,L+1) if s[p]]
def reps(a,b,c,definite=True):
    R=set(); B=isqrt(4*L)+3
    for x in range(-B,B+1):
        for y in range(0,B+1):
            v=a*x*x+b*x*y+c*y*y
            if definite:
                if v>L: 
                    if y> isqrt(4*L)+2: break
                    continue
            v=abs(v)
            if 0<v<=L: R.add(v)
    return R
def leg(a,p):
    return pow(a%p,(p-1)//2,p)
res={}
for q,form,defi in [(7,(1,1,2),True),(11,(1,1,3),True),(13,(1,1,-3),False),(19,(1,1,5),True)]:
    R=reps(*form,defi)
    bad=0;n=0
    for p in P:
        if p in (2,q) : continue
        split = leg(p,q)==1
        if p>2 and q in (13,): split=leg(p,13)==1
        inR=p in R
        if split!=inR: bad+=1
        n+=1
    print('gardien',q,'forme',form,'exceptions',bad,'sur',n)
# 23
R1=reps(1,1,6); R2=reps(2,1,3)
bad=0;cnt=[0,0,0]
for p in P:
    if p in (2,3,23): continue
    sp = leg(p,23)==1
    roots=sum(1 for x in range(p) if (x*x*x-x-1)%p==0) if p<5000 else None
    if p<5000:
        if sp:
            if roots==3: cnt[0]+=1; bad+= (p not in R1)
            else: cnt[1]+=1; bad+= (p not in R2) or (p in R1)
        else: bad += (p in R1) or (p in R2)
print('gardien 23: x^2+xy+6y^2 (x^3-x-1 scinde)',cnt[0],' 2x^2+xy+3y^2',cnt[1],' exceptions',bad)
print('exemples', [p for p in P if p<600 and p in R1])
