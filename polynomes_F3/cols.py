from lib3 import *
import itertools, numpy as np, cmath
COLS=[c for c in itertools.product([1,2],repeat=3)]
def colof(c,n):
    v=vals(c,n); return v
tab={}
for n in range(1,14):
    c=irr(n); v0,v1,v2=vals(c,n)
    row=[]
    for col in COLS:
        row.append(int(((v0==col[0])&(v1==col[1])&(v2==col[2])).sum()))
    tab[n]=row
    print(n, row, sum(row))
# characters
leg={1:1,2:-1}
def chi(S,col): 
    r=1
    for i in S: r*=leg[col[i]]
    return r
subsets=[S for k in range(1,4) for S in itertools.combinations(range(3),k)]
Lpol={}
for S in subsets:
    coef=[]
    for d in range(0,4):
        if d==0: coef.append(1); continue
        cs=codes(d); v=vals(cs,d)
        alive=(v[0]!=0)&(v[1]!=0)&(v[2]!=0)
        s=0
        for col in COLS:
            m=alive&(v[0]==col[0])&(v[1]==col[1])&(v[2]==col[2])
            s+=chi(S,col)*int(m.sum())
        coef.append(s)
    Lpol[S]=coef
    print('L',S,coef)
