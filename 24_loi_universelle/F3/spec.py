import numpy as np, glob, re, itertools, json
def load(f):
    L=open(f).read().split('\n'); h=L[0].split(); NI=int(h[5])
    S1=np.zeros(64); S2=np.zeros((64,64))
    for l in L:
        if l.startswith('S1 '): a,b=l.split()[1:]; S1[int(a)]=float(b)
        elif l.startswith('S2 '): v=l.split(); S2[int(v[1])]=[float(x) for x in v[2:]]
    return NI,S1,S2
chars=[]
for e0,e1,e2,e3 in itertools.product(range(2),range(2),range(2),range(8)):
    v=np.zeros(64,complex)
    for c in range(64):
        a0=c%2; a1=(c//2)%2; a2=(c//4)%2; lg=c//8
        v[c]=(-1)**(e0*a0+e1*a1+e2*a2)*np.exp(2j*np.pi*e3*lg/8)
    d=e0+e1+e2+2*(e3!=0); ev=(e0+e1+e2+e3)%2==0
    chars.append((v,d,ev,(e0,e1,e2,e3)))
res={}
for f in sorted(glob.glob('o1[456]_*.txt')):
    n,hp=map(int,re.findall(r'o(\d+)_(\d+)',f)[0]); NI,S1,S2=load(f)
    mean=S1.sum()/NI
    out=[]
    for v,d,ev,e in chars:
        ES=(v@S1)/NI; ESS=(v@S2@v.conj()).real/NI
        lam=(ESS-abs(ES)**2)/mean
        out.append((d,int(ev),lam))
    res[(n,hp)]=out
# moyenne par (d, parité)
json.dump({f"{k[0]}_{k[1]}":v for k,v in res.items()},open('spec.json','w'))
for n in (14,15,16):
    print("n",n)
    for hp in range(1,11):
        g={}
        for d,ev,l in res[(n,hp)]: g.setdefault((d,ev),[]).append(l)
        s=" ".join(f"d{d}{'p' if ev else 'i'}:{np.mean(v):.3f}" for (d,ev),v in sorted(g.items()))
        print(hp,s)
