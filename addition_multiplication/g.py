import numpy as np, math
M=2_000_000
s=np.ones(M+1,bool); s[:2]=False
for i in range(2,int(M**.5)+1):
    if s[i]: s[i*i::i]=False
P=s.astype(float)
f=np.fft.rfft(P,2*len(P)); r=np.rint(np.fft.irfft(f*f)[:M+1]).astype(np.int64)  # ordered reps p+q=N
N=np.arange(M+1)
# ray check: count ordered pairs by ray config for N in [1e6,1e6+100]
pr=np.nonzero(s)[0]; ps=set(pr.tolist())
bad=0
for n in range(1_000_000,1_000_600,2):
    cfg=set()
    for p in pr:
        if p>n-5: break
        if p<5: continue
        q=n-p
        if q in ps and q>3: cfg.add((p%6,q%6))
    exp={0:{(1,5),(5,1)},2:{(1,1)},4:{(5,5)}}[n%6]
    if not cfg<=exp: bad+=1
print('regle des rayons, ecarts:',bad)
C2=0.6601618158468696
def S(n):
    v=2*C2; m=n
    p=3
    while m%2==0: m//=2
    d=3
    while d*d<=m:
        if m%d==0:
            v*=(d-1)/(d-2)
            while m%d==0: m//=d
        d+=2
    if m>1: v*=(m-1)/(m-2)
    return v
ev=np.arange(1_000_000,M+1,2)
li=np.array([sum(1/(math.log(t)*math.log(n-t)) for t in range(3,n-2,max(1,n//4000)))*max(1,n//4000) for n in ev[::500]])
# simpler: use N/ln^2 N scaled
base=ev/np.log(ev)**2
raw=r[ev]/base
Sv=np.array([S(int(n)) for n in ev])
R30={0:8,2:3,4:3,6:6,8:3,10:4,12:6,14:3,16:3,18:6,20:4,22:3,24:6,26:3,28:3}
c30=np.array([R30[int(n)%30]/3 for n in ev])
norm30=raw/c30; normS=raw/Sv
for name,v in [('brut',raw),('divise par colonnes MS-30',norm30),('divise par serie singuliere',normS)]:
    print(name,'moyenne',round(v.mean(),3),'ecart-type relatif',round(v.std()/v.mean(),3))
# averages by class mod 30
for k in range(0,30,2):
    sel=(ev%30==k); print(k,R30[k],round(raw[sel].mean()/raw[ev%30==2].mean(),3))
np.save('r.npy',r[:M+1])
