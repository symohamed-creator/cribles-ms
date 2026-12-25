# Contrôle local de la proposition « la roue à r rayons entraîne le critère d'Euler en base r* » :
# pour p premier et n impair, si (x-1)^n = x^n - 1 dans F_p[x]/(x^r - 1), alors r*^((n-1)/2) = (n/r) modulo p, r* = (-1)^((r-1)/2) r.
def pr(B):
    s=bytearray([1])*(B+1); s[:2]=b'\0\0'
    for i in range(2,int(B**.5)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return [i for i in range(B+1) if s[i]]
tot=0
for r in [3,5,7,11,13]:
    rs=r if r%4==1 else -r; cas=moins=bad=0
    for p in pr(400):
        if p in (2,r): continue
        y=[0]*r; y[0]=1
        for n in range(1,6001):
            y=[(y[(i-1)%r]-y[i])%p for i in range(r)]          # multiplie par (x - 1)
            if n%2==0 or n%r==0: continue
            w=[0]*r; w[n%r]=1; w[0]=(w[0]-1)%p
            if y==w:
                cas+=1; leg=1 if pow(n%r,(r-1)//2,r)==1 else -1; moins+=(leg==-1)
                if pow(rs%p,(n-1)//2,p)!=leg%p: bad+=1
    print('r=%d : %d couples (n, p) où la roue passe modulo p, dont %d avec (n/r) = -1 ; %d écart'%(r,cas,moins,bad)); tot+=cas
