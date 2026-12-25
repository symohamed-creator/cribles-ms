import json, math, sys, numpy as np
from scipy.special import j0
from scipy.integrate import quad
from math import gcd
def race(q,a,b,res):
    units=[u for u in range(1,q) if gcd(u,q)==1]
    r=lambda c: sum(1 for x in units if x*x%q==c)
    rho=r(b)-r(a)
    amps=[]; V=0; Vexp=0
    for key,d in res.items():
        chi={int(k):complex(*v) for k,v in d['chi'].items()}
        D=abs(chi[a]-chi[b])
        if D<1e-12: continue
        V+=D*D*d['b']
        for g in d['zeros']:
            if g>0: 
                rj=2*D/math.sqrt(0.25+g*g); amps.append(rj); Vexp+=rj*rj/2
    # zéros négatifs de chi = positifs de conj(chi) : déjà inclus car conj(chi) est dans la liste
    Vt=max(V-Vexp,0)
    f=lambda t: math.sin(rho*t)/t*np.prod(j0(np.array(amps)*t))*math.exp(-Vt*t*t/2) if t>0 else rho
    I=quad(f,0,60,limit=800)[0]
    d_exact=0.5+I/math.pi
    from scipy.stats import norm
    return rho,V,d_exact,norm.cdf(rho/math.sqrt(V)),0.5+rho/math.sqrt(2*math.pi*V)
q=int(sys.argv[1]); res=json.load(open(f'zeros_{q}.json'))
pairs=eval(sys.argv[2])
for a,b in pairs:
    rho,V,de,dg,dfm=race(q,a,b,res)
    m=q//gcd(b-a,q)
    print(f"q={q} a={a} b={b} m={m} rho={rho} V={V:.4f} delta_LI={de:.5f} gauss={dg:.5f} FM1={dfm:.5f}")
