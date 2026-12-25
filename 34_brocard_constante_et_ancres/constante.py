# Borne explicite F(X) <= C(X) ln^2 X sous Riemann pour zeta et L(s,(./3)).
# Fenetres proportionnelles [v, v+eta] en v = ln x, eta = c/sqrt(X) ; majorant de Beurling-Selberg en v
# (support de Fourier |t| <= D) ; decompte explicite des zeros (Trudgian 2014 ; Bennett-Martin-O'Bryant-Rechnitzer 2021).
import numpy as np
from math import log, pi, sqrt
def R_zeta(T):  # |N(T) - T/2pi log(T/2pi e) - 7/8| <= R  (Trudgian 2014)
    T=np.maximum(T,np.e); return 0.111*np.log(T)+0.275*np.log(np.log(T))+2.450+0.2/np.e
def E_L(T,q=3):  # |N(T,chi) - (T/pi log(qT/2pi e) - chi(-1)/4)| <= E   (deux signes)
    l=np.log(q*(T+2)/(2*pi)); return 0.22737*l+2*np.log(1+l)-0.5
def Wz(T): T=np.maximum(T,2*pi*np.e); return T/(2*pi)*np.log(T/(2*pi*np.e))
def WL(T,q=3): T=np.maximum(T,2*pi*np.e/q); return T/pi*np.log(q*T/(2*pi*np.e))
def xlogdiff(t,D):  # (t+D)ln(t+D)-(t-D)ln(t-D), stable, t>D
    return 2*D*np.log(t)+(t+D)*np.log1p(D/t)-(t-D)*np.log1p(-D/t)
def nbar(t,D,kind):
    t=np.maximum(t,2*D)
    if kind=='z': return (xlogdiff(t,D)-2*D*np.log(2*pi*np.e))/(2*pi)+2*R_zeta(t+D)
    return (xlogdiff(t,D)+2*D*np.log(3/(2*pi*np.e)))/pi/2+E_L(t+D)
def nbar_old(t,D,kind):  # nb max de zeros gamma' avec |gamma'-gamma| < D, gamma ~ t>0 (un seul signe)
    if kind=='z': return Wz(t+D)-Wz(np.maximum(t-D,0))+2*R_zeta(t+D)
    return (WL(t+D)-WL(np.maximum(t-D,0)))/2+E_L(t+D)   # chi reel : zeros symetriques, on divise par 2
def dens(t,kind):    # densite de N (un signe pour zeta ; deux signes pour L, d'ou le facteur)
    return np.log(t/(2*pi))/(2*pi) if kind=='z' else np.log(3*t/(2*pi))/pi
def S(eta,D,kind):
    # sum over zeros (both signs) of sinc^2(gamma eta/2) * n(gamma) , upper bound (main + Stieltjes error)
    t0=14.0 if kind=='z' else 8.0
    u0=t0*eta/2
    # integrate over u with t = 2u/eta ; grid per half period
    us=np.concatenate([np.linspace(u0,np.pi*0.5,400)]+[np.linspace(np.pi*(k-0.5),np.pi*(k+0.5),60)[1:] for k in range(1,4000)])
    ts=2*us/eta
    sinc2=(np.sin(us)/us)**2
    nb=nbar(ts,D,kind); de=dens(ts,kind)
    g=sinc2*nb
    main=np.trapezoid(g*de*2/eta,us)
    # Stieltjes error : |int g dRem| <= sup|Rem|*(TV of g) ; Rem <= R or E at height t
    Rem=R_zeta(ts) if kind=='z' else E_L(ts)
    err=np.sum(np.abs(np.diff(g))*Rem[1:])+g[0]*Rem[0]
    U=us[-1]; tail=nb[-1]*de[-1]*(2/eta)*(1/U)*1.2   # sin^2<=1 majoration, croissance log absorbee par 1.2
    tot=main+err+tail
    if kind=='z': tot*=2   # gamma et -gamma
    return tot, err/main
def bound(X):
    L=log(2)+1e-6
    best=None
    for c in np.linspace(0.30,0.70,9):
        eta=c/sqrt(X); per=(1/(1+3*X**-0.24)-c)/sqrt(X)
        tot=0
        for kind in ('z','L'):
            bb=min(((L+2*pi/D)*S(eta,D,kind)[0],D) for D in np.linspace(0.6,4,18))
            tot+=bb[0]
        F=(2/X)*tot*np.exp(eta/2)/per*1.001
        if best is None or F<best[0]: best=(F,c)
    return best
for X in (1e16,1e20,1e30,1e50,1e100):
    F,c=bound(X); print("X=%.0e  F<= %.4g  = %.2f ln^2 X   (c=%.2f, ln X=%.1f, F/lnX=%.1f)"%(X,F,F/log(X)**2,c,log(X),F/log(X)))
