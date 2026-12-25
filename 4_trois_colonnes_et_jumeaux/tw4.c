/* Jumeaux entre colonnes : G_c(H) = (1/H) Σ_{0<|h|<H, h≡c (N)} (H−|h|)(R(h) − 1),
   R(h) = ∏_{p∤N} r_p(h), r_p = (1 − ν_p/p)/(1 − 2/p)², ν_p = #{0, 2, h, h+2} mod p  (séries de Hardy–Littlewood privées des gardiens).
   Décomposition exacte : r_p(h) = 1 + β_p (2·[p|h] + [p|h−2] + [p|h+2] − 4/p),  β_p = p/(p − 2)².
   usage : tw N c Hmax  → G_c(H) pour H = 10^3 … Hmax (puissances de 10^{1/2}) */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
int main(int ac,char**av){ long N=atol(av[1]),c=atol(av[2]),HM=atol(av[3]); long L=HM+4;
  int *spf=calloc(L+1,sizeof(int)); for(long i=2;i<=L;i++) if(!spf[i]) for(long j=i;j<=L;j+=i) if(!spf[j]) spf[j]=i;
  long double lc=0; for(long p=2;p<=L;p++){ if(spf[p]!=p) continue; if(N%p==0) continue; lc+=log1pl(-4.0L/p)-2*log1pl(-2.0L/p); }
  /* reste p > L : log r_p ≈ −4/p² − 16/p³ ; Σ_{p>L} 1/p² ≈ 1/(L ln L) (1 − 1/ln L) */
  { long double lL=logl((long double)L); lc+= -4.0L/(L*lL)*(1-1/lL); }
  long double C=expl(lc);
  long double lm=0; for(long p=2;p<=L;p++){ if(spf[p]!=p||N%p==0) continue; lm+=log1pl(2.0L/((long double)p*(p-4))); }
  { long double lL=logl((long double)L); lm+= 2.0L/(L*lL)*(1-1/lL); }
  long double mA=expl(lm); long double U0=0,U1=0; /* produit des r_p génériques */
  long double S0=0,S1=0; int kq=12; long Hn=(long)(pow(10,kq/4.0)/N)*N; while(Hn<N){ kq++; Hn=(long)(pow(10,kq/4.0)/N)*N; }
  /* on cumule Σ (R−1) et Σ |h|(R−1) sur h>0, h ≡ ±c (N) */
  for(long x=1;x<HM;x++){ if(x==Hn){ double H=Hn; printf("%.0f %.6Lf %.6Lf\n",H,(H*S0-S1)/H,(H*U0-U1)/H); kq++; Hn=(long)(pow(10,kq/4.0)/N)*N; } long r=x%N; if(r!=c%N && r!=(N-c%N)%N) continue; int mult=(r==c%N)+(r==(N-c%N)%N);
    long double R=C; long v[3]={x,x-2,x+2}; int w[3]={2,1,1};
    /* facteurs : p | x, x−2, x+2, p ∤ N */
    long ps[64]; int np=0;
    for(int t=0;t<3;t++){ long y=v[t]; if(y<=0) continue; while(y>1){ long p=spf[y]; while(y%p==0) y/=p; if(N%p==0) continue; int d=0; for(int i=0;i<np;i++) if(ps[i]==p) d=1; if(!d) ps[np++]=p; } }
    for(int i=0;i<np;i++){ long p=ps[i]; double nu=4; if(x%p==0) nu=2; else if((x-2)%p==0||(x+2)%p==0) nu=3; R*= (1-nu/p)/(1-4.0/p); }
    S0+=mult*(R-1); S1+=mult*x*(R-1);
    { long double A=1; long y=x; while(y>1){ long p=spf[y]; while(y%p==0) y/=p; if(N%p) A*=(1-2.0L/p)/(1-4.0L/p); }
      long double u=C*(A-mA); U0+=mult*u; U1+=mult*x*u; }
    }
  return 0; }
