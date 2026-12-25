/* Cas « u petit » : contribution d'un couple court (d1, d3) fixé, sommée sur TOUS les d2 (toutes échelles).
   W(H) = (1/H) Σ_{0<|h|<H, h ≡ c (N)} (H − |h|) [ 1[d1 | h] 1[d3 | h+2] B(h−2) − moyenne ],
   B(x) = Σ_{d2 | x, (d2, N d1 d3) = 1, d2 sans facteur carré} g(d2), g(p) = 1/(p − 4),
   moyenne = ∏_{p ∤ N d1 d3} (1 + 1/(p(p − 4))) / (d1 d3).   Prévu : W → 0 si (d1, d3) ≠ (1, 1). */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static int *spf;
int main(int ac,char**av){ long N=atol(av[1]),c=atol(av[2]),H=atol(av[3]); long L=H+4;
  spf=calloc(L+1,sizeof(int)); for(long i=2;i<=L;i++) if(!spf[i]) for(long j=i;j<=L;j+=i) if(!spf[j]) spf[j]=i;
  long pairs[][2]={{1,1},{7,1},{1,7},{11,1},{1,11},{7,11},{11,7},{13,1},{1,13},{77,1}}; int np=10;
  for(int t=0;t<np;t++){ long d1=pairs[t][0],d3=pairs[t][1]; long u=N*d1*d3;
    long double lm=0; for(long p=7;p<=L;p++){ if(spf[p]!=p||u%p==0) continue; lm+=log1pl(1.0L/((long double)p*(p-4))); }
    { long double lL=logl((long double)L); lm+=1.0L/(L*lL); }
    long double mean=expl(lm)/(d1*d3); long double S=0;
    double marks[]={1e5,1e6,1e7}; int mk=0;
    for(long h=-(H-1);h<H;h++){ if(h==0) continue; if(((h-c)%N+N)%N) continue;
      long double val=-mean;
      if(h%d1==0 && (h+2)%d3==0){ long y=labs(h-2); long double B=1; while(y>1){ long p=spf[y]; while(y%p==0) y/=p; if(u%p) B*=1+1.0L/(p-4); } val+=B; }
      S+=(long double)(H-labs(h))*val; }
    printf("(d1, d3) = (%ld, %ld) : W(H) = %+.6Lf\n",d1,d3,S/H); }
  return 0; }
