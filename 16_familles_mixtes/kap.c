// Pour (a n + b) 2^n + s, n <= NM : plus petit gardien q <= Q qui divise (terme > q), puis
// prevu = somme sur les survivants de 2 / (ln T * prod_{3<=q<=Q}(1-1/q)) ; et prevu naif = somme 2/ln T.
// Sortie aussi par tranches [10^j, 10^(j+1)).
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
int main(int c,char**v){ long a=atol(v[1]),b=atol(v[2]); int s=atoi(v[3]); long NM=atol(v[4]); long Q=atol(v[5]);
  char*dead=calloc(NM+1,1); char*sv=calloc(Q+1,1); double lprod=0;
  for(long i=2;i*i<=Q;i++) if(!sv[i]) for(long j=i*i;j<=Q;j+=i) sv[j]=1;
  for(long q=3;q<=Q;q++) if(!sv[q]){ lprod+=log(1-1.0/q); long p2=1, an=b%q;
    for(long n=1;n<=NM;n++){ p2=p2*2%q; an=(an+a)%q; if(dead[n]) continue; long t=(an*p2 + s + q)%q;
      if(t==0){ double T=log((double)(a*n+b))+n*log(2.0); if(T>log((double)q)+1e-9) dead[n]=1; } } }
  double prod=exp(lprod); double P[12]={0},Nv[12]={0}; long A[12]={0},Tt[12]={0};
  for(long n=1;n<=NM;n++){ double lT=log((double)(a*n+b))+n*log(2.0); int j=(int)floor(log10((double)n)+1e-12);
    Nv[j]+=2.0/lT; Tt[j]++; if(!dead[n]){ P[j]+=2.0/(lT*prod); A[j]++; } }
  double sp=0,sn=0; for(int j=0;j<12;j++) if(Tt[j]){ sp+=P[j]; sn+=Nv[j];
    printf("tranche 10^%d : n %ld survivants %ld (%.4f, aleatoire %.4f) prevu %.3f naif %.3f\n",j,Tt[j],A[j],(double)A[j]/Tt[j],prod,P[j],Nv[j]); }
  printf("TOTAL prevu %.2f naif %.2f\n",sp,sn);
}
