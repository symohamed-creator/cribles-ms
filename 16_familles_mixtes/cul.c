// (a n + b) 2^n + s : crible par q < Q, puis premier probable (Fermat 3, 5) ; prevu = somme sur survivants de 2/(ln T * prod)
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "gmpmini.h"
int main(int c,char**v){ long a=atol(v[1]),b=atol(v[2]); int s=atoi(v[3]); long N0=atol(v[4]),NM=atol(v[5]); int Q=atoi(v[6]);
  char*dead=calloc(NM+1,1); char*sv=calloc(Q+1,1); double prod=1;
  for(int i=2;i*i<=Q;i++) if(!sv[i]) for(int j=i*i;j<=Q;j+=i) sv[j]=1;
  for(long q=3;q<=Q;q++) if(!sv[q]){ prod*=1-1.0/q; long p2=1;
    for(long n=1;n<=NM;n++){ p2=p2*2%q; long t=((a*n+b)%q*p2 + s + q)%q; if(t==0){ double T=log((double)(a*n+b))+n*log(2.0); if(T>log((double)q)+1e-9) dead[n]=1; } } }
  mpz_t T,R,A,E; mpz_init(T);mpz_init(R);mpz_init(A);mpz_init(E);
  double prev=0, prevall=0; long cnt=0;
  for(long n=N0;n<=NM;n++){ double lT=log((double)(a*n+b))+n*log(2.0);
    prevall += 2.0/lT; if(dead[n]) continue; prev+=2.0/(lT*prod);
    mpz_set_ui(T,a*n+b); mpz_mul_2exp(T,T,n); if(s>0) mpz_add_ui(T,T,1); else mpz_sub_ui(T,T,1);
    mpz_sub_ui(E,T,1); mpz_set_ui(A,3); mpz_powm(R,A,E,T); if(mpz_cmp_ui(R,1)!=0) continue;
    mpz_set_ui(A,5); mpz_powm(R,A,E,T); if(mpz_cmp_ui(R,1)!=0) continue;
    cnt++; printf("P %ld\n",n); fflush(stdout); }
  printf("RES a=%ld b=%ld s=%d n in [%ld,%ld]: comptes %ld, prevu(survivants) %.2f, prevu(C=2 naif) %.2f\n",a,b,s,N0,NM,cnt,prev,prevall);
}
