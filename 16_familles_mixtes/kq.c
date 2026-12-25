// survie de (a n+b)2^n+s pour n dans [N0,N1] apres crible par q<=Q, relevee a Q = 10^3..10^7 ; rapport au hasard
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
int main(int c,char**v){ long a=atol(v[1]),b=atol(v[2]); int s=atoi(v[3]); long N0=atol(v[4]),N1=atol(v[5]); long Q=atol(v[6]);
  long L=N1-N0+1; char*dead=calloc(L,1); char*sv=calloc(Q+1,1); double lp=0; long next=1000; long alive=L;
  for(long i=2;i*i<=Q;i++) if(!sv[i]) for(long j=i*i;j<=Q;j+=i) sv[j]=1;
  for(long q=3;q<=Q;q++){ if(!sv[q]){ lp+=log(1-1.0/q);
      // 2^N0 mod q, (a N0 + b) mod q
      long p2=1,e=N0,bb=2; while(e){ if(e&1) p2=p2*bb%q; bb=bb*bb%q; e>>=1; }
      long an=((a%q)*(N0%q)+b)%q;
      for(long i=0;i<L;i++){ if(!dead[i] && (an*p2+s+q)%q==0){ dead[i]=1; alive--; } p2=p2*2%q; an=(an+a)%q; } }
    if(q==next){ printf("Q=%ld survie %.5f hasard %.5f rapport %.4f\n",q,(double)alive/L,exp(lp),(double)alive/L/exp(lp)); next*=10; } }
}
