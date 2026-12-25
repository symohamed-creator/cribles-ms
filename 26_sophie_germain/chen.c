#include <stdio.h>
#include <stdlib.h>
#include <math.h>
int main(){ int M=20000002; int *spf=calloc(M+1,sizeof(int));
  for(int i=2;i<=M;i++) if(!spf[i]) for(long j=i;j<=M;j+=i) if(!spf[j]) spf[j]=i;
  long pr=0,p2=0,p2both=0,tot=0;
  for(int p=5;p<=10000000;p++) if(spf[p]==p){ int n=2*p+1; double c=cbrt((double)n);
    if(spf[n]==n){pr++;continue;}
    int a=spf[n], b=n/a; if(spf[b]==b){ p2++; if(a>c) p2both++; } }
  printf("partenaires premiers %ld ; P2 %ld dont %ld à facteurs > racine cubique\n",pr,p2,p2both);
  printf("parmi premiers + P2 à grands facteurs : %.1f %% premiers, %.1f %% P2\n",100.0*pr/(pr+p2both),100.0*p2both/(pr+p2both));
  // règle des signes : p ≡ 5 mod 6, P2 : facteurs sur chaque rayon
  long ok=0,all=0; for(int p=5;p<=10000000;p++) if(spf[p]==p){int n=2*p+1; if(spf[n]!=n){int a=spf[n],b=n/a; if(spf[b]==b){ all++; if(a%6!=b%6) ok++; }}}
  printf("P2 : %ld, avec un facteur sur chaque rayon : %ld\n",all,ok);
}
