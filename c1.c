// LISEZMOI : constante C1 de G(s) par somme directe.
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
int main(){ int X=200000000; int *spf=calloc(X+1,4);
 for(int i=2;i<=X;i++) if(!spf[i]) for(long j=i;j<=X;j+=i) if(!spf[j]) spf[j]=i;
 const long double C2=0.66016181584686957392781211L; long double S=0;
 int marks[]={1000000,10000000,100000000,200000000},k=0;
 for(int d=1;d<=X;d++){ if(d%2==0||d%3==0) goto chk; {int m=d; long double g=1; int ok=1;
   while(m>1){int p=spf[m]; m/=p; if(m%p==0){ok=0;break;} g/=(p-2);} if(ok)S+=g;}
  chk: if(d==marks[k]){ printf("X=%d C1~%.8Lf\n",d,S-logl(d)/(4*C2)); k++; if(k==4)break;} }
}
