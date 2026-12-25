// Les deux rayons jusqu'à 10^8 : premiers, faux amis par type de signes, course pi(x;6,5)-pi(x;6,1)
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#define X 100000001
int main(){
  int *lp=calloc(X,sizeof(int)); // plus petit facteur premier
  for(long i=2;i<X;i++) if(!lp[i]) for(long j=i;j<X;j+=i) if(!lp[j]) lp[j]=i;
  long P[2]={0,0}, F[2]={0,0}, typ[3]={0,0,0}; // typ: ++ , -- , +-
  long sq=0;
  FILE *f=fopen("course.txt","w"); double next=10;
  for(long n=5;n<X;n++){ int r=n%6; if(r!=1&&r!=5) continue; int k=(r==1)?0:1;
    if(lp[n]==n){ P[k]++; }
    else { F[k]++; // signe du plus petit facteur
      long a=lp[n], b=n/a; int sa=(a%6==1)?1:-1, sb=(b%6==1)?1:-1;
      if(k==0){ if(sa==1&&sb==1) typ[0]++; else typ[1]++; } else typ[2]++;
      long s=(long)sqrt((double)n); if(s*s==n && lp[s]==s) sq++; }
    if(n>=next){ fprintf(f,"%ld %ld %ld\n",n,P[0],P[1]); next*=1.02; }
  }
  fclose(f);
  printf("premiers 6k+1 %ld ; 6k-1 %ld ; faux amis 6k+1 %ld (dont ++ %ld, -- %ld) ; 6k-1 %ld (+- %ld) ; carres de premiers %ld\n",P[0],P[1],F[0],typ[0],typ[1],F[1],typ[2],sq);
}
