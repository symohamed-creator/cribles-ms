// Points du réseau d'Eisenstein dans l'anneau réduit d'un facteur de norme u :
// gamma avec p²/u < N(gamma) < q²/u. Compte exact (somme de r(m)) contre l'aire (2π/√3)(q²−p²)/u.
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
typedef unsigned long long u64;
static int chi(u64 l){ return l%3==1?1:(l%3==2?-1:0); }
int main(int argc,char**argv){
  u64 p=strtoull(argv[1],0,10); u64 q=strtoull(argv[2],0,10);
  int nu=argc-3;
  int PL=2000000; char*c=calloc(PL,1); for(int i=2;(long)i*i<PL;i++) if(!c[i]) for(int j=i*i;j<PL;j+=i) c[j]=1;
  printf("marche %llu^2 -> %llu^2\n   u      rayon    largeur   points comptés   aire   rapport\n",p,q);
  for(int t=0;t<nu;t++){ u64 u=strtoull(argv[3+t],0,10);
    double lo=(double)p*p/u, hi=(double)q*q/u; u64 a=(u64)floor(lo)+1, b=(u64)ceil(hi)-1; // m dans ]lo,hi[
    u64 n=b-a+1; u64*rem=malloc(n*8); long*rr=malloc(n*sizeof(long));
    for(u64 i=0;i<n;i++){rem[i]=a+i; rr[i]=1;}
    u64 sq=(u64)sqrt((double)b)+1;
    for(u64 l=2;l<=sq;l++){ if(c[l])continue; u64 st=(a+l-1)/l*l; for(u64 j=st;j<=b;j+=l){ u64 i=j-a; int e=0; while(rem[i]%l==0){rem[i]/=l;e++;}
        int x=chi(l); if(x==1) rr[i]*=(e+1); else if(x==-1){ if(e&1) rr[i]=0; } } }
    long tot=0; for(u64 i=0;i<n;i++){ if(rem[i]>1){ int x=chi(rem[i]); if(x==1) rr[i]*=2; else if(x==-1) rr[i]=0; } tot+=6*rr[i]; }
    double area=2*M_PI/sqrt(3.0)*((double)q*q-(double)p*p)/u;
    printf("%7llu  %8.1f  %8.4f   %10ld   %10.1f   %.3f\n",u,p/sqrt((double)u),(q-p)/sqrt((double)u),tot,area,tot/area);
    free(rem); free(rr); }
}
