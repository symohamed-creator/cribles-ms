// premier de chaque colonne des roues MS, et lignes
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#define LIM 600000000ULL
static uint8_t *bs;
#define ISP(n) (!(bs[(n)>>4]&(1<<(((n)>>1)&7))))
int isprime(uint64_t n){ if(n<2)return 0; if(n==2)return 1; if(!(n&1))return 0; return ISP(n);}
int gcd(long a,long b){while(b){long t=a%b;a=b;b=t;}return a;}
int main(){
  bs=calloc(LIM/16+1,1);
  for(uint64_t i=3;i*i<LIM;i+=2) if(ISP(i)) for(uint64_t j=i*i;j<LIM;j+=2*i) bs[j>>4]|=1<<((j>>1)&7);
  long Ns[]={6,30,210,2310,30030,510510,9699690}; 
  for(int t=0;t<7;t++){ long N=Ns[t]; long phi=0; long maxp=0,maxa=0; long rowhist[64]={0}; long maxrow=0;
    for(long a=1;a<N;a++){ if(gcd(a,N)!=1) continue; phi++;
      long r=0; uint64_t v=a; while(!isprime(v)){v+=N;r++; if(v>=LIM){printf("overflow\n");return 1;}}
      if((long)v>maxp){maxp=v;maxa=a;} if(r<64)rowhist[r]++; if(r>maxrow)maxrow=r; }
    double L=log(N), W=phi*L*log(phi), LLS=pow(phi*L,2);
    printf("N=%ld phi=%ld max=%ld (col %ld) row=%ld  /phi lnN lnphi=%.3f  LLS=%.3g  ratio LLS/max=%.0f\n",N,phi,maxp,maxa,maxrow,maxp/W,LLS,LLS/maxp);
    printf("  rows:"); for(int r=0;r<=maxrow&&r<64;r++) printf(" %ld",rowhist[r]); printf("\n");
  }
  return 0;}
