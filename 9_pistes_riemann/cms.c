// Marches de l'escalier certifiées par l'écart de Carneiro-Milinovich-Soundararajan sous Riemann :
// tout intervalle ]x, x + (22/25) sqrt(x) ln x] contient un premier (x >= 4).
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#define LIM 200000000ULL
static uint8_t *bs;
#define ISP(n) (!(bs[(n)>>4]&(1<<(((n)>>1)&7))))
int main(){
  bs=calloc(LIM/16+1,1);
  for(uint64_t i=3;i*i<LIM;i+=2) if(ISP(i)) for(uint64_t j=i*i;j<LIM;j+=2*i) bs[j>>4]|=1<<((j>>1)&7);
  uint64_t p=5; long tot=0,c1=0,c4=0; uint64_t bnd=1000; long twins=0, twc=0;
  for(uint64_t q=7;q<LIM;q+=2){ if(!ISP(q))continue;
    double x=(double)p*p, end=(double)q*q; int k=0;
    while(1){ double nx=x+0.88*sqrt(x)*log(x); if(nx>end)break; x=nx; k++; }
    tot++; if(k>=1)c1++; if(k>=4)c4++; if(q-p==2){twins++; if(k>=4)twc++;}
    p=q; if(p>bnd){ printf("p<%.0e : marches %ld, certifiees Legendre (>=1) %.3f, Brocard (>=4) %.3f, jumeaux certifies %ld/%ld\n",(double)bnd,tot,(double)c1/tot,(double)c4/tot,twc,twins); bnd*=10; }
  }
}
