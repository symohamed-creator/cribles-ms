#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#define LIM 1000000001ULL
static uint8_t *bs;
#define ISP(n) (!(bs[(n)>>4]&(1<<(((n)>>1)&7))))
int main(){
  bs=calloc(LIM/16+1,1);
  for(uint64_t i=3;i*i<LIM;i+=2) if(ISP(i)) for(uint64_t j=i*i;j<LIM;j+=2*i) bs[j>>4]|=1<<((j>>1)&7);
  double eg=exp(0.5772156649015329);
  long double lr=logl(2.0L), th=logl(2.0L); // ln(N/phi), theta
  double cmin=1e9,cmax=-1e9; uint64_t pmin=0,pmax=0; double rsmax=0; uint64_t rsp=0; int k=1;
  uint64_t show[]={3,5,7,11,13,17,19,23,29,31,317,1000003,0};
  int si=0; uint64_t next=10;
  for(uint64_t p=3;p<LIM;p+=2){ if(!ISP(p))continue; k++;
    lr+= -log1pl(-1.0L/p); th+=logl((long double)p);
    double Nphi=expl(lr), ll=logl(th);
    double c=(Nphi-eg*ll)*sqrtl(th);
    double rs=(Nphi-eg*ll)*ll; // compare to 2.50637
    if(c<cmin){cmin=c;pmin=p;} if(c>cmax){cmax=c;pmax=p;} if(rs>rsmax){rsmax=rs;rsp=p;}
    double part=1/Nphi, haut=1/(eg*ll), bas=1/(eg*ll+2.50637/ll);
    if(p==show[si] || p>next){ printf("p=%llu k=%d part=%.5f  sous %.5f  dessus %.5f  c=%.4f\n",(unsigned long long)p,k,part,haut,bas,c); if(p==show[si])si++; else next*=10;}
  }
  printf("c min %.4f at %llu ; c max %.4f at %llu ; RS max %.4f at %llu (borne 2.50637)\n",cmin,(unsigned long long)pmin,cmax,(unsigned long long)pmax,rsmax,(unsigned long long)rsp);
  printf("limsup RH: %.4f\n",eg*(2+0.0461914179));
}
