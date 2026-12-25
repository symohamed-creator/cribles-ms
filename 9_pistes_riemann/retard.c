#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#define LIM 1000000001ULL
static uint8_t *bs;
#define ISP(n) (!(bs[(n)>>4]&(1<<(((n)>>1)&7))))
int gcd(int a,int b){while(b){int t=a%b;a=b;b=t;}return a;}
int main(){
  bs=calloc(LIM/16+1,1);
  for(uint64_t i=3;i*i<LIM;i+=2) if(ISP(i)) for(uint64_t j=i*i;j<LIM;j+=2*i) bs[j>>4]|=1<<((j>>1)&7);
  int sq[210]={0}; for(int a=1;a<210;a++) if(gcd(a,210)==1) sq[a*a%210]=1;
  long cnt[210]={0}; double S=0,S1=0,tot=0,prevl=log(1e4); double Sw=0,totw=0;
  uint64_t chk=1000000;
  for(uint64_t n=11;n<LIM;n+=2){ if(!ISP(n))continue; int r=n%210; if(gcd(r,210)!=1)continue;
    if(n>10000){ double l=log((double)n),dl=l-prevl; prevl=l;
      double s=0,ns=0; for(int a=1;a<210;a++){ if(gcd(a,210)!=1)continue; if(sq[a]) s+=cnt[a]; else ns+=cnt[a]; }
      double ret=ns/42-s/6; double nr=ret*l/sqrt((double)n); S+=nr*dl; tot+=dl;
      if(n>chk){ printf("X=%.0e retard=%.1f prevu=%.1f  moyenne log normalisee=%.4f (prevu 8/48=%.4f)\n",(double)chk,ret,8*sqrt((double)n)/(48*l),S/tot,8.0/48); chk*=10;} }
    cnt[r]++; }
  printf("fin moyenne %.4f\n",S/tot);
}
