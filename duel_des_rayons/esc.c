#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
int main(int argc,char**argv){
  long P=atol(argv[1]); long X=P*P+1;
  uint8_t*s=calloc(X/16+2,1); // bit for odd n: composite
  for(long i=3;i*i<X;i+=2) if(!(s[i>>4]&(1<<((i>>1)&7)))) for(long j=i*i;j<X;j+=2*i) s[j>>4]|=1<<((j>>1)&7);
  #define ISP(n) ((n)==2||((n)&1&&!(s[(n)>>4]&(1<<(((n)>>1)&7)))))
  int idx[210];memset(idx,-1,sizeof idx);int k=0;
  for(int a=1;a<210;a++){int g=a%2&&a%3&&a%5&&a%7; if(g) idx[a]=k++;}
  long prev=5;
  for(long q=7;q<=P;q+=2){ if(!ISP(q))continue;
    int cnt[48]={0};
    for(long n=prev*prev;n<q*q;n++) if((n&1)&&ISP(n)) cnt[idx[n%210]]++;
    printf("%ld %ld",prev,q); for(int i=0;i<48;i++)printf(" %d",cnt[i]); printf("\n");
    prev=q;}
}
