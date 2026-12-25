// Compte exact des premiers dans les marches ]p^2,(p+g)^2[ pour les couples consecutifs (p, p+g), g=2 ou 4, a partir de P0
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
static uint32_t *pr; static int npr;
static int isp_small(uint64_t n){ if(n<2) return 0; for(int i=0;i<npr && (uint64_t)pr[i]*pr[i]<=n;i++) if(n%pr[i]==0) return n==pr[i]; return 1; }
int main(int ac,char**av){ uint64_t P0=strtoull(av[1],0,10); int want=atoi(av[2]); int G=atoi(av[3]);
 uint64_t LIM=P0*2+1000; // premiers jusqu'a ~2*P0 pour cribler
 uint8_t*s=calloc(LIM+1,1); npr=0; pr=malloc(sizeof(uint32_t)*(LIM/5+100));
 for(uint64_t i=2;i<=LIM;i++){ if(!s[i]){ pr[npr++]=i; for(uint64_t j=i*i;j<=LIM;j+=i) s[j]=1; } }
 uint8_t*seg=malloc(8*(P0+1000)+64);
 int got=0; uint64_t p=P0|1;
 while(got<want){
   if(!s[p]){ uint64_t q=p+2; while(s[q]) q+=2; // premier suivant
     if(q-p==(uint64_t)G){
       uint64_t a=p*p+1, b=q*q; uint64_t L=b-a; memset(seg,0,L);
       for(int i=0;i<npr && pr[i]<=q;i++){ uint64_t r=pr[i]; uint64_t st=((a+r-1)/r)*r; if(st<r*r) st=r*r; for(uint64_t m=st;m<b;m+=r) seg[m-a]=1; }
       long c=0; for(uint64_t i=0;i<L;i++) if(!seg[i]) c++;
       printf("%llu %llu %ld\n",(unsigned long long)p,(unsigned long long)q,c); fflush(stdout); got++; }
     p=q; } else p+=2;
 }
}
