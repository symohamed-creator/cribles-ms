#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
int main(){ uint64_t N=1000000000ULL; uint8_t*c=calloc(N/16+1,1);
 #define GET(n) (c[(n)>>4]>>(((n)>>1)&7)&1)
 for(uint64_t p=3;p*p<=N;p+=2) if(!GET(p)) for(uint64_t m=p*p;m<=N;m+=2*p) c[m>>4]|=1<<((m>>1)&7);
 // premiers jusqu'a 31623
 int pr[4000],np=0; for(uint64_t p=2;p<=31623;p++){ if(p==2||(p&1&&!GET(p))) pr[np++]=p; }
 // compte dans chaque marche ]p^2, q^2[
 FILE*f=fopen("marches.txt","w");
 for(int i=0;i+1<np;i++){ uint64_t a=(uint64_t)pr[i]*pr[i], b=(uint64_t)pr[i+1]*pr[i+1]; if(b>N)break;
   long k=0; for(uint64_t n=a+1;n<b;n++){ if(n==2){k++;continue;} if(n&1 && !GET(n)) k++; }
   fprintf(f,"%d %d %ld\n",pr[i],pr[i+1],k); }
 fclose(f); }
