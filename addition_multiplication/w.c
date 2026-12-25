#include <stdio.h>
#include <stdlib.h>
#include <math.h>
int main(){int M=10000000; unsigned char*w=calloc(M+1,1),*O=calloc(M+1,1);
 for(int p=2;p<=M;p++) if(!w[p]) { for(int k=p;k<=M;k+=p) w[k]++; for(long q=p;q<=M;q*=p) for(long k=q;k<=M;k+=q) O[k]++; }
 long n=0,sw=0,h[10]={0};
 for(int k=2;k<=M;k++){ if(k%2==0||k%3==0||k%5==0) continue; if(O[k]==1) continue; n++; sw+=w[k]; h[O[k]<9?O[k]:9]++; }
 printf("faux amis %ld, omega moyen %.3f, lnln %.3f\n",n,(double)sw/n,log(log(M)));
 for(int i=2;i<10;i++) printf("Omega=%d: %.4f\n",i,(double)h[i]/n);}
