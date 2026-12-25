#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define MAXD 13
int P3[MAXD+2];
static void dec(int c,int*d,int*n){int i=0;while(c){d[i++]=c%3;c/=3;}*n=i;}
static int enc(int*d,int n){int c=0;for(int i=n-1;i>=0;i--)c=c*3+d[i];return c;}
int main(){
  P3[0]=1;for(int i=1;i<=MAXD+1;i++)P3[i]=P3[i-1]*3;
  int N=P3[MAXD+1];
  unsigned char*comp=calloc(N,1);
  int a[20],b[20],r[40],na,nb;
  for(int d=1;d<=MAXD/2;d++){
    for(int f=P3[d];f<2*P3[d];f++){ /* monic deg d: leading digit 1 */
      if(comp[f])continue;
      dec(f,a,&na);
      for(int e=d;e<=MAXD-d;e++)for(int g=P3[e];g<2*P3[e];g++){
        dec(g,b,&nb);memset(r,0,sizeof(r));
        for(int i=0;i<na;i++)if(a[i])for(int j=0;j<nb;j++)r[i+j]+=a[i]*b[j];
        for(int i=0;i<na+nb-1;i++)r[i]%=3;
        comp[enc(r,na+nb-1)]=1;
      }
    }
  }
  FILE*o=fopen("comp3.bin","wb");fwrite(comp,1,N,o);fclose(o);
  return 0;
}
