#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef unsigned long long u;
#define HS (1u<<22)
u *v; int n=0; u *H;
static inline u hh(u x){x^=x>>33;x*=0xff51afd7ed558ccdULL;x^=x>>33;return x;}
void ins(u x){u i=hh(x)&(HS-1);while(H[i])i=(i+1)&(HS-1);H[i]=x;}
int has(u x){u i=hh(x)&(HS-1);while(H[i]){if(H[i]==x)return 1;i=(i+1)&(HS-1);}return 0;}
int cmp(const void*a,const void*b){u x=*(u*)a,y=*(u*)b;return x<y?-1:x>y;}
u g(u a,u b){while(b){u t=a%b;a=b;b=t;}return a;}
int main(int c_,char**av){u L=strtoull(av[1],0,10); int np=atoi(av[2]); int P[7]={2,3,5,7,11,13,17};
 v=malloc(sizeof(u)*2000000); H=calloc(HS,sizeof(u));
 v[n++]=1; for(int k=0;k<np;k++){int m=n; for(int i=0;i<m;i++){u x=v[i]; while(x<=L/P[k]){x*=P[k]; v[n++]=x;}}}
 qsort(v,n,sizeof(u),cmp); for(int i=0;i<n;i++) ins(v[i]); fprintf(stderr,"n=%d\n",n);
 long cnt=0;
 for(int i=0;i<n;i++){u a=v[i]; for(int j=i;j<n;j++){u b=v[j]; u c=a+b; if(c>L)break; if(has(c)&&g(a,b)==1){cnt++;printf("%llu %llu %llu\n",a,b,c);}}}
 fprintf(stderr,"sol %ld\n",cnt);}
