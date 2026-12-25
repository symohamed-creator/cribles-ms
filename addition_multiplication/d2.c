#include <stdio.h>
#include <stdlib.h>
typedef unsigned long long u;
u v[400000]; int n=0;
int cmp(const void*a,const void*b){u x=*(u*)a,y=*(u*)b;return x<y?-1:x>y;}
u g(u a,u b){while(b){u t=a%b;a=b;b=t;}return a;}
int has(u x){int lo=0,hi=n-1;while(lo<=hi){int m=(lo+hi)/2;if(v[m]==x)return 1;if(v[m]<x)lo=m+1;else hi=m-1;}return 0;}
int main(){u L=1000000000000000000ULL; int P[4]={2,3,5,7};
 v[n++]=1; for(int k=0;k<4;k++){int m=n; for(int i=0;i<m;i++){u x=v[i]; while(x<=L/P[k]){x*=P[k]; v[n++]=x;}}}
 qsort(v,n,sizeof(u),cmp); fprintf(stderr,"%d\n",n); int cnt=0;
 for(int i=0;i<n;i++)for(int j=i;j<n;j++){u c=v[i]+v[j]; if(c>L||c<v[j])break; if(g(v[i],v[j])!=1)continue; if(has(c)){cnt++; printf("%llu %llu %llu\n",v[i],v[j],c);} }
 fprintf(stderr,"sol %d\n",cnt);}
