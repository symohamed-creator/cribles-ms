/* abc : nombre de triplets a+b=c, (a,b)=1, a<=b, c<=X, avec rad(abc) < c^lambda, pour plusieurs lambda.
   Comptes cumules aux paliers X_k. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
long g(long a,long b){while(b){long t=a%b;a=b;b=t;}return a;}
int main(int c,char**v){ long X=atol(v[1]); long *rad=malloc((X+1)*sizeof(long)); for(long i=0;i<=X;i++)rad[i]=1;
 for(long p=2;p<=X;p++) if(rad[p]==1){ for(long j=p;j<=X;j+=p) rad[j]*=p; }
 double L[5]={0.6,0.7,0.8,0.9,1.0}; long pal[6]={1000,10000,30000,100000,200000,400000}; long cnt[6][5]={{0}};
 int ip=0;
 for(long cc=3;cc<=X;cc++){ double lc=log((double)cc); double thr=exp(L[4]*lc); long rc=rad[cc]; if(rc>=thr) goto next;
   for(long a=1;2*a<=cc;a++){ double pr=(double)rad[a]*rc; if(pr>=thr) continue; long b=cc-a; double r3=pr*rad[b]; if(r3>=thr) continue; if(g(a,cc)!=1) continue;
     double q=log(r3)/lc; for(int k=0;k<5;k++) if(q<L[k]) for(int t=0;t<6;t++) if(cc<=pal[t]) cnt[t][k]++; }
  next:;
 }
 printf("   X      ");for(int k=0;k<5;k++)printf(" rad<c^%.1f",L[k]);printf("\n");
 for(int t=0;t<6;t++){ if(pal[t]>X)break; printf("%8ld ",pal[t]); for(int k=0;k<5;k++)printf(" %10ld",cnt[t][k]); printf("\n");}
 for(int k=0;k<5;k++){ int t1=0,t2=0; for(int t=0;t<6;t++) if(pal[t]<=X) t2=t; t1=t2-2; if(t1<0)t1=0;
   printf(" lambda=%.1f : exposant mesure %.3f (entre X=%ld et %ld) ; borne des ancres 2 lambda/3 = %.3f\n",L[k],log((double)cnt[t2][k]/cnt[t1][k])/log((double)pal[t2]/pal[t1]),pal[t1],pal[t2],2*L[k]/3);}
}
