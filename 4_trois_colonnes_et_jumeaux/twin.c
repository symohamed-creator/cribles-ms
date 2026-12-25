/* J(H) = (1/H) somme sur h=c (mod N), 0<|h|<H, de (H-|h|)(r(h)-1),
   r(h) = S4(0,2,h,h+2)/S2(2)^2 prive des p | N :  C4 * prod_{p|h} a_p * prod_{p|h-2} b_p * prod_{p|h+2} b_p
   a_p=(1-2/p)/(1-4/p), b_p=(1-3/p)/(1-4/p), C4=prod_{p nmid N}(1-4/p)/(1-2/p)^2.  D = decalage du couple (2 pour les jumeaux)
   usage: twin N c C4 D H... */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
int main(int ac,char**av){ long N=atol(av[1]),c=atol(av[2]); long double C4=strtold(av[3],0); long D=atol(av[4]);
  long HM=0; for(int i=5;i<ac;i++){long h=atol(av[i]); if(h>HM)HM=h;} long L=HM+D+2;
  double *fa=malloc((L+1)*sizeof(double)),*fb=malloc((L+1)*sizeof(double)); for(long i=0;i<=L;i++)fa[i]=fb[i]=1;
  char*cp=calloc(L+1,1);
  for(long p=2;p<=L;p++) if(!cp[p]){ for(long j=2*p;j<=L;j+=p)cp[j]=1; if(N%p==0)continue; double x=1.0/p,a=(1-2*x)/(1-4*x),b=(1-3*x)/(1-4*x);
    for(long j=p;j<=L;j+=p){fa[j]*=a;fb[j]*=b;} }
  long a=((c%N)+N)%N;
  for(int i=5;i<ac;i++){ long H=atol(av[i]); long double S=0;
    for(long h=a-N*((H+a)/N+1);h<H;h+=N){ if(h<=-H||h==0)continue; long A=labs(h),B=labs(h-D),E=labs(h+D); if(B==0||E==0)continue;
      S+=(long double)(H-A)*(C4*fa[A]*fb[B]*fb[E]-1); }
    printf("H=%ld J=%.6Lf\n",H,S/H); }
}
