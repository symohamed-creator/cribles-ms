/* G(H) = somme sur h1=c1, h2=c2 (mod N), envergure<H, de (H-envergure) * S0(0,h1,h2)
   S0 = S3 - S2(h1) - S2(h2) - S2(h2-h1) + 2, series singulieres privees des p | N.
   Aussi F(H) (paires) pour c1, pour controle.  usage: trip N c1 c2 C2 C3 H1 H2 ... */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static long gcdl(long a,long b){while(b){long t=a%b;a=b;b=t;}return a;}
int main(int ac,char**av){ long N=atol(av[1]),c1=atol(av[2]),c2=atol(av[3]); double C2=atof(av[4]),C3=atof(av[5]);
 long HM=0; for(int i=6;i<ac;i++){long h=atol(av[i]); if(h>HM)HM=h;}
 double *g=malloc((HM+1)*sizeof(double)),*s=malloc((HM+1)*sizeof(double)),*e=malloc((HM+1)*sizeof(double));
 for(long i=0;i<=HM;i++){g[i]=s[i]=e[i]=1;}
 char *cp=calloc(HM+1,1);
 for(long p=2;p<=HM;p++) if(!cp[p]){ for(long j=2*p;j<=HM;j+=p)cp[j]=1; if(N%p==0)continue;
   double x=1.0/p, gg=(1-2*x)/(1-3*x), ss=(p-1.0)/(p-2.0), ee=(1-x)*(1-3*x)*(1-3*x)/((1-2*x)*(1-2*x)*(1-2*x));
   for(long j=p;j<=HM;j+=p){g[j]*=gg;s[j]*=ss;e[j]*=ee;} }
 for(int i=6;i<ac;i++){ long H=atol(av[i]); long double G=0,F=0;
   long a1=((c1%N)+N)%N, a2=((c2%N)+N)%N;
   for(long h1=a1-N*((H+a1)/N+1);h1<H;h1+=N){ if(h1<=-H||h1==0)continue; long A=labs(h1);
     F+=(long double)(H-A)*(C2*s[A]-1);
     for(long h2=a2-N*((H+a2)/N+1);h2<H;h2+=N){ if(h2<=-H||h2==0||h2==h1)continue;
       long mx=h1>h2?h1:h2; if(mx<0)mx=0; long mn=h1<h2?h1:h2; if(mn>0)mn=0; long sp=mx-mn; if(sp>=H)continue;
       long B=labs(h2),D=labs(h2-h1);
       double S3=C3*g[A]*g[B]*g[D]*e[gcdl(A,B)];
       G+=(long double)(H-sp)*(S3-C2*(s[A]+s[B]+s[D])+2); } }
   printf("H=%ld  F/H=%.6Lf  G/H=%.6Lf\n",H,F/H,G/H); }
}
