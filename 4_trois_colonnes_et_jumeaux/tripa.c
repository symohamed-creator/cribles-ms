/* Prevision exacte a H fini pour des blocs alignes sur les tours (H = M*N) :
   poids = M - envergure des indices de tour.  usage: tripa N d1 d2 C2 C3 M   (0<d1<d2<N : b-a, c-a)
   sortie : F/M (paire a,b)  G/M (triplet) ; covariance/mu/lambda = rho*F/M... voir pred */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static long gcdl(long a,long b){while(b){long t=a%b;a=b;b=t;}return a;}
int main(int ac,char**av){ long N=atol(av[1]),d1=atol(av[2]),d2=atol(av[3]); double C2=atof(av[4]),C3=atof(av[5]); long M=atol(av[6]);
 long HM=(M+1)*N; double *g=malloc((HM+1)*sizeof(double)),*s=malloc((HM+1)*sizeof(double)),*e=malloc((HM+1)*sizeof(double));
 for(long i=0;i<=HM;i++){g[i]=s[i]=e[i]=1;} char *cp=calloc(HM+1,1);
 for(long p=2;p<=HM;p++) if(!cp[p]){ for(long j=2*p;j<=HM;j+=p)cp[j]=1; if(N%p==0)continue;
   double x=1.0/p, gg=(1-2*x)/(1-3*x), ss=(p-1.0)/(p-2.0), ee=(1-x)*(1-3*x)*(1-3*x)/((1-2*x)*(1-2*x)*(1-2*x));
   for(long j=p;j<=HM;j+=p){g[j]*=gg;s[j]*=ss;e[j]*=ee;} }
 long double G=0,F=0;
 for(long u=-(M-1);u<=M-1;u++){ long h1=d1+N*u, A=labs(h1); F+=(long double)(M-labs(u))*(C2*s[A]-1);
   for(long v=-(M-1);v<=M-1;v++){ long mx=u>v?u:v; if(mx<0)mx=0; long mn=u<v?u:v; if(mn>0)mn=0; long sp=mx-mn; if(sp>=M)continue;
     long h2=d2+N*v, B=labs(h2), D=labs(h2-h1);
     double S3=C3*g[A]*g[B]*g[D]*e[gcdl(A,B)];
     G+=(long double)(M-sp)*(S3-C2*(s[A]+s[B]+s[D])+2); } }
 printf("%.8Lf %.8Lf\n",F/M,G/M); }
