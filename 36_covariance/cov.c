#include <stdio.h>
#include <stdlib.h>
#include <math.h>
int main(int c,char**v){double X=atof(v[1]);int h=(int)sqrt(X);
 double C2=0.6601618158468696; int n=h;
 int *spf=calloc(n+1,sizeof(int));
 for(int i=2;i<=n;i++) if(!spf[i]) for(int j=i;j<=n;j+=i) if(!spf[j]) spf[j]=i;
 double S0=0,Spm=0;
 for(int d=2;d<h;d+=2){double s=2*C2;int m=d;int last=0;
  while(m>1){int p=spf[m]; if(p!=last&&p>2) s*=(p-1.0)/(p-2.0); last=p; m/=p;}
  double w=2.0*(h-d)*s; if(d%3==0) S0+=w; else Spm+=w;}
 double x=2*X, H=h;
 double I0=H*log(x)+S0+Spm-H*H; double I1=H*log(x)+S0-Spm;
 /* I1 = Sum chi1 chi1 : same class +, diff class - ; no mean */
 printf("X=%g h=%d I0/(h ln x)=%.3f I1/(h ln x)=%.3f rho=%.4f (I1-I0)/h=%.3f\n",X,h,I0/(H*log(x)),I1/(H*log(x)),(I0-I1)/(I0+I1),(I1-I0)/H);}
