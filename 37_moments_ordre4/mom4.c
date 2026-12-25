/* moments joints des deux rayons : D0 = psi(chi0) - h, D1 = psi(chi1), fenetres h = sqrt(X), x in [X,2X] */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
int main(int c,char**v){
 double X=atof(v[1]); long long Xl=(long long)X; long long h=(long long)sqrt(X); int G=8; long long s=h/G;
 long long N=(Xl)/s; long long hi=Xl+N*s+h+2;
 double *S1=calloc(N+G+2,sizeof(double)),*S5=calloc(N+G+2,sizeof(double));
 long long r=(long long)sqrt((double)hi)+2; char*b=calloc(r+1,1); int*bp=malloc(sizeof(int)*r); int nb=0;
 for(long long i=2;i<=r;i++) if(!b[i]){bp[nb++]=i; for(long long j=i*i;j<=r;j+=i)b[j]=1;}
 long long SEG=1<<22; char*seg=malloc(SEG);
 double a1=0,a5=0; long long k=0; /* grid point k at X + k*s */
 for(long long lo=Xl; lo<hi; lo+=SEG){ long long L=(lo+SEG<hi)?SEG:hi-lo; memset(seg,0,L);
  for(int i=0;i<nb;i++){long long p=bp[i]; if(p*p>=lo+L)break; long long st=((lo+p-1)/p)*p; if(st<p*p)st=p*p; for(long long j=st;j<lo+L;j+=p)seg[j-lo]=1;}
  for(long long j=0;j<L;j++){ long long n=lo+j;
    while(k<=N+G && X+k*s<=n){S1[k]=a1;S5[k]=a5;k++;}
    if(!seg[j] && n>3){int m=n%6; if(m==1)a1+=log((double)n); else if(m==5)a5+=log((double)n);} }
 }
 while(k<=N+G){S1[k]=a1;S5[k]=a5;k++;}
 double m[10]={0}; long long cnt=0, f1=0,f5=0, fb=0;
 for(long long i=0;i+G<=N+G && i<N;i++){ double p1=S1[i+G]-S1[i], p5=S5[i+G]-S5[i]; double H=G*s;
  double d0=p1+p5-H, d1=p1-p5; double dp=p1-H/2, dm=p5-H/2;
  m[0]+=d0*d0; m[1]+=d1*d1; m[2]+=d0*d1; m[3]+=d0*d0*d1*d1; m[4]+=d0*d0*d0*d0; m[5]+=d1*d1*d1*d1; m[6]+=d0*d0*d0*d1; m[7]+=d0*d1*d1*d1;
  m[8]+=dp*dp*dp*dp+dm*dm*dm*dm; m[9]+=dp*dp+dm*dm; cnt++;
  if(dp< -H/4)f1++; if(dm< -H/4)f5++; if(dp<-H/4&&dm<-H/4)fb++; }
 for(int i=0;i<10;i++)m[i]/=cnt; double H=G*s;
 printf("X=%g h=%lld fenetres=%lld\n",X,(long long)H,cnt);
 printf(" I0=%.4g I1=%.4g  (h ln x)=%.4g  corr(D0,D1)=%.4f  corr(D+,D-)=%.4f\n",m[0],m[1],H*log(1.5*X),m[2]/sqrt(m[0]*m[1]),(m[0]-m[1])/(m[0]+m[1]));
 printf(" E[D0^2 D1^2]/(E D0^2 E D1^2)=%.4f   kurt D0=%.4f kurt D1=%.4f   E[D0^3D1]/s^4=%.4f E[D0D1^3]/s^4=%.4f\n",m[3]/(m[0]*m[1]),m[4]/(m[0]*m[0]),m[5]/(m[1]*m[1]),m[6]/(m[0]*m[1]),m[7]/(m[0]*m[1]));
 double t=H/2; /* seuil: rayon vide => Delta = -h/2 */
 printf(" mesure relative des fenetres a Delta<=-h/4 : +:%lld -:%lld les deux:%lld\n",f1,f5,fb);
 printf(" Tchebychev ordre 2 : P(|Delta|>=h/2) <= %.3g ; ordre 4 : <= %.3g\n",m[9]/(t*t),m[8]/(t*t*t*t));
 printf(" ordre 4 si D0,D1 independants gaussiens : %.3g\n", (3*pow((m[0]+m[1])/4,2)*2)/(t*t*t*t));
}
