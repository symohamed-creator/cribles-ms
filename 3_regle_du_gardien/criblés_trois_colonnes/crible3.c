/* Entiers criblés (sans facteur premier <= z) : covariances et troisièmes cumulants entre les 8 colonnes du MS-30,
   par blocs alignés de H = 300, sur [x0, x0 + L). Moyenne exacte mu = W * H/30, W = prod_{7<=p<=z} (1 - 1/p).
   Sorties normalisées comme pour les premiers : C = E[d_a d_b]/(mu V), T = E[d_a d_b d_c]/(mu V^2), V = (8/30) W.
   usage : crible3 x0 L z nlots */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
int main(int ac,char**av){
  unsigned long long x0=strtoull(av[1],0,10),L=strtoull(av[2],0,10); long z=atol(av[3]); int NL=atoi(av[4]);
  const int H=300, cls[8]={1,7,11,13,17,19,23,29}; int ci[30]; for(int i=0;i<30;i++)ci[i]=-1; for(int i=0;i<8;i++)ci[cls[i]]=i;
  x0-=x0%H;
  char*cp=calloc(z+1,1); long*pr=malloc(z*sizeof(long)); int np=0;
  for(long p=2;p<=z;p++) if(!cp[p]){pr[np++]=p; for(long j=p*p;j<=z;j+=p)cp[j]=1;}
  double W=1; for(int i=0;i<np;i++) if(pr[i]>=7) W*=1-1.0/pr[i];
  double mu=W*H/30, V=8.0/30*W;
  const long SEG=H*100000L; unsigned char*s=malloc(SEG);
  int T3[56][3],T2[28][2],n3=0,n2=0; for(int a=0;a<8;a++)for(int b=a+1;b<8;b++){T2[n2][0]=a;T2[n2][1]=b;n2++; for(int c=b+1;c<8;c++){T3[n3][0]=a;T3[n3][1]=b;T3[n3][2]=c;n3++;}}
  double *S3=calloc(56*NL,sizeof(double)),*S2=calloc(28*NL,sizeof(double)); long *nb=calloc(NL,sizeof(long));
  unsigned long long nseg=(L+SEG-1)/SEG;
  for(unsigned long long g=0;g<nseg;g++){
    unsigned long long lo=x0+g*SEG; memset(s,1,SEG);
    for(int i=0;i<np;i++){ unsigned long long p=pr[i]; unsigned long long st=(lo+p-1)/p*p; if(st<p*p) st=p*p<lo?lo:p*p; for(unsigned long long m=st;m<lo+SEG;m+=p) s[m-lo]=0; }
    int lot=(int)(g*NL/nseg);
    for(long b=0;b<SEG;b+=H){ double d[8]={0}; for(long k=0;k<H;k++) if(s[b+k]){ int c=ci[(lo+b+k)%30]; if(c>=0)d[c]+=1; }
      for(int i=0;i<8;i++) d[i]-=mu;
      for(int t=0;t<56;t++) S3[lot*56+t]+=d[T3[t][0]]*d[T3[t][1]]*d[T3[t][2]];
      for(int t=0;t<28;t++) S2[lot*28+t]+=d[T2[t][0]]*d[T2[t][1]];
      nb[lot]++; } }
  printf("z=%ld W=%.6f mu=%.5f V=%.6f\n",z,W,mu,V);
  for(int t=0;t<56;t++){ double m=0,m2=0; long N=0; for(int l=0;l<NL;l++){double v=S3[l*56+t]/nb[l]; m+=v*nb[l]; m2+=v*v; N+=nb[l];} m/=N;
    double e=sqrt((m2/NL-m*m)/(NL-1)); printf("T %d %d %d %.6f %.6f\n",cls[T3[t][0]],cls[T3[t][1]],cls[T3[t][2]],m/(mu*V*V),e/(mu*V*V)); }
  for(int t=0;t<28;t++){ double m=0,m2=0; long N=0; for(int l=0;l<NL;l++){double v=S2[l*28+t]/nb[l]; m+=v*nb[l]; m2+=v*v; N+=nb[l];} m/=N;
    double e=sqrt((m2/NL-m*m)/(NL-1)); printf("C %d %d %.6f %.6f\n",cls[T2[t][0]],cls[T2[t][1]],m/(mu*V),e/(mu*V)); }
}
