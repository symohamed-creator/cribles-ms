/* Entiers criblés, origine uniforme sur une période complète du crible (théorème chinois) :
   pour chaque bloc aligné (t ≡ 0 mod 30), on tire t mod p uniformément et indépendamment pour 7 <= p <= z.
   Cumulants entre les 8 colonnes du MS-30, blocs de H = 300, normalisés comme crible3.c.  usage : crible3p z nblocs graine nlots */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
static unsigned long long X; static inline unsigned long long rnd(void){ X^=X<<13; X^=X>>7; X^=X<<17; return X; }
int main(int ac,char**av){
  long z=atol(av[1]); long long NB=atoll(av[2]); X=strtoull(av[3],0,10)*0x9E3779B97F4A7C15ULL+1; int NL=atoi(av[4]);
  const int H=300, cls[8]={1,7,11,13,17,19,23,29}; int ci[30]; for(int i=0;i<30;i++)ci[i]=-1; for(int i=0;i<8;i++)ci[cls[i]]=i;
  char*cp=calloc(z+1,1); long*pr=malloc(z*sizeof(long)); int np=0;
  for(long p=2;p<=z;p++) if(!cp[p]){ for(long j=p*p;j<=z;j+=p)cp[j]=1; if(p>=7)pr[np++]=p; }
  double W=1; for(int i=0;i<np;i++) W*=1-1.0/pr[i];
  double mu=W*H/30, V=8.0/30*W;
  int T3[56][3],T2[28][2],n3=0,n2=0; for(int a=0;a<8;a++)for(int b=a+1;b<8;b++){T2[n2][0]=a;T2[n2][1]=b;n2++; for(int c=b+1;c<8;c++){T3[n3][0]=a;T3[n3][1]=b;T3[n3][2]=c;n3++;}}
  double *S3=calloc(56*NL,sizeof(double)),*S2=calloc(28*NL,sizeof(double)); long long *nb=calloc(NL,sizeof(long long));
  unsigned char s[300];
  for(long long b=0;b<NB;b++){
    for(int k=0;k<H;k++) s[k]=(ci[k%30]>=0);
    for(int i=0;i<np;i++){ long p=pr[i]; long r=(long)(rnd()%p); long k=(p-r)%p; for(;k<H;k+=p) s[k]=0; }
    double d[8]; for(int i=0;i<8;i++)d[i]=-mu;
    for(int k=0;k<H;k++) if(s[k]) d[ci[k%30]]+=1;
    int lot=(int)(b*NL/NB);
    for(int t=0;t<56;t++) S3[lot*56+t]+=d[T3[t][0]]*d[T3[t][1]]*d[T3[t][2]];
    for(int t=0;t<28;t++) S2[lot*28+t]+=d[T2[t][0]]*d[T2[t][1]];
    nb[lot]++; }
  printf("z=%ld W=%.6f mu=%.5f V=%.6f periode\n",z,W,mu,V);
  for(int t=0;t<56;t++){ double m=0,m2=0; long long N=0; for(int l=0;l<NL;l++){double v=S3[l*56+t]/nb[l]; m+=v*nb[l]; m2+=v*v; N+=nb[l];} m/=N;
    double e=sqrt((m2/NL-m*m)/(NL-1)); printf("T %d %d %d %.6f %.6f\n",cls[T3[t][0]],cls[T3[t][1]],cls[T3[t][2]],m/(mu*V*V),e/(mu*V*V)); }
  for(int t=0;t<28;t++){ double m=0,m2=0; long long N=0; for(int l=0;l<NL;l++){double v=S2[l*28+t]/nb[l]; m+=v*nb[l]; m2+=v*v; N+=nb[l];} m/=N;
    double e=sqrt((m2/NL-m*m)/(NL-1)); printf("C %d %d %.6f %.6f\n",cls[T2[t][0]],cls[T2[t][1]],m/(mu*V),e/(mu*V)); }
}
