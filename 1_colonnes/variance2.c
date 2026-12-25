#include <stdio.h>
#include <stdlib.h>
#include <math.h>
// variance detrendue : on compare le compte de chaque bloc a la moyenne locale (fenetre glissante de 20 blocs), ce qui retire la decroissance 1/ln x
int main(int argc,char**argv){
  long N=atol(argv[1]); unsigned char*s=calloc(N/2+1,1);
  for(long i=1;(2*i+1)*(2*i+1)<=N;i++) if(!s[i]){long p=2*i+1; for(long j=(p*p-1)/2;j<=N/2;j+=p) s[j]=1;}
  int mods[]={1,6,30,210,2310}; int phi[]={1,2,8,48,480}; int res[]={0,1,1,1,1};
  long blocks[]={1000,10000,100000,1000000};
  printf("mod bloc  moyenne  var_detrend  rapport  prevu=(ln(phi*x/H)-2.41)/ln(x)\n");
  for(int m=0;m<5;m++){ int M=mods[m];
    for(int b=0;b<4;b++){ long B=blocks[b]; long nb=N/B; if(nb<200) continue;
      long start=N/(2*B); long n=nb-start; double*c=malloc(n*sizeof(double));
      for(long k=0;k<n;k++){ long lo=(start+k)*B,hi=lo+B; long cc=0;
        for(long v=lo|1;v<hi;v+=2) if(v>=7 && !s[v/2] && (M==1 || v%M==res[m])) cc++; c[k]=cc; }
      double sum=0,sv=0; long cnt=0;
      for(long k=10;k<n-10;k++){ double loc=0; for(int j=-10;j<=10;j++) loc+=c[k+j]; loc/=21; double d=c[k]-loc; sv+=d*d*21.0/20.0; sum+=c[k]; cnt++; }
      double mean=sum/cnt,var=sv/cnt; double x=0.75*N; double prev=(log((double)phi[m]*x/B)-2.41)/log(x);
      printf("%5d %8ld %9.2f %12.2f %7.3f  %6.3f\n",M,B,mean,var,var/mean,prev); free(c);}
  }
  return 0;}
