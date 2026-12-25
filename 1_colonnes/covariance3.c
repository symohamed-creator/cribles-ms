// Covariance entre colonnes du crible MS-N (N=30, 210 ou 2310), par bloc de H, tendance retiree ; paires groupees par pgcd(b-a, N).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
long gcd(long a,long b){while(b){long t=a%b;a=b;b=t;}return a;}
int main(int argc,char**argv){
  long LO=atol(argv[1]), HI=atol(argv[2]); long H=atol(argv[3]); int W=atoi(argv[4]); int N=atoi(argv[5]);
  long sq=(long)sqrt((double)HI)+1; unsigned char*sm=calloc(sq+1,1); int np=0; long*pr=malloc(sizeof(long)*(sq/2+10));
  for(long i=3;i<=sq;i+=2) if(!sm[i]){pr[np++]=i; for(long j=i*i;j<=sq;j+=2*i) sm[j]=1;}
  int rs[4096],nc=0; int idx[4096]; for(int i=0;i<N;i++){ idx[i]=-1; if(gcd(i,N)==1){ idx[i]=nc; rs[nc++]=i; } }
  long nb=(HI-LO)/H; float*cnt=calloc(nb*nc,sizeof(float));
  unsigned char*seg=malloc(H/2+2);
  for(long b=0;b<nb;b++){ long lo=LO+b*H; if(!(lo&1)) lo++; long hi=LO+(b+1)*H; long n=(hi-lo+1)/2; memset(seg,0,n);
    for(int k=0;k<np;k++){ long p=pr[k]; if(p*p>=hi) break; long st=((lo+p-1)/p)*p; if(st<p*p) st=p*p; if(!(st&1)) st+=p; for(long j=(st-lo)/2;j<n;j+=p) seg[j]=1; }
    for(long j=0;j<n;j++) if(!seg[j]){ long v=lo+2*j; int c=idx[v%N]; if(c>=0) cnt[b*nc+c]+=1; }
  }
  double*S=calloc(nc,sizeof(double)),*SS=calloc(nc*nc,sizeof(double)),*m=calloc(nc,sizeof(double)); long used=0; double*d=malloc(sizeof(double)*nc);
  // moyenne mobile par sommes prefixes
  double*pre=calloc((nb+1)*nc,sizeof(double)); for(long b=0;b<nb;b++) for(int i=0;i<nc;i++) pre[(b+1)*nc+i]=pre[b*nc+i]+cnt[b*nc+i];
  for(long b=W;b<nb-W;b++){ for(int i=0;i<nc;i++){ double s=pre[(b+W+1)*nc+i]-pre[(b-W)*nc+i]; d[i]=cnt[b*nc+i]-s/(2*W+1); m[i]+=cnt[b*nc+i]; }
    for(int i=0;i<nc;i++){ S[i]+=d[i]; for(int j=0;j<nc;j++) SS[i*nc+j]+=d[i]*d[j]; } used++; }
  double gsum[4096]={0}; int gn[4096]={0}; double gcov[4096]={0};
  double vd=0,vt=0,mt=0;
  for(int i=0;i<nc;i++){ m[i]/=used; }
  for(int i=0;i<nc;i++) for(int j=0;j<nc;j++){ double c=SS[i*nc+j]/used-(S[i]/used)*(S[j]/used); vt+=c; if(i==j){vd+=c/m[i]; mt+=m[i];}
    if(j>i){ int g=(int)gcd(((rs[j]-rs[i])%N+N)%N,N); double ci=SS[i*nc+i]/used-(S[i]/used)*(S[i]/used), cj=SS[j*nc+j]/used-(S[j]/used)*(S[j]/used); gsum[g]+=c/sqrt(ci*cj); gn[g]++; gcov[g]+=c/m[i]; } }
  printf("MS-%d [%ld,%ld] H=%ld blocs %ld moyenne/colonne %.1f : var/moy diag %.3f total %.3f ; erreur type ~%.4f\n",N,LO,HI,H,used,m[0],vd/nc,vt/mt,1/sqrt((double)used));
  for(int g=1;g<4096;g++) if(gn[g]) printf("  pgcd(b-a,N)=%3d : %4d paires, correlation %+.4f, cov/moy %+.4f\n",g,gn[g],gsum[g]/gn[g],gcov[g]/gn[g]);
}
