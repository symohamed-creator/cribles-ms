#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
int main(){
  long N=2000000000L; unsigned char*s=calloc(N/2+1,1);
  for(long i=1;(2*i+1)*(2*i+1)<=N;i++) if(!s[i]){long p=2*i+1; for(long j=(p*p-1)/2;j<=N/2;j+=p) s[j]=1;}
  #define ISP(v) ((v)>2 && ((v)&1) && !s[(v)/2])
  // (a) Sophie Germain par colonne du MS-30 et du MS-210, p<=N/2
  if(0){ long c30[30]={0},c210[210]={0},tot=0;
  for(long p=7;p<=N/2;p+=2) if(ISP(p)&&ISP(2*p+1)){c30[p%30]++;c210[p%210]++;tot++;}
  printf("SG total %ld ; MS-30 : 11:%ld 23:%ld 29:%ld\n",tot,c30[11],c30[23],c30[29]);
  printf("MS-210 :"); for(int r=0;r<210;r++) if(c210[r]) printf(" %d:%ld",r,c210[r]); printf("\n");
  // (b) chaines de Cunningham p -> 2p+1 : longueur max partant de p (p pas lui-meme un 2q+1 avec q premier), p<=N/2
  long len[20]={0}; long best=0,bestp=0;
  for(long p=5;p<=N/64;p+=2){ if(!ISP(p)) continue; if(p%2==1 && (p-1)%2==0 && ISP((p-1)/2)) continue; long L=1,q=p; while(2*q+1<=N && ISP(2*q+1)){q=2*q+1;L++;} if(L<20) len[L]++; if(L>best){best=L;bestp=p;} }
  printf("chaines (depart p<=%ld) :",N/64); for(int l=1;l<12;l++) printf(" L%d:%ld",l,len[l]); printf(" | plus longue %ld depuis %ld\n",best,bestp); }
  // (c) var/moyenne en fonction de H, colonne 1 du MS-30, x dans [5e8,1e9], H de 30 a 3e6, tendance theorique
  long lo=500000000L,hi=1000000000L;
  long Hs[]={30,60,90,150,300,600,1500,3000,6000,15000,30000,60000,150000,300000,600000,1500000,3000000};
  printf("H;moyenne;var;rapport\n");
  for(int h=0;h<17;h++){ long H=Hs[h]; long n=(hi-lo)/H; double sum=0,sq=0,rm=0; 
    // comptes
    double*c=malloc(n*sizeof(double)); for(long k=0;k<n;k++) c[k]=0;
    long v0=lo+((1-lo%30)+30)%30; for(long v=v0;v<hi;v+=30) if(ISP(v)){ long k=(v-lo)/H; if(k<n) c[k]++; }
    for(long k=0;k<n;k++){ double mid=lo+(k+0.5)*H; double e=(double)H/(8*log(mid)); rm+=c[k]-e;} rm/=n;
    for(long k=0;k<n;k++){ double mid=lo+(k+0.5)*H; double e=(double)H/(8*log(mid)); double d=c[k]-e-rm; sum+=c[k]; sq+=d*d; }
    printf("%ld;%.4f;%.4f;%.4f\n",H,sum/n,sq/n,(sq/n)/(sum/n)); free(c);}
  return 0;}
