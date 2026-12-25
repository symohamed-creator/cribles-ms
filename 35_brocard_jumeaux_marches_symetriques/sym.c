// Marches symetriques M_k = [(6k-1)^2, (6k+1)^2] pour TOUT k (sur-famille des marches de jumeaux).
// Pour chaque k avec X < (6k-1)^2 <= 2X : moities A, B ; ecarts relatifs d sur les deux rayons.
// Sommes de d^2 : sur tous les k, sur les k cribles (6k-1)(6k+1) sans facteur <= z, sur les jumeaux.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
static uint32_t *pr; static int np; static char *seg;
static void window(uint64_t a,uint64_t b,double*s1,double*s5,int*c1,int*c5){
  uint64_t lo=a+1,len=b-a; memset(seg,0,len);
  for(int k=0;k<np;k++){uint64_t p=pr[k]; if(p*p>b)break; uint64_t st=((lo+p-1)/p)*p; for(uint64_t j=st;j<=b;j+=p) seg[j-lo]=1;}
  double t1=0,t5=0; int n1=0,n5=0;
  for(uint64_t n=lo;n<=b;n++) if(!seg[n-lo]){uint64_t m=n%6; if(m==1){t1+=log((double)n);n1++;} else if(m==5){t5+=log((double)n);n5++;}}
  *s1=t1;*s5=t5;*c1=n1;*c5=n5;}
static int isprime(uint64_t n){ if(n<2)return 0; for(int k=0;k<np;k++){uint64_t p=pr[k]; if(p*p>n)return 1; if(n%p==0)return 0;} return 1;}
int main(int argc,char**argv){
  double X=atof(argv[1]); int z=atoi(argv[2]);
  uint64_t lim=(uint64_t)sqrt(2.3*X)+100; char*sm=calloc(lim+1,1); pr=malloc(4*lim); np=0;
  for(uint64_t i=2;i<=lim;i++) if(!sm[i]){pr[np++]=i; for(uint64_t j=i*i;j<=lim;j+=i) sm[j]=1;}
  uint64_t k0=(uint64_t)ceil((sqrt(X)+1)/6.0), k1=(uint64_t)floor((sqrt(2*X)+1)/6.0);
  seg=malloc(16*(k1+10)+1000);
  double Sall=0,Ssv=0,Stw=0,Sall4=0; long nall=0,nsv=0,ntw=0,fail=0; int minc=1<<30;
  for(uint64_t k=k0;k<=k1;k++){
    uint64_t a=(6*k-1)*(6*k-1), b=(6*k+1)*(6*k+1), L=b-a, m=a+L/2; double e=(L/2)/2.0;
    double s1,s5,t1,t5; int c1,c5,d1,d5;
    window(a,m,&s1,&s5,&c1,&c5); window(m,b,&t1,&t5,&d1,&d5);
    double q=0,q4=0,d;
    d=(s1-e)/e; q+=d*d; q4+=d*d*d*d; d=(s5-e)/e; q+=d*d; q4+=d*d*d*d;
    d=(t1-e)/e; q+=d*d; q4+=d*d*d*d; d=(t5-e)/e; q+=d*d; q4+=d*d*d*d;
    int r1=c1+d1, r5=c5+d5; if(r1<2||r5<2) fail++; if(r1<minc)minc=r1; if(r5<minc)minc=r5;
    Sall+=q; Sall4+=q4; nall++;
    int sv=1; for(int j=0;j<np && (int)pr[j]<=z;j++){uint32_t p=pr[j]; if(p<5)continue; if((6*k-1)%p==0||(6*k+1)%p==0){sv=0;break;}}
    if(sv){Ssv+=q;nsv++;}
    if(isprime(6*k-1)&&isprime(6*k+1)){Stw+=q;ntw++;}
  }
  printf("X=%.0e z=%d | toutes: %ld marches, sum d2=%.3f sum d4=%.2e, echecs=%ld, min premiers/rayon=%d | criblees: %ld, sum d2=%.3f | jumeaux: %ld, sum d2=%.4f\n",
    X,z,nall,Sall,Sall4,fail,minc,nsv,Ssv,ntw,Stw);
  return 0;}
