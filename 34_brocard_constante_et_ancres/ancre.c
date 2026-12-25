// Echantillonnage aux carrés de premiers : pour chaque marche (p^2,q^2) avec X < p^2 <= 2X,
// fenêtres A = (p^2, p^2+L/2] et B = (q^2-L/2, q^2] ; écart relatif de theta sur chaque rayon.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
static uint32_t *pr; static int np;
static char *seg;
static void window(uint64_t a,uint64_t b,double*s1,double*s5){ // (a,b]
  uint64_t lo=a+1,len=b-a; memset(seg,0,len);
  for(int k=0;k<np;k++){uint64_t p=pr[k]; if(p*p>b)break; uint64_t st=((lo+p-1)/p)*p; for(uint64_t j=st;j<=b;j+=p) seg[j-lo]=1;}
  double t1=0,t5=0; for(uint64_t n=lo;n<=b;n++) if(!seg[n-lo]){uint64_t m=n%6; if(m==1)t1+=log((double)n); else if(m==5)t5+=log((double)n);}
  *s1=t1;*s5=t5;}
int main(int argc,char**argv){
  double X=atof(argv[1]); uint64_t p0=(uint64_t)ceil(sqrt(X)), p1=(uint64_t)floor(sqrt(2*X));
  uint64_t lim=(uint64_t)sqrt(2.2*X)+10; lim=lim>p1+2000?lim:p1+2000;
  char*sm=calloc(lim+1,1); pr=malloc(4*lim); np=0;
  for(uint64_t i=2;i<=lim;i++) if(!sm[i]){pr[np++]=i; for(uint64_t j=i*i;j<=lim;j+=i) sm[j]=1;}
  seg=malloc(400*p1+100000);
  double D2=0,D4=0,worst=0; long nst=0; int k=0;
  while(pr[k]*(uint64_t)pr[k]<=X) k++;
  for(;(uint64_t)pr[k]<=p1;k++){
    uint64_t p=pr[k],q=pr[k+1],a=p*p,b=q*q,L=b-a; double h=L/2.0;
    double s1,s5; double e=h/2;
    window(a,a+L/2,&s1,&s5); double d;
    d=(s1-e)/e; D2+=d*d; D4+=d*d*d*d; if(fabs(d)>worst)worst=fabs(d);
    d=(s5-e)/e; D2+=d*d; D4+=d*d*d*d; if(fabs(d)>worst)worst=fabs(d);
    window(b-L/2,b,&s1,&s5);
    d=(s1-e)/e; D2+=d*d; D4+=d*d*d*d; if(fabs(d)>worst)worst=fabs(d);
    d=(s5-e)/e; D2+=d*d; D4+=d*d*d*d; if(fabs(d)>worst)worst=fabs(d);
    nst++;}
  printf("X=%.0e marches=%ld  borne d'ordre 2 (somme d^2)=%.3f  ordre 4 (somme d^4)=%.2e  pire ecart relatif=%.3f  lnX=%.1f\n",X,nst,D2,D4,worst,log(X));
  return 0;}
