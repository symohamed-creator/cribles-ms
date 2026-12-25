// Une marche p² -> q² vue par ses faux amis : plus petit facteur u, par tranche de ln u / ln x, rayon par rayon.
// Tranche bilinéaire : u > x^{1/3} : alors n = u·v avec v premier, u et v entre x^{1/3} et x^{2/3}.
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
typedef unsigned long long u64;
int main(int argc,char**argv){
  u64 p=strtoull(argv[1],0,10);
  // premiers jusqu'à q
  u64 lim=p+2000; char*c=calloc(lim+1,1); for(u64 i=2;i*i<=lim;i++) if(!c[i]) for(u64 j=i*i;j<=lim;j+=i) c[j]=1;
  while(c[p]) p++; u64 q=p+1; while(c[q]) q++;
  u64 a=p*p, b=q*q, L=b-a; u64 *spf=calloc(L,8);
  for(u64 r=2;r<q;r++){ if(c[r]) continue; u64 st=(a+r-1)/r*r; for(u64 j=st;j<b;j+=r) if(!spf[j-a]) spf[j-a]=r; }
  double lx=log((double)b);
  long P[2]={0},F[2][4]={{0}}, cells[2]={0};
  double cut[4]={1.0/6,1.0/4,1.0/3,0.5};
  // tranche bilinéaire : par u, nombre de v candidats et de v premiers
  long tII_u=0; double cand=0;
  for(u64 n=a+1;n<b;n++){ int r=n%6; if(r!=1&&r!=5) continue; int k=(r==1)?0:1; cells[k]++;
    if(!spf[n-a]){P[k]++; continue;}
    double t=log((double)spf[n-a])/lx; int bin=0; while(bin<3 && t>cut[bin]) bin++; F[k][bin]++; }
  printf("marche %llu^2 -> %llu^2 (longueur %llu, x ~ 10^%.1f)\n",p,q,L,log10((double)b));
  const char*nm[2]={"rayon +","rayon -"};
  for(int k=0;k<2;k++){ long fa=cells[k]-P[k];
    printf("%s : %ld cases, %ld premiers, %ld faux amis ; plus petit facteur u : <x^1/6 %ld | x^1/6-x^1/4 %ld | x^1/4-x^1/3 %ld | x^1/3-x^1/2 %ld (= %.2f fois les premiers)\n",
      nm[k],cells[k],P[k],fa,F[k][0],F[k][1],F[k][2],F[k][3],(double)F[k][3]/P[k]); }
  // pour les u > x^{1/3} : combien de candidats v par u sur le rayon, en moyenne
  long nu=0; double sc=0; long hit=0;
  for(u64 u=(u64)ceil(pow((double)b,1.0/3)); u<q; u++){ if(c[u]||u<5) continue; nu++; double len=(double)L/u; sc+=len/3.0; }
  printf("u premiers dans ]x^1/3, x^1/2[ : %ld ; candidats v par u (les deux rayons) : %.2f en moyenne ; prévu ln2/ln x × cases = %.0f par rayon\n",nu,sc/nu, log(2)/lx*(L/6.0)*3.0);
}
