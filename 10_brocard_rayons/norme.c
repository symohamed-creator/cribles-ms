// Rayon + d'une marche dans le plan d'Eisenstein : quelles cases sont des normes a² + ab + b² ?
// n est une norme ssi chaque premier ≡ 2 (mod 3) le divise à une puissance paire.
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
typedef unsigned long long u64;
int main(int argc,char**argv){
  u64 p=strtoull(argv[1],0,10); u64 lim=p+2000; char*c=calloc(lim+1,1);
  for(u64 i=2;i*i<=lim;i++) if(!c[i]) for(u64 j=i*i;j<=lim;j+=i) c[j]=1;
  while(c[p])p++; u64 q=p+1; while(c[q])q++;
  u64 a=p*p,b=q*q,L=b-a; u64*rem=malloc(L*8); char*odd=calloc(L,1); char*prime=calloc(L,1);
  for(u64 i=0;i<L;i++) rem[i]=a+i;
  for(u64 r=2;r<q;r++){ if(c[r])continue; u64 st=(a+r-1)/r*r; for(u64 j=st;j<b;j+=r){ int e=0; while(rem[j-a]%r==0){rem[j-a]/=r;e++;} if((r%3==2)&&(e&1)) odd[j-a]=1; } }
  long cells=0,P=0,norms=0,fanorm=0,fa=0;
  for(u64 n=a+1;n<b;n++){ if(n%6!=1)continue; u64 i=n-a; cells++;
    int isprime=(rem[i]==n); int nrm=!odd[i] && !(rem[i]>1 && rem[i]%3==2);
    if(isprime){P++; norms++;} else { fa++; if(nrm){norms++; fanorm++;} } }
  double lx=log((double)b);
  printf("marche %llu^2 -> %llu^2 : rayon + %ld cases ; normes %ld (%.1f %%) dont %ld premiers et %ld faux amis ; faux amis effacés par le plan : %ld sur %ld (%.1f %%)\n",
    p,q,cells,norms,100.0*norms/cells,P,fanorm,fa-fanorm,fa,100.0*(fa-fanorm)/fa);
  printf("   part des premiers parmi les cases %.4f, parmi les normes %.4f ; 1/ln x = %.4f ; 1/sqrt(ln x) = %.4f\n",(double)P/cells,(double)P/norms,1/lx,1/sqrt(lx));
}
