// Trois tests a grande echelle : pont (2^p = +-1 mod 2p+1), Chen (2p+1 premier ou produit de 2 premiers), chaine (2^d(p+1)-1 premier, d<=30)
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef unsigned __int128 u128; typedef uint64_t u64;
static u64 mulmod(u64 a,u64 b,u64 m){ return (u128)a*b%m; }
static u64 powmod(u64 a,u64 e,u64 m){ u64 r=1; a%=m; while(e){ if(e&1) r=mulmod(r,a,m); a=mulmod(a,a,m); e>>=1;} return r; }
static int mr(u64 n){ if(n<2) return 0; static const u64 sp[]={2,3,5,7,11,13,17,19,23,29,31,37}; for(int i=0;i<12;i++){ if(n%sp[i]==0) return n==sp[i]; }
  u64 d=n-1; int s=0; while(!(d&1)){d>>=1;s++;} for(int i=0;i<12;i++){ u64 x=powmod(sp[i],d,n); if(x==1||x==n-1) continue; int ok=0; for(int r=1;r<s;r++){ x=mulmod(x,x,n); if(x==n-1){ok=1;break;} } if(!ok) return 0; } return 1; }
int main(int argc,char**argv){ u64 X=strtoull(argv[1],0,10); u64 L=2*X+2; u64 nb=L/2+1; u64*c=calloc(nb/64+1,8);
  for(u64 i=3;i*i<=L;i+=2) if(!((c[i/2>>6]>>(i/2&63))&1)) for(u64 j=i*i/2;j<nb;j+=i) c[j>>6]|=1ULL<<(j&63);
  #define PR(v) ((v)==2 || (((v)&1) && (v)>1 && !((c[((v)/2)>>6]>>(((v)/2)&63))&1)))
  u64 np=0, agree=0, sg=0, signok=0, chen=0, chain=0; u64 dcount[31]={0};
  u64 small[200]; int ns=0; for(u64 q=3;q<1300 && ns<200;q+=2) if(PR(q)) small[ns++]=q;
  for(u64 p=3;p<X;p+=2){ if(!PR(p)) continue; np++; u64 q=2*p+1; int isq=PR(q); u64 r=powmod(2,p,q); int test=(r==1||r==q-1);
    agree+=(test==isq); if(isq){ sg++; signok+= (r==((p%4==3)?1:q-1)); }
    // Chen : 2p+1 premier ou produit de deux premiers
    if(isq) chen++; else { u64 m=q; int k=0; for(int i=0;i<ns && small[i]*small[i]*small[i]<=q;i++) while(m%small[i]==0){ m/=small[i]; k++; }
      if(k==0) chen++; /* aucun facteur <= racine cubique : au plus 2 facteurs */ else if(k==1 && PR(m)) chen++; }
    // chaine
    if(p<(1ULL<<33)) for(int d=1;d<=30;d++){ u64 v=((p+1)<<d)-1; if(mr(v)){ chain++; dcount[d]++; break; } }
  }
  printf("X = %llu : %llu premiers impairs\n",(unsigned long long)X,(unsigned long long)np);
  printf("  pont : test d'accord avec le crible %llu / %llu ; Sophie Germain %llu, signe conforme %llu\n",(unsigned long long)agree,(unsigned long long)np,(unsigned long long)sg,(unsigned long long)signok);
  printf("  Chen : 2p+1 premier %.2f %%, premier ou produit de 2 premiers %.2f %%\n",100.0*sg/np,100.0*chen/np);
  printf("  chaine : un d<=30 avec 2^d(p+1)-1 premier : %.2f %% ; d=1:%.1f%% d=2:%.1f%% d=3:%.1f%% d=4:%.1f%%\n",100.0*chain/np,100.0*dcount[1]/np,100.0*dcount[2]/np,100.0*dcount[3]/np,100.0*dcount[4]/np);
}
