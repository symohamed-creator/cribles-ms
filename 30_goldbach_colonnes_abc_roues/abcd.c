// abc des roues : toutes les égalités a + b = c, a ≤ b, pgcd = 1, avec rad(abc) | N (N = produit des k premiers premiers), c ≤ B.
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
typedef unsigned long long u64; typedef unsigned __int128 u128;
int P[]={2,3,5,7,11,13,17,19,23}; int k; u64 B;
u64 *L; int *Mk; long n=0,cap=1<<20;
void gen(int i,u64 v,int m){ if(i==k){ if(n==cap){cap*=2;L=realloc(L,cap*8);Mk=realloc(Mk,cap*4);} L[n]=v;Mk[n]=m;n++;return;}
  u64 x=v; int mm=m; while(1){ gen(i+1,x,mm); if((u128)x*P[i]>B)break; x*=P[i]; mm=m|(1<<i);} }
int cmp(const void*a,const void*b){u64 x=*(u64*)a,y=*(u64*)b;return x<y?-1:x>y;}
int main(int c,char**v){ k=atoi(v[1]); B=strtoull(v[2],0,10);
  L=malloc(cap*8);Mk=malloc(cap*4); gen(0,1,0);
  // trier avec masques
  u64 *pairs=malloc(n*16); for(long i=0;i<n;i++){pairs[2*i]=L[i];pairs[2*i+1]=Mk[i];}
  qsort(pairs,n,16,cmp);
  // listes par masque
  int NM=1<<k; long *cnt=calloc(NM,sizeof(long)); for(long i=0;i<n;i++)cnt[pairs[2*i+1]]++;
  u64 **G=malloc(NM*sizeof(u64*)); long *gn=calloc(NM,sizeof(long)); for(int m=0;m<NM;m++)G[m]=malloc((cnt[m]+1)*8);
  for(long i=0;i<n;i++){int m=pairs[2*i+1];G[m][gn[m]++]=pairs[2*i];}
  long sol=0; u64 cmax=0; double qmax=0; u64 ba=0,bb=0,bc=0,qa=0,qb=0,qc=0;
  u64 N=1; for(int i=0;i<k;i++)N*=P[i];
  for(long i=0;i<n;i++){ u64 C=pairs[2*i]; int mc=pairs[2*i+1]; int comp=(NM-1)&~mc;
    for(int ma=0;ma<NM;ma++){ if(ma&mc)continue; if(cnt[ma]==0)continue;
      for(long j=0;j<gn[ma];j++){ u64 A=G[ma][j]; if(2*A>C)break;
        u64 b=C-A; int mb=0; for(int t=0;t<k;t++){ if(!((comp&~ma)>>t&1))continue; while(b%P[t]==0){b/=P[t];mb|=1<<t;} }
        if(b!=1)continue; // b doit être premier à a et c : supports disjoints
        if(A==1 && C==2) {}
        sol++; u64 Bv=C-A; if(getenv("DUMP")) printf("T %llu %llu %llu\n",A,Bv,C); double r=1; for(int t=0;t<k;t++) if((ma|mb|mc)>>t&1) r*=P[t];
        double q=log((double)C)/log(r); if(q>qmax){qmax=q;qa=A;qb=Bv;qc=C;}
        if(C>cmax){cmax=C;ba=A;bb=Bv;bc=C;}
      }}}
  printf("N=%llu (k=%d) B=%.0e : %ld S-unités, %ld égalités ; c max = %llu = %llu + %llu ; ln c/ln N = %.3f ; qualité max %.4f (%llu + %llu = %llu)\n",
     N,k,(double)B,n,sol,cmax,ba,bb,log((double)cmax)/log((double)N),qmax,qa,qb,qc);
}
