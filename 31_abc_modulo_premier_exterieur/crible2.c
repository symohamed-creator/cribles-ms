// Crible des colonnes extérieures : pour toutes les paires (a, c) de S-unités premières entre elles (S = premiers ≤ 19), a < c ≤ B,
// on teste si (c − a)/c est un carré modulo q pour les premiers q d'indice 2 (tous les gardiens y sont des carrés).
// Une vraie égalité passe tous les tests ; on mesure la profondeur à laquelle une fausse paire échoue.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef unsigned long long u64;
int P[8]={2,3,5,7,11,13,17,19};
u64 B; u64 *U; int *Mk; long n=0,cap=1<<16;
void gen(int i,u64 v,int m){ if(i==8){ if(n==cap){cap*=2;U=realloc(U,cap*8);Mk=realloc(Mk,cap*4);} U[n]=v;Mk[n]=m;n++;return;}
  u64 x=v; int mm=m; while(1){ gen(i+1,x,mm); if(x>B/P[i])break; x*=P[i]; mm=m|(1<<i);} }
u64 pw(u64 b,u64 e,u64 m){u64 r=1;b%=m;while(e){if(e&1)r=(unsigned __int128)r*b%m;b=(unsigned __int128)b*b%m;e>>=1;}return r;}
int isS(u64 x){ for(int i=0;i<8;i++) while(x%P[i]==0) x/=P[i]; return x==1; }
int main(int argc,char**argv){ B=strtoull(argv[1],0,10); int R=atoi(argv[2]);
  U=malloc(cap*8); Mk=malloc(cap*4); gen(0,1,0);
  // premiers d'indice ≥ 2 : tous les gardiens sont des carrés
  u64 Q[200]; int nq=0;
  for(u64 q=23; nq<R; q+=2){ int pr=1; for(u64 d=3;d*d<=q;d+=2) if(q%d==0){pr=0;break;} if(!pr) continue;
    int ok=1; for(int i=0;i<8;i++) if(pw(P[i],(q-1)/2,q)!=1){ok=0;break;} if(ok) Q[nq++]=q; }
  long depth[201]={0}; long pairs=0, sol=0, passall=0;
  for(long i=0;i<n;i++) for(long j=0;j<n;j++){ u64 a=U[j], c=U[i]; if(a>=c) continue; if(Mk[i]&Mk[j]) continue; if(c>B) continue;
      if(a==1 && c==1) continue;
      pairs++; u64 b=c-a; int d=0;
      for(;d<nq;d++){ u64 q=Q[d]; u64 r=(b%q)*pw(c%q,q-2,q)%q; if(r==0 || pw(r,(q-1)/2,q)!=1) break; }
      depth[d]++;
      if(d==nq){ passall++; if(isS(b)) sol++; else if(getenv("DUMPF")) printf("F %llu %llu %llu\n",a,b,c); }
  }
  printf("B = %.0e : %ld S-unités, %ld paires (a, c) premières entre elles ; %d premiers d'indice 2 (de %llu à %llu)\n",(double)B,n,pairs,nq,Q[0],Q[nq-1]);
  long surv=pairs; for(int d=0; d<=nq; d++){ if(d%4==0 || d==nq) printf("  après %2d premiers : %ld survivantes (×2^%d = %.0f)\n",d,surv,d,(double)surv*(1ULL<<d)); surv-=depth[d]; if(surv<=0 && d<nq){printf("  après %2d premiers : 0 survivante en dehors des vraies égalités ? \n",d+1);} }
  printf("  passent les %d tests : %ld, dont %ld vraies égalités (b S-unité)\n",nq,passall,sol);
}
