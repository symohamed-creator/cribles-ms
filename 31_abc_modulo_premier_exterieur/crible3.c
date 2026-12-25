// Crible des colonnes extérieures avec des premiers d'indice d (tous les gardiens ≤ 19 sont des puissances d-ièmes mod q), d dans une liste.
#include <stdio.h>
#include <stdlib.h>
typedef unsigned long long u64;
int P[8]={2,3,5,7,11,13,17,19};
u64 B; u64 *U; int *Mk; long n=0,cap=1<<16;
void gen(int i,u64 v,int m){ if(i==8){ if(n==cap){cap*=2;U=realloc(U,cap*8);Mk=realloc(Mk,cap*4);} U[n]=v;Mk[n]=m;n++;return;}
  u64 x=v; int mm=m; while(1){ gen(i+1,x,mm); if(x>B/P[i])break; x*=P[i]; mm=m|(1<<i);} }
u64 pw(u64 b,u64 e,u64 m){u64 r=1;b%=m;while(e){if(e&1)r=(unsigned __int128)r*b%m;b=(unsigned __int128)b*b%m;e>>=1;}return r;}
int isS(u64 x){ for(int i=0;i<8;i++) while(x%P[i]==0) x/=P[i]; return x==1; }
int isprime(u64 q){ if(q<2)return 0; for(u64 d=2;d*d<=q;d++) if(q%d==0) return 0; return 1; }
int main(int argc,char**argv){ B=strtoull(argv[1],0,10); int per=atoi(argv[2]); int nd=argc-3; int D[8]; for(int i=0;i<nd;i++) D[i]=atoi(argv[3+i]);
  U=malloc(cap*8); Mk=malloc(cap*4); gen(0,1,0);
  u64 Q[400]; int Qd[400]; int nq=0;
  for(int k=0;k<nd;k++){ int d=D[k], got=0;
    for(u64 q=d+1; got<per; q+=d){ if(!isprime(q)) continue; int ok=1; for(int i=0;i<8;i++) if(pw(P[i],(q-1)/d,q)!=1){ok=0;break;} if(ok){Q[nq]=q;Qd[nq]=d;nq++;got++;} }
    printf("indice %d : %d premiers, de %llu à %llu\n",d,per,Q[nq-per],Q[nq-1]); }
  long pairs=0, pass=0, sol=0; u64 ex[3]={0,0,0};
  for(long i=0;i<n;i++) for(long j=0;j<n;j++){ u64 a=U[j], c=U[i]; if(a>=c || (Mk[i]&Mk[j])) continue;
      pairs++; u64 b=c-a; int d=0;
      for(;d<nq;d++){ u64 q=Q[d]; u64 r=(b%q)*pw(c%q,q-2,q)%q; if(r==0 || pw(r,(q-1)/Qd[d],q)!=1) break; }
      if(d==nq){ pass++; if(isS(b)) sol++; else if(!ex[2]){ex[0]=a;ex[1]=b;ex[2]=c;} } }
  printf("B = %.0e : %ld paires ; passent tous les tests : %ld, dont %ld vraies égalités et %ld fausses",(double)B,pairs,pass,sol,pass-sol);
  if(ex[2]) printf(" (ex. %llu + %llu = %llu)",ex[0],ex[1],ex[2]); printf("\n");
}
