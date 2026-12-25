/* Banc d'essai des tests de primalité sur 64 bits : division, Miller–Rabin déterministe (7 bases), BPSW,
   test de la roue (version de l'article) et test de la roue optimisé (Montgomery, carrés symétriques, filtre MR base 2).
   usage : ./bench64 nombre_de_tirages graine */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
typedef unsigned __int128 u128; typedef uint64_t u64;
static inline u64 mulmod(u64 a,u64 b,u64 n){ return (u128)a*b%n; }
static inline u64 addm(u64 a,u64 b,u64 n){ u64 s=a+b; return (s<a||s>=n)? s-n : s; }
static inline u64 subm(u64 a,u64 b,u64 n){ return a>=b? a-b : a+(n-b); }
static u64 powmod(u64 a,u64 e,u64 n){ u64 r=1; a%=n; while(e){ if(e&1)r=mulmod(r,a,n); a=mulmod(a,a,n); e>>=1;} return r; }
/* ---------- Montgomery ---------- */
typedef struct { u64 n, ninv, r2; } mont;
static mont mk(u64 n){ mont m; m.n=n; u64 x=n; for(int i=0;i<6;i++) x*=2-n*x; m.ninv=x; u128 r=((u128)1<<64)%n; m.r2=(u64)((r*r)%n); return m; }
static inline u64 redc(const mont*m,u128 t){ u64 q=(u64)t*m->ninv; u64 h=(u64)(((u128)q*m->n)>>64); u64 th=(u64)(t>>64); return th>=h? th-h : th+m->n-h; }
static inline u64 mm(const mont*m,u64 a,u64 b){ return redc(m,(u128)a*b); }
static inline u64 tom(const mont*m,u64 a){ return mm(m,a%m->n,m->r2); }
/* ---------- division ---------- */
static int td(u64 n){ if(n<2)return 0; if(n%2==0)return n==2; if(n%3==0)return n==3; for(u64 d=5;d*d<=n;d+=6){ if(n%d==0||n%(d+2)==0)return 0;} return 1; }
/* ---------- Miller–Rabin ---------- */
static int sprp(u64 n,u64 a){ a%=n; if(!a)return 1; u64 d=n-1; int s=0; while(!(d&1)){d>>=1;s++;}
  u64 x=powmod(a,d,n); if(x==1||x==n-1)return 1; for(int i=1;i<s;i++){ x=mulmod(x,x,n); if(x==n-1)return 1; } return 0; }
static int sp_small(u64 n,int*r){ static const int P[]={2,3,5,7,11,13,17,19,23,29,31,37}; for(int i=0;i<12;i++){ if(n%P[i]==0){*r=(n==(u64)P[i]);return 1;} } return 0; }
static int mr7(u64 n){ int r; if(n<2)return 0; if(sp_small(n,&r))return r; static const u64 B[]={2,325,9375,28178,450775,9780504,1795265022};
  for(int i=0;i<7;i++) if(!sprp(n,B[i]))return 0; return 1; }
/* ---------- BPSW (MR base 2 + Lucas fort, Selfridge) ---------- */
static int jacobi(int64_t a,u64 n){ int s=1; u64 b= a>=0? (u64)a%n : (n-((u64)(-a))%n)%n; while(b){ while(!(b&1)){ b>>=1; u64 r=n&7; if(r==3||r==5)s=-s; } u64 t=b;b=n;n=t; if((b&3)==3&&(n&3)==3)s=-s; b%=n; } return n==1?s:0; }
static int issq(u64 n){ u64 r=(u64)__builtin_sqrtl((long double)n); while(r*r>n)r--; while((r+1)*(r+1)<=n)r++; return r*r==n; }
static int lucas(u64 n){ if(issq(n))return 0; int64_t D=5; for(;;){ int j=jacobi(D,n); if(j==-1)break; if(j==0 && (u64)(D<0?-D:D)!=n)return 0; D= D>0? -(D+2): -D+2; }
  u64 P=1; int64_t Q=(1-D)/4; u64 Qm= Q>=0? (u64)Q%n : n-((u64)(-Q))%n, Dm= D>=0? (u64)D%n : n-((u64)(-D))%n;
  u64 d=n+1; int s=0; while(!(d&1)){d>>=1;s++;}
  u64 U=0,V=2,Qk=1; /* calcul de U_d, V_d par la gauche */
  int bits=64-__builtin_clzll(d); U=1;V=P;Qk=Qm;
  u64 inv2=(n+1)/2;
  for(int i=bits-2;i>=0;i--){ U=mulmod(U,V,n); V=subm(mulmod(V,V,n),addm(Qk,Qk,n),n); Qk=mulmod(Qk,Qk,n);
    if((d>>i)&1){ u64 U2=mulmod(addm(mulmod(P,U,n),V,n),inv2,n); u64 V2=mulmod(addm(mulmod(Dm,U,n),mulmod(P,V,n),n),inv2,n); U=U2;V=V2; Qk=mulmod(Qk,Qm,n);} }
  if(U==0||V==0)return 1; for(int r=1;r<s;r++){ V=subm(mulmod(V,V,n),addm(Qk,Qk,n),n); Qk=mulmod(Qk,Qk,n); if(V==0)return 1; } return 0; }
static int bpsw(u64 n){ int r; if(n<2)return 0; if(sp_small(n,&r))return r; return sprp(n,2)&&lucas(n); }
/* ---------- test de la roue, version de l'article ---------- */
static int R; static u64 NN;
static void mulp(u64*a,u64*b,u64*c){ u64 t[64]; for(int i=0;i<R;i++)t[i]=0;
  for(int i=0;i<R;i++){ if(!a[i])continue; for(int j=0;j<R;j++){ int k=i+j; if(k>=R)k-=R; t[k]=(t[k]+(u128)a[i]*b[j])%NN; } } memcpy(c,t,R*sizeof(u64)); }
static int choixr(u64 n){ static const int pr[]={3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61}; for(int i=0;i<17;i++){ u64 p=pr[i],m=n%p; if(m && (m*m)%p!=1) return (int)p; } return 0; }
static int roue(u64 n){ int r0; if(n<2)return 0; if(sp_small(n,&r0))return r0; int r=choixr(n); if(!r)return -1;
  R=r; NN=n; u64 b[64]={0},a[64]={0}; b[0]=n-1; b[1]=1; a[0]=1;
  for(u64 e=n;e;e>>=1){ if(e&1)mulp(a,b,a); mulp(b,b,b); }
  u64 w[64]={0}; w[n%r]=1; w[0]=subm(w[0],1,n); for(int i=0;i<r;i++)if(a[i]!=w[i])return 0; return 1; }
/* ---------- test de la roue optimisé ---------- */
static void sqrm(const mont*m,int r,const u64*a,u64*c){ u128 acc[64]; for(int k=0;k<r;k++)acc[k]=0;
  for(int i=0;i<r;i++){ u64 ai=a[i]; if(!ai)continue; int k=2*i; if(k>=r)k-=r; acc[k]+=mm(m,ai,ai);
    u64 a2=addm(ai,ai,m->n); int kk=2*i+1; if(kk>=r)kk-=r;
    for(int j=i+1;j<r;j++,kk++){ if(kk>=r)kk-=r; acc[kk]+=mm(m,a2,a[j]); } }
  u64 R1=(u64)(((u128)1<<64)%m->n);
  for(int k=0;k<r;k++){ u64 hi=(u64)(acc[k]>>64), lo=(u64)acc[k]; u128 x=(u128)hi*R1+lo; while(x>=m->n) { if(x>>64){ u64 h2=(u64)(x>>64); x=(u128)h2*R1+(u64)x; } else x-=m->n; } c[k]=(u64)x; } }
static int roue_opt(u64 n){ int r0; if(n<2)return 0; if(sp_small(n,&r0))return r0;
  if(!sprp(n,2))return 0;                       /* filtre : un composé sur ~10^... passe MR base 2 */
  int r=choixr(n); if(!r)return -1; mont m=mk(n);
  /* (x-1)^n par la méthode « multiplier par (x-1) » : multiplier par x-1 est un décalage et une soustraction, sans produit */
  u64 a[64]={0}; a[0]=tom(&m,1); u64 one=a[0];
  int bits=64-__builtin_clzll(n);
  for(int i=bits-1;i>=0;i--){ if(i<bits-1) sqrm(&m,r,a,a);
    if((n>>i)&1){ u64 t[64]; for(int k=0;k<r;k++){ u64 prev=a[(k+r-1)%r]; u64 cur=a[k]; t[k]=subm(prev,cur,m.n); } memcpy(a,t,r*sizeof(u64)); } }
  /* a = (x-1)^n ; comparer à x^(n mod r) - 1 */
  u64 w[64]={0}; w[n%r]=one; w[0]=subm(w[0],one,m.n);
  for(int i=0;i<r;i++) if(a[i]!=w[i])return 0; return 1; }
/* ---------- roue modulo Phi_r (dimension r-1 au lieu de r) ---------- */
static void sqphi(const mont*m,int r,const u64*a,u64*c){ int d=r-1; u128 acc[128]; for(int k=0;k<2*d;k++)acc[k]=0;
  for(int i=0;i<d;i++){ u64 ai=a[i]; if(!ai)continue; acc[2*i]+=mm(m,ai,ai); u64 a2=addm(ai,ai,m->n); for(int j=i+1;j<d;j++) acc[i+j]+=mm(m,a2,a[j]); }
  u64 R1=(u64)(((u128)1<<64)%m->n); u64 t[128];
  for(int k=0;k<2*d-1;k++){ u64 hi=(u64)(acc[k]>>64), lo=(u64)acc[k]; u128 x=(u128)hi*R1+lo; while(x>=m->n){ if(x>>64){ u64 h2=(u64)(x>>64); x=(u128)h2*R1+(u64)x; } else x-=m->n; } t[k]=(u64)x; }
  for(int k=r;k<2*d-1;k++) t[k-r]=addm(t[k-r],t[k],m->n);            /* x^k = x^(k-r) */
  u64 top= (2*d-1>d)? t[d]:0;                                           /* coefficient de x^(r-1) */
  for(int k=0;k<d;k++) c[k]=subm(t[k],top,m->n); }
static int roue_phi(u64 n){ int r0; if(n<2)return 0; if(sp_small(n,&r0))return r0; if(!sprp(n,2))return 0;
  int r=choixr(n); if(!r)return -1; int d=r-1; mont m=mk(n); u64 one=tom(&m,1);
  u64 a[64]={0}; a[0]=one; int bits=64-__builtin_clzll(n);
  for(int i=bits-1;i>=0;i--){ if(i<bits-1) sqphi(&m,r,a,a);
    if((n>>i)&1){ /* (x-1)a : décalage, x^(r-1) = -(1+...+x^(r-2)) */ u64 sh[64]; u64 top=a[d-1]; sh[0]=0; for(int k=1;k<d;k++)sh[k]=a[k-1];
      for(int k=0;k<d;k++){ sh[k]=subm(sh[k],top,m.n); sh[k]=subm(sh[k],a[k],m.n);} memcpy(a,sh,d*8); } }
  u64 w[64]={0}; int e=n%r; if(e<d) w[e]=one; else for(int k=0;k<d;k++) w[k]=subm(w[k],one,m.n); w[0]=subm(w[0],one,m.n);
  for(int k=0;k<d;k++) if(a[k]!=w[k]) return 0; return 1; }
/* ---------- banc ---------- */
static u64 X; static u64 rnd(void){ X^=X<<13;X^=X>>7;X^=X<<17; return X; }
typedef int (*test)(u64);
static double chrono(test f,u64*v,int k,int*acc){ clock_t t=clock(); int s=0; for(int i=0;i<k;i++) s+=f(v[i])==1; *acc=s; return (double)(clock()-t)/CLOCKS_PER_SEC/k*1e6; }
int main_bench(int c,char**v){ int K=atoi(v[1]); X=strtoull(v[2],0,10)|1;
  u64 *imp=malloc(K*8),*pre=malloc(K*8); int np=0;
  for(int i=0;i<K;i++) imp[i]=rnd()|1|((u64)1<<63);
  while(np<K){ u64 x=rnd()|1|((u64)1<<63); if(mr7(x)) pre[np++]=x; }
  /* accord des tests */
  long des=0; for(int i=0;i<K;i++){ int a=mr7(imp[i]),b=bpsw(imp[i]),d=roue(imp[i]),e=roue_opt(imp[i]),f=roue_phi(imp[i]); if(a!=b||a!=d||a!=e||a!=f)des++; }
  printf("nombres de 64 bits : %d impairs au hasard, %d premiers ; désaccords entre tests : %ld\n",K,K,des);
  const char*nom[]={"Miller–Rabin (7 bases)","BPSW","roue (article)","roue optimisée","roue modulo Phi_r"}; test T[]={mr7,bpsw,roue,roue_opt,roue_phi};
  for(int t=0;t<5;t++){ int a1,a2; double x1=chrono(T[t],imp,K,&a1), x2=chrono(T[t],pre,K,&a2); printf("%-24s  impairs %8.3f µs   premiers %8.3f µs   (%d, %d acceptés)\n",nom[t],x1,x2,a1,a2); }
  int a1; double x1=chrono(td,imp,K/100,&a1); printf("%-24s  impairs %8.3f µs   (échantillon)\n","division",x1);
  /* répartition de r */
  int H[64]={0}; for(int i=0;i<K;i++) H[choixr(pre[i])]++; printf("roue r pour les premiers :"); for(int r=0;r<64;r++) if(H[r]) printf(" r=%d:%d",r,H[r]); printf("\n");
}
int main(){ u64 B=20000000; char*s=calloc(B+1,1); for(u64 i=2;i*i<=B;i++) if(!s[i]) for(u64 j=i*i;j<=B;j+=i) s[j]=1;
  long bad=0; for(u64 n=5;n<=B;n+=2){ int t=roue_phi(n); if(t!=!s[n]) bad++; } printf("roue modulo Phi_r jusqu'à %llu : %ld erreurs\n",(unsigned long long)B,bad); }
