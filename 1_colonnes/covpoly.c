// covpoly.c : covariance entre colonnes pour les polynomes sur F2.
// Polynomes unitaires de degre n ; blocs = polynomes qui partagent les coefficients de degre > h (2^(h+1) polynomes par bloc) ;
// colonnes = restes modulo Q = produit des gardiens, premiers avec Q. Moyenne exhaustive sur TOUS les blocs (aucun tirage).
// Les effectifs, les sommes et le numerateur nb*Sxy - Sx*Sy de chaque covariance sont des entiers exacts ;
// seule la division finale (et la moyenne sur une categorie de paires) passe en virgule flottante.
// Usage : ./covpoly n h P1 P2 [P3 [P4]]   gardiens en hexadecimal : 7 = T^2+T+1, b = T^3+T+1, 13 = T^4+T+1, 25 = T^5+T^2+1
// Compilation : gcc -O3 -o covpoly covpoly.c (GCC ou Clang : __int128 et __builtin_clzll).
// Contraintes : 4 <= n <= 32 ; gardiens irreductibles, distincts, degre total <= 12 ; deg Q <= h+1 < n.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <inttypes.h>
#include <errno.h>
typedef uint64_t u64;

static int deg(u64 a){ return a ? 63-__builtin_clzll(a) : -1; }
static u64 pmod(u64 a,u64 m){ int dm=deg(m); for(int d=deg(a); d>=dm; d=deg(a)) a^=m<<(d-dm); return a; }
static u64 pgcd(u64 a,u64 b){ while(b){ u64 t=pmod(a,b); a=b; b=t; } return a; }
static u64 pmul(u64 a,u64 b){ u64 r=0; while(b){ if(b&1) r^=a; a<<=1; b>>=1; } return r; } // appele seulement si deg(a)+deg(b) <= 63
static int irred(u64 p){ int d=deg(p); if(d<1) return 0; for(u64 g=2; 2*deg(g)<=d; g++) if(pmod(p,g)==0) return 0; return 1; }
static void *alloue(size_t nb, size_t taille){
  if(nb && taille > SIZE_MAX/nb){ fprintf(stderr,"taille memoire trop grande\n"); exit(1); }
  void *p=calloc(nb?nb:1,taille); if(!p){ fprintf(stderr,"memoire insuffisante (%zu x %zu octets)\n",nb,taille); exit(1); } return p;
}
static long lit_entier(const char *s,long min,long max,const char *nom){
  char *fin; errno=0; long v=strtol(s,&fin,10);
  if(errno||fin==s||*fin||v<min||v>max){ fprintf(stderr,"%s invalide : \"%s\" (attendu entre %ld et %ld)\n",nom,s,min,max); exit(1); } return v;
}
static u64 lit_hexa(const char *s){
  char *fin; errno=0; if(s[0]=='-'){ fprintf(stderr,"gardien invalide : \"%s\"\n",s); exit(1); }
  unsigned long long v=strtoull(s,&fin,16);
  if(errno||fin==s||*fin||v<2||v>=(1ULL<<13)){ fprintf(stderr,"gardien invalide : \"%s\" (hexadecimal, degre 1 a 12)\n",s); exit(1); } return (u64)v;
}

int main(int argc,char**argv){
  if(argc<5||argc>7){ fprintf(stderr,"usage : %s n h P1 P2 [P3 [P4]]\n",argv[0]); return 1; }
  int n=(int)lit_entier(argv[1],4,32,"n");
  int h=(int)lit_entier(argv[2],0,n-2,"h");
  int ng=argc-3; u64 G[4], Q=1;
  for(int i=0;i<ng;i++){
    G[i]=lit_hexa(argv[3+i]);
    if(!irred(G[i])){ fprintf(stderr,"gardien %" PRIx64 " non irreductible\n",G[i]); return 1; }
    for(int j=0;j<i;j++) if(G[i]==G[j]){ fprintf(stderr,"gardiens identiques\n"); return 1; }
    if(deg(Q)+deg(G[i])>12){ fprintf(stderr,"degre total des gardiens > 12 : trop de colonnes\n"); return 1; }
    Q=pmul(Q,G[i]);
  }
  int dq=deg(Q);
  if(h+1<dq){ fprintf(stderr,"il faut deg Q <= h+1 (chaque bloc contient toutes les classes modulo Q)\n"); return 1; }
  u64 NQ=(u64)1<<dq, size=(u64)1<<n;

  // crible : bit i de comp = le polynome T^n + i est reductible
  unsigned char *comp=alloue(size/8+1,1);
  int dmax=n/2; u64 ssz=(u64)1<<(dmax+1); unsigned char *sc=alloue(ssz,1);   // petits polynomes reductibles
  for(u64 p=2;p<ssz;p++){
    if(sc[p]) continue;
    int d=deg(p);
    for(u64 g=2; deg(g)+d<=dmax; g++) sc[pmul(p,g)]=1;
    int e=n-d; u64 prod=p<<e, cnt=(u64)1<<e;           // multiples p*g de degre n, g parcouru en code de Gray
    for(u64 i=0;;){ u64 idx=prod^size; comp[idx>>3]|=(unsigned char)(1u<<(idx&7)); i++; if(i==cnt) break; prod^=p<<__builtin_ctzll(i); }
  }

  int *col=alloue(NQ,sizeof(int)); int nc=0; u64 *rs=alloue(NQ,sizeof(u64));
  for(u64 r=0;r<NQ;r++){ col[r]=-1; if(deg(pgcd(Q,r))==0){ col[r]=nc; rs[nc++]=r; } }
  u64 nb=(u64)1<<(n-h-1);
  if(nb>SIZE_MAX/(size_t)nc){ fprintf(stderr,"trop de blocs x colonnes\n"); return 1; }
  uint32_t *cnt=alloue((size_t)(nb*(u64)nc),sizeof(uint32_t)); u64 np=0;
  u64 tm=pmod(size,Q); u64 *RL=alloue(65536,sizeof(u64)), *RH=alloue(65536,sizeof(u64));
  for(u64 i=0;i<65536;i++){ RL[i]=pmod(i,Q); RH[i]=pmod(i<<16,Q)^tm; }   // reste lineaire : bits bas ^ bits hauts ^ T^n
  for(u64 i=0;i<size;i++) if(!((comp[i>>3]>>(i&7))&1)){ int c=col[RL[i&0xFFFF]^RH[i>>16]]; if(c>=0){ cnt[(i>>(h+1))*(u64)nc+c]++; np++; } }

  u64 *S=alloue(nc,sizeof(u64)), *SS=alloue((size_t)nc*nc,sizeof(u64));   // sommes exactes : SS <= nb * (2^(h+1))^2 = 2^(n+h+1) <= 2^63
  for(u64 b=0;b<nb;b++){ uint32_t *x=cnt+b*(u64)nc; for(int i=0;i<nc;i++){ S[i]+=x[i]; for(int j=i;j<nc;j++) SS[(size_t)i*nc+j]+=(u64)x[i]*x[j]; } }
  #define COV(i,j) ((double)((__int128)nb*(__int128)SS[(size_t)(i)*nc+(j)]-(__int128)S[i]*(__int128)S[j])/((double)nb*(double)nb))
  double m=(double)np/(double)nb/nc;
  printf("F2[T] degre n=%d, blocs de %" PRIu64 " polynomes (%" PRIu64 " blocs), Q de degre %d, %d colonnes, %" PRIu64 " premiers, moyenne/colonne %.2f\n",
         n,(u64)1<<(h+1),nb,dq,nc,np,m);
  double vd=0; for(int i=0;i<nc;i++) vd+=COV(i,i)/m;
  printf("  meme colonne : variance/moyenne %.4f\n",vd/nc);
  for(int mask=0; mask<(1<<ng)-1; mask++){     // mask = gardiens qui divisent b - a
    double s=0,mn=1e9,mx=-1e9; long k=0;
    for(int i=0;i<nc;i++) for(int j=i+1;j<nc;j++){
      u64 d=rs[i]^rs[j]; int mk=0; for(int g=0;g<ng;g++) if(pmod(d,G[g])==0) mk|=1<<g;
      if(mk==mask){ double v=COV(i,j)/m; s+=v; if(v<mn) mn=v; if(v>mx) mx=v; k++; }
    }
    if(!k) continue;
    int nd=0,last=-1; for(int g=0;g<ng;g++) if(!((mask>>g)&1)){ nd++; last=g; }
    if(nd==1){ int d=deg(G[last]);
      printf("  colonnes qui different par 1 gardien (degre %d) : %ld paires, cov/moy %+.5f [%+.4f ; %+.4f] ; formule -d/((2^d-1) n) = %+.5f\n",
             d,k,s/k,mn,mx,-(double)d/(((1<<d)-1)*(double)n));
    } else printf("  colonnes qui different par %d gardiens : %ld paires, cov/moy %+.5f [%+.4f ; %+.4f] ; formule 0\n",nd,k,s/k,mn,mx);
  }
  return 0;
}
