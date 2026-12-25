// Brocard des rayons chez les polynômes de F_q[x] (q premier impair).
// Rayon d'un polynôme f : f(0) carré non nul (+) ou non-carré (−) dans F_q ; f(0) = 0 : gardien x, mort.
// Pour chaque irréductible unitaire P de degré k, fenêtre W(P) = { P² + g : deg g < k } (taille q^k = |P| = √|P²|).
// On compte les irréductibles de W(P) sur chaque rayon et on retient le minimum sur tous les P.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int q;
typedef struct { int d; int c[32]; } poly; // c[0..d], unitaire si c[d]=1
static void norm(poly*a){ while(a->d>0 && a->c[a->d]==0) a->d--; }
static int inv(int a){ int r=1,e=q-2; long b=a; while(e){ if(e&1) r=(int)((long)r*b%q); b=b*b%q; e>>=1;} return r; }
static void mod(poly*a,const poly*m){ // a := a mod m
  while(a->d>=m->d && !(a->d==0 && a->c[0]==0)){ int lc=a->c[a->d]*inv(m->c[m->d])%q; int s=a->d-m->d;
    for(int i=0;i<=m->d;i++) a->c[s+i]=((a->c[s+i]-lc*m->c[i])%q+q)%q; if(a->d==0){break;} norm(a); if(a->d<m->d)break; }
  norm(a);
}
static void mulmod(const poly*a,const poly*b,const poly*m,poly*r){ poly t; t.d=a->d+b->d; memset(t.c,0,sizeof t.c);
  for(int i=0;i<=a->d;i++) if(a->c[i]) for(int j=0;j<=b->d;j++) t.c[i+j]=(t.c[i+j]+a->c[i]*b->c[j])%q; norm(&t); mod(&t,m); *r=t; }
static void powq(const poly*a,const poly*m,poly*r){ poly res={0,{1}}, b=*a; int e=q; while(e){ if(e&1) mulmod(&res,&b,m,&res); mulmod(&b,&b,m,&b); e>>=1;} *r=res; }
static int iszero(const poly*a){return a->d==0&&a->c[0]==0;}
static void gcdp(poly a,poly b,poly*r){ while(!iszero(&b)){ poly t=a; mod(&t,&b); a=b; b=t; } *r=a; }
static int irred(const poly*f){ int n=f->d; if(n==1) return 1; if(f->c[0]==0) return 0;
  poly x={1,{0,1}}, y=x; poly X[33]; X[0]=x;
  for(int i=1;i<=n;i++){ powq(&y,f,&y); X[i]=y; }
  // x^{q^n} == x ?
  poly t=X[n]; if(!(t.d==1&&t.c[1]==1&&t.c[0]==0)) return 0;
  for(int r=2;r<=n;r++){ if(n%r) continue; int pr=1; for(int s=2;s*s<=r;s++) if(r%s==0) pr=0; if(!pr) continue;
    poly u=X[n/r]; u.c[1]=(u.d>=1? (u.c[1]-1+q)%q : (q-1)); if(u.d<1){u.d=1;} norm(&u);
    poly g; gcdp(*f,u,&g); if(g.d>0) return 0; }
  return 1;
}
int main(int argc,char**argv){
  q=atoi(argv[1]); int kmax=atoi(argv[2]);
  int sq[256]={0}; for(int x=1;x<q;x++) sq[x*x%q]=1;
  for(int k=1;k<=kmax;k++){
    long nP=0; int best=1<<30; long under2=0; double mean=0; long Ptot=1; for(int i=0;i<k;i++) Ptot*=q;
    for(long code=0; code<Ptot; code++){ poly P; P.d=k; long c=code; for(int i=0;i<k;i++){P.c[i]=c%q;c/=q;} P.c[k]=1;
      if(!irred(&P)) continue; nP++;
      poly S; S.d=2*k; memset(S.c,0,sizeof S.c); for(int i=0;i<=k;i++) for(int j=0;j<=k;j++) S.c[i+j]=(S.c[i+j]+P.c[i]*P.c[j])%q;
      int cnt[2]={0,0};
      for(long g=0; g<Ptot; g++){ poly f=S; long c2=g; for(int i=0;i<k;i++){ f.c[i]=(S.c[i]+c2%q)%q; c2/=q; }
        if(f.c[0]==0) continue; if(irred(&f)) cnt[sq[f.c[0]]?0:1]++; }
      int m=cnt[0]<cnt[1]?cnt[0]:cnt[1]; if(m<best)best=m; if(m<2)under2++; mean+=cnt[0]+cnt[1];
    }
    double att=(double)Ptot/(2*k)*(q-1)/(2.0*q);
    printf("q=%2d k=%d (degre %d) : %ld irreductibles P ; minimum par rayon %d ; fenetres en echec %ld ; attendu par rayon %.1f\n",q,k,2*k,nP,best,under2,att);
    fflush(stdout);
  }
}
