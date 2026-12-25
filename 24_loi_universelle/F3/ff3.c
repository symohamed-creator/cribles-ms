// F_3[T] : polynomes unitaires de degre n, irreductibles ; 64 classes modulo Q = T(T-1)(T-2)(T^2+1) ;
// intervalles courts I(A;h) = A + {deg <= h} (blocs de 3^(h+1) codes consecutifs) ; sommes et produits croises.
// Aussi : course des « deux rayons » : f(0) = 1 ou 2 (module T), et caractere quadratique modulo T^2+1.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int n;
// reduit r (deg < 2n+1) modulo f unitaire de degre n ; r en place, longueur L
static void modq(int *r,int L,const int*f){ for(int d=L-1;d>=n;d--){ int c=r[d]%3; if(c){ for(int i=0;i<n;i++) r[d-n+i]=(r[d-n+i]+3*3-c*f[i])%3; } r[d]=0; } }
static int degp(const int*a,int L){ for(int i=L-1;i>=0;i--) if(a[i]%3) return i; return -1; }
static int gcd1(int*a,int la,int*b,int lb){ // pgcd == 1 ? (copies)
  int A[40],B[40]; memcpy(A,a,sizeof(int)*la); memcpy(B,b,sizeof(int)*lb); int da=degp(A,la), db=degp(B,lb);
  for(int i=0;i<la;i++) A[i]=((A[i]%3)+3)%3; for(int i=0;i<lb;i++) B[i]=((B[i]%3)+3)%3;
  while(db>=0){ // A mod B
    int inv = (B[db]==1)?1:2;
    while(da>=db){ int c=(A[da]*inv)%3; for(int i=0;i<=db;i++) A[da-db+i]=(A[da-db+i]+9-c*B[i])%3; da=degp(A,da+1); if(da<0) break; }
    int T[40]; memcpy(T,A,sizeof T); memcpy(A,B,sizeof T); memcpy(B,T,sizeof T); int t=da; da=db; db=t; }
  return da==0; }
static int irred(const int*f){ // f unitaire degre n
  // petits facteurs : racines
  for(int x=0;x<3;x++){ int v=0,p=1; for(int i=0;i<=n;i++){ v=(v+f[i]*p)%3; p=(p*x)%3; } if(v==0) return 0; }
  int R[64][20]; // R[k] = x^(3^k) mod f
  int r[64]; memset(r,0,sizeof r); r[1]=1; // x
  int cur[20]; memset(cur,0,sizeof cur); cur[1]=1; if(n==1) return 1;
  for(int k=1;k<=n;k++){ memset(r,0,sizeof r); for(int i=0;i<n;i++) r[3*i]=cur[i]; modq(r,3*n,f); memcpy(cur,r,sizeof(int)*n); memcpy(R[k],cur,sizeof(int)*n); }
  // x^(3^n) == x ?
  for(int i=0;i<n;i++){ int want=(i==1); if(R[n][i]%3!=want) return 0; }
  int m=n; for(int p=2;p<=m;p++) if(m%p==0){ while(m%p==0) m/=p;
      int g[20]; memcpy(g,R[n/p],sizeof(int)*n); g[1]=(g[1]+2)%3; // - x
      int F[20]; memcpy(F,f,sizeof(int)*(n+1));
      if(degp(g,n)<0) return 0; if(!gcd1(F,n+1,g,n)) return 0; }
  return 1; }
static int m27(int a,int b){ // produit dans F27 = F3[T]/(T^3 - T + 1), elements a0+3a1+9a2
  int A[3]={a%3,(a/3)%3,a/9}, B[3]={b%3,(b/3)%3,b/9}, r[5]={0};
  for(int i=0;i<3;i++) for(int j=0;j<3;j++) r[i+j]+=A[i]*B[j];
  for(int d=4;d>=3;d--){ int c=r[d]%3; r[d]=0; r[d-2]+=c; r[d-3]+=2*c; } // T^3 = T - 1
  return (r[0]%3)+3*(r[1]%3)+9*(r[2]%3); }
int main(int argc,char**argv){ n=atoi(argv[1]); int hp=atoi(argv[2]);
  int chi27[27]; chi27[0]=0; for(int x=1;x<27;x++){ int p=1; for(int k=0;k<13;k++) p=m27(p,x); chi27[x]=(p==1)?1:-1; }
  int xp[40]; xp[0]=1; for(int i=1;i<=n;i++) xp[i]=m27(xp[i-1],3); // T^i mod P3
  long long r3[2]={0};
  long long N=1; for(int i=0;i<n;i++) N*=3; long long B=1; for(int i=0;i<hp;i++) B*=3; long long NI=N/B;
  // log discret dans F9* : generateur g = 1+i ; element (a + b i)
  int lg[9]; { int a=1,b=0; for(int j=0;j<8;j++){ lg[a+3*b]=j; int na=(a-b+9)%3, nb=(a+b)%3; a=na; b=nb; } }
  static double S1[64], S2[64][64]; long long cnt[64]; memset(cnt,0,sizeof cnt);
  long long tot=0; long long r0[3]={0}, rq[2]={0};
  int f[20]; int X[64];
  for(long long blk=0;blk<NI;blk++){ memset(X,0,sizeof X);
    for(long long j=0;j<B;j++){ long long c=blk*B+j; for(int i=0;i<n;i++){ f[i]=c%3; c/=3; } f[n]=1;
      if(!irred(f)) continue; tot++;
      int a0=f[0], a1=0,a2=0, re=0,im=0;
      for(int i=0;i<=n;i++){ a1=(a1+f[i])%3; a2=(a2+((i&1)?2:1)*f[i])%3; int s=((i/2)&1)?2:1; if(i%2==0) re=(re+s*f[i])%3; else im=(im+s*f[i])%3; }
      if(n<3){ if(!a0||!a1||!a2||(!re&&!im)) continue; }
      int cls = (a0-1) + 2*(a1-1) + 4*(a2-1) + 8*lg[re+3*im];
      { int v=0; for(int i=0;i<=n;i++) if(f[i]){ int t=xp[i]; int t0=t%3,t1=(t/3)%3,t2=t/9; int c=f[i]; int a=(v%3+c*t0)%3, b=((v/3)%3+c*t1)%3, d=(v/9+c*t2)%3; v=a+3*b+9*d; }
        if(v) r3[chi27[v]>0?0:1]++; }
      X[cls]++; cnt[cls]++; r0[a0]++; rq[lg[re+3*im]&1]++; }
    for(int a=0;a<64;a++){ S1[a]+=X[a]; for(int b=0;b<64;b++) S2[a][b]+=(double)X[a]*X[b]; } }
  printf("n %d hp %d intervalles %lld irreductibles %lld\n",n,hp,NI,tot);
  printf("rayonT %lld %lld rayonQ %lld %lld rayon3 %lld %lld\n",r0[1],r0[2],rq[0],rq[1],r3[0],r3[1]);
  for(int a=0;a<64;a++){ printf("S1 %d %.0f\n",a,S1[a]); }
  for(int a=0;a<64;a++){ printf("S2 %d",a); for(int b=0;b<64;b++) printf(" %.0f",S2[a][b]); printf("\n"); }
}
