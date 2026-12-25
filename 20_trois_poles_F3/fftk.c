// K(u,v;h) exact par transformees de Fourier sur (Z/3)^D, en long double.
// h_i = G k_i, deg k_i < D = h-3, P = T^2+1, gardiens : T, T+1, T+2 et P.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
typedef long double R; typedef long double complex Cx;
static int D,N; static int pw3[32];
static void dig(int a,int*c,int n){for(int i=0;i<n;i++){c[i]=a%3;a/=3;}}
static int und(int*c,int n){int r=0;for(int i=n-1;i>=0;i--)r=r*3+c[i];return r;}
static int pmul(int a,int na,int b,int nb){int ca[32]={0},cb[32]={0},cc[64]={0};dig(a,ca,na);dig(b,cb,nb);
  for(int i=0;i<na;i++)if(ca[i])for(int j=0;j<nb;j++)cc[i+j]=(cc[i+j]+ca[i]*cb[j])%3;return und(cc,na+nb-1);}
static int degp(int a){int d=-1;for(int i=0;a;i++){if(a%3)d=i;a/=3;}return d;}
static int resP(int k){ // k mod (T^2+1) puis * G (=T mod P), code a+3b
  int c[32]={0};dig(k,c,D); int a=0,b=0; for(int i=0;i<D;i++){ int s; // T^i mod P : i%4: 1, T, -1, -T
    int r=i%4; if(r==0)a+=c[i]; else if(r==1)b+=c[i]; else if(r==2)a-=c[i]; else b-=c[i]; }
  a=((a%3)+3)%3; b=((b%3)+3)%3; // multiplier par T : (a+bT)T = -b + aT
  int x=((-b)%3+3)%3, y=a; return x+3*y;}
static void fft3(Cx*x,int n,int inv){ // DFT sur (Z/3)^n, x de taille 3^n
  Cx w=-0.5L+(inv?1:-1)*sqrtl(3.0L)/2*I, w2=conjl(w); int M=pw3[n];
  for(int ax=0;ax<n;ax++){int s=pw3[ax];
    for(int base=0;base<M;base++){ if((base/s)%3) continue; Cx a=x[base],b=x[base+s],c=x[base+2*s];
      x[base]=a+b+c; x[base+s]=a+w*b+w2*c; x[base+2*s]=a+w2*b+w*c; }}}
static int negi(int k,int n){int c[32];dig(k,c,n);for(int i=0;i<n;i++)c[i]=(3-c[i])%3;return und(c,n);}
int main(int ac,char**av){int h=atoi(av[1]);D=h-3;pw3[0]=1;for(int i=1;i<32;i++)pw3[i]=pw3[i-1]*3;N=pw3[D];
  // crible : L(k) = prod_{p|k non gardien} (n-2)/(n-3), S2 facteur (n-1)/(n-2), et liste des d sans facteur carre admissibles
  R*L=malloc(N*sizeof(R)),*S2=malloc(N*sizeof(R)),*W=malloc(N*sizeof(R)); char*bad=calloc(N,1); int*ndeg=calloc(N,sizeof(int));
  for(int k=0;k<N;k++){L[k]=1;S2[k]=1;W[k]=1;}
  char*comp=calloc(pw3[D],1); // irreductibilite des unitaires : crible par produits
  // enumerer unitaires de degre e : code c+3^e ; produit de deux unitaires de degres >=1
  for(int e1=1;e1<D;e1++)for(int c1=0;c1<pw3[e1];c1++){int f1=c1+pw3[e1];
     for(int e2=e1;e1+e2<D;e2++)for(int c2=0;c2<pw3[e2];c2++){int f2=c2+pw3[e2]; comp[pmul(f1,e1+1,f2,e2+1)]=1;}}
  int Pc=1+9;
  for(int e=1;e<D;e++)for(int c=0;c<pw3[e];c++){int p=c+pw3[e]; if(comp[p])continue;
     int gard=(e==1)||(p==Pc); R n=powl(3,e); R a=(n-2)/(n-3), b=(n-1)/(n-3), s2=(n-1)/(n-2);
     // multiples p*m, m de degre < D-e (tous, pas seulement unitaires)
     for(int m=1;m<pw3[D-e];m++){int k=pmul(p,e+1,m,D-e); if(gard) continue; L[k]*=a; S2[k]*=s2; }
     // d : on marque les unitaires multiples de p^2 ou de gardiens comme non admissibles, W multiplicatif
     for(int m=0;m<pw3[D-e];m++){ int md=degp(m); if(md<0)continue; // m unitaire seulement pour d
        int cm[32]={0};dig(m,cm,D); if(cm[md]!=1)continue; int k=pmul(p,e+1,m,md+1);
        if(gard) bad[k]=1; else { W[k]*=(b/(a*a*a)-1); if(pmul(p,e+1,1,1)==k){} }
        // facteur carre ?
        if(md>=e){ int ck[32]={0}; } }
     // p^2 | k : marquer
     int p2=pmul(p,e+1,p,e+1); if(2*e<D) for(int m=0;m<pw3[D-2*e];m++){int md=degp(m); if(md<0)continue; int cm[32]={0};dig(m,cm,D); if(cm[md]!=1)continue; bad[pmul(p2,2*e+1,m,md+1)]=1;}
  }
  long double lC3=0,lC2=0; for(int d=2;d<80;d++){long double Ic=0; for(int e=1;e<=d;e++) if(d%e==0){int m=d/e,mu=1,x=e;for(int p=2;p<=x;p++)if(x%p==0){x/=p;if(x%p==0){mu=0;break;}mu=-mu;} Ic+=mu*powl(3,m);} Ic/=d; if(d==2)Ic-=1;
     long double n=powl(3,d); lC3+=Ic*(log1pl(-3/n)-3*log1pl(-1/n)); lC2+=Ic*(log1pl(-2/n)-2*log1pl(-1/n)); }
  R C3=expl(lC3),C2=expl(lC2);
  int*res=malloc(N*sizeof(int)); for(int k=0;k<N;k++)res[k]=resP(k);
  // K3(u,v) = sum_d W(d) sum_{m1!=m2, non nuls} 1[res(d m1)=u]1[res(d m2)=v] L(dm1)L(dm2)L(d(m2-m1))
  static R K3[9][9];
  Cx*buf=malloc(10L*N*sizeof(Cx));
  int nd=0;
  for(int d=1;d<N;d++){ int e=degp(d); int cd[32]={0};dig(d,cd,D); if(cd[e]!=1)continue; if(bad[d])continue; if(e>=D)continue;
     int Dp=D-e, Np=pw3[Dp]; R wd=(d==1)?1:W[d]; nd++;
     int *idx=malloc(Np*sizeof(int)); for(int m=0;m<Np;m++) idx[m]=(m==0)?0:pmul(d,e+1,m,Dp);
     Cx*Hh=buf; for(int m=0;m<Np;m++) Hh[m]=(m==0)?0:L[idx[m]]; fft3(Hh,Dp,0);
     Cx*F[9]; for(int u=1;u<9;u++){F[u]=buf+(long)u*Np; for(int m=0;m<Np;m++) F[u][m]=(m!=0&&res[idx[m]]==u)?L[idx[m]]:0; fft3(F[u],Dp,0);}
     int*ng=malloc(Np*sizeof(int)); for(int x=0;x<Np;x++) ng[x]=negi(x,Dp);
     for(int u=1;u<9;u++)for(int v=1;v<9;v++){ Cx s=0; for(int x=0;x<Np;x++) s+=Hh[x]*F[u][x]*F[v][ng[x]]; K3[u][v]+=wd*creall(s)/Np; }
     free(idx); free(ng); }
  // termes de paires
  static R K2[9][9],CNT[9][9]; R su[9]={0}; for(int k=1;k<N;k++) su[res[k]]+=C2*S2[k];
  long cu[9]={0}; for(int k=1;k<N;k++) cu[res[k]]++;
  R sd[9]={0}; for(int x=1;x<N;x++) sd[res[x]]+=C2*S2[x];
  for(int u=1;u<9;u++)for(int v=1;v<9;v++){ int w=((v%3-u%3+3)%3)+3*((v/3-u/3+3)%3);
     long cnt=cu[u]*cu[v]-(u==v?cu[u]:0); // couples k1!=k2
     R t=su[u]*cu[v]+su[v]*cu[u]; if(u==v) t-=2*su[u]; // retirer k1==k2
     t+= (R)pw3[D-2]*sd[w];      // S2(k2-k1)
     K2[u][v]=t; CNT[u][v]=cnt; }
  printf("h %d C3 %.10Lf C2 %.10Lf nd %d\n",h,C3,C2,nd);
  for(int u=0;u<9;u++){for(int v=0;v<9;v++){ R val=(u&&v)?C3*K3[u][v]-K2[u][v]+2*CNT[u][v]:0; printf("%.10Le ",val);} printf("\n");}
}
