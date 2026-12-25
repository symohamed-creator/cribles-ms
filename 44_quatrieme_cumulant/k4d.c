/* Loi d'ordre 4 selon le niveau du crible : entiers du rayon 6k+1 de [X,2X] sans facteur premier 5 <= p <= z,
   comptes dans des fenetres de longueur h = sqrt(X) (pas h/8). Pour z = sqrt(2X+h), ce sont les premiers. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
typedef long long ll;
int main(int c,char**v){ double X=atof(v[1]); ll Xl=(ll)X, h=(ll)sqrt(X); ll s=h/8; h=8*s;
 ll n0=Xl+((1-Xl%6)+6)%6; ll top=2*Xl+h; ll M=(top-n0)/6+1;
 unsigned char*a=calloc(M,1);
 ll zmax=(ll)sqrt((double)top)+1; char*cp=calloc(zmax+1,1); for(ll i=2;i*i<=zmax;i++) if(!cp[i]) for(ll j=i*i;j<=zmax;j+=i)cp[j]=1;
 ll Z[8]={7,31,97,1009,10007,zmax,0}; int nz=6; int iz=0;
 int *pre=malloc(sizeof(int)*(M+1));
 printf("X=%g h=%lld\n   z       densite   moyenne   Var/moyenne   aplatissement   mesure Var/Poisson*(ln z) \n",X,h);
 for(ll p=5;p<=zmax;p++){ if(cp[p]) continue;
   /* n = n0+6i divisible par p : 6i = -n0 mod p */
   ll inv=1; { ll r=6%p,e=p-2; ll b=r; inv=1; while(e){ if(e&1) inv=inv*b%p; b=b*b%p; e>>=1; } }
   ll i0=((p-(n0%p))%p)*inv%p; for(ll i=i0;i<M;i+=p) if(n0+6*i!=p) a[i]=1;
   while(iz<nz && (p==Z[iz] || (iz==nz-1 && p>=zmax-0) || (p<zmax && cp[p]==0 && 0))) {break;}
   int snap=0; if(iz<nz-1 && p>=Z[iz]) snap=1; if(iz==nz-1){ ll q=p+1; while(q<=zmax && cp[q]) q++; if(q>zmax) snap=1; }
   if(snap){ ll z=p; pre[0]=0; for(ll i=0;i<M;i++) pre[i+1]=pre[i]+(a[i]==0);
     ll nb=64; ll tot=0; for(ll x=Xl; x<=2*Xl; x+=s) tot++; ll per=tot/nb; double V=0,M4=0,MM=0; ll cnt=0;
     double *cc=malloc(sizeof(double)*tot); ll k=0; for(ll x=Xl; x<=2*Xl; x+=s){ ll lo=(x+1>n0)?(x+1-n0+5)/6:0; ll hi=(x+h-n0)/6; cc[k++]=pre[hi+1]-pre[lo]; }
     for(ll b=0;b<nb;b++){ double m=0; for(ll j=b*per;j<(b+1)*per;j++) m+=cc[j]; m/=per; MM+=m; for(ll j=b*per;j<(b+1)*per;j++){ double d=cc[j]-m; V+=d*d; M4+=d*d*d*d; cnt++; } }
     double m=MM/nb, v2=V/cnt, m4=M4/cnt; free(cc);
     printf(" %7lld   %.5f   %8.1f   %.4f       %.4f\n",z,m/(h/6.0),m,v2/m,m4/(v2*v2));
     iz++; }
 }
}
