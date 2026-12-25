/* Moments standardises d'ordre 4, 6, 8 des comptes de premiers du rayon 6k+1 dans des fenetres de longueur h,
   x dans [X,2X], pas h/8, moyenne locale retiree sur 64 blocs. h = X^e (e donne). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
typedef long long ll;
int main(int c,char**v){ double X=atof(v[1]),e=atof(v[2]); ll Xl=(ll)X; ll h=(ll)pow(X,e); ll s=h/8; if(s<1)s=1; h=8*s;
 ll top=2*Xl+h+10; ll r=(ll)sqrt((double)top)+1; char*cp=calloc(r+1,1); int*P=malloc(sizeof(int)*r); int np=0;
 for(ll i=2;i<=r;i++) if(!cp[i]){P[np++]=i; for(ll j=i*i;j<=r;j+=i)cp[j]=1;}
 ll N=top-Xl+1; char*seg=calloc(N,1);
 for(int k=0;k<np;k++){ ll p=P[k]; ll st=((Xl+p-1)/p)*p; if(st<p*p)st=p*p; for(ll j=st;j<top+1;j+=p) seg[j-Xl]=1; }
 int*pre=malloc(sizeof(int)*(N+1)); pre[0]=0; for(ll i=0;i<N;i++){ ll n=Xl+i; pre[i+1]=pre[i]+(!seg[i] && n%6==1); }
 ll tot=0; for(ll x=Xl;x<=2*Xl;x+=s) tot++; double*cc=malloc(sizeof(double)*tot); ll k=0;
 for(ll x=Xl;x<=2*Xl;x+=s){ cc[k++]=pre[x+h-Xl+1]-pre[x-Xl+1]; }
 ll nb=64, per=tot/nb; double m2=0,m4=0,m6=0,m8=0,mm=0; ll cnt=0;
 for(ll b=0;b<nb;b++){ double m=0; for(ll j=b*per;j<(b+1)*per;j++) m+=cc[j]; m/=per; mm+=m; for(ll j=b*per;j<(b+1)*per;j++){ double d=cc[j]-m,d2=d*d; m2+=d2; m4+=d2*d2; m6+=d2*d2*d2; m8+=d2*d2*d2*d2; cnt++; } }
 m2/=cnt; m4/=cnt; m6/=cnt; m8/=cnt; mm/=nb;
 printf("X=%g h=%lld (X^%.2f) moyenne %.1f Var/moy %.3f  m4/s4 %.3f (3)  m6/s6 %.2f (15)  m8/s8 %.1f (105)  fenetres %lld\n",X,h,e,mm,m2/mm,m4/(m2*m2),m6/(m2*m2*m2),m8/(m2*m2*m2*m2),cnt);
}
