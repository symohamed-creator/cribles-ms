/* Ancres : fenetres ]m^2, m^2+h] et ]m^2-h, m^2] pour tous les m avec X < m^2 <= 2X, h = sqrt(X).
   Compare : moyenne continue, moyenne aux m = 0 mod q, moyenne aux m premiers, majorant de Selberg. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
typedef long long ll;
int main(int c,char**v){
 double X=atof(v[1]); ll Xl=(ll)X; ll h=(ll)sqrt(X); ll s=h/8; h=8*s;
 ll m0=(ll)ceil(sqrt(X)); while(m0*m0<=Xl)m0++; ll m1=(ll)floor(sqrt(2*X)); while(m1*m1>2*Xl)m1--;
 ll M=m1-m0+1;
 ll lo0=m0*m0-h-2, hi=m1*m1+h+2; ll NG=(2*Xl-Xl)/s;
 /* evenements : psi1,psi5 en y = m^2-h-? : on enregistre cum(y) = somme n<=y */
 double *A1=calloc(M,8),*A5=calloc(M,8),*B1=calloc(M,8),*B5=calloc(M,8),*C1=calloc(M,8),*C5=calloc(M,8);
 double *G1=calloc(NG+10,8),*G5=calloc(NG+10,8);
 ll r=(ll)sqrt((double)hi)+2; char*b=calloc(r+1,1); int*bp=malloc(sizeof(int)*r); int nb=0;
 for(ll i=2;i<=r;i++) if(!b[i]){bp[nb++]=i; for(ll j=i*i;j<=r;j+=i)b[j]=1;}
 ll SEG=1<<22; char*seg=malloc(SEG); double a1=0,a5=0;
 ll ia=0,ib=0,ic=0,ig=0; /* ia: m^2-h ; ib: m^2 ; ic: m^2+h ; grid X+k s */
 for(ll lo=lo0; lo<hi; lo+=SEG){ ll L=(lo+SEG<hi)?SEG:hi-lo; memset(seg,0,L);
  for(int i=0;i<nb;i++){ll p=bp[i]; if(p*p>=lo+L)break; ll st=((lo+p-1)/p)*p; if(st<p*p)st=p*p; for(ll j=st;j<lo+L;j+=p)seg[j-lo]=1;}
  for(ll j=0;j<L;j++){ ll n=lo+j;
   while(ia<M){ll m=m0+ia; if(m*m-h<n){A1[ia]=a1;A5[ia]=a5;ia++;} else break;}
   while(ib<M){ll m=m0+ib; if(m*m<n){B1[ib]=a1;B5[ib]=a5;ib++;} else break;}
   while(ic<M){ll m=m0+ic; if(m*m+h<n){C1[ic]=a1;C5[ic]=a5;ic++;} else break;}
   while(ig<NG+9 && Xl+ig*s<n){G1[ig]=a1;G5[ig]=a5;ig++;}
   if(!seg[j]&&n>3){int k=n%6; double l=log((double)n); if(k==1)a1+=l; else if(k==5)a5+=l;} }
 }
 while(ia<M){A1[ia]=a1;A5[ia]=a5;ia++;} while(ib<M){B1[ib]=a1;B5[ib]=a5;ib++;} while(ic<M){C1[ic]=a1;C5[ic]=a5;ic++;}
 while(ig<NG+9){G1[ig]=a1;G5[ig]=a5;ig++;}
 double H2=h/2.0;
 /* continu */
 double cont=0; ll nc=0; for(ll k=0;k+8<=NG;k++){double d1=G1[k+8]-G1[k]-H2,d5=G5[k+8]-G5[k]-H2; cont+=d1*d1+d5*d5; nc++;} cont/=(2.0*nc);
 /* par ancre : E(m) = somme sur 2 rayons, 2 sens, de Delta^2 ; aussi indicatrice d'echec */
 double *E=malloc(M*8);
 for(ll i=0;i<M;i++){ double f1=C1[i]-B1[i]-H2,f5=C5[i]-B5[i]-H2,b1=B1[i]-A1[i]-H2,b5=B5[i]-A5[i]-H2; E[i]=f1*f1+f5*f5+b1*b1+b5*b5; }
 /* primalite de m */
 char *pm=calloc(m1+1,1); for(ll i=2;i<=m1;i++)pm[i]=1; for(ll i=2;i*i<=m1;i++) if(pm[i]) for(ll j=i*i;j<=m1;j+=i)pm[j]=0;
 double all=0; for(ll i=0;i<M;i++)all+=E[i]; double mall=all/(4.0*M);
 double pr=0; ll np=0; for(ll i=0;i<M;i++) if(pm[m0+i]){pr+=E[i];np++;} double mpr=pr/(4.0*np);
 printf("X=%g h=%lld ancres m=%lld premieres=%lld\n",X,h,M,np);
 printf(" moyenne Delta^2 /(h/2 ln X) : continue %.4f | toutes ancres m^2 %.4f | ancres p^2 %.4f\n",cont/(H2*log(1.5*X)),mall/(H2*log(1.5*X)),mpr/(H2*log(1.5*X)));
 printf(" q :"); for(int q=2;q<=30;q++){ if(q>12 && q%5) continue; double sq=0; ll n=0; for(ll i=0;i<M;i++) if((m0+i)%q==0){sq+=E[i];n++;} printf(" %d:%.3f",q,(sq/(4.0*n))/mall);} printf("   (moyenne aux m=0 mod q / moyenne de toutes les ancres)\n");
 /* borne d'echecs aux ancres : chaque echec rend une des 4 fenetres de p^2 (ou de q^2) vide, Delta <= -h/2 + o */
 printf(" borne aux ancres premieres  Sum_p E(p)/(h/2)^2 = %.3f (comptage continu 4.C.6 : ~ 3.9 ln X = %.1f)\n",pr/(H2*H2),3.9*log(X));
 int Ds[4]={5,10,30,100};
 for(int t=0;t<4;t++){int D=Ds[t]; double *lam=calloc(D+1,8);
  for(int d=1;d<=D;d++){int x=d,mu=1,ok=1; for(int p=2;p*p<=x;p++) if(x%p==0){x/=p; if(x%p==0){ok=0;break;} mu=-mu;} if(!ok)continue; if(x>1)mu=-mu; lam[d]=mu*log((double)D/d)/log((double)D);}
  double W=0,SW=0; for(ll i=0;i<M;i++){ll m=m0+i; double t2=0; for(int d=1;d<=D;d++) if(lam[d]!=0 && m%d==0) t2+=lam[d]; double w=t2*t2; W+=w; SW+=w*E[i];}
  printf(" Selberg D=%3d : poids total/nb premiers = %.3f ; Sum lam E / Sum_p E = %.3f ; borne majorante = %.2f\n",D,W/np,SW/pr,SW/(H2*H2)); free(lam);}
}
