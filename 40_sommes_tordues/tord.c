/* Fenetres lisses phi(u)=sin^2(pi u) aux ancres m^2 (avant et arriere), deux rayons.
   G(m)=somme des 4 carres ; G'(m) derivee en t=m. Mesure : kappa, erreur du crible de Selberg, borne d'echecs. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
typedef long long ll;
int mu(int x){int m=1;for(int p=2;p*p<=x;p++)if(x%p==0){x/=p;if(x%p==0)return 0;m=-m;}if(x>1)m=-m;return m;}
long gg(long a,long b){while(b){long t=a%b;a=b;b=t;}return a;}
int main(int c,char**argv){char**v=argv;
 double X=atof(v[1]); ll h=(ll)sqrt(X); ll m0=(ll)ceil(sqrt(X)); while(m0*m0<=(ll)X)m0++; ll m1=(ll)floor(sqrt(2*X)); while(m1*m1>(ll)(2*X))m1--;
 ll M=m1-m0+1; ll pr=(ll)sqrt(2*X+2*h)+2; char*b=calloc(pr+1,1); int*P=malloc(sizeof(int)*pr); int np=0;
 for(ll i=2;i<=pr;i++) if(!b[i]){P[np++]=i; for(ll j=i*i;j<=pr;j+=i)b[j]=1;}
 char*seg=malloc(2*h+2); double*G=malloc(M*8),*Gp=malloc(M*8); char*ispm=calloc(M,1);
 for(ll i=0;i<M;i++){ ll m=m0+i, lo=m*m-h; memset(seg,0,2*h+1);
  for(int k=0;k<np;k++){ll p=P[k]; if(p*p>lo+2*h)break; ll st=((lo+p-1)/p)*p; if(st<p*p)st=p*p; for(ll j=st;j<=lo+2*h;j+=p)seg[j-lo]=1;}
  int ip=1; for(int k=0;k<np && (ll)P[k]*P[k]<=m;k++) if(m%P[k]==0){ip=0;break;} ispm[i]=ip;
  double D[4]={0},Dp[4]={0}; /* 0: avant r=1, 1: avant r=5, 2: arriere r=1, 3: arriere r=5 */
  for(ll j=1;j<=2*h;j++) if(!seg[j]){ ll n=lo+j; int r=n%6; if(r!=1&&r!=5)continue; double l=log((double)n); int s=(r==1)?0:1;
    if(n>m*m){double u=(double)(n-m*m)/h; D[s]+=l*sin(M_PI*u)*sin(M_PI*u); Dp[s]+=l*M_PI*sin(2*M_PI*u)*(-2.0*m/h);}
    else {double u=(double)(n-lo)/h; D[2+s]+=l*sin(M_PI*u)*sin(M_PI*u); Dp[2+s]+=l*M_PI*sin(2*M_PI*u)*(-2.0*m/h);} }
  double g=0,gp=0; for(int k=0;k<4;k++){double d=D[k]-h/4.0; g+=d*d; gp+=2*d*Dp[k];} G[i]=g; Gp[i]=gp; }
 double s1=0,s2=0,sp2=0,spr=0; ll npr=0; for(ll i=0;i<M;i++){s1+=G[i];s2+=G[i]*G[i];sp2+=Gp[i]*Gp[i]; if(ispm[i]){spr+=G[i];npr++;}}
 double EG=s1/M; double kap=(s2/M)/(EG*EG), kapp=(sp2/M)/(EG*EG);
 double H4=h/4.0;
 printf("X=%g h=%lld ancres=%lld premieres=%lld\n",X,h,M,npr);
 printf(" E G /(h/4 ln X)=%.4f  (E G^2)/(E G)^2=%.3f  (E G'^2)/(E G)^2=%.3f\n",EG/(H4*log(1.5*X)),kap,kapp);
 printf(" borne d'echecs ancree lisse : sum_p G(p)/(h/4)^2 = %.3f\n",spr/(H4*H4));

 { double mG=s1/M, vv=0; for(ll i=0;i<M;i++) vv+=(G[i]-mG)*(G[i]-mG); double sd=sqrt(vv);
   int RR=atoi(c>2?argv[2]:"60"); double z2=0,zmax=0; int nf=0,rmax=0,amax=0; double z2r[8]={0}; int nr[8]={0};
   for(int r=2;r<=RR;r++) for(int a=1;a<r;a++){ if(gg(a,r)!=1) continue; double re=0,im=0;
     for(ll i=0;i<M;i++){ double ph=2*M_PI*(double)(((m0+i)%r)*a % r)/r; re+=(G[i]-mG)*cos(ph); im+=(G[i]-mG)*sin(ph);} 
     double z=sqrt(re*re+im*im)/sd; z2+=z*z; nf++; if(z>zmax){zmax=z;rmax=r;amax=a;} if(r<=7){z2r[r]+=z*z;nr[r]++;} }
   printf(" sommes tordues S(a/r), 2<=r<=%d (%d fractions) : moyenne z^2 = %.3f (modele aleatoire : 1) ; max z = %.2f en %d/%d (attendu ~ sqrt(ln %d) = %.2f)\n",RR,nf,z2/nf,zmax,amax,rmax,nf,sqrt(log(nf)));
   printf("   r=2..7, moyenne z^2 :"); for(int r=2;r<=7;r++) printf(" %d:%.2f",r,z2r[r]/nr[r]); printf("\n"); }
 int Ds[3]={10,30,100};
 for(int t=0;t<3;t++){int Dd=Ds[t]; double*la=calloc(Dd+1,8); for(int d=1;d<=Dd;d++)la[d]=mu(d)*log((double)Dd/d)/log((double)Dd);
  double b1=0; for(int a=1;a<=Dd;a++)if(la[a])for(int bb=1;bb<=Dd;bb++)if(la[bb]){long l=(long)a/gg(a,bb)*bb; b1+=la[a]*la[bb]/l;}
  double SW=0; for(ll i=0;i<M;i++){ll m=m0+i; double s=0; for(int d=1;d<=Dd;d++) if(la[d]!=0 && m%d==0) s+=la[d]; SW+=s*s*G[i];}
  double L=M; double main_=b1*s1; double R=(double)Dd*Dd;
  double lsb=1.0*sqrt(log(R)+1.33)*sqrt(3.3)*sqrt((L+R)/L)*sqrt(kap+kapp/(4*M_PI*M_PI)); /* borne grand crible relative */
  printf(" D=%3d : sum lam G / (beta_1 sum G) = %.4f  (erreur %.4f) ; borne grand crible relative <= %.2f ; borne d'echecs majorante = %.2f\n",Dd,SW/main_,SW/main_-1,lsb,SW/(H4*H4)); free(la);}
}
