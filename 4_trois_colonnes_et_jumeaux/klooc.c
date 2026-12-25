/* K prime par régions : triplets dont les trois produits deux à deux dépassent (q/N)^θ.
   Triplets (d1, d2, d3) sans facteur carré, premiers avec N, d2 d3 > 1 ; q = N d1 d2 d3 ;
   r ≡ 0 (d1), 2 (d2), −2 (d3), c (N).  Poids w = q · f(d1) g(d2) g(d3), f = ∏ 2/(p−4), g = ∏ 1/(p−4).
   1) contrôle : r/q ≡ d1⁻¹ ρ /(N d2 d3) (mod 1), ρ ≡ 2 (d2), −2 (d3), c (N) ;
   2) pour chaque bloc q ∈ [Q, 2Q[ : |Σ w e(k r/q)| / Σ w, k = 1, 2, 3. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
static double THETA;
typedef long long ll;
static ll mi(ll a,ll m){ ll g=m,x=0,x1=1,a1=((a%m)+m)%m; while(a1){ ll t=g/a1; ll r=g-t*a1; g=a1; a1=r; ll y=x-t*x1; x=x1; x1=y; } return ((x%m)+m)%m; }
static ll crt(ll r1,ll m1,ll r2,ll m2){ /* x ≡ r1 (m1), r2 (m2), premiers entre eux */ ll t=((r2-r1)%m2+m2)%m2*mi(m1%m2,m2)%m2; return r1+m1*t; }
int main(int ac,char**av){ ll N=atoll(av[1]),c=atoll(av[2]),QM=atoll(av[3]); ll L=QM/N+1; THETA=atof(av[4]);
  int *spf=calloc(L+1,sizeof(int)); for(ll i=2;i<=L;i++) if(!spf[i]) for(ll j=i;j<=L;j+=i) if(!spf[j]) spf[j]=i;
  double *f=malloc((L+1)*sizeof(double)),*g=malloc((L+1)*sizeof(double)); char *ok=calloc(L+1,1);
  for(ll n=1;n<=L;n++){ ll y=n; double a=1,b=1; int good=1; while(y>1){ ll p=spf[y]; int e=0; while(y%p==0){y/=p;e++;} if(e>1||N%p==0){good=0;break;} a*=2.0/(p-4); b*=1.0/(p-4); } ok[n]=good; f[n]=a; g[n]=b; }
  int nb=0; while((N<<nb)<QM) nb++;
  double complex S[3][64]={{0}}; double W[64]={0}; double complex SR[4][64]={{0}}; double WR[4][64]={{0}}; const double DL=0.1; long cnt=0,bad=0;
  for(ll d2=1;d2<=L;d2++){ if(!ok[d2]) continue;
    for(ll d3=1;d2*d3<=L;d3++){ if(!ok[d3]) continue; if(d2*d3==1) continue; if(d2>1&&d3>1){ /* premiers entre eux : automatique pour p>2 mais on vérifie */ ll a=d2,b=d3; while(b){ll t=a%b;a=b;b=t;} if(a!=1) continue; }
      ll n=N*d2*d3; ll rho=crt(((c%N)+N)%N,N,2%d2,d2); rho=crt(rho,N*d2,((-2)%d3+d3)%d3,d3);
      for(ll d1=1;d1*d2*d3<=L;d1++){ if(!ok[d1]) continue; ll a=d1,b=d2*d3; while(b){ll t=a%b;a=b;b=t;} if(a!=1) continue;
        ll q=n*d1; double x=(double)((rho%n)*mi(d1,n)%n)/n; /* r/q par la forme bilinéaire */
        if(cnt%997==0 && q<4000000000LL){ ll r=crt(0,d1,rho,n); double x2=(double)r/q; double dx=fabs(x-x2); if(dx>1e-9 && fabs(dx-1)>1e-9) bad++; }
        { double Yq=pow((double)q/N,THETA); if((double)d2*d3<=Yq || (double)d1*d2<=Yq || (double)d1*d3<=Yq) continue; } cnt++; double w=(double)q*f[d1]*g[d2]*g[d3]; int bl=(int)floor(log2((double)q/N)); if(bl<0||bl>=64) continue;
        W[bl]+=w; for(int k=1;k<=3;k++) S[k-1][bl]+=w*cexp(2*M_PI*I*k*x);
        { double l1=log((double)d1), l2=log((double)d2), l3=log((double)d3), lN=log((double)N); int reg;
          if(l1 >= (1+2*DL)*(lN+l2+l3)) reg=0; else if(l2 >= (0.5+DL)*(lN+l1+l3)) reg=1; else if(l3 >= (0.5+DL)*(lN+l1+l2)) reg=2; else reg=3;
          WR[reg][bl]+=w; SR[reg][bl]+=w*cexp(2*M_PI*I*x); } } } }
  printf("triplets %ld, contrôle de la forme bilinéaire : %ld écarts\n",cnt,bad);
  for(int b=4;b<nb;b++) if(W[b]>0) printf("q ~ %.1e : Σw = %.3e   |S1|/Σw = %.4f   |S2|/Σw = %.4f   |S3|/Σw = %.4f\n",(double)(N<<b),W[b],cabs(S[0][b])/W[b],cabs(S[1][b])/W[b],cabs(S[2][b])/W[b]);
  printf("régions : A = d1 long (≥ (N d2 d3)^1,2), B = d2 ou d3 long (≥ racine^1,2 du reste), C = équilibrée\n");
  for(int b=4;b<nb;b++) if(W[b]>0){ double wa=WR[0][b],wb=WR[1][b]+WR[2][b],wc=WR[3][b];
    printf("q ~ %.1e : parts A %.2f B %.2f C %.2f | |S1|/Σw : A %.4f  B %.4f  C %.4f\n",(double)(N<<b),wa/W[b],wb/W[b],wc/W[b], wa>0?cabs(SR[0][b])/wa:0, wb>0?cabs(SR[1][b]+SR[2][b])/wb:0, wc>0?cabs(SR[3][b])/wc:0); }
  return 0; }
