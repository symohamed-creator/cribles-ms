/* Loi de Legendre dans F_q[t], sur les séries singulières (modèle de Hardy–Littlewood, démontré pour q grand impair).
   Gardien P unitaire irréductible de degré k. Différences g de degré < h (l'« intervalle » est un sous-groupe : pas de poids).
   K(u,v) = q^-h  Σ_{g1 ≡ u, g2 ≡ v (mod P)} [S3(0,g1,g2) − S2(g1) − S2(g2) − S2(g1−g2) + 2],  séries privées du facteur en P.
   Sortie : moyenne de K sur les classes, amplitude A = Σ J K / Σ J², part de la variance de K expliquée par J.
   usage : ffss q h P0 … P(k-1) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
static int q,h,k,P[16];
static long ipow(int b,int e){ long r=1; while(e--) r*=b; return r; }
static void dec(long x,int d,int*c){ for(int i=0;i<d;i++){ c[i]=x%q; x/=q; } }
static long enc(const int*c,int d){ long r=0; for(int i=d-1;i>=0;i--) r=r*q+c[i]; return r; }
static int degof(const int*c,int d){ for(int i=d-1;i>=0;i--) if(c[i]) return i; return -1; }
/* reste modulo P (unitaire de degré k) */
static long resP(const int*c0,int d){ int c[64]; memcpy(c,c0,d*sizeof(int)); for(int i=d-1;i>=k;i--){ int t=c[i]; if(!t)continue; for(int j=0;j<=k;j++) c[i-k+j]=((c[i-k+j]-t*(j<k?P[j]:1))%q+q)%q; } return enc(c,k); }
/* corps F_{q^k} = F_q[t]/P : produit et caractère quadratique */
static long fmul(long a,long b){ int x[16],y[16],z[32]={0}; dec(a,k,x); dec(b,k,y); for(int i=0;i<k;i++)for(int j=0;j<k;j++) z[i+j]=(z[i+j]+x[i]*y[j])%q; return resP(z,2*k-1>k?2*k-1:k); }
static int chi(long a){ if(!a) return 0; long e=(ipow(q,k)-1)/2, r=1, b=a; while(e){ if(e&1) r=fmul(r,b); b=fmul(b,b); e>>=1; } return r==1?1:-1; }
int main(int ac,char**av){ q=atoi(av[1]); h=atoi(av[2]); k=ac-3; for(int i=0;i<k;i++) P[i]=atoi(av[3+i]);
  long NV=ipow(q,h), NR=ipow(q,k);
  /* irréductibles unitaires de degré < h, par crible */
  int maxf=24; int *fac=calloc(NV*maxf,sizeof(int)); unsigned char *nf=calloc(NV,1); int *fdeg=malloc(100000*sizeof(int)); int nirr=0;
  unsigned char *isirr=calloc(NV,1); for(long x=0;x<NV;x++) isirr[x]=1;
  int c[64],a[64],b[64],p[64];
  for(int d=1;d<h;d++){ long Nd=ipow(q,d);
    for(long m=0;m<Nd;m++){ /* unitaire de degré d : m + t^d */ long idx=m+Nd; if(!isirr[idx]) continue;
      /* est-ce le gardien ? */
      int isP=0; if(d==k){ dec(m,d,c); isP=1; for(int i=0;i<k;i++) if(c[i]!=P[i]) isP=0; }
      int id=nirr++; fdeg[id]=isP? -d : d;
      dec(idx,d+1,a);
      for(long s=1;s<ipow(q,h-d);s++){ dec(s,h-d,b); for(int i=0;i<h;i++)p[i]=0;
        for(int i=0;i<=d;i++) if(a[i]) for(int j=0;j<h-d;j++) p[i+j]=(p[i+j]+a[i]*b[j])%q;
        long g=enc(p,h); if(degof(p,h)>d) isirr[g]=0; if(nf[g]<maxf) fac[g*maxf+nf[g]++]=id; } } }
  /* constantes C2, C3 privées du gardien, via le nombre d'irréductibles par degré */
  double lC2=0,lC3=0;
  for(int d=1;d<=60;d++){ double N=0; for(int e=1;e<=d;e++) if(d%e==0){ int mu=1,x=e,ok=1; for(int r=2;r<=x;r++){ if(x%r==0){ x/=r; if(x%r==0){ok=0;break;} mu=-mu; } } if(ok) N+=mu*pow(q,d/e); } N/=d; if(d==k) N-=1;
    double Q=pow(q,d); lC2+=N*log1p(-1/((Q-1)*(Q-1))); if(Q>3.5) lC3+=N*(log1p(-3/Q)-3*log1p(-1/Q)); }
  int nz3=0; for(int i=0;i<nirr;i++) if(fdeg[i]>0 && pow(q,fdeg[i])<3.5) nz3++;
  double C2=exp(lC2), C3=exp(lC3);
  /* f(g) = ∏ (|R|-1)/(|R|-2) sur R | g, R ≠ P */
  double *F=malloc(NV*sizeof(double)); long *cls=malloc(NV*sizeof(long));
  for(long g=0;g<NV;g++){ double f=1; for(int i=0;i<nf[g];i++){ int dd=fdeg[fac[g*maxf+i]]; if(dd<0)continue; double Q=pow(q,dd); f*=(Q-1)/(Q-2);} F[g]=f; dec(g,h,c); cls[g]=resP(c,h); }
  /* contrôle des paires : Σ_{g ≡ c (mod P), g ≠ 0}(C2·F(g) − 1), constante complète et constante tronquée (deg R < h) */
  double lT=0; for(int i=0;i<nirr;i++){ int dd=fdeg[i]; if(dd<0) continue; double Q=pow(q,dd); lT+=log(1-1/((Q-1)*(Q-1))); }
  double C2t=exp(lT);
  double *Sp=calloc(NR,sizeof(double)),*St=calloc(NR,sizeof(double));
  for(long g=1;g<NV;g++){ Sp[cls[g]]+=C2*F[g]-1; St[cls[g]]+=C2t*F[g]-1; }
  double mn=1e9,mx=-1e9; for(long u=1;u<NR;u++){ if(St[u]<mn)mn=St[u]; if(St[u]>mx)mx=St[u]; }
  printf("PAIRES q=%d deg P=%d h=%d : classe 0 : %+.6f (tronq. %+.6f) ; classes ≠ 0 : %+.6f (tronq. de %+.6f à %+.6f) ; prédiction −deg P/|P| = %+.6f\n",
     q,k,h,Sp[0],St[0],Sp[1],mn,mx,-(double)k/NR);
  if(getenv("PAIRONLY")) return 0;
  /* table J sur F_{q^k} (addition = addition des coefficients) */
  int *ch=malloc(NR*sizeof(int)); for(long x=0;x<NR;x++) ch[x]=chi(x);
  long *add=malloc(NR*NR*sizeof(long)); for(long x=0;x<NR;x++) for(long y=0;y<NR;y++){ int u[16],w[16]; dec(x,k,u); dec(y,k,w); for(int i=0;i<k;i++) u[i]=(u[i]+w[i])%q; add[x*NR+y]=enc(u,k); }
  double *K=calloc(NR*NR,sizeof(double));
  #pragma omp parallel
  { double *KL=calloc(NR*NR,sizeof(double));
  #pragma omp for schedule(dynamic,16)
  for(long g1=1;g1<NV;g1++){ long u=cls[g1]; if(!u) continue;
    { int d1[64]; dec(g1,h,d1); int top=h-1; while(!d1[top]) top--; if(d1[top]!=1) continue; } /* g1 unitaire ; les autres par g -> c g */
    for(long g2=1;g2<NV;g2++){ long v=cls[g2]; if(!v||v==u) continue;
      int x[64],y[64],z[64]; dec(g1,h,x); dec(g2,h,y); for(int i=0;i<h;i++) z[i]=((x[i]-y[i])%q+q)%q; long g3=enc(z,h);
      /* S3 : facteurs de g1, g2, g3 ; R divise les trois ssi R | g1 et R | g2 */
      double s3=C3; int seen[64],ns=0,z3=0;
      long G[3]={g1,g2,g3};
      for(int t=0;t<3;t++) for(int i=0;i<nf[G[t]];i++){ int id=fac[G[t]*maxf+i]; int dup=0; for(int j=0;j<ns;j++) if(seen[j]==id) dup=1; if(dup) continue; seen[ns++]=id;
          int dd=fdeg[id]; if(dd<0) continue; double Q=pow(q,dd);
          int in1=0,in2=0; for(int j=0;j<nf[g1];j++) if(fac[g1*maxf+j]==id) in1=1; for(int j=0;j<nf[g2];j++) if(fac[g2*maxf+j]==id) in2=1;
          if(Q<3.5){ z3++; s3*= (in1&&in2)? (1-1/Q)/pow(1-1/Q,3) : (1-2/Q)/pow(1-1/Q,3); }
          else s3*= (in1&&in2)? (1-1/Q)/(1-3/Q) : (1-2/Q)/(1-3/Q); }
      if(z3<nz3) s3=0;
      double E=s3-C2*(F[g1]+F[g2]+F[g3])+2;
      for(int c=1;c<q;c++){ int a[16],b[16]; dec(u,k,a); dec(v,k,b); for(int i=0;i<k;i++){a[i]=a[i]*c%q; b[i]=b[i]*c%q;} KL[enc(a,k)*NR+enc(b,k)]+=E; } } }
  #pragma omp critical
  for(long i=0;i<NR*NR;i++) K[i]+=KL[i];
  free(KL); }
  double sJK=0,sJJ=0,sK=0,sKK=0; long n=0;
  for(long u=1;u<NR;u++) for(long v=1;v<NR;v++){ if(v==u) continue; double Kv=K[u*NR+v]/NV; int J=0; for(long s=0;s<NR;s++) J+=ch[s]*ch[add[s*NR+u]]*ch[add[s*NR+v]];
    sJK+=J*Kv; sJJ+=(double)J*J; sK+=Kv; sKK+=Kv*Kv; n++; }
  double mK=sK/n, A=sJJ>0? sJK/sJJ:0, var=sKK/n-mK*mK;
  printf("TRIPLETS q=%d deg P=%d h=%d : somme moyenne %+.5f (prédiction 3/2·(deg P/|P|)² = %.5f) ; amplitude du terme en J %+.3e ; part de variance %.3f ; χ(−1)=%+d\n",q,k,h,mK*NV,1.5*k*k/(double)(NR*NR),A*NV,var>0? A*A*(sJJ/n)/var:0, ch[ (long)(q-1) ]);
  return 0; }
