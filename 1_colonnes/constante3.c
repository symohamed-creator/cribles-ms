#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
// Mesure de la constante residuelle, version complete :
//  - crible segmente, fenetre [x/2, x], x jusqu'a 1e10
//  - populations : tous les premiers ; colonnes 1, 7, 29 du MS-30 ; colonne 1 du MS-210
//  - deux comptages : nombre de premiers (pi) et somme des ln p (psi)
//  - blocs H = 1000, 10000, 100000 (agreges depuis 1000)
//  - cinq retraits de tendance : aucun ; moyenne glissante 21, 41, 81 blocs ; densite theorique locale
// Sortie CSV : x;population;H;comptage;variante;moyenne;variance;rapport;c
#define NP 6
static const int MOD[NP]={1,30,30,30,210,2310}, RES[NP]={0,1,7,29,1,1}, PHI[NP]={1,8,8,8,48,480};
static const char*NAME[NP]={"tous","MS30c1","MS30c7","MS30c29","MS210c1","MS2310c1"};
int main(int argc,char**argv){
  long x=atol(argv[1]); long off=argc>2?atol(argv[2]):0; long lo=x/2+off, hi=x; long H0=1000; long nb=(hi-lo)/H0;
  double*cnt=calloc((size_t)NP*nb,sizeof(double)),*wgt=calloc((size_t)NP*nb,sizeof(double));
  // petits premiers jusqu'a sqrt(x)
  long R=(long)sqrt((double)hi)+1; unsigned char*sm=calloc(R+1,1); long np=0;
  for(long i=2;i<=R;i++){ if(!sm[i]){np++; for(long j=i*i;j<=R;j+=i) sm[j]=1;} }
  long*pr=malloc(np*sizeof(long)); np=0; for(long i=3;i<=R;i++) if(!sm[i]) pr[np++]=i;
  long SEG=1L<<23; unsigned char*seg=malloc(SEG);
  for(long base=lo;base<hi;base+=2*SEG){ long top=base+2*SEG; if(top>hi) top=hi;
    // seg[k] represente l'impair base+2k+1 ... on prend base pair
    long b=base&~1L; memset(seg,0,SEG); long len=(top-b+1)/2;
    for(long i=0;i<np;i++){ long p=pr[i]; if(p*p>top) break; long st=((b+p-1)/p)*p; if(st<p*p) st=p*p; if(st%2==0) st+=p; for(long v=st;v<top;v+=2*p) seg[(v-b)/2]=1; }
    for(long k=0;k<len;k++){ long v=b+2*k+1; if(v<lo||v>=hi||v<7||seg[k]) continue; double lv=log((double)v); long blk=(v-lo)/H0;
      for(int q=0;q<NP;q++) if(MOD[q]==1||v%MOD[q]==RES[q]){ cnt[q*nb+blk]+=1; wgt[q*nb+blk]+=lv; } }
  }
  long Hs[3]={1000,10000,100000}; int W[4]={21,41,81,161};
  double L=log(0.75*(double)x);
  for(int q=0;q<NP;q++) for(int h=0;h<3;h++){ long H=Hs[h]; long m=H/H0; long n=nb/m; if(n<200) continue;
    for(int wg=0;wg<2;wg++){ double*src=wg?wgt+q*nb:cnt+q*nb; double*c=malloc(n*sizeof(double)); double*e=malloc(n*sizeof(double));
      for(long k=0;k<n;k++){ double s=0; for(long j=0;j<m;j++) s+=src[k*m+j]; c[k]=s;
        double mid=lo+(k+0.5)*H; e[k]= wg? (double)H/PHI[q] : (double)H/(PHI[q]*log(mid)); }
      double mean=0; for(long k=0;k<n;k++) mean+=c[k]; mean/=n;
      for(int var=0;var<6;var++){ double sv=0; long cn=0; int w= var==0?0:(var==5?-1:W[var-1]); int hw=w>0?w/2:0;
        double rm=0; // moyenne des residus (pour la densite theorique)
        if(var==5){ for(long k=0;k<n;k++) rm+=c[k]-e[k]; rm/=n; }
        for(long k=hw;k<n-hw;k++){ double ref;
          if(var==0) ref=mean; else if(var==5) ref=e[k]+rm; else { ref=0; for(int j=-hw;j<=hw;j++) ref+=c[k+j]; ref/=w; }
          double d=c[k]-ref; double corr= w>0? (double)w/(w-1):1.0; sv+=d*d*corr; cn++; }
        double vr=sv/cn; double ratio,cst;
        if(wg){ ratio=vr/((double)H/PHI[q]); cst=log((double)PHI[q]*0.75*x/H)-ratio; }
        else { ratio=vr/mean; cst=log((double)PHI[q]*0.75*x/H)-ratio*L; }
        const char*vn[6]={"aucun","MG21","MG41","MG81","MG161","densite"};
        printf("%ld;%ld;%s;%ld;%s;%s;%.3f;%.3f;%.4f;%.3f\n",x,off,NAME[q],H,wg?"theta":"pi",vn[var],mean,vr,ratio,cst); }
      free(c);free(e);} }
  return 0;}
