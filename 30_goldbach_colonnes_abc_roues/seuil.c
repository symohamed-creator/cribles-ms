// Seuil de Goldbach des colonnes au MS-N : dernier pair M ≤ X dont un couple ouvert (c, M−c) n'a aucune écriture a + b, a ≡ c, a, b premiers > plus grand gardien.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int gcd(int a,int b){while(b){int t=a%b;a=b;b=t;}return a;}
int main(int argc,char**argv){ int N=atoi(argv[1]); int X=atoi(argv[2]); int pm=atoi(argv[3]);
  char*s=calloc(X+1,1); for(int i=2;i<=X;i++)s[i]=1; for(long i=2;i*i<=X;i++) if(s[i]) for(long j=i*i;j<=X;j+=i) s[j]=0;
  for(int i=0;i<=pm;i++) s[i]=0;
  int *P=malloc(sizeof(int)*X/2), np=0; for(int i=0;i<=X;i++) if(s[i]) P[np++]=i;
  char*live=calloc(N,1); for(int c=0;c<N;c++) live[c]=gcd(c,N)==1;
  int *hit=calloc(N,sizeof(int)); int last=0, lastM=0; long worstcnt=0;
  int *cnt=calloc(N,sizeof(int));
  for(int M=2*pm+4; M<=X; M+=2){
    for(int i=0;i<np && P[i]<M;i++){ int a=P[i]; if(s[M-a]) hit[a%N]=M; }
    int r=M%N, bad=0, badc=-1;
    for(int c=1;c<N;c++){ if(!live[c])continue; int d=((r-c)%N+N)%N; if(!live[d])continue; if(hit[c]!=M){bad=1;badc=c;break;} }
    if(bad){ last=M; lastM=badc; }
  }
  printf("MS-%d, M ≤ %d : dernier M avec un couple ouvert vide = %d (couple (%d, %d))\n",N,X,last,lastM,((last-lastM)%N+N)%N);
}
