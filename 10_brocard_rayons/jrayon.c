// Plus long désert d'un rayon dans la roue MS-p# : suite maximale de cases 6k+1 (ou 6k-1)
// toutes divisibles par un gardien 5..p, sur une période complète.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
int main(){
  int P[]={5,7,11,13,17,19,23,29}; int gp[]={5,7,11,13,17,19,23,29};
  for(int t=0;t<8;t++){ uint64_t N=6; for(int i=0;i<=t;i++) N*=gp[i]; uint64_t cells=N/6;
    for(int r=1;r<=5;r+=4){ uint8_t *d=calloc(cells,1);
      for(int i=0;i<=t;i++){ uint64_t q=gp[i]; // k tel que q | 6k+r : k ≡ -r*inv6 (mod q)
        uint64_t inv=1; while((6*inv)%q!=1) inv++; uint64_t k0=((q-(r%q))%q)*inv%q;
        for(uint64_t k=k0;k<cells;k+=q) d[k]=1; }
      uint64_t best=0,cur=0; for(uint64_t pass=0;pass<2;pass++) for(uint64_t k=0;k<cells;k++){ if(d[k]){cur++; if(cur>best)best=cur;} else cur=0; }
      if(best>cells) best=cells;
      printf("p=%d rayon 6k%s1 : plus long desert = %llu cases ; marche de jumeaux p,p+2 : %d cases par rayon\n",P[t],r==1?"+":"-",(unsigned long long)best,(int)(2*(P[t]+1)/3));
      free(d); }
  }
}
